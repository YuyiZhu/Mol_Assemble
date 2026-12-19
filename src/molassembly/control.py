"""JSON 控制文件驱动的组合运行器。

将“读配置 → 导入片段 → 选择 core → 运行组合 → 写库 → 校验 → 可选导出”
封装为 :class:`ControlFileRunner`，脚本只保留参数解析和结果打印。

控制文件字段见 ``controls/README.md``；路径均相对于执行命令的当前目录。
"""

from __future__ import annotations

import csv
import json
import time
import uuid
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, replace
from pathlib import Path

from . import provenance
from .assembly import AssemblyRunResult, run_assembly
from .config import (
    AssemblyConfig,
    IngestConfig,
    PrepConfig,
    assembly_config_from_dict,
    ff_filter_config_from_dict,
    xtb_filter_config_from_dict,
)
from .db import Database
from .export import ProductExporter
from .fragments import FragmentLibrary
from .pipeline import FragmentIngestor
from .models import ProductRecord
from .symmetric import AutoCoreSelector


class ControlFileError(ValueError):
    """控制文件/运行前置条件不合法。"""


@dataclass
class ControlRunReport:
    """一次控制文件执行的汇总结果。"""

    control_path: Path
    run_ids: list[str] = field(default_factory=list)
    imported_fragments: list[str] = field(default_factory=list)
    auto_cores: list[str] = field(default_factory=list)
    ingest_summary: dict = field(default_factory=dict)
    skipped_runs: list[dict] = field(default_factory=list)
    products: list[ProductRecord] = field(default_factory=list)
    verification_ok: int = 0
    error: str | None = None

    @property
    def ok(self) -> bool:
        return self.error is None and self.verification_ok == len(self.products)

    @property
    def statuses(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for product in self.products:
            counts[product.status] = counts.get(product.status, 0) + 1
        return counts


def _is_core_filter_failure(error: str | None) -> bool:
    """两片段 core 在构建/几何过滤阶段失败时，允许跳过该 core 继续下一个。"""
    text = str(error or "")
    return ("两片段核心" in text or "两片段 core" in text) and (
        "二面角" in text or "优化失败" in text or "构建失败" in text
    )


def _run_assembly_job(task: tuple[str, int | None, int | None, AssemblyConfig]) -> dict:
    """子进程入口：打开同一个 prod_db，运行一个独立组合 run。"""
    target_db, _core_id, _layers, config = task
    db = Database(Path(target_db), create=False)
    try:
        library = FragmentLibrary(list(db.list_fragments(limit=None)))
        result = run_assembly(db, library, config)
        return {
            "run_id": result.run_id,
            "ok": bool(result.ok),
            "error": result.error,
            "core_id": _core_id,
            "layers": _layers,
        }
    finally:
        db.close()


class ControlFileRunner:
    """按控制文件运行一次（或一组）组合。

    职责边界：
    * 只负责“组合并写入 SQLite”；CSV/SDF/PNG 默认不生成；
    * 可以运行固定 core，也可以根据 ``auto_core`` 从片段库自动挑选
      单片段/双片段对称 core；
    * 最后调用 :mod:`molassembly.provenance` 回放校验每个最终产物。

    Args:
        control_path: JSON 控制文件路径。
    """

    def __init__(self, control_path: str | Path) -> None:
        self.control_path = Path(control_path).expanduser().resolve()
        if not self.control_path.exists():
            raise FileNotFoundError(f"控制文件不存在: {self.control_path}")
        self.control: dict = json.loads(self.control_path.read_text(encoding="utf-8"))
        self.input_csv = self._resolve(self.control.get("input_csv") or self.control.get("csv"))
        # 新格式：frag_db + prod_db；兼容旧格式：source_db + db
        self.target_db_path = self._resolve(self.control.get("prod_db") or self.control.get("db"))
        frag_db = self._resolve(self.control.get("frag_db") or self.control.get("source_db"))
        if not self.target_db_path:
            raise ControlFileError("控制文件缺少 prod_db（或旧字段 db）")
        if self.input_csv and frag_db is None:
            frag_db = self.target_db_path.with_name(self.target_db_path.stem + "_fragments.db")
        if not self.input_csv and frag_db is None:
            raise ControlFileError("控制文件需要 frag_db/source_db 或 input_csv")
        self.source_db = frag_db
        if self.input_csv and self.source_db.resolve() == self.target_db_path.resolve():
            raise ControlFileError("input_csv 模式下 frag_db 与 prod_db 必须是不同的数据库")
        if not self.input_csv and not self.source_db.exists():
            raise ControlFileError(f"frag_db/source_db 不存在: {self.source_db}")

    @staticmethod
    def _resolve(path: str | None) -> Path | None:
        return Path(path).expanduser().resolve() if path else None

    @staticmethod
    def _remove_db_files(db_path: Path) -> None:
        for suffix in ("", "-wal", "-shm"):
            target = Path(str(db_path) + suffix)
            if target.exists():
                target.unlink()

    def _ingest_csv(self) -> dict:
        """把 ``input_csv`` 导入 ``frag_db``；CSV 列可自动识别。

        默认使用 MMFF 力场（不依赖外部 xTB）；可用控制文件 ``ingest`` 字段覆盖：
        ``method`` / ``workers`` / ``smiles_col`` / ``name_col`` / ``id_col``。
        """
        assert self.input_csv is not None
        if not self.input_csv.exists():
            raise ControlFileError(f"input_csv 不存在: {self.input_csv}")
        ingest_data = dict(self.control.get("ingest") or {})
        with self.input_csv.open(newline="", encoding="utf-8-sig") as handle:
            header = next(csv.reader(handle), [])
        lower = {str(name).lower(): name for name in header}
        smiles_col = ingest_data.get("smiles_col") or lower.get("smiles", "smiles")
        if smiles_col not in header:
            raise ControlFileError(f"input_csv 缺少 smiles 列；实际列：{header}")
        # 默认不使用 CSV 的 id 作为 fragment_id；只有显式配置 ingest.id_col 才沿用 CSV id。
        id_col = ingest_data.get("id_col", "")
        name_col = ingest_data.get("name_col", "")
        if not name_col and "name" in lower:
            name_col = lower["name"]
        site_elements = ingest_data.get("site_elements", ("C",))
        if isinstance(site_elements, str):
            site_elements = tuple(x.strip() for x in site_elements.split(",") if x.strip())
        else:
            site_elements = tuple(str(x) for x in site_elements)
        config = IngestConfig(
            smiles_col=str(smiles_col),
            name_col=str(name_col),
            id_col=str(id_col),
            site_elements=site_elements,
            include_methyl=bool(ingest_data.get("include_methyl", False)),
            allow_unsaturated_2h_as_1h=bool(ingest_data.get("allow_unsaturated_2h_as_1h", True)),
            limit=(int(ingest_data["limit"]) if ingest_data.get("limit") is not None else None),
            overwrite=bool(ingest_data.get("overwrite", False)),
            prep=PrepConfig(
                method=str(ingest_data.get("method", "ff")),
                ff=str(ingest_data.get("ff", "MMFF")),
                seed=int(ingest_data.get("seed", PrepConfig().seed)),
                xtb_bin=str(ingest_data.get("xtb_bin", "xtb")),
                xtb_gfn=str(ingest_data.get("xtb_gfn", "2")),
                xtb_timeout_sec=float(ingest_data.get("xtb_timeout_sec", 900.0)),
                xtb_extra_args=tuple(str(x) for x in (ingest_data.get("xtb_extra_args") or [])),
                require_xtb=bool(ingest_data.get("require_xtb", False)),
                n_workers=int(ingest_data.get("workers", 8)),
            ),
        )
        self.source_db.parent.mkdir(parents=True, exist_ok=True)
        db = Database(self.source_db)
        try:
            report = FragmentIngestor(db, config).run(self.input_csv)
            return {
                "run_id": report.run_id,
                "n_rows": report.n_rows,
                "added": report.added,
                "duplicates": report.duplicates,
                "failed": report.failed,
                "counts": dict(report.counts),
            }
        finally:
            db.close()

    def _import_fragments(self, source: Database, target: Database) -> list[str]:
        spec = self.control.get("fragments")
        if spec in ("all", "*"):
            needed = {fragment.fragment_id for fragment in source.list_fragments(limit=None)}
        elif spec is None:
            needed = set()
        else:
            needed = {str(x) for x in spec}
        assembly = self.control.get("assembly") or {}
        core = assembly.get("core") or {}
        if isinstance(core, dict):
            needed.update(str(x) for x in core.get("units", []) or [])
        needed.update(str(x) for x in assembly.get("fragment_ids", []) or [])
        imported: list[str] = []
        for fragment_id in sorted(needed):
            fragment = source.get_fragment(fragment_id)
            if fragment is None:
                raise ControlFileError(f"片段不存在于 source_db: {fragment_id}")
            target.upsert_fragment(fragment)
            imported.append(fragment_id)
        return imported

    def _make_config(self, core=None, layers: int | None = None) -> AssemblyConfig:
        assembly = dict(self.control.get("assembly") or {})
        if layers is not None:
            assembly["layers"] = int(layers)
        # auto_core 模式不需要显式 core
        if core is not None:
            assembly["core"] = {
                "core_id": core.core_id,
                "units": list(core.units),
                "joins": [list(j) for j in core.joins],
                "open_sites": list(core.open_sites or []),
            }
        config = assembly_config_from_dict(assembly)
        # auto_core 自己的过滤器只作用于 core join；assembly 的过滤器只作用于后续层。
        # 没有 auto_core 的显式 core 仍沿用旧行为（assembly 过滤器同时作用于 core）。
        auto = self.control.get("auto_core")
        if isinstance(auto, dict):
            if "symmetric" in auto:
                config.symmetric = bool(auto.get("symmetric"))
            config.core_xtb_filter = xtb_filter_config_from_dict(auto.get("xtb_filter"))
            config.core_ff_filter = ff_filter_config_from_dict(auto.get("ff_filter"))
        else:
            config.core_xtb_filter = replace(config.xtb_filter)
            config.core_ff_filter = replace(config.ff_filter)
        if self.control.get("run_id"):
            config.run_id = str(self.control["run_id"])
        return config

    def _run_single(self, db: Database, library: FragmentLibrary,
                    config: AssemblyConfig) -> AssemblyRunResult:
        return run_assembly(db, library, config)

    def run(self) -> ControlRunReport:
        """执行控制文件并返回汇总报告（不抛业务异常）。"""
        report = ControlRunReport(control_path=self.control_path)
        if self.control.get("clean", False):
            self._remove_db_files(self.target_db_path)
        self.target_db_path.parent.mkdir(parents=True, exist_ok=True)
        if self.input_csv is not None:
            report.ingest_summary = self._ingest_csv()
        source = Database(self.source_db, create=False)
        target = Database(self.target_db_path)
        try:
            report.imported_fragments = self._import_fragments(source, target)
            library = FragmentLibrary(list(target.list_fragments(limit=None)))
            auto = self.control.get("auto_core")
            assembly = dict(self.control.get("assembly") or {})
            raw_layers = assembly.get("layers", 2)
            if isinstance(raw_layers, (list, tuple)):
                layer_values = []
                for value in raw_layers:
                    level = int(value)
                    if level not in layer_values:
                        layer_values.append(level)
                if not layer_values:
                    raise ControlFileError("assembly.layers 列表不能为空")
            else:
                layer_values = [int(raw_layers)]

            jobs: list[tuple[str | None, int | None, AssemblyConfig]] = []
            if auto:
                raw_types = auto.get("types", ["single", "double"]) if isinstance(auto, dict) else ["single", "double"]
                if isinstance(raw_types, str):
                    raw_types = [raw_types]
                types = tuple(raw_types)
                raw_limit = auto.get("max_per_type", 1) if isinstance(auto, dict) else 1
                if raw_limit in ("all", "*", None):
                    max_per_type = None
                else:
                    max_per_type = int(raw_limit)
                all_sites = bool(auto.get("all_sites", False)) if isinstance(auto, dict) else False
                pick_mode = str(auto.get("pick_mode", "best")) if isinstance(auto, dict) else "best"
                pick_seed = int(auto.get("pick_seed", 0)) if isinstance(auto, dict) else 0
                join_bond_type = int(auto.get("join_bond_type", 0) or 0) if isinstance(auto, dict) else 0
                if isinstance(auto, dict) and auto.get("double_bond_only"):
                    join_bond_type = 2
                dedupe_cores = bool(auto.get("dedupe_cores", True)) if isinstance(auto, dict) else True
                cores = AutoCoreSelector(
                    library,
                    types=types,
                    max_per_type=max_per_type,
                    all_sites=all_sites,
                    pick_mode=pick_mode,
                    pick_seed=pick_seed,
                    join_bond_type=join_bond_type,
                    dedupe_cores=dedupe_cores,
                ).select()
                if not cores:
                    raise ControlFileError("auto_core 未从片段库找到对称 core")
                report.auto_cores = [core.core_id for core in cores]
                for core in cores:
                    for layer_value in layer_values:
                        jobs.append((core.core_id, layer_value, self._make_config(core, layers=layer_value)))
            else:
                for layer_value in layer_values:
                    jobs.append((None, layer_value, self._make_config(layers=layer_value)))

            # 同一个 prod_db 同时跑多个组合 run；SQLite WAL + busy_timeout
            # 让各子进程短事务串行写入，父进程负责汇总/校验。
            parallel_runs = int(self.control.get("parallel_runs", 1) or 1)
            if parallel_runs > 1 and self.control.get("run_id"):
                raise ControlFileError("parallel_runs > 1 时不能固定顶层 run_id")
            if parallel_runs > 1 and len(jobs) > 1:
                # fork 子进程可能在同一秒生成相同的短 run_id；父进程统一分配唯一 ID
                batch = f"{time.strftime('%Y%m%d-%H%M%S')}-par-{uuid.uuid4().hex[:6]}"
                for index, (_core_id, _layers, config) in enumerate(jobs):
                    config.run_id = f"{batch}-{index:02d}"

            if parallel_runs > 1 and len(jobs) > 1:
                target.close()
                results = []
                with ProcessPoolExecutor(max_workers=min(parallel_runs, len(jobs))) as pool:
                    futures = {
                        pool.submit(_run_assembly_job, (str(self.target_db_path), core_id, layers, cfg)): (core_id, layers)
                        for core_id, layers, cfg in jobs
                    }
                    for future in as_completed(futures):
                        results.append(future.result())
                target = Database(self.target_db_path, create=False)
                for item in results:
                    if not item.get("ok"):
                        if auto and _is_core_filter_failure(item.get("error")):
                            report.skipped_runs.append(item)
                            continue
                        raise ControlFileError(
                            f"组合失败（{item.get('core_id')}, layers={item.get('layers')}）：{item.get('error')}"
                        )
                    report.run_ids.append(str(item["run_id"]))
            else:
                for core_id, layer_value, config in jobs:
                    result = self._run_single(target, library, config)
                    if not result.ok:
                        if auto and _is_core_filter_failure(result.error):
                            report.skipped_runs.append({
                                "core_id": core_id,
                                "layers": layer_value,
                                "error": result.error,
                            })
                            continue
                        raise ControlFileError(
                            f"组合失败（{core_id or 'core'}, layers={layer_value}）：{result.error}"
                        )
                    report.run_ids.append(result.run_id)

            if not report.run_ids and report.skipped_runs:
                raise ControlFileError("所有 core 候选都在构建/几何过滤阶段失败，没有产生组合 run")

            run_ids = set(report.run_ids)
            report.products = [
                product for product in target.list_products(kind="product", limit=None)
                if product.run_id in run_ids
            ]
            for product in report.products:
                verification = provenance.verify_provenance(target, library, product.product_id)
                if verification.get("ok"):
                    report.verification_ok += 1
            self._export_if_requested(report)
            return report
        except Exception as exc:  # noqa: BLE001 - 控制文件运行边界统一报告
            report.error = str(exc)
            return report
        finally:
            source.close()
            target.close()

    def _export_if_requested(self, report: ControlRunReport) -> None:
        """控制文件可选 output 字段；默认不导出，保持组合阶段只写库。"""
        output = self.control.get("output") or {}
        if not output:
            return
        # 多个 run 时给文件名加 run_id 后缀，避免互相覆盖
        for run_id in report.run_ids:
            suffix = "" if len(report.run_ids) == 1 else f".{run_id}"
            def with_suffix(value):
                if not value:
                    return None
                path = Path(value)
                return path.with_name(f"{path.stem}{suffix}{path.suffix}")
            with ProductExporter(self.target_db_path, run_id=run_id) as exporter:
                exporter.export(
                    sdf_path=with_suffix(output.get("sdf")),
                    csv_path=with_suffix(output.get("csv")),
                    png_path=with_suffix(output.get("png")),
                )
