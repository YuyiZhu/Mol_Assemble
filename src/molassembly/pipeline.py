"""片段提供流水线（状态机，owner: Lead）。

增量 CSV（至少含 ``smiles`` 列）→ 校验 → 查询数据库去重 → 3D 获取（力场 + 可选 xTB）
→ 写入片段库。每次导入复用 ``runs`` 表记录批次元数据，逐行状态持久化到
``fragment_ingest_rows``，便于审计/排错/查看"卡在哪一步"。

状态机（终态：DUPLICATE / READY / FAILED / SKIPPED）::

    RECEIVED ──► VALIDATED ──► DUPLICATE
                    │
                    ├──► PREPARING ──► READY
                    │        └────────► FAILED
                    └──► SKIPPED（dry-run）

* **RECEIVED**：CSV 行已读入；
* **VALIDATED**：SMILES 可解析、可算标准 InChIKey；
* **DUPLICATE**：与数据库中已有片段同 InChIKey（或本批次内重复），跳过不入库；
* **PREPARING**：正在生成 3D 并做力场/xTB 优化；
* **READY**：3D 构象已入库（fragments 表 molblock + props["prep"] 元数据）；
* **FAILED**：某一步失败（error 列记录原因）；
* **SKIPPED**：dry-run 模式，只演练不写片段表。
"""

from __future__ import annotations

import csv
import json
import logging
import time
import uuid
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Callable, Iterable

from rdkit import Chem

from . import identity, prep
from .config import IngestConfig, SiteConfig
from .db import Database
from .fragments import FragmentLibrary
from .models import FragmentSpec, utcnow_str

logger = logging.getLogger(__name__)

ProgressCallback = Callable[[dict[str, Any]], None]


# --------------------------------------------------------------------------- #
# 状态机
# --------------------------------------------------------------------------- #
class IngestState(str, Enum):
    RECEIVED = "RECEIVED"
    VALIDATED = "VALIDATED"
    DUPLICATE = "DUPLICATE"
    PREPARING = "PREPARING"
    READY = "READY"
    FAILED = "FAILED"
    SKIPPED = "SKIPPED"


#: 允许的状态迁移（显式声明，防止非法跳转）
TRANSITIONS: dict[str, frozenset[str]] = {
    IngestState.RECEIVED.value: frozenset({IngestState.VALIDATED.value, IngestState.FAILED.value}),
    IngestState.VALIDATED.value: frozenset(
        {
            IngestState.DUPLICATE.value,
            IngestState.PREPARING.value,
            IngestState.SKIPPED.value,
            IngestState.FAILED.value,
        }
    ),
    IngestState.PREPARING.value: frozenset({IngestState.READY.value, IngestState.FAILED.value}),
    IngestState.DUPLICATE.value: frozenset(),
    IngestState.READY.value: frozenset(),
    IngestState.FAILED.value: frozenset(),
    IngestState.SKIPPED.value: frozenset(),
}

_TERMINAL_STATES = frozenset(
    {
        IngestState.DUPLICATE.value,
        IngestState.READY.value,
        IngestState.FAILED.value,
        IngestState.SKIPPED.value,
    }
)


@dataclass
class IngestRow:
    """CSV 一行在状态机中的运行记录。"""

    row_index: int
    name: str = ""
    smiles_input: str = ""
    smiles: str = ""
    inchi_key: str = ""
    fragment_id: str | None = None
    state: str = IngestState.RECEIVED.value
    method: str = ""
    energy: float | None = None
    error: str = ""
    history: list[dict[str, Any]] = field(default_factory=list)

    def can_transition(self, new_state: str) -> bool:
        return str(new_state) in TRANSITIONS.get(str(self.state), frozenset())

    def transition(self, new_state: IngestState | str, **detail: Any) -> None:
        """执行一次状态迁移并记录历史（非法迁移抛 ``ValueError``）。"""
        target = str(new_state.value if isinstance(new_state, IngestState) else new_state)
        if not self.can_transition(target):
            raise ValueError(f"非法状态迁移：{self.state} -> {target}（row {self.row_index}）")
        entry: dict[str, Any] = {"state": target, "at": utcnow_str()}
        entry.update({k: v for k, v in detail.items() if v is not None})
        self.history.append(entry)
        self.state = target

    def to_db_record(self) -> dict[str, Any]:
        return {
            "row_index": int(self.row_index),
            "name": self.name,
            "smiles_input": self.smiles_input,
            "smiles": self.smiles,
            "inchi_key": self.inchi_key,
            "fragment_id": self.fragment_id,
            "state": self.state,
            "method": self.method,
            "energy": self.energy,
            "error": self.error,
            "history": self.history,
            "created_at": self.history[0]["at"] if self.history else utcnow_str(),
            "updated_at": self.history[-1]["at"] if self.history else utcnow_str(),
        }


@dataclass
class IngestReport:
    """一次导入的汇总报告（可 JSON 序列化）。"""

    run_id: str
    csv_path: str
    n_rows: int = 0
    counts: dict[str, int] = field(default_factory=dict)
    rows: list[IngestRow] = field(default_factory=list)
    elapsed_sec: float = 0.0
    prep_summary: dict[str, int] = field(default_factory=dict)

    @property
    def added(self) -> int:
        return int(self.counts.get(IngestState.READY.value, 0))

    @property
    def duplicates(self) -> int:
        return int(self.counts.get(IngestState.DUPLICATE.value, 0))

    @property
    def failed(self) -> int:
        return int(self.counts.get(IngestState.FAILED.value, 0))

    @property
    def skipped(self) -> int:
        return int(self.counts.get(IngestState.SKIPPED.value, 0))

    def recompute(self) -> None:
        counts: dict[str, int] = {}
        methods: dict[str, int] = {}
        for row in self.rows:
            counts[row.state] = counts.get(row.state, 0) + 1
            if row.state == IngestState.READY.value and row.method:
                methods[row.method] = methods.get(row.method, 0) + 1
        self.counts = counts
        self.prep_summary = methods

    def summary(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "csv": self.csv_path,
            "n_rows": self.n_rows,
            "counts": dict(self.counts),
            "added": self.added,
            "duplicates": self.duplicates,
            "failed": self.failed,
            "skipped": self.skipped,
            "prep": dict(self.prep_summary),
            "elapsed_sec": round(self.elapsed_sec, 3),
        }

    def to_dict(self) -> dict[str, Any]:
        data = self.summary()
        data["rows"] = [row.to_db_record() for row in self.rows]
        return data


# --------------------------------------------------------------------------- #
# CSV 读取
# --------------------------------------------------------------------------- #
def _read_text(path: Path) -> str:
    for encoding in ("utf-8-sig", "utf-8", "gb18030", "latin-1"):
        try:
            return path.read_text(encoding=encoding)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"无法解码 CSV：{path}（尝试 utf-8/gb18030）")


def _detect_delimiter(text: str) -> str:
    sample = "\n".join(text.splitlines()[:20])
    try:
        return csv.Sniffer().sniff(sample, delimiters=",;\t|").delimiter
    except csv.Error:
        return ","


def _pick_column(headers: list[str], wanted: str, aliases: Iterable[str] = ()) -> str | None:
    lowered = {h.strip().lower(): h for h in headers if h}
    if wanted and wanted.strip().lower() in lowered:
        return lowered[wanted.strip().lower()]
    for alias in aliases:
        if alias.lower() in lowered:
            return lowered[alias.lower()]
    return None


def read_smiles_csv(path: str | Path, config: IngestConfig) -> list[dict[str, Any]]:
    """读取 CSV，返回 ``[{row_index, name, smiles, explicit_id}]``（只校验列/空行）。"""
    csv_path = Path(path)
    if not csv_path.is_file():
        raise FileNotFoundError(f"CSV 文件不存在：{csv_path}")
    text = _read_text(csv_path)
    delimiter = _detect_delimiter(text)
    reader = csv.DictReader(text.splitlines(), delimiter=delimiter)
    headers = [h.strip() for h in (reader.fieldnames or []) if h and h.strip()]
    if not headers:
        raise ValueError(f"CSV 没有表头：{csv_path}")
    smiles_col = _pick_column(headers, config.smiles_col, aliases=("smiles", "smi", "canonical_smiles"))
    if smiles_col is None:
        raise ValueError(
            f"CSV 中找不到 SMILES 列（期望 {config.smiles_col!r} 或 smiles/smi）；实际列：{headers}"
        )
    # CSV 的 id 列不自动作为 name；只有 name/title 列才作为显示名。
    name_col = _pick_column(headers, config.name_col, aliases=("name", "title"))
    id_col = _pick_column(headers, config.id_col, aliases=("fragment_id",)) if config.id_col else None
    rows: list[dict[str, Any]] = []
    for index, raw in enumerate(reader):
        if config.limit is not None and index >= int(config.limit):
            break
        smiles = str(raw.get(smiles_col) or "").strip()
        if not smiles:
            continue  # 空行/空 smiles 直接忽略
        name = str(raw.get(name_col) or "").strip() if name_col else ""
        explicit_id = str(raw.get(id_col) or "").strip() if id_col else ""
        rows.append(
            {
                "row_index": index,
                "name": name or f"frag-{index}",
                "smiles": smiles,
                "explicit_id": explicit_id,
            }
        )
    return rows


# --------------------------------------------------------------------------- #
# 流水线
# --------------------------------------------------------------------------- #
def _new_run_id() -> str:
    return f"ingest-{time.strftime('%Y%m%d-%H%M%S')}-{uuid.uuid4().hex[:6]}"


class FragmentIngestor:
    """CSV 片段导入状态机执行器（单进程主流程；3D 优化可并行）。"""

    def __init__(
        self,
        db: Database,
        config: IngestConfig | None = None,
        *,
        library: FragmentLibrary | None = None,
    ) -> None:
        self.db = db
        self.config = config or IngestConfig()
        self.library = library or FragmentLibrary(
            site_config=SiteConfig(
                elements=tuple(self.config.site_elements),
                include_methyl=bool(self.config.include_methyl),
                allow_unsaturated_2h_as_1h=bool(self.config.allow_unsaturated_2h_as_1h),
            )
        )

    # -- 对外入口 ------------------------------------------------------ #
    def run(
        self,
        csv_path: str | Path,
        *,
        progress: ProgressCallback | None = None,
    ) -> IngestReport:
        started = time.time()
        path = Path(csv_path)
        run_id = _new_run_id()
        report = IngestReport(run_id=run_id, csv_path=str(path))

        def emit(event: dict[str, Any]) -> None:
            if progress is not None:
                try:
                    progress(event)
                except Exception:  # pragma: no cover
                    logger.exception("progress 回调异常，忽略")

        raw_rows = read_smiles_csv(path, self.config)
        report.n_rows = len(raw_rows)
        self.db.create_run(
            run_id,
            {
                "kind": "fragment_ingest",
                "csv": str(path),
                "config": {
                    "smiles_col": self.config.smiles_col,
                    "name_col": self.config.name_col,
                    "id_col": self.config.id_col,
                    "dry_run": self.config.dry_run,
                    "overwrite": self.config.overwrite,
                    "site_elements": list(self.config.site_elements),
                    "include_methyl": bool(self.config.include_methyl),
                    "prep": {
                        "method": self.config.prep.method,
                        "ff": self.config.prep.ff,
                        "xtb_bin": self.config.prep.xtb_bin,
                        "xtb_gfn": self.config.prep.xtb_gfn,
                        "require_xtb": self.config.prep.require_xtb,
                        "n_workers": self.config.prep.n_workers,
                    },
                },
            },
        )
        emit({"event": "ingest_start", "run_id": run_id, "csv": str(path), "n_rows": len(raw_rows)})

        rows: list[IngestRow] = []
        # ---- 阶段 1：校验（RECEIVED -> VALIDATED / FAILED） ----
        for item in raw_rows:
            row = IngestRow(
                row_index=int(item["row_index"]),
                name=str(item["name"]),
                smiles_input=str(item["smiles"]),
            )
            row.history.append({"state": IngestState.RECEIVED.value, "at": utcnow_str()})
            try:
                mol = Chem.MolFromSmiles(str(item["smiles"]))
                if mol is None:
                    raise ValueError(f"SMILES 解析失败：{item['smiles']!r}")
                row.smiles = Chem.MolToSmiles(mol)
                row.inchi_key = identity.inchi_key(mol)
                if not row.inchi_key:
                    raise ValueError("无法生成标准 InChIKey")
                row.fragment_id = str(item["explicit_id"]) or None
                row.transition(
                    IngestState.VALIDATED,
                    n_atoms=int(mol.GetNumAtoms()),
                )
            except Exception as exc:  # noqa: BLE001
                row.error = f"{type(exc).__name__}: {exc}"
                row.state = IngestState.RECEIVED.value
                row.transition(IngestState.FAILED, error=row.error)
            rows.append(row)
        report.rows = rows
        report.recompute()
        emit({"event": "validated", "validated": row_count(rows, IngestState.VALIDATED)})

        # ---- 阶段 2：去重（VALIDATED -> DUPLICATE / 保持 VALIDATED 准备 3D） ----
        validated = [r for r in rows if r.state == IngestState.VALIDATED.value]
        db_keys = self.db.existing_fragment_inchi_keys([r.inchi_key for r in validated])
        batch_seen: dict[str, IngestRow] = {}
        refresh: list[tuple[IngestRow, FragmentSpec]] = []
        for row in validated:
            # fragment_id 是主键：如果 CSV 复用了已有 ID 但结构变了，拒绝覆盖，
            # 否则旧产物库对旧 ID 的引用会失去可追溯性。
            if row.fragment_id:
                existing_by_id = self.db.get_fragment(row.fragment_id)
                if existing_by_id is not None and existing_by_id.inchi_key != row.inchi_key:
                    row.error = (
                        f"fragment_id 冲突：{row.fragment_id!r} 已存在，但 InChIKey 不同 "
                        f"({existing_by_id.inchi_key} != {row.inchi_key})；"
                        "请使用新的 fragment_id，或先删除旧片段"
                    )
                    row.transition(IngestState.FAILED, error=row.error)
                    continue
            existing_db = self.db.find_fragment_by_inchi_key(row.inchi_key) if row.inchi_key in db_keys else None
            first_same_batch = batch_seen.get(row.inchi_key)
            if first_same_batch is not None:
                row.transition(
                    IngestState.DUPLICATE,
                    duplicate_of_row=first_same_batch.row_index,
                    reason="same_in_batch",
                )
                continue
            batch_seen[row.inchi_key] = row
            if existing_db is not None:
                if self.config.overwrite:
                    refresh.append((row, existing_db))
                    continue
                row.transition(
                    IngestState.DUPLICATE,
                    fragment_id=existing_db.fragment_id,
                    reason="exists_in_db",
                )
                continue
        # 先落盘"已校验/去重"状态，便于中断后查看
        for row in rows:
            self.db.upsert_ingest_row(run_id, row.to_db_record())
        report.recompute()
        emit(
            {
                "event": "deduped",
                "duplicate": report.duplicates,
                "to_prepare": row_count(rows, IngestState.VALIDATED),
            }
        )

        # ---- 阶段 3：dry-run 直接 SKIPPED ----
        if self.config.dry_run:
            for row in rows:
                if row.state == IngestState.VALIDATED.value:
                    row.transition(IngestState.SKIPPED, reason="dry_run")
                    self.db.upsert_ingest_row(run_id, row.to_db_record())
            report.recompute()
            report.elapsed_sec = time.time() - started
            self._finish(report)
            emit({"event": "ingest_finish", **report.summary()})
            return report

        # ---- 阶段 4：3D 获取/优化（VALIDATED -> PREPARING -> READY / FAILED） ----
        refresh_rows = [r for r, _ in refresh]
        refresh_ids = {id(r) for r in refresh_rows}
        prepare_rows = [
            r for r in rows if r.state == IngestState.VALIDATED.value and id(r) not in refresh_ids
        ]
        to_prepare = prepare_rows + refresh_rows
        for row in to_prepare:
            row.transition(IngestState.PREPARING)
            self.db.upsert_ingest_row(run_id, row.to_db_record())

        def prep_progress(done: int, total: int, result: prep.PrepResult) -> None:
            emit(
                {
                    "event": "prep_progress",
                    "done": done,
                    "total": total,
                    "ok": result.ok,
                    "smiles": result.smiles,
                    "method": result.method,
                    "error": result.error,
                }
            )

        results = prep.prepare_many(
            [r.smiles for r in to_prepare], self.config.prep, progress=prep_progress
        )
        refresh_map = {id(row): existing for row, existing in refresh}
        for row, result in zip(to_prepare, results):
            try:
                if not result.ok:
                    raise ValueError(result.error or "3D 获取失败")
                existing = refresh_map.get(id(row))
                if existing is None and not row.fragment_id:
                    # CSV 默认不提供 fragment_id：为每个新片段生成独立唯一 ID。
                    candidate = uuid.uuid4().hex[:12]
                    while self.db.get_fragment(candidate) is not None or candidate in self.library:
                        candidate = uuid.uuid4().hex[:12]
                    row.fragment_id = candidate
                frag = self.library.add(
                    existing.name if existing is not None else row.name,
                    result.molblock,
                    fragment_id=existing.fragment_id if existing is not None else (row.fragment_id or None),
                    source=f"csv:{path.name}#row{row.row_index}",
                    overwrite=True if existing is not None else False,
                    optimize_3d=False,
                    extra_props={**result.props, "ingest_run_id": run_id},
                )
                self.db.upsert_fragment(frag)
                row.fragment_id = frag.fragment_id
                row.method = result.method
                row.energy = result.energy
                row.transition(
                    IngestState.READY,
                    fragment_id=frag.fragment_id,
                    method=result.method,
                    energy=result.energy,
                    n_sites=len(frag.sites),
                    overwritten=bool(existing),
                )
            except Exception as exc:  # noqa: BLE001
                row.error = f"{type(exc).__name__}: {exc}"
                row.transition(IngestState.FAILED, error=row.error)
            self.db.upsert_ingest_row(run_id, row.to_db_record())

        report.recompute()
        report.elapsed_sec = time.time() - started
        self._finish(report)
        emit({"event": "ingest_finish", **report.summary()})
        return report

    def _finish(self, report: IngestReport) -> None:
        status = "completed" if report.failed == 0 else "completed_with_errors"
        self.db.finish_run(report.run_id, status=status, stats=report.summary())
        if self.config.report_json:
            out = Path(self.config.report_json)
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(json.dumps(report.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")


def row_count(rows: Iterable[IngestRow], state: IngestState | str) -> int:
    """统计处于某状态的行数（供进度事件/测试使用）。"""
    target = str(state.value if isinstance(state, IngestState) else state)
    return sum(1 for row in rows if row.state == target)


def ingest_csv(
    db: Database,
    csv_path: str | Path,
    config: IngestConfig | None = None,
    *,
    library: FragmentLibrary | None = None,
    progress: ProgressCallback | None = None,
) -> IngestReport:
    """便捷入口：``FragmentIngestor(db, config, library).run(csv_path)``。"""
    return FragmentIngestor(db, config, library=library).run(csv_path, progress=progress)
