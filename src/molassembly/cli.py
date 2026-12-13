"""molassembly 命令行入口（owner: Lead）。

主要命令::

    python3 -m molassembly.cli init-db --db out/molassembly.db
    python3 -m molassembly.cli fragments import --db out/molassembly.db --json examples/fragments.json
    python3 -m molassembly.cli fragments build --db out/molassembly.db --name 吡啶 --smiles c1ccncc1
    python3 -m molassembly.cli fragments list --db out/molassembly.db
    python3 -m molassembly.cli assembly run --db out/molassembly.db --config examples/assembly.json
    python3 -m molassembly.cli products list --db out/molassembly.db --layer 2 --min-score 0.7
    python3 -m molassembly.cli trace --db out/molassembly.db --id 123
    python3 -m molassembly.cli export --db out/molassembly.db --format sdf --out out/products.sdf
    python3 -m molassembly.cli stats --db out/molassembly.db
    python3 -m molassembly.cli demo --workdir demo_output
    python3 -m molassembly.cli assess --smiles "c1ccc(-c2ccncc2)cc1"
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path
from typing import Any, Sequence

from . import __version__
from .assembly import run_assembly
from .config import AssemblyConfig, CoreSpec, IngestConfig, PrepConfig, load_assembly_config
from .db import Database
from .examples import DEMO_FRAGMENT_NAMES, default_demo_config, write_examples
from .fragments import FragmentLibrary
from .models import Kind


# --------------------------------------------------------------------------- #
# 工具
# --------------------------------------------------------------------------- #
def _print_json(obj: Any) -> None:
    print(json.dumps(obj, ensure_ascii=False, indent=2, default=str))


def _open_db(path: str, *, create: bool = True) -> Database:
    return Database(path, create=create)


def _library_from_db(db: Database, *, site_config=None) -> FragmentLibrary:
    lib = FragmentLibrary(site_config=site_config)
    for frag in db.list_fragments(limit=None):
        lib._fragments[frag.fragment_id] = frag  # noqa: SLF001 - 同包内部组装
    return lib


def _load_library(args: argparse.Namespace, db: Database) -> FragmentLibrary:
    if getattr(args, "fragments", None):
        lib = FragmentLibrary.from_json(args.fragments)
    elif getattr(args, "fragments_dir", None):
        lib = FragmentLibrary.from_directory(args.fragments_dir)
    else:
        lib = _library_from_db(db)
    if len(lib) == 0:
        raise SystemExit("片段库为空：请先 `fragments import --json ...` 或 `fragments build --name ... --smiles ...`")
    return lib


def _table(rows: list[list[str]], headers: Sequence[str]) -> str:
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(str(cell)))
    lines = ["  ".join(str(h).ljust(widths[i]) for i, h in enumerate(headers))]
    lines.append("  ".join("-" * widths[i] for i in range(len(headers))))
    for row in rows:
        lines.append("  ".join(str(cell).ljust(widths[i]) for i, cell in enumerate(row)))
    return "\n".join(lines)


def _input_mol(args: argparse.Namespace):
    """从 CLI 的 --smiles / --mol / --molblock 参数构造分子（2D 输入自动 3D 化）。

    ``--molblock`` 接受“包含 molblock 的文件路径”，便于直接喂 RDKit 导出的结构块。
    """
    from rdkit import Chem

    from . import chem

    if getattr(args, "smiles", None):
        mol = Chem.MolFromSmiles(args.smiles)
        if mol is None:
            raise SystemExit(f"无法解析 SMILES：{args.smiles}")
        return chem.ensure_3d(mol)
    if getattr(args, "mol", None):
        return chem.load_mol(args.mol)
    if getattr(args, "molblock", None):
        return chem.load_molblock(Path(args.molblock).read_text(encoding="utf-8"))
    raise SystemExit("需要 --smiles / --mol / --molblock 之一")


def _progress_printer(enabled: bool):
    def printer(payload: dict) -> None:
        if not enabled:
            return
        event = payload.get("event")
        if event == "run_start":
            print(
                f"[运行] run_id={payload['run_id']} layers={payload['layers']} "
                f"片段数={payload['candidates']} workers={payload['workers']}"
            )
        elif event in ("phase_l", "phase_r"):
            phase = "L" if event == "phase_l" else "R"
            print(
                f"  Phase {phase} depth={payload['depth']}/{payload['layers']} "
                f"候选作业={payload['splice_jobs']} 唯一状态={payload['states']} "
                f"elapsed={payload['elapsed_sec']}s"
            )
        elif event == "assess_start":
            print(f"  评估阶段：{payload['states']} 个最终产物候选，workers={payload['workers']}")
        elif event == "assess_done":
            print(f"  评估完成：{payload['assessed']} 个，评估耗时 {payload['elapsed_sec']}s")
        elif event == "run_finish":
            print(
                f"[完成] 耗时={payload['elapsed_sec']}s 拼接作业={payload['splice_jobs']} "
                f"评估={payload['assessed']} 最终产物={payload['final_products']} "
                f"拒绝={payload['rejected']} 去重(库)={payload['dedupe_db']}"
            )

    return printer


# --------------------------------------------------------------------------- #
# 命令实现
# --------------------------------------------------------------------------- #
def cmd_init_db(args: argparse.Namespace) -> int:
    """初始化数据库文件与 schema（可重复执行，幂等）。"""
    with _open_db(args.db) as db:
        stats = db.stats()
    print(f"数据库已就绪：{args.db}")
    _print_json(stats)
    return 0


def cmd_fragments_import(args: argparse.Namespace) -> int:
    """从 fragments.json 或 .mol 目录导入片段到数据库（自动补 3D/位点）。"""
    if args.json:
        lib = FragmentLibrary.from_json(args.json)
    elif args.dir:
        lib = FragmentLibrary.from_directory(args.dir)
    else:
        print("错误: 需要 --json 或 --dir", file=sys.stderr)
        return 2
    db = _open_db(args.db)
    try:
        for frag in lib:
            db.upsert_fragment(frag)
        rows = [
            [f.fragment_id, f.name, f.smiles, str(len(f.sites)), str(f.props.get("n_site_classes", ""))]
            for f in lib
        ]
        print(f"已导入 {len(lib)} 个片段到 {args.db}")
        print(_table(rows, ["fragment_id", "name", "smiles", "sites", "site_classes"]))
    finally:
        db.close()
    return 0


def cmd_fragments_build(args: argparse.Namespace) -> int:
    """从 SMILES 构建单个片段并写入数据库（可指定显式位点）。"""
    from .config import SiteConfig

    lib = FragmentLibrary(
        site_config=SiteConfig(
            elements=tuple(x.strip() for x in args.site_elements.split(",") if x.strip()),
            include_methyl=bool(args.include_methyl_sites),
            allow_unsaturated_2h_as_1h=bool(args.allow_unsaturated_2h_as_1h),
        )
    )
    explicit = None
    if args.explicit_sites:
        explicit = []
        for pair in args.explicit_sites.split(";"):
            a, h = pair.split(",")
            explicit.append((int(a), int(h)))
    frag = lib.add_from_smiles(args.name, args.smiles, explicit_sites=explicit, fragment_id=args.id)
    db = _open_db(args.db)
    try:
        db.upsert_fragment(frag)
    finally:
        db.close()
    print(f"片段已写入：{frag.fragment_id}  name={frag.name}  smiles={frag.smiles}")
    print(f"  位点 {len(frag.sites)} 个（{frag.props.get('n_site_classes')} 类）：{[(s.atom_idx, s.h_idx, s.element) for s in frag.sites]}")
    return 0


def cmd_fragments_list(args: argparse.Namespace) -> int:
    """列出数据库中的片段库（表格或 JSON）。"""
    db = _open_db(args.db)
    try:
        frags = db.list_fragments(limit=None)
    finally:
        db.close()
    if args.json:
        _print_json([
            {
                "fragment_id": f.fragment_id, "name": f.name, "smiles": f.smiles,
                "inchi_key": f.inchi_key, "formula": f.formula, "n_atoms": f.n_atoms,
                "n_sites": len(f.sites), "source": f.source,
                "prep": f.props.get("prep", {}),
                "ingest_run_id": f.props.get("ingest_run_id", ""),
            }
            for f in frags
        ])
        return 0
    rows = []
    for f in frags:
        prep = f.props.get("prep") or {}
        method = str(prep.get("method") or "-")
        energy = prep.get("ff_energy_kcal") if method != "xtb" else prep.get("xtb_energy_eh")
        energy_text = f"{float(energy):.2f}" if isinstance(energy, (int, float)) else "-"
        rows.append([
            f.fragment_id, f.name, f.smiles, f.formula, str(len(f.sites)),
            f"{method}/{energy_text}", f.source[:24],
        ])
    print(f"共 {len(frags)} 个片段")
    print(_table(rows, ["fragment_id", "name", "smiles", "formula", "sites", "3D(method/energy)", "source"]))
    return 0


def cmd_fragments_show(args: argparse.Namespace) -> int:
    """查看单个片段的详细信息与位点列表。"""
    db = _open_db(args.db)
    try:
        frag = db.get_fragment(args.id)
    finally:
        db.close()
    if frag is None:
        print(f"错误：片段不存在 {args.id}", file=sys.stderr)
        return 1
    if args.json:
        _print_json({
            "fragment_id": frag.fragment_id, "name": frag.name, "smiles": frag.smiles,
            "inchi_key": frag.inchi_key, "formula": frag.formula, "source": frag.source,
            "sites": [
                {"atom_idx": s.atom_idx, "h_idx": s.h_idx, "element": s.element,
                 "heavy_degree": s.heavy_degree, "aromatic": s.aromatic,
                 "symmetry_rank": s.symmetry_rank}
                for s in frag.sites
            ],
            "prep": frag.props.get("prep", {}),
            "props": frag.props,
        })
        return 0
    print(f"fragment_id : {frag.fragment_id}")
    print(f"name        : {frag.name}")
    print(f"smiles      : {frag.smiles}")
    print(f"inchi_key   : {frag.inchi_key}")
    print(f"formula     : {frag.formula}   atoms={frag.n_atoms} (heavy={frag.n_heavy_atoms})")
    print(f"source      : {frag.source}")
    prep = frag.props.get("prep") or {}
    if prep:
        print("3D 优化     : " + ", ".join(f"{k}={v}" for k, v in prep.items() if k not in ("generated_at",)))
        print(f"generated_at: {prep.get('generated_at', '')}")
    rows = [
        [str(s.atom_idx), str(s.h_idx), s.element, str(s.heavy_degree),
         "yes" if s.aromatic else "no", str(s.symmetry_rank)]
        for s in frag.sites
    ]
    print("位点:")
    print(_table(rows, ["atom_idx", "h_idx", "element", "heavy_degree", "aromatic", "sym_rank"]))
    return 0


def cmd_fragments_delete(args: argparse.Namespace) -> int:
    """按 fragment_id 删除数据库中的片段。"""
    db = _open_db(args.db)
    try:
        ok = db.delete_fragment(args.id)
    finally:
        db.close()
    print("已删除" if ok else "未找到该片段")
    return 0 if ok else 1


def cmd_fragments_export(args: argparse.Namespace) -> int:
    """把数据库中的片段注册表导出回 fragments.json（import 的反向操作）。"""
    db = _open_db(args.db, create=False)
    try:
        library = _library_from_db(db)
    finally:
        db.close()
    if not len(library):
        print(f"错误：数据库中没有片段：{args.db}", file=sys.stderr)
        return 1
    if args.ids:
        wanted = {x.strip() for x in args.ids.split(",") if x.strip()}
        missing = wanted - set(library.ids())
        if missing:
            print(f"错误：片段不存在：{sorted(missing)}", file=sys.stderr)
            return 1
        library = type(library)([library.get(fid) for fid in wanted])  # type: ignore[arg-type]
    library.save_json(args.out)
    print(f"已导出 {len(library)} 个片段 -> {args.out}")
    return 0


def cmd_fragments_validate(args: argparse.Namespace) -> int:
    """校验数据库中的片段能否用于组合（组分/3D/位点数量/核心与端基可用性）。"""
    from rdkit import Chem

    from . import chem

    db = _open_db(args.db, create=False)
    try:
        library = _library_from_db(db)
    finally:
        db.close()
    if not len(library):
        print(f"错误：数据库中没有片段：{args.db}", file=sys.stderr)
        return 1

    rows: list[list[str]] = []
    payload: list[dict] = []
    invalid = 0
    for frag in library:
        warnings: list[str] = []
        try:
            mol = chem.load_molblock(frag.molblock)
            n_components = len(Chem.GetMolFrags(mol))
            has_3d = chem.has_3d_conformer(mol)
        except Exception as exc:  # noqa: BLE001
            rows.append([frag.fragment_id, frag.name, "解析失败", "-", "-", "-", "-", "-", "-", str(exc)[:40]])
            payload.append({"fragment_id": frag.fragment_id, "name": frag.name, "valid": False,
                            "errors": [f"molblock 解析失败: {exc}"]})
            invalid += 1
            continue
        n_sites = len(frag.sites)
        n_classes = len(chem.unique_site_classes(frag.sites)) if frag.sites else 0
        core_ok = n_sites >= 2
        inner_ok = n_sites >= 2
        terminal_ok = n_sites >= 1
        if n_components != 1:
            warnings.append("多组分/盐")
        if not has_3d:
            warnings.append("无3D")
        if n_sites == 0:
            warnings.append("无X-H位点→不可用")
        if not core_ok:
            warnings.append("不能作核心")
        elif not terminal_ok:
            warnings.append("不能作端基")
        is_valid = n_sites >= 1 and n_components == 1
        if not is_valid:
            invalid += 1
        rows.append([
            frag.fragment_id, frag.name, frag.smiles[:28], str(n_sites), str(n_classes),
            str(n_components), "是" if has_3d else "否",
            "是" if core_ok else "否", "是" if inner_ok else "否", "是" if terminal_ok else "否",
            ",".join(warnings) or "OK",
        ])
        payload.append({
            "fragment_id": frag.fragment_id, "name": frag.name, "smiles": frag.smiles,
            "n_sites": n_sites, "n_site_classes": n_classes, "n_components": n_components,
            "has_3d": has_3d, "usable_as_core": core_ok, "usable_as_inner": inner_ok,
            "usable_as_terminal": terminal_ok, "valid": is_valid, "warnings": warnings,
        })

    if args.json:
        _print_json({"n_fragments": len(library), "n_invalid": invalid, "fragments": payload})
    else:
        print(f"片段校验：共 {len(library)} 个，问题片段 {invalid} 个")
        print(_table(rows, [
            "fragment_id", "name", "smiles", "sites", "classes", "components",
            "3D", "core", "inner", "terminal", "说明",
        ]))
    if args.strict and invalid:
        return 1
    return 0


def _ingest_progress_printer(enabled: bool):
    """CSV 导入流水线进度打印。"""

    def printer(payload: dict) -> None:
        if not enabled:
            return
        event = payload.get("event")
        if event == "ingest_start":
            print(f"[导入] run_id={payload['run_id']} csv={payload['csv']} 行数={payload['n_rows']}")
        elif event == "validated":
            print(f"  校验完成：{payload['validated']} 行通过")
        elif event == "deduped":
            print(f"  去重完成：重复/已存在 {payload['duplicate']} 行；待获取 3D {payload['to_prepare']} 行")
        elif event == "prep_progress":
            tail = f" ({str(payload.get('error'))[:80]})" if not payload.get("ok") else ""
            print(
                f"  [{payload['done']}/{payload['total']}] {payload['smiles']} -> "
                f"{payload['method'] or ('FAILED' if not payload.get('ok') else '')}{tail}"
            )
        elif event == "ingest_finish":
            print(
                f"[完成] 新增 {payload['added']} / 重复 {payload['duplicates']} / "
                f"失败 {payload['failed']} / 跳过 {payload['skipped']}，用时 {payload['elapsed_sec']}s"
            )

    return printer


def cmd_fragments_ingest(args: argparse.Namespace) -> int:
    """从 CSV 增量导入片段：校验 → 数据库去重 → 3D 获取（力场+可选 xTB）→ 入库。"""
    from .pipeline import FragmentIngestor

    prep_cfg = PrepConfig(
        method=args.method,
        ff=args.ff,
        seed=args.seed,
        xtb_bin=args.xtb_bin,
        xtb_gfn=args.xtb_gfn,
        xtb_extra_args=tuple(args.xtb_args.split()) if args.xtb_args else (),
        require_xtb=args.require_xtb,
        n_workers=args.workers,
    )
    config = IngestConfig(
        smiles_col=args.smiles_col,
        name_col=args.name_col,
        id_col=args.id_col,
        limit=args.limit,
        dry_run=args.dry_run,
        overwrite=args.overwrite,
        report_json=args.report_json,
        prep=prep_cfg,
    )
    from . import prep as prep_mod

    if args.method in ("auto", "xtb"):
        if prep_mod.xtb_available(args.xtb_bin):
            print(f"[xTB] 检测到 {args.xtb_bin}，版本 {prep_mod.xtb_version(args.xtb_bin) or '?'}（GFN{args.xtb_gfn}）")
        else:
            hint = "将直接失败" if args.require_xtb else "将回退为力场优化（MMFF/UFF）"
            print(f"[xTB] 未检测到 {args.xtb_bin!r}：{hint}")
    db = _open_db(args.db)
    try:
        from .config import SiteConfig

        site_config = SiteConfig(
            elements=tuple(x.strip() for x in args.site_elements.split(",") if x.strip()),
            include_methyl=bool(args.include_methyl_sites),
            allow_unsaturated_2h_as_1h=bool(args.allow_unsaturated_2h_as_1h),
        )
        config.site_elements = tuple(site_config.elements)
        config.include_methyl = bool(site_config.include_methyl)
        config.allow_unsaturated_2h_as_1h = bool(site_config.allow_unsaturated_2h_as_1h)
        library = _library_from_db(db, site_config=site_config)
        report = FragmentIngestor(db, config, library=library).run(
            args.csv, progress=_ingest_progress_printer(not args.quiet)
        )
    finally:
        db.close()

    print(f"\n导入报告 run_id={report.run_id}")
    print(
        f"  总行数 {report.n_rows} | 新增 {report.added} | 重复 {report.duplicates} | "
        f"失败 {report.failed} | 跳过 {report.skipped}"
    )
    if report.prep_summary:
        print(f"  3D 优化方法分布：{report.prep_summary}")
    rows = report.rows[:40]
    table_rows = [
        [
            str(r.row_index), r.state, r.fragment_id or "-", r.name,
            (r.smiles or r.smiles_input)[:36], r.method or "-",
            f"{r.energy:.4f}" if r.energy is not None else "-",
            (r.error or "")[:40],
        ]
        for r in rows
    ]
    if table_rows:
        print(_table(table_rows, ["row", "state", "fragment_id", "name", "smiles", "method", "energy", "error"]))
    if len(report.rows) > len(rows):
        print(f"… 其余 {len(report.rows) - len(rows)} 行见 fragment_ingest_rows / --json 报告")
    if args.fail_on_error and report.failed:
        return 1
    return 0


def cmd_fragments_ingest_log(args: argparse.Namespace) -> int:
    """查看某次 CSV 导入的逐行状态机记录（fragment_ingest_rows）。"""
    db = _open_db(args.db, create=False)
    try:
        rows = db.list_ingest_rows(args.run_id, state=args.state)
    finally:
        db.close()
    if args.json:
        _print_json(rows)
        return 0
    table = [
        [
            str(r["row_index"]), r["state"], r["fragment_id"] or "-", r["name"],
            (r["smiles"] or r["smiles_input"])[:38], r["method"] or "-",
            f"{r['energy']:.4f}" if r["energy"] is not None else "-",
            (r["error"] or "")[:36],
        ]
        for r in rows
    ]
    print(_table(table, ["row", "state", "fragment_id", "name", "smiles", "method", "energy", "error"]))
    return 0


def _db_fragments_for_core(db) -> list:
    return db.list_fragments(limit=None)


def cmd_core_suggest(args: argparse.Namespace) -> int:
    """从片段库中按策略推荐可用于组合的核心片段（不提供 core CSV 时使用）。"""
    from . import core

    db = _open_db(args.db, create=False)
    try:
        fragments = _db_fragments_for_core(db)
    finally:
        db.close()
    ranked = core.rank_core_candidates(fragments, strategy=args.strategy, top=args.top)
    if args.json:
        _print_json({"n_candidates": len(ranked), "candidates": [c.to_dict() for c in ranked]})
        return 0 if ranked else 1
    if not ranked:
        print("没有满足条件的核心候选（需要 >=2 个 X–H 位点）", file=sys.stderr)
        return 1
    rows = []
    for i, c in enumerate(ranked, 1):
        rows.append([
            str(i), c.fragment_id, c.name, c.smiles[:32], str(c.n_sites), str(c.n_site_classes),
            str(c.n_aromatic_rings), str(c.rotatable_bonds), f"{c.mw:.1f}", f"{c.score:.3f}",
            ",".join(c.reasons[:4]),
        ])
    print(f"core 候选（strategy={args.strategy}）：")
    print(_table(rows, ["#", "fragment_id", "name", "smiles", "sites", "classes", "arom_rings", "rot_bonds", "mw", "score", "reasons"]))
    return 0


def cmd_core_extract(args: argparse.Namespace) -> int:
    """从片段库自动提取核心并生成可直接用于 assembly 的 JSON 配置。"""
    from . import core

    db = _open_db(args.db, create=False)
    try:
        fragments = _db_fragments_for_core(db)
    finally:
        db.close()
    candidate = core.pick_core(fragments, strategy=args.strategy)
    fragment_ids = None
    if args.fragment_ids and args.fragment_ids.strip().lower() != "all":
        fragment_ids = [x.strip() for x in args.fragment_ids.split(",") if x.strip()]
    path = core.write_core_config(
        candidate,
        args.out,
        fragment_ids=fragment_ids,
        layers=args.layers,
        core_id=args.core_id,
    )
    if args.json:
        _print_json(
            {
                "chosen": candidate.to_dict(),
                "config_path": str(path),
                "fragment_ids": fragment_ids,
                "layers": args.layers,
            }
        )
    else:
        print(f"已选择核心：{candidate.fragment_id}  name={candidate.name}  smiles={candidate.smiles}")
        print(f"  特征：{', '.join(candidate.reasons)}；score={candidate.score:.3f}")
        print(f"  组合配置已写入：{path}")
        print(f"  下一步：python3 -m molassembly.cli assembly run --db <db> --config {path}")
    return 0


def _config_from_args(args: argparse.Namespace, library: FragmentLibrary) -> AssemblyConfig:
    if args.config:
        config = load_assembly_config(args.config)
    else:
        units = [u.strip() for u in args.core_units.split(",") if u.strip()] if args.core_units else []
        if not units:
            units = [next(iter(library.ids()))]
        joins = []
        if len(units) == 2:
            a, b = (args.core_joins or "0,0").split(",")
            joins = [(int(a), int(b))]
        config = AssemblyConfig(
            core=CoreSpec(core_id="cli-core", units=units, joins=joins),
            layers=int(args.layers) if args.layers is not None else 2,
        )
    # CLI 覆盖：--core-open-sites 指定左右臂开放位点序号
    core_open = getattr(args, "core_open_sites", None)
    if core_open:
        parts = [x.strip() for x in str(core_open).split(",") if x.strip()]
        if len(parts) != 2:
            raise ValueError("--core-open-sites 需要两个整数序号，如 1,2")
        config.core.open_sites = [int(x) for x in parts]

    # CLI 覆盖：--core-units 显式指定时覆盖配置文件中的 core
    if getattr(args, "core_units", None):
        units = [u.strip() for u in str(args.core_units).split(",") if u.strip()]
        if units:
            if len(units) not in (1, 2):
                raise ValueError("--core-units 只支持 1 或 2 个片段 id")
            config.core.units = units
            config.core.joins = []
            if len(units) == 2:
                a, b = (args.core_joins or "0,0").split(",")
                config.core.joins = [(int(a), int(b))]
    # CLI 覆盖
    if args.layers is not None:
        config.layers = int(args.layers)
    if args.workers is not None:
        config.n_workers = int(args.workers)
    if args.fragment_ids:
        config.fragment_ids = [x.strip() for x in args.fragment_ids.split(",") if x.strip()]
    if args.max_products is not None:
        config.max_products = int(args.max_products)
    if args.max_states is not None:
        config.max_states_per_layer = int(args.max_states)
    if args.relax:
        config.assess.relax = True
    if getattr(args, "assess_intermediates", False):
        config.assess_intermediates = True
    if getattr(args, "symmetric", False):
        config.symmetric = True
    if getattr(args, "xtb_opt", False):
        config.xtb_filter.enabled = True
    if getattr(args, "xtb_bin", None):
        config.xtb_filter.xtb_bin = str(args.xtb_bin)
    if getattr(args, "xtb_gfn", None) is not None:
        config.xtb_filter.gfn = str(args.xtb_gfn)
    if getattr(args, "xtb_dihedral_max", None) is not None:
        config.xtb_filter.max_dihedral_deg = float(args.xtb_dihedral_max)
    if getattr(args, "xtb_timeout", None) is not None:
        config.xtb_filter.timeout_sec = float(args.xtb_timeout)
    if args.growth_strategy:
        config.growth_site_strategy = args.growth_strategy
    if args.torsion_samples is not None:
        config.splice.torsion_samples = int(args.torsion_samples)
    return config


def cmd_assembly_run(args: argparse.Namespace) -> int:
    """执行 core 逐层组合（加载片段库/配置，调用并行组合引擎）。"""
    db = _open_db(args.db)
    try:
        library = _load_library(args, db)
        if getattr(args, "core_units", None) and str(args.core_units).strip().lower() == "auto":
            from . import core

            candidate = core.pick_core(library.fragments, strategy=getattr(args, "auto_core_strategy", "auto"))
            print(
                f"[auto-core] 选择 {candidate.fragment_id}（{candidate.name}）"
                f" sites={candidate.n_sites} aromatic_rings={candidate.n_aromatic_rings}"
                f" score={candidate.score:.3f}"
            )
            args.core_units = candidate.fragment_id
        config = _config_from_args(args, library)
        result = run_assembly(db, library, config, progress=_progress_printer(not args.quiet))
    finally:
        db.close()
    if not result.ok:
        print(f"组合失败：{result.error}", file=sys.stderr)
        return 1
    print(f"\nrun_id: {result.run_id}")
    _print_json({k: v for k, v in result.stats.items() if k not in ("phase_l", "phase_r")})
    if result.final_product_ids:
        print(f"最终产物 id 示例: {result.final_product_ids[:10]}")
    return 0


def cmd_products_list(args: argparse.Namespace) -> int:
    """按 kind/layer/status/分数等条件查询产物（分页/排序）。"""
    db = _open_db(args.db)
    try:
        filters: dict[str, Any] = {}
        if args.kind and args.kind != "all":
            filters["kind"] = args.kind
        if args.layer is not None:
            filters["layer"] = int(args.layer)
        if args.status:
            filters["status"] = args.status
        if args.min_score is not None:
            filters["min_score"] = float(args.min_score)
        if args.max_score is not None:
            filters["max_score"] = float(args.max_score)
        if args.formula:
            filters["formula"] = args.formula
        if args.inchi_key:
            filters["inchi_key"] = args.inchi_key
        records = db.list_products(
            limit=int(args.limit), offset=int(args.offset),
            order_by=args.order_by, descending=args.descending, **filters,
        )
    finally:
        db.close()
    if args.json:
        _print_json([
            {
                "product_id": r.product_id, "kind": r.kind, "layer": r.layer,
                "smiles": r.smiles, "inchi_key": r.inchi_key, "formula": r.formula,
                "mw": round(r.mw, 2), "status": r.status,
                "score_total": round(r.total_score, 4),
                "scores": r.assessment.scores if r.assessment else {},
                "flags": r.assessment.flags if r.assessment else [],
            }
            for r in records
        ])
        return 0
    rows = [
        [str(r.product_id), r.kind, str(r.layer), r.status, f"{r.total_score:.3f}",
         r.formula, r.smiles[:46]]
        for r in records
    ]
    print(f"共返回 {len(records)} 条（limit={args.limit}, offset={args.offset}）")
    print(_table(rows, ["id", "kind", "layer", "status", "score", "formula", "smiles"]))
    return 0


def cmd_products_show(args: argparse.Namespace) -> int:
    """查看单个产物节点的评估、原子来源与元数据。"""
    db = _open_db(args.db)
    try:
        rec = db.get_product(args.id)
    finally:
        db.close()
    if rec is None:
        print(f"错误：产物不存在 {args.id}", file=sys.stderr)
        return 1
    if args.json:
        _print_json({
            "product_id": rec.product_id, "run_id": rec.run_id, "kind": rec.kind,
            "layer": rec.layer, "depth_l": rec.depth_l, "depth_r": rec.depth_r,
            "parent_id": rec.parent_id, "fragment_id": rec.fragment_id,
            "seed_fragment_ids": rec.seed_fragment_ids, "smiles": rec.smiles,
            "inchi_key": rec.inchi_key, "formula": rec.formula, "mw": rec.mw,
            "n_atoms": rec.n_atoms, "status": rec.status,
            "assessment": rec.assessment.to_dict() if rec.assessment else None,
            "atom_sources": [
                {"atom_idx": i, "fragment_id": s.fragment_id, "frag_atom_idx": s.frag_atom_idx}
                for i, s in enumerate(rec.atom_sources)
            ],
            "open_sites": [
                {"atom_idx": s.atom_idx, "h_idx": s.h_idx, "side": s.side} for s in rec.open_sites
            ],
        })
        return 0
    print(f"product_id : {rec.product_id}")
    print(f"kind/layer : {rec.kind} / {rec.layer} (depth_l={rec.depth_l}, depth_r={rec.depth_r})")
    print(f"parent_id  : {rec.parent_id}   fragment_id: {rec.fragment_id}")
    print(f"smiles     : {rec.smiles}")
    print(f"inchi_key  : {rec.inchi_key}")
    print(f"formula    : {rec.formula}   mw={rec.mw:.2f}   atoms={rec.n_atoms}")
    print(f"status     : {rec.status}")
    if rec.assessment is not None:
        print("scores     : " + ", ".join(f"{k}={v:.3f}" for k, v in rec.assessment.scores.items()))
        print("flags      : " + (", ".join(rec.assessment.flags) or "无"))
    print(f"atom_sources: {len(rec.atom_sources)} atoms（使用 `trace --atom` 追溯单原子）")
    return 0


def cmd_products_update(args: argparse.Namespace) -> int:
    """更新产物节点的状态（人工复核用）。"""
    db = _open_db(args.db)
    try:
        ok = db.update_product(args.id, status=args.status)
    finally:
        db.close()
    print("已更新" if ok else "未找到该产物")
    return 0 if ok else 1


def cmd_products_delete(args: argparse.Namespace) -> int:
    """删除产物节点（默认级联删除其后代装配节点）。"""
    db = _open_db(args.db)
    try:
        n = db.delete_product(args.id, cascade=not args.no_cascade)
    finally:
        db.close()
    print(f"已删除 {n} 个节点")
    return 0


def cmd_trace(args: argparse.Namespace) -> int:
    """展示装配链/原子来源/后代树，并可回放重建校验与导出单分子 SDF。"""
    from . import provenance

    db = _open_db(args.db)
    try:
        library = _library_from_db(db)
        if args.atom is not None:
            print(provenance.trace_atom(db, args.id, args.atom))
            return 0
        if args.tree:
            print(provenance.format_children_tree(db, args.id, library=library, max_depth=args.max_depth))
            return 0
        print(provenance.format_lineage(db, args.id, library))
        if args.verify:
            report = provenance.verify_provenance(db, library, args.id)
            print("\n[回放重建校验]")
            _print_json(report)
        if args.sdf:
            rec = db.get_product(args.id)
            if rec is None:
                print(f"错误：产物不存在 {args.id}", file=sys.stderr)
                return 1
            n = provenance.export_sdf_records([rec], args.sdf)
            print(f"\n已导出 SDF：{args.sdf}（{n} 条）")
    finally:
        db.close()
    return 0


def cmd_export(args: argparse.Namespace) -> int:
    """将产物导出为 SDF/CSV/JSONL（默认仅最终产物）。"""
    from . import provenance

    fmt = args.format.lower()
    db = _open_db(args.db)
    try:
        filters: dict[str, Any] = {}
        if args.kind and args.kind != "all":
            filters["kind"] = args.kind
        if args.layer is not None:
            filters["layer"] = int(args.layer)
        if args.status:
            filters["status"] = args.status
        if args.min_score is not None:
            filters["min_score"] = float(args.min_score)
        if fmt == "sdf":
            n = provenance.export_sdf(db, args.out, filters=filters or None, atom_maps=not args.no_atom_maps)
        elif fmt == "csv":
            n = provenance.export_csv(db, args.out, filters=filters or None)
        elif fmt == "jsonl":
            n = provenance.export_jsonl(db, args.out, filters=filters or None, include_molblock=args.include_molblock)
        else:
            raise SystemExit(f"不支持的格式：{fmt}（sdf/csv/jsonl）")
    finally:
        db.close()
    print(f"已导出 {n} 条记录 -> {args.out}")
    return 0


def cmd_stats(args: argparse.Namespace) -> int:
    """数据库统计（节点/片段/运行/分数分布）与最近运行列表。"""
    db = _open_db(args.db)
    try:
        stats = db.stats()
        runs = db.list_runs(limit=args.runs)
    finally:
        db.close()
    if args.json:
        _print_json({"stats": stats, "runs": runs})
        return 0
    print(f"数据库：{args.db}")
    print(f"  节点总数: {stats.get('total')}  片段数: {stats.get('n_fragments')}  运行数: {stats.get('n_runs')}")
    print(f"  按类型: {stats.get('by_kind')}")
    print(f"  按状态: {stats.get('by_status')}")
    if stats.get("by_layer"):
        print(f"  按层: {stats.get('by_layer')}")
    print(f"  最高分: {stats.get('max_score')}  平均分: {stats.get('avg_score')}")
    if runs:
        rows = [
            [r["run_id"], r["status"], r["started_at"], str(r["stats"].get("final_products", "-")),
             str(r["stats"].get("elapsed_sec", "-"))]
            for r in runs
        ]
        print("\n最近运行:")
        print(_table(rows, ["run_id", "status", "started_at", "final_products", "elapsed_sec"]))
    return 0


def cmd_assess(args: argparse.Namespace) -> int:
    from . import assess
    from .config import AssessConfig

    try:
        mol = _input_mol(args)
    except SystemExit:
        print("错误：需要 --smiles 或 --mol 或 --molblock", file=sys.stderr)
        return 2
    cfg = AssessConfig(relax=args.relax)
    result = assess.assess_molecule(mol, cfg)
    if args.json:
        _print_json(result.to_dict())
    else:
        print(f"status : {result.status}")
        print("scores : " + ", ".join(f"{k}={v:.3f}" for k, v in result.scores.items()))
        print("flags  : " + (", ".join(result.flags) or "无"))
        print("hard   : " + (", ".join(result.hard_failures) or "无"))
        for key in sorted(result.metrics):
            print(f"  {key:24s} {result.metrics[key]:.4f}")
    return 0


def cmd_dedupe(args: argparse.Namespace) -> int:
    """查询给定分子是否已存在于数据库（去重检查，找到返回 0）。"""
    from . import chem

    try:
        mol = _input_mol(args)
    except SystemExit:
        print("错误：需要 --smiles 或 --mol", file=sys.stderr)
        return 2
    props = chem.mol_properties(mol)
    with _open_db(args.db) as db:
        rec = db.get_product_by_inchi_key(str(props["inchi_key"]), kind=None)
    found = rec is not None
    if args.json:
        _print_json({
            "exists": found,
            "inchi_key": props["inchi_key"],
            "smiles": props["smiles"],
            "product_id": rec.product_id if rec else None,
            "kind": rec.kind if rec else None,
            "layer": rec.layer if rec else None,
        })
    else:
        print(f"InChIKey: {props['inchi_key']}")
        print(f"SMILES   : {props['smiles']}")
        if found:
            print(f"已存在 -> product_id={rec.product_id} kind={rec.kind} layer={rec.layer} status={rec.status}")
        else:
            print("数据库中不存在该分子")
    return 0 if found else 1


def cmd_identify(args: argparse.Namespace) -> int:
    """计算分子的多套唯一标识 / 多种去重语义下的键。"""
    from . import identity

    try:
        mol = _input_mol(args)
    except SystemExit:
        print("错误：需要 --smiles / --mol / --molblock 之一", file=sys.stderr)
        return 2

    describe = identity.describe(mol)
    if args.mode:
        key = identity.dedupe_key(mol, args.mode)
        if args.json:
            _print_json({"mode": args.mode, "key": key, "describe": describe})
        else:
            print(key)
        return 0 if key else 1

    keys = identity.identity_keys(mol)
    compare_payload: dict[str, Any] | None = None
    compare_mol = None
    if args.compare_smiles or args.compare_mol:
        from . import chem as _chem

        if args.compare_smiles:
            from rdkit import Chem as _Chem

            cm = _Chem.MolFromSmiles(args.compare_smiles)
            if cm is None:
                print(f"错误：无法解析 --compare-smiles：{args.compare_smiles}", file=sys.stderr)
                return 2
            compare_mol = _chem.ensure_3d(cm)
        else:
            compare_mol = _chem.load_mol(args.compare_mol)
        compare_payload = {}
        for mode in identity.DEDUPE_MODES:
            ka = identity.dedupe_key(mol, mode)
            kb = identity.dedupe_key(compare_mol, mode)
            compare_payload[mode] = {"same": bool(ka) and ka == kb, "a": ka, "b": kb}

    if args.json:
        payload: dict[str, Any] = {"describe": describe, "keys": keys}
        if compare_payload is not None:
            payload["compare"] = compare_payload
        _print_json(payload)
        return 0

    print("分子描述:")
    for key, value in describe.items():
        print(f"  {key:12s} {value}")
    print("\n多套唯一标识:")
    for key, value in keys.items():
        shown = value if len(value) <= 96 else value[:93] + "..."
        print(f"  {key:26s} {shown}")
    if compare_payload is not None:
        print("\n按不同语义判断是否为同一分子:")
        rows = []
        for mode, info in compare_payload.items():
            rows.append([mode, "是" if info["same"] else "否", identity.DEDUPE_MODES[mode]])
        print(_table(rows, ["mode", "same", "说明"]))
    return 0


def cmd_runs_list(args: argparse.Namespace) -> int:
    """列出最近组合运行记录。"""
    db = _open_db(args.db)
    try:
        runs = db.list_runs(limit=int(args.limit))
    finally:
        db.close()
    if args.json:
        _print_json(runs)
        return 0
    rows = [
        [r["run_id"], r["status"], r["started_at"], str(r["stats"].get("final_products", "-")),
         str(r["stats"].get("splice_jobs", "-")), str(r["stats"].get("elapsed_sec", "-"))]
        for r in runs
    ]
    print(_table(rows, ["run_id", "status", "started_at", "final_products", "splice_jobs", "elapsed_sec"]))
    return 0


def cmd_runs_show(args: argparse.Namespace) -> int:
    """查看单次运行记录的配置与统计。"""
    db = _open_db(args.db)
    try:
        run = db.get_run(args.run_id)
    finally:
        db.close()
    if run is None:
        print(f"错误：运行不存在 {args.run_id}", file=sys.stderr)
        return 1
    _print_json(run)
    return 0


# --------------------------------------------------------------------------- #
# demo
# --------------------------------------------------------------------------- #
def cmd_demo(args: argparse.Namespace) -> int:
    """一键演示：生成片段 → 建库 → 两层组合 → 查询/追溯/导出。"""
    workdir = Path(args.workdir)
    if workdir.exists() and any(workdir.iterdir()):
        if not args.force:
            print(f"目录非空：{workdir}；使用 --force 覆盖或换 --workdir", file=sys.stderr)
            return 2
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    print("=" * 78)
    print(f"molassembly v{__version__} 端到端演示  workdir={workdir}")
    print("=" * 78)
    paths = write_examples(workdir)
    db_path = workdir / "molassembly.db"
    db = Database(db_path)
    try:
        library = FragmentLibrary.from_json(paths["fragments_json"])
        for frag in library:
            db.upsert_fragment(frag)
        names = set(DEMO_FRAGMENT_NAMES)
        demo_ids = [f.fragment_id for f in library if f.name in names] or library.ids()
        config = default_demo_config(demo_ids, layers=int(args.layers), n_workers=int(args.workers))
        config.max_products = args.max_products
        if args.relax:
            config.assess.relax = True
        print(f"\n[1/5] 片段库：{len(library)} 个片段（demo 使用 {len(demo_ids)} 个）")
        print(_table(
            [[f.fragment_id, f.name, f.smiles, str(len(f.sites))] for f in library],
            ["fragment_id", "name", "smiles", "sites"],
        ))

        print(f"\n[2/5] 组合：core={config.core.units} layers={config.layers} workers={config.n_workers or 'auto'}")
        result = run_assembly(db, library, config, progress=_progress_printer(not args.quiet))
        if not result.ok:
            print(f"组合失败：{result.error}", file=sys.stderr)
            return 1

        print("\n[3/5] 数据库统计")
        stats = db.stats()
        print(f"  节点总数={stats['total']}  片段={stats['n_fragments']}  运行={stats['n_runs']}")
        print(f"  按类型={stats['by_kind']}")
        print(f"  按状态={stats['by_status']}")
        print(f"  按层={stats['by_layer']}")

        print("\n[4/5] 产物 Top 5（按总分）")
        top = db.list_products(kind=Kind.PRODUCT.value, limit=5, order_by="score_total", descending=True)
        rows = [
            [str(r.product_id), f"{r.total_score:.3f}", r.status, r.formula, r.smiles[:52]]
            for r in top
        ]
        print(_table(rows, ["id", "score", "status", "formula", "smiles"]))

        print("\n[5/5] 可追溯性校验与导出")
        from . import provenance

        if top:
            pid = int(top[0].product_id)
            print(provenance.format_lineage(db, pid, library))
            report = provenance.verify_provenance(db, library, pid)
            print(f"\n回放重建校验：{'通过' if report['ok'] else '失败'} {report.get('errors') or ''}")
            replay = provenance.replay_product(db, library, pid)
            print(f"回放 InChIKey 一致：{replay.ok and replay.final_inchi_key == top[0].inchi_key}")
            svg = provenance.depict_provenance_svg(top[0])
            (workdir / "top_product.svg").write_text(svg, encoding="utf-8")
        n_sdf = provenance.export_sdf(db, workdir / "products.sdf")
        n_csv = provenance.export_csv(db, workdir / "products.csv")
        n_jsonl = provenance.export_jsonl(db, workdir / "products.jsonl")
        print(f"导出：products.sdf({n_sdf}) / products.csv({n_csv}) / products.jsonl({n_jsonl})")
    finally:
        db.close()

    print("\n" + "=" * 78)
    print(f"演示完成，产物文件在 {workdir}/")
    print("=" * 78)
    return 0


# --------------------------------------------------------------------------- #
# argparse
# --------------------------------------------------------------------------- #
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="molassembly",
        description="core 逐层 3D 分子组合 + SQLite 去重 + 结构评估 + 片段级可追溯",
    )
    parser.add_argument("--version", action="version", version=f"molassembly {__version__}")
    parser.add_argument("--verbose", action="store_true", help="异常时打印完整 traceback")
    sub = parser.add_subparsers(dest="command", required=True)

    def add_db(p: argparse.ArgumentParser, default: str = "molassembly.db") -> None:
        p.add_argument("--db", default=default, help=f"SQLite 数据库路径（默认 {default}）")

    # init-db
    p = sub.add_parser("init-db", help="初始化数据库")
    add_db(p)
    p.set_defaults(func=cmd_init_db)

    # fragments
    p = sub.add_parser("fragments", help="片段库管理")
    fsub = p.add_subparsers(dest="frag_cmd", required=True)
    p_imp = fsub.add_parser("import", help="从 JSON/目录导入片段")
    add_db(p_imp)
    p_imp.add_argument("--json", help="fragments.json 路径")
    p_imp.add_argument("--dir", help=".mol 文件目录")
    p_imp.set_defaults(func=cmd_fragments_import)
    p_build = fsub.add_parser("build", help="从 SMILES 构建片段")
    add_db(p_build)
    p_build.add_argument("--name", required=True)
    p_build.add_argument("--smiles", required=True)
    p_build.add_argument("--id", default=None, help="自定义 fragment_id")
    p_build.add_argument("--explicit-sites", default=None, help="显式位点，如 '0,6;1,7'")
    p_build.add_argument("--site-elements", default="C",
                         help="允许作为结合位点的元素，逗号分隔（默认仅 C）")
    p_build.add_argument("--include-methyl-sites", action="store_true",
                         help="把甲基 CH3 也作为结合位点（默认排除）")
    p_build.add_argument("--allow-unsaturated-2h-as-1h", dest="allow_unsaturated_2h_as_1h",
                         action="store_true", default=True,
                         help="把 =CH2 当作 1H 单键位点（默认开启）")
    p_build.add_argument("--no-allow-unsaturated-2h-as-1h", dest="allow_unsaturated_2h_as_1h",
                         action="store_false", help="恢复旧规则：排除 =CH2 位点")
    p_build.set_defaults(func=cmd_fragments_build)
    p_list = fsub.add_parser("list", help="列出片段")
    add_db(p_list)
    p_list.add_argument("--json", action="store_true")
    p_list.set_defaults(func=cmd_fragments_list)
    p_show = fsub.add_parser("show", help="查看片段详情")
    add_db(p_show)
    p_show.add_argument("--id", required=True)
    p_show.add_argument("--json", action="store_true")
    p_show.set_defaults(func=cmd_fragments_show)
    p_del = fsub.add_parser("delete", help="删除片段")
    add_db(p_del)
    p_del.add_argument("--id", required=True)
    p_del.set_defaults(func=cmd_fragments_delete)
    p_export = fsub.add_parser("export", help="把数据库片段注册表导出为 JSON")
    add_db(p_export)
    p_export.add_argument("--out", required=True, help="输出 fragments.json 路径")
    p_export.add_argument("--ids", default=None, help="只导出指定 fragment_id（逗号分隔）")
    p_export.set_defaults(func=cmd_fragments_export)
    p_validate = fsub.add_parser("validate", help="校验片段是否可用于组合")
    add_db(p_validate)
    p_validate.add_argument("--json", action="store_true")
    p_validate.add_argument("--strict", action="store_true", help="存在无效片段时返回退出码 1")
    p_validate.set_defaults(func=cmd_fragments_validate)
    p_ingest = fsub.add_parser(
        "ingest", help="从 CSV 增量导入片段（状态机：校验→去重→3D优化(FF/xTB)→入库）"
    )
    add_db(p_ingest)
    p_ingest.add_argument("--csv", required=True, help="CSV 文件（至少含 smiles 列）")
    p_ingest.add_argument("--smiles-col", default="smiles", help="SMILES 列名（默认 smiles）")
    p_ingest.add_argument("--name-col", default="name", help="名称列名（默认 name，可缺省）")
    p_ingest.add_argument("--id-col", default="", help="可选：fragment_id 列名")
    p_ingest.add_argument("--site-elements", default="C",
                          help="允许作为结合位点的元素，逗号分隔（默认仅 C）")
    p_ingest.add_argument("--include-methyl-sites", action="store_true",
                          help="把甲基 CH3 也作为结合位点（默认排除；用户规则：甲基不成键）")
    p_ingest.add_argument("--allow-unsaturated-2h-as-1h", dest="allow_unsaturated_2h_as_1h",
                          action="store_true", default=True,
                          help="把 =CH2 当作 1H 单键位点（默认开启）")
    p_ingest.add_argument("--no-allow-unsaturated-2h-as-1h", dest="allow_unsaturated_2h_as_1h",
                          action="store_false", help="恢复旧规则：排除 =CH2 位点")
    p_ingest.add_argument("--method", choices=["auto", "ff", "xtb", "none"], default="auto",
                          help="3D 优化方法：auto(xTB可用则用)/ff/xtb/none")
    p_ingest.add_argument("--ff", choices=["MMFF", "UFF"], default="MMFF", help="力场（默认 MMFF94）")
    p_ingest.add_argument("--xtb-bin", default="xtb", help="xTB 可执行文件（PATH 或绝对路径）")
    p_ingest.add_argument("--xtb-gfn", default="2", help="xTB GFN 版本（0/1/2，默认 2）")
    p_ingest.add_argument("--xtb-args", default="", help="追加 xtb 参数，如 '--alpb water'")
    p_ingest.add_argument("--require-xtb", action="store_true", help="xTB 不可用/失败时该行为 FAILED")
    p_ingest.add_argument("--workers", type=int, default=0, help="3D 优化并行进程数（0=自动）")
    p_ingest.add_argument("--seed", type=int, default=0xF00D, help="ETKDG 随机种子")
    p_ingest.add_argument("--limit", type=int, default=None, help="只处理前 N 行（调试）")
    p_ingest.add_argument("--dry-run", action="store_true", help="只演练流水线，不写 fragments 表")
    p_ingest.add_argument("--overwrite", action="store_true", help="重复片段用本次 3D 覆盖旧记录")
    p_ingest.add_argument("--report-json", default="", help="导入报告 JSON 输出路径")
    p_ingest.add_argument("--quiet", action="store_true")
    p_ingest.add_argument("--fail-on-error", action="store_true", help="存在 FAILED 行时返回退出码 1")
    p_ingest.set_defaults(func=cmd_fragments_ingest)
    p_ingest_log = fsub.add_parser("ingest-log", help="查看某次 CSV 导入的逐行状态机记录")
    add_db(p_ingest_log)
    p_ingest_log.add_argument("--run-id", required=True)
    p_ingest_log.add_argument("--state", default=None, help="只显示某状态（如 READY/DUPLICATE/FAILED）")
    p_ingest_log.add_argument("--json", action="store_true")
    p_ingest_log.set_defaults(func=cmd_fragments_ingest_log)

    # core（从片段库自动提取核心）
    from .core import CORE_STRATEGIES

    p = sub.add_parser("core", help="从片段库自动提取/选择组合核心")
    csub = p.add_subparsers(dest="core_cmd", required=True)
    p_core_suggest = csub.add_parser("suggest", help="推荐核心候选片段")
    add_db(p_core_suggest)
    p_core_suggest.add_argument("--strategy", default="auto",
                                help=f"选择策略：{CORE_STRATEGIES} 或 name:<子串>/fragment:<id>")
    p_core_suggest.add_argument("--top", type=int, default=10)
    p_core_suggest.add_argument("--json", action="store_true")
    p_core_suggest.set_defaults(func=cmd_core_suggest)
    p_core_extract = csub.add_parser("extract", help="自动选核心并生成 assembly JSON 配置")
    add_db(p_core_extract)
    p_core_extract.add_argument("--out", required=True, help="输出 assembly 配置 JSON 路径")
    p_core_extract.add_argument("--strategy", default="auto")
    p_core_extract.add_argument("--fragment-ids", default="all",
                                help="参与组合的片段 id（逗号分隔；all=全部）")
    p_core_extract.add_argument("--layers", type=int, default=2)
    p_core_extract.add_argument("--core-id", default=None)
    p_core_extract.add_argument("--json", action="store_true")
    p_core_extract.set_defaults(func=cmd_core_extract)

    # assembly
    p = sub.add_parser("assembly", help="组合运行")
    asub = p.add_subparsers(dest="assembly_cmd", required=True)
    p_run = asub.add_parser("run", help="执行逐层组合")
    add_db(p_run)
    p_run.add_argument("--config", help="assembly JSON 配置路径")
    p_run.add_argument("--fragments", help="片段库 JSON（不传则从 DB 读取）")
    p_run.add_argument("--fragments-dir", help="片段 .mol 目录（不传则从 DB/JSON 读取）")
    p_run.add_argument("--core-units", help="核心片段 id，逗号分隔（1 或 2 个）；传 auto 从片段库自动选择")
    p_run.add_argument("--core-joins", help="两片段核心拼接位点序号，如 0,0")
    p_run.add_argument("--core-open-sites", default=None,
                       help="核心左右臂开放位点序号（片段 sites 列表序号），如 1,2；缺省自动选")
    p_run.add_argument("--auto-core-strategy", default="auto",
                       help="--core-units auto 时的选择策略（auto/most-sites/most-rings/smallest 或 name:/fragment:）")
    p_run.add_argument("--layers", type=int, default=None, help="每臂延伸层数 n")
    p_run.add_argument("--fragment-ids", default=None, help="参与组合的片段 id，逗号分隔")
    p_run.add_argument("--workers", type=int, default=None, help="进程数（0=自动）")
    p_run.add_argument("--max-products", type=int, default=None)
    p_run.add_argument("--max-states", type=int, default=None, help="每层中间态上限")
    p_run.add_argument("--growth-strategy", choices=["farthest", "first", "all"], default=None)
    p_run.add_argument("--torsion-samples", type=int, default=None, help="新键轴二面角采样数")
    p_run.add_argument("--relax", action="store_true", help="评估时做局部 MMFF 松弛")
    p_run.add_argument("--assess-intermediates", action="store_true",
                       help="评估 core 与每层 arm 中间态（默认只评估最终产物）")
    p_run.add_argument("--symmetric", action="store_true",
                       help="对称组合：CORE 对称位点 + 两臂使用相同 fragment 的对称位点逐层生长")
    p_run.add_argument("--xtb-opt", action="store_true",
                       help="每次 splice 后用 xTB --opt --gfn 1 优化，并过滤连接位点二面角超阈值的分支")
    p_run.add_argument("--xtb-bin", default=None, help="xTB 可执行文件（--xtb-opt 时使用，默认 xtb）")
    p_run.add_argument("--xtb-gfn", default=None, help="xTB GFN 版本（默认 1）")
    p_run.add_argument("--xtb-dihedral-max", type=float, default=None,
                       help="连接位点二面角阈值（度，默认 60）")
    p_run.add_argument("--xtb-timeout", type=float, default=None,
                       help="每次 xTB 优化超时秒数（默认 600）")
    p_run.add_argument("--quiet", action="store_true", help="不打印进度")
    p_run.set_defaults(func=cmd_assembly_run)

    # products
    p = sub.add_parser("products", help="产物查询/更新/删除")
    psub = p.add_subparsers(dest="products_cmd", required=True)
    p_list = psub.add_parser("list", help="列出产物")
    add_db(p_list)
    p_list.add_argument("--kind", choices=["product", "arm", "core", "all"], default="product")
    p_list.add_argument("--layer", type=int, default=None)
    p_list.add_argument("--status", choices=["pass", "warn", "reject", "intermediate", "core"], default=None)
    p_list.add_argument("--min-score", type=float, default=None)
    p_list.add_argument("--max-score", type=float, default=None)
    p_list.add_argument("--formula", default=None)
    p_list.add_argument("--inchi-key", default=None)
    p_list.add_argument("--limit", type=int, default=20)
    p_list.add_argument("--offset", type=int, default=0)
    p_list.add_argument("--order-by", default="product_id")
    p_list.add_argument("--descending", action="store_true")
    p_list.add_argument("--json", action="store_true")
    p_list.set_defaults(func=cmd_products_list)
    p_show = psub.add_parser("show", help="查看产物详情")
    add_db(p_show)
    p_show.add_argument("--id", type=int, required=True)
    p_show.add_argument("--json", action="store_true")
    p_show.set_defaults(func=cmd_products_show)
    p_update = psub.add_parser("update", help="更新产物状态")
    add_db(p_update)
    p_update.add_argument("--id", type=int, required=True)
    p_update.add_argument("--status", required=True,
                          choices=["pass", "warn", "reject", "intermediate", "core"])
    p_update.set_defaults(func=cmd_products_update)
    p_del = psub.add_parser("delete", help="删除产物节点（默认级联子节点）")
    add_db(p_del)
    p_del.add_argument("--id", type=int, required=True)
    p_del.add_argument("--no-cascade", action="store_true")
    p_del.set_defaults(func=cmd_products_delete)

    # trace
    p = sub.add_parser("trace", help="装配链/原子级追溯/回放校验")
    add_db(p)
    p.add_argument("--id", type=int, required=True)
    p.add_argument("--atom", type=int, default=None, help="追溯到某个原子的来源片段")
    p.add_argument("--tree", action="store_true", help="打印后代装配树")
    p.add_argument("--max-depth", type=int, default=6)
    p.add_argument("--verify", action="store_true", help="回放重建 + 原子来源校验")
    p.add_argument("--sdf", default=None, help="同时导出该分子（含 provenance 属性）到 SDF")
    p.set_defaults(func=cmd_trace)

    # export
    p = sub.add_parser("export", help="导出产物")
    add_db(p)
    p.add_argument("--format", required=True, choices=["sdf", "csv", "jsonl"])
    p.add_argument("--out", required=True)
    p.add_argument("--kind", choices=["product", "arm", "core", "all"], default="product")
    p.add_argument("--layer", type=int, default=None)
    p.add_argument("--status", default=None)
    p.add_argument("--min-score", type=float, default=None)
    p.add_argument("--include-molblock", action="store_true", help="JSONL 中包含 molblock")
    p.add_argument("--no-atom-maps", action="store_true", help="SDF 不写 atom map 编号")
    p.set_defaults(func=cmd_export)

    # stats / runs
    p = sub.add_parser("stats", help="数据库统计")
    add_db(p)
    p.add_argument("--json", action="store_true")
    p.add_argument("--runs", type=int, default=10)
    p.set_defaults(func=cmd_stats)
    p = sub.add_parser("runs", help="运行记录")
    rsub = p.add_subparsers(dest="runs_cmd", required=True)
    p_list = rsub.add_parser("list", help="列出运行")
    add_db(p_list)
    p_list.add_argument("--limit", type=int, default=20)
    p_list.add_argument("--json", action="store_true")
    p_list.set_defaults(func=cmd_runs_list)
    p_show = rsub.add_parser("show", help="查看运行详情")
    add_db(p_show)
    p_show.add_argument("--run-id", required=True)
    p_show.set_defaults(func=cmd_runs_show)

    # assess / dedupe
    p = sub.add_parser("assess", help="评估单个分子")
    p.add_argument("--smiles", default=None)
    p.add_argument("--mol", default=None)
    p.add_argument("--molblock", default=None)
    p.add_argument("--relax", action="store_true")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=cmd_assess)
    p = sub.add_parser("dedupe", help="查询分子是否已在数据库中（去重检查）")
    add_db(p)
    p.add_argument("--smiles", default=None)
    p.add_argument("--mol", default=None)
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=cmd_dedupe)

    # identify（多套唯一标识）
    p = sub.add_parser("identify", help="计算分子的多套唯一标识/多语义去重键")
    p.add_argument("--smiles", default=None)
    p.add_argument("--mol", default=None)
    p.add_argument("--molblock", default=None, help="包含 molblock 的文件路径")
    p.add_argument("--json", action="store_true")
    p.add_argument("--mode", choices=list(__import__("molassembly.identity", fromlist=["DEDUPE_MODES"]).DEDUPE_MODES),
                   default=None, help="只输出指定语义模式的去重键")
    p.add_argument("--compare-smiles", default=None, help="与另一个 SMILES 对比各语义是否同一分子")
    p.add_argument("--compare-mol", default=None, help="与另一个分子文件对比")
    p.set_defaults(func=cmd_identify)

    # demo
    p = sub.add_parser("demo", help="一键端到端演示")
    p.add_argument("--workdir", default="demo_output")
    p.add_argument("--layers", type=int, default=2)
    p.add_argument("--workers", type=int, default=0)
    p.add_argument("--max-products", type=int, default=None)
    p.add_argument("--relax", action="store_true")
    p.add_argument("--force", action="store_true", help="覆盖已有 workdir")
    p.add_argument("--quiet", action="store_true")
    p.set_defaults(func=cmd_demo)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except KeyboardInterrupt:
        print("已中断", file=sys.stderr)
        return 130
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001
        print(f"错误: {type(exc).__name__}: {exc}", file=sys.stderr)
        if getattr(args, "verbose", False):
            raise
        return 1


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
