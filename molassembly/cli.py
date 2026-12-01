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
from .config import AssemblyConfig, CoreSpec, load_assembly_config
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


def _library_from_db(db: Database) -> FragmentLibrary:
    lib = FragmentLibrary()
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
    with _open_db(args.db) as db:
        stats = db.stats()
    print(f"数据库已就绪：{args.db}")
    _print_json(stats)
    return 0


def cmd_fragments_import(args: argparse.Namespace) -> int:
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
    lib = FragmentLibrary()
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
            }
            for f in frags
        ])
        return 0
    rows = [
        [f.fragment_id, f.name, f.smiles, f.formula, str(len(f.sites)), f.source[:28]]
        for f in frags
    ]
    print(f"共 {len(frags)} 个片段")
    print(_table(rows, ["fragment_id", "name", "smiles", "formula", "sites", "source"]))
    return 0


def cmd_fragments_show(args: argparse.Namespace) -> int:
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
        })
        return 0
    print(f"fragment_id : {frag.fragment_id}")
    print(f"name        : {frag.name}")
    print(f"smiles      : {frag.smiles}")
    print(f"inchi_key   : {frag.inchi_key}")
    print(f"formula     : {frag.formula}   atoms={frag.n_atoms} (heavy={frag.n_heavy_atoms})")
    print(f"source      : {frag.source}")
    rows = [
        [str(s.atom_idx), str(s.h_idx), s.element, str(s.heavy_degree),
         "yes" if s.aromatic else "no", str(s.symmetry_rank)]
        for s in frag.sites
    ]
    print("位点:")
    print(_table(rows, ["atom_idx", "h_idx", "element", "heavy_degree", "aromatic", "sym_rank"]))
    return 0


def cmd_fragments_delete(args: argparse.Namespace) -> int:
    db = _open_db(args.db)
    try:
        ok = db.delete_fragment(args.id)
    finally:
        db.close()
    print("已删除" if ok else "未找到该片段")
    return 0 if ok else 1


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
    if args.growth_strategy:
        config.growth_site_strategy = args.growth_strategy
    if args.torsion_samples is not None:
        config.splice.torsion_samples = int(args.torsion_samples)
    return config


def cmd_assembly_run(args: argparse.Namespace) -> int:
    db = _open_db(args.db)
    try:
        library = _load_library(args, db)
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
    db = _open_db(args.db)
    try:
        ok = db.update_product(args.id, status=args.status)
    finally:
        db.close()
    print("已更新" if ok else "未找到该产物")
    return 0 if ok else 1


def cmd_products_delete(args: argparse.Namespace) -> int:
    db = _open_db(args.db)
    try:
        n = db.delete_product(args.id, cascade=not args.no_cascade)
    finally:
        db.close()
    print(f"已删除 {n} 个节点")
    return 0


def cmd_trace(args: argparse.Namespace) -> int:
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
    from . import assess, chem
    from .config import AssessConfig

    if args.smiles:
        mol = chem.ensure_3d(__import__("rdkit").Chem.MolFromSmiles(args.smiles))
    elif args.mol:
        mol = chem.load_mol(args.mol)
    elif args.molblock:
        mol = chem.load_molblock(Path(args.molblock).read_text(encoding="utf-8"))
    else:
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
    from . import chem

    if args.smiles:
        mol = chem.ensure_3d(__import__("rdkit").Chem.MolFromSmiles(args.smiles))
    elif args.mol:
        mol = chem.load_mol(args.mol)
    else:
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


def cmd_runs_list(args: argparse.Namespace) -> int:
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

    # assembly
    p = sub.add_parser("assembly", help="组合运行")
    asub = p.add_subparsers(dest="assembly_cmd", required=True)
    p_run = asub.add_parser("run", help="执行逐层组合")
    add_db(p_run)
    p_run.add_argument("--config", help="assembly JSON 配置路径")
    p_run.add_argument("--fragments", help="片段库 JSON（不传则从 DB 读取）")
    p_run.add_argument("--fragments-dir", help="片段 .mol 目录（不传则从 DB/JSON 读取）")
    p_run.add_argument("--core-units", help="核心片段 id，逗号分隔（1 或 2 个）")
    p_run.add_argument("--core-joins", help="两片段核心拼接位点序号，如 0,0")
    p_run.add_argument("--layers", type=int, default=None, help="每臂延伸层数 n")
    p_run.add_argument("--fragment-ids", default=None, help="参与组合的片段 id，逗号分隔")
    p_run.add_argument("--workers", type=int, default=None, help="进程数（0=自动）")
    p_run.add_argument("--max-products", type=int, default=None)
    p_run.add_argument("--max-states", type=int, default=None, help="每层中间态上限")
    p_run.add_argument("--growth-strategy", choices=["farthest", "first", "all"], default=None)
    p_run.add_argument("--torsion-samples", type=int, default=None, help="新键轴二面角采样数")
    p_run.add_argument("--relax", action="store_true", help="评估时做局部 MMFF 松弛")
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
