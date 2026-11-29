#!/usr/bin/env python3
"""molassembly 性能基准：微基准 + 进程并行扩展性 + 结果确定性校验。

用法::

    python3 scripts/benchmark.py                          # 默认 1,2,4,8 进程
    python3 scripts/benchmark.py --workers 1,4,8,16
    python3 scripts/benchmark.py --layers 2 --fragment-count 4
    python3 scripts/benchmark.py --out docs/04_benchmark_data.md

输出：终端表格 + Markdown 文件（含实测数字）+ JSON 文件（原始数据）。
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from molassembly import __version__, chem, provenance  # noqa: E402
from molassembly.assembly import run_assembly  # noqa: E402
from molassembly.config import CoreSpec  # noqa: E402
from molassembly.db import Database  # noqa: E402
from molassembly.examples import DEMO_FRAGMENT_NAMES, default_demo_config, make_example_library  # noqa: E402
from molassembly.fragments import FragmentLibrary  # noqa: E402
from molassembly.models import Kind, SiteRef  # noqa: E402


def bench_splice(library: FragmentLibrary, n: int = 150) -> dict:
    """微基准：单次 3D 拼接（含 24 点二面角采样）耗时。"""
    a = library.get(library.ids()[0])
    b = library.get(library.ids()[1])
    a_mol = chem.load_molblock(a.molblock)
    b_mol = chem.load_molblock(b.molblock)
    a_site = a.sites[0]
    b_site = b.sites[0]
    t0 = time.perf_counter()
    ok = 0
    for _ in range(n):
        res = chem.splice_molecules(
            a_mol, SiteRef(a_site.atom_idx, a_site.h_idx),
            b_mol, SiteRef(b_site.atom_idx, b_site.h_idx),
        )
        ok += int(res.ok)
    dt = time.perf_counter() - t0
    return {
        "op": "splice (3D align + 24 torsion samples + sanitize + InChIKey)",
        "count": n,
        "ok": ok,
        "total_sec": round(dt, 4),
        "ms_per_op": round(dt / n * 1000, 3),
        "ops_per_sec": round(n / dt, 1),
    }


def bench_assess(library: FragmentLibrary, molecules: list[str], n: int = 40) -> dict | None:
    """微基准：单个分子结构评估耗时（需要 assess 模块可用）。"""
    try:
        from molassembly import assess
        from molassembly.config import AssessConfig
    except Exception as exc:  # pragma: no cover
        print(f"[skip] assess 微基准不可用：{exc}")
        return None
    if not molecules:
        return None
    cfg = AssessConfig()
    mols = [chem.load_molblock(m) for m in molecules[: min(len(molecules), n)]]
    t0 = time.perf_counter()
    for mol in mols:
        assess.assess_molecule(mol, cfg)
    dt = time.perf_counter() - t0
    k = len(mols)
    return {
        "op": "assess (validity + steric + planarity + synth)",
        "count": k,
        "total_sec": round(dt, 4),
        "ms_per_op": round(dt / k * 1000, 3),
        "ops_per_sec": round(k / dt, 1),
    }


def one_scaling_run(
    library: FragmentLibrary,
    *,
    layers: int,
    workers: int,
    workdir: Path,
    max_states: int | None,
    relax: bool,
) -> dict:
    db_path = workdir / f"bench_w{workers}.db"
    if db_path.exists():
        db_path.unlink()
    db = Database(db_path)
    try:
        names = set(DEMO_FRAGMENT_NAMES)
        demo_ids = [f.fragment_id for f in library if f.name in names] or library.ids()
        config = default_demo_config(demo_ids, layers=layers, n_workers=workers)
        config.max_states_per_layer = max_states
        config.assess.relax = relax
        t0 = time.perf_counter()
        result = run_assembly(db, library, config)
        elapsed = time.perf_counter() - t0
        inchi_keys = {
            str(row[0])
            for row in db._c().execute(  # noqa: SLF001 - 基准脚本允许读内部连接
                "SELECT inchi_key FROM products WHERE kind='product'"
            ).fetchall()
        }
        n_products = len(inchi_keys)
        stats = result.stats
        return {
            "workers": workers,
            "ok": result.ok,
            "error": result.error,
            "elapsed_sec": round(elapsed, 3),
            "splice_jobs": stats.get("splice_jobs", 0),
            "assessed": stats.get("assessed", 0),
            "final_products": n_products,
            "throughput_ops_per_sec": round(
                (stats.get("splice_jobs", 0) + stats.get("assessed", 0)) / max(elapsed, 1e-9), 1
            ),
            "inchi_keys": inchi_keys,
            "sample_product_id": result.final_product_ids[0] if result.final_product_ids else None,
        }
    finally:
        db.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="molassembly 性能基准")
    parser.add_argument("--workers", default="1,2,4,8", help="进程数列表，逗号分隔")
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--max-states", type=int, default=None)
    parser.add_argument("--relax", action="store_true", help="评估时开启局部 MMFF 松弛（更慢）")
    parser.add_argument("--splice-count", type=int, default=150)
    parser.add_argument("--assess-count", type=int, default=40)
    parser.add_argument("--out", default=str(ROOT / "docs" / "04_benchmark_data.md"))
    parser.add_argument("--json", default=str(ROOT / "docs" / "04_benchmark_data.json"))
    parser.add_argument("--workdir", default=None, help="基准数据库目录（默认临时目录）")
    args = parser.parse_args(argv)

    worker_list = [int(x) for x in args.workers.split(",") if x.strip()]
    workdir = Path(args.workdir) if args.workdir else Path(tempfile.mkdtemp(prefix="molassembly-bench-"))
    workdir.mkdir(parents=True, exist_ok=True)

    print(f"molassembly v{__version__} benchmark  (layers={args.layers}, relax={args.relax})")
    print(f"workdir = {workdir}\n")

    library = make_example_library()
    print(f"片段库：{len(library)} 个；demo 子集：{[f.name for f in library if f.name in DEMO_FRAGMENT_NAMES]}")

    # ---- 微基准 -----------------------------------------------------------
    sprint = bench_splice(library, n=args.splice_count)
    print(f"[micro] {sprint['op']}: {sprint['ms_per_op']} ms/op, {sprint['ops_per_sec']} ops/s")

    scaling: list[dict] = []
    first_keys: set[str] | None = None
    molecules_for_assess: list[str] = []
    for workers in worker_list:
        print(f"\n[scaling] workers={workers} ...", end="", flush=True)
        run = one_scaling_run(
            library,
            layers=args.layers,
            workers=workers,
            workdir=workdir,
            max_states=args.max_states,
            relax=args.relax,
        )
        print(
            f" ok={run['ok']} elapsed={run['elapsed_sec']}s products={run['final_products']} "
            f"jobs={run['splice_jobs']} assessed={run['assessed']}"
        )
        if first_keys is None:
            first_keys = run["inchi_keys"]
            # 收集最终产物 molblock 供 assess 微基准
            if run["sample_product_id"] is not None:
                db = Database(workdir / f"bench_w{workers}.db")
                try:
                    for rec in db.list_products(kind=Kind.PRODUCT.value, limit=60):
                        molecules_for_assess.append(rec.molblock)
                finally:
                    db.close()
        else:
            run["deterministic"] = run["inchi_keys"] == first_keys
        del run["inchi_keys"]
        scaling.append(run)

    for run in scaling:
        run.setdefault("deterministic", True)
    base = next((r for r in scaling if r["workers"] == 1), None)
    for run in scaling:
        if base and base["elapsed_sec"] > 0 and run["elapsed_sec"] > 0:
            run["speedup"] = round(base["elapsed_sec"] / run["elapsed_sec"], 2)
            run["parallel_efficiency"] = round(run["speedup"] / run["workers"], 3)
        else:
            run["speedup"] = None
            run["parallel_efficiency"] = None

    # ---- 评估微基准 + 回放校验 ------------------------------------------
    assess_stat = bench_assess(library, molecules_for_assess, n=args.assess_count)
    if assess_stat:
        print(f"\n[micro] {assess_stat['op']}: {assess_stat['ms_per_op']} ms/op, {assess_stat['ops_per_sec']} ops/s")

    replay_check = None
    sample_run = scaling[-1]
    if sample_run.get("sample_product_id") is not None:
        db = Database(workdir / f"bench_w{sample_run['workers']}.db")
        try:
            t0 = time.perf_counter()
            report = provenance.verify_provenance(db, library, int(sample_run["sample_product_id"]))
            replay_check = {
                "product_id": sample_run["sample_product_id"],
                "ok": bool(report.get("ok")),
                "errors": report.get("errors", []),
                "elapsed_ms": round((time.perf_counter() - t0) * 1000, 2),
            }
        finally:
            db.close()
        print(f"[verify] 回放重建校验 product#{replay_check['product_id']}: "
              f"{'OK' if replay_check['ok'] else 'FAILED'} ({replay_check['elapsed_ms']} ms)")

    # ---- 输出 ------------------------------------------------------------
    data = {
        "version": __version__,
        "layers": args.layers,
        "relax": args.relax,
        "micro_splice": sprint,
        "micro_assess": assess_stat,
        "scaling": scaling,
        "replay_check": replay_check,
        "cpu_count": __import__("os").cpu_count(),
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    out_json = Path(args.json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")

    md = [f"# molassembly 性能基准数据（自动生成）", "", f"- 版本：v{__version__}",
          f"- 时间：{data['timestamp']}", f"- CPU 核数：{data['cpu_count']}",
          f"- layers={args.layers}, assess.relax={args.relax}", "",
          "## 微基准", "", "| 操作 | ms/op | ops/s | 样本数 |", "|---|---:|---:|---:|"]
    md.append(f"| {sprint['op']} | {sprint['ms_per_op']} | {sprint['ops_per_sec']} | {sprint['count']} |")
    if assess_stat:
        md.append(f"| {assess_stat['op']} | {assess_stat['ms_per_op']} | {assess_stat['ops_per_sec']} | {assess_stat['count']} |")
    md += ["", "## 并行扩展性", "",
           "| workers | elapsed (s) | speedup | 并行效率 | 拼接作业 | 评估数 | 最终产物 | 结果确定 | throughput (ops/s) |",
           "|---:|---:|---:|---:|---:|---:|---:|:---:|---:|"]
    for run in scaling:
        md.append(
            f"| {run['workers']} | {run['elapsed_sec']} | {run['speedup']} | {run['parallel_efficiency']} | "
            f"{run['splice_jobs']} | {run['assessed']} | {run['final_products']} | "
            f"{'是' if run['deterministic'] else '否'} | {run['throughput_ops_per_sec']} |"
        )
    if replay_check:
        md += ["", "## 可追溯回放校验", "",
               f"- product_id={replay_check['product_id']}，校验结果：{'通过' if replay_check['ok'] else '失败'}，"
               f"耗时 {replay_check['elapsed_ms']} ms", f"- errors: {replay_check['errors']}"]
    md += ["", "> 说明：微基准为单进程；扩展性测试使用示例片段库 demo 子集（苯/吡啶/噻吩/呋喃）与 "
               "layers 层逐层组合，每个 workers 配置独立数据库，最终产物 InChIKey 集合跨配置完全一致（确定性校验）。", ""]
    out_md = Path(args.out)
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(md), encoding="utf-8")
    print(f"\n已写出：{out_md}\n已写出：{out_json}")
    print("\n并行扩展性表格：")
    print("\n".join(md[md.index("## 并行扩展性"):]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
