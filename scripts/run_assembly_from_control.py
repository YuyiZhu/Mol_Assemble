#!/usr/bin/env python3
"""从 JSON 控制文件执行一次组合，并导出产物。

控制文件示例见 controls/all_double_symmetric.json。
路径均相对于运行脚本时的当前目录（通常是项目根目录）。

支持字段：
  source_db   片段来源 DB（必填）
  db          本次运行/目标 DB（必填；不存在会自动创建）
  clean       是否先删除目标 DB（默认 false）
  fragments   需要从 source_db 导入的片段 ID 列表；会自动加入 core.units/fragment_ids
  assembly    直接传给 assembly_config_from_dict 的组合配置
  output      sdf / csv / png 输出路径（可选）
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

# 允许直接 `python3 scripts/run_assembly_from_control.py ...` 运行
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors

from molassembly import provenance
from molassembly.assembly import run_assembly
from molassembly.config import assembly_config_from_dict
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.symmetric import find_auto_symmetric_cores


def _resolve(path: str | None) -> Path | None:
    return Path(path).expanduser().resolve() if path else None


def _remove_db_files(db_path: Path) -> None:
    for suffix in ("", "-wal", "-shm"):
        target = Path(str(db_path) + suffix)
        if target.exists():
            target.unlink()


def _export_products(products, output: dict) -> None:
    sdf = _resolve(output.get("sdf"))
    csv_path = _resolve(output.get("csv"))
    png = _resolve(output.get("png"))
    if sdf:
        sdf.parent.mkdir(parents=True, exist_ok=True)
        writer = Chem.SDWriter(str(sdf))
        for p in products:
            mol = Chem.MolFromMolBlock(p.molblock, removeHs=False)
            if mol is None:
                continue
            mol.SetProp("_Name", f"product_{p.product_id}")
            for key, value in [
                ("product_id", p.product_id), ("run_id", p.run_id), ("status", p.status),
                ("formula", p.formula), ("mw", f"{p.mw:.3f}"),
                ("bond_type", p.bond_type), ("inchi_key", p.inchi_key), ("smiles", p.smiles),
            ]:
                mol.SetProp(key, str(value))
            writer.write(mol)
        writer.close()
        print(f"SDF: {sdf} ({len(products)} products)")
    if csv_path:
        import csv
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh)
            wr.writerow(["product_id", "run_id", "status", "score", "formula", "mw",
                         "bond_type", "inchi_key", "smiles"])
            for p in products:
                wr.writerow([p.product_id, p.run_id, p.status,
                             f"{p.assessment.scores.get('total', 0):.4f}",
                             p.formula, f"{p.mw:.3f}", p.bond_type, p.inchi_key, p.smiles])
        print(f"CSV: {csv_path} ({len(products)} products)")
    if png:
        png.parent.mkdir(parents=True, exist_ok=True)
        mols, legends = [], []
        for p in products[:12]:
            mol = Chem.MolFromMolBlock(p.molblock, removeHs=False)
            if mol is None:
                continue
            mol = Chem.RemoveHs(mol)
            Chem.rdDepictor.Compute2DCoords(mol)
            mols.append(mol)
            legends.append(f"#{p.product_id} {p.status} score={p.assessment.scores.get('total', 0):.3f} {p.formula}")
        if mols:
            Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(1000, 750), legends=legends).save(str(png))
            print(f"PNG: {png} ({len(mols)} products)")


def main() -> int:
    parser = argparse.ArgumentParser(description="从 JSON 控制文件运行分子组合")
    parser.add_argument("control", help="控制文件路径 (JSON)")
    args = parser.parse_args()

    control_path = Path(args.control).expanduser().resolve()
    control = json.loads(control_path.read_text(encoding="utf-8"))
    source_db = _resolve(control.get("source_db"))
    target_db_path = _resolve(control.get("db"))
    if not source_db or not target_db_path:
        print("控制文件缺少 source_db 或 db", file=sys.stderr)
        return 2
    if not source_db.exists():
        print(f"source_db 不存在: {source_db}", file=sys.stderr)
        return 2
    if control.get("clean", False):
        _remove_db_files(target_db_path)
    target_db_path.parent.mkdir(parents=True, exist_ok=True)

    assembly_data = dict(control.get("assembly") or {})
    cfg = assembly_config_from_dict(assembly_data)
    if control.get("run_id"):
        cfg.run_id = str(control["run_id"])

    # 自动收集需要导入的片段：fragments + core.units + fragment_ids
    # fragments 可用 "all" / "*" 表示导入 source_db 的全部片段
    frag_spec = control.get("fragments")
    src = Database(source_db, create=False)
    if frag_spec in ("all", "*"):
        needed = {f.fragment_id for f in src.list_fragments(limit=None)}
    elif frag_spec is None:
        needed = set()
    else:
        needed = {str(x) for x in frag_spec}
    needed.update(str(x) for x in (cfg.core.units or []))
    needed.update(str(x) for x in (cfg.fragment_ids or []))
    src.close()

    src = Database(source_db, create=False)
    dst = Database(target_db_path)
    imported = []
    try:
        for fid in sorted(needed):
            frag = src.get_fragment(fid)
            if frag is None:
                print(f"片段不存在于 source_db: {fid}", file=sys.stderr)
                return 2
            dst.upsert_fragment(frag)
            imported.append(fid)
        library = FragmentLibrary(list(dst.list_fragments(limit=None)))
        auto = control.get("auto_core")
        run_ids: list[str] = []
        auto_cores = []
        if auto:
            types = tuple(auto.get("types", ["single", "double"])) if isinstance(auto, dict) else ("single", "double")
            max_per_type = int(auto.get("max_per_type", 1)) if isinstance(auto, dict) else 1
            auto_cores = find_auto_symmetric_cores(library, types=types, max_per_type=max_per_type)
            if not auto_cores:
                print("auto_core 未从片段库找到对称 core", file=sys.stderr)
                return 1
            print("auto cores:")
            for core in auto_cores:
                print(f"  {core.core_id} units={core.units} joins={core.joins} open_sites={core.open_sites}")
            for core in auto_cores:
                run_cfg = replace(cfg, core=core)
                if control.get("run_id"):
                    run_cfg.run_id = f"{control['run_id']}-{core.core_id}"
                result = run_assembly(dst, library, run_cfg)
                print(f"  run {core.core_id}: ok={result.ok} error={result.error} run_id={result.run_id} "
                      f"products={result.stats.get('final_products')}")
                if not result.ok:
                    print(f"组合失败（{core.core_id}）：{result.error}", file=sys.stderr)
                    return 1
                run_ids.append(result.run_id)
            products = [p for p in dst.list_products(kind="product", limit=None)
                        if p.run_id in set(run_ids)]
        else:
            result = run_assembly(dst, library, cfg)
            if not result.ok:
                print(f"组合失败：{result.error}", file=sys.stderr)
                return 1
            run_ids = [result.run_id]
            products = [p for p in dst.list_products(kind="product", limit=None)
                        if p.run_id == result.run_id]
        statuses = {}
        for p in products:
            statuses[p.status] = statuses.get(p.status, 0) + 1
        verifications = [provenance.verify_provenance(dst, library, p.product_id) for p in products]
        verify_ok = sum(1 for v in verifications if v.get("ok"))
        print(f"control: {control_path}")
        print(f"run_id(s): {run_ids}")
        print(f"db: {target_db_path}")
        print(f"imported fragments: {imported}")
        print(f"products: {len(products)}  statuses: {statuses}")
        print(f"verification: {verify_ok}/{len(products)} ok")
        for p in products:
            print(f"  #{p.product_id} {p.status} {p.formula} MW={p.mw:.2f} bond_type={p.bond_type} "
                  f"InChIKey={p.inchi_key}")
        print("stats:", json.dumps({"run_ids": run_ids, "products": len(products),
                                    "auto_cores": [c.core_id for c in auto_cores]}, ensure_ascii=False))
        _export_products(products, control.get("output") or {})
        return 0 if verify_ok == len(products) else 1
    finally:
        src.close()
        dst.close()


if __name__ == "__main__":
    raise SystemExit(main())
