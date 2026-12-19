"""片段级可追溯（owner: Lead）。

提供：

* 拼接后原子来源合并（parent 来源 + 新片段来源，经删 H 索引映射）；
* 核心构建（单片段或两片段拼接），生成可回放的 ``seed_json``；
* 装配链 / 树 / 原子溯源的可读报告；
* **回放重建** ``replay_product``：从 root 开始重放每次拼接，校验 InChIKey 与逐原子来源；
* 导出：SDF（含分子级 provenance 属性、可选 atom map 标记）、CSV、JSONL、2D SVG 高亮图。
"""

from __future__ import annotations

import csv
import json
import logging
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Iterator, Sequence

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from . import chem
from .config import CoreSpec, SpliceConfig
from .fragments import FragmentLibrary
from .models import (
    AtomSource,
    JunctionInfo,
    Kind,
    OpenSite,
    ProductRecord,
    SiteRef,
    SiteSpec,
    atom_sources_to_json,
)

if TYPE_CHECKING:  # pragma: no cover
    from .db import Database

logger = logging.getLogger(__name__)

#: 2D 高亮配色（按片段顺序循环）
_FRAGMENT_COLORS: list[tuple[float, float, float]] = [
    (0.35, 0.55, 0.95), (0.95, 0.55, 0.20), (0.30, 0.75, 0.45),
    (0.85, 0.35, 0.55), (0.55, 0.45, 0.90), (0.90, 0.75, 0.20),
    (0.20, 0.70, 0.80), (0.70, 0.50, 0.30), (0.60, 0.80, 0.25),
    (0.90, 0.40, 0.35),
]


# --------------------------------------------------------------------------- #
# 核心构建
# --------------------------------------------------------------------------- #
@dataclass
class CoreBuildResult:
    ok: bool = False
    mol: Chem.Mol | None = None
    atom_sources: list[AtomSource] = field(default_factory=list)
    open_sites: list[OpenSite] = field(default_factory=list)
    available_sites: list[SiteSpec] = field(default_factory=list)
    seed_json: str = ""
    seed_fragment_ids: list[str] = field(default_factory=list)
    smiles: str = ""
    inchi_key: str = ""
    molblock: str = ""
    formula: str = ""
    mw: float = 0.0
    exact_mass: float = 0.0
    n_atoms: int = 0
    n_heavy_atoms: int = 0
    join_junction: JunctionInfo | None = None
    error: str = ""


def _sources_for_fragment(fragment_id: str, n_atoms: int) -> list[AtomSource]:
    return [AtomSource(fragment_id, i) for i in range(int(n_atoms))]


def _map_sites(sites: Sequence[SiteSpec], splice: chem.SpliceResult, offset: int | None = None) -> list[SiteSpec]:
    """把片段位点索引映射到拼接后分子索引。``offset`` 为片段原子在合并分子中的偏移。"""
    out: list[SiteSpec] = []
    for site in sites:
        atom_old = int(site.atom_idx) + (int(offset) if offset is not None else 0)
        h_old = int(site.h_idx) + (int(offset) if offset is not None else 0)
        atom_new = splice.merged_to_final.get(atom_old)
        h_new = splice.merged_to_final.get(h_old)
        if atom_new is None or h_new is None:
            continue
        out.append(
            SiteSpec(
                atom_idx=int(atom_new),
                h_idx=int(h_new),
                element=site.element,
                heavy_degree=site.heavy_degree,
                aromatic=site.aromatic,
                symmetry_rank=site.symmetry_rank,
            )
        )
    out.sort(key=lambda s: (s.atom_idx, s.h_idx))
    return out


def build_core(
    core: CoreSpec,
    library: FragmentLibrary,
    splice_config: SpliceConfig | None = None,
    torsion_angle: float | None = None,
) -> CoreBuildResult:
    """构建组合核心：单片段，或两个片段先按指定 X–H 位点拼接。

    核心拼好后选择两个开放位点作为左右臂起点；其余位点视为失效（不再参与延伸）。
    """
    result = CoreBuildResult()
    try:
        units = list(core.units)
        if not units:
            raise ValueError("core.units 为空")
        if len(units) > 2:
            raise ValueError(f"core 最多支持 2 个片段，当前 {len(units)} 个")
        frags = [library.get(uid) for uid in units]
        for frag in frags:
            if len(frag.sites) < 1:
                raise ValueError(f"核心片段 {frag.fragment_id!r} 没有偶联位点")

        if len(frags) == 1:
            frag = frags[0]
            mol = chem.load_molblock(frag.molblock)
            sources = _sources_for_fragment(frag.fragment_id, mol.GetNumAtoms())
            sites = list(frag.sites)
            junction: JunctionInfo | None = None
            joins: list[tuple[int, int]] = []
        else:
            frag_a, frag_b = frags
            if len(core.joins) != 1:
                raise ValueError("两片段核心需要 core.joins = [(unit0 位点序号, unit1 位点序号)]")
            ia, ib = int(core.joins[0][0]), int(core.joins[0][1])
            try:
                site_a = frag_a.sites[ia]
                site_b = frag_b.sites[ib]
            except IndexError as exc:
                raise ValueError(f"core.joins 位点序号越界：{core.joins}") from exc
            mol_a = chem.load_molblock(frag_a.molblock)
            mol_b = chem.load_molblock(frag_b.molblock)
            join_cfg = splice_config or SpliceConfig()
            if int(core.join_bond_type or 0):
                join_cfg = replace(join_cfg, bond_type=int(core.join_bond_type))
            splice = chem.splice_molecules(
                mol_a, SiteRef(site_a.atom_idx, site_a.h_idx),
                mol_b, SiteRef(site_b.atom_idx, site_b.h_idx),
                join_cfg,
                torsion_angle=torsion_angle,
            )
            if not splice.ok or splice.mol is None:
                raise ValueError(f"核心两片段拼接失败：{splice.error}")
            mol = splice.mol
            sources = merge_atom_sources(
                _sources_for_fragment(frag_a.fragment_id, mol_a.GetNumAtoms()),
                frag_b.fragment_id, splice,
            )
            # 剩余位点：两片段各自去掉已用原子后，映射到新分子索引
            remain_a = chem.sites_after_attachment(frag_a.sites, site_a.atom_idx)
            remain_b = chem.sites_after_attachment(frag_b.sites, site_b.atom_idx)
            sites = _map_sites(remain_a, splice) + _map_sites(remain_b, splice, offset=mol_a.GetNumAtoms())
            sites.sort(key=lambda s: (s.atom_idx, s.h_idx))
            junction = splice.junction
            joins = [(ia, ib)]

        result.available_sites = list(sites)
        chosen = chem.choose_core_open_sites(mol, sites, indices=core.open_sites)
        open_sites = [
            OpenSite(atom_idx=s.atom_idx, h_idx=s.h_idx, side=side)
            for s, side in zip(chosen, ("L", "R"))
        ]
        props = chem.mol_properties(mol)
        result.ok = True
        result.mol = mol
        result.atom_sources = sources
        result.open_sites = open_sites
        result.seed_fragment_ids = [f.fragment_id for f in frags]
        result.join_junction = junction
        result.smiles = str(props["smiles"])
        result.inchi_key = str(props["inchi_key"])
        result.molblock = chem.mol_to_molblock(mol)
        result.formula = str(props["formula"])
        result.mw = float(props["mw"])
        result.exact_mass = float(props["exact_mass"])
        result.n_atoms = int(props["n_atoms"])
        result.n_heavy_atoms = int(props["n_heavy_atoms"])
        result.seed_json = json.dumps(
            {
                "core_id": core.core_id,
                "units": units,
                "joins": [list(j) for j in joins],
                "join_bond_type": int(core.join_bond_type or 0),
                "open_sites": [[s.atom_idx, s.h_idx, s.side] for s in open_sites],
                "join_junction": _junction_to_dict(junction) if junction else None,
            },
            ensure_ascii=False,
        )
        return result
    except Exception as exc:  # noqa: BLE001
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        return result


def _junction_to_dict(junction: JunctionInfo | None) -> dict | None:
    if junction is None:
        return None
    return {
        "parent_atom": junction.parent_atom,
        "fragment_atom": junction.fragment_atom,
        "parent_site_atom": junction.parent_site_atom,
        "parent_site_h": junction.parent_site_h,
        "fragment_site_atom": junction.fragment_site_atom,
        "fragment_site_h": junction.fragment_site_h,
        "bond_type": junction.bond_type,
        "bond_length": round(junction.bond_length, 4),
        "parent_angle": round(junction.parent_angle, 3),
        "fragment_angle": round(junction.fragment_angle, 3),
    }


# --------------------------------------------------------------------------- #
# 原子来源合并
# --------------------------------------------------------------------------- #
def merge_atom_sources(
    parent_sources: Sequence[AtomSource],
    fragment_id: str,
    splice: chem.SpliceResult,
) -> list[AtomSource]:
    """拼接后产物逐原子来源：parent 来源原样保留，新片段原子标注 fragment_id。"""
    if len(parent_sources) != int(splice.num_parent_atoms):
        raise ValueError(
            f"parent_sources 长度({len(parent_sources)}) != 拼接 parent 原子数({splice.num_parent_atoms})"
        )
    combined = list(parent_sources) + _sources_for_fragment(fragment_id, int(splice.num_fragment_atoms))
    out: list[AtomSource | None] = [None] * len(splice.merged_to_final)
    for old, new in splice.merged_to_final.items():
        out[int(new)] = combined[int(old)]
    if any(x is None for x in out):  # pragma: no cover - 映射完整性防御
        raise ValueError("原子来源映射不完整")
    return [x for x in out if x is not None]


def source_statistics(sources: Sequence[AtomSource]) -> dict[str, int]:
    stats: dict[str, int] = {}
    for src in sources:
        stats[src.fragment_id] = stats.get(src.fragment_id, 0) + 1
    return stats


# --------------------------------------------------------------------------- #
# 可读报告
# --------------------------------------------------------------------------- #
def _fmt_node(node: ProductRecord, library: FragmentLibrary | None = None) -> str:
    parts = [f"#{node.product_id}", f"[{node.kind}]", f"layer={node.layer}", f"side={node.side or '-'}"]
    if node.fragment_id:
        name = node.fragment_id
        if library is not None and node.fragment_id in library:
            name = library.get(node.fragment_id).name
        parts.append(f"frag={name}")
    if node.seed_fragment_ids:
        parts.append("units=" + ",".join(node.seed_fragment_ids))
    if node.kind == Kind.PRODUCT.value and node.assessment is not None:
        a = node.assessment
        parts.append(f"status={node.status}")
        parts.append(f"score={a.total_score:.3f}")
        if a.flags:
            parts.append("flags=" + ",".join(a.flags[:4]))
    return " ".join(parts)


def format_lineage(
    db: "Database",
    product_id: int,
    library: FragmentLibrary | None = None,
) -> str:
    """打印 root → target 的装配链与关键信息。"""
    node = db.get_product(int(product_id))
    if node is None:
        raise KeyError(f"产物不存在：{product_id}")
    chain = db.get_ancestors(int(product_id)) + [node]
    lines = []
    lines.append(
        f"产物 #{node.product_id}  smiles={node.smiles}  inchi={node.inchi_key}"
    )
    lines.append(
        f"  kind={node.kind} layer={node.layer} depth_l={node.depth_l} depth_r={node.depth_r} "
        f"formula={node.formula} mw={node.mw:.2f}"
    )
    lines.append("装配链（root → target）:")
    for depth, item in enumerate(chain):
        lines.append(f"  {depth:>2}. {_fmt_node(item, library)}")
        if item.fragment_id:
            lines.append(
                f"      新键: parent_atom={item.site_parent_atom} parent_H={item.site_parent_h} "
                f"frag_atom={item.site_fragment_atom} frag_H={item.site_fragment_h} bond={item.bond_type}"
            )
    stats = source_statistics(node.atom_sources)
    lines.append("片段原子来源统计（片段: 原子数）:")
    for fid, count in sorted(stats.items(), key=lambda kv: -kv[1]):
        name = fid
        if library is not None and fid in library:
            name = f"{library.get(fid).name}({fid})"
        lines.append(f"  - {name}: {count}")
    if node.assessment is not None:
        a = node.assessment
        lines.append("评估:")
        lines.append("  scores: " + ", ".join(f"{k}={v:.3f}" for k, v in a.scores.items()))
        lines.append("  flags: " + (", ".join(a.flags) if a.flags else "无"))
        if a.hard_failures:
            lines.append("  hard_failures: " + ", ".join(a.hard_failures))
        keys = [
            "n_clashes", "n_severe_clashes", "min_contact_ratio", "ring_max_rmsd",
            "junction_dihedral", "sascore", "n_pains", "n_brenk", "n_undefined_stereo",
        ]
        shown = {k: a.metrics[k] for k in keys if k in a.metrics}
        if shown:
            lines.append("  metrics: " + ", ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in shown.items()))
    return "\n".join(lines)


def trace_atom(db: "Database", product_id: int, atom_idx: int) -> str:
    """追溯到某个原子的来源片段/片段原子序号。"""
    node = db.get_product(int(product_id))
    if node is None:
        raise KeyError(f"产物不存在：{product_id}")
    if not (0 <= int(atom_idx) < len(node.atom_sources)):
        raise IndexError(f"atom_idx 越界：{atom_idx}（共 {len(node.atom_sources)} 原子）")
    src = node.atom_sources[int(atom_idx)]
    frag = db.get_fragment(src.fragment_id)
    lines = [f"产物 #{product_id} 原子 {atom_idx}:"]
    if frag is not None:
        lines.append(
            f"  来源片段: {frag.name} ({src.fragment_id})  片段内原子索引: {src.frag_atom_idx}"
        )
        lines.append(f"  片段 SMILES: {frag.smiles}")
        # 片段内该原子的元素
        try:
            frag_mol = chem.load_molblock(frag.molblock)
            element = frag_mol.GetAtomWithIdx(int(src.frag_atom_idx)).GetSymbol()
            lines.append(f"  片段的第 {src.frag_atom_idx} 号原子是 {element}")
        except Exception:  # pragma: no cover
            pass
    else:
        lines.append(f"  来源片段: {src.fragment_id}（片段库里没有该 id） 片段内原子索引: {src.frag_atom_idx}")
    # 该片段在本产物中的全部原子
    same = [i for i, s in enumerate(node.atom_sources) if s.fragment_id == src.fragment_id]
    lines.append(f"  该片段在本产物中的原子索引: {same}")
    return "\n".join(lines)


def format_children_tree(
    db: "Database",
    root_id: int,
    *,
    max_depth: int = 10,
    library: FragmentLibrary | None = None,
) -> str:
    """从某个节点向下打印后代装配树。"""
    lines: list[str] = []

    def walk(node_id: int, depth: int) -> None:
        node = db.get_product(node_id)
        if node is None or depth > max_depth:
            return
        lines.append("  " * depth + f"├─ {_fmt_node(node, library)}")
        children = db.get_children(node_id)
        for child in children[:50]:
            walk(int(child.product_id), depth + 1)
        if len(children) > 50:
            lines.append("  " * (depth + 1) + f"… 其余 {len(children) - 50} 个子节点省略")

    walk(int(root_id), 0)
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# 回放重建（可追溯性的硬校验）
# --------------------------------------------------------------------------- #
@dataclass
class ReplayResult:
    ok: bool = False
    mol: Chem.Mol | None = None
    final_inchi_key: str = ""
    steps: list[dict] = field(default_factory=list)
    error: str = ""


def replay_product(
    db: "Database",
    library: FragmentLibrary,
    product_id: int,
    *,
    splice_config: SpliceConfig | None = None,
    verify: bool = True,
) -> ReplayResult:
    """从 root 重放全部拼接操作，逐节点校验分子身份与原子来源。

    这是"可追溯"的强校验：任何一步拼不出来 / InChIKey 对不上 / 原子来源不一致，
    都说明数据库里的装配链或原子映射有损坏。
    """
    result = ReplayResult()
    try:
        target = db.get_product(int(product_id))
        if target is None:
            raise KeyError(f"产物不存在：{product_id}")
        chain = db.get_ancestors(int(product_id)) + [target]
        root = chain[0]
        if root.kind != Kind.CORE.value:
            raise ValueError(f"装配链根节点不是核心（kind={root.kind}）")
        seed = json.loads(root.seed_json or "{}")
        core = CoreSpec(
            core_id=str(seed.get("core_id", "core")),
            units=[str(u) for u in seed.get("units", [])],
            joins=[tuple(int(v) for v in j) for j in seed.get("joins", [])],
        )
        built = build_core(core, library, splice_config)
        if not built.ok or built.mol is None:
            raise ValueError(f"核心重建失败：{built.error}")
        cur_mol = built.mol
        result.steps.append(
            _replay_step_dict(root, inchi_key=chem.mol_properties(cur_mol)["inchi_key"], ok=True)
        )
        if verify and root.inchi_key and str(chem.mol_properties(cur_mol)["inchi_key"]) != root.inchi_key:
            raise ValueError(f"核心回放 InChIKey 不一致：{root.inchi_key} vs 重放结果")

        for node in chain[1:]:
            if node.fragment_id is None:
                # identity 节点（layers=0：核心本身作为最终产物）：分子不变，仅校验身份/来源
                cur_inchi = str(chem.mol_properties(cur_mol)["inchi_key"])
                if verify and node.inchi_key and cur_inchi != node.inchi_key:
                    raise ValueError(f"节点 #{node.product_id} identity 回放 InChIKey 不一致")
                result.steps.append(
                    _replay_step_dict(node, inchi_key=cur_inchi, ok=True)
                )
                continue
            frag = library.get(node.fragment_id)
            frag_mol = chem.load_molblock(frag.molblock)
            parent_site = SiteRef(int(node.site_parent_atom), int(node.site_parent_h))
            fragment_site = SiteRef(int(node.site_fragment_atom), int(node.site_fragment_h))
            splice = chem.splice_molecules(
                cur_mol, parent_site, frag_mol, fragment_site,
                splice_config or SpliceConfig(),
            )
            step_ok = bool(splice.ok)
            step_info = _replay_step_dict(
                node,
                inchi_key=splice.inchi_key,
                ok=step_ok,
                junction=_junction_to_dict(splice.junction),
                error=splice.error,
            )
            result.steps.append(step_info)
            if not splice.ok or splice.mol is None:
                raise ValueError(f"节点 #{node.product_id} 回放拼接失败：{splice.error}")
            cur_mol = splice.mol
            if verify:
                if node.inchi_key and splice.inchi_key != node.inchi_key:
                    raise ValueError(
                        f"节点 #{node.product_id} InChIKey 不一致：库内 {node.inchi_key}，回放 {splice.inchi_key}"
                    )
                if len(node.atom_sources) and len(node.atom_sources) != splice.n_atoms:
                    raise ValueError(f"节点 #{node.product_id} 原子数不一致")
                # 逐原子来源的完整校验在 verify_provenance() 中沿链累积进行
                if node.n_atoms and splice.n_atoms != node.n_atoms:
                    raise ValueError(f"节点 #{node.product_id} 原子数 {splice.n_atoms} != 库内 {node.n_atoms}")
        result.ok = True
        result.mol = cur_mol
        result.final_inchi_key = str(chem.mol_properties(cur_mol)["inchi_key"])
        if verify and target.inchi_key and result.final_inchi_key != target.inchi_key:
            raise ValueError(
                f"最终产物 InChIKey 不一致：库内 {target.inchi_key}，回放 {result.final_inchi_key}"
            )
        return result
    except Exception as exc:  # noqa: BLE001
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        return result


def _replay_step_dict(
    node: ProductRecord,
    *,
    inchi_key: str,
    ok: bool,
    junction: dict | None = None,
    error: str = "",
) -> dict:
    return {
        "product_id": node.product_id,
        "kind": node.kind,
        "layer": node.layer,
        "fragment_id": node.fragment_id,
        "expected_inchi_key": node.inchi_key,
        "replay_inchi_key": inchi_key,
        "inchi_key_match": (not node.inchi_key) or node.inchi_key == inchi_key,
        "junction": junction,
        "ok": bool(ok) and ((not node.inchi_key) or node.inchi_key == inchi_key),
        "error": error,
    }


# 说明：replay 的逐原子来源强校验放在 verify_provenance()，因为它需要沿链累积 sources。
def verify_provenance(db: "Database", library: FragmentLibrary, product_id: int) -> dict:
    """完整校验：回放重建 + 逐原子来源逐节点比对 + 装配树父子一致性。"""
    report: dict = {"product_id": int(product_id), "errors": [], "ok": True}
    try:
        target = db.get_product(int(product_id))
        if target is None:
            raise KeyError(f"产物不存在：{product_id}")
        chain = db.get_ancestors(int(product_id)) + [target]
        root = chain[0]
        seed = json.loads(root.seed_json or "{}")
        built = build_core(
            CoreSpec(
                core_id=str(seed.get("core_id", "core")),
                units=[str(u) for u in seed.get("units", [])],
                joins=[tuple(int(v) for v in j) for j in seed.get("joins", [])],
                join_bond_type=int(seed.get("join_bond_type", 0) or 0),
            ),
            library,
        )
        if not built.ok or built.mol is None:
            raise ValueError(f"核心重建失败：{built.error}")
        cur_mol = built.mol
        cur_sources = built.atom_sources
        if root.inchi_key and chem.mol_properties(cur_mol)["inchi_key"] != root.inchi_key:
            report["errors"].append(f"core #{root.product_id}: InChIKey mismatch")
        # 组装引擎的 arm 以 molblock 形式跨进程传递：父分子在 worker 里会被重新解析。
        # 回放必须先模拟这一序列化边界，否则父分子的显式立体标签与组装时不同，
        # 会在"新生成的手性中心"上产生 InChIKey 差异（见 test_provenance 回放用例）。
        cur_mol = chem.load_molblock(chem.mol_to_molblock(cur_mol))
        if root.atom_sources and len(root.atom_sources) == len(cur_sources):
            if [(a.fragment_id, a.frag_atom_idx) for a in root.atom_sources] != [
                (a.fragment_id, a.frag_atom_idx) for a in cur_sources
            ]:
                report["errors"].append(f"core #{root.product_id}: atom sources mismatch")
        for node in chain[1:]:
            if node.fragment_id is None:
                # identity 节点：分子不变，校验来源一致
                if node.atom_sources and len(node.atom_sources) == len(cur_sources):
                    if [(a.fragment_id, a.frag_atom_idx) for a in node.atom_sources] != [
                        (a.fragment_id, a.frag_atom_idx) for a in cur_sources
                    ]:
                        report["errors"].append(f"node #{node.product_id}: identity atom sources mismatch")
                continue
            frag = library.get(str(node.fragment_id))
            splice = chem.splice_molecules(
                cur_mol,
                SiteRef(int(node.site_parent_atom), int(node.site_parent_h)),
                chem.load_molblock(frag.molblock),
                SiteRef(int(node.site_fragment_atom), int(node.site_fragment_h)),
            )
            if not splice.ok or splice.mol is None:
                report["errors"].append(f"node #{node.product_id}: replay splice failed: {splice.error}")
                report["ok"] = False
                return report
            cur_mol = splice.mol
            cur_sources = merge_atom_sources(cur_sources, str(node.fragment_id), splice)
            if node.inchi_key and splice.inchi_key != node.inchi_key:
                report["errors"].append(f"node #{node.product_id}: InChIKey mismatch")
            # 中间节点会再次作为下一层 arm 的父分子跨进程传递，同样需要 molblock 往返
            cur_mol = chem.load_molblock(chem.mol_to_molblock(cur_mol))
            if node.atom_sources and len(node.atom_sources) == len(cur_sources):
                if [(a.fragment_id, a.frag_atom_idx) for a in node.atom_sources] != [
                    (a.fragment_id, a.frag_atom_idx) for a in cur_sources
                ]:
                    report["errors"].append(f"node #{node.product_id}: atom sources mismatch")
        report["final_inchi_key"] = chem.mol_properties(cur_mol)["inchi_key"]
        report["n_atoms"] = cur_mol.GetNumAtoms()
        report["ok"] = not report["errors"]
        return report
    except Exception as exc:  # noqa: BLE001
        report["ok"] = False
        report["errors"].append(f"{type(exc).__name__}: {exc}")
        return report


# --------------------------------------------------------------------------- #
# 导出
# --------------------------------------------------------------------------- #
_DEFAULT_EXPORT_FILTERS = {"kind": Kind.PRODUCT.value}


def _iter_records(db: "Database", filters: dict | None = None, *, batch_size: int = 500) -> Iterator[ProductRecord]:
    """默认只导出最终产物（kind='product'）；显式传 filters 可导出中间节点。"""
    params = dict(_DEFAULT_EXPORT_FILTERS if filters is None else filters)
    yield from db.iter_products(batch_size=batch_size, **params)


SDF_PROP_NAMES = [
    "product_id", "name", "smiles", "inchi_key", "formula", "layer", "kind", "status",
    "score_total", "scores", "flags", "fragment_ids", "lineage_ids", "atom_sources_rle",
    "generation_method",
]


def export_sdf_records(
    records: Iterable[ProductRecord],
    path: str | Path,
    *,
    atom_maps: bool = True,
    atom_provenance: bool = True,
) -> int:
    """把给定的产物记录导出为 SDF（供单记录导出 / 自定义筛选使用）。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(path))
    writer.SetProps(list(SDF_PROP_NAMES))
    count = 0
    for record in records:
        mol = chem.load_molblock(record.molblock)
        # 片段 -> map 编号（1..N）
        frag_order: list[str] = []
        for src in record.atom_sources:
            if src.fragment_id not in frag_order:
                frag_order.append(src.fragment_id)
        if atom_maps:
            frag_index = {fid: i + 1 for i, fid in enumerate(frag_order)}
            for atom, src in zip(mol.GetAtoms(), record.atom_sources):
                atom.SetAtomMapNum(int(frag_index.get(src.fragment_id, 0)))
        mol.SetProp("product_id", str(record.product_id))
        mol.SetProp("name", f"molassembly-{record.product_id}")
        mol.SetProp("smiles", record.smiles)
        mol.SetProp("inchi_key", record.inchi_key)
        mol.SetProp("formula", record.formula)
        mol.SetProp("layer", str(record.layer))
        mol.SetProp("kind", record.kind)
        mol.SetProp("status", record.status)
        mol.SetProp("score_total", f"{record.total_score:.4f}")
        if record.assessment is not None:
            mol.SetProp("scores", json.dumps({k: round(v, 4) for k, v in record.assessment.scores.items()}))
            mol.SetProp("flags", ",".join(record.assessment.flags))
        else:
            mol.SetProp("scores", "{}")
            mol.SetProp("flags", "")
        mol.SetProp("fragment_ids", ",".join(frag_order))
        mol.SetProp("lineage_ids", ",".join(str(x) for x in [record.parent_id, record.product_id] if x is not None))
        mol.SetProp(
            "atom_sources_rle",
            atom_sources_to_json(record.atom_sources) if atom_provenance else "",
        )
        mol.SetProp("generation_method", "molassembly core-fragment 3D splice (X-H coupling)")
        writer.write(mol)
        count += 1
    writer.close()
    return count


def export_sdf(
    db: "Database",
    path: str | Path,
    *,
    filters: dict | None = None,
    atom_maps: bool = True,
    atom_provenance: bool = True,
) -> int:
    """导出 SDF（默认只导最终产物）：分子级 provenance 属性 + 可选 atom map 编号。"""
    return export_sdf_records(
        _iter_records(db, filters), path, atom_maps=atom_maps, atom_provenance=atom_provenance
    )


def export_csv(db: "Database", path: str | Path, *, filters: dict | None = None) -> int:
    """导出产物摘要 CSV（不含坐标/molblock）。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = 0
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "product_id", "run_id", "kind", "layer", "depth_l", "depth_r", "parent_id",
            "fragment_id", "smiles", "inchi_key", "formula", "n_atoms", "n_heavy_atoms",
            "mw", "status", "score_total", "flags", "fragment_ids",
        ])
        for record in _iter_records(db, filters):
            flags = ",".join(record.assessment.flags) if record.assessment else ""
            frag_ids = ",".join(dict.fromkeys(s.fragment_id for s in record.atom_sources))
            writer.writerow([
                record.product_id, record.run_id, record.kind, record.layer,
                record.depth_l, record.depth_r, record.parent_id, record.fragment_id or "",
                record.smiles, record.inchi_key, record.formula, record.n_atoms,
                record.n_heavy_atoms, f"{record.mw:.4f}", record.status,
                f"{record.total_score:.4f}", flags, frag_ids,
            ])
            rows += 1
    return rows


def export_jsonl(
    db: "Database",
    path: str | Path,
    *,
    filters: dict | None = None,
    include_molblock: bool = False,
) -> int:
    """导出完整记录 JSONL（默认不含 molblock，可用 SDF 获取坐标）。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with open(path, "w", encoding="utf-8") as fh:
        for record in _iter_records(db, filters):
            data = {
                "product_id": record.product_id,
                "run_id": record.run_id,
                "kind": record.kind,
                "layer": record.layer,
                "depth_l": record.depth_l,
                "depth_r": record.depth_r,
                "parent_id": record.parent_id,
                "fragment_id": record.fragment_id,
                "seed_fragment_ids": record.seed_fragment_ids,
                "smiles": record.smiles,
                "inchi_key": record.inchi_key,
                "formula": record.formula,
                "n_atoms": record.n_atoms,
                "n_heavy_atoms": record.n_heavy_atoms,
                "mw": record.mw,
                "exact_mass": record.exact_mass,
                "status": record.status,
                "scores": record.assessment.scores if record.assessment else {},
                "flags": record.assessment.flags if record.assessment else [],
                "metrics": record.assessment.metrics if record.assessment else {},
                "atom_sources_rle": atom_sources_to_json(record.atom_sources),
                "open_sites": [[s.atom_idx, s.h_idx, s.side] for s in record.open_sites],
            }
            if include_molblock:
                data["molblock"] = record.molblock
            fh.write(json.dumps(data, ensure_ascii=False) + "\n")
            count += 1
    return count


def depict_provenance_svg(record: ProductRecord, *, size: tuple[int, int] = (960, 640), legend: bool = True) -> str:
    """生成 2D 结构 SVG，按来源片段高亮原子（可追溯性可视化）。"""
    mol = chem.load_molblock(record.molblock)
    # 去掉显式 H 后按重原子顺序保留来源（显式 H 位于每个重原子之后/之间，需先记录元素）
    elements = [atom.GetAtomicNum() for atom in mol.GetAtoms()]
    if len(elements) != len(record.atom_sources):
        raise ValueError("molblock 原子数与 atom_sources 长度不一致")
    mol = Chem.RemoveHs(mol)
    frag_order: list[str] = []
    for src in record.atom_sources:
        if src.fragment_id not in frag_order:
            frag_order.append(src.fragment_id)
    heavy_sources = [src for element, src in zip(elements, record.atom_sources) if element > 1]
    highlight_atoms: dict[int, tuple[float, float, float]] = {}
    for idx, src in enumerate(heavy_sources):
        color_idx = frag_order.index(src.fragment_id) if src.fragment_id in frag_order else 0
        highlight_atoms[idx] = _FRAGMENT_COLORS[color_idx % len(_FRAGMENT_COLORS)]
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(int(size[0]), int(size[1]))
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = True
    if legend:
        opts.legendFontSize = 14
    try:
        rdMolDraw2D.PrepareAndDrawMolecule(
            drawer, mol,
            highlightAtoms=list(highlight_atoms.keys()),
            highlightAtomColors=highlight_atoms,
            legend=f"#{record.product_id}  {record.smiles}",
        )
    except Exception:  # pragma: no cover - 老版本兜底
        drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


