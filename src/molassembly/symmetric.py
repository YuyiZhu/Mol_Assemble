"""对称组合模式（symmetric growth，owner: Lead）。

用户设定：CORE（1 或 2 个片段）必须具有对称性；两条臂使用**相同 fragment**，
分别从 CORE 的两个对称位点接入；下一层再从上一层 fragment 的对称位点继续，
从而直接枚举 C2 对称的产物，而不是左右臂自由组合。

实现要点：
* CORE：单片段时选两个 symmetry_rank 相同（且 H 数相同）的位点；两片段时要求两个
  单元是同一 fragment、且 build_core 的两个开放位点对称（用 core.open_sites 或自动
  生成后校验）。
* 生长计划：每层选 1 个 fragment；左右两臂分别使用该 fragment 的两个对称位点
  （attach pair）；非末端层再选两个对称的 growth 位点，供下一层继续。
* 组装：先沿左臂逐层 splice，再沿右臂逐层 splice；节点按顺序写入 DB，
  现有 `verify_provenance` 可直接回放校验。
* 支持 xtb_filter：每层左右 splice 后分别做 xTB 优化和连接位点二面角检查。
"""

from __future__ import annotations

import logging
import time
from collections import defaultdict
from dataclasses import dataclass, replace
from typing import Any, Callable, Iterable, Sequence

import numpy as np
from rdkit import Chem

from . import assess, chem, provenance
from .config import AssemblyConfig, CoreSpec, PrepConfig, SpliceConfig, config_to_dict
from .db import Database
from .fragments import FragmentLibrary
from .models import (
    Kind,
    OpenSite,
    ProductRecord,
    SiteSpec,
    Status,
    utcnow_str,
)

logger = logging.getLogger(__name__)

ProgressCallback = Callable[[dict], None]
_MAX_PLANS = 2000


@dataclass(frozen=True)
class SymLayer:
    """一层对称生长计划。"""

    fragment_id: str
    attach: tuple[SiteSpec, SiteSpec]      # (L, R) 两个对称 attach 位点
    growth: tuple[SiteSpec, SiteSpec] | None  # 下一层的对称 growth 位点；末端为 None


def _site_rank_in_mol(mol: Chem.Mol) -> list[int]:
    try:
        return list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    except Exception:  # pragma: no cover
        return list(chem._canonical_ranks(mol))


def _symmetric_open_pair(
    mol: Chem.Mol,
    open_sites: Sequence[OpenSite],
) -> bool:
    """两个开放位点在整分子中是否对称等价（用 canonical ranks 判断）。"""
    if len(open_sites) != 2:
        return False
    ranks = _site_rank_in_mol(mol)
    try:
        return int(ranks[open_sites[0].atom_idx]) == int(ranks[open_sites[1].atom_idx])
    except IndexError:  # pragma: no cover
        return False


def _distance(mol: Chem.Mol, a: int, b: int) -> float:
    conf = mol.GetConformer()
    pa = np.asarray(conf.GetAtomPosition(int(a)), dtype=np.float64)
    pb = np.asarray(conf.GetAtomPosition(int(b)), dtype=np.float64)
    return float(np.linalg.norm(pa - pb))


def _prepare_core(
    config: AssemblyConfig,
    library: FragmentLibrary,
) -> tuple[provenance.CoreBuildResult, CoreSpec]:
    """构建对称 core，返回 (build_result, 实际使用的 CoreSpec)。"""
    core = replace(config.core)
    units = list(core.units)
    if not units:
        raise ValueError("symmetric 模式需要 core.units")
    if len(units) > 2:
        raise ValueError("core 最多 2 个片段")
    if len(units) == 2 and units[0] != units[1]:
        raise ValueError("symmetric 模式要求两片段 core 的两个单元是同一个 fragment")

    if len(units) == 2:
        if core.open_sites is not None:
            seed = provenance.build_core(core, library, config.splice)
            if not seed.ok or seed.mol is None:
                raise ValueError(f"核心构建失败：{seed.error}")
            if not _symmetric_open_pair(seed.mol, seed.open_sites):
                raise ValueError("两片段 core.open_sites 指定的位点不对称")
            return seed, core
        probe = provenance.build_core(replace(core, open_sites=None), library, config.splice)
        if not probe.ok or probe.mol is None:
            raise ValueError(f"核心构建失败：{probe.error}")
        candidates: list[tuple[float, list[int]]] = []
        sites = list(probe.available_sites)
        groups: dict[tuple[int, int], list[int]] = defaultdict(list)
        for idx, site in enumerate(sites):
            groups[(site.symmetry_rank, site.h_count)].append(idx)
        for key in sorted(groups):
            items = sorted(groups[key])
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    if sites[items[i]].atom_idx == sites[items[j]].atom_idx:
                        continue
                    dist = _distance(probe.mol, sites[items[i]].atom_idx, sites[items[j]].atom_idx)
                    candidates.append((dist, [items[i], items[j]]))
        for _, pair in sorted(candidates, key=lambda item: (-item[0], item[1])):
            trial = replace(core, open_sites=pair)
            seed = provenance.build_core(trial, library, config.splice)
            if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                return seed, trial
        raise ValueError(
            "两片段 core 找不到对称的开放位点；请用 core.open_sites 显式指定一对对称位点"
        )

    if len(units) == 1:
        frag = library.get(units[0])
        if core.open_sites is None:
            groups: dict[tuple[int, int], list[tuple[int, SiteSpec]]] = defaultdict(list)
            for idx, site in enumerate(frag.sites):
                groups[(site.symmetry_rank, site.h_count)].append((idx, site))
            best: tuple[float, list[int]] | None = None
            frag_mol = chem.load_molblock(frag.molblock)
            for key in sorted(groups):
                items = sorted(groups[key], key=lambda item: item[0])
                for i in range(len(items)):
                    for j in range(i + 1, len(items)):
                        if items[i][1].atom_idx == items[j][1].atom_idx:
                            continue
                        dist = _distance(frag_mol, items[i][1].atom_idx, items[j][1].atom_idx)
                        candidate = (dist, [items[i][0], items[j][0]])
                        if best is None or candidate[0] > best[0]:
                            best = candidate
            if best is None:
                raise ValueError(
                    f"core 片段 {frag.fragment_id!r} 没有两个对称等价位点，无法对称生长"
                )
            core.open_sites = best[1]
        else:
            if len(core.open_sites) != 2:
                raise ValueError("symmetric core.open_sites 必须是两个位点序号")
            try:
                left = frag.sites[int(core.open_sites[0])]
                right = frag.sites[int(core.open_sites[1])]
            except IndexError as exc:
                raise ValueError(f"core.open_sites 越界：{core.open_sites}") from exc
            if left.symmetry_rank != right.symmetry_rank or left.h_count != right.h_count:
                raise ValueError("symmetric core.open_sites 不是对称等价位点（rank/H 数不同）")

    seed = provenance.build_core(core, library, config.splice)
    if not seed.ok or seed.mol is None:
        raise ValueError(f"核心构建失败：{seed.error}")
    if not _symmetric_open_pair(seed.mol, seed.open_sites):
        raise ValueError(
            "core 的两个开放位点不对称（canonical ranks 不同）；"
            "请换对称 core，或用 core.open_sites 指定对称位点"
        )
    return seed, core


def _candidate_fragments(
    config: AssemblyConfig,
    library: FragmentLibrary,
) -> list[str]:
    ids = list(config.fragment_ids) if config.fragment_ids else list(library.ids())
    return sorted(ids)


def _arm_pairs(
    sites: Iterable[SiteSpec],
    *,
    h_count: int | None = None,
) -> list[tuple[SiteSpec, SiteSpec]]:
    """返回同一 fragment 中对称等价位点对；允许左右使用同一个 site index。

    左右臂各自使用**独立的 fragment 副本**，因此左臂 attach(site A) 与右臂
    attach(site A) 是合法的；这是生成 "两层之间双键" 的关键（片段5 只有两个 2H
    位点：core 侧用一个，生长侧用另一个，但两个臂的副本各自独立）。
    """
    groups: dict[tuple[int, int], list[SiteSpec]] = defaultdict(list)
    for site in sites:
        if h_count is not None and site.h_count != h_count:
            continue
        groups[(site.symmetry_rank, site.h_count)].append(site)
    pairs: list[tuple[SiteSpec, SiteSpec]] = []
    for key in sorted(groups):
        items = sorted(groups[key], key=lambda s: (s.atom_idx, s.h_idx))
        for a in items:
            for b in items:
                pairs.append((a, b))
    return pairs


def _enumerate_plans(
    config: AssemblyConfig,
    library: FragmentLibrary,
    core_open_h: int,
    *,
    max_plans: int = _MAX_PLANS,
) -> list[list[SymLayer]]:
    """枚举对称生长计划（左右臂是独立 fragment 副本）。"""
    layers = int(config.layers)
    if layers <= 0:
        return [[]]
    candidates = _candidate_fragments(config, library)
    plans: list[list[SymLayer]] = []

    def rec(depth: int, parent_h: int, acc: list[SymLayer]) -> None:
        if len(plans) >= max_plans:
            return
        terminal = depth == layers
        for fid in candidates:
            frag = library.get(fid)
            for attach in _arm_pairs(frag.sites, h_count=parent_h):
                if terminal:
                    plans.append(acc + [SymLayer(fid, attach, None)])
                    if len(plans) >= max_plans:
                        return
                    continue
                # 左右副本各自只用掉自己的 attach 位点；另一侧的 attach 位点在该副本里仍可作生长位点
                for growth in _arm_pairs(frag.sites):
                    if growth[0].atom_idx == attach[0].atom_idx:
                        continue
                    if growth[1].atom_idx == attach[1].atom_idx:
                        continue
                    rec(depth + 1, int(growth[0].h_count), acc + [SymLayer(fid, attach, growth)])
                    if len(plans) >= max_plans:
                        return

    rec(1, int(core_open_h), [])
    return plans

def _core_site_h_count(mol: Chem.Mol, site: OpenSite) -> int:
    atom = mol.GetAtomWithIdx(int(site.atom_idx))
    return sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1)


def _filter_splice_with_xtb(
    mol: Chem.Mol,
    junction: object,
    config: AssemblyConfig,
    counters: dict,
) -> Chem.Mol | None:
    """对一次 splice 后的完整分子做 xTB 优化，并检查该新键的二面角。

    对称模式里左/右臂是独立片段副本；每层左右各自 splice 后都调用本函数，
    从而等价于“成对过滤”：任一侧 xTB 失败或二面角超阈值，该分支丢弃。
    返回优化后的分子；失败/拒绝返回 None。
    """
    from . import prep as prep_mod

    xtb_cfg = config.xtb_filter
    prep_cfg = PrepConfig(
        method="xtb",
        xtb_bin=str(xtb_cfg.xtb_bin),
        xtb_gfn=str(xtb_cfg.gfn),
        xtb_timeout_sec=float(xtb_cfg.timeout_sec),
        require_xtb=True,
    )
    opt_mol, _energy, _version, error = prep_mod.optimize_with_xtb(mol, prep_cfg)
    if opt_mol is None:
        counters["xtb_fail"] += 1
        logger.warning("symmetric xTB 优化失败，丢弃分支：%s", error)
        return None
    angle = None
    definition = "unavailable"
    if junction is not None:
        angle, definition = chem.junction_dihedral(
            opt_mol, int(junction.parent_atom), int(junction.fragment_atom)
        )
    if angle is not None and angle > float(xtb_cfg.max_dihedral_deg):
        counters["xtb_rejected"] += 1
        logger.debug(
            "symmetric xTB 二面角超阈值：%.2f > %.2f (%s)",
            angle, float(xtb_cfg.max_dihedral_deg), definition,
        )
        return None
    counters["xtb_opt"] += 1
    return opt_mol


def _record_arm(
    *,
    run_id: str,
    kind: str,
    layer: int,
    parent_id: int | None,
    side: str,
    fragment_id: str,
    depth_l: int,
    depth_r: int,
    mol: Chem.Mol,
    sources: Sequence,
    junction: Any,
    open_sites: Sequence[OpenSite],
    bond_type: int,
    status: str,
) -> ProductRecord:
    props = chem.mol_properties(mol)
    return ProductRecord(
        run_id=run_id,
        kind=kind,
        layer=int(layer),
        parent_id=parent_id,
        fragment_id=fragment_id,
        depth_l=int(depth_l),
        depth_r=int(depth_r),
        smiles=str(props["smiles"]),
        inchi_key=str(props["inchi_key"]),
        molblock=chem.mol_to_molblock(mol),
        formula=str(props["formula"]),
        n_atoms=int(props["n_atoms"]),
        n_heavy_atoms=int(props["n_heavy_atoms"]),
        exact_mass=float(props["exact_mass"]),
        mw=float(props["mw"]),
        bond_type=int(bond_type),
        site_parent_atom=int(junction.parent_site_atom),
        site_parent_h=int(junction.parent_site_h),
        site_fragment_atom=int(junction.fragment_site_atom),
        site_fragment_h=int(junction.fragment_site_h),
        side=str(side),
        atom_sources=list(sources),
        open_sites=list(open_sites),
        seed_json="",
        status=status,
        created_at=utcnow_str(),
        updated_at=utcnow_str(),
    )


def _build_for_plan(
    db: Database,
    library: FragmentLibrary,
    config: AssemblyConfig,
    seed: provenance.CoreBuildResult,
    core_id: int,
    core_spec: CoreSpec,
    plan: list[SymLayer],
    run_id: str,
    counters: dict[str, int],
) -> list[int]:
    """按计划组装一个对称产物；返回新插入的 product_id 列表。"""
    mol = Chem.Mol(seed.mol)
    sources = list(seed.atom_sources)
    left_site = seed.open_sites[0]
    right_site = seed.open_sites[1]
    last_left_id = core_id
    last_right_id = core_id
    last_junction = None
    right_parent_atom = int(right_site.atom_idx)
    right_parent_h = int(right_site.h_idx)

    # ---- 左臂 ----
    left_parent_atom = int(left_site.atom_idx)
    left_parent_h = int(left_site.h_idx)
    for depth, layer in enumerate(plan, 1):
        frag = library.get(layer.fragment_id)
        attach = layer.attach[0]
        counters["splice_jobs"] += 1
        splice = chem.splice_molecules(
            mol,
            chem.SiteRef(left_parent_atom, left_parent_h),
            chem.load_molblock(frag.molblock),
            chem.SiteRef(attach.atom_idx, attach.h_idx),
            config.splice,
        )
        if not splice.ok or splice.mol is None:
            counters["splice_fail"] += 1
            return []
        counters["splice_ok"] += 1
        sources = provenance.merge_atom_sources(sources, layer.fragment_id, splice)
        mol = splice.mol
        last_junction = splice.junction
        if config.xtb_filter.enabled:
            filtered = _filter_splice_with_xtb(mol, last_junction, config, counters)
            if filtered is None:
                return []
            mol = filtered
        # 左臂删除 H 后原子索引会前移；右侧 core 位点需要同步映射
        right_parent_atom = int(splice.merged_to_final.get(right_parent_atom, right_parent_atom))
        right_parent_h = int(splice.merged_to_final.get(right_parent_h, right_parent_h))
        grow = None
        if layer.growth is not None:
            g = layer.growth[0]
            ga = splice.merged_to_final.get(splice.num_parent_atoms + int(g.atom_idx))
            gh = splice.merged_to_final.get(splice.num_parent_atoms + int(g.h_idx))
            if ga is not None and gh is not None:
                grow = OpenSite(int(ga), int(gh), "L")
        rec = _record_arm(
            run_id=run_id,
            kind=Kind.ARM.value,
            layer=depth,
            parent_id=last_left_id,
            side="L",
            fragment_id=layer.fragment_id,
            depth_l=depth,
            depth_r=0,
            mol=mol,
            sources=sources,
            junction=last_junction,
            open_sites=[grow] if grow is not None else [],
            bond_type=int(last_junction.bond_type) if last_junction else 1,
            status=Status.INTERMEDIATE.value,
        )
        pid = db.insert_product(rec)
        if pid is None:
            return []
        db_id = int(pid)
        counters["inserted"]["arm"] += 1
        last_left_id = db_id
        if grow is not None:
            left_parent_atom, left_parent_h = grow.atom_idx, grow.h_idx

    # ---- 右臂 ----
    for depth, layer in enumerate(plan, 1):
        frag = library.get(layer.fragment_id)
        attach = layer.attach[1]
        counters["splice_jobs"] += 1
        splice = chem.splice_molecules(
            mol,
            chem.SiteRef(right_parent_atom, right_parent_h),
            chem.load_molblock(frag.molblock),
            chem.SiteRef(attach.atom_idx, attach.h_idx),
            config.splice,
        )
        if not splice.ok or splice.mol is None:
            counters["splice_fail"] += 1
            return []
        counters["splice_ok"] += 1
        sources = provenance.merge_atom_sources(sources, layer.fragment_id, splice)
        mol = splice.mol
        last_junction = splice.junction
        if config.xtb_filter.enabled:
            filtered = _filter_splice_with_xtb(mol, last_junction, config, counters)
            if filtered is None:
                return []
            mol = filtered
        grow = None
        if layer.growth is not None:
            g = layer.growth[1]
            ga = splice.merged_to_final.get(splice.num_parent_atoms + int(g.atom_idx))
            gh = splice.merged_to_final.get(splice.num_parent_atoms + int(g.h_idx))
            if ga is not None and gh is not None:
                grow = OpenSite(int(ga), int(gh), "R")

        parent_id = last_left_id if depth == 1 else last_right_id
        if depth < len(plan):
            rec = _record_arm(
                run_id=run_id,
                kind=Kind.ARM.value,
                layer=len(plan),
                parent_id=parent_id,
                side="R",
                fragment_id=layer.fragment_id,
                depth_l=len(plan),
                depth_r=depth,
                mol=mol,
                sources=sources,
                junction=last_junction,
                open_sites=[grow] if grow is not None else [],
                bond_type=int(last_junction.bond_type) if last_junction else 1,
                status=Status.INTERMEDIATE.value,
            )
            pid = db.insert_product(rec)
            if pid is None:
                return []
            last_right_id = int(pid)
            counters["inserted"]["arm"] += 1
            if grow is not None:
                right_parent_atom, right_parent_h = grow.atom_idx, grow.h_idx
            continue

        # 最后一个 splice 直接生成最终产物
        props = chem.mol_properties(mol)
        junction_atoms = (
            [int(last_junction.parent_atom), int(last_junction.fragment_atom)]
            if last_junction is not None
            else []
        )
        assessment = assess.assess_molecule(
            mol,
            config.assess,
            junction_atoms=junction_atoms,
            context={
                "layer": len(plan),
                "n_fragments": len({s.fragment_id for s in sources}),
                "bond_type": int(last_junction.bond_type) if last_junction else 1,
            },
        )
        counters["assessed"] += 1
        if assessment.status == Status.REJECT.value and not config.store_rejected:
            counters["rejected"] += 1
            return []
        if config.dedupe_against_db and db.get_product_by_inchi_key(
            str(props["inchi_key"]), kind=Kind.PRODUCT.value
        ) is not None:
            counters["duplicates"]["product"] += 1
            return []
        rec = ProductRecord(
            run_id=run_id,
            kind=Kind.PRODUCT.value,
            layer=len(plan),
            parent_id=parent_id,
            fragment_id=layer.fragment_id,
            depth_l=len(plan),
            depth_r=depth,
            smiles=str(props["smiles"]),
            inchi_key=str(props["inchi_key"]),
            molblock=chem.mol_to_molblock(mol),
            formula=str(props["formula"]),
            n_atoms=int(props["n_atoms"]),
            n_heavy_atoms=int(props["n_heavy_atoms"]),
            exact_mass=float(props["exact_mass"]),
            mw=float(props["mw"]),
            bond_type=int(last_junction.bond_type) if last_junction else 1,
            site_parent_atom=int(last_junction.parent_site_atom) if last_junction else None,
            site_parent_h=int(last_junction.parent_site_h) if last_junction else None,
            site_fragment_atom=int(last_junction.fragment_site_atom) if last_junction else None,
            site_fragment_h=int(last_junction.fragment_site_h) if last_junction else None,
            side="R",
            atom_sources=list(sources),
            open_sites=[],
            seed_json="",
            assessment=assessment,
            status=assessment.status,
            created_at=utcnow_str(),
            updated_at=utcnow_str(),
        )
        pid = db.insert_product(rec)
        if pid is None:
            counters["duplicates"]["product"] += 1
            return []
        counters["inserted"]["product"] += 1
        counters["final_ids"].append(int(pid))
        return [int(pid)]


def run_symmetric_assembly(
    db: Database,
    library: FragmentLibrary,
    config: AssemblyConfig,
    *,
    progress: ProgressCallback | None = None,
) -> Any:
    """对称组合入口；返回与 run_assembly 兼容的 AssemblyRunResult。"""
    from .assembly import AssemblyRunResult

    started = time.perf_counter()
    result = AssemblyRunResult()
    stats: dict[str, Any] = {
        "layers": int(config.layers),
        "symmetric": True,
        "splice_jobs": 0,
        "splice_ok": 0,
        "splice_fail": 0,
        "dedupe_in_run": 0,
        "dedupe_db": 0,
        "missing_identity": 0,
        "rejected": 0,
        "assessed": 0,
        "xtb_opt": 0,
        "xtb_rejected": 0,
        "xtb_fail": 0,
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "truncated": False,
        "phase_l": {},
        "phase_r": {},
        "timings": {"splice_sec": 0.0, "assess_sec": 0.0, "insert_sec": 0.0},
        "elapsed_sec": 0.0,
        "final_products": 0,
    }
    counters = {
        "splice_jobs": 0,
        "splice_ok": 0,
        "splice_fail": 0,
        "assessed": 0,
        "rejected": 0,
        "xtb_opt": 0,
        "xtb_rejected": 0,
        "xtb_fail": 0,
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "final_ids": [],
    }
    run_id = config.run_id or f"{time.strftime('%Y%m%d-%H%M%S')}-sym-{int(time.time()*1000)%100000:05d}"
    result.run_id = run_id
    try:
        if config.xtb_filter.enabled:
            from . import prep as prep_mod

            if not prep_mod.xtb_available(config.xtb_filter.xtb_bin):
                raise ValueError(
                    "xtb_filter 已启用，但 xTB 不可用："
                    f"{config.xtb_filter.xtb_bin!r}（请安装 xTB 或关闭 xtb_filter）"
                )
        if not library:
            raise ValueError("片段库为空")
        if config.layers <= 0:
            raise ValueError("symmetric 模式要求 layers >= 1")

        seed, core_spec = _prepare_core(config, library)
        open_h = [_core_site_h_count(seed.mol, s) for s in seed.open_sites]
        if len(set(open_h)) != 1:
            raise ValueError(f"core 两个对称开放位点的 H 数不一致：{open_h}")
        plans = _enumerate_plans(config, library, open_h[0], max_plans=_MAX_PLANS)
        if not plans:
            raise ValueError("没有对称生长计划：请检查片段库是否有成对对称位点")
        if config.max_states_per_layer:
            plans = plans[: int(config.max_states_per_layer)]
            stats["truncated"] = len(plans) >= int(config.max_states_per_layer)
        if progress:
            progress({"event": "run_start", "symmetric": True, "run_id": run_id, "plans": len(plans)})

        db.create_run(run_id, config_to_dict(config))
        now = utcnow_str()
        core_rec = ProductRecord(
            run_id=run_id,
            kind=Kind.CORE.value,
            layer=0,
            parent_id=None,
            fragment_id=None,
            seed_fragment_ids=list(seed.seed_fragment_ids),
            depth_l=0,
            depth_r=0,
            smiles=seed.smiles,
            inchi_key=seed.inchi_key,
            molblock=seed.molblock,
            formula=seed.formula,
            n_atoms=seed.n_atoms,
            n_heavy_atoms=seed.n_heavy_atoms,
            exact_mass=seed.exact_mass,
            mw=seed.mw,
            bond_type=1,
            atom_sources=seed.atom_sources,
            open_sites=seed.open_sites,
            seed_json=seed.seed_json,
            status=Status.CORE.value,
            created_at=now,
            updated_at=now,
        )
        pid = db.insert_product(core_rec)
        if pid is None:
            raise RuntimeError("core 节点写入失败")
        core_id = int(pid)
        counters["inserted"]["core"] += 1

        for idx, plan in enumerate(plans):
            _build_for_plan(db, library, config, seed, core_id, core_spec, plan, run_id, counters)
            if config.max_products is not None and counters["inserted"]["product"] >= int(config.max_products):
                stats["truncated"] = True
                break
            if progress and idx % 10 == 0:
                progress({"event": "plan_done", "done": idx + 1, "total": len(plans),
                          "products": counters["inserted"]["product"]})
        stats.update(counters)
        stats["final_products"] = counters["inserted"]["product"]
        stats["elapsed_sec"] = time.perf_counter() - started
        stats["timings"]["splice_sec"] = 0.0
        db.finish_run(run_id, status="completed", stats=stats)
        result.ok = True
        result.stats = stats
        result.final_product_ids = list(counters["final_ids"])
        return result
    except Exception as exc:  # noqa: BLE001
        logger.exception("对称组合失败")
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        result.stats = stats
        try:
            db.finish_run(run_id, status="failed", stats=stats)
        except Exception:
            pass
        return result


def find_auto_symmetric_cores(
    library: FragmentLibrary,
    *,
    types: tuple[str, ...] = ("single", "double"),
    max_per_type: int = 1,
) -> list[CoreSpec]:
    """从片段库自动挑选对称 core（单片段 / 双片段）。

    - single: 片段内有两个 symmetry_rank 相同的位点；
    - double: 两个相同 fragment 通过位点 join，且 build_core 的两个开放位点对称。
    `types` 可只含 "single" 或 "double"。
    """
    cores: list[CoreSpec] = []
    frags = list(library)
    if "single" in types:
        singles: list[tuple[float, CoreSpec]] = []
        for frag in frags:
            groups: dict[tuple[int, int], list[tuple[int, SiteSpec]]] = defaultdict(list)
            for idx, site in enumerate(frag.sites):
                groups[(site.symmetry_rank, site.h_count)].append((idx, site))
            best: tuple[float, list[int]] | None = None
            frag_mol = chem.load_molblock(frag.molblock)
            for key in sorted(groups):
                items = sorted(groups[key], key=lambda item: item[0])
                for i in range(len(items)):
                    for j in range(i + 1, len(items)):
                        if items[i][1].atom_idx == items[j][1].atom_idx:
                            continue
                        d = _distance(frag_mol, items[i][1].atom_idx, items[j][1].atom_idx)
                        cand = (d, [items[i][0], items[j][0]])
                        if best is None or cand[0] > best[0]:
                            best = cand
            if best is None:
                continue
            core = CoreSpec(
                core_id=f"auto-single-{frag.fragment_id}",
                units=[frag.fragment_id],
                open_sites=best[1],
            )
            try:
                seed = provenance.build_core(core, library, SpliceConfig())
            except Exception:
                continue
            if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                singles.append((best[0], core))
        singles.sort(key=lambda item: -item[0])
        cores.extend(core for _, core in singles[:max_per_type])

    if "double" in types:
        doubles: list[tuple[float, CoreSpec]] = []
        for frag in frags:
            if len(frag.sites) < 2:
                continue
            n = len(frag.sites)
            found = False
            for i in range(n):
                for j in range(i, n):
                    probe_core = CoreSpec(
                        core_id=f"auto-double-{frag.fragment_id}-{i}-{j}",
                        units=[frag.fragment_id, frag.fragment_id],
                        joins=[(i, j)],
                    )
                    try:
                        probe = provenance.build_core(probe_core, library, SpliceConfig())
                    except Exception:
                        continue
                    if not probe.ok or probe.mol is None:
                        continue
                    groups2: dict[tuple[int, int], list[tuple[int, SiteSpec]]] = defaultdict(list)
                    for idx, site in enumerate(probe.available_sites):
                        groups2[(site.symmetry_rank, site.h_count)].append((idx, site))
                    for key in sorted(groups2):
                        items = sorted(groups2[key], key=lambda item: item[0])
                        for a in range(len(items)):
                            for b in range(a + 1, len(items)):
                                if items[a][1].atom_idx == items[b][1].atom_idx:
                                    continue
                                trial = replace(probe_core, open_sites=[items[a][0], items[b][0]])
                                try:
                                    seed = provenance.build_core(trial, library, SpliceConfig())
                                except Exception:
                                    continue
                                if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                                    dist = _distance(probe.mol, items[a][1].atom_idx, items[b][1].atom_idx)
                                    doubles.append((dist, trial))
                                    found = True
                                    break
                            if found:
                                break
                        if found:
                            break
                    if found:
                        break
        doubles.sort(key=lambda item: -item[0])
        cores.extend(core for _, core in doubles[:max_per_type])
    return cores


class AutoCoreSelector:
    """从片段库中自动挑选对称 core。

    这是对 :func:`find_auto_symmetric_cores` 的面向对象封装，便于控制文件、
    服务端任务和单元测试注入不同片段库/策略。

    Args:
        library: 片段库。
        types: 要搜索的 core 类型，可包含 ``"single"`` / ``"double"``。
        max_per_type: 每种类型最多返回多少个候选。
    """

    def __init__(
        self,
        library: FragmentLibrary,
        *,
        types: tuple[str, ...] = ("single", "double"),
        max_per_type: int = 1,
    ) -> None:
        self.library = library
        self.types = types
        self.max_per_type = int(max_per_type)

    def select(self) -> list[CoreSpec]:
        """返回按对称性/位点距离挑选出的 core 列表。"""
        return find_auto_symmetric_cores(
            self.library, types=self.types, max_per_type=self.max_per_type
        )
