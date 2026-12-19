"""对称组合模式（symmetric growth，owner: Lead）。

用户设定：CORE（1 或 2 个片段）必须具有对称性；两条臂使用**相同 fragment**，
分别从 CORE 的两个对称位点接入；下一层再从上一层 fragment 的对称位点继续，
从而直接枚举 C2 对称的产物，而不是左右臂自由组合。

实现要点：
* CORE：单片段时选两个 symmetry_rank 相同（且 H 数相同）的位点；两片段时要求两个
  单元是同一 fragment、且 build_core 的两个开放位点对称（用 core.open_sites 或自动
  生成后校验）。
* 生长：每层以一个 fragment 为一个候选 job；左右两臂使用该 fragment 的两个
  对称位点（attach pair），非末端层再选对称 growth 位点；xTB/几何失败只跳过
  当前候选 job，父状态保留，继续尝试其他 fragment。
* 组装：逐层先左后右成对拼接；`n_workers` 用线程池并行候选片段 job（xTB 子进程并行），
  节点写入仍由主线程串行完成；`verify_provenance` 可回放。
* 支持 xtb_filter：每层左侧 splice 后做一次 xTB+二面角检查，右侧 splice 后再做
  一次；任一侧失败/超阈值只淘汰当前候选片段 job。
* 对称性：有序 (attach, growth) 位点对轨道检查 + 每层整图交换两臂检查；
  verify_3d_c2 可额外检查 180° 空间旋转（Kabsch/RMSD）。
"""

from __future__ import annotations

import logging
import os
import random
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field, replace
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


def _labeled_site_pair_key(
    mol: Chem.Mol,
    attach_atom: int,
    growth_atom: int,
) -> str:
    """返回 (attach 位点, growth 位点) 在片段自同构下的有序对轨道签名。

    仅比较 attach 与 growth 各自的 symmetry_rank 不够：以苯环为例，固定一个
    attach 位点后，growth 位点仍可能是邻/间/对位，三者对应不同产物。这里用
    同位素标记两个位点后做 canonical SMILES 比较，确认左右两份片段拷贝的
    (attach, growth) 有序对属于同一自同构轨道。
    """
    m = Chem.Mol(mol)
    a = int(attach_atom)
    b = int(growth_atom)
    m.GetAtomWithIdx(a).SetIsotope(100)
    if b != a:
        m.GetAtomWithIdx(b).SetIsotope(200)
    return Chem.MolToSmiles(m, isomericSmiles=True, canonical=True)


def _labeled_arm_smiles(
    mol: Chem.Mol,
    left_atoms: set[int],
    right_atoms: set[int],
    *,
    swap_labels: bool,
) -> str:
    m = Chem.Mol(mol)
    left_iso, right_iso = (200, 100) if swap_labels else (100, 200)
    for idx in left_atoms:
        if 0 <= int(idx) < m.GetNumAtoms():
            m.GetAtomWithIdx(int(idx)).SetIsotope(left_iso)
    for idx in right_atoms:
        if 0 <= int(idx) < m.GetNumAtoms():
            m.GetAtomWithIdx(int(idx)).SetIsotope(right_iso)
    return Chem.MolToSmiles(m, isomericSmiles=True, canonical=True)


def _arms_graph_symmetric(
    mol: Chem.Mol,
    left_atoms: set[int],
    right_atoms: set[int],
) -> bool:
    """检查整个分子图是否存在交换左右两臂的图自同构。

    给左右臂原子分别打上不同同位素标记，再比较“原标记”和“交换标记”的
    canonical SMILES；core 不打标记，可参与自同构。
    """
    if not left_atoms or not right_atoms:
        return False
    return _labeled_arm_smiles(mol, left_atoms, right_atoms, swap_labels=False) == _labeled_arm_smiles(
        mol, left_atoms, right_atoms, swap_labels=True
    )


def _arm_swap_matches(mol: Chem.Mol, left_atoms: set[int], right_atoms: set[int], max_matches: int = 64) -> list[tuple[int, ...]]:
    """返回交换左右臂标记后的图同构映射（query atom -> target atom）。"""
    target = Chem.Mol(mol)
    query = Chem.Mol(mol)
    for idx in left_atoms:
        if 0 <= int(idx) < target.GetNumAtoms():
            target.GetAtomWithIdx(int(idx)).SetIsotope(100)
            query.GetAtomWithIdx(int(idx)).SetIsotope(200)
    for idx in right_atoms:
        if 0 <= int(idx) < target.GetNumAtoms():
            target.GetAtomWithIdx(int(idx)).SetIsotope(200)
            query.GetAtomWithIdx(int(idx)).SetIsotope(100)
    try:
        return list(target.GetSubstructMatches(query, uniquify=False, useChirality=False, maxMatches=max_matches))
    except Exception:
        return []


def _kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> tuple[float, float]:
    """Kabsch 对齐，返回 (RMSD, 旋转角弧度)；det(R)=+1（手性旋转）。"""
    pc = p - p.mean(axis=0)
    qc = q - q.mean(axis=0)
    h = pc.T @ qc
    u, _, vt = np.linalg.svd(h)
    d = float(np.sign(np.linalg.det(vt.T @ u.T)) or 1.0)
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    rotated = pc @ r.T
    rmsd = float(np.sqrt(np.mean(np.sum((rotated - qc) ** 2, axis=1))))
    cos_angle = float(np.clip((np.trace(r) - 1.0) / 2.0, -1.0, 1.0))
    return rmsd, float(np.arccos(cos_angle))


def _arms_3d_c2(
    mol: Chem.Mol,
    left_atoms: set[int],
    right_atoms: set[int],
    tolerance: float,
) -> bool:
    """近似三维 C2：图交换映射下存在 180° 手性旋转，RMSD <= tolerance（Å）。"""
    matches = _arm_swap_matches(mol, left_atoms, right_atoms)
    if not matches:
        return False
    coords = np.asarray(mol.GetConformer().GetPositions(), dtype=np.float64)
    n = len(coords)
    for mapping in matches:
        if len(mapping) != n:
            continue
        perm = np.asarray(mapping, dtype=np.int64)
        if len(set(int(x) for x in perm)) != n:
            continue
        rmsd, angle = _kabsch_rmsd(coords, coords[perm])
        if rmsd <= float(tolerance) and abs(angle - np.pi) <= np.deg2rad(15.0):
            return True
    return False


def _map_atom_set(atoms: set[int], mapping: dict[int, int]) -> set[int]:
    return {int(mapping[i]) for i in atoms if i in mapping}


def _new_fragment_atoms(splice) -> set[int]:
    old = {int(splice.num_parent_atoms) + i for i in range(int(splice.num_fragment_atoms))}
    return _map_atom_set(old, splice.merged_to_final)


def _site_h_count(mol: Chem.Mol, site: OpenSite) -> int:
    atom = mol.GetAtomWithIdx(int(site.atom_idx))
    return sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1)


def _filter_one_side_xtb(
    mol: Chem.Mol,
    junction: object,
    config: AssemblyConfig,
    counters: dict,
) -> Chem.Mol | None:
    """对一次 splice 后的分子做 xTB 优化，并检查该侧新键二面角。"""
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
        logger.warning("symmetric xTB 优化失败，丢弃当前片段 job：%s", error)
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




def _filter_one_side_ff(
    mol: Chem.Mol,
    junction: object,
    config: AssemblyConfig,
    counters: dict,
) -> Chem.Mol | None:
    """对一次 splice 后的分子做力场优化，并检查该侧新键二面角。"""
    from . import prep as prep_mod

    ff_cfg = config.ff_filter
    prep_cfg = PrepConfig(method="ff", ff=str(ff_cfg.ff), ff_max_iters=int(ff_cfg.max_iters))
    ok, ff_name, energy, error = prep_mod.optimize_with_ff(mol, prep_cfg)
    if not ok:
        counters["ff_fail"] += 1
        logger.warning("symmetric 力场优化失败，丢弃当前片段 job：%s", error)
        return None
    angle = None
    definition = "unavailable"
    if junction is not None:
        angle, definition = chem.junction_dihedral(
            mol, int(junction.parent_atom), int(junction.fragment_atom)
        )
    if angle is not None and angle > float(ff_cfg.max_dihedral_deg):
        counters["ff_rejected"] += 1
        logger.debug(
            "symmetric 力场二面角超阈值：%.2f > %.2f (%s)",
            angle, float(ff_cfg.max_dihedral_deg), definition,
        )
        return None
    counters["ff_opt"] += 1
    return mol


@dataclass
class _SymState:
    """对称递归搜索中的一个父状态。"""

    mol: Chem.Mol
    sources: list
    left_parent: OpenSite
    right_parent: OpenSite
    chain_parent: int
    depth: int
    left_atoms: set[int] = field(default_factory=set)
    right_atoms: set[int] = field(default_factory=set)


class SymmetricJobSearch:
    """按“候选片段 job”逐层搜索对称组合树。

    与普通模式一致：每一层的候选 fragment 是独立 job；某个 job 的
    splice/xTB 检查失败时只跳过该 job，父状态保留并继续尝试下一个片段。
    两侧使用同一 fragment；每层左侧、右侧各做一次 xTB（最多 2 次/层）。
    """

    def __init__(
        self,
        db: Database,
        library: FragmentLibrary,
        config: AssemblyConfig,
        seed: provenance.CoreBuildResult,
        core_id: int,
        run_id: str,
        counters: dict,
        *,
        progress: ProgressCallback | None = None,
    ) -> None:
        self.db = db
        self.library = library
        self.config = config
        self.seed = seed
        self.core_id = core_id
        self.run_id = run_id
        self.counters = counters
        self.progress = progress
        self.candidates = sorted(config.fragment_ids or library.ids())
        self.layers = int(config.layers)
        self.accepted_by_depth: dict[int, int] = defaultdict(int)
        self.truncated = False
        self._stop = False
        requested = int(config.n_workers or 0)
        self.workers = max(1, requested or min(8, os.cpu_count() or 1))
        self._executor = ThreadPoolExecutor(max_workers=self.workers, thread_name_prefix="sym-xtb")
        self._pair_orbit_cache: dict[tuple[str, int, int], str] = {}

    def run(self) -> None:
        state = _SymState(
            mol=Chem.Mol(self.seed.mol),
            sources=list(self.seed.atom_sources),
            left_parent=self.seed.open_sites[0],
            right_parent=self.seed.open_sites[1],
            chain_parent=self.core_id,
            depth=0,
            left_atoms=set(),
            right_atoms=set(),
        )
        try:
            self._grow(state, 1)
        finally:
            self._executor.shutdown(wait=True, cancel_futures=False)

    def _h_matches(self, state: _SymState) -> int:
        left_h = _site_h_count(state.mol, state.left_parent)
        right_h = _site_h_count(state.mol, state.right_parent)
        return left_h if left_h == right_h else -1

    def _splice_pair(self, state: _SymState, fragment_id: str, attach: tuple[SiteSpec, SiteSpec]):
        """完成左右两次 splice 与两侧 FF/xTB 检查；返回 (结果, 本 job 统计) 或 (None, 统计)。

        当 ``splice.sample_select=energy`` 且层过滤器启用时，每个 torsion 角度都构建
        候选并进行 FF/xTB 优化，再按能量/位阻择优；否则沿用单角度启发式拼接。
        """
        local = {"splice_jobs": 0, "splice_ok": 0, "splice_fail": 0,
                 "xtb_opt": 0, "xtb_rejected": 0, "xtb_fail": 0,
                 "ff_opt": 0, "ff_rejected": 0, "ff_fail": 0}
        # 复制父分子，避免多个线程共享 RDKit 可变对象
        mol = Chem.Mol(state.mol)
        fragment = self.library.get(fragment_id)
        fragment_mol = chem.load_molblock(fragment.molblock)
        energy_select = (
            str(self.config.splice.sample_select).lower() == "energy"
            and (self.config.xtb_filter.enabled or self.config.ff_filter.enabled)
        )

        local["splice_jobs"] += 1
        if energy_select:
            from . import sampling as sampling_mod

            chosen = sampling_mod.sample_splices(
                mol,
                state.left_parent,
                fragment_mol,
                attach[0],
                self.config.splice,
                xtb_filter=self.config.xtb_filter,
                ff_filter=self.config.ff_filter,
                counters=local,
            )
            if chosen is None:
                local["splice_fail"] += 1
                return None, local
            splice_left = chosen.candidate.base
            mol_left = chosen.candidate.mol
            local["splice_ok"] += 1
        else:
            splice_left = chem.splice_molecules(
                mol,
                chem.SiteRef(state.left_parent.atom_idx, state.left_parent.h_idx),
                fragment_mol,
                chem.SiteRef(attach[0].atom_idx, attach[0].h_idx),
                self.config.splice,
            )
            if not splice_left.ok or splice_left.mol is None:
                local["splice_fail"] += 1
                return None, local
            local["splice_ok"] += 1
            mol_left = splice_left.mol
            if self.config.xtb_filter.enabled:
                optimized = _filter_one_side_xtb(mol_left, splice_left.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_left = optimized
            elif self.config.ff_filter.enabled:
                optimized = _filter_one_side_ff(mol_left, splice_left.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_left = optimized

        right_atom = int(splice_left.merged_to_final.get(state.right_parent.atom_idx, state.right_parent.atom_idx))
        right_h = int(splice_left.merged_to_final.get(state.right_parent.h_idx, state.right_parent.h_idx))

        local["splice_jobs"] += 1
        if energy_select:
            from . import sampling as sampling_mod

            chosen = sampling_mod.sample_splices(
                mol_left,
                chem.SiteRef(right_atom, right_h),
                fragment_mol,
                attach[1],
                self.config.splice,
                xtb_filter=self.config.xtb_filter,
                ff_filter=self.config.ff_filter,
                counters=local,
            )
            if chosen is None:
                local["splice_fail"] += 1
                return None, local
            splice_right = chosen.candidate.base
            mol_right = chosen.candidate.mol
            local["splice_ok"] += 1
        else:
            splice_right = chem.splice_molecules(
                mol_left,
                chem.SiteRef(right_atom, right_h),
                fragment_mol,
                chem.SiteRef(attach[1].atom_idx, attach[1].h_idx),
                self.config.splice,
            )
            if not splice_right.ok or splice_right.mol is None:
                local["splice_fail"] += 1
                return None, local
            local["splice_ok"] += 1
            mol_right = splice_right.mol
            if self.config.xtb_filter.enabled:
                optimized = _filter_one_side_xtb(mol_right, splice_right.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_right = optimized
            elif self.config.ff_filter.enabled:
                optimized = _filter_one_side_ff(mol_right, splice_right.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_right = optimized

        # 追踪左右臂原子集合（经两次 splice 映射），用于整图 C2 对称检查。
        left_old = _map_atom_set(
            _map_atom_set(state.left_atoms, splice_left.merged_to_final),
            splice_right.merged_to_final,
        )
        right_old = _map_atom_set(
            _map_atom_set(state.right_atoms, splice_left.merged_to_final),
            splice_right.merged_to_final,
        )
        left_new = _map_atom_set(_new_fragment_atoms(splice_left), splice_right.merged_to_final)
        right_new = _new_fragment_atoms(splice_right)
        left_atoms = left_old | left_new
        right_atoms = right_old | right_new

        sources_left = provenance.merge_atom_sources(state.sources, fragment_id, splice_left)
        sources_right = provenance.merge_atom_sources(sources_left, fragment_id, splice_right)
        return {
            "fragment": fragment,
            "splice_left": splice_left,
            "splice_right": splice_right,
            "mol_left": mol_left,
            "mol_right": mol_right,
            "sources_left": sources_left,
            "sources_right": sources_right,
            "left_atoms": left_atoms,
            "right_atoms": right_atoms,
        }, local

    def _merge_counts(self, local: dict) -> None:
        for key in ("splice_jobs", "splice_ok", "splice_fail",
                    "xtb_opt", "xtb_rejected", "xtb_fail",
                    "ff_opt", "ff_rejected", "ff_fail"):
            self.counters[key] = self.counters.get(key, 0) + int(local.get(key, 0))

    def _next_parents(
        self,
        growth: tuple[SiteSpec, SiteSpec],
        pair: dict,
    ) -> tuple[OpenSite, OpenSite] | None:
        splice_left = pair["splice_left"]
        splice_right = pair["splice_right"]
        # 左侧 growth 在 mol_left 中，再经右 splice 映射
        gla = splice_left.merged_to_final.get(splice_left.num_parent_atoms + int(growth[0].atom_idx))
        glh = splice_left.merged_to_final.get(splice_left.num_parent_atoms + int(growth[0].h_idx))
        if gla is None or glh is None:
            return None
        gla = int(splice_right.merged_to_final.get(gla, gla))
        glh = int(splice_right.merged_to_final.get(glh, glh))
        # 右侧 growth 直接在右 splice 的 fragment 偏移中
        gra = splice_right.merged_to_final.get(splice_right.num_parent_atoms + int(growth[1].atom_idx))
        grh = splice_right.merged_to_final.get(splice_right.num_parent_atoms + int(growth[1].h_idx))
        if gra is None or grh is None:
            return None
        return OpenSite(gla, glh, "L"), OpenSite(int(gra), int(grh), "R")

    def _cap_reached(self, depth: int) -> bool:
        cap = self.config.max_states_per_layer
        if cap is None:
            return False
        if self.accepted_by_depth[depth] >= int(cap):
            self.truncated = True
            return True
        return False

    def _insert_left(self, state: _SymState, pair: dict, depth: int) -> int | None:
        rec = _record_arm(
            run_id=self.run_id,
            kind=Kind.ARM.value,
            layer=depth,
            parent_id=state.chain_parent,
            side="L",
            fragment_id=pair["fragment"].fragment_id,
            depth_l=depth,
            depth_r=depth - 1,
            mol=pair["mol_left"],
            sources=pair["sources_left"],
            junction=pair["splice_left"].junction,
            open_sites=[],
            bond_type=int(pair["splice_left"].junction.bond_type) if pair["splice_left"].junction else 1,
            status=Status.INTERMEDIATE.value,
        )
        pid = self.db.insert_product(rec)
        if pid is not None:
            self.counters["inserted"]["arm"] += 1
        return int(pid) if pid is not None else None

    def _insert_right(self, left_id: int, pair: dict, depth: int, next_right: OpenSite | None) -> int | None:
        rec = _record_arm(
            run_id=self.run_id,
            kind=Kind.ARM.value,
            layer=depth,
            parent_id=left_id,
            side="R",
            fragment_id=pair["fragment"].fragment_id,
            depth_l=depth,
            depth_r=depth,
            mol=pair["mol_right"],
            sources=pair["sources_right"],
            junction=pair["splice_right"].junction,
            open_sites=[next_right] if next_right is not None else [],
            bond_type=int(pair["splice_right"].junction.bond_type) if pair["splice_right"].junction else 1,
            status=Status.INTERMEDIATE.value,
        )
        pid = self.db.insert_product(rec)
        if pid is not None:
            self.counters["inserted"]["arm"] += 1
        return int(pid) if pid is not None else None

    def _pair_equivalent(
        self,
        fragment,
        left_attach: SiteSpec,
        left_growth: SiteSpec,
        right_attach: SiteSpec,
        right_growth: SiteSpec,
    ) -> bool:
        """左右拷贝的 (attach, growth) 有序对是否处于同一片段自同构轨道。"""
        def key(attach: SiteSpec, growth: SiteSpec) -> str:
            cache_key = (
                str(fragment.fragment_id),
                int(attach.atom_idx),
                int(growth.atom_idx),
            )
            cached = self._pair_orbit_cache.get(cache_key)
            if cached is not None:
                return cached
            frag_mol = chem.load_molblock(fragment.molblock)
            value = _labeled_site_pair_key(frag_mol, attach.atom_idx, growth.atom_idx)
            self._pair_orbit_cache[cache_key] = value
            return value

        return key(left_attach, left_growth) == key(right_attach, right_growth)

    def _grow(self, state: _SymState, depth: int) -> None:
        if self._stop or depth > self.layers:
            return
        parent_h = self._h_matches(state)
        if parent_h < 0:
            return
        tasks: list[tuple[str, str, tuple, tuple | None]] = []
        for fragment_id in self.candidates:
            fragment = self.library.get(fragment_id)
            attach_pairs = _arm_pairs(fragment.sites, h_count=parent_h)
            for attach in attach_pairs:
                if depth == self.layers:
                    tasks.append(("terminal", fragment_id, attach, None))
                    continue
                for growth in _arm_pairs(fragment.sites):
                    if growth[0].atom_idx == attach[0].atom_idx:
                        continue
                    if growth[1].atom_idx == attach[1].atom_idx:
                        continue
                    # 仅分别等价不够：还必须保持 (attach, growth) 相对关系等价
                    # （苯环的邻/间/对位属于不同轨道）。
                    if not self._pair_equivalent(
                        fragment, attach[0], growth[0], attach[1], growth[1]
                    ):
                        continue
                    tasks.append(("inner", fragment_id, attach, growth))
        if not tasks:
            return
        # 候选 job 并行执行；主线程负责写 DB 和递归，保证 SQLite 单写者。
        results = list(self._executor.map(
            lambda task: self._splice_pair(state, task[1], task[2]), tasks
        ))
        for task, (pair, local) in zip(tasks, results):
            self._merge_counts(local)
            if self._stop or self._cap_reached(depth):
                return
            if pair is None:
                continue
            kind, fragment_id, attach, growth = task
            if kind == "terminal":
                self._try_terminal(state, pair, fragment_id)
            else:
                assert growth is not None
                self._try_inner(state, pair, growth, fragment_id, depth)

    def _try_inner(self, state: _SymState, pair: dict, growth, fragment_id: str, depth: int) -> None:
        if not _arms_graph_symmetric(
            pair["mol_right"], pair["left_atoms"], pair["right_atoms"]
        ):
            self.counters["symmetry_rejected"] = int(self.counters.get("symmetry_rejected", 0)) + 1
            return
        if self.config.verify_3d_c2 and not _arms_3d_c2(
            pair["mol_right"],
            pair["left_atoms"],
            pair["right_atoms"],
            float(self.config.c2_3d_tolerance),
        ):
            self.counters["symmetry_3d_rejected"] = int(self.counters.get("symmetry_3d_rejected", 0)) + 1
            return
        # _next_parents 的 attach 参数仅保留接口兼容，实际不参与计算
        parents = self._next_parents(growth, pair)
        if parents is None:
            return
        left_id = self._insert_left(state, pair, depth)
        if left_id is None:
            return
        next_left, next_right = parents
        right_id = self._insert_right(left_id, pair, depth, next_right)
        if right_id is None:
            return
        self.accepted_by_depth[depth] += 1
        child = _SymState(
            mol=pair["mol_right"],
            sources=pair["sources_right"],
            left_parent=next_left,
            right_parent=next_right,
            chain_parent=right_id,
            depth=depth,
            left_atoms=set(pair["left_atoms"]),
            right_atoms=set(pair["right_atoms"]),
        )
        if self.progress and self.counters["inserted"]["arm"] % 50 == 0:
            self.progress({"event": "symmetric_job", "depth": depth, "arms": self.counters["inserted"]["arm"]})
        self._grow(child, depth + 1)

    def _try_terminal(self, state: _SymState, pair: dict, fragment_id: str) -> None:
        if not _arms_graph_symmetric(
            pair["mol_right"], pair["left_atoms"], pair["right_atoms"]
        ):
            self.counters["symmetry_rejected"] = int(self.counters.get("symmetry_rejected", 0)) + 1
            return
        if self.config.verify_3d_c2 and not _arms_3d_c2(
            pair["mol_right"],
            pair["left_atoms"],
            pair["right_atoms"],
            float(self.config.c2_3d_tolerance),
        ):
            self.counters["symmetry_3d_rejected"] = int(self.counters.get("symmetry_3d_rejected", 0)) + 1
            return
        left_id = self._insert_left(state, pair, self.layers)
        if left_id is None:
            return
        mol = pair["mol_right"]
        props = chem.mol_properties(mol)
        junction = pair["splice_right"].junction
        junction_atoms = [int(junction.parent_atom), int(junction.fragment_atom)] if junction else []
        assessment = assess.assess_molecule(
            mol,
            self.config.assess,
            junction_atoms=junction_atoms,
            context={
                "layer": self.layers,
                "n_fragments": len({s.fragment_id for s in pair["sources_right"]}),
                "bond_type": int(junction.bond_type) if junction else 1,
            },
        )
        self.counters["assessed"] += 1
        if assessment.status == Status.REJECT.value and not self.config.store_rejected:
            self.counters["rejected"] += 1
            return
        if self.config.dedupe_against_db and self.db.get_product_by_inchi_key(
            str(props["inchi_key"]), kind=Kind.PRODUCT.value
        ) is not None:
            self.counters["duplicates"]["product"] += 1
            return
        rec = ProductRecord(
            run_id=self.run_id,
            kind=Kind.PRODUCT.value,
            layer=self.layers,
            parent_id=left_id,
            fragment_id=fragment_id,
            depth_l=self.layers,
            depth_r=self.layers,
            smiles=str(props["smiles"]),
            inchi_key=str(props["inchi_key"]),
            molblock=chem.mol_to_molblock(mol),
            formula=str(props["formula"]),
            n_atoms=int(props["n_atoms"]),
            n_heavy_atoms=int(props["n_heavy_atoms"]),
            exact_mass=float(props["exact_mass"]),
            mw=float(props["mw"]),
            bond_type=int(junction.bond_type) if junction else 1,
            site_parent_atom=int(junction.parent_site_atom) if junction else None,
            site_parent_h=int(junction.parent_site_h) if junction else None,
            site_fragment_atom=int(junction.fragment_site_atom) if junction else None,
            site_fragment_h=int(junction.fragment_site_h) if junction else None,
            side="R",
            atom_sources=list(pair["sources_right"]),
            open_sites=[],
            seed_json="",
            assessment=assessment,
            status=assessment.status,
            created_at=utcnow_str(),
            updated_at=utcnow_str(),
        )
        pid = self.db.insert_product(rec)
        if pid is None:
            self.counters["duplicates"]["product"] += 1
            return
        self.counters["inserted"]["product"] += 1
        self.counters["final_ids"].append(int(pid))
        self.accepted_by_depth[self.layers] += 1
        max_products = self.config.max_products
        if max_products is not None and self.counters["inserted"]["product"] >= int(max_products):
            self._stop = True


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
        "ff_opt": 0,
        "ff_rejected": 0,
        "ff_fail": 0,
        "symmetry_rejected": 0,
        "symmetry_3d_rejected": 0,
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
        "ff_opt": 0,
        "ff_rejected": 0,
        "ff_fail": 0,
        "symmetry_rejected": 0,
        "symmetry_3d_rejected": 0,
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "final_ids": [],
    }
    run_id = config.run_id or f"{time.strftime('%Y%m%d-%H%M%S')}-sym-{int(time.time()*1000)%100000:05d}"
    result.run_id = run_id
    try:
        if config.xtb_filter.enabled and config.ff_filter.enabled:
            raise ValueError("xtb_filter 与 ff_filter 不能同时启用，请只选择一种每层过滤方式")
        if config.core_xtb_filter.enabled and config.core_ff_filter.enabled:
            raise ValueError("auto_core 的 xtb_filter 与 ff_filter 不能同时启用")
        if (config.xtb_filter.enabled or config.core_xtb_filter.enabled):
            from . import prep as prep_mod

            xtb_bin = (
                config.core_xtb_filter.xtb_bin
                if config.core_xtb_filter.enabled else config.xtb_filter.xtb_bin
            )
            if not prep_mod.xtb_available(xtb_bin):
                raise ValueError(
                    "xtb_filter 已启用，但 xTB 不可用："
                    f"{xtb_bin!r}（请安装 xTB 或关闭 xtb_filter）"
                )
        if not library:
            raise ValueError("片段库为空")
        if config.layers <= 0:
            raise ValueError("symmetric 模式要求 layers >= 1")

        seed, core_spec = _prepare_core(config, library)
        # 两片段 core 本身也是一次 splice；启用 core 过滤器时做几何优化与二面角检查。
        if (
            (config.core_xtb_filter.enabled or config.core_ff_filter.enabled)
            and seed.join_junction is not None
            and str(config.splice.sample_select).lower() == "energy"
        ):
            from . import sampling as sampling_mod

            selected = sampling_mod.sample_cores(
                core_spec,
                library,
                config.splice,
                xtb_filter=config.core_xtb_filter,
                ff_filter=config.core_ff_filter,
                counters=counters,
            )
            if selected is None:
                raise ValueError(
                    "两片段 core 的所有 torsion 采样均优化失败或二面角超阈值"
                )
            seed = selected.candidate.base
        elif config.core_xtb_filter.enabled and seed.join_junction is not None:
            from . import prep as prep_mod

            core_cfg = PrepConfig(
                method="xtb",
                xtb_bin=str(config.core_xtb_filter.xtb_bin),
                xtb_gfn=str(config.core_xtb_filter.gfn),
                xtb_timeout_sec=float(config.core_xtb_filter.timeout_sec),
                require_xtb=True,
            )
            opt_mol, _, _, xtb_error = prep_mod.optimize_with_xtb(seed.mol, core_cfg)
            if opt_mol is None:
                raise ValueError(f"两片段 core xTB 优化失败：{xtb_error}")
            angle, definition = chem.junction_dihedral(
                opt_mol, int(seed.join_junction.parent_atom), int(seed.join_junction.fragment_atom)
            )
            if angle is not None and angle > float(config.core_xtb_filter.max_dihedral_deg):
                counters["xtb_rejected"] += 1
                raise ValueError(
                    "两片段 core 连接位点二面角超阈值："
                    f"{angle:.2f} > {config.core_xtb_filter.max_dihedral_deg:g} ({definition})"
                )
            counters["xtb_opt"] += 1
            props = chem.mol_properties(opt_mol)
            seed.mol = opt_mol
            seed.molblock = chem.mol_to_molblock(opt_mol)
            seed.smiles = str(props["smiles"])
            seed.inchi_key = str(props["inchi_key"])
            seed.formula = str(props["formula"])
            seed.mw = float(props["mw"])
            seed.exact_mass = float(props["exact_mass"])
            seed.n_atoms = int(props["n_atoms"])
            seed.n_heavy_atoms = int(props["n_heavy_atoms"])
        elif config.core_ff_filter.enabled and seed.join_junction is not None:
            from . import prep as prep_mod

            core_ff = PrepConfig(
                method="ff",
                ff=str(config.core_ff_filter.ff),
                ff_max_iters=int(config.core_ff_filter.max_iters),
            )
            ff_ok, ff_name, ff_energy, ff_error = prep_mod.optimize_with_ff(seed.mol, core_ff)
            if not ff_ok:
                raise ValueError(f"两片段 core 力场优化失败：{ff_error}")
            angle, definition = chem.junction_dihedral(
                seed.mol, int(seed.join_junction.parent_atom), int(seed.join_junction.fragment_atom)
            )
            if angle is not None and angle > float(config.core_ff_filter.max_dihedral_deg):
                counters["ff_rejected"] += 1
                raise ValueError(
                    "两片段 core 力场二面角超阈值："
                    f"{angle:.2f} > {config.core_ff_filter.max_dihedral_deg:g} ({definition})"
                )
            counters["ff_opt"] += 1
            props = chem.mol_properties(seed.mol)
            seed.molblock = chem.mol_to_molblock(seed.mol)
            seed.smiles = str(props["smiles"])
            seed.inchi_key = str(props["inchi_key"])
            seed.formula = str(props["formula"])
            seed.mw = float(props["mw"])
            seed.exact_mass = float(props["exact_mass"])
            seed.n_atoms = int(props["n_atoms"])
            seed.n_heavy_atoms = int(props["n_heavy_atoms"])
        open_h = [_site_h_count(seed.mol, s) for s in seed.open_sites]
        if len(set(open_h)) != 1:
            raise ValueError(f"core 两个对称开放位点的 H 数不一致：{open_h}")
        if progress:
            progress({"event": "run_start", "symmetric": True, "run_id": run_id, "mode": "job_search"})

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

        search = SymmetricJobSearch(
            db, library, config, seed, core_id, run_id, counters, progress=progress
        )
        search.run()
        stats["truncated"] = search.truncated
        stats["n_workers"] = search.workers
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


def _join_sites_allowed(
    frag_mol: Chem.Mol,
    left: SiteSpec,
    right: SiteSpec,
    join_bond_type: int,
) -> bool:
    """双片段 core 的 join 位点是否满足指定键级要求。"""
    if join_bond_type == 0:
        return True
    if join_bond_type == 1:
        return left.h_count == 1 and right.h_count == 1
    if join_bond_type == 2:
        if left.h_count != 2 or right.h_count != 2:
            return False
        # 只有饱和 2H 碳才能形成双键
        try:
            left_atom = frag_mol.GetAtomWithIdx(int(left.atom_idx))
            right_atom = frag_mol.GetAtomWithIdx(int(right.atom_idx))
        except Exception:
            return False
        return bool(chem.is_saturated_carbon(left_atom) and chem.is_saturated_carbon(right_atom))
    raise ValueError(f"auto_core.join_bond_type 只支持 0/1/2，当前={join_bond_type!r}")


def _order_core_candidates(
    items: list[tuple[float, CoreSpec]],
    pick_mode: str,
    pick_seed: int,
) -> list[tuple[float, CoreSpec]]:
    """按 pick_mode 排列候选 core。

    - best/distance/ranked：按开放位点距离降序（默认，保持旧行为）；
    - sequential：保持片段库/位点枚举顺序；
    - random：用 pick_seed 随机打乱。
    """
    mode = str(pick_mode or "best").strip().lower()
    ordered = list(items)
    if mode in {"best", "distance", "ranked"}:
        ordered.sort(key=lambda item: -item[0])
    elif mode == "sequential":
        pass
    elif mode == "random":
        random.Random(int(pick_seed)).shuffle(ordered)
    else:
        raise ValueError(
            f"未知 auto_core.pick_mode={pick_mode!r}（可选 best/sequential/random）"
        )
    return ordered


def _find_staged_auto_cores(
    library: FragmentLibrary,
    *,
    types: tuple[str, ...],
    max_per_type: int | None,
    all_sites: bool,
    pick_mode: str,
    pick_seed: int,
    join_bond_type: int,
) -> list[CoreSpec]:
    """先构建/去重 core 分子，再为每个唯一 core 枚举开放位点。

    与 ``dedupe_cores=True`` 配合：去重对象是“拼接后的 core 分子结构”，
    同一 core 结构仍可保留多个不同 open_sites 组合（all_sites=true 时全部保留）。
    """
    cores: list[CoreSpec] = []
    frags = list(library)

    def enumerate_open_pairs(base: CoreSpec, seed, *, id_suffix: bool) -> list[tuple[float, CoreSpec]]:
        sites = list(seed.available_sites)
        groups: dict[tuple[int, int], list[tuple[int, SiteSpec]]] = defaultdict(list)
        for idx, site in enumerate(sites):
            groups[(site.symmetry_rank, site.h_count)].append((idx, site))
        candidates: list[tuple[float, CoreSpec]] = []
        for key in sorted(groups):
            items = sorted(groups[key], key=lambda item: item[0])
            for a in range(len(items)):
                for b in range(a + 1, len(items)):
                    if items[a][1].atom_idx == items[b][1].atom_idx:
                        continue
                    open_pair = [items[a][0], items[b][0]]
                    trial = replace(
                        base,
                        core_id=(
                            f"{base.core_id}-{open_pair[0]}-{open_pair[1]}"
                            if id_suffix else base.core_id
                        ),
                        open_sites=open_pair,
                    )
                    try:
                        probe = provenance.build_core(trial, library, SpliceConfig())
                    except Exception:
                        continue
                    if not probe.ok or probe.mol is None:
                        continue
                    if not _symmetric_open_pair(probe.mol, probe.open_sites):
                        continue
                    dist = _distance(
                        seed.mol,
                        items[a][1].atom_idx,
                        items[b][1].atom_idx,
                    )
                    candidates.append((dist, trial))
        if not candidates:
            return []
        if all_sites:
            return candidates
        # 非 all_sites：每个唯一 core 只取开放距离最大的一对
        best = max(candidates, key=lambda item: item[0])
        return [best]

    seen_single: set[str] = set()
    if "single" in types:
        singles: list[tuple[float, CoreSpec]] = []
        for frag in frags:
            base = CoreSpec(
                core_id=f"auto-single-{frag.fragment_id}",
                units=[frag.fragment_id],
            )
            try:
                seed = provenance.build_core(base, library, SpliceConfig())
            except Exception:
                continue
            if not seed.ok or seed.mol is None:
                continue
            structure_key = str(seed.inchi_key or seed.smiles or base.core_id)
            if structure_key in seen_single:
                continue
            seen_single.add(structure_key)
            singles.extend(enumerate_open_pairs(base, seed, id_suffix=all_sites))
        singles = _order_core_candidates(singles, pick_mode, pick_seed)
        cores.extend(core for _, core in (singles if max_per_type is None else singles[:max_per_type]))

    seen_double: set[str] = set()
    if "double" in types:
        doubles: list[tuple[float, CoreSpec]] = []
        for frag in frags:
            if len(frag.sites) < 2:
                continue
            frag_mol = chem.load_molblock(frag.molblock)
            n = len(frag.sites)
            found_for_fragment = False
            for i in range(n):
                for j in range(i, n):
                    if not _join_sites_allowed(
                        frag_mol, frag.sites[i], frag.sites[j], join_bond_type
                    ):
                        continue
                    base = CoreSpec(
                        core_id=f"auto-double-{frag.fragment_id}-{i}-{j}",
                        units=[frag.fragment_id, frag.fragment_id],
                        joins=[(i, j)],
                        join_bond_type=join_bond_type,
                    )
                    try:
                        seed = provenance.build_core(base, library, SpliceConfig())
                    except Exception:
                        continue
                    if not seed.ok or seed.mol is None:
                        continue
                    structure_key = str(seed.inchi_key or seed.smiles or base.core_id)
                    if structure_key in seen_double:
                        continue
                    seen_double.add(structure_key)
                    found_for_fragment = True
                    doubles.extend(enumerate_open_pairs(base, seed, id_suffix=all_sites))
                    if not all_sites:
                        break
                if found_for_fragment and not all_sites:
                    break
        doubles = _order_core_candidates(doubles, pick_mode, pick_seed)
        cores.extend(core for _, core in (doubles if max_per_type is None else doubles[:max_per_type]))
    return cores


def find_auto_symmetric_cores(
    library: FragmentLibrary,
    *,
    types: tuple[str, ...] = ("single", "double"),
    max_per_type: int | None = 1,
    all_sites: bool = False,
    pick_mode: str = "best",
    pick_seed: int = 0,
    join_bond_type: int = 0,
    dedupe_cores: bool = True,
) -> list[CoreSpec]:
    """从片段库自动挑选对称 core（单片段 / 双片段）。

    - single: 片段内有两个 symmetry_rank 相同的位点；
    - double: 两个相同 fragment 通过位点 join，且 build_core 的两个开放位点对称。
    `types` 可只含 "single" 或 "double"。
    ``all_sites=True`` 时枚举每个片段的**所有**对称位点组合（含双片段 core 的
    所有 join/open-site 组合），而不是每个 fragment 只取一个最佳 core。
    ``join_bond_type`` 控制双片段 core 的 join 键：0=按 H 数自动，1=只用 1H 单键位点，
    2=只用 2H 饱和碳双键位点（双键过滤）。
    ``dedupe_cores`` 默认 True：先按 core 分子结构（InChIKey）去重，再对每个唯一
    core 枚举开放位点组合，然后做 pick_mode 排序/随机和 max_per_type 截断。
    设为 False 可恢复旧行为（不按 core 结构去重）。
    """
    if dedupe_cores:
        return _find_staged_auto_cores(
            library,
            types=types,
            max_per_type=max_per_type,
            all_sites=all_sites,
            pick_mode=pick_mode,
            pick_seed=pick_seed,
            join_bond_type=join_bond_type,
        )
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
                        pair = [items[i][0], items[j][0]]
                        if all_sites:
                            core = CoreSpec(
                                core_id=(
                                    f"auto-single-{frag.fragment_id}-"
                                    f"{pair[0]}-{pair[1]}"
                                ),
                                units=[frag.fragment_id],
                                open_sites=pair,
                            )
                            try:
                                seed = provenance.build_core(core, library, SpliceConfig())
                            except Exception:
                                continue
                            if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                                singles.append((d, core))
                        else:
                            cand = (d, pair)
                            if best is None or cand[0] > best[0]:
                                best = cand
            if all_sites:
                continue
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
        singles = _order_core_candidates(singles, pick_mode, pick_seed)
        cores.extend(core for _, core in (singles if max_per_type is None else singles[:max_per_type]))

    if "double" in types:
        doubles: list[tuple[float, CoreSpec]] = []
        if all_sites:
            # 枚举每个 fragment 的所有 join 位点对 × 所有对称开放位点对。
            for frag in frags:
                if len(frag.sites) < 2:
                    continue
                n = len(frag.sites)
                frag_mol = chem.load_molblock(frag.molblock)
                for i in range(n):
                    for j in range(i, n):
                        if not _join_sites_allowed(
                            frag_mol, frag.sites[i], frag.sites[j], join_bond_type
                        ):
                            continue
                        probe_core = CoreSpec(
                            core_id=f"auto-double-{frag.fragment_id}-{i}-{j}",
                            units=[frag.fragment_id, frag.fragment_id],
                            joins=[(i, j)],
                            join_bond_type=join_bond_type,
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
                                    open_pair = [items[a][0], items[b][0]]
                                    trial = replace(
                                        probe_core,
                                        core_id=(
                                            f"auto-double-{frag.fragment_id}-{i}-{j}-"
                                            f"{open_pair[0]}-{open_pair[1]}"
                                        ),
                                        open_sites=open_pair,
                                    )
                                    try:
                                        seed = provenance.build_core(trial, library, SpliceConfig())
                                    except Exception:
                                        continue
                                    if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                                        dist = _distance(probe.mol, items[a][1].atom_idx, items[b][1].atom_idx)
                                        doubles.append((dist, trial))
            doubles = _order_core_candidates(doubles, pick_mode, pick_seed)
            cores.extend(core for _, core in (doubles if max_per_type is None else doubles[:max_per_type]))
            return cores

        for frag in frags:
            if len(frag.sites) < 2:
                continue
            n = len(frag.sites)
            frag_mol = chem.load_molblock(frag.molblock)
            found = False
            for i in range(n):
                for j in range(i, n):
                    if not _join_sites_allowed(
                        frag_mol, frag.sites[i], frag.sites[j], join_bond_type
                    ):
                        continue
                    probe_core = CoreSpec(
                        core_id=f"auto-double-{frag.fragment_id}-{i}-{j}",
                        units=[frag.fragment_id, frag.fragment_id],
                        joins=[(i, j)],
                        join_bond_type=join_bond_type,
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
        doubles = _order_core_candidates(doubles, pick_mode, pick_seed)
        cores.extend(core for _, core in (doubles if max_per_type is None else doubles[:max_per_type]))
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
        max_per_type: int | None = 1,
        all_sites: bool = False,
        pick_mode: str = "best",
        pick_seed: int = 0,
        join_bond_type: int = 0,
        dedupe_cores: bool = True,
    ) -> None:
        self.library = library
        self.types = types
        self.max_per_type = max_per_type
        self.all_sites = bool(all_sites)
        self.pick_mode = str(pick_mode or "best")
        self.pick_seed = int(pick_seed)
        self.join_bond_type = int(join_bond_type or 0)
        self.dedupe_cores = bool(dedupe_cores)

    def select(self) -> list[CoreSpec]:
        """返回按对称性/位点距离挑选出的 core 列表。"""
        return find_auto_symmetric_cores(
            self.library,
            types=self.types,
            max_per_type=self.max_per_type,
            all_sites=self.all_sites,
            pick_mode=self.pick_mode,
            pick_seed=self.pick_seed,
            join_bond_type=self.join_bond_type,
            dedupe_cores=self.dedupe_cores,
        )
