"""多扭转采样 + 每采样点优化 + 能量/位阻择优。

对称模式下 core join 与每层 splice 都可在 ``torsion_samples`` 个角度上生成
候选；启用本模块后，每个候选先经 FF/xTB 优化，再按

    (能量, clash_count, -min_contact_ratio, 角度)

升序选择最优（能量低优先；其次冲突少；再次最近接触比大；最后角度小）。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any

from rdkit import Chem

from . import chem, prep, provenance
from .config import (
    FfFilterConfig,
    PrepConfig,
    SpliceConfig,
    XtbFilterConfig,
)
from .models import JunctionInfo


@dataclass
class SampleCandidate:
    """一个待优化的扭转采样候选。"""

    angle_rad: float
    mol: Chem.Mol
    junction: JunctionInfo | None = None
    base: Any = None
    energy: float | None = None
    clash_count: int = 0
    min_contact_ratio: float = 1.0


@dataclass
class SelectedSample:
    """择优结果及筛选统计。"""

    candidate: SampleCandidate
    meta: dict[str, Any] = field(default_factory=dict)
    accepted: int = 0
    rejected: int = 0
    failed: int = 0
    filtered_out: int = 0


def lock_open_sites(core: Any, seed: Any) -> Any | None:
    """把 seed 上解析出的 open_sites 锁回 CoreSpec 的 available_sites 索引。"""
    if core.open_sites is not None:
        return core
    if not seed.available_sites or not seed.open_sites:
        return None
    indices: list[int] = []
    for open_site in seed.open_sites:
        for idx, site in enumerate(seed.available_sites):
            if site.atom_idx == open_site.atom_idx and site.h_idx == open_site.h_idx:
                indices.append(idx)
                break
    if len(indices) != 2:
        return None
    return replace(core, open_sites=indices)


def torsion_angles(samples: int) -> list[float]:
    """``torsion_samples`` 对应的角度（弧度），按角度升序。"""
    count = max(1, int(samples or 1))
    if count <= 1:
        return [0.0]
    return [2.0 * math.pi * k / count for k in range(count)]


def _bump(counters: dict, key: str) -> None:
    counters[key] = int(counters.get(key, 0)) + 1


def _as_xtb(value: Any) -> XtbFilterConfig:
    if isinstance(value, XtbFilterConfig):
        return value
    if isinstance(value, dict):
        return XtbFilterConfig(**value)
    return XtbFilterConfig()


def _as_ff(value: Any) -> FfFilterConfig:
    if isinstance(value, FfFilterConfig):
        return value
    if isinstance(value, dict):
        return FfFilterConfig(**value)
    return FfFilterConfig()


def _update_geometry(base: Any, mol: Chem.Mol) -> None:
    """把优化后的几何写回 SpliceResult / CoreBuildResult。"""
    if base is None:
        return
    props = chem.mol_properties(mol)
    for attr, value in (
        ("mol", mol),
        ("molblock", chem.mol_to_molblock(mol)),
        ("smiles", str(props["smiles"])),
        ("inchi_key", str(props["inchi_key"])),
        ("formula", str(props["formula"])),
        ("mw", float(props["mw"])),
        ("exact_mass", float(props["exact_mass"])),
        ("n_atoms", int(props["n_atoms"])),
        ("n_heavy_atoms", int(props["n_heavy_atoms"])),
    ):
        if hasattr(base, attr):
            setattr(base, attr, value)


def select_best_sample(
    candidates: list[SampleCandidate],
    *,
    xtb_filter: XtbFilterConfig | dict | None,
    ff_filter: FfFilterConfig | dict | None,
    counters: dict,
) -> SelectedSample | None:
    """对每个候选优化并择优选一个；没有可用候选返回 None。"""
    xtb_cfg = _as_xtb(xtb_filter)
    ff_cfg = _as_ff(ff_filter)
    if xtb_cfg.enabled and ff_cfg.enabled:
        raise ValueError("xtb_filter 与 ff_filter 不能同时启用")
    if not (xtb_cfg.enabled or ff_cfg.enabled):
        return None
    if xtb_cfg.enabled:
        xtb_prep = PrepConfig(
            method="xtb",
            xtb_bin=str(xtb_cfg.xtb_bin),
            xtb_gfn=str(xtb_cfg.gfn),
            xtb_timeout_sec=float(xtb_cfg.timeout_sec),
            require_xtb=True,
        )
    else:
        xtb_prep = None
    if ff_cfg.enabled:
        ff_prep = PrepConfig(
            method="ff", ff=str(ff_cfg.ff), ff_max_iters=int(ff_cfg.max_iters)
        )
    else:
        ff_prep = None

    best: SampleCandidate | None = None
    best_key: tuple[float, int, float, float] | None = None
    selected = SelectedSample(candidate=SampleCandidate(angle_rad=0.0, mol=candidates[0].mol)) if candidates else None
    accepted = rejected = failed = 0
    for cand in candidates:
        energy: float | None = None
        meta: dict[str, Any] = {}
        dihedral: float | None = None
        definition = "unavailable"
        try:
            if xtb_cfg.enabled:
                opt_mol, energy, version, err = prep.optimize_with_xtb(cand.mol, xtb_prep)
                if opt_mol is None:
                    failed += 1
                    _bump(counters, "xtb_fail")
                    continue
                if cand.junction is not None:
                    dihedral, definition = chem.junction_dihedral(
                        opt_mol, int(cand.junction.parent_atom), int(cand.junction.fragment_atom)
                    )
                if dihedral is not None and dihedral > float(xtb_cfg.max_dihedral_deg):
                    rejected += 1
                    _bump(counters, "xtb_rejected")
                    continue
                accepted += 1
                _bump(counters, "xtb_opt")
                cand.mol = opt_mol
                meta = {
                    "xtb_check": "accepted",
                    "xtb_dihedral_deg": None if dihedral is None else float(dihedral),
                    "xtb_dihedral_def": definition,
                    "xtb_energy_eh": energy,
                    "xtb_version": version,
                }
            elif ff_cfg.enabled:
                ok, ff_name, energy, err = prep.optimize_with_ff(cand.mol, ff_prep)
                if not ok:
                    failed += 1
                    _bump(counters, "ff_fail")
                    continue
                if cand.junction is not None:
                    dihedral, definition = chem.junction_dihedral(
                        cand.mol, int(cand.junction.parent_atom), int(cand.junction.fragment_atom)
                    )
                if dihedral is not None and dihedral > float(ff_cfg.max_dihedral_deg):
                    rejected += 1
                    _bump(counters, "ff_rejected")
                    continue
                accepted += 1
                _bump(counters, "ff_opt")
                meta = {
                    "ff_check": "accepted",
                    "ff_dihedral_deg": None if dihedral is None else float(dihedral),
                    "ff_dihedral_def": definition,
                    "ff_name": ff_name,
                    "ff_energy_kcal": energy,
                }
        except Exception:
            failed += 1
            _bump(counters, "xtb_fail" if xtb_cfg.enabled else "ff_fail")
            continue
        clash_count, min_ratio = chem.contact_metrics(cand.mol)
        cand.energy = energy
        cand.clash_count = clash_count
        cand.min_contact_ratio = min_ratio
        energy_key = float(energy) if energy is not None else float("inf")
        key = (energy_key, clash_count, -min_ratio, float(cand.angle_rad))
        if best is None or key < best_key:
            best = cand
            best_key = key
            selected = SelectedSample(
                candidate=cand, meta=meta, accepted=accepted, rejected=rejected, failed=failed
            )
    if best is None:
        return None
    selected.accepted = accepted
    selected.rejected = rejected
    selected.failed = failed
    return selected


def sample_splices(
    parent_mol: Chem.Mol,
    parent_site: Any,
    fragment_mol: Chem.Mol,
    fragment_site: Any,
    splice_cfg: SpliceConfig,
    *,
    xtb_filter: XtbFilterConfig | dict | None,
    ff_filter: FfFilterConfig | dict | None,
    counters: dict,
) -> SelectedSample | None:
    """对一次层 splice 的全部 torsion_samples 做优化+择优；返回选中的 SpliceResult。"""
    from .chem import splice_molecules
    from .models import SiteRef

    candidates: list[SampleCandidate] = []
    for angle in torsion_angles(int(splice_cfg.torsion_samples)):
        try:
            sp = splice_molecules(
                parent_mol,
                SiteRef(int(parent_site.atom_idx), int(parent_site.h_idx)),
                fragment_mol,
                SiteRef(int(fragment_site.atom_idx), int(fragment_site.h_idx)),
                splice_cfg,
                torsion_angle=angle,
            )
        except Exception:
            continue
        if not sp.ok or sp.mol is None:
            continue
        candidates.append(SampleCandidate(angle_rad=angle, mol=sp.mol, junction=sp.junction, base=sp))
    chosen = select_best_sample(
        candidates, xtb_filter=xtb_filter, ff_filter=ff_filter, counters=counters
    )
    if chosen is None:
        return None
    _update_geometry(chosen.candidate.base, chosen.candidate.mol)
    return chosen


def sample_cores(
    core: Any,
    library: Any,
    splice_cfg: SpliceConfig,
    *,
    xtb_filter: XtbFilterConfig | dict | None,
    ff_filter: FfFilterConfig | dict | None,
    counters: dict,
) -> SelectedSample | None:
    """对两片段 core join 的全部 torsion_samples 做优化+择优。"""
    candidates: list[SampleCandidate] = []
    for angle in torsion_angles(int(splice_cfg.torsion_samples)):
        seed = provenance.build_core(core, library, splice_cfg, torsion_angle=angle)
        if not seed.ok or seed.mol is None:
            continue
        candidates.append(
            SampleCandidate(
                angle_rad=angle,
                mol=seed.mol,
                junction=seed.join_junction,
                base=seed,
            )
        )
    chosen = select_best_sample(
        candidates, xtb_filter=xtb_filter, ff_filter=ff_filter, counters=counters
    )
    if chosen is None:
        return None
    _update_geometry(chosen.candidate.base, chosen.candidate.mol)
    return chosen
