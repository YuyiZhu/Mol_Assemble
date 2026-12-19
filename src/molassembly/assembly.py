"""逐层并行组合引擎（owner: Lead）。

组合逻辑（与需求一致）::

    [ frag -[ frag -[ frag -[ core ]_0 - frag ]_1 - frag ]_2 - frag ]_n

* 核心（1 个或 2 个片段拼接而成）有 2 个开放位点；
* 每层在每个臂的末端各接 1 个片段（共 n 层 ⇒ 每个臂 n 个片段）；
* 核心位点被占用后失效；内层片段至少 2 个潜在位点（1 个接上游、1 个继续向下），
  最外层允许只有 1 个位点；
* 一个片段只沿"一条链"延伸，不做分支；
* 每个节点写入 DB 前先与本次运行内存集合、再与 DB 已有产物（仅最终产物）做 InChIKey 去重。

并行架构：

* **Phase L**：从核的左位点逐层向左延伸，得到所有左臂状态；
* **Phase R**：对每个左臂完成态，从核的右位点逐层向右延伸，得到最终产物；
* 每层任务按 parent 分块（parent molblock 只传一次、worker 内解析一次），
  进程池 ``ProcessPoolExecutor`` 并行执行 "splice" 与 "assess" 两类 chunk；
* 主进程只做去重、状态编排与 DB 单写（SQLite 单写者，避免锁竞争）。
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import os
import time
import uuid
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Any, Callable, Iterable, Sequence, TYPE_CHECKING

from rdkit import Chem

from . import chem, provenance
from .config import AssemblyConfig, PrepConfig, config_to_dict
from .fragments import FragmentLibrary
from .models import (
    Kind,
    OpenSite,
    ProductRecord,
    SiteRef,
    SiteSpec,
    Status,
    atom_sources_from_json,
    atom_sources_to_json,
    utcnow_str,
)

if TYPE_CHECKING:  # pragma: no cover
    from .db import Database

logger = logging.getLogger(__name__)

_MAX_PARENT_CACHE = 32
_SIDE_L = "L"
_SIDE_R = "R"


# --------------------------------------------------------------------------- #
# 片段计划（主进程枚举用）
# --------------------------------------------------------------------------- #
@dataclass
class FragmentPlan:
    """参与组合的片段的可枚举方案（attachment 对称类 + 延伸位点候选）。"""

    fragment_id: str
    n_sites: int
    attach_classes: list[SiteSpec] = field(default_factory=list)
    #: attach_atom_idx -> 下一代延伸位点候选（None 表示末端）
    growth: dict[int, list[SiteSpec]] = field(default_factory=dict)

    @property
    def can_inner(self) -> bool:
        return any(self.growth.get(s.atom_idx) for s in self.attach_classes)


def _build_plans(library: FragmentLibrary, config: AssemblyConfig, fragment_ids: Sequence[str]) -> dict[str, FragmentPlan]:
    plans: dict[str, FragmentPlan] = {}
    for fid in fragment_ids:
        frag = library.get(fid)
        if not frag.sites:
            logger.warning("片段 %s 没有偶联位点，跳过", fid)
            continue
        mol = chem.load_molblock(frag.molblock)
        attach_classes = chem.unique_site_classes(frag.sites)
        growth: dict[int, list[SiteSpec]] = {}
        for site in attach_classes:
            growth[site.atom_idx] = chem.growth_site_options(
                mol, frag.sites, site, config.growth_site_strategy
            )
        plan = FragmentPlan(
            fragment_id=fid,
            n_sites=len(frag.sites),
            attach_classes=attach_classes,
            growth=growth,
        )
        if not plan.can_inner and len(frag.sites) >= config.min_inner_sites:
            logger.warning("片段 %s 名义上有 >=%d 位点但无可延伸位点组合", fid, config.min_inner_sites)
        plans[fid] = plan
    return plans


# --------------------------------------------------------------------------- #
# Worker 端实现（模块级函数才能被 pickle；_WORKER 为每进程全局缓存）
# --------------------------------------------------------------------------- #
_WORKER: dict[str, Any] = {}


def _worker_init(library_payload: dict[str, dict], worker_config: dict) -> None:
    from .config import AssessConfig, PrepConfig, SpliceConfig

    _WORKER.clear()
    _WORKER["library"] = library_payload
    _WORKER["frag_mol_cache"] = {}
    _WORKER["parent_cache"] = {}
    splice_cfg = SpliceConfig()
    for key, value in (worker_config.get("splice") or {}).items():
        setattr(splice_cfg, key, value)
    assess_cfg = AssessConfig()
    for key, value in (worker_config.get("assess") or {}).items():
        if key == "weights" and isinstance(value, dict):
            assess_cfg.weights = {str(k): float(v) for k, v in value.items()}
        else:
            setattr(assess_cfg, key, value)
    _WORKER["splice_config"] = splice_cfg
    _WORKER["assess_config"] = assess_cfg
    xtb_cfg = dict(worker_config.get("xtb_filter") or {})
    _WORKER["xtb_filter"] = xtb_cfg
    _WORKER["xtb_prep_config"] = (
        PrepConfig(
            method="xtb",
            xtb_bin=str(xtb_cfg.get("xtb_bin", "xtb")),
            xtb_gfn=str(xtb_cfg.get("gfn", "1")),
            xtb_timeout_sec=float(xtb_cfg.get("timeout_sec", 600.0)),
            require_xtb=True,
        )
        if xtb_cfg.get("enabled")
        else None
    )
    ff_cfg = dict(worker_config.get("ff_filter") or {})
    _WORKER["ff_filter"] = ff_cfg
    _WORKER["ff_prep_config"] = (
        PrepConfig(
            method="ff",
            ff=str(ff_cfg.get("ff", "MMFF")),
            ff_max_iters=int(ff_cfg.get("max_iters", 500)),
        )
        if ff_cfg.get("enabled")
        else None
    )


def _get_parent_mol(parent_key: int, molblock: str) -> Chem.Mol:
    cache: dict[int, Chem.Mol] = _WORKER["parent_cache"]
    mol = cache.get(parent_key)
    if mol is None:
        mol = chem.load_molblock(molblock)
        if len(cache) >= _MAX_PARENT_CACHE:
            cache.pop(next(iter(cache)))
        cache[parent_key] = mol
    return mol


def _get_fragment_mol(fragment_id: str) -> Chem.Mol:
    cache: dict[str, Chem.Mol] = _WORKER["frag_mol_cache"]
    mol = cache.get(fragment_id)
    if mol is None:
        payload = _WORKER["library"][fragment_id]
        mol = chem.load_molblock(payload["molblock"])
        cache[fragment_id] = mol
    return mol


def _worker_splice_chunk(task: dict) -> list[dict]:
    """处理一个 parent 的若干拼接任务，返回结果记录列表。"""
    parent_mol = _get_parent_mol(int(task["parent_key"]), str(task["parent_molblock"]))
    parent_sources = atom_sources_from_json(task.get("parent_sources_rle"))
    open_sites = [OpenSite(int(a), int(h), str(s)) for a, h, s in task["parent_open_sites"]]
    phase = str(task["phase"])
    splice_cfg = _WORKER["splice_config"]

    out: list[dict] = []
    for job in task["jobs"]:
        fragment_id = str(job["fragment_id"])
        used = int(job["used_open_index"])
        ps = open_sites[used]
        xtb_cfg = _WORKER.get("xtb_filter") or {}
        ff_cfg = _WORKER.get("ff_filter") or {}
        use_sampling = (
            str(getattr(splice_cfg, "sample_select", "geometry")).lower() == "energy"
            and (bool(xtb_cfg.get("enabled")) or bool(ff_cfg.get("enabled")))
        )
        sampled_meta: dict[str, Any] = {}
        try:
            frag_mol = _get_fragment_mol(fragment_id)
            if use_sampling:
                from . import sampling as sampling_mod

                chosen = sampling_mod.sample_splices(
                    parent_mol,
                    ps,
                    frag_mol,
                    SiteRef(int(job["attach_atom"]), int(job["attach_h"])),
                    splice_cfg,
                    xtb_filter=xtb_cfg,
                    ff_filter=ff_cfg,
                    counters={},
                )
                if chosen is None:
                    raise ValueError("torsion energy sampling failed")
                splice = chosen.candidate.base
                sampled_meta = chosen.meta
            else:
                splice = chem.splice_molecules(
                    parent_mol,
                    SiteRef(ps.atom_idx, ps.h_idx),
                    frag_mol,
                    SiteRef(int(job["attach_atom"]), int(job["attach_h"])),
                    splice_cfg,
                )
        except Exception as exc:  # noqa: BLE001 - 单任务失败不拖垮整批
            out.append(
                {
                    "ok": False,
                    "error": f"{type(exc).__name__}: {exc}",
                    "parent_key": int(task["parent_key"]),
                    "fragment_id": fragment_id,
                    "phase": phase,
                }
            )
            continue

        base = {
            "ok": bool(splice.ok),
            "parent_key": int(task["parent_key"]),
            "parent_product_id": task.get("parent_product_id"),
            "phase": phase,
            "fragment_id": fragment_id,
            "used_open_index": used,
            "side": str(job["side"]),
            "depth_l": int(job["depth_l"]),
            "depth_r": int(job["depth_r"]),
            "layer": int(job["layer"]),
            "site_parent_atom": ps.atom_idx,
            "site_parent_h": ps.h_idx,
            "site_fragment_atom": int(job["attach_atom"]),
            "site_fragment_h": int(job["attach_h"]),
            "bond_type": (
                int(splice.junction.bond_type)
                if (splice.ok and splice.junction is not None)
                else 0
            ),
        }
        if not splice.ok or splice.mol is None:
            base["error"] = splice.error
            out.append(base)
            continue
        if sampled_meta:
            base.update(sampled_meta)

        xtb_meta: dict[str, Any] = {}
        if not use_sampling and xtb_cfg.get("enabled"):
            from . import prep as prep_mod

            opt_cfg = _WORKER.get("xtb_prep_config")
            opt_mol, energy, version, xtb_error = prep_mod.optimize_with_xtb(splice.mol, opt_cfg)
            if opt_mol is None:
                base.update({
                    "ok": False,
                    "error": f"XTB_OPT_FAILED: {xtb_error}",
                    "xtb_check": "error",
                    "xtb_version": version,
                })
                out.append(base)
                continue
            junction = splice.junction
            angle: float | None = None
            definition = "unavailable"
            if junction is not None:
                angle, definition = chem.junction_dihedral(
                    opt_mol, int(junction.parent_atom), int(junction.fragment_atom)
                )
            max_deg = float(xtb_cfg.get("max_dihedral_deg", 60.0))
            xtb_meta = {
                "xtb_check": "accepted",
                "xtb_dihedral_deg": None if angle is None else float(angle),
                "xtb_dihedral_def": definition,
                "xtb_energy_eh": energy,
                "xtb_version": version,
            }
            if angle is not None and angle > max_deg:
                base.update({
                    "ok": False,
                    "error": (
                        f"XTB_JUNCTION_DIHEDRAL_EXCEEDED: {angle:.2f} > {max_deg:g} "
                        f"({definition})"
                    ),
                    "xtb_check": "rejected",
                    "xtb_dihedral_deg": float(angle),
                    "xtb_dihedral_def": definition,
                    "xtb_energy_eh": energy,
                    "xtb_version": version,
                })
                out.append(base)
                continue
            try:
                props = chem.mol_properties(opt_mol)
                splice.mol = opt_mol
                splice.molblock = chem.mol_to_molblock(opt_mol)
                splice.smiles = str(props["smiles"])
                splice.inchi_key = str(props["inchi_key"])
                splice.formula = str(props["formula"])
                splice.mw = float(props["mw"])
                splice.exact_mass = float(props["exact_mass"])
                splice.n_atoms = int(props["n_atoms"])
                splice.n_heavy_atoms = int(props["n_heavy_atoms"])
            except Exception as exc:  # noqa: BLE001
                base.update({
                    "ok": False,
                    "error": f"XTB_GEOMETRY_UPDATE_FAILED: {exc}",
                    "xtb_check": "error",
                    "xtb_version": version,
                })
                out.append(base)
                continue

        ff_meta: dict[str, Any] = {}
        if not use_sampling and not xtb_cfg.get("enabled") and ff_cfg.get("enabled"):
            from . import prep as prep_mod

            opt_cfg = _WORKER.get("ff_prep_config")
            ff_ok, ff_name, ff_energy, ff_error = prep_mod.optimize_with_ff(splice.mol, opt_cfg)
            if not ff_ok:
                base.update({
                    "ok": False,
                    "error": f"FF_OPT_FAILED: {ff_error}",
                    "ff_check": "error",
                    "ff_name": ff_name,
                })
                out.append(base)
                continue
            junction = splice.junction
            opt_mol = splice.mol
            angle: float | None = None
            definition = "unavailable"
            if junction is not None:
                angle, definition = chem.junction_dihedral(
                    opt_mol, int(junction.parent_atom), int(junction.fragment_atom)
                )
            max_deg = float(ff_cfg.get("max_dihedral_deg", 60.0))
            ff_meta = {
                "ff_check": "accepted",
                "ff_dihedral_deg": None if angle is None else float(angle),
                "ff_dihedral_def": definition,
                "ff_name": ff_name,
                "ff_energy_kcal": ff_energy,
            }
            if angle is not None and angle > max_deg:
                base.update({
                    "ok": False,
                    "error": (
                        f"FF_JUNCTION_DIHEDRAL_EXCEEDED: {angle:.2f} > {max_deg:g} "
                        f"({definition})"
                    ),
                    "ff_check": "rejected",
                    "ff_dihedral_deg": float(angle),
                    "ff_dihedral_def": definition,
                    "ff_name": ff_name,
                    "ff_energy_kcal": ff_energy,
                })
                out.append(base)
                continue
            try:
                props = chem.mol_properties(opt_mol)
                splice.mol = opt_mol
                splice.molblock = chem.mol_to_molblock(opt_mol)
                splice.smiles = str(props["smiles"])
                splice.inchi_key = str(props["inchi_key"])
                splice.formula = str(props["formula"])
                splice.mw = float(props["mw"])
                splice.exact_mass = float(props["exact_mass"])
                splice.n_atoms = int(props["n_atoms"])
                splice.n_heavy_atoms = int(props["n_heavy_atoms"])
            except Exception as exc:  # noqa: BLE001
                base.update({
                    "ok": False,
                    "error": f"FF_GEOMETRY_UPDATE_FAILED: {exc}",
                    "ff_check": "error",
                    "ff_name": ff_name,
                })
                out.append(base)
                continue

        try:
            sources = provenance.merge_atom_sources(parent_sources, fragment_id, splice)
            others: list[list] = []
            for i, open_site in enumerate(open_sites):
                if i == used:
                    continue
                atom_new = splice.merged_to_final.get(open_site.atom_idx)
                h_new = splice.merged_to_final.get(open_site.h_idx)
                if atom_new is None or h_new is None:  # pragma: no cover - 不应发生
                    continue
                others.append([int(atom_new), int(h_new), open_site.side])
            growth: list | None = None
            if job.get("growth_atom") is not None:
                g_atom_old = splice.num_parent_atoms + int(job["growth_atom"])
                g_h_old = splice.num_parent_atoms + int(job["growth_h"])
                g_atom = splice.merged_to_final.get(g_atom_old)
                g_h = splice.merged_to_final.get(g_h_old)
                if g_atom is not None and g_h is not None:
                    growth = [int(g_atom), int(g_h), str(job["side"])]
            if phase == _SIDE_L:
                new_open = ([growth] if growth else []) + others
            else:
                new_open = others + ([growth] if growth else [])

            base.update(
                {
                    "smiles": splice.smiles,
                    "inchi_key": splice.inchi_key,
                    "molblock": splice.molblock,
                    "formula": splice.formula,
                    "mw": float(splice.mw),
                    "exact_mass": float(splice.exact_mass),
                    "n_atoms": int(splice.n_atoms),
                    "n_heavy_atoms": int(splice.n_heavy_atoms),
                    "atom_sources_rle": atom_sources_to_json(sources),
                    "open_sites": new_open,
                    "junction_atoms": [int(splice.junction.parent_atom), int(splice.junction.fragment_atom)] if splice.junction else [],
                    "error": "",
                }
            )
            if xtb_meta:
                base.update(xtb_meta)
            if ff_meta:
                base.update(ff_meta)
        except Exception as exc:  # noqa: BLE001
            base["ok"] = False
            base["error"] = f"{type(exc).__name__}: {exc}"
        out.append(base)
    return out


def _worker_assess_chunk(task: dict) -> list[dict]:
    """对一个 chunk 的分子做结构评估。"""
    from . import assess as assess_mod

    cfg = _WORKER["assess_config"]
    results: list[dict] = []
    for item in task["items"]:
        key = item["key"]
        try:
            mol = chem.load_molblock(item["molblock"])
            result = assess_mod.assess_molecule(
                mol,
                cfg,
                junction_atoms=tuple(int(x) for x in item.get("junction_atoms") or ()),
                context=item.get("context"),
            )
            results.append({"key": key, "ok": True, "assessment": result.to_dict()})
        except Exception as exc:  # noqa: BLE001 - 评估失败按 reject 处理
            from .models import AssessmentResult

            fallback = AssessmentResult(
                status=Status.REJECT.value,
                valid=False,
                hard_failures=[f"ASSESS_ERROR:{type(exc).__name__}"],
                scores={"validity": 0.0, "steric": 0.0, "planarity": 0.0, "synth": 0.0, "total": 0.0},
                metrics={},
                details={"error": str(exc)[:500]},
            )
            results.append({"key": key, "ok": False, "error": str(exc), "assessment": fallback.to_dict()})
    return results


# --------------------------------------------------------------------------- #
# 执行器（进程池 / 串行）
# --------------------------------------------------------------------------- #
class _Runner:
    """任务执行器：``n_workers>1`` 用进程池，否则本进程串行（便于测试/调试）。"""

    def __init__(self, n_workers: int, library: FragmentLibrary, config: AssemblyConfig) -> None:
        self.n_workers = max(1, int(n_workers))
        self._library_payload = library.to_payload()
        self._worker_cfg = {
            "splice": {
                "target_bond_length": config.splice.target_bond_length,
                "bond_type": config.splice.bond_type,
                "sanitize": config.splice.sanitize,
                "torsion_samples": config.splice.torsion_samples,
                "sample_select": str(config.splice.sample_select),
                "allow_unsaturated_2h_as_1h": bool(config.splice.allow_unsaturated_2h_as_1h),
            },
            "assess": _assess_config_to_dict(config),
            "xtb_filter": {
                "enabled": bool(config.xtb_filter.enabled),
                "xtb_bin": str(config.xtb_filter.xtb_bin),
                "gfn": str(config.xtb_filter.gfn),
                "max_dihedral_deg": float(config.xtb_filter.max_dihedral_deg),
                "timeout_sec": float(config.xtb_filter.timeout_sec),
                "require_xtb": bool(config.xtb_filter.require_xtb),
            },
            "ff_filter": {
                "enabled": bool(config.ff_filter.enabled),
                "ff": str(config.ff_filter.ff),
                "max_dihedral_deg": float(config.ff_filter.max_dihedral_deg),
                "max_iters": int(config.ff_filter.max_iters),
            },
        }
        self._pool: ProcessPoolExecutor | None = None

    def __enter__(self) -> "_Runner":
        if self.n_workers > 1:
            # Linux 优先 fork（启动快、无需重复 pickle 片段库）；无 fork 的平台退回默认/spawn
            ctx = None
            try:
                ctx = mp.get_context("fork")
            except (ValueError, RuntimeError):  # pragma: no cover - Windows/macOS 部分环境
                ctx = None
            self._pool = ProcessPoolExecutor(
                max_workers=self.n_workers,
                mp_context=ctx,
                initializer=_worker_init,
                initargs=(self._library_payload, self._worker_cfg),
            )
        else:
            _worker_init(self._library_payload, self._worker_cfg)
        return self

    def __exit__(self, _exc_type, _exc, _tb) -> None:
        if self._pool is not None:
            self._pool.shutdown(wait=True, cancel_futures=True)
            self._pool = None

    def run(self, fn: Callable[[dict], list[dict]], tasks: list[dict]) -> list[list[dict]]:
        if not tasks:
            return []
        if self._pool is None:
            return [fn(task) for task in tasks]
        return list(self._pool.map(fn, tasks, chunksize=1))


def _assess_config_to_dict(config: AssemblyConfig) -> dict:
    cfg = config.assess
    return {
        "allowed_elements": list(cfg.allowed_elements),
        "allow_radicals": cfg.allow_radicals,
        "allow_charges": cfg.allow_charges,
        "max_abs_charge": cfg.max_abs_charge,
        "vdw_scale_clash": cfg.vdw_scale_clash,
        "vdw_scale_severe": cfg.vdw_scale_severe,
        "vdw_scale_14": cfg.vdw_scale_14,
        "include_h_contacts": cfg.include_h_contacts,
        "max_clashes": cfg.max_clashes,
        "max_severe_clashes": cfg.max_severe_clashes,
        "aromatic_ring_rmsd_max": cfg.aromatic_ring_rmsd_max,
        "plane_tolerance": cfg.plane_tolerance,
        "junction_dihedral_max": cfg.junction_dihedral_max,
        "max_sascore": cfg.max_sascore,
        "reject_sascore": cfg.reject_sascore,
        "max_undefined_stereo": cfg.max_undefined_stereo,
        "max_small_rings": cfg.max_small_rings,
        "use_pains": cfg.use_pains,
        "use_brenk": cfg.use_brenk,
        "weights": dict(cfg.weights),
        "pass_score": cfg.pass_score,
        "warn_score": cfg.warn_score,
        "relax": cfg.relax,
        "relax_max_iters": cfg.relax_max_iters,
        "relax_radius": cfg.relax_radius,
    }


# --------------------------------------------------------------------------- #
# 运行结果
# --------------------------------------------------------------------------- #
@dataclass
class AssemblyRunResult:
    run_id: str = ""
    ok: bool = False
    stats: dict = field(default_factory=dict)
    error: str = ""
    final_product_ids: list[int] = field(default_factory=list)


# --------------------------------------------------------------------------- #
# 主流程
# --------------------------------------------------------------------------- #
def _new_run_id() -> str:
    return f"{time.strftime('%Y%m%d-%H%M%S')}-{uuid.uuid4().hex[:6]}"


def _resolve_workers(config: AssemblyConfig) -> int:
    if config.n_workers and int(config.n_workers) > 0:
        return int(config.n_workers)
    return max(1, min(8, os.cpu_count() or 1))


def _state_from_result(res: dict, *, key: int) -> dict:
    return {
        "key": key,
        "product_id": None,
        "parent_product_id": res.get("parent_product_id"),
        "fragment_id": res["fragment_id"],
        "molblock": res["molblock"],
        "sources_rle": res["atom_sources_rle"],
        "open_sites": res["open_sites"],
        "smiles": res["smiles"],
        "inchi_key": res["inchi_key"],
        "formula": res["formula"],
        "mw": float(res["mw"]),
        "exact_mass": float(res["exact_mass"]),
        "n_atoms": int(res["n_atoms"]),
        "n_heavy_atoms": int(res["n_heavy_atoms"]),
        "depth_l": int(res["depth_l"]),
        "depth_r": int(res["depth_r"]),
        "layer": int(res["layer"]),
        "side": res["side"],
        "bond_type": int(res["bond_type"]),
        "site_parent_atom": res["site_parent_atom"],
        "site_parent_h": res["site_parent_h"],
        "site_fragment_atom": res["site_fragment_atom"],
        "site_fragment_h": res["site_fragment_h"],
        "junction_atoms": res.get("junction_atoms") or [],
    }


def _dedupe_results(results: Iterable[dict], *, seen: set[Any], stats: dict) -> list[dict]:
    """运行内去重。

    去重键 = (分子身份, 开放位点签名)。必须带上开放位点：同一中间态分子可能因
    "从片段的不同剩余位点继续延伸"而构成不同的未来组合空间（如苯环上邻/间/对位），
    仅按 InChIKey 去重会错误地丢掉这些分支（``growth_site_strategy="all"`` 时尤其明显）。
    最终产物 seal 后 open_sites 为空，等价于纯 InChIKey 去重。
    """
    kept: list[dict] = []
    for res in results:
        xtb_check = str(res.get("xtb_check") or "")
        if xtb_check == "accepted":
            stats["xtb_opt"] = stats.get("xtb_opt", 0) + 1
        elif xtb_check == "rejected":
            stats["xtb_rejected"] = stats.get("xtb_rejected", 0) + 1
        elif xtb_check == "error":
            stats["xtb_fail"] = stats.get("xtb_fail", 0) + 1
        ff_check = str(res.get("ff_check") or "")
        if ff_check == "accepted":
            stats["ff_opt"] = stats.get("ff_opt", 0) + 1
        elif ff_check == "rejected":
            stats["ff_rejected"] = stats.get("ff_rejected", 0) + 1
        elif ff_check == "error":
            stats["ff_fail"] = stats.get("ff_fail", 0) + 1
        if not res.get("ok"):
            stats["splice_fail"] += 1
            if stats.get("splice_fail", 0) <= 3:
                logger.warning("拼接失败示例：%s", str(res.get("error"))[:200])
            continue
        stats["splice_ok"] += 1
        identity = str(res.get("inchi_key") or res.get("smiles") or "")
        if not identity:
            stats["missing_identity"] += 1
            continue
        opens = res.get("open_sites") or []
        site_sig = tuple(sorted((int(a), int(h), str(side)) for a, h, side in opens))
        key: Any = (identity, site_sig)
        if key in seen:
            stats["dedupe_in_run"] += 1
            continue
        seen.add(key)
        kept.append(res)
    return kept


def _build_job_tasks(
    states: Sequence[dict],
    plans: dict[str, FragmentPlan],
    candidates: Sequence[str],
    config: AssemblyConfig,
    *,
    phase: str,
    terminal: bool,
) -> list[dict]:
    tasks: list[dict] = []
    chunk_size = max(1, int(config.chunk_size))
    for state in states:
        jobs: list[dict] = []
        for fid in candidates:
            plan = plans.get(fid)
            if plan is None or not plan.attach_classes:
                continue
            if terminal:
                if not config.allow_terminal_monotopic and plan.n_sites < max(2, int(config.min_inner_sites)):
                    continue
                attach_classes = plan.attach_classes
                growth_for = {site.atom_idx: [None] for site in attach_classes}
            else:
                if not plan.can_inner or plan.n_sites < int(config.min_inner_sites):
                    continue
                attach_classes = plan.attach_classes
                growth_for = plan.growth
            for site in attach_classes:
                growth_opts = growth_for.get(site.atom_idx) or []
                for growth in growth_opts:
                    jobs.append(
                        {
                            "fragment_id": fid,
                            "attach_atom": int(site.atom_idx),
                            "attach_h": int(site.h_idx),
                            "growth_atom": int(growth.atom_idx) if growth is not None else None,
                            "growth_h": int(growth.h_idx) if growth is not None else None,
                            "used_open_index": 0,
                            "side": _SIDE_L if phase == _SIDE_L else _SIDE_R,
                            "depth_l": int(state["depth_l"]) + (1 if phase == _SIDE_L else 0),
                            "depth_r": int(state["depth_r"]) + (1 if phase == _SIDE_R else 0),
                            "layer": int(config.layers),
                        }
                    )
        if not jobs:
            continue
        for start in range(0, len(jobs), chunk_size):
            tasks.append(
                {
                    "parent_key": int(state["key"]),
                    "parent_product_id": state.get("product_id"),
                    "parent_molblock": state["molblock"],
                    "parent_sources_rle": state["sources_rle"],
                    "parent_open_sites": state["open_sites"],
                    "phase": phase,
                    "jobs": jobs[start:start + chunk_size],
                }
            )
    return tasks


def _insert_states(
    db: "Database",
    states: list[dict],
    *,
    run_id: str,
    kind: str,
    config: AssemblyConfig,
    assessments: dict[int, Any] | None = None,
    timings: dict | None = None,
) -> tuple[int, int]:
    """批量插入节点（单事务），并把 product_id 回填到 states。"""
    t_start = time.perf_counter()
    inserted = duplicates = 0
    now = utcnow_str()
    with db.transaction():
        for state in states:
            assessment = (assessments or {}).get(int(state["key"]))
            rec = ProductRecord(
                run_id=run_id,
                kind=kind,
                layer=int(state["layer"]),
                parent_id=state.get("parent_product_id"),
                fragment_id=state.get("fragment_id"),
                depth_l=int(state["depth_l"]),
                depth_r=int(state["depth_r"]),
                smiles=state["smiles"],
                inchi_key=state["inchi_key"],
                molblock=state["molblock"],
                formula=state["formula"],
                n_atoms=int(state["n_atoms"]),
                n_heavy_atoms=int(state["n_heavy_atoms"]),
                exact_mass=float(state["exact_mass"]),
                mw=float(state["mw"]),
                bond_type=int(state["bond_type"]),
                site_parent_atom=state.get("site_parent_atom"),
                site_parent_h=state.get("site_parent_h"),
                site_fragment_atom=state.get("site_fragment_atom"),
                site_fragment_h=state.get("site_fragment_h"),
                side=state.get("side") or "",
                atom_sources=atom_sources_from_json(state["sources_rle"]),
                open_sites=[
                    OpenSite(int(a), int(h), str(side)) for a, h, side in state.get("open_sites") or []
                ],
                assessment=assessment,
                status=(
                    assessment.status if assessment is not None
                    else (Status.INTERMEDIATE.value if kind == Kind.ARM.value else Status.CORE.value)
                ),
                created_at=now,
                updated_at=now,
            )
            pid = db.insert_product(rec)
            if pid is None:
                duplicates += 1
                state["product_id"] = None
            else:
                inserted += 1
                state["product_id"] = int(pid)
    if timings is not None:
        timings["insert_sec"] = timings.get("insert_sec", 0.0) + (time.perf_counter() - t_start)
    return inserted, duplicates


def _assess_states(
    runner: _Runner,
    states: list[dict],
    *,
    config: AssemblyConfig,
    chunk_size: int = 32,
) -> dict[int, Any]:
    """并行评估，返回 ``state_key -> AssessmentResult``。"""
    from .models import AssessmentResult

    items: list[dict] = []
    for state in states:
        items.append(
            {
                "key": int(state["key"]),
                "molblock": state["molblock"],
                "junction_atoms": state.get("junction_atoms") or [],
                "context": {
                    "layer": int(state["layer"]),
                    "n_fragments": len({s.fragment_id for s in atom_sources_from_json(state["sources_rle"])}),
                    "bond_type": int(state["bond_type"]),
                },
            }
        )
    tasks = [{"items": items[i:i + chunk_size]} for i in range(0, len(items), chunk_size)]
    out: dict[int, AssessmentResult] = {}
    for chunk_result in runner.run(_worker_assess_chunk, tasks):
        for item in chunk_result:
            out[int(item["key"])] = AssessmentResult.from_dict(item.get("assessment"))
    return out


def _assess_intermediates_if_needed(
    runner: "_Runner",
    states: list[dict],
    config: AssemblyConfig,
    stats: dict,
) -> dict[int, Any]:
    """按配置评估中间态（默认不评估以省时）；返回 state_key -> AssessmentResult。"""
    if not config.assess_intermediates or not states:
        return {}
    t0 = time.perf_counter()
    assessments = _assess_states(runner, states, config=config)
    stats["timings"]["assess_sec"] = stats["timings"].get("assess_sec", 0.0) + (
        time.perf_counter() - t0
    )
    stats["assessed"] += len(assessments)
    return assessments


def run_assembly(
    db: "Database",
    library: FragmentLibrary,
    config: AssemblyConfig,
    *,
    progress: Callable[[dict], None] | None = None,
) -> AssemblyRunResult:
    """执行一次完整组合，返回运行统计。"""
    if config.symmetric:
        from .symmetric import run_symmetric_assembly

        return run_symmetric_assembly(db, library, config, progress=progress)
    started = time.time()
    result = AssemblyRunResult()
    stats: dict = {
        "layers": int(config.layers),
        "n_workers": _resolve_workers(config),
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
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "truncated": False,
        "phase_l": {},
        "phase_r": {},
        "timings": {"splice_sec": 0.0, "assess_sec": 0.0, "insert_sec": 0.0},
        "elapsed_sec": 0.0,
    }
    run_id = config.run_id or _new_run_id()
    result.run_id = run_id

    def emit(payload: dict) -> None:
        if progress is not None:
            try:
                progress(payload)
            except Exception:  # pragma: no cover
                logger.exception("progress 回调异常，忽略")

    try:
        if config.layers < 0:
            raise ValueError("layers 必须 >= 0")
        if not config.store_intermediates and config.layers > 0:
            raise ValueError(
                "store_intermediates=False 会破坏装配树与回放：线性链组合要求中间态入库"
                "（child.parent_id 需要指向真实节点）"
            )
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
                    f"{config.xtb_filter.xtb_bin!r}（请安装 xTB 或关闭 xtb_filter）"
                )
        if not library:
            raise ValueError("片段库为空")

        # 1) 片段落库（可追溯查询需要）
        candidate_ids = list(config.fragment_ids) if config.fragment_ids else sorted(library.ids())
        for fid in candidate_ids:
            db.upsert_fragment(library.get(fid))
        for uid in config.core.units:
            db.upsert_fragment(library.get(uid))

        # 2) 构建核心
        seed = provenance.build_core(config.core, library, config.splice)
        if not seed.ok or seed.mol is None:
            raise ValueError(f"核心构建失败：{seed.error}")

        # 2.5) core join 过滤：auto_core.xtb_filter / auto_core.ff_filter 负责 core；
        # 无 auto_core 的显式 core 使用 assembly 过滤器（控制文件已写入 core_*）。
        sample_core = None
        if (
            (config.core_xtb_filter.enabled or config.core_ff_filter.enabled)
            and seed.join_junction is not None
            and str(config.splice.sample_select).lower() == "energy"
        ):
            from . import sampling as sampling_mod

            sample_core = sampling_mod.lock_open_sites(config.core, seed)
            if sample_core is not None:
                selected = sampling_mod.sample_cores(
                    sample_core,
                    library,
                    config.splice,
                    xtb_filter=config.core_xtb_filter,
                    ff_filter=config.core_ff_filter,
                    counters=stats,
                )
                if selected is None:
                    raise ValueError(
                        "两片段核心的所有 torsion 采样均优化失败或二面角超阈值"
                    )
                seed = selected.candidate.base
        if config.core_xtb_filter.enabled and seed.join_junction is not None and sample_core is None:
            from . import prep as prep_mod

            core_xtb_cfg = PrepConfig(
                method="xtb",
                xtb_bin=str(config.core_xtb_filter.xtb_bin),
                xtb_gfn=str(config.core_xtb_filter.gfn),
                xtb_timeout_sec=float(config.core_xtb_filter.timeout_sec),
                require_xtb=True,
            )
            opt_mol, _, _, core_xtb_error = prep_mod.optimize_with_xtb(seed.mol, core_xtb_cfg)
            if opt_mol is None:
                raise ValueError(f"两片段核心 xTB 优化失败：{core_xtb_error}")
            core_angle, core_def = chem.junction_dihedral(
                opt_mol,
                int(seed.join_junction.parent_atom),
                int(seed.join_junction.fragment_atom),
            )
            if core_angle is not None and core_angle > float(config.core_xtb_filter.max_dihedral_deg):
                raise ValueError(
                    "两片段核心连接位点二面角超阈值："
                    f"{core_angle:.2f} > {config.core_xtb_filter.max_dihedral_deg:g} ({core_def})"
                )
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

        elif (
            config.core_ff_filter.enabled
            and seed.join_junction is not None
            and sample_core is None
        ):
            from . import prep as prep_mod

            core_ff_cfg = PrepConfig(
                method="ff",
                ff=str(config.core_ff_filter.ff),
                ff_max_iters=int(config.core_ff_filter.max_iters),
            )
            ff_ok, ff_name, ff_energy, core_ff_error = prep_mod.optimize_with_ff(seed.mol, core_ff_cfg)
            if not ff_ok:
                raise ValueError(f"两片段核心力场优化失败：{core_ff_error}")
            core_angle, core_def = chem.junction_dihedral(
                seed.mol,
                int(seed.join_junction.parent_atom),
                int(seed.join_junction.fragment_atom),
            )
            if core_angle is not None and core_angle > float(config.core_ff_filter.max_dihedral_deg):
                raise ValueError(
                    "两片段核心力场二面角超阈值："
                    f"{core_angle:.2f} > {config.core_ff_filter.max_dihedral_deg:g} ({core_def})"
                )
            props = chem.mol_properties(seed.mol)
            seed.molblock = chem.mol_to_molblock(seed.mol)
            seed.smiles = str(props["smiles"])
            seed.inchi_key = str(props["inchi_key"])
            seed.formula = str(props["formula"])
            seed.mw = float(props["mw"])
            seed.exact_mass = float(props["exact_mass"])
            seed.n_atoms = int(props["n_atoms"])
            seed.n_heavy_atoms = int(props["n_heavy_atoms"])

        # 3) 片段枚举计划 / 候选片段
        plans = _build_plans(library, config, candidate_ids)
        candidates = [fid for fid in candidate_ids if fid in plans]
        inner_candidates = [
            fid for fid in candidates
            if plans[fid].n_sites >= int(config.min_inner_sites) and plans[fid].can_inner
        ]
        if config.layers >= 1 and not candidates:
            raise ValueError("没有可参与组合的片段")
        terminal_min_sites = 2 if not config.allow_terminal_monotopic else 1
        terminal_ok = [fid for fid in candidates if plans[fid].n_sites >= terminal_min_sites]
        if config.layers >= 1 and not terminal_ok:
            raise ValueError(
                f"没有可用作最外层的片段（allow_terminal_monotopic=False 时需要 >= "
                f"{max(2, int(config.min_inner_sites))} 个位点）"
            )
        if config.layers >= 2 and not inner_candidates:
            # 只有 >=2 层时才存在"内层"（1 层时片段就在最外层，允许单点端基）
            raise ValueError(
                f"没有可用作内层的片段（需要 >= {config.min_inner_sites} 个位点且可继续延伸）"
            )

        db.create_run(run_id, config_to_dict(config), started_at=utcnow_str())
        emit({"event": "run_start", "run_id": run_id, "layers": config.layers,
              "candidates": len(candidates), "workers": stats["n_workers"]})

        # 3.5) 可选：评估核心种子（与 arm 中间态一起由 assess_intermediates 控制）
        core_assessment = None
        if config.assess_intermediates:
            from . import assess as assess_mod

            _t0 = time.perf_counter()
            try:
                core_assessment = assess_mod.assess_molecule(
                    seed.mol,
                    config=config.assess,
                    molblock=seed.molblock,
                    context={
                        "layer": 0,
                        "n_fragments": len(seed.seed_fragment_ids),
                        "bond_type": int(config.splice.bond_type) or 1,
                    },
                )
                stats["assessed"] += 1
            except Exception as exc:  # noqa: BLE001 - 核心评估失败不应中断组合
                logger.warning("核心种子评估失败（继续组合）：%s", exc)
            stats["timings"]["assess_sec"] += time.perf_counter() - _t0
            emit(
                {
                    "event": "assess_core",
                    "ok": core_assessment is not None,
                    "status": core_assessment.status if core_assessment else "",
                    "score_total": (
                        core_assessment.scores.get("total", 0.0) if core_assessment else None
                    ),
                }
            )

        # 4) 写入核心种子节点
        now = utcnow_str()
        seed_rec = ProductRecord(
            run_id=run_id,
            kind=Kind.CORE.value,
            layer=0,
            parent_id=None,
            fragment_id=None,
            seed_fragment_ids=seed.seed_fragment_ids,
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
            bond_type=int(config.splice.bond_type),
            atom_sources=seed.atom_sources,
            open_sites=seed.open_sites,
            seed_json=seed.seed_json,
            assessment=core_assessment,
            status=Status.CORE.value,
            created_at=now,
            updated_at=now,
        )
        seed_id = db.insert_product(seed_rec)
        if seed_id is None:  # pragma: no cover - core 不参与唯一约束
            raise RuntimeError("核心节点写入失败（不应发生）")
        stats["inserted"]["core"] += 1
        seed_state = {
            "key": 0,
            "product_id": int(seed_id),
            "parent_product_id": None,
            "fragment_id": None,
            "molblock": seed.molblock,
            "sources_rle": atom_sources_to_json(seed.atom_sources),
            "open_sites": [[s.atom_idx, s.h_idx, s.side] for s in seed.open_sites],
            "smiles": seed.smiles,
            "inchi_key": seed.inchi_key,
            "formula": seed.formula,
            "mw": seed.mw,
            "exact_mass": seed.exact_mass,
            "n_atoms": seed.n_atoms,
            "n_heavy_atoms": seed.n_heavy_atoms,
            "depth_l": 0,
            "depth_r": 0,
            "layer": 0,
            "side": "",
            "bond_type": int(config.splice.bond_type) or 1,
            "junction_atoms": [],
        }

        final_states: list[dict] = []
        if config.layers > 0:
            with _Runner(stats["n_workers"], library, config) as runner:
                # ---------------- Phase L ----------------
                frontier: list[dict] = [seed_state]
                next_key = 1
                for depth in range(1, int(config.layers) + 1):
                    terminal = depth == int(config.layers)
                    tasks = _build_job_tasks(
                        frontier, plans, inner_candidates if not terminal else candidates,
                        config, phase=_SIDE_L, terminal=terminal,
                    )
                    stats["splice_jobs"] += sum(len(t["jobs"]) for t in tasks)
                    results: list[dict] = []
                    _t0 = time.perf_counter()
                    for chunk in runner.run(_worker_splice_chunk, tasks):
                        results.extend(chunk)
                    stats["timings"]["splice_sec"] += time.perf_counter() - _t0
                    seen: set[Any] = set()
                    kept = _dedupe_results(results, seen=seen, stats=stats)
                    states = [_state_from_result(res, key=next_key + i) for i, res in enumerate(kept)]
                    next_key += len(states)
                    if config.max_states_per_layer and len(states) > int(config.max_states_per_layer):
                        states = states[: int(config.max_states_per_layer)]
                        stats["truncated"] = True
                        logger.warning("Phase L depth %d 状态数超过上限，截断为 %d", depth, len(states))
                    arm_assess = _assess_intermediates_if_needed(runner, states, config, stats)
                    if config.store_intermediates:
                        ins, dup = _insert_states(
                            db, states, run_id=run_id, kind=Kind.ARM.value, config=config,
                            assessments=arm_assess, timings=stats["timings"],
                        )
                        stats["inserted"]["arm"] += ins
                        stats["duplicates"]["arm"] += dup
                    stats["phase_l"][str(depth)] = len(states)
                    emit({"event": "phase_l", "depth": depth, "layers": config.layers,
                          "splice_jobs": stats["splice_jobs"], "states": len(states),
                          "elapsed_sec": round(time.time() - started, 3)})
                    frontier = states
                    if not frontier:
                        logger.warning("Phase L depth %d 无可用状态，提前结束", depth)
                        break

                # ---------------- Phase R ----------------
                for depth in range(1, int(config.layers) + 1):
                    if not frontier:
                        break
                    terminal = depth == int(config.layers)
                    tasks = _build_job_tasks(
                        frontier, plans, inner_candidates if not terminal else candidates,
                        config, phase=_SIDE_R, terminal=terminal,
                    )
                    stats["splice_jobs"] += sum(len(t["jobs"]) for t in tasks)
                    results = []
                    _t0 = time.perf_counter()
                    for chunk in runner.run(_worker_splice_chunk, tasks):
                        results.extend(chunk)
                    stats["timings"]["splice_sec"] += time.perf_counter() - _t0
                    seen = set()
                    kept = _dedupe_results(results, seen=seen, stats=stats)
                    states = [_state_from_result(res, key=next_key + i) for i, res in enumerate(kept)]
                    next_key += len(states)
                    if config.max_states_per_layer and not terminal and len(states) > int(config.max_states_per_layer):
                        states = states[: int(config.max_states_per_layer)]
                        stats["truncated"] = True
                    if terminal:
                        final_states = states
                        stats["phase_r"][str(depth)] = len(states)
                        emit({"event": "phase_r", "depth": depth, "layers": config.layers,
                              "splice_jobs": stats["splice_jobs"], "states": len(states),
                              "elapsed_sec": round(time.time() - started, 3)})
                    else:
                        arm_assess = _assess_intermediates_if_needed(runner, states, config, stats)
                        if config.store_intermediates:
                            ins, dup = _insert_states(
                                db, states, run_id=run_id, kind=Kind.ARM.value, config=config,
                                assessments=arm_assess, timings=stats["timings"],
                            )
                            stats["inserted"]["arm"] += ins
                            stats["duplicates"]["arm"] += dup
                        stats["phase_r"][str(depth)] = len(states)
                        emit({"event": "phase_r", "depth": depth, "layers": config.layers,
                              "splice_jobs": stats["splice_jobs"], "states": len(states),
                              "elapsed_sec": round(time.time() - started, 3)})
                        frontier = states
        else:
            # layers == 0：核心本身就是最终产物。为保持"所有最终分子都进入 products 表且参与去重/
            # 评估/回放"的一致性，额外写一个 parent=core 的 identity 产物节点（分子不变）。
            stats["phase_l"] = {}
            stats["phase_r"] = {}
            final_states = [
                {
                    "key": 1,
                    "product_id": None,
                    "parent_product_id": int(seed_id),
                    "fragment_id": None,
                    "molblock": seed.molblock,
                    "sources_rle": atom_sources_to_json(seed.atom_sources),
                    "open_sites": [],
                    "smiles": seed.smiles,
                    "inchi_key": seed.inchi_key,
                    "formula": seed.formula,
                    "mw": seed.mw,
                    "exact_mass": seed.exact_mass,
                    "n_atoms": seed.n_atoms,
                    "n_heavy_atoms": seed.n_heavy_atoms,
                    "depth_l": 0,
                    "depth_r": 0,
                    "layer": 0,
                    "side": "",
                    "bond_type": int(config.splice.bond_type) or 1,
                    "junction_atoms": [],
                }
            ]

        # ---------------- 最终产物：跨库去重 → 评估 → 入库 ----------------
        if final_states:
            if config.dedupe_against_db:
                inchi_keys = [s["inchi_key"] for s in final_states if s["inchi_key"]]
                existing = db.existing_inchi_keys(inchi_keys) if inchi_keys else set()
                # 兜底：InChIKey 生成失败（空串）的结构用 canonical SMILES 做跨 run 去重
                smiles_keys = [s["smiles"] for s in final_states if not s["inchi_key"] and s.get("smiles")]
                existing_smiles = (
                    db.existing_smiles(smiles_keys) if smiles_keys and hasattr(db, "existing_smiles") else set()
                )
                if existing or existing_smiles:
                    before = len(final_states)
                    final_states = [
                        state
                        for state in final_states
                        if not (
                            (state["inchi_key"] and state["inchi_key"] in existing)
                            or (
                                not state["inchi_key"]
                                and state.get("smiles") in existing_smiles
                            )
                        )
                    ]
                    stats["dedupe_db"] += before - len(final_states)
            if config.max_products is not None and len(final_states) > int(config.max_products):
                final_states = final_states[: int(config.max_products)]
                stats["truncated"] = True
            emit({"event": "assess_start", "states": len(final_states), "workers": stats["n_workers"]})
            with _Runner(stats["n_workers"], library, config) as runner:
                _t0 = time.perf_counter()
                assessments = _assess_states(runner, final_states, config=config)
                stats["timings"]["assess_sec"] += time.perf_counter() - _t0
            emit({"event": "assess_done", "assessed": len(assessments),
                  "elapsed_sec": round(stats["timings"]["assess_sec"], 3)})
            stats["assessed"] += len(assessments)
            pass_states: list[dict] = []
            reject_states: list[dict] = []
            for state in final_states:
                ar = assessments.get(int(state["key"]))
                if ar is not None and ar.status == Status.REJECT.value:
                    if config.store_rejected:
                        reject_states.append(state)
                    else:
                        stats["rejected"] += 1
                else:
                    pass_states.append(state)
            ins, dup = _insert_states(
                db, pass_states, run_id=run_id, kind=Kind.PRODUCT.value,
                config=config, assessments=assessments, timings=stats["timings"],
            )
            stats["inserted"]["product"] += ins
            stats["duplicates"]["product"] += dup
            stats["dedupe_db"] += dup
            for state in pass_states:
                if state.get("product_id") is not None:
                    result.final_product_ids.append(int(state["product_id"]))
            if reject_states:
                ins, dup = _insert_states(
                    db, reject_states, run_id=run_id, kind=Kind.PRODUCT.value,
                    config=config, assessments=assessments, timings=stats["timings"],
                )
                stats["inserted"]["product"] += ins
                stats["duplicates"]["product"] += dup
                stats["rejected"] += len(reject_states)

        stats["final_products"] = len(result.final_product_ids)
        stats["elapsed_sec"] = round(time.time() - started, 3)
        total_ops = stats["splice_jobs"] + stats["assessed"]
        stats["throughput_ops_per_sec"] = round(total_ops / max(stats["elapsed_sec"], 1e-9), 2)
        db.finish_run(run_id, status="completed", stats=stats)
        result.ok = True
        result.stats = stats
        emit({"event": "run_finish", **stats})
        logger.info(
            "组合完成 run=%s layers=%d 作业=%d 最终产物=%d 拒绝=%d 用时=%.2fs",
            run_id, config.layers, stats["splice_jobs"], stats["final_products"],
            stats["rejected"], stats["elapsed_sec"],
        )
        return result
    except Exception as exc:  # noqa: BLE001
        stats["elapsed_sec"] = round(time.time() - started, 3)
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        result.stats = stats
        try:
            db.finish_run(run_id, status="failed", stats={**stats, "error": result.error})
        except Exception:  # pragma: no cover
            pass
        logger.exception("组合运行失败")
        return result
