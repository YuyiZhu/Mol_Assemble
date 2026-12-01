"""从片段库自动提取/选择 core（owner: Lead）。

背景：用户只提供片段 CSV（无单独 core CSV、无几何信息），因此需要从片段库中
自动判断"哪个片段适合作为组合核心"。核心的硬性条件：**至少 2 个 X–H 偶联位点**
（左右臂各需一个开放位点）；在此之上按"刚性/芳香性/位点丰富度/规模"打分排序：

* ``auto``（默认）：综合评分 = 位点数 + 对称位点类数 + 芳香环 + 环数 - 可旋转键 - 规模惩罚；
* ``most-sites``：位点数优先（可接更多层/位置）；
* ``most-rings``：芳香/稠环优先（更刚性、共平面）；
* ``smallest``：分子量最小（核心尽量轻）；
* ``name:<子串>`` / ``fragment:<id>``：人工指定。

支持输出可直接用于 ``assembly run --config`` 的 JSON；也支持 ``--core-units auto``。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from . import chem
from .models import FragmentSpec

__all__ = [
    "CoreCandidate",
    "CORE_STRATEGIES",
    "evaluate_fragment",
    "rank_core_candidates",
    "pick_core",
    "build_core_config",
    "write_core_config",
]

#: 支持的 core 选择策略（CLI 与 auto core 共用）
CORE_STRATEGIES: tuple[str, ...] = ("auto", "most-sites", "most-rings", "smallest")


@dataclass
class CoreCandidate:
    """一个候选核心片段及其可解释特征/打分。"""

    fragment_id: str
    name: str = ""
    smiles: str = ""
    formula: str = ""
    mw: float = 0.0
    n_sites: int = 0
    n_site_classes: int = 0
    n_rings: int = 0
    n_aromatic_rings: int = 0
    rotatable_bonds: int = 0
    fsp3: float = 0.0
    score: float = 0.0
    reasons: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "fragment_id": self.fragment_id,
            "name": self.name,
            "smiles": self.smiles,
            "formula": self.formula,
            "mw": round(self.mw, 3),
            "n_sites": self.n_sites,
            "n_site_classes": self.n_site_classes,
            "n_rings": self.n_rings,
            "n_aromatic_rings": self.n_aromatic_rings,
            "rotatable_bonds": self.rotatable_bonds,
            "fsp3": round(self.fsp3, 3),
            "score": round(self.score, 4),
            "reasons": list(self.reasons),
        }


def evaluate_fragment(frag: FragmentSpec) -> CoreCandidate | None:
    """计算单个片段的 core 候选特征；无法解析/无位点则返回 ``None``。"""
    if not frag.molblock or len(frag.sites) < 2:
        return None
    try:
        mol = chem.load_molblock(frag.molblock)
    except Exception:
        return None
    try:
        n_rings = int(mol.GetRingInfo().NumRings())
        n_aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        rotatable = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        mw = float(Chem.Descriptors.MolWt(mol))
    except Exception:  # pragma: no cover - 极端结构
        return None
    n_classes = len(chem.unique_site_classes(frag.sites))
    score = (
        0.6 * len(frag.sites)
        + 1.2 * n_classes
        + 2.0 * n_aromatic_rings
        + 0.5 * n_rings
        - 0.4 * rotatable
        - 0.002 * mw
    )
    reasons = [
        f"sites={len(frag.sites)}",
        f"site_classes={n_classes}",
        f"aromatic_rings={n_aromatic_rings}",
        f"rings={n_rings}",
        f"rotatable_bonds={rotatable}",
        f"mw={mw:.1f}",
    ]
    return CoreCandidate(
        fragment_id=frag.fragment_id,
        name=frag.name,
        smiles=frag.smiles,
        formula=frag.formula,
        mw=mw,
        n_sites=len(frag.sites),
        n_site_classes=n_classes,
        n_rings=n_rings,
        n_aromatic_rings=n_aromatic_rings,
        rotatable_bonds=rotatable,
        fsp3=fsp3,
        score=score,
        reasons=reasons,
    )


def _sort_key(candidate: CoreCandidate, strategy: str) -> tuple:
    if strategy == "most-sites":
        return (-candidate.n_sites, -candidate.n_site_classes, -candidate.score, candidate.mw)
    if strategy == "most-rings":
        return (-candidate.n_aromatic_rings, -candidate.n_rings, -candidate.score, -candidate.n_sites)
    if strategy == "smallest":
        return (candidate.mw, -candidate.n_sites, -candidate.score)
    # auto：综合分高者优先；并列时位点多、分子量小者优先
    return (-candidate.score, -candidate.n_sites, candidate.mw, candidate.fragment_id)


def rank_core_candidates(
    fragments: Iterable[FragmentSpec],
    *,
    strategy: str = "auto",
    top: int | None = None,
    min_sites: int = 2,
) -> list[CoreCandidate]:
    """按策略对片段库中的 core 候选排序（只保留 >= ``min_sites`` 个位点的片段）。

    ``strategy`` 支持 ``name:<子串>`` 与 ``fragment:<id>`` 两种人工指定方式。
    """
    strategy = str(strategy or "auto").strip()
    name_query: str | None = None
    fragment_query: str | None = None
    base_strategy = strategy
    if strategy.lower().startswith("name:"):
        name_query = strategy.split(":", 1)[1].strip().lower()
        base_strategy = "auto"
    elif strategy.lower().startswith("fragment:"):
        fragment_query = strategy.split(":", 1)[1].strip()
        base_strategy = "fragment"
    elif strategy not in CORE_STRATEGIES:
        raise ValueError(f"未知 core 策略：{strategy!r}；可选：{CORE_STRATEGIES} 或 name:/fragment:")

    candidates: list[CoreCandidate] = []
    for frag in fragments:
        if len(frag.sites) < int(min_sites):
            continue
        if name_query is not None and name_query not in (frag.name or "").lower() and name_query not in frag.smiles.lower():
            continue
        if fragment_query is not None and frag.fragment_id != fragment_query:
            continue
        candidate = evaluate_fragment(frag)
        if candidate is not None:
            candidates.append(candidate)
    if base_strategy == "fragment":
        candidates.sort(key=lambda c: (-c.n_sites, -c.score))
    else:
        candidates.sort(key=lambda c: _sort_key(c, base_strategy))
    if top is not None:
        candidates = candidates[: int(top)]
    return candidates


def pick_core(
    fragments: Iterable[FragmentSpec],
    *,
    strategy: str = "auto",
    min_sites: int = 2,
) -> CoreCandidate:
    """选出唯一核心片段；没有合格候选时抛 ``ValueError``。"""
    ranked = rank_core_candidates(fragments, strategy=strategy, top=1, min_sites=min_sites)
    if not ranked:
        raise ValueError(
            f"没有可作核心的片段（需要 >= {min_sites} 个 X–H 偶联位点；策略={strategy!r}）。"
            "请先 fragments ingest/import 片段，或用 --core-units 指定。"
        )
    return ranked[0]


def build_core_config(
    candidate: CoreCandidate,
    *,
    fragment_ids: Sequence[str] | None = None,
    layers: int = 2,
    core_id: str | None = None,
) -> dict:
    """生成可供 ``assembly run --config`` 使用的 JSON 配置（单片段核心）。"""
    return {
        "core": {
            "core_id": core_id or f"auto-core-{candidate.fragment_id}",
            "units": [candidate.fragment_id],
        },
        "layers": int(layers),
        "fragment_ids": list(fragment_ids) if fragment_ids is not None else None,
    }


def write_core_config(
    candidate: CoreCandidate,
    path: str | Path,
    *,
    fragment_ids: Sequence[str] | None = None,
    layers: int = 2,
    core_id: str | None = None,
) -> Path:
    """把 core 配置写入 JSON 文件并返回路径。"""
    import json

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            build_core_config(candidate, fragment_ids=fragment_ids, layers=layers, core_id=core_id),
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    return out
