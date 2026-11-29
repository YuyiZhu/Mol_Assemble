"""molassembly 数据模型与序列化工具（全模块共享契约，owner: Lead）。

约定
----
* 所有原子索引都是"所属分子内 0-based 索引"。
* molblock 为 V2000、含显式 H 与 3D 坐标。
* 分子身份以完整 InChIKey 为唯一键。
* ``AtomSource`` 列表长度必须等于分子原子数；DB 中用 RLE-JSON 压缩存储。
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from typing import Any, Iterable


# --------------------------------------------------------------------------- #
# 枚举
# --------------------------------------------------------------------------- #
class Status(str, Enum):
    """产物状态。"""

    PASS = "pass"
    WARN = "warn"
    REJECT = "reject"
    INTERMEDIATE = "intermediate"  # 中间态（尚未完成全部层）
    CORE = "core"                  # 种子核心


class Kind(str, Enum):
    """节点类型。"""

    CORE = "core"
    ARM = "arm"
    PRODUCT = "product"


# --------------------------------------------------------------------------- #
# 基础小对象
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class SiteRef:
    """分子内的一个可成键 X–H 位点（显式 H 将被删除）。"""

    atom_idx: int
    h_idx: int

    def as_tuple(self) -> tuple[int, int]:
        return (self.atom_idx, self.h_idx)


@dataclass
class OpenSite:
    """装配中间态上仍可用于继续延伸的开放位点。"""

    atom_idx: int
    h_idx: int
    side: str = ""  # "L" / "R"

    def to_ref(self) -> SiteRef:
        return SiteRef(self.atom_idx, self.h_idx)


@dataclass
class SiteSpec:
    """片段上的候选偶联位点。"""

    atom_idx: int
    h_idx: int
    element: str = "C"
    heavy_degree: int = 0
    aromatic: bool = False
    symmetry_rank: int = 0


@dataclass
class FragmentSpec:
    """片段库中的一个片段（3D 结构 + 位点信息）。"""

    fragment_id: str
    name: str = ""
    molblock: str = ""
    smiles: str = ""
    inchi_key: str = ""
    formula: str = ""
    n_atoms: int = 0
    n_heavy_atoms: int = 0
    sites: list[SiteSpec] = field(default_factory=list)
    source: str = ""
    created_at: str = ""
    updated_at: str = ""
    props: dict[str, Any] = field(default_factory=dict)

    def site_refs(self) -> list[SiteRef]:
        return [SiteRef(s.atom_idx, s.h_idx) for s in self.sites]


@dataclass
class AtomSource:
    """产物中某个原子的来源：哪个片段（或核心单元）的哪个原子。"""

    fragment_id: str
    frag_atom_idx: int


@dataclass
class JunctionInfo:
    """一次拼接形成的新键及其局部几何。"""

    parent_atom: int = -1
    fragment_atom: int = -1
    parent_site_atom: int = -1
    parent_site_h: int = -1
    fragment_site_atom: int = -1
    fragment_site_h: int = -1
    bond_type: int = 1
    bond_length: float = 0.0
    parent_angle: float = 0.0
    fragment_angle: float = 0.0


# --------------------------------------------------------------------------- #
# 评估结果
# --------------------------------------------------------------------------- #
_SCORE_KEYS = ("validity", "steric", "planarity", "synth", "total")


@dataclass
class AssessmentResult:
    """结构评估结果。``to_dict`` 必须保持 JSON 可序列化。"""

    status: str = Status.PASS.value
    valid: bool = True
    hard_failures: list[str] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    scores: dict[str, float] = field(default_factory=dict)
    metrics: dict[str, float] = field(default_factory=dict)
    details: dict[str, Any] = field(default_factory=dict)
    relaxed_molblock: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "valid": bool(self.valid),
            "hard_failures": [str(x) for x in self.hard_failures],
            "flags": [str(x) for x in self.flags],
            "scores": {str(k): float(v) for k, v in self.scores.items()},
            "metrics": {str(k): _json_num(v) for k, v in self.metrics.items()},
            "details": _json_safe(self.details),
            "relaxed_molblock": self.relaxed_molblock,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> "AssessmentResult | None":
        if d is None:
            return None
        return cls(
            status=str(d.get("status", Status.PASS.value)),
            valid=bool(d.get("valid", True)),
            hard_failures=[str(x) for x in d.get("hard_failures", [])],
            flags=[str(x) for x in d.get("flags", [])],
            scores={str(k): float(v) for k, v in (d.get("scores") or {}).items()},
            metrics={str(k): float(v) for k, v in (d.get("metrics") or {}).items()},
            details=dict(d.get("details") or {}),
            relaxed_molblock=d.get("relaxed_molblock"),
        )

    @property
    def total_score(self) -> float:
        if "total" in self.scores:
            return float(self.scores["total"])
        vals = [float(self.scores[k]) for k in _SCORE_KEYS if k in self.scores]
        return sum(vals) / len(vals) if vals else 0.0


# --------------------------------------------------------------------------- #
# 产物 / 装配节点
# --------------------------------------------------------------------------- #
@dataclass
class ProductRecord:
    """装配树中的一个节点：可能是 core 种子、臂中间态，或最终产物。"""

    product_id: int | None = None
    run_id: str = ""
    kind: str = Kind.PRODUCT.value
    layer: int = 0
    parent_id: int | None = None
    fragment_id: str | None = None
    seed_fragment_ids: list[str] = field(default_factory=list)
    depth_l: int = 0
    depth_r: int = 0
    smiles: str = ""
    inchi_key: str = ""
    molblock: str = ""
    formula: str = ""
    n_atoms: int = 0
    n_heavy_atoms: int = 0
    exact_mass: float = 0.0
    mw: float = 0.0
    bond_type: int = 1
    site_parent_atom: int | None = None
    site_parent_h: int | None = None
    site_fragment_atom: int | None = None
    site_fragment_h: int | None = None
    side: str = ""
    atom_sources: list[AtomSource] = field(default_factory=list)
    open_sites: list[OpenSite] = field(default_factory=list)
    seed_json: str = ""
    assessment: AssessmentResult | None = None
    status: str = ""
    created_at: str = ""
    updated_at: str = ""

    # -- 便捷属性 ----------------------------------------------------------
    @property
    def is_final(self) -> bool:
        return self.kind == Kind.PRODUCT.value

    @property
    def total_score(self) -> float:
        return self.assessment.total_score if self.assessment else 0.0

    @property
    def n_fragments(self) -> int:
        """产物中来自片段库的单元数量（core 的组成单元也算）。"""
        return len({s.fragment_id for s in self.atom_sources})

    def lineage_ids(self) -> list[int]:
        """本节点直接引用的父节点 id 列表（当前线性链只有 1 个父节点）。"""
        return [] if self.parent_id is None else [self.parent_id]


@dataclass
class InsertStats:
    """批量插入统计。"""

    inserted: int = 0
    duplicates: int = 0

    def __iadd__(self, other: "InsertStats") -> "InsertStats":
        self.inserted += other.inserted
        self.duplicates += other.duplicates
        return self


# --------------------------------------------------------------------------- #
# 序列化辅助
# --------------------------------------------------------------------------- #
def utcnow_str() -> str:
    """ISO-8601 UTC 时间串（秒精度）。"""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _json_num(v: Any) -> Any:
    """numpy 标量 / 非 JSON 数值兜底转换（常见原生类型走快路径）。"""
    t = type(v)
    if t is float or t is str or t is bool or v is None:
        return v
    if t is int:
        return float(v)  # 保持历史语义：数值统一 float
    import numbers

    if isinstance(v, numbers.Real) and not isinstance(v, bool):
        return float(v)
    if isinstance(v, numbers.Integral):
        return int(v)
    return v


def _json_safe(obj: Any) -> Any:
    """递归把 details 转为 JSON 安全结构（原生类型快路径，避免 isinstance 链开销）。"""
    t = type(obj)
    if t is str or t is int or t is float or t is bool or obj is None:
        return obj
    if t is list:
        return [_json_safe(v) for v in obj]
    if t is dict:
        return {
            (k if type(k) is str else str(k)): _json_safe(v) for k, v in obj.items()
        }
    if t is tuple or t is set:
        return [_json_safe(v) for v in obj]
    # 慢路径：numpy 标量 / 其它 Mapping / 自定义对象
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [_json_safe(v) for v in obj]
    num = _json_num(obj)
    if type(num) in (int, float):
        return num
    return str(obj)


# -- AtomSource RLE 压缩 ----------------------------------------------------- #
# 格式: [["Fxxxx", start_frag_atom_idx, count], ...]
# 相邻且 frag_atom_idx 连续增长的同一 fragment_id 合并为一段。
def atom_sources_to_json(sources: Iterable[AtomSource]) -> str:
    src = list(sources)
    runs: list[list[Any]] = []
    for s in src:
        if (
            runs
            and runs[-1][0] == s.fragment_id
            and int(runs[-1][1]) + int(runs[-1][2]) == int(s.frag_atom_idx)
        ):
            runs[-1][2] += 1
        else:
            runs.append([s.fragment_id, int(s.frag_atom_idx), 1])
    return json.dumps(runs, separators=(",", ":"), ensure_ascii=False)


def atom_sources_from_json(text: str | None) -> list[AtomSource]:
    if not text:
        return []
    runs = json.loads(text)
    out: list[AtomSource] = []
    for frag_id, start, count in runs:
        for k in range(int(count)):
            out.append(AtomSource(str(frag_id), int(start) + k))
    return out


def open_sites_to_json(sites: Iterable[OpenSite]) -> str:
    data = [[int(s.atom_idx), int(s.h_idx), str(s.side)] for s in sites]
    return json.dumps(data, separators=(",", ":"))


def open_sites_from_json(text: str | None) -> list[OpenSite]:
    if not text:
        return []
    return [OpenSite(int(a), int(h), str(side)) for a, h, side in json.loads(text)]


# --------------------------------------------------------------------------- #
# 行级序列化：db.py 可用，也可自行实现；字段名与 ProductRecord 保持一致
# --------------------------------------------------------------------------- #
def product_to_row(rec: ProductRecord) -> dict[str, Any]:
    """ProductRecord -> 便于 sqlite3 绑定的 dict（键含 *_json 后缀列名）。"""
    return {
        "product_id": rec.product_id,
        "run_id": rec.run_id,
        "kind": rec.kind,
        "layer": int(rec.layer),
        "parent_id": rec.parent_id,
        "fragment_id": rec.fragment_id,
        "seed_fragment_ids_json": json.dumps(list(rec.seed_fragment_ids), ensure_ascii=False),
        "depth_l": int(rec.depth_l),
        "depth_r": int(rec.depth_r),
        "smiles": rec.smiles,
        "inchi_key": rec.inchi_key,
        "molblock": rec.molblock,
        "formula": rec.formula,
        "n_atoms": int(rec.n_atoms),
        "n_heavy_atoms": int(rec.n_heavy_atoms),
        "exact_mass": float(rec.exact_mass),
        "mw": float(rec.mw),
        "bond_type": int(rec.bond_type),
        "site_parent_atom": rec.site_parent_atom,
        "site_parent_h": rec.site_parent_h,
        "site_fragment_atom": rec.site_fragment_atom,
        "site_fragment_h": rec.site_fragment_h,
        "side": rec.side,
        "atom_sources_json": atom_sources_to_json(rec.atom_sources),
        "open_sites_json": open_sites_to_json(rec.open_sites),
        "seed_json": rec.seed_json,
        "status": rec.status,
        "score_total": float(rec.total_score),
        "assessment_json": (
            json.dumps(rec.assessment.to_dict(), ensure_ascii=False) if rec.assessment else ""
        ),
        "created_at": rec.created_at or utcnow_str(),
        "updated_at": rec.updated_at or rec.created_at or utcnow_str(),
    }


def product_from_row(row: Any) -> ProductRecord:
    """sqlite3.Row / dict -> ProductRecord。"""
    g = row.__getitem__ if not isinstance(row, dict) else row.get

    def val(key: str, default: Any = None) -> Any:
        try:
            v = g(key)
        except (IndexError, KeyError):
            v = None
        return default if v is None else v

    rec = ProductRecord(
        product_id=val("product_id"),
        run_id=val("run_id", ""),
        kind=val("kind", Kind.PRODUCT.value),
        layer=int(val("layer", 0)),
        parent_id=val("parent_id"),
        fragment_id=val("fragment_id"),
        seed_fragment_ids=json.loads(val("seed_fragment_ids_json", "[]") or "[]"),
        depth_l=int(val("depth_l", 0)),
        depth_r=int(val("depth_r", 0)),
        smiles=val("smiles", ""),
        inchi_key=val("inchi_key", ""),
        molblock=val("molblock", ""),
        formula=val("formula", ""),
        n_atoms=int(val("n_atoms", 0)),
        n_heavy_atoms=int(val("n_heavy_atoms", 0)),
        exact_mass=float(val("exact_mass", 0.0)),
        mw=float(val("mw", 0.0)),
        bond_type=int(val("bond_type", 1)),
        site_parent_atom=val("site_parent_atom"),
        site_parent_h=val("site_parent_h"),
        site_fragment_atom=val("site_fragment_atom"),
        site_fragment_h=val("site_fragment_h"),
        side=val("side", ""),
        atom_sources=atom_sources_from_json(val("atom_sources_json", "[]")),
        open_sites=open_sites_from_json(val("open_sites_json", "[]")),
        seed_json=val("seed_json", ""),
        status=val("status", ""),
        created_at=val("created_at", ""),
        updated_at=val("updated_at", ""),
    )
    adj = val("assessment_json", "")
    if adj:
        rec.assessment = AssessmentResult.from_dict(json.loads(adj))
    return rec
