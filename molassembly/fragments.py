"""片段库（owner: Lead）。

片段 = 3D 结构（显式 H）+ 一组可偶联 X–H 位点。支持：

* 从 SMILES / molblock / .mol 目录 / JSON 构建；
* 自动位点识别或显式指定位点；
* 对称性等价位点标记（供组合枚举去重）；
* 稳定 fragment_id（基于 canonical SMILES/InChIKey 的短哈希）与 JSON 持久化；
* 序列化为进程池 worker 可用的轻量 payload。
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
from pathlib import Path
from typing import Iterable, Iterator, Sequence

from rdkit import Chem

from . import chem
from .config import SiteConfig
from .models import FragmentSpec, SiteSpec, utcnow_str

logger = logging.getLogger(__name__)


def _slugify(text: str) -> str:
    slug = re.sub(r"[^a-zA-Z0-9_-]+", "-", (text or "").strip()).strip("-").lower()
    return slug or "frag"


def make_fragment_id(name: str, inchi_key: str, molblock: str = "") -> str:
    """稳定 fragment_id：``<名称slug>-<哈希8位>``。

    哈希优先用完整 InChIKey（拓扑+立体+同位素），否则退回 molblock 哈希。
    """
    key = inchi_key or hashlib.sha1((molblock or name).encode("utf-8")).hexdigest()
    digest = hashlib.sha1(key.encode("utf-8")).hexdigest()[:8]
    return f"{_slugify(name)}-{digest}"


class FragmentLibrary:
    """内存片段库。"""

    def __init__(
        self,
        fragments: Iterable[FragmentSpec] = (),
        *,
        site_config: SiteConfig | None = None,
        seed: int = 0xF00D,
    ) -> None:
        self.site_config = site_config or SiteConfig()
        self.seed = int(seed)
        self._fragments: dict[str, FragmentSpec] = {}
        for frag in fragments:
            self._fragments[frag.fragment_id] = frag

    # ------------------------------------------------------------------ #
    # 基础容器协议
    # ------------------------------------------------------------------ #
    def __len__(self) -> int:
        return len(self._fragments)

    def __contains__(self, fragment_id: object) -> bool:
        return str(fragment_id) in self._fragments

    def __iter__(self) -> Iterator[FragmentSpec]:
        return iter(self._fragments.values())

    def ids(self) -> list[str]:
        return list(self._fragments.keys())

    def get(self, fragment_id: str) -> FragmentSpec:
        try:
            return self._fragments[str(fragment_id)]
        except KeyError as exc:
            raise KeyError(f"片段不存在：{fragment_id!r}，可用片段：{self.ids()}") from exc

    def maybe_get(self, fragment_id: str) -> FragmentSpec | None:
        return self._fragments.get(str(fragment_id))

    @property
    def fragments(self) -> list[FragmentSpec]:
        return list(self._fragments.values())

    # ------------------------------------------------------------------ #
    # 构建
    # ------------------------------------------------------------------ #
    def add(
        self,
        name: str,
        mol: Chem.Mol | str,
        *,
        fragment_id: str | None = None,
        source: str = "",
        explicit_sites: Sequence[tuple[int, int]] | None = None,
        overwrite: bool = False,
        optimize_3d: bool = True,
        extra_props: dict | None = None,
    ) -> FragmentSpec:
        """加入一个片段。

        Parameters
        ----------
        name: 片段显示名（可中文）
        mol:  RDKit 分子或 molblock 字符串；2D/无 H 输入会自动补 H 并 3D 嵌入
        explicit_sites: 显式位点 ``[(atom_idx, h_idx), ...]``（不给则自动识别）
        optimize_3d: 是否在入库前做力场优化（CSV 流水线已用 xTB/力场优化过时传 False）
        extra_props: 追加到 FragmentSpec.props 的元数据（如 3D 优化方法/能量）
        """
        if isinstance(mol, str):
            rd_mol = chem.load_molblock(mol, sanitize=False)
        elif isinstance(mol, Chem.Mol):
            rd_mol = Chem.Mol(mol)
        else:  # pragma: no cover - 类型防御
            raise TypeError(f"mol 必须是 Chem.Mol 或 molblock 字符串，当前 {type(mol)!r}")

        rd_mol = chem.ensure_3d(rd_mol, seed=self._seed_for(name), optimize=bool(optimize_3d))
        try:
            Chem.SanitizeMol(rd_mol)
        except Exception as exc:
            raise ValueError(f"片段 {name!r} sanitize 失败：{exc}") from exc

        props = chem.mol_properties(rd_mol)
        inchi_key = str(props["inchi_key"])
        this_id = fragment_id or make_fragment_id(name, inchi_key, str(props["smiles"]))
        if this_id in self._fragments and not overwrite:
            existing = self._fragments[this_id]
            if existing.inchi_key == inchi_key:
                return existing
            raise ValueError(
                f"fragment_id 冲突：{this_id!r} 已存在（{existing.name}），"
                f"新片段 {name!r} 不同；请指定新的 fragment_id 或 overwrite=True"
            )

        sites = chem.find_coupling_sites(rd_mol, self.site_config, explicit=explicit_sites)
        if not sites:
            logger.warning("片段 %r 没有可用偶联位点（无法参与组合）", name)
        now = utcnow_str()
        frag = FragmentSpec(
            fragment_id=this_id,
            name=name,
            molblock=chem.mol_to_molblock(rd_mol),
            smiles=str(props["smiles"]),
            inchi_key=inchi_key,
            formula=str(props["formula"]),
            n_atoms=int(props["n_atoms"]),
            n_heavy_atoms=int(props["n_heavy_atoms"]),
            sites=sites,
            source=source,
            created_at=now,
            updated_at=now,
            props={
                "n_sites": len(sites),
                "n_site_classes": len(chem.unique_site_classes(sites)),
                "mw": float(props["mw"]),
                **(dict(extra_props) if extra_props else {}),
            },
        )
        self._fragments[this_id] = frag
        return frag

    def add_from_smiles(
        self,
        name: str,
        smiles: str,
        *,
        fragment_id: str | None = None,
        source: str = "smiles",
        explicit_sites: Sequence[tuple[int, int]] | None = None,
        overwrite: bool = False,
    ) -> FragmentSpec:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"无法解析 SMILES：{smiles!r}")
        return self.add(
            name, mol, fragment_id=fragment_id, source=source or f"smiles:{smiles}",
            explicit_sites=explicit_sites, overwrite=overwrite,
        )

    def add_record(self, record: dict) -> FragmentSpec:
        """从 JSON record 恢复片段。"""
        frag = self.add(
            str(record.get("name") or record.get("fragment_id") or "frag"),
            str(record["molblock"]),
            fragment_id=record.get("fragment_id"),
            source=str(record.get("source", "")),
            explicit_sites=record.get("sites"),
            overwrite=True,
        )
        return frag

    def _seed_for(self, name: str) -> int:
        # RDKit ETKDG randomSeed 是 32 位有符号 int，取模避免溢出
        return (self.seed + int(hashlib.sha1(name.encode("utf-8")).hexdigest()[:8], 16)) % (2**31 - 1)

    # ------------------------------------------------------------------ #
    # 批量导入 / 持久化
    # ------------------------------------------------------------------ #
    @classmethod
    def from_directory(
        cls,
        directory: str | Path,
        *,
        pattern: str = "*.mol",
        site_config: SiteConfig | None = None,
        seed: int = 0xF00D,
    ) -> "FragmentLibrary":
        directory = Path(directory)
        if not directory.is_dir():
            raise NotADirectoryError(f"片段目录不存在：{directory}")
        lib = cls(site_config=site_config, seed=seed)
        for path in sorted(directory.glob(pattern)):
            mol = chem.load_mol(path, sanitize=False)
            lib.add(path.stem, mol, source=str(path))
        return lib

    @classmethod
    def from_records(
        cls,
        records: Iterable[dict],
        *,
        site_config: SiteConfig | None = None,
        seed: int = 0xF00D,
    ) -> "FragmentLibrary":
        lib = cls(site_config=site_config, seed=seed)
        for record in records:
            lib.add_record(dict(record))
        return lib

    @classmethod
    def from_json(cls, path: str | Path, **kwargs) -> "FragmentLibrary":
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        if isinstance(data, dict):
            data = data.get("fragments", [])
        return cls.from_records(data, **kwargs)

    def to_records(self) -> list[dict]:
        records = []
        for frag in self:
            records.append(
                {
                    "fragment_id": frag.fragment_id,
                    "name": frag.name,
                    "smiles": frag.smiles,
                    "inchi_key": frag.inchi_key,
                    "formula": frag.formula,
                    "molblock": frag.molblock,
                    "source": frag.source,
                    "sites": [[s.atom_idx, s.h_idx] for s in frag.sites],
                }
            )
        return records

    def save_json(self, path: str | Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump({"fragments": self.to_records()}, fh, ensure_ascii=False, indent=2)

    def to_payload(self) -> dict[str, dict]:
        """进程池 worker 初始化用轻量 payload。"""
        payload: dict[str, dict] = {}
        for frag in self:
            payload[frag.fragment_id] = {
                "name": frag.name,
                "molblock": frag.molblock,
                "sites": [[s.atom_idx, s.h_idx, s.element, s.heavy_degree, s.aromatic, s.symmetry_rank] for s in frag.sites],
            }
        return payload

    @classmethod
    def from_payload(cls, payload: dict[str, dict]) -> "FragmentLibrary":
        lib = cls()
        for fid, data in payload.items():
            sites = [
                SiteSpec(
                    atom_idx=int(a), h_idx=int(h), element=str(e),
                    heavy_degree=int(d), aromatic=bool(ar), symmetry_rank=int(r),
                )
                for a, h, e, d, ar, r in data["sites"]
            ]
            lib._fragments[fid] = FragmentSpec(
                fragment_id=fid,
                name=str(data.get("name", fid)),
                molblock=str(data["molblock"]),
                sites=sites,
            )
        return lib
