"""片段 3D 构象获取与两阶段优化（力场 + xTB 半经验；owner: Lead）。

CSV 流水线的"获取 3D 信息"步骤：

1. SMILES -> RDKit 分子 -> 补显式 H -> ETKDG 3D 嵌入（确定性随机种子）；
2. 力场预优化（MMFF94，无参数时 UFF），记录力场能量；
3. 可选 xTB 半经验优化（GFN0/1/2，默认 GFN2-xTB）：写 XYZ -> 调外部 ``xtb --opt``
   -> 读回优化后的 XYZ 坐标（原子顺序不变）-> 解析总能量/版本；
4. 输出带 3D 坐标的 molblock 与元数据（method/ff/xtb 能量/版本），供数据库与评估使用。

xTB 是**外部可选依赖**：未安装时 ``method="auto"`` 自动回退到力场优化（状态为 ff），
``require_xtb=True`` 时则视为失败（便于生产环境强制 xTB）。
"""

from __future__ import annotations

import hashlib
import logging
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import chem
from .config import PrepConfig
from .models import utcnow_str

logger = logging.getLogger(__name__)

_TOTAL_ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)", re.IGNORECASE)
_XYZ_ENERGY_RE = re.compile(r"energy:\s*(-?\d+\.\d+)", re.IGNORECASE)
_VERSION_RE = re.compile(r"xtb version\s+([0-9][^\s]*)", re.IGNORECASE)


@dataclass
class PrepResult:
    """一个片段的 3D 获取/优化结果（可 pickle，供进程池使用）。"""

    ok: bool = False
    smiles: str = ""
    inchi_key: str = ""
    molblock: str = ""
    formula: str = ""
    method: str = ""            # xtb | ff | none
    ff: str = ""                # MMFF94 / UFF / ""
    ff_energy: float | None = None   # 力场能量（kcal/mol）
    xtb_energy: float | None = None  # xTB 总能量（Eh）
    xtb_version: str = ""
    error: str = ""
    props: dict[str, Any] = field(default_factory=dict)

    @property
    def energy(self) -> float | None:
        return self.xtb_energy if self.method == "xtb" else self.ff_energy

    def metadata(self) -> dict[str, Any]:
        """写入 FragmentSpec.props["prep"] 的元数据。"""
        meta = {
            "method": self.method,
            "ff": self.ff,
            "ff_energy_kcal": self.ff_energy,
            "xtb_energy_eh": self.xtb_energy,
            "xtb_version": self.xtb_version,
            "generated_at": utcnow_str(),
            "smiles_input": self.smiles,
            "inchi_key": self.inchi_key,
        }
        return {k: v for k, v in meta.items() if v not in (None, "", ())}


# --------------------------------------------------------------------------- #
# xTB 外部程序
# --------------------------------------------------------------------------- #
def _resolve_xtb_bin(xtb_bin: str) -> str:
    """把 xTB 可执行名/相对路径解析成绝对路径（子进程会在临时目录中运行）。"""
    raw = str(xtb_bin)
    candidate = Path(raw).expanduser()
    if candidate.is_absolute():
        return str(candidate)
    if "/" in raw or "\\" in raw:
        return str(candidate.resolve())
    found = shutil.which(raw)
    return found or raw


def xtb_available(xtb_bin: str = "xtb") -> bool:
    """xTB 可执行文件是否可用（PATH 或绝对/相对路径）。"""
    if not xtb_bin:
        return False
    exe = _resolve_xtb_bin(xtb_bin)
    candidate = Path(exe)
    return candidate.is_file() and bool(candidate.stat().st_mode & 0o111)


def xtb_version(xtb_bin: str = "xtb") -> str:
    """读取 xTB 版本（不可用时返回空串）。"""
    if not xtb_available(xtb_bin):
        return ""
    try:
        proc = subprocess.run(
            [_resolve_xtb_bin(xtb_bin), "--version"], capture_output=True, text=True, timeout=30
        )
        match = _VERSION_RE.search(proc.stdout + "\n" + proc.stderr)
        return match.group(1) if match else ""
    except Exception:  # pragma: no cover - 外部程序异常
        return ""


def _mol_to_xyz(mol: Chem.Mol) -> str:
    """把带显式 H/3D 坐标的分子写成 XYZ 文本（原子顺序不变）。"""
    conf = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), "molassembly fragment"]
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        lines.append(
            f"{atom.GetSymbol():2s} {pos.x: .8f} {pos.y: .8f} {pos.z: .8f}"
        )
    return "\n".join(lines) + "\n"


def _parse_xyz(text: str) -> tuple[list[str], np.ndarray]:
    """解析 XYZ 文本，返回 (元素符号列表, 坐标数组)。"""
    lines = [line for line in text.splitlines() if line.strip()]
    if len(lines) < 2:
        raise ValueError("XYZ 文件为空")
    n_atoms = int(lines[0].split()[0])
    if len(lines) < n_atoms + 2:
        raise ValueError(f"XYZ 原子数不足：声明 {n_atoms}，实际 {len(lines) - 2}")
    symbols: list[str] = []
    coords: list[list[float]] = []
    for line in lines[2 : 2 + n_atoms]:
        fields = line.split()
        symbols.append(fields[0])
        coords.append([float(fields[1]), float(fields[2]), float(fields[3])])
    return symbols, np.asarray(coords, dtype=np.float64)


def optimize_with_xtb(
    mol: Chem.Mol,
    config: PrepConfig,
) -> tuple[Chem.Mol | None, float | None, str, str]:
    """调用外部 xTB 做半经验几何优化。

    Returns
    -------
    (优化后的分子, xTB 总能量 Eh, xTB 版本, 错误信息)
    失败时分子为 ``None``。
    """
    if not xtb_available(config.xtb_bin):
        return None, None, "", f"xTB 不可用：{config.xtb_bin!r}（未找到可执行文件）"
    version = xtb_version(config.xtb_bin)
    mol_with_h = Chem.Mol(mol)
    charge = int(sum(atom.GetFormalCharge() for atom in mol_with_h.GetAtoms()))
    uhf = int(sum(atom.GetNumRadicalElectrons() for atom in mol_with_h.GetAtoms()))
    xyz = _mol_to_xyz(mol_with_h)
    with tempfile.TemporaryDirectory(prefix="molassembly-xtb-") as tmp:
        workdir = Path(tmp)
        input_path = workdir / "input.xyz"
        input_path.write_text(xyz, encoding="utf-8")
        gfn = str(config.xtb_gfn).strip().lower()
        cmd = [_resolve_xtb_bin(config.xtb_bin), "--opt"]
        if gfn in {"ff", "gfnff", "gfn-ff", "gnff"}:
            # xTB 的 GFN-FF 不是 --gfn 0，而是独立的 --gfnff 开关
            cmd.append("--gfnff")
        else:
            cmd.extend(["--gfn", str(config.xtb_gfn)])
        cmd.extend(["--chrg", str(charge)])
        if uhf > 0:
            cmd.extend(["--uhf", str(uhf)])
        cmd.extend(str(arg) for arg in config.xtb_extra_args)
        cmd.append(str(input_path))
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(workdir),
                capture_output=True,
                text=True,
                timeout=float(config.xtb_timeout_sec),
            )
        except subprocess.TimeoutExpired:
            return None, None, version, f"xTB 优化超时（>{config.xtb_timeout_sec}s）"
        except Exception as exc:  # pragma: no cover - 外部程序异常
            return None, None, version, f"xTB 调用失败：{type(exc).__name__}: {exc}"
        output_path = workdir / "xtbopt.xyz"
        if not output_path.is_file():
            tail = (proc.stdout or "")[-600:] + "\n" + (proc.stderr or "")[-600:]
            return None, None, version, f"xTB 未生成 xtbopt.xyz（exit={proc.returncode}）：{tail.strip()}"
        try:
            symbols, coords = _parse_xyz(output_path.read_text(encoding="utf-8"))
        except Exception as exc:
            return None, None, version, f"xTB 输出解析失败：{exc}"
        expected = [atom.GetSymbol() for atom in mol_with_h.GetAtoms()]
        if symbols != expected or coords.shape[0] != len(expected):
            return None, None, version, "xTB 输出原子顺序/数量与输入不一致，拒绝采用"
        out_mol = Chem.Mol(mol)
        conf = out_mol.GetConformer()
        for idx, (x, y, z) in enumerate(coords):
            from rdkit.Geometry import Point3D

            conf.SetAtomPosition(idx, Point3D(float(x), float(y), float(z)))
        energy: float | None = None
        match = _TOTAL_ENERGY_RE.search((proc.stdout or "") + "\n" + (proc.stderr or ""))
        if match:
            energy = float(match.group(1))
        else:
            comment = output_path.read_text(encoding="utf-8").splitlines()[1] if output_path.exists() else ""
            match = _XYZ_ENERGY_RE.search(comment)
            if match:
                energy = float(match.group(1))
        return out_mol, energy, version, ""


# --------------------------------------------------------------------------- #
# 力场优化
# --------------------------------------------------------------------------- #
def optimize_with_ff(
    mol: Chem.Mol,
    config: PrepConfig,
) -> tuple[bool, str, float | None, str]:
    """力场几何优化（MMFF94 -> UFF 兜底），返回 (成功, 力场名, 能量 kcal/mol, 错误)。"""
    ff_name = ""
    try:
        if str(config.ff).upper() == "MMFF" and AllChem.MMFFHasAllMoleculeParams(mol):
            props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
            force_field = AllChem.MMFFGetMoleculeForceField(mol, props)
            ff_name = "MMFF94"
        else:
            force_field = AllChem.UFFGetMoleculeForceField(mol)
            ff_name = "UFF"
        if force_field is None:
            return False, "", None, "力场参数不可用"
        force_field.Minimize(maxIts=int(config.ff_max_iters))
        energy = float(force_field.CalcEnergy())
        return True, ff_name, energy, ""
    except Exception as exc:  # noqa: BLE001 - 单片段失败不应中断批处理
        return False, ff_name, None, f"{type(exc).__name__}: {exc}"


# --------------------------------------------------------------------------- #
# 主入口
# --------------------------------------------------------------------------- #
def _seed_for_smiles(smiles: str, base_seed: int) -> int:
    digest = int(hashlib.sha1(smiles.encode("utf-8")).hexdigest()[:8], 16)
    return (int(base_seed) + digest) % (2 ** 31 - 1)


def prepare_from_smiles(
    smiles: str,
    config: PrepConfig | None = None,
    *,
    seed: int | None = None,
) -> PrepResult:
    """SMILES -> 3D（显式 H）+ 力场/xTB 优化，返回可入库结果。"""
    cfg = config or PrepConfig()
    result = PrepResult(smiles=str(smiles).strip())
    try:
        mol = Chem.MolFromSmiles(str(smiles).strip())
        if mol is None:
            raise ValueError(f"SMILES 解析失败：{smiles!r}")
        canonical = Chem.MolToSmiles(mol)
        result.smiles = canonical
        embed_seed = int(seed) if seed is not None else _seed_for_smiles(canonical, cfg.seed)
        mol = chem.ensure_3d(Chem.Mol(mol), seed=embed_seed, optimize=False)

        method = str(cfg.method or "auto").lower()
        if method not in ("auto", "ff", "xtb", "none"):
            raise ValueError(f"未知优化方法：{cfg.method!r}（可选 auto/ff/xtb/none）")

        ff_done = False
        if method != "none":
            ff_ok, ff_name, ff_energy, ff_error = optimize_with_ff(mol, cfg)
            if not ff_ok:
                if method == "ff" and cfg.require_xtb:
                    raise ValueError(f"力场优化失败：{ff_error}")
                logger.warning("片段 %r 力场优化失败（继续）：%s", smiles, ff_error)
            else:
                ff_done = True
                result.ff = ff_name
                result.ff_energy = ff_energy
            result.method = "ff"

        want_xtb = method in ("auto", "xtb")
        if want_xtb:
            if xtb_available(cfg.xtb_bin):
                xtb_mol, xtb_energy, version, xtb_error = optimize_with_xtb(mol, cfg)
                if xtb_mol is not None:
                    mol = xtb_mol
                    result.method = "xtb"
                    result.xtb_energy = xtb_energy
                    result.xtb_version = version
                elif cfg.require_xtb:
                    raise ValueError(f"xTB 优化失败：{xtb_error}")
                else:
                    logger.warning("片段 %r xTB 优化失败，回退力场结果：%s", smiles, xtb_error)
                    result.props["xtb_fallback"] = xtb_error
            elif cfg.require_xtb:
                raise ValueError(f"xTB 不可用：{cfg.xtb_bin!r}（require_xtb=True）")
            else:
                logger.info("片段 %r 未检测到 xTB，使用力场优化结果", smiles)
                result.props["xtb_fallback"] = "xTB 不可用，使用力场优化"
        if method == "none":
            result.method = "none"
        if not ff_done and result.method == "none":
            pass  # 仅 3D 嵌入，不做优化

        props = chem.mol_properties(mol)
        result.ok = True
        result.inchi_key = str(props["inchi_key"])
        result.formula = str(props["formula"])
        result.molblock = chem.mol_to_molblock(mol)
        result.props.update(
            {
                "prep": result.metadata(),
                "source_smiles": canonical,
            }
        )
        return result
    except Exception as exc:  # noqa: BLE001 - 返回结构化失败
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        return result


# --------------------------------------------------------------------------- #
# 批量 / 并行
# --------------------------------------------------------------------------- #
def _prepare_job(payload: tuple[str, PrepConfig, int | None]) -> PrepResult:
    smiles, config, seed = payload
    return prepare_from_smiles(smiles, config, seed=seed)


def prepare_many(
    smiles_list: Sequence[str],
    config: PrepConfig | None = None,
    *,
    progress: Callable[[int, int, PrepResult], None] | None = None,
) -> list[PrepResult]:
    """批量获取 3D 信息；``config.n_workers>1`` 时用进程池并行。"""
    cfg = config or PrepConfig()
    items = [(str(s), cfg, None) for s in smiles_list]
    workers = int(cfg.n_workers or 0)
    if workers <= 0:
        workers = max(1, min(4, (__import__("os").cpu_count() or 1)))
    results: list[PrepResult] = []
    if workers <= 1 or len(items) <= 1:
        for index, payload in enumerate(items, 1):
            result = _prepare_job(payload)
            results.append(result)
            if progress is not None:
                progress(index, len(items), result)
        return results
    try:
        import multiprocessing as mp

        ctx = None
        try:
            ctx = mp.get_context("fork")
        except (ValueError, RuntimeError):  # pragma: no cover
            ctx = None
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as pool:
            for index, result in enumerate(pool.map(_prepare_job, items), 1):
                results.append(result)
                if progress is not None:
                    progress(index, len(items), result)
    except Exception as exc:  # pragma: no cover - 进程池不可用时回退串行
        logger.warning("进程池优化失败，回退串行：%s", exc)
        results = []
        for index, payload in enumerate(items, 1):
            result = _prepare_job(payload)
            results.append(result)
            if progress is not None:
                progress(index, len(items), result)
    return results
