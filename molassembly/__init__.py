"""molassembly —— 分子 3D 逐层组合 / 评估 / 可追溯数据库工具包。

原项目 ``Molecule_Splicing_3D`` 只能把两个分子按 X–H 位点做一次 3D 向量对齐拼接；
本包在其基础上实现：

* 领域模型与配置（``models`` / ``config``）
* 3D 拼接核心（``chem``）与片段库（``fragments``）
* 结构合理性评估（``assess``）
* SQLite 轻量数据库 + 去重（``db``）
* 逐层并行组合引擎（``assembly``）
* 片段级可追溯与回放重建（``provenance``）
* 命令行入口（``cli``）
"""

from __future__ import annotations

__version__ = "0.2.0"

from .models import (  # noqa: F401
    AssessmentResult,
    AtomSource,
    FragmentSpec,
    InsertStats,
    JunctionInfo,
    Kind,
    OpenSite,
    ProductRecord,
    SiteRef,
    SiteSpec,
    Status,
)

__all__ = [
    "__version__",
    "AssessmentResult",
    "AtomSource",
    "FragmentSpec",
    "InsertStats",
    "JunctionInfo",
    "Kind",
    "OpenSite",
    "ProductRecord",
    "SiteRef",
    "SiteSpec",
    "Status",
]
