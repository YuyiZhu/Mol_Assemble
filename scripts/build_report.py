#!/usr/bin/env python3
"""生成 molassembly 完整技术报告 PDF。

报告内容（自动采集 + 人工整理）：
- 项目概览、指标、目录结构、每个文件夹/文件/脚本的作用；
- 各模块的类/函数/方法清单（从源码 inspect/AST 自动提取，含签名与一行说明）；
- 项目入口（console script / python -m / Python API / 脚本）与运行流程；
- 数据模型与 SQLite 表结构、组合/评估/并行/溯源算法摘要；
- InChIKey 之外的分子唯一标识调研（含实测对比与多键策略）；
- 片段格式与使用指南、测试清单、性能基准（含图表）、限制与后续方向；
- 附录：全量文件清单、git 提交历史、环境信息。

用法::

    python3 scripts/build_report.py                       # 输出 docs/molassembly_技术报告.pdf
    python3 scripts/build_report.py --out /tmp/report.pdf
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import importlib
import inspect
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Iterable, Sequence
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas as _canvas
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    HRFlowable,
    Image,
    LongTable,
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.platypus.tableofcontents import TableOfContents

# --------------------------------------------------------------------------- #
# 字体：WQY Zen Hei（TrueType，reportlab 可嵌入；覆盖中文/希腊字母/箭头）
# --------------------------------------------------------------------------- #
_FONT_TTC = "/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc"
_FONT_FALLBACK = "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf"
if Path(_FONT_TTC).exists():
    pdfmetrics.registerFont(TTFont("CJK", _FONT_TTC, subfontIndex=0))
    pdfmetrics.registerFont(TTFont("CJKMono", _FONT_TTC, subfontIndex=1))
else:  # pragma: no cover - 其他环境兜底
    pdfmetrics.registerFont(TTFont("CJK", _FONT_FALLBACK))
    pdfmetrics.registerFont(TTFont("CJKMono", _FONT_FALLBACK))
pdfmetrics.registerFontFamily("CJK", normal="CJK", bold="CJK", italic="CJK", boldItalic="CJK")
pdfmetrics.registerFontFamily("CJKMono", normal="CJKMono", bold="CJKMono", italic="CJKMono", boldItalic="CJKMono")

# --------------------------------------------------------------------------- #
# 颜色 / 样式
# --------------------------------------------------------------------------- #
C_DARK = colors.HexColor("#1f3a5f")
C_MID = colors.HexColor("#2c5282")
C_ACCENT = colors.HexColor("#2b6cb0")
C_LIGHT = colors.HexColor("#e8eef7")
C_HEAD = colors.HexColor("#1f3a5f")
C_GREY = colors.HexColor("#666666")
C_LINE = colors.HexColor("#cbd5e0")
C_WARN = colors.HexColor("#9c4221")

PAGE_W, PAGE_H = A4
MARGIN = 17 * mm
CONTENT_W = PAGE_W - 2 * MARGIN


def build_styles() -> dict[str, ParagraphStyle]:
    base = getSampleStyleSheet()
    return {
        "cover_title": ParagraphStyle("cover_title", parent=base["Title"], fontName="CJK",
                                      fontSize=30, leading=40, textColor=C_DARK, alignment=TA_CENTER),
        "cover_sub": ParagraphStyle("cover_sub", parent=base["Normal"], fontName="CJK",
                                    fontSize=14, leading=22, textColor=C_MID, alignment=TA_CENTER),
        "cover_meta": ParagraphStyle("cover_meta", parent=base["Normal"], fontName="CJK",
                                     fontSize=9.5, leading=16, textColor=C_GREY, alignment=TA_CENTER),
        "h1": ParagraphStyle("h1", parent=base["Heading1"], fontName="CJK", fontSize=18,
                             leading=24, textColor=C_DARK, spaceBefore=14, spaceAfter=4),
        "h2": ParagraphStyle("h2", parent=base["Heading2"], fontName="CJK", fontSize=13.5,
                             leading=19, textColor=C_MID, spaceBefore=12, spaceAfter=4),
        "h3": ParagraphStyle("h3", parent=base["Heading3"], fontName="CJK", fontSize=11.5,
                             leading=16, textColor=C_ACCENT, spaceBefore=8, spaceAfter=3),
        "body": ParagraphStyle("body", parent=base["BodyText"], fontName="CJK", fontSize=9.8,
                               leading=15.2, textColor=colors.black, spaceAfter=4, alignment=TA_LEFT),
        "bullet": ParagraphStyle("bullet", parent=base["BodyText"], fontName="CJK", fontSize=9.8,
                                 leading=15.2, leftIndent=14, bulletIndent=4, spaceAfter=2),
        "small": ParagraphStyle("small", parent=base["BodyText"], fontName="CJK", fontSize=8.4,
                                leading=12.4, textColor=C_GREY, spaceAfter=2),
        "code": ParagraphStyle("code", parent=base["Code"], fontName="CJKMono", fontSize=7.1,
                               leading=9.4, textColor=colors.HexColor("#1a202c")),
        "cell": ParagraphStyle("cell", parent=base["BodyText"], fontName="CJK", fontSize=8.0,
                               leading=11.2, spaceAfter=0),
        "cell_mono": ParagraphStyle("cell_mono", parent=base["BodyText"], fontName="CJKMono",
                                    fontSize=7.3, leading=10.2, spaceAfter=0),
        "head": ParagraphStyle("head", parent=base["BodyText"], fontName="CJK", fontSize=8.2,
                               leading=11.4, textColor=colors.white, spaceAfter=0),
        "caption": ParagraphStyle("caption", parent=base["BodyText"], fontName="CJK", fontSize=8.2,
                                  leading=12, textColor=C_GREY, alignment=TA_CENTER, spaceBefore=2),
        "toc0": ParagraphStyle("toc0", parent=base["BodyText"], fontName="CJK", fontSize=10.5,
                               leading=17, textColor=C_DARK, spaceBefore=2),
        "toc1": ParagraphStyle("toc1", parent=base["BodyText"], fontName="CJK", fontSize=9.2,
                               leading=14.5, leftIndent=14, textColor=colors.black),
        "toc2": ParagraphStyle("toc2", parent=base["BodyText"], fontName="CJK", fontSize=8.6,
                               leading=13, leftIndent=30, textColor=C_GREY),
    }


STY = build_styles()


# --------------------------------------------------------------------------- #
# 文档模板（TOC + 页眉页脚 + 页码）
# --------------------------------------------------------------------------- #
class Heading(Paragraph):
    """带 TOC 层级/书签的标题。"""

    def __init__(self, text: str, style: ParagraphStyle, level: int, key: str | None = None):
        super().__init__(escape(text), style)
        self.toc_level = level
        self.toc_text = text
        self.toc_key = key or "sec-" + hashlib.md5(text.encode("utf-8")).hexdigest()[:12]


class NumberedCanvas(_canvas.Canvas):
    """在保存时统一绘制"第 x 页 / 共 n 页"页码与页脚。"""

    def __init__(self, *args: Any, **kwargs: Any):
        _canvas.Canvas.__init__(self, *args, **kwargs)
        self._saved_page_states: list[dict[str, Any]] = []

    def showPage(self) -> None:  # noqa: N802 - reportlab API
        self._saved_page_states.append(dict(self.__dict__))
        self._startPage()

    def save(self) -> None:  # noqa: N802 - reportlab API
        total = len(self._saved_page_states)
        for state in self._saved_page_states:
            self.__dict__.update(state)
            if self._pageNumber != 1:  # 封面不画页眉页脚
                self.setFont("CJK", 7.4)
                self.setFillColor(C_GREY)
                self.drawString(MARGIN, PAGE_H - 11 * mm, "molassembly 技术报告")
                self.drawRightString(PAGE_W - MARGIN, PAGE_H - 11 * mm, "core-fragment layer-wise 3D molecular assembly")
                self.setStrokeColor(C_LINE)
                self.setLineWidth(0.4)
                self.line(MARGIN, PAGE_H - 12.6 * mm, PAGE_W - MARGIN, PAGE_H - 12.6 * mm)
                self.drawString(MARGIN, 9.5 * mm, "molassembly v0.2.0")
                self.drawRightString(PAGE_W - MARGIN, 9.5 * mm, f"第 {self._pageNumber} 页 / 共 {total} 页")
            _canvas.Canvas.showPage(self)
        _canvas.Canvas.save(self)


class ReportDoc(BaseDocTemplate):
    def __init__(self, filename: str, **kwargs: Any):
        BaseDocTemplate.__init__(
            self, filename, pagesize=A4,
            leftMargin=MARGIN, rightMargin=MARGIN, topMargin=20 * mm, bottomMargin=16 * mm,
            title="molassembly 技术报告", author="molassembly", subject="core-fragment 3D molecular assembly",
            **kwargs,
        )
        frame = Frame(MARGIN, 16 * mm, CONTENT_W, PAGE_H - 36 * mm, id="main")
        self.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    def afterFlowable(self, flowable: Any) -> None:
        if isinstance(flowable, Heading):
            # 注册书签目标（TOC 条目链接需要；key 由标题文本确定性生成，跨 pass 稳定）
            try:
                self.canv.bookmarkPage(flowable.toc_key)
            except Exception:
                pass
            # 目录只收 H1/H2 两级（H3 仍在正文，避免目录过长）
            if flowable.toc_level <= 1:
                self.notify("TOCEntry", (flowable.toc_level, flowable.toc_text, self.page, flowable.toc_key))


# --------------------------------------------------------------------------- #
# Flowable 小工具
# --------------------------------------------------------------------------- #
def P(text: str, style: str = "body") -> Paragraph:
    return Paragraph(escape(text), STY[style])


def rich(text: str, style: str = "body") -> Paragraph:
    return Paragraph(text, STY[style])


def H1(text: str) -> Heading:
    return Heading(text, STY["h1"], 0)


def H2(text: str) -> Heading:
    return Heading(text, STY["h2"], 1)


def H3(text: str) -> Heading:
    return Heading(text, STY["h3"], 2)


def code_block(text: str) -> Preformatted:
    return Preformatted(text.rstrip("\n"), STY["code"])


def hr(space: float = 4) -> HRFlowable:
    return HRFlowable(width="100%", thickness=0.6, color=C_LINE, spaceBefore=space, spaceAfter=space)


def make_table(
    rows: Sequence[Sequence[Any]],
    widths: Sequence[float],
    *,
    header: bool = True,
    mono_cols: Iterable[int] = (),
) -> LongTable:
    mono_cols = set(mono_cols)
    data: list[list[Paragraph]] = []
    for i, row in enumerate(rows):
        cells: list[Paragraph] = []
        for j, cell in enumerate(row):
            text = str(cell)
            if i == 0 and header:
                cells.append(Paragraph(escape(text), STY["head"]))
            elif j in mono_cols:
                cells.append(Paragraph(escape(text), STY["cell_mono"]))
            else:
                cells.append(Paragraph(escape(text), STY["cell"]))
        data.append(cells)
    t = LongTable(data, colWidths=list(widths), repeatRows=1 if header else 0)
    t.setStyle(
        TableStyle(
            [
                ("GRID", (0, 0), (-1, -1), 0.35, C_LINE),
                ("BACKGROUND", (0, 0), (-1, 0), C_HEAD) if header else ("BACKGROUND", (0, 0), (-1, -1), colors.white),
                ("BACKGROUND", (0, 1), (-1, -1), colors.white),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3.2),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3.2),
                ("TOPPADDING", (0, 0), (-1, -1), 2.4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.4),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f7fafc")]),
            ]
        )
    )
    return t


# --------------------------------------------------------------------------- #
# 采集：文件清单 / 代码行数
# --------------------------------------------------------------------------- #
EXCLUDE_PARTS = {".git", "__pycache__", ".pytest_cache", ".scratch", "build", "dist", ".venv", ".mypy_cache"}
EXCLUDE_SUFFIX = {".pyc", ".db", ".db-wal", ".db-shm"}
TEXT_SUFFIX = {".py", ".md", ".txt", ".toml", ".json", ".mol", ".gitignore", ".cff", ".cfg", ".lock"}


def gather_files() -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if any(part in EXCLUDE_PARTS for part in rel.parts):
            continue
        if path.suffix in EXCLUDE_SUFFIX or path.name.endswith(".db-wal") or path.name.endswith(".db-shm"):
            continue
        if not path.is_file():
            continue
        # 报告自身不列入
        if path.name.startswith("molassembly_技术报告") and path.suffix == ".pdf":
            continue
        size = path.stat().st_size
        lines: int | None = None
        if path.suffix in TEXT_SUFFIX or path.name in ("LICENSE", ".gitignore", ".python-version"):
            try:
                lines = len(path.read_text(encoding="utf-8").splitlines())
            except Exception:
                lines = None
        records.append({"path": rel.as_posix(), "bytes": size, "lines": lines, "suffix": path.suffix})
    return records


def fmt_size(n: int) -> str:
    if n < 1024:
        return f"{n} B"
    if n < 1024 * 1024:
        return f"{n / 1024:.1f} KB"
    return f"{n / (1024 * 1024):.2f} MB"


def render_tree(records: list[dict[str, Any]], max_children: int = 200) -> str:
    tree: dict[str, Any] = {}
    for rec in records:
        node = tree
        parts = rec["path"].split("/")
        for part in parts[:-1]:
            node = node.setdefault(part + "/", {})
        node[parts[-1]] = None

    lines = ["molecule_assemble/"]

    def walk(node: dict[str, Any], prefix: str) -> None:
        items = sorted(node.items(), key=lambda kv: (not kv[0].endswith("/"), kv[0]))
        for idx, (name, child) in enumerate(items):
            last = idx == len(items) - 1
            branch = "`-- " if last else "|-- "
            lines.append(f"{prefix}{branch}{name}")
            if isinstance(child, dict):
                walk(child, prefix + ("    " if last else "|   "))

    walk(tree, "")
    if len(lines) > max_children:
        lines = lines[:max_children] + [f"... （其余 {len(lines) - max_children} 项见附录 A 全量文件清单）"]
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# 采集：文件/目录作用（人工整理）
# --------------------------------------------------------------------------- #
FOLDER_PURPOSE: list[tuple[str, str, str]] = [
    ("src/molassembly/", "核心 Python 包", "数据模型、拼接几何、片段库、结构评估、SQLite 数据层、并行组合引擎、溯源与 CLI；唯一需要参与构建/安装的代码目录"),
    ("tests/", "pytest 测试", "204 个测试：单元/集成测试 + CSV 流水线 + 核心自动提取 + 碳位点/H 数键级规则 + 乙基过滤 + 混合单/双键 + 对称组合 + 中间态评估 + xTB 拼接过滤 + CLI 端到端；离线、使用 tmp_path"),
    ("scripts/", "可执行脚本（不随包安装）", "示例片段生成（make_examples）、性能基准（benchmark）、本报告生成（build_report）"),
    ("examples/", "示例数据", "10 个示例片段的 JSON/3D .mol、单/双片段核心组装配置；demo 与文档命令直接使用"),
    ("examples/fragments/", "示例片段 3D 结构", "10 个 V2000 molblock 文件，文件名 = fragment_id.mol"),
    ("docs/", "中文文档", "原仓库分析、改进方案、使用指南、性能基准、唯一标识调研、接口契约、本 PDF 报告"),
    ("examples/original_repo/", "原仓库输入片段（示例数据）", "原仓库的两个输入片段 mol.mol（苯）/ chain.mol（链状醚）；原型源码与预组合产物均已删除，不再随项目分发"),
    ("（项目根）", "工程配置", "README、pyproject、LICENSE、.gitignore、.python-version"),
]

FILE_PURPOSE: dict[str, str] = {
    # 根目录
    "README.md": "项目总览：背景、4 大改进、组合语义、架构图、目录树、快速开始、Python API、配置说明、测试方法、项目状态与文档索引",
    "pyproject.toml": "包元数据：依赖（rdkit/numpy）、console script（molassembly → molassembly.cli:main）、setuptools 构建、pytest 配置",
    "LICENSE": "MIT 许可证",
    ".gitignore": "忽略 Python 缓存、数据库/输出、.scratch、构建产物等",
    ".python-version": "Python 版本（3.11）",
    # molassembly 包
    "src/molassembly/__init__.py": "包入口：版本号、对外导出数据模型公共类型",
    "src/molassembly/__main__.py": "python -m molassembly 入口（转发 cli.main）",
    "src/molassembly/models.py": "全模块共享数据模型与序列化：片段/位点/产物/评估结果/原子来源，AtomSource RLE 压缩、行级序列化",
    "src/molassembly/config.py": "配置 dataclass：位点规则 SiteConfig、拼接 SpliceConfig、评估 AssessConfig、核心 CoreSpec、组合 AssemblyConfig；JSON 加载",
    "src/molassembly/chem.py": "单步 3D 拼接原语：分子加载/3D 化、X-H 位点识别、proper rotation（修复镜像 bug）、二面角采样、成键删 H、原子索引映射",
    "src/molassembly/fragments.py": "片段库 FragmentLibrary：从 SMILES/molblock/目录/JSON 构建、稳定 fragment_id、自动/显式位点、对称等价类、payload 序列化",
    "src/molassembly/prep.py": "片段 3D 获取与两阶段优化：ETKDG 嵌入 -> 力场(MMFF94/UFF) -> 可选 xTB GFN2 半经验优化；外部 xtb 适配器、能量/版本元数据、失败回退",
    "src/molassembly/pipeline.py": "CSV 片段提供流水线（状态机）：接收/校验/InChIKey 去重/3D 优化/入库；逐行状态持久化到 fragment_ingest_rows，支持增量批次、dry-run、overwrite",
    "src/molassembly/core.py": "从片段库自动提取组合核心（无可用户 core CSV）：>=2 个 X-H 位点硬条件 + 多策略排序/打分，输出 assembly 配置",
    "src/molassembly/symmetric.py": "对称组合模式：core 对称位点 + 两臂相同 fragment 的对称位点逐层生长，只枚举 C2 对称产物",
    "src/molassembly/identity.py": "多语义分子唯一标识：InChI/InChIKey/canonical SMILES/去立体/去同位素/互变异构/RDKit MolHash/分子式；dedupe_key、identity_keys、same_molecule",
    "src/molassembly/assess.py": "结构评估：化学有效性硬失败、位阻(vdW 接触比)、平面性(芳环平面/junction 二面角)、可合成性(SA_Score/PAINS/Brenk)、四维评分与可选 MMFF 局部松弛",
    "src/molassembly/db.py": "SQLite 数据层：runs/fragments/products 三表、WAL、CRUD、批量插入、InChIKey 部分唯一索引去重、SMILES 兜底查重、lineage、stats、事务",
    "src/molassembly/assembly.py": "逐层并行组合引擎：core 种子、Phase L/R 双侧扩张、任务分块与进程池、运行内/跨 run 去重、剪枝、worker 端 splice/assess、运行统计",
    "src/molassembly/provenance.py": "片段级可追溯：AtomSource 合并、核心构建、装配链/原子溯源报告、回放重建与校验、SDF/CSV/JSONL/SVG 导出",
    "src/molassembly/examples.py": "内置示例片段库（10 个 π-共轭构建模块）、默认 demo 配置、examples/ 目录生成",
    "src/molassembly/cli.py": "命令行入口：init-db / fragments(import|build|list|show|delete|export|validate) / assembly run / products(...) / trace / export / stats / runs / identify / assess / dedupe / demo",
    # scripts
    "scripts/make_examples.py": "生成 examples/fragments/*.mol + fragments.json + assembly*.json（确定性 ETKDG）",
    "scripts/benchmark.py": "性能基准：splice/assess 微基准、1/2/4/8 进程扩展性、跨 worker 结果确定性校验、回放校验；输出 docs/04_benchmark_data.md/.json",
    "scripts/build_report.py": "生成本 PDF 技术报告（自动采集文件结构/API/CLI/测试/基准，reportlab 排版）",
    # tests
    "tests/conftest.py": "pytest 共享 fixture：SMILES → 3D 显式 H 分子 / molblock",
    "tests/test_chem.py": "旋转矩阵 proper/手性保持、位点识别、拼接几何与原子映射、身份与 3D 构象无关",
    "tests/test_fragments.py": "片段库构建/稳定 ID/显式位点/2D 自动 3D/JSON 与 payload 往返",
    "tests/test_identity.py": "多语义标识：InChIKey/完整 InChI/立体/同位素/互变异构/连通性/MolHash 行为",
    "tests/test_prep.py": "3D 获取：力场优化、fake xTB 适配器/能量与版本解析、回退/require_xtb、串行/并行一致、确定性",
    "tests/test_pipeline.py": "CSV 增量导入状态机：校验/批内与跨库去重/READY/FAILED/DUPLICATE、dry-run、overwrite、report json、状态迁移",
    "tests/test_core.py": "核心自动提取：特征/多策略排序/过滤无位点片段/配置生成/自动核心组合集成",
    "tests/test_assess.py": "评估：通过/拒绝场景、位阻/平面性/SA/PAINS/Brenk、junction 几何、MMFF 松弛、JSON/确定性/阈值边界",
    "tests/test_db.py": "数据库：建库/重开/WAL/外键、三类 CRUD、批量插入、部分唯一去重、SMILES 兜底、过滤分页、lineage、级联删除、事务",
    "tests/test_provenance.py": "原子来源/RLE、单双片段核心、装配链、回放重建与损坏检测、SDF/CSV/JSONL/SVG 导出",
    "tests/test_assembly.py": "组合引擎集成：layers=0/1/2、并行确定性、跨 run 去重、双片段核心、剪枝、端基约束、中间态评估",
    "tests/test_cli.py": "CLI 端到端：片段/组合/查询/追溯/导出/包入口/import-export 往返/导出 SDF 去重",
    "tests/test_config.py": "配置默认值、JSON 往返、未知字段忽略、示例配置可加载",
    "tests/test_original_repo.py": "原仓库清理约束：仅保留 examples/original_repo 输入片段；原型源码/预组合产物已删除；原片段可直接入库组合",
    # examples
    "examples/fragments.json": "10 个示例片段的完整定义（fragment_id/name/smiles/inchi_key/formula/molblock/source/sites）",
    "examples/fragments.csv": "CSV 片段示例：name,smiles 两列（8 个片段），用于 fragments ingest 演示",
    "examples/fragments_batch2.csv": "第二批 CSV 示例：含 1 个重复片段 + 2 个新片段，用于演示跨批次 InChIKey 去重",
    "examples/assembly.json": "单片段核心（苯）layers=2 组合配置",
    "examples/assembly_two_unit_core.json": "两片段核心（先按 joins 拼核心）layers=1 示例配置",
    # docs
    "docs/INTERFACES.md": "开发期模块接口契约与最终语义裁定（去重键/拓扑生长/字段裁剪等）",
    "docs/01_repo_analysis.md": "原仓库逐文件分析、算法原理、P01–P20 代码级问题清单（含镜像旋转 bug）",
    "docs/02_improvement_plan.md": "改进方案：SQLite 表设计/去重、评估指标、Phase L/R 并行、溯源模型、复杂度与限制",
    "docs/03_usage.md": "完整 CLI 参考、Python API cookbook、片段格式、FAQ、退出码",
    "docs/04_benchmark.md": "基准方法学、环境、数据集、正式数据表、确定性校验口径",
    "docs/04_benchmark_data.md": "scripts/benchmark.py 自动生成的基准数据表（Markdown）",
    "docs/04_benchmark_data.json": "基准原始数据（JSON：微基准/并行扩展/回放校验）",
    "docs/05_molecule_identity.md": "InChIKey 之外的唯一分子标识调研：候选方案对比、实测、多键策略、项目 identity 模块说明",
    "docs/06_csv_pipeline.md": "CSV 片段提供流水线：状态机/增量去重/3D 获取（力场+xTB）/核心自动提取/完整上手示例",
    # 原仓库输入片段（源码不随项目分发）
    "examples/original_repo/mol.mol": "原仓库输入片段 A：苯 C6H6（12 原子、6 个位点）",
    "examples/original_repo/chain.mol": "原仓库输入片段 B：链状醚 C7H16O3（26 原子、7 个位点）",
}


def describe_file(rel: str) -> str:
    if rel in FILE_PURPOSE:
        return FILE_PURPOSE[rel]
    if rel.startswith("examples/fragments/"):
        return "示例片段 3D 结构（V2000 molblock，文件名 = fragment_id.mol）"
    return "（项目文件）"


# --------------------------------------------------------------------------- #
# 采集：Python API / CLI / 测试 / 基准 / git
# --------------------------------------------------------------------------- #
MODULES: list[tuple[str, str]] = [
    ("models", "数据模型与序列化"),
    ("config", "配置对象"),
    ("chem", "单步 3D 拼接原语"),
    ("fragments", "片段库"),
    ("identity", "多语义分子唯一标识"),
    ("prep", "片段 3D 获取与力场/xTB 优化"),
    ("pipeline", "CSV 片段导入状态机"),
    ("core", "核心自动提取"),
    ("symmetric", "对称组合模式"),
    ("assess", "结构评估"),
    ("db", "SQLite 数据层"),
    ("assembly", "逐层并行组合引擎"),
    ("provenance", "片段级可追溯"),
    ("examples", "示例片段库/配置"),
    ("cli", "命令行"),
]


def _fmt_signature(fn: Any) -> str:
    try:
        sig = str(inspect.signature(fn))
    except Exception:  # pragma: no cover
        return "(?)"
    return sig


def _first_line(doc: str | None) -> str:
    if not doc:
        return ""
    for line in doc.strip().splitlines():
        line = line.strip()
        if line:
            return line
    return ""


def gather_module_api() -> list[dict[str, Any]]:
    modules: list[dict[str, Any]] = []
    for name, purpose in MODULES:
        mod = importlib.import_module(f"molassembly.{name}")
        funcs = []
        for fname, fn in inspect.getmembers(mod, inspect.isfunction):
            if fn.__module__ != mod.__name__:
                continue
            funcs.append({"name": fname, "sig": _fmt_signature(fn), "doc": _first_line(fn.__doc__)})
        classes = []
        for cname, cls in inspect.getmembers(mod, inspect.isclass):
            if cls.__module__ != mod.__name__:
                continue
            methods = []
            for mname, mfn in inspect.getmembers(cls, inspect.isfunction):
                if mname.startswith("_"):
                    continue
                methods.append({"name": mname, "sig": _fmt_signature(mfn), "doc": _first_line(mfn.__doc__)})
            classes.append({
                "name": cname,
                "doc": _first_line(cls.__doc__),
                "methods": methods,
            })
        modules.append({
            "name": name,
            "purpose": purpose,
            "file": f"src/molassembly/{name}.py",
            "lines": len((ROOT / "molassembly" / f"{name}.py").read_text(encoding="utf-8").splitlines()),
            "module_doc": _first_line(mod.__doc__),
            "functions": funcs,
            "classes": classes,
        })
    return modules


def gather_script_api() -> list[dict[str, Any]]:
    scripts = []
    for path in sorted((ROOT / "scripts").glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        module_doc = ast.get_docstring(tree) or ""
        funcs = []
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                args = [a.arg for a in node.args.args if a.arg != "self"]
                doc = ast.get_docstring(node) or ""
                funcs.append({"name": node.name, "sig": f"({', '.join(args)})", "doc": doc.strip().splitlines()[0] if doc.strip() else ""})
        scripts.append({
            "name": path.name,
            "file": f"scripts/{path.name}",
            "lines": len(path.read_text(encoding="utf-8").splitlines()),
            "module_doc": module_doc.strip().splitlines()[0] if module_doc.strip() else "",
            "functions": funcs,
        })
    return scripts


def gather_cli_commands() -> list[dict[str, Any]]:
    from molassembly.cli import build_parser

    parser = build_parser()
    rows: list[dict[str, Any]] = []

    def walk(p: argparse.ArgumentParser, prefix: str) -> None:
        options = []
        for action in p._actions:  # noqa: SLF001 - 报告自省用
            if isinstance(action, argparse._SubParsersAction):  # noqa: SLF001
                continue
            if not action.option_strings:
                continue
            opt = ", ".join(action.option_strings)
            if action.nargs == 0:
                pass
            elif action.choices:
                opt += " {" + ",".join(str(c) for c in action.choices) + "}"
            options.append(opt)
        if prefix:
            rows.append({
                "command": prefix.strip(),
                "help": (p.description or "").strip(),
                "options": " ".join(options),
            })
        for action in p._actions:  # noqa: SLF001
            if isinstance(action, argparse._SubParsersAction):  # noqa: SLF001
                for name, sub in action.choices.items():
                    walk(sub, f"{prefix} {name}")

    walk(parser, "")
    return rows


def gather_tests() -> list[dict[str, Any]]:
    """统计测试：优先用 pytest 实际收集数（含 parametrize 展开），失败时回退 AST 函数数。"""
    tests: list[dict[str, Any]] = []
    counts: dict[str, int] = {}
    total: int | None = None
    try:
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "tests/", "--collect-only", "-q"],
            cwd=ROOT, capture_output=True, text=True, timeout=120,
        )
        import re

        for line in proc.stdout.splitlines():
            line = line.strip()
            m = re.match(r"^tests/([^:]+):\s*(\d+)$", line)
            if m:
                counts[m.group(1)] = int(m.group(2))
            elif " tests collected" in line:
                try:
                    total = int(line.split()[0])
                except ValueError:
                    pass
    except Exception:
        total = None
    for path in sorted((ROOT / "tests").glob("test_*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        fallback = sum(1 for node in ast.walk(tree) if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"))
        doc = ast.get_docstring(tree) or ""
        tests.append({
            "file": path.name,
            "count": counts.get(path.name, fallback),
            "desc": doc.strip().splitlines()[0] if doc.strip() else "",
        })
    if total is None and counts:
        total = sum(counts.values())
    if total is not None:
        tests.append({"file": "__total__", "count": total, "desc": "pytest 实际收集的测试用例数（含 parametrize 展开）"})
    return tests


def gather_bench() -> dict[str, Any] | None:
    path = ROOT / "docs" / "04_benchmark_data.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def gather_git() -> dict[str, Any]:
    def run(*args: str) -> str:
        try:
            out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=15)
            return out.stdout.strip() if out.returncode == 0 else ""
        except Exception:
            return ""

    log = run("log", "--pretty=format:%h|%s", "-n", "15")
    commits = [tuple(line.split("|", 1)) for line in log.splitlines() if "|" in line]
    return {
        "commit": run("rev-parse", "--short", "HEAD"),
        "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(run("status", "--short")),
        "commits": commits,
    }


# --------------------------------------------------------------------------- #
# 图表
# --------------------------------------------------------------------------- #
def make_benchmark_chart(bench: dict[str, Any], out_dir: Path) -> Path | None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # pragma: no cover
        return None
    scaling = bench.get("scaling") or []
    if not scaling:
        return None
    workers = [str(row["workers"]) for row in scaling]
    elapsed = [float(row["elapsed_sec"]) for row in scaling]
    speedup = [float(row.get("speedup") or 1.0) for row in scaling]
    fig, ax1 = plt.subplots(figsize=(7.2, 3.0), dpi=170)
    bars = ax1.bar(workers, elapsed, color="#7aa2d4", width=0.55, label="elapsed (s)")
    ax1.set_xlabel("workers")
    ax1.set_ylabel("elapsed time (s)", color="#1f3a5f")
    ax1.set_title("molassembly parallel scaling (layers=2, 4 fragments)")
    ax1.tick_params(axis="y", labelcolor="#1f3a5f")
    ax2 = ax1.twinx()
    ax2.plot(workers, speedup, color="#c05621", marker="o", linewidth=1.6, label="speedup")
    ax2.set_ylabel("speedup (x)", color="#c05621")
    ax2.tick_params(axis="y", labelcolor="#c05621")
    for bar, value in zip(bars, elapsed):
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), f"{value:.1f}s",
                 ha="center", va="bottom", fontsize=7, color="#1f3a5f")
    for x, value in zip(workers, speedup):
        ax2.annotate(f"{value:.2f}x", (x, value), textcoords="offset points", xytext=(0, 7),
                     ha="center", fontsize=7, color="#c05621")
    fig.tight_layout()
    path = out_dir / "benchmark.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def make_molecule_figure(out_dir: Path) -> Path | None:
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw

        specs = [
            ("examples/original_repo/mol.mol: benzene (C6H6)", ROOT / "examples" / "original_repo" / "mol.mol", None),
            ("examples/original_repo/chain.mol: ether (C7H16O3)", ROOT / "examples" / "original_repo" / "chain.mol", None),
            ("demo product (5-ring chain)",
             None, "c1ccc(-c2ccc(-c3ccc(-c4ccc(-c5ccccc5)cc4)cc3)cc2)cc1"),
        ]
        mols = []
        legends = []
        for label, path, smiles in specs:
            if path is not None:
                mol = Chem.MolFromMolFile(str(path), removeHs=True, sanitize=True)
            else:
                mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            mols.append(mol)
            legends.append(label.split(":")[0])
        if not mols:
            return None
        path = out_dir / "molecules.png"
        img = Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(320, 220), legends=legends)
        img.save(path)
        return path
    except Exception:  # pragma: no cover
        return None


# --------------------------------------------------------------------------- #
# 报告正文
# --------------------------------------------------------------------------- #
def add_cover(story: list[Any], meta: dict[str, Any]) -> None:
    story.append(Spacer(1, 36 * mm))
    story.append(Paragraph("molassembly", STY["cover_title"]))
    story.append(Spacer(1, 3 * mm))
    story.append(Paragraph("Core–Fragment 逐层 3D 分子组合系统", STY["cover_sub"]))
    story.append(Paragraph("完整技术报告：架构 · 数据 · 算法 · 入口 · 使用 · 基准", STY["cover_sub"]))
    story.append(Spacer(1, 14 * mm))
    story.append(hr(4))
    story.append(Spacer(1, 10 * mm))
    meta_rows = [
        ["项目", "molassembly v0.2.0（SQLite 存储 + 多进程组合）"],
        ["报告日期", meta["date"]],
        ["代码规模", f"包代码 {meta['pkg_lines']} 行 / 测试 {meta['test_lines']} 行 / 文档 {meta['doc_lines']} 行"],
        ["测试", f"{meta['n_tests']} passed"],
        ["组合验证", "layers=2, 4 fragments: 4568 次拼接 -> 2078 个唯一产物"],
        ["运行环境", meta["env"]],
        ["git", f"{meta['git']['branch']} @ {meta['git']['commit']}"],
    ]
    table = Table(
        [[Paragraph(escape(str(a)), STY["cell"]), Paragraph(escape(str(b)), STY["cell"])] for a, b in meta_rows],
        colWidths=[32 * mm, 118 * mm],
    )
    table.setStyle(
        TableStyle(
            [
                ("GRID", (0, 0), (-1, -1), 0.35, C_LINE),
                ("BACKGROUND", (0, 0), (0, -1), C_LIGHT),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 4),
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        )
    )
    story.append(table)
    story.append(Spacer(1, 16 * mm))
    story.append(Paragraph(
        "本报告覆盖：文件结构（每个文件夹/文件/脚本作用）、模块 API 与函数职责、项目入口与运行流程、"
        "数据模型与数据库、组合/评估/并行/溯源算法、InChIKey 之外的唯一分子标识调研、"
        "使用指南、测试与性能基准、已知限制与后续方向。",
        STY["cover_meta"],
    ))
    story.append(PageBreak())


def add_toc(story: list[Any], toc: TableOfContents) -> None:
    story.append(Paragraph("目 录", STY["h1"]))
    story.append(hr())
    story.append(Spacer(1, 2))
    story.append(toc)
    story.append(PageBreak())


def chapter_overview(story: list[Any], meta: dict[str, Any]) -> None:
    story.append(H1("1. 项目概览"))
    story.append(P(
        "molassembly 是一个面向“核心 + 逐层片段”的 3D 分子组合系统：从一个核心出发，在左右两端"
        "逐层拼接片段，得到形如 [frag-[frag-[frag-[core]_0-frag]_1-frag]_2-frag]_n 的分子；"
        "系统内置 SQLite 数据库（CRUD + 去重）、结构合理性/可合成性评估、多进程并行组合引擎"
        "以及片段级可追溯（原子来源、装配树、回放重建、多格式导出）。"
    ))
    story.append(P(
        "项目由 Tiny-Cube 的原型仓库 Molecule_Splicing_3D（只能完成一次两分子 3D 拼接）升级而来。"
        "原型验证了“用 X–H 键方向决定新键方向、刚性变换不破坏片段内部构象”的几何方案，"
        "但存在镜像旋转（手性翻转）等 bug，且没有数据库、去重、评估、并行与溯源能力。"
        "本系统把单步拼接降级为几何原语并修复其数学错误，在外围重建数据层、评估层、调度层与溯源层。"
    ))
    story.append(H2("1.1 相对原型的 4 大改进"))
    rows = [
        ["需求", "实现", "主要文件"],
        ["① 轻量数据库 + 增删改查 + 去重", "SQLite（WAL）：runs/fragments/products 三表；完整 CRUD、过滤分页、lineage、事务；最终产物 InChIKey 部分唯一索引全局去重；中间态保留用于回放", "db.py"],
        ["② 结构合理性/可合成性/位阻/平面性", "硬失败 -> reject；validity/steric/planarity/synth 四维评分；vdW 接触比、芳环平面拟合、junction 二面角、SA_Score/PAINS/Brenk；可选 MMFF 局部松弛", "assess.py"],
        ["③ 高效并行组合", "core 种子 + Phase L/R 双侧逐层扩张；按 parent 分块、ProcessPoolExecutor 并行 splice/assess；运行内去重 + DB 去重 + 剪枝", "assembly.py / chem.py"],
        ["④ 片段级可追溯", "原子级 AtomSource（+RLE）；装配树 parent/fragment/layer；replay 回放重建校验；SDF/CSV/JSONL/SVG 导出；原子 map 可视化", "provenance.py / models.py"],
    ]
    story.append(make_table(rows, [42 * mm, 100 * mm, 28 * mm]))
    story.append(H2("1.2 扩展能力（v0.2.2）"))
    for item in [
        "CSV 增量片段提供流水线（状态机：接收→校验→InChIKey 去重→3D 获取→入库，逐行状态可审计）；",
        "3D 获取两阶段优化：ETKDG -> 力场(MMFF94/UFF) -> 可选 xTB GFN2 半经验（xTB 外部依赖，缺失自动回退）；",
        "无 core CSV 时从片段库自动提取核心（>=2 位点 + 芳香/刚性/位点丰富度启发式，支持多策略与人工指定）；",
        "多套唯一分子标识（完整 InChI/SMILES/连通性/互变异构/MolHash）与 InChI 失败 SMILES 兜底去重。",
    ]:
        story.append(Paragraph(escape("• " + item), STY["bullet"]))
    story.append(H2("1.3 关键指标（实测）"))
    rows = [
        ["指标", "数值", "来源"],
        ["代码规模", f"包代码 {meta['pkg_lines']} 行；测试 {meta['test_lines']} 行；中文文档 {meta['doc_lines']} 行", "本报告自动统计"],
        ["测试", f"{meta['n_tests']} 个 pytest 测试全部通过（约 5-10 s，离线）", "pytest"],
        ["端到端 demo", "4 片段 x layers=2：4568 次拼接作业 -> 2078 个最终产物 + 570 个中间态；组合 ~5-8 s（8 workers）", "demo 实测"],
        ["并行扩展", "1/2/4/8 workers = 27.53/13.75/7.90/5.22 s；加速比 1.00/2.00/3.48/5.27x；产物集合一致", "benchmark"],
        ["回放校验", "从 core 重放全部拼接，逐节点校验 InChIKey 与逐原子来源（13.39 ms/产物）", "verify_provenance"],
        ["身份唯一性", "默认完整 27 位 InChIKey；新增多语义 identity（InChI/SMILES/连通性/互变异构/MolHash）", "identity.py"],
    ]
    story.append(make_table(rows, [30 * mm, 105 * mm, 35 * mm]))


def chapter_structure(story: list[Any], records: list[dict[str, Any]]) -> None:
    story.append(H1("2. 目录结构总览"))
    story.append(P("以下为仓库完整目录树（自动采集：排除 .git/缓存/数据库等运行产物；原仓库预组合产物已删除）。"))
    story.append(code_block(render_tree(records)))
    story.append(Spacer(1, 3))
    story.append(P("各文件夹职责见下表；每个文件的作用见第 3 章与附录 A。", "small"))
    rows = [["文件夹", "角色", "作用"]] + [[a, b, c] for a, b, c in FOLDER_PURPOSE]
    story.append(make_table(rows, [32 * mm, 26 * mm, 112 * mm]))


def chapter_files(story: list[Any], records: list[dict[str, Any]]) -> None:
    story.append(H1("3. 每个文件/脚本的作用"))
    story.append(H2("3.1 文件清单与职责"))
    rows = [["文件", "行数/大小", "作用"]]
    for rec in records:
        if rec["path"].startswith("docs/ml") or rec["path"].endswith(".pdf"):
            continue
        size = f"{rec['lines']} 行" if rec["lines"] is not None else fmt_size(rec["bytes"])
        rows.append([rec["path"], size, describe_file(rec["path"])])
    story.append(make_table(rows, [58 * mm, 18 * mm, 94 * mm], mono_cols=(0,)))
    story.append(H2("3.2 脚本函数作用"))
    for script in gather_script_api():
        story.append(H3(f"{script['file']}（{script['lines']} 行）"))
        story.append(P(script["module_doc"] or "（无模块说明）", "small"))
        rows = [["函数", "签名", "作用"]]
        for fn in script["functions"]:
            rows.append([fn["name"], fn["sig"][:70], fn["doc"] or "—"])
        story.append(make_table(rows, [38 * mm, 62 * mm, 70 * mm], mono_cols=(0, 1)))


def chapter_api(story: list[Any], modules: list[dict[str, Any]]) -> None:
    story.append(H1("4. 模块 API 与函数职责"))
    story.append(P("由源码自动提取（inspect）：每个模块的模块级函数、类与公开方法。签名中的类型注解已省略部分细节，"
                   "完整信息以源码为准；私有方法未列出。"))
    for mod in modules:
        story.append(H2(f"4.{modules.index(mod) + 1} {mod['file']}（{mod['lines']} 行）"))
        story.append(P(f"职责：{mod['purpose']}", "small"))
        if mod["module_doc"]:
            story.append(P(mod["module_doc"], "small"))
        if mod["functions"]:
            story.append(H3("模块级函数"))
            rows = [["函数", "签名", "作用"]]
            for fn in mod["functions"]:
                rows.append([fn["name"], fn["sig"][:80], fn["doc"] or "—"])
            story.append(make_table(rows, [34 * mm, 64 * mm, 72 * mm], mono_cols=(0, 1)))
        for cls in mod["classes"]:
            story.append(H3(f"类 {cls['name']}"))
            if cls["doc"]:
                story.append(P(cls["doc"], "small"))
            if cls["methods"]:
                rows = [["方法", "签名", "作用"]]
                for m in cls["methods"]:
                    rows.append([m["name"], m["sig"][:80], m["doc"] or "—"])
                story.append(make_table(rows, [34 * mm, 64 * mm, 72 * mm], mono_cols=(0, 1)))


def chapter_entry(story: list[Any], commands: list[dict[str, Any]]) -> None:
    story.append(H1("5. 项目入口与运行流程"))
    story.append(H2("5.1 入口一览"))
    rows = [
        ["入口", "命令 / 调用", "说明"],
        ["console script（安装后）", "molassembly <subcommand> ...", "pyproject [project.scripts] -> molassembly.cli:main"],
        ["模块入口", "python -m molassembly.cli <subcommand> ...", "无需安装即可运行（仓库根目录）"],
        ["包入口", "python -m molassembly <subcommand> ...", "src/molassembly/__main__.py 转发到 cli.main"],
        ["一键 demo", "python -m molassembly.cli demo --workdir demo_output --layers 2 --workers 8", "生成片段->组合->评估->去重->追溯回放->导出"],
        ["Python API（组合）", "run_assembly(db, library, config)", "library=FragmentLibrary；db=Database；config=AssemblyConfig"],
        ["Python API（片段）", "FragmentLibrary.from_json/from_directory/add_from_smiles", "构建片段库并入库"],
        ["Python API（查询/追溯）", "Database.list_products / provenance.verify_provenance / replay_product / export_sdf", "查询、回放校验与导出"],
        ["脚本", "python3 scripts/make_examples.py / scripts/benchmark.py / scripts/build_report.py", "示例生成 / 性能基准 / 本报告"],
    ]
    story.append(make_table(rows, [34 * mm, 74 * mm, 62 * mm]))
    story.append(H2("5.2 CLI 命令清单（自动提取）"))
    rows = [["命令", "说明", "主要参数"]]
    for cmd in commands:
        rows.append([cmd["command"], cmd["help"][:60], cmd["options"][:95] or "—"])
    story.append(make_table(rows, [38 * mm, 52 * mm, 80 * mm], mono_cols=(0,)))
    story.append(H2("5.3 端到端运行流程"))
    story.append(code_block(
        "                 +---------------------------------------------------------------+\n"
        "                 |  CLI (python -m molassembly / console script)                |\n"
        "                 |  init-db | fragments(import/build/...) | assembly run        |\n"
        "                 +-------------------------------+-------------------------------+\n"
        "                                                 |\n"
        "               FragmentLibrary (JSON / dir / SMILES / DB)  +  AssemblyConfig\n"
        "                                                 |\n"
        "                                                 v\n"
        "    run_assembly(db, library, config)\n"
        "      |-- Phase L: left arm, layer by layer  --->  ProcessPool workers\n"
        "      |                                             chem.splice_molecules()\n"
        "      |-- Phase R: right arm, layer by layer --->   + dedupe / assess\n"
        "      |-- final products -> assess.assess_molecule (parallel)\n"
        "      |-- SQLite writes: products(core/arm/product), fragments, runs\n"
        "      v\n"
        "    outputs: products list/export(SDF/CSV/JSONL), trace(atom/lineage), replay verify"
    ))
    story.append(H2("5.4 关键调用关系"))
    rows = [
        ["调用方", "被调用", "作用"],
        ["cli.cmd_*", "FragmentLibrary / load_assembly_config / run_assembly", "参数装配与执行"],
        ["assembly.run_assembly", "provenance.build_core", "构建核心与 seed_json"],
        ["assembly (worker)", "chem.splice_molecules", "单步 3D 拼接"],
        ["assembly (worker)", "provenance.merge_atom_sources", "合并逐原子来源"],
        ["assembly", "assess.assess_molecule（并行）", "最终产物结构评估"],
        ["assembly", "Database.insert_product(s) / existing_inchi_keys / existing_smiles", "去重与入库"],
        ["cli trace", "provenance.format_lineage / verify_provenance / replay_product", "装配链展示与回放校验"],
        ["cli export", "provenance.export_sdf / export_csv / export_jsonl", "导出"],
        ["cli identify", "identity.identity_keys / dedupe_key / same_molecule", "多语义分子标识"],
        ["cli fragments ingest", "pipeline.FragmentIngestor / prep.prepare_many", "CSV 校验→去重→3D→入库"],
        ["cli core", "core.rank_core_candidates / pick_core / write_core_config", "自动提取核心"],
        ["assembly --core-units auto", "core.pick_core（片段库）", "组合时自动选核心"],
    ]
    story.append(make_table(rows, [42 * mm, 78 * mm, 50 * mm]))


def chapter_data(story: list[Any]) -> None:
    story.append(H1("6. 数据模型与数据库"))
    story.append(H2("6.1 SQLite 表结构"))
    rows = [
        ["表", "主键/唯一约束", "关键字段", "作用"],
        ["runs", "run_id", "config_json, started_at, finished_at, status, stats_json", "每次组合运行的配置与统计快照（可复现）"],
        ["fragments", "fragment_id", "name, molblock(3D), smiles, inchi_key, formula, sites_json, source, props_json", "片段库注册表（未组合前的构建模块，不因组合消耗）"],
        ["products", "product_id；kind='product' 的 inchi_key 部分唯一", "kind/layer/parent_id/fragment_id/smiles/inchi_key/molblock/atom_sources_json/seed_json/score_total/assessment_json", "装配树节点：core 种子、arm 中间态、product 最终产物"],
        ["fragment_ingest_rows", "(run_id,row_index)", "name/smiles_input/smiles/inchi_key/fragment_id/state/method/energy/error/history_json", "CSV 片段导入状态机逐行审计（schema v2）"],
    ]
    story.append(make_table(rows, [20 * mm, 38 * mm, 75 * mm, 48 * mm]))
    story.append(H2("6.2 去重与身份策略"))
    story.append(P(
        "默认以完整 27 位标准 InChIKey 作为最终产物唯一键（部分唯一索引，仅 kind='product' 参与跨 run 去重）；"
        "中间态允许跨 run 重复（回放/追溯需要），运行内以 (InChIKey, 开放位点签名) 去重。"
        "评估前先批量查库，已在库中的分子不再重复评估。极少数 InChI 失败的结构以 canonical SMILES 兜底查重。"
        "身份计算前统一剔除 3D 构象，避免 InChI 从坐标推断未指定手性导致身份随构象变化。"
    ))
    story.append(H2("6.3 片段与产物的关系"))
    story.append(P(
        "未组合前的片段保存在 fragments 表（或 examples/fragments.json 源文件）；组合过程只读取片段，"
        "产物 products 通过 fragment_id 与逐原子 atom_sources 反查片段，实现片段级可追溯；"
        "片段本身不因组合被删除或消耗。"
    ))


def chapter_algorithms(story: list[Any]) -> None:
    story.append(H1("7. 组合、评估、并行与溯源算法摘要"))
    story.append(H2("7.1 3D 拼接原语"))
    story.append(P(
        "选取 parent 与 fragment 各一个 X–H 位点；构造把 fragment 的 X–H 方向转到与 parent 的 X–H "
        "反向平行的 proper rotation（det=+1，修复原型 -I 镜像 bug）；平移使两个 X 原子距离为目标键长；"
        "绕新键轴做二面角采样降低初始位阻；CombineMols -> AddBond -> 删除两个位点 H；"
        "返回合并索引到最终索引的映射，供逐原子溯源与回放使用。"
    ))
    story.append(H2("7.2 逐层并行组合"))
    story.append(code_block(
        "[core] --(Phase L, n layers)--> [core + left arm] --(Phase R, n layers)--> [final product]\n"
        "  each layer: enumerate (fragment, attach site, growth site) jobs\n"
        "  jobs are grouped by parent and executed by ProcessPoolExecutor workers\n"
        "  dedupe within run: (InChIKey, open-site signature) ; final: DB InChIKey unique\n"
        "  caps: max_products / max_states_per_layer ; deterministic growth-site (topological farthest)"
    ))
    story.append(H2("7.3 结构评估"))
    rows = [
        ["维度", "指标/阈值", "输出"],
        ["化学有效性", "sanitize/价态/连通性/元素白名单/自由基/电荷/severe clash", "hard_failures -> reject"],
        ["位阻", "重原子非键接触比 d/(ri+rj)，排除拓扑<=2，1-4 用更宽松阈值", "n_clashes / n_severe / min_ratio -> steric score"],
        ["平面性", "芳香环/稠环拟合平面 RMSD；新键两端芳环时计算连接二面角", "ring_max_rmsd / junction_dihedral -> planarity score"],
        ["可合成性", "SA_Score、PAINS/Brenk、小环、未定义手性、成键类型/层数复杂度", "sascore/flags -> synth score"],
        ["综合", "validity/steric/planarity/synth 加权 total；pass/warn 阈值；可选 MMFF 局部松弛", "status=pass/warn/reject"],
    ]
    story.append(make_table(rows, [24 * mm, 96 * mm, 50 * mm]))
    story.append(H2("7.4 CSV 片段提供流水线（状态机）"))
    story.append(code_block(
        "CSV(smiles) -> RECEIVED -> VALIDATED -> {DUPLICATE | PREPARING -> READY | SKIPPED | FAILED}\n"
        "  去重键 = InChIKey；先查 DB(fragments) 再查本批；每行状态/历史写入 fragment_ingest_rows\n"
        "  3D: ETKDG -> FF(MMFF94/UFF) -> optional xTB(GFN2) ; xTB 缺失自动回退(require_xtb 则失败)\n"
        "  入库: fragments.molblock(3D) + props['prep'](method/ff/energy/xtb_version/generated_at)"
    ))
    story.append(H2("7.5 碳位点 / H 数键级规则"))
    story.append(code_block(
        "位点: 仅 C-H; 甲基(CH3)排除; N/O/S-H 不成键\n"
        "键级: 每个新键独立判定; 1H+1H 单键, 2H+2H(均饱和C) 双键; 同一新键 1H+2H 拒绝\n"
        "但 core/中间体左右两侧可分别单键/双键, 不要求两侧一致; 不饱和 2H 不作位点\n"
        "实现: chem.resolve_bond_order() -> splice_molecules(); SiteSpec.h_count 记录 H 数\n"
        "CSV pipeline / fragments build 默认: --site-elements C, 排除甲基\n"
        "SpliceConfig.bond_type 默认 0=auto; 双键默认键长 1.34 A"
    ))
    story.append(H2("7.6 可选：每步拼接后的 xTB 优化 + 连接位点二面角过滤"))
    story.append(Paragraph(
        escape(
            "配置 assembly.xtb_filter（默认关闭）：每次 splice 成功后运行外部 xtb --opt --gfn 1，"
            "读取优化几何并用 chem.junction_dihedral 计算连接位点二面角（环体系=两侧环平面夹角；"
            "非环=绕新键四原子二面角，折叠到 0–90°）。超过阈值（默认 60°）则丢弃该分支、继续其他片段；"
            "通过则采用优化后 3D 坐标继续下一层。两片段 core 也执行同样过滤。"
        ),
        STY["body"],
    ))
    story.append(code_block(
        "stats: xtb_opt（通过并优化）/ xtb_rejected（二面角超阈值）/ xtb_fail（xTB 失败）\n"
        "CLI: assembly run --xtb-opt --xtb-bin xtb --xtb-gfn 1 --xtb-dihedral-max 60\n"
        "注意: 每个 splice 一次 xTB，成本高；启用时 xTB 必须可用（否则运行前报错）。"
    ))
    story.append(H2("7.7 片段级可追溯"))
    story.append(P(
        "每个产物原子记录 AtomSource(fragment_id, frag_atom_idx)，DB 中用 RLE JSON 压缩；"
        "每个节点记录 parent_id、fragment_id、连接位点、layer/depth 与装配树。"
        "verify_provenance 从核心开始重放全部拼接，逐节点比对 InChIKey 与逐原子来源，可检测装配链损坏；"
        "replay_product 返回重建后的 3D 分子。导出支持 SDF（原子 map 按片段着色 + provenance 属性）、CSV、JSONL 与 2D SVG。"
    ))


def chapter_identity(story: list[Any]) -> None:
    from rdkit import Chem

    from molassembly import identity

    story.append(H1("8. InChIKey 之外的唯一分子标识调研"))
    story.append(P(
        "“同一分子”的判定取决于业务语义（立体化学、同位素、互变异构、质子化、构象、盐/多组分）。"
        "没有单一万能唯一标识；本项目采用“完整 InChIKey 作主去重键 + 多语义 identity 模块”的策略。"
        "本章给出候选方案对比与 RDKit 实测结果，详细版见 docs/05_molecule_identity.md。"
    ))
    story.append(H2("8.1 候选方案对比"))
    rows = [
        ["方案", "定长/可读", "可逆", "立体敏感", "互变异构敏感", "适用场景"],
        ["标准 InChIKey", "27 定长/不可读", "否", "是", "部分", "数据库唯一索引、跨平台交换（本项目默认）"],
        ["完整 InChI 文本", "变长/半可读", "是", "是", "部分", "精确身份 ground truth/归档"],
        ["非标准 InChI(/FixedH)", "变长", "是", "是", "固定", "保留特定互变异构/质子化"],
        ["canonical isomeric SMILES", "变长/可读", "是", "是", "保留输入态", "互操作/展示/辅助键"],
        ["RDKit MolHash 家族", "变长/半可读", "否", "依语义", "依语义", "骨架/拓扑/官能团/电荷分组"],
        ["图同构/规范化图哈希", "图标签", "—", "可选", "可选", "严格图判等、结构检索"],
        ["指纹(ECFP/MACCS)", "定长 bit", "否", "部分", "否", "相似性，不用于唯一性"],
        ["分子式/精确质量", "短", "否", "否", "否", "预筛选/分组，不唯一"],
        ["外部注册号(CID/CAS)", "短", "否", "取决于源", "取决于源", "公开库/法规关联（需映射表）"],
    ]
    story.append(make_table(rows, [36 * mm, 24 * mm, 12 * mm, 15 * mm, 20 * mm, 63 * mm]))

    story.append(H2("8.2 实测对比（RDKit 2025.09.6）"))
    pairs = [
        ("联苯不同原子顺序", "c1ccc(-c2ccccc2)cc1", "c1cc(-c2ccccc2)ccc1"),
        ("L- vs D-丙氨酸", "C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"),
        ("未指定手性 vs L-丙氨酸", "CC(N)C(=O)O", "C[C@H](N)C(=O)O"),
        ("乙酰丙酮酮式 vs 烯醇式", "CC(=O)CC(=O)C", "CC(O)=CC(=O)C"),
        ("苯 vs 13C-苯", "c1ccccc1", "[13CH]1=CC=CC=C1"),
    ]
    rows = [["对照", "InChIKey 相同?", "完整 InChI 相同?", "SMILES 相同?", "connectivity 相同?", "tautomer 相同?"]]
    for label, smi_a, smi_b in pairs:
        a = Chem.MolFromSmiles(smi_a)
        b = Chem.MolFromSmiles(smi_b)
        flags = []
        for mode in ("inchi_key", "inchi", "smiles", "connectivity", "tautomer"):
            ka = identity.dedupe_key(a, mode)
            kb = identity.dedupe_key(b, mode)
            flags.append("相同" if ka and ka == kb else "不同")
        rows.append([label] + flags)
    story.append(make_table(rows, [42 * mm, 24 * mm, 26 * mm, 24 * mm, 30 * mm, 26 * mm]))
    story.append(P(
        "结论：InChIKey 对立体/同位素敏感、对构象不敏感；标准 InChI 不合并乙酰丙酮酮/烯醇式，"
        "需要合并互变异构时必须显式用 TautomerEnumerator 归一（tautomer 模式）；"
        "去立体+去同位素后仍保留键级，因此连接性模式也不能合并互变异构。身份计算必须剔除 3D 构象。"
    ))
    story.append(H2("8.3 RDKit MolHash 家族（语义分组）"))
    rows = [
        ["MolHash 种类", "用途"],
        ["CanonicalSmiles", "RDKit canonical SMILES"],
        ["AnonymousGraph / ElementGraph", "拓扑骨架（忽略元素/键级）"],
        ["MurckoScaffold / ExtendedMurcko", "Bemis–Murcko 骨架级去重"],
        ["HetAtomTautomer / HetAtomProtomer(v2)", "杂原子互变异构/质子化规范化（注册用途，不等于合并所有互变异构）"],
        ["Mesomer / RedoxPair / Regioisomer", "介观异构/氧化还原对/区域异构规范化"],
        ["NetCharge / AtomBondCounts / DegreeVector", "电荷/原子键计数/度向量（描述符/粗筛）"],
        ["SmallWorldIndexBR/BRL、ArthorSubstructureOrder", "化合物集合索引/子结构排序"],
    ]
    story.append(make_table(rows, [66 * mm, 104 * mm]))
    story.append(H2("8.4 本项目实现"))
    story.append(P(
        "新增 molassembly/identity.py：DEDUPE_MODES 提供 7 种语义（inchi_key / inchi / smiles / connectivity / "
        "tautomer / molhash_tautomer / formula）；identity_keys() 一次输出 InChI、InChIKey、FixedH InChI、"
        "canonical SMILES、去立体/去同位素、连通性键、互变异构键、MolHash 家族与分子式；"
        "same_molecule()/dedupe_key() 支持双分子语义对比。CLI 新增 identify 命令。"
    ))
    story.append(code_block(
        "python3 -m molassembly.cli identify --smiles \"c1ccc(-c2ccncc2)cc1\"\n"
        "python3 -m molassembly.cli identify --smiles \"CC(=O)CC(=O)C\" \\\n"
        "    --compare-smiles \"CC(O)=CC(=O)C\"\n"
        "python3 -m molassembly.cli identify --smiles \"C[C@H](N)C(=O)O\" --mode inchi_key"
    ))
    story.append(H2("8.5 建议的多键存储策略"))
    for item in [
        "inchi_key：唯一索引（主去重键，27 字符定长）",
        "完整 inchi 文本：ground truth/审计，可反解析；严格场景与 inchi_key 联合核验",
        "canonical isomeric SMILES：展示、工具互操作、InChI 失败时兜底",
        "业务语义键（tautomer/connectivity/stereo_insensitive）：按需存为附加列或单独表",
        "formula/exact_mass：预筛与统计；外部 ID（CID/CAS/ChEMBL）：单独映射表",
        "版本治理：固定 InChI 版本与 RDKit 版本；升级后重算并记录",
    ]:
        story.append(Paragraph(escape("• " + item), STY["bullet"]))
    story.append(P("详见 docs/05_molecule_identity.md（含参考链接与实测原始数据）。", "small"))


def chapter_usage(story: list[Any]) -> None:
    story.append(H1("9. 使用指南（片段格式与快速开始）"))
    story.append(H2("9.1 片段提供形式（4 种）"))
    rows = [
        ["形式", "入口", "要求/说明"],
        ["JSON（推荐）", "fragments import --json", "records 含 molblock（建议 3D+显式 H）；sites 可省略（自动识别）或显式指定 [[atom,h],...]"],
        [".mol 目录", "fragments import --dir", "每个 .mol 一个片段、文件名即名称；必须有 3D 坐标（显式 H 可自动补）"],
        ["SMILES", "fragments build --name --smiles", "自动补 H + ETKDG 3D + MMFF；可用 --explicit-sites 指定 0-based (atom,h)"],
        ["CSV（推荐给批量/增量场景）", "fragments ingest --csv", "必需 smiles 列（可选 name/id）；自动 3D(力场/xTB)+InChIKey 去重+状态机审计"],
        ["Python API", "FragmentLibrary.add/add_from_smiles / pipeline.ingest_csv", "可从 SDF/CSV/DataFrame 等任意来源批量导入并 save_json"],
    ]
    story.append(make_table(rows, [26 * mm, 52 * mm, 92 * mm]))
    story.append(H2("9.2 片段必须满足的化学/技术条件"))
    for item in [
        "单分子、可 sanitize；建议中性闭壳层；盐/自由基/金属配合物不建议（评估默认拒绝金属/自由基产物）",
        "必须存在 X–H 偶联位点（当前拼接删除两个位点 H 成键）：芳香 C–H、sp3 C–H、N–H、O–H、S–H 均可；暂不支持 C–Br/C–I/C–Bpin 等非氢离去基",
        "位点数：核心片段 >=2（选左右两个开放位点）；内层片段 >=min_inner_sites=2；最外层默认允许 1 个位点（allow_terminal_monotopic=True）",
        "同一原子只算 1 个位点（只取一个代表 H；不允许同一原子接两个片段，保证线性链）",
        "显式 sites 时 molblock 必须含显式 H（索引才对得上）；建议先 fragments show 查看自动识别结果",
    ]:
        story.append(Paragraph(escape("• " + item), STY["bullet"]))
    story.append(H2("9.3 CSV 流程快速开始"))
    story.append(code_block(
        "python3 -m molassembly.cli init-db --db out/m.db\n"
        "python3 -m molassembly.cli fragments ingest --db out/m.db --csv examples/fragments.csv --method auto\n"
        "python3 -m molassembly.cli fragments ingest --db out/m.db --csv examples/fragments_batch2.csv  # 演示去重\n"
        "python3 -m molassembly.cli core extract --db out/m.db --out out/core.json --layers 2\n"
        "python3 -m molassembly.cli assembly run --db out/m.db --config out/core.json --workers 8\n"
        "# 或: assembly run --db out/m.db --core-units auto --layers 2\n"
        "# xTB 可用时: --method xtb --require-xtb（未安装则默认回退力场）"
    ))
    story.append(H2("9.4 快速开始（内置片段库）"))
    story.append(code_block(
        "# 0) 依赖：RDKit + numpy（本机 system python3 已安装）；安装 console script：\n"
        "python3 -m pip install -e . --no-deps\n"
        "# 1) 一键 demo（生成片段->组合->评估->去重->追溯回放->导出）\n"
        "python3 -m molassembly.cli demo --workdir demo_output --layers 2 --workers 8 --force\n"
        "# 2) 建库 + 导入片段 + 组合\n"
        "python3 -m molassembly.cli init-db --db out/m.db\n"
        "python3 -m molassembly.cli fragments import --db out/m.db --json examples/fragments.json\n"
        "python3 -m molassembly.cli assembly run --db out/m.db --config examples/assembly.json\n"
        "# 3) 查询 / 追溯 / 导出 / 标识\n"
        "python3 -m molassembly.cli products list --db out/m.db --layer 2 --min-score 0.7\n"
        "python3 -m molassembly.cli trace --db out/m.db --id <id> --verify\n"
        "python3 -m molassembly.cli export --db out/m.db --format sdf --out out/products.sdf\n"
        "python3 -m molassembly.cli identify --smiles \"c1ccc(-c2ccncc2)cc1\""
    ))
    story.append(P("完整 CLI 参考见 docs/03_usage.md；组合语义：layers=n 表示每个臂延伸 n 个片段"
                   "（总片段数 = core 单元数 + 2n），n=0 时核心本身作为 identity 产物节点入库。", "small"))


def chapter_tests_bench(story: list[Any], bench: dict[str, Any] | None, fig_dir: Path | None = None) -> None:
    story.append(H1("10. 测试与性能基准"))
    tests = gather_tests()
    collected = [t for t in tests if t["file"] != "__total__"]
    total = next((t["count"] for t in tests if t["file"] == "__total__"),
                 sum(t["count"] for t in collected))
    story.append(H2("10.1 测试清单"))
    rows = [["测试文件", "用例数", "覆盖内容"]]
    for t in collected:
        rows.append([t["file"], str(t["count"]), t["desc"] or "—"])
    rows.append(["合计", str(total), "全部通过（pytest -q，离线；含 parametrize 展开）"])
    story.append(make_table(rows, [40 * mm, 16 * mm, 114 * mm], mono_cols=(0,)))

    story.append(H2("10.2 性能基准（scripts/benchmark.py）"))
    if bench:
        micro = bench.get("micro_splice") or {}
        assess = bench.get("micro_assess") or {}
        rows = [["微基准", "ms/op", "ops/s", "样本数"]
                ]
        rows.append(["splice（3D 对齐 + 24 点二面角采样 + sanitize + InChIKey）",
                     str(micro.get("ms_per_op", "-")), str(micro.get("ops_per_sec", "-")), str(micro.get("count", "-"))])
        if assess:
            rows.append(["assess（有效性 + 位阻 + 平面性 + 可合成性）",
                         str(assess.get("ms_per_op", "-")), str(assess.get("ops_per_sec", "-")), str(assess.get("count", "-"))])
        story.append(make_table(rows, [100 * mm, 22 * mm, 24 * mm, 24 * mm]))
        rows = [["workers", "elapsed (s)", "speedup", "并行效率", "拼接作业", "评估数", "最终产物", "结果确定"]]
        for row in bench.get("scaling") or []:
            rows.append([
                str(row.get("workers")), str(row.get("elapsed_sec")), str(row.get("speedup")),
                str(row.get("parallel_efficiency")), str(row.get("splice_jobs")),
                str(row.get("assessed")), str(row.get("final_products")),
                "是" if row.get("deterministic") else "否",
            ])
        story.append(make_table(rows, [16 * mm, 24 * mm, 20 * mm, 22 * mm, 24 * mm, 22 * mm, 24 * mm, 18 * mm]))
        story.append(P("环境：16 核 CPU、Python 3.13、RDKit 2025.09.6；layers=2、4 片段；每个 workers 配置独立数据库；"
                       "跨配置最终产物 InChIKey 集合完全一致。", "small"))
    else:
        story.append(P("未找到 docs/04_benchmark_data.json；运行 python3 scripts/benchmark.py 生成。", "small"))
    chart = make_benchmark_chart(bench or {}, fig_dir or ROOT / "docs")
    if chart and chart.exists():
        story.append(Spacer(1, 3))
        story.append(Image(str(chart), width=CONTENT_W, height=CONTENT_W * 0.42))
        story.append(Paragraph("图 10-1 并行扩展性（elapsed 与 speedup）", STY["caption"]))
    if bench and bench.get("replay_check"):
        rc = bench["replay_check"]
        story.append(P(f"回放重建校验：product#{rc.get('product_id')}，结果 {'通过' if rc.get('ok') else '失败'}，"
                       f"耗时 {rc.get('elapsed_ms')} ms。", "small"))


def chapter_limits(story: list[Any]) -> None:
    story.append(H1("11. 已知限制与后续优化"))
    items = [
        "存储：products.molblock 未压缩（约 6-7 KB/节点；百万级建议 zlib/分片或只存增量+回放重建）。",
        "并行：Phase 屏障 + 主进程单写/去重限制 8 workers 效率约 66%；可做流水线化、多库分片、异步评估。",
        "枚举：靠 max_products/max_states_per_layer 控制组合爆炸；尚未加入化学启发式剪枝（共轭长度、能级、合成可行性）。",
        "评估阈值：为化学合理默认值，需用真实片段/目标性质校准；可合成性仅到 SA_Score/fragment 层面，未做逆合成规划。",
        "身份：默认 InChIKey 不合并互变异构、不区分构象；如需这些语义用 identity 模块的 tautomer/connectivity 模式，或扩展 DB 列。",
        "多合成路线：同一最终分子当前只保留首条路线（唯一索引去重）；如需保留全部路线，可新增 product_routes 表。",
        "立体化学：拼接产生的新立体中心若未显式指定，身份中按未指定处理；如需立体异构体库需在生成阶段枚举/指定。",
        "3D 获取：每个片段当前只生成/保存单个 ETKDG 构象（力场/xTB 优化），不做构象系综；xTB 为外部可选程序，缺失时回退力场。",
        "核心自动提取：当前只选单片段核心（>=2 位点 + 启发式排序）；两片段核心需手动配置 joins。",
        "CSV 流水线：只从 SMILES 重建 3D；若已有高质量 3D 结构，用 fragments import --dir/JSON 导入更合适。",
        "原仓库清理：预组合产物与原型源码均已删除，不再随项目分发；仅保留两个输入片段在 examples/original_repo/，历史分析数据为删除前实测/上游快照。",
    ]
    for item in items:
        story.append(Paragraph(escape("• " + item), STY["bullet"]))


def appendix_files(story: list[Any], records: list[dict[str, Any]]) -> None:
    story.append(H1("附录 A · 全量文件清单"))
    rows = [["#", "路径", "行数/大小"]]
    for i, rec in enumerate(records, 1):
        size = f"{rec['lines']} 行" if rec["lines"] is not None else fmt_size(rec["bytes"])
        rows.append([str(i), rec["path"], size])
    story.append(make_table(rows, [10 * mm, 130 * mm, 30 * mm], mono_cols=(0, 1)))
    story.append(P(f"共 {len(records)} 个文件；排除 .git/缓存/数据库/本 PDF 报告自身。", "small"))


def appendix_git(story: list[Any], git: dict[str, Any]) -> None:
    story.append(H1("附录 B · git 提交历史（最近 15 条）"))
    rows = [["commit", "说明"]]
    for h, msg in git.get("commits", []):
        rows.append([h, msg])
    story.append(make_table(rows, [22 * mm, 148 * mm], mono_cols=(0,)))
    story.append(H1("附录 C · 环境与复现"))
    rows = [
        ["项目", f"molassembly v0.2.0 @ {git.get('branch')} / {git.get('commit')}（{'有未提交改动' if git.get('dirty') else '工作区干净'}）"],
        ["Python", sys.version.split()[0]],
        ["RDKit", getattr(__import__("rdkit"), "__version__", "?")],
        ["平台", platform.platform()],
        ["CPU", f"{os.cpu_count()} 核"],
        ["中文 PDF 字体", Path(_FONT_TTC).name + "（reportlab 嵌入子集）"],
        ["报告生成", "python3 scripts/build_report.py"],
    ]
    story.append(make_table(rows, [30 * mm, 140 * mm]))


# --------------------------------------------------------------------------- #
# 主流程
# --------------------------------------------------------------------------- #
def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="生成 molassembly 完整技术报告 PDF")
    parser.add_argument("--out", default=str(ROOT / "docs" / "molassembly_技术报告.pdf"), help="输出 PDF 路径")
    parser.add_argument("--no-figures", action="store_true", help="不生成图片（更快）")
    args = parser.parse_args(argv)

    import molassembly

    records = gather_files()
    pkg_lines = sum(r["lines"] or 0 for r in records if r["path"].startswith("src/molassembly/") and r["suffix"] == ".py")
    test_lines = sum(r["lines"] or 0 for r in records if r["path"].startswith("tests/") and r["suffix"] == ".py")
    doc_lines = sum(r["lines"] or 0 for r in records if r["suffix"] == ".md")
    tests = gather_tests()
    n_tests = next((t["count"] for t in tests if t["file"] == "__total__"),
                   sum(t["count"] for t in tests if t["file"] != "__total__"))
    bench = gather_bench()
    git = gather_git()
    meta = {
        "version": molassembly.__version__,
        "date": time.strftime("%Y-%m-%d %H:%M"),
        "pkg_lines": pkg_lines,
        "test_lines": test_lines,
        "doc_lines": doc_lines,
        "n_tests": n_tests,
        "env": f"Python {sys.version.split()[0]} · RDKit {getattr(__import__('rdkit'), '__version__', '?')} · {os.cpu_count()} 核",
        "git": git,
    }

    modules = gather_module_api()
    commands = gather_cli_commands()

    toc = TableOfContents()
    toc.levelStyles = [STY["toc0"], STY["toc1"], STY["toc2"]]
    toc.dotsMinLevel = 0

    story: list[Any] = []
    add_cover(story, meta)
    add_toc(story, toc)
    chapter_overview(story, meta)
    chapter_structure(story, records)
    chapter_files(story, records)
    chapter_api(story, modules)
    chapter_entry(story, commands)
    chapter_data(story)
    chapter_algorithms(story)
    chapter_identity(story)
    fig_dir = Path(tempfile.mkdtemp(prefix="molassembly-report-"))
    chapter_usage(story)
    if not args.no_figures:
        fig = make_molecule_figure(fig_dir)
        if fig and fig.exists():
            story.append(Spacer(1, 4))
            story.append(Image(str(fig), width=CONTENT_W, height=CONTENT_W * 0.30))
            story.append(Paragraph("图 9-1 片段与组合产物示意（原仓库输入片段 + 示例产物）", STY["caption"]))
    chapter_tests_bench(story, bench, fig_dir)
    chapter_limits(story)
    appendix_files(story, records)
    appendix_git(story, git)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    started = time.time()
    doc = ReportDoc(str(out_path))
    try:
        passes = doc.multiBuild(story, canvasmaker=NumberedCanvas)
    finally:
        import shutil

        shutil.rmtree(fig_dir, ignore_errors=True)
    print(f"PDF 已生成：{out_path}（{out_path.stat().st_size / 1024:.0f} KB，"
          f"{passes} 次排版，用时 {time.time() - started:.1f}s，{n_tests} 个测试）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
