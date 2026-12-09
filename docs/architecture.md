# 架构说明

## 1. 目标与边界

`molassembly` 解决的是“从核心片段出发，按 X–H 位点逐层拼接片段、评估结构、去重并保留来源”的
化学信息学问题。它**不负责**自动生成反应条件、不执行量子化学计算（xTB 是可选外部程序）、
也不提供 Web 服务。

## 2. 分层

```
CLI / control file / scripts
            │
            ▼
应用服务层（src/molassembly/）
  ├── control.py     控制文件运行器（ControlFileRunner）
  ├── export.py      按需导出服务（ProductExporter）
  ├── assembly.py    普通双侧逐层组合引擎
  ├── symmetric.py   对称组合模式 + 自动 core 选择
  ├── pipeline.py    CSV 片段导入状态机
  └── core.py        核心候选提取
            │
            ▼
领域层
  ├── chem.py        3D 拼接、位点、键级规则、二面角
  ├── assess.py      结构评估（位阻/平面性/可合成性/评分）
  ├── fragments.py   片段库
  ├── models.py      领域数据对象
  ├── config.py      配置对象
  └── identity.py    分子身份
            │
            ▼
基础设施层
  ├── db.py          SQLite 持久化/CRUD/去重
  ├── provenance.py  组合树、逐原子来源、回放校验
  └── prep.py        3D 构象获取（ETKDG/力场/xTB）
```

## 3. 目录结构

```
molecule_assemble/
├── README.md                 项目介绍、安装、快速开始
├── pyproject.toml            src-layout 打包与 pytest 配置
├── src/
│   ├── main.py               应用入口（包装 CLI）
│   └── src/molassembly/          业务包
├── controls/                 JSON 控制文件及说明
├── scripts/                  开发/部署/辅助脚本
├── docs/                     架构、接口、使用、报告
├── tests/                    pytest 测试
└── examples/                 示例片段与配置
```

## 4. 数据流

### 4.1 片段导入

```
CSV → pipeline.FragmentIngestor
    → fragment_ingest_rows（每行状态机）
    → fragments（3D molblock + sites_json）
```

### 4.2 组合

```
control file
  → ControlFileRunner
  → 导入片段 / 构建 FragmentLibrary
  → 固定 core 或 AutoCoreSelector 自动挑选
  → run_assembly() / run_symmetric_assembly()
  → products 表（core/arm/product 节点 + 组合树 + atom_sources）
  → provenance.verify_provenance()
```

### 4.3 导出

```
products 表 → ProductExporter → SDF / CSV / PNG
```

导出是**只读、按需**的，组合阶段不生成大文件。

## 5. 两种组合模式

### 普通模式

`assembly.run_assembly` 用 Phase L / Phase R 枚举左右两侧、支持多进程、`max_states/max_products`
剪枝；每个候选都会做拼接与评估。

### 对称模式

`symmetric.run_symmetric_assembly` 只生成 C2 对称产物：

- core 必须有两个对称开放位点（单片段或两个相同片段）；
- 每层左右臂使用同一 fragment 的两个对称 attach 位点；
- 非末端层再取对称 growth 位点；
- `AutoCoreSelector` 可从片段库自动挑选单片段/双片段对称 core。

左/右臂是**独立片段副本**，允许两侧使用相同 site index，因此支持
“第一层与第二层片段之间也是双键”的结构。

## 6. 数据库

SQLite（WAL，schema v2）四张业务表：

- `runs`：一次运行的配置与统计；
- `fragments`：片段 3D 结构、位点；
- `products`：core/arm/product 节点、组合树、molblock、评估；
- `fragment_ingest_rows`：CSV 导入状态。

详细列定义见 README“数据库结构”或代码 `src/molassembly/db.py`。

## 7. 扩展点

| 需求 | 扩展位置 |
|---|---|
| 新拼接几何/键级规则 | `chem.splice_molecules` / `chem.resolve_bond_order` |
| 新评估指标 | `assess.assess_molecule` |
| 新 core 选择策略 | `symmetric.AutoCoreSelector` / `core.py` |
| 新导出格式 | `export.ProductExporter` |
| 新控制文件字段 | `control.ControlFileRunner` |
| 新 DB 表/迁移 | `db.Database._init_schema`（提升 `SCHEMA_VERSION`） |

## 8. 非目标/已知限制

- 对称模式暂不支持与 xTB 过滤同时启用；
- 全片段两层组合的组合数极大，必须用 caps 或服务器批处理；
- SQLite 单写者；大规模并行写库应分库/分批。

## 9. 环境管理（uv）

项目使用 **uv** 管理虚拟环境与依赖，`uv.lock` 锁定完整依赖图（Python 3.11）。

```bash
uv sync --group dev     # 创建 .venv，安装项目 + pytest + ruff
uv run pytest tests/ -q
uv run ruff check src/molassembly scripts
uv run molassembly --help
```

`pyproject.toml` 中 `[dependency-groups].dev` 定义开发依赖，`[tool.uv].default-groups = ["dev"]` 使默认同步包含 dev 组。若缓存目录只读，可设置 `UV_CACHE_DIR=$PWD/.uv-cache`。
