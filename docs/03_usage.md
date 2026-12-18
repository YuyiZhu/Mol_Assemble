# 03 · 使用指南：CLI 与 Python API

> **适用版本**：molassembly 0.2.0（`python3 -m molassembly.cli --version` 可查看）。
> **前置阅读**：[`README.md`](../README.md)（项目总览/快速开始）、[`02_improvement_plan.md`](./02_improvement_plan.md)（设计与配置语义）。
> **命令口径**：本文命令按当前 `cli.py` 实际实现编写；以 `python3 -m molassembly.cli <subcommand> --help` 为最终依据。
> 所有示例使用示例片段库（[`examples/`](../examples/)）与 `out/molassembly.db`，可按顺序直接复制执行。

---

## 1. 安装与自检

### 1.1 环境

| 项 | 要求 |
|---|---|
| Python | 3.11+（推荐 3.13；开发环境为 3.13.5） |
| 运行依赖 | `rdkit>=2025.9.3`、`numpy>=1.26` |
| 测试依赖 | `pytest>=8` |
| xTB（可选） | 外部程序 `xtb`（GFN2-xTB）；未安装时 `--method auto` 自动回退力场。xTB 是可选依赖，本项目不随包安装 |
| 网络 | 不需要（离线可用） |

```bash
cd molecule_assemble
python3 -c "import rdkit, numpy; print('rdkit', rdkit.__version__)"
python3 -m molassembly.cli --version
python3 -m molassembly.cli --help
```

### 1.2 安装方式

```bash
# 方式 A：源码目录内直接运行（推荐；无需安装）
python3 -m molassembly.cli --help
python3 -m molassembly --help      # 等价短入口（python -m molassembly <subcommand>）

# 方式 B：可编辑安装（获得 `molassembly` 命令入口；--no-deps 避免联网解析依赖）
python3 -m pip install -e . --no-deps
molassembly --help

# 方式 C：先构建 wheel 再安装（离线分发/离线安装；已验证可构建）
python3 -m pip wheel --no-deps .
python3 -m pip install ./molassembly-0.2.0-py3-none-any.whl --no-deps
molassembly --version
```

> 方式 B/C 需要本地已具备 `setuptools>=68` 等构建依赖；完全离线环境可直接用方式 A。

### 1.3 一键自检（demo）

```bash
python3 -m molassembly.cli demo --workdir /tmp/molassembly_demo --force
```

成功时会依次打印片段库、组合进度、数据库统计、Top5 产物、装配链/回放校验结果，并在 `/tmp/molassembly_demo/` 下生成：

```
molassembly.db            # SQLite 数据库
fragments.json            # 片段库 JSON
fragments/*.mol           # 10 个示例片段
assembly.json             # 单片段核心配置（layers=2）
assembly_two_unit_core.json  # 两片段核心配置（layers=1）
products.sdf / products.csv / products.jsonl  # 导出产物
top_product.svg           # Top 产物按片段着色的 2D 结构图
```

demo 默认 `layers=2`、`workers=auto`（`0 → min(8, CPU)`）；支持 `--layers/--workers/--max-products/--relax/--quiet`。耗时量级参见 [`04_benchmark.md`](./04_benchmark.md)（最终代码实测：4 workers 下组合约 7.8–7.9 s，4568 次拼接作业/2078 个最终产物/570 个 arm 节点；demo 全流程约 10.5 s；16 核环境）。

---

## 2. 核心概念速览

| 概念 | 说明 |
|---|---|
| 片段（fragment） | 片段库中的 3D 分子（molblock + 显式 H + 位点元数据）；`fragment_id` 稳定标识 |
| 核心（core） | 组合起点，由 1 或 2 个片段组成；`kind='core'`、`layer=0`；有 2 个开放位点 L/R |
| 臂（arm） | 组合中间态；`kind='arm'`、`layer=max(depth_l,depth_r)` |
| 产物（product） | 左右臂都到 n 层；`kind='product'`、`layer=n`、`depth_l=depth_r=n` |
| `layers=n` | **每个臂**延伸 n 个片段（总片段数 = 核心单元数 + 2n）；`n=0` 时核心本身以 identity 产物节点入库 |
| 开放位点 | 当前仍可继续成键的 X–H 位点；成键后 H 被删除、位点失效 |
| `run_id` | 一次组合运行的唯一 id；写入 `runs.config_json` 与所有节点 |
| 分子身份 | 默认完整 **InChIKey**（27 字符）为唯一键；`identity.py` 另提供完整 InChI / canonical SMILES / 连通性 / 互变异构 / MolHash / 分子式预筛等语义模式；**身份只由 2D 图 + 显式立体标签决定（计算前剔除 3D 构象与 atom map）** |
| 去重 | **仅最终产物** `kind='product'` 全局 InChIKey 唯一；`core/arm` 允许跨 run 重复（回放/审计需要）；运行内中间态去重键 = `(InChIKey, 开放位点签名)`，以保留「同一中间态从不同剩余位点继续延伸」的分支；InChIKey 为空时最终产物用 canonical SMILES 兜底去重 |

> 更严谨的语义与不变量见 [02 §1.4/§1.5](./02_improvement_plan.md#14-全局不变式所有模块共同遵守)。

---

## 3. 片段库管理

### 3.1 生成示例片段（可选）

```bash
# 生成 examples/：10 个示例片段 + fragments.json + assembly.json + assembly_two_unit_core.json
python3 scripts/make_examples.py

# 或写到指定目录
python3 scripts/make_examples.py --out /tmp/my_examples
```

示例片段来自 SMILES 经 ETKDG 确定性生成 3D（固定 seed），可随时重建。

### 3.2 导入片段

```bash
# 从 fragments.json 导入（推荐：保留 JSON 中的 fragment_id）
python3 -m molassembly.cli fragments import --db out/molassembly.db --json examples/fragments.json

# 从 .mol 目录导入（片段 id 会按「文件名 + 结构哈希」重新生成，可能与 JSON 导入不同）
python3 -m molassembly.cli fragments import --db out/molassembly.db --dir examples/fragments
```

导入行为：

- 使用 `upsert_fragment`：`fragment_id` 已存在则覆盖更新，不存在则插入；
- 输出导入数量与片段表（id/名称/SMILES/位点数/位点对称类数）；
- `--json` 与 `--dir` 至少给一个，否则退出码 2。

### 3.3 从 SMILES 构建单个片段

```bash
python3 -m molassembly.cli fragments build \
    --db out/molassembly.db \
    --name 吡啶 \
    --smiles c1ccncc1

# 自定义 fragment_id / 显式指定位点（atom_idx,h_idx 对，分号分隔）
python3 -m molassembly.cli fragments build \
    --db out/molassembly.db \
    --name 间位取代苯 \
    --smiles c1ccccc1 \
    --id manual-benzene-1 \
    --explicit-sites "0,6;3,9"
```

说明：

- 输入为 SMILES 或 2D/无 H 结构时，会**自动补显式 H 并 3D 嵌入**（ETKDG，确定性 seed）+ MMFF 优化；
- 未给 `--explicit-sites` 时按 `SiteConfig` 规则自动识别位点；
- 输出会列出识别到的位点 `(atom_idx, h_idx, element)`。

### 3.4 查看 / 删除 / 导出 / 校验片段

```bash
# 列表（表格）
python3 -m molassembly.cli fragments list --db out/molassembly.db

# 列表（JSON，脚本友好）
python3 -m molassembly.cli fragments list --db out/molassembly.db --json

# 详情（含位点表：原子/氢索引、元素、重原子度、芳香性、对称序）
python3 -m molassembly.cli fragments show --db out/molassembly.db --id frag-5904d865

# 删除（存在返回 0，不存在返回 1）
python3 -m molassembly.cli fragments delete --db out/molassembly.db --id frag-5904d865

# 注册表导出（DB → fragments.json，import 的反向操作）
python3 -m molassembly.cli fragments export --db out/molassembly.db --out out/fragments.json
python3 -m molassembly.cli fragments export --db out/molassembly.db --out out/frags_benzene.json --ids frag-5904d865

# 可用性校验（组分/3D/位点数/能否作核心·内层·端基）；--strict 有问题时退出码 1
python3 -m molassembly.cli fragments validate --db out/molassembly.db
python3 -m molassembly.cli fragments validate --db out/molassembly.db --json --strict
```

> `fragments list` 表格新增 `3D(method/energy)` 列（如 `ff / -12.3` 或 `xtb / -15.1`），`fragments show` 展示 `props["prep"]` 元数据（method/力场/能量/xTB 版本/generated_at）；`fragments list --json` 中字段为 `prep`。

### 3.5 片段 JSON 结构

`examples/fragments.json` 结构为 `{"fragments": [record, ...]}`，单条记录字段与 `FragmentSpec` 对应：

```json
{
  "fragment_id": "frag-5904d865",
  "name": "苯",
  "molblock": "...V2000 molblock（3D，显式 H）...",
  "smiles": "c1ccccc1",
  "inchi_key": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
  "formula": "C6H6",
  "n_atoms": 12,
  "n_heavy_atoms": 6,
  "sites": [
    {"atom_idx": 0, "h_idx": 6, "element": "C", "heavy_degree": 2, "aromatic": true, "symmetry_rank": 0}
  ],
  "source": "examples:c1ccccc1",
  "props": {}
}
```

> 位点 `atom_idx/h_idx` 都是**片段分子内 0-based 索引**。片段入库后其 `molblock` 应视为**不可变**（见 [02 §2.2](./02_improvement_plan.md#22-表结构与-dbpy-实际-ddl-对齐)）。

### 3.6 结合位点与键级规则（碳位点 / 1H-2H）

当前项目偶联化学规则：

1. **仅碳原子**可作 X–H 结合位点；N–H/O–H/S–H 等不计入；
2. **甲基（CH3）不作为位点**（`fragments ingest`/`fragments build` 默认排除）；
2c. **乙基上的 CH2（R–CH2–CH3）不作为位点**（`chem.is_ethyl_ch2`，site 识别与 splice 双重拒绝）；
3. 新键键级由两个位点的**显式 H 数**自动决定：
   - 两个位点都是 **1H** → **单键**；
   - 两个位点都是 **2H** → **双键**（额外要求两个位点碳均为**饱和 C**：成键前只连单键；=CH2 等不饱和 2H 碳不作为位点）；
   - 1H + 2H（或其它组合）→ **不成键**（同一 splice 内；splice 失败并计入 `splice_fail`）。

> **注意**："1H+2H 不成键"只约束**同一个新键**的两个位点；core/中间体的**左右两侧是独立新键**，可以一侧单键、另一侧双键（例如左侧 1H 端基 → 单键，右侧 2H 端基 → 双键），不要求整个产物所有新键同型。

相关 CLI：

```bash
# CSV 导入默认只保留 C 位点、排除甲基；可显式覆盖
python3 -m molassembly.cli fragments ingest --db out/m.db --csv frag.csv   --site-elements C                 # 默认值；可设为 C,N,O,S
#  --include-methyl-sites            # 默认关闭

python3 -m molassembly.cli fragments build --db out/m.db --name 苯 --smiles c1ccccc1   --site-elements C

# 核心左右臂开放位点序号（sites 列表序号）；例如选两个 2H 位点做双键核心
python3 -m molassembly.cli assembly run --db out/m.db   --core-units 20 --core-open-sites 1,2 --layers 2
```

自动化行为：

- `chem.find_coupling_sites` 仍按 `SiteConfig` 识别；CSV 流水线/`fragments build` 默认使用 `SiteConfig(elements=("C",), include_methyl=False)`；
- `chem.splice_molecules` 内部调用 `resolve_bond_order`：只允许碳、非甲基、H 数匹配的位点对；双键还要求饱和 C，删除每个位点的两个 H，默认键长 1.34 Å；
- `find_coupling_sites` 会跳过不饱和 2H 碳（如末端 =CH2），避免生成累积双键产物；
- `SpliceConfig.bond_type` 默认 **0=auto**；显式 1/2 与 H 数规则冲突时 splice 失败；
- `SiteSpec.h_count` 记录位点显式 H 数（1/2）；
- `--assess-intermediates` 同样适用于新生成的单/双键产物。

### 3.7 CSV 片段批量导入、增量去重与 3D 优化



当片段以 CSV 分批提供（只有 `smiles`，没有 3D/几何信息）时使用 `fragments ingest`：逐行进入状态机（接收→校验→去重→3D 获取/优化→入库），并把逐行状态与迁移历史写入 DB 的 `fragment_ingest_rows`（schema v2）。

#### CSV 格式

```csv
name,smiles
苯,c1ccccc1
吡啶,c1ccncc1
```

- **必需**：`smiles` 列（列名可用 `--smiles-col` 指定；别名 `smiles/smi/canonical_smiles`）；
- **可选**：`name` 列（显示名，可用 `--name-col` 指定）；CSV 的 `id` 列默认不参与 `fragment_id`/`name`；没有 name 列时 name 为空；要使用自定义 `fragment_id` 需显式 `--id-col`，否则自动生成 12 位 UUID；
- 空 `smiles` 行忽略；分隔符自动识别（CSV/TSV）；`examples/fragments.csv`（8 个片段）与 `examples/fragments_batch2.csv`（1 重复 + 2 新片段，用于演示跨批去重）可直接使用。

#### 导入命令

```bash
# 第一批
python3 -m molassembly.cli fragments ingest --db out/molassembly.db --csv examples/fragments.csv

# 第二批（1 个重复 + 2 个新片段；重复按完整 InChIKey 判定为 DUPLICATE）
python3 -m molassembly.cli fragments ingest --db out/molassembly.db --csv examples/fragments_batch2.csv

# 常用选项（完整参数以 fragments ingest --help 为准）
python3 -m molassembly.cli fragments ingest \
    --db out/molassembly.db \
    --csv examples/fragments.csv \
    --method auto \
    --ff MMFF \
    --workers 4 \
    --dry-run \
    --overwrite \
    --limit 10 \
    --report-json out/ingest_report.json \
    --fail-on-error \
    --quiet

| 参数 | 说明 |
|---|---|
| `--method {auto,ff,xtb,none}` | 3D 优化方法（默认 auto：xTB 可用则用，否则力场） |
| `--ff {MMFF,UFF}` | 力场（默认 MMFF；无参数自动退 UFF） |
| `--workers N` | 3D 优化并行进程数（0=自动） |
| `--dry-run` | 只演练状态机，不写 fragments 表（行状态 SKIPPED） |
| `--overwrite` | 重复片段用本次 3D 覆盖旧记录 |
| `--limit N` | 只处理前 N 行（调试） |
| `--report-json PATH` | 导入报告 JSON 输出路径 |
| `--fail-on-error` | 存在 FAILED 行时退出码 1 |
| `--quiet` | 不打印逐行进度 |

# 处理历史：查看某次导入的逐行状态（READY/DUPLICATE/FAILED/SKIPPED）与迁移历史
python3 -m molassembly.cli fragments ingest-log --db out/molassembly.db --run-id <run_id>
python3 -m molassembly.cli fragments ingest-log --db out/molassembly.db --run-id <run_id> --state DUPLICATE --json
```

| 状态 | 含义 |
|---|---|
| `RECEIVED` / `VALIDATED` | 已读入 / SMILES 可解析且可算 InChIKey |
| `DUPLICATE` | 与库中已有片段或本批已有片段同 InChIKey（终态；`--overwrite` 时仍会覆盖 3D） |
| `PREPARING` / `READY` / `FAILED` | 生成/优化 3D 中 / 已入库 / 某步失败（`error` 记录原因） |
| `SKIPPED` | `--dry-run` 演练（不写 fragments 表） |

> 去重口径：**片段身份 = 完整 InChIKey**（`fragments.inchi_key`），跨批/批内均去重；与组合产物（`kind='product'`）的去重口径一致。

#### xTB 依赖（可选）

- `--method auto`（默认）：检测到外部 `xtb` 可执行文件则做 GFN2-xTB 优化，否则**回退力场**（本机未装 xTB 时即走力场）；
- `--method ff`：只做 ETKDG + 力场优化（MMFF94，无参数退 UFF），记录 kcal/mol；
- `--method xtb`：做 xTB；不可用/失败时默认回退力场，`--require-xtb` 时该行记为 FAILED（生产环境强制 xTB）；
- 可配 `--xtb-bin` / `--xtb-gfn` / `--xtb-args`（如 `"--alpb water"`）；xTB 版本与能量写入 `fragments.props_json["prep"]`。

---

## 4. 建库与运行记录

### 4.1 初始化数据库

```bash
python3 -m molassembly.cli init-db --db out/molassembly.db
```

- 幂等：已存在且 schema 版本匹配时直接打开；
- 自动创建父目录；
- SQLite 设置：`journal_mode=WAL`、`synchronous=NORMAL`、`foreign_keys=ON`、`busy_timeout=30000`；
- 输出初始统计（节点/片段/运行数）。

### 4.2 运行记录

```bash
# 最近运行列表（run_id/status/开始时间/最终产物数/拼接作业数/耗时）
python3 -m molassembly.cli runs list --db out/molassembly.db --limit 10

# 单次运行详情（JSON：config 快照、stats、时间）
python3 -m molassembly.cli runs show --db out/molassembly.db --run-id <run_id>
```

`runs.config_json` 保存本次运行的完整 `AssemblyConfig`，可用于复现与对比。

---

## 5. 组合运行

### 5.1 配置方式一：JSON 配置文件

```bash
python3 -m molassembly.cli assembly run --db out/molassembly.db --config examples/assembly.json
```

单片段核心示例（`examples/assembly.json`）：

```json
{
  "core": { "core_id": "demo-core", "units": ["frag-5904d865"] },
  "layers": 2,
  "fragment_ids": ["frag-5904d865", "frag-4eeeb91f", "frag-6fc03e72", "frag-3b858c28"],
  "n_workers": 0,
  "chunk_size": 32,
  "assess": { "relax": false }
}
```

两片段核心示例（`examples/assembly_two_unit_core.json`，核心先由两个片段拼成，再各臂延伸 1 层）：

```json
{
  "core": {
    "core_id": "two-unit-core",
    "units": ["frag-4eeeb91f", "frag-6fc03e72"],
    "joins": [[0, 0]]
  },
  "layers": 1,
  "fragment_ids": ["frag-5904d865", "frag-4eeeb91f", "frag-6fc03e72", "frag-3b858c28"],
  "n_workers": 0
}
```

字段完整说明见 [02 §6](./02_improvement_plan.md#6-配置参考molassemblyconfigpy已实现)。常用语义：

| 字段 | 说明 |
|---|---|
| `core.units` | 1 或 2 个片段 id |
| `core.joins` | 2 片段时 `[(A 的位点序号, B 的位点序号)]` |
| `core.open_sites` | 左右臂开放位点序号 `[L, R]`；缺省自动（对称类代表 + 最远位点） |
| `layers` | 每臂层数 n（总片段数 = 核心单元数 + 2n） |
| `fragment_ids` | 参与组合的片段白名单；缺省 = 库中全部 |
| `min_inner_sites` | 内层片段最少位点数（默认 2） |
| `growth_site_strategy` | `farthest`/`first`/`all`；`farthest` = **拓扑距离（BFS 键数）最远** + 对称序/原子索引确定性打破并列（与构象细节无关） |
| `max_products` / `max_states_per_layer` | 规模上限（截断会标记 `truncated`） |
| `n_workers` / `chunk_size` | 进程数（0=自动）/ 并行 chunk 大小 |
| `dedupe_against_db` | 最终产物与 DB 去重（默认 true） |
| `assess_intermediates` | 默认只评估最终产物；true 时 **core + arm** 也并行评估并入库（arm status=pass/warn/reject；core 保留 core 状态但写 assessment），`stats.assessed` 计入中间态；CLI：`--assess-intermediates` |
| `symmetric` | 默认 false；true 时只枚举 C2 对称产物（CORE 对称位点 + 两臂相同 fragment/对称位点） |
| `xtb_filter` | 默认关闭；启用时每步 splice 后 `xtb --opt --gfn 1` 优化，并用连接位点二面角过滤（默认 60°）；字段 `enabled/xtb_bin/gfn/max_dihedral_deg/timeout_sec/require_xtb` |
| `store_intermediates` | **`layers>0` 时必须为 true**（线性链父节点/回放依赖中间态入库；false 会被拒绝运行；`layers=0` 无中间态可存） |
| `store_rejected` | 是否把 reject 产物也入库（默认 false，作用于最终产物） |
| `assess.relax` 等 | 评估/松弛参数 |

> `site`/`seed`/`allow_multisite_atom`/`remove_h`/`rigid_align` 已不是 assembly JSON 字段（旧 JSON 中的这些键会被静默忽略）；`SiteConfig` 仅用于构建 `FragmentLibrary`/片段入库，片段 3D 生成 seed 属于 `FragmentLibrary(seed=0xF00D)`。

### 5.2 配置方式二：命令行参数

```bash
# 单片段核心
python3 -m molassembly.cli assembly run --db out/molassembly.db \
    --fragments examples/fragments.json \
    --core-units frag-5904d865 \
    --fragment-ids frag-5904d865,frag-4eeeb91f,frag-6fc03e72,frag-3b858c28 \
    --layers 2 \
    --workers 8 \
    --max-products 5000

# 两片段核心：先拼核心（位点序号 0,0），再各臂延伸 1 层
python3 -m molassembly.cli assembly run --db out/molassembly.db \
    --fragments examples/fragments.json \
    --core-units frag-4eeeb91f,frag-6fc03e72 --core-joins "0,0" \
    --layers 1

# 自动核心：从片段库按策略选核心并直接组合
python3 -m molassembly.cli assembly run --db out/molassembly.db \
    --core-units auto --auto-core-strategy most-rings --layers 2
```

| 参数 | 说明 |
|---|---|
| `--config PATH` | 读取 JSON 配置 |
| `--fragments PATH` | 片段库 JSON；不传则从 DB 读取 |
| `--fragments-dir DIR` | 片段 .mol 目录 |
| `--core-units id[,id]` | 核心片段（1 或 2 个）；传 `auto` 从片段库自动选择（见 §5.5） |
| `--auto-core-strategy ...` | `--core-units auto` 时的策略：`auto/most-sites/most-rings/smallest` 或 `name:<子串>`/`fragment:<id>` |
| `--core-joins "i,j"` | 两片段核心的拼接位点序号 |
| `--layers N` | 每臂延伸层数（默认 2） |
| `--fragment-ids a,b,c` | 参与组合的片段白名单 |
| `--workers N` | 进程数（0=自动） |
| `--max-products N` | 最终产物上限 |
| `--max-states N` | 每层中间态上限 |
| `--growth-strategy {farthest,first,all}` | 延伸位点策略（`farthest` = 拓扑距离最远 + 确定性 tie-break） |
| `--torsion-samples N` | 新键轴二面角采样数（0/1 关闭；默认 24） |
| `--relax` | 评估时做局部 MMFF 松弛 |
| `--symmetric` | 对称组合：CORE 对称位点 + 两臂相同 fragment 的对称位点逐层生长 |
| `--xtb-opt` | 每次 splice 后用 `xtb --opt --gfn 1` 优化，并过滤连接位点二面角超阈值的分支 |
| `--xtb-bin` / `--xtb-gfn` / `--xtb-dihedral-max` / `--xtb-timeout` | xTB 可执行文件 / GFN 版本（默认 1）/ 二面角阈值（默认 60°）/ 单次超时（默认 600 s） |
| `--assess-intermediates` | 开启 core 与每层 arm 中间态评估（默认只评估最终产物） |
| `--quiet` | 不打印进度 |

**配置优先级**：给 `--config` 时先加载 JSON，然后**命令行显式给出的** `--layers/--workers/--fragment-ids/--max-products/--max-states/--growth-strategy/--torsion-samples/--relax/--assess-intermediates` 覆盖配置对应字段；`--core-units/--core-joins` 只在没有 `--config` 时用于构造核心。两者混用时以 `--config` 的核心为准。

### 5.3 进度与结果

运行中（未加 `--quiet`）会打印：

```
[运行] run_id=... layers=... 片段数=... workers=...
  Phase L depth=1/2 候选作业=... 唯一状态=... elapsed=...s
  Phase R depth=1/2 ...
[完成] 耗时=...s 拼接作业=... 评估=... 最终产物=... 拒绝=... 去重(库)=...
```

结束后打印 `run_id`、统计 JSON（`splice_jobs/splice_ok/splice_fail/dedupe_in_run/dedupe_db/assessed/rejected/inserted/duplicates/final_products/elapsed_sec/...`）以及若干最终产物 id。完整统计可用 `runs show --run-id <id>` 查看。

### 5.4 失败与重跑

- 核心构建失败（片段缺失、位点不足、拼接失败）→ 整次运行失败（退出码 1）；
- 单个候选拼接失败/评估异常 → 跳过并计数，不中断；
- 重跑同一配置时，最终产物依赖 DB 去重（`dedupe_against_db`）避免重复；`core/arm` 中间态按设计允许跨 run 重复；
- 当前未实现断点续跑（checkpoint/resume）：大任务建议先用 `--max-states/--max-products` 控制规模，或按层分批。

---

### 5.5 自动核心（core suggest / core extract / `--core-units auto`）

没有单独 core 配置时，可从片段库自动提取核心：硬条件 **至少 2 个 X–H 位点**，再按策略排序。

```bash
# 推荐候选（表：位点数/对称类/环/可旋转键/评分/理由）；--json 输出机器可读
python3 -m molassembly.cli core suggest --db out/molassembly.db --top 10
python3 -m molassembly.cli core suggest --db out/molassembly.db --strategy most-rings --json

# 生成可直接 assembly 的配置 JSON（单片段核心）
python3 -m molassembly.cli core extract --db out/molassembly.db --out out/core.json --layers 2
python3 -m molassembly.cli core extract --db out/molassembly.db --out out/core.json \
    --strategy most-sites --fragment-ids all --core-id my-core

# 用自动核心直接组合
python3 -m molassembly.cli assembly run --db out/molassembly.db --config out/core.json
python3 -m molassembly.cli assembly run --db out/molassembly.db --core-units auto --auto-core-strategy auto
```

| 策略 | 规则 |
|---|---|
| `auto`（默认） | 综合评分（位点数 + 对称类 + 芳香环 + 环数 − 可旋转键 − 规模惩罚） |
| `most-sites` | 位点数优先 |
| `most-rings` | 芳香/稠环优先 |
| `smallest` | 分子量最小 |
| `name:<子串>` / `fragment:<id>` | 人工指定（`--strategy` / `--auto-core-strategy` 均可） |

> `core extract` 输出的 JSON 与手写 assembly 配置格式一致（`core.units/layers/fragment_ids/core_id`），可直接 `assembly run --config`。无合格候选时命令以清晰报错退出（退出码 1）。详见 [docs/06_csv_pipeline.md](./06_csv_pipeline.md)。

---

### 5.6 每步拼接后的 xTB 优化与连接位点二面角过滤（可选）

需求：每次组合片段后，用 `xtb --opt --gfn 1` 优化当前分子，检查新键连接位点的二面角；超过阈值（默认 60°）就认为该片段不适合在这个位点，丢弃该分支、继续尝试其他片段。

```bash
python3 -m molassembly.cli assembly run --db out/m.db \
  --core-units 20 --core-open-sites 0,1 --fragment-ids 1,2,4,5,6,10,19,29,33,42,43 \
  --layers 1 --workers 4 --max-products 200 \
  --xtb-opt --xtb-bin /path/to/xtb --xtb-gfn 1 --xtb-dihedral-max 60
```

- 实现位置：`assembly._worker_splice_chunk`；每次成功 splice 后调用 `prep.optimize_with_xtb()`，
  再用 `chem.junction_dihedral()` 计算二面角（环状砌块用两侧环平面法向夹角；非环用绕新键四原子二面角，折叠到 0–90°）。
- 通过的分支会**采用 xTB 优化后的 3D 坐标**进入下一层；被拒绝的分支不进入状态池。
- `stats` 新增：`xtb_opt`（通过并优化的 splice 数）、`xtb_rejected`（二面角超阈值）、`xtb_fail`（xTB 运行/几何更新失败）。
- 两片段 core 的拼接也会执行一次同样的 xTB + 二面角过滤。
- xTB 是外部程序：启用前必须安装并确认 `xtb --version`；本机目前未安装，因此全部既有 run 都没有真实 xTB。
- **成本警告**：每个 splice 都启动一次 xTB（GFN1 优化通常 ~0.1–数秒），大库两层组合是数万次 splice，
  全量会非常慢；建议配合 `--fragment-ids` / `--max-states` / `--max-products` / `--workers` 使用，或先用小规模验证。

### 5.7 对称组合模式（`--symmetric`）

用户设定：CORE（1 个或 2 个片段）取有对称性的；两条臂用**相同 fragment**，
从 CORE 的两个对称位点接入；下一层再从上一层 fragment 的对称位点继续。

```bash
# CORE 片段 38 有两个对称 2H 位点；片段 10/19 也有对称位点对
python3 -m molassembly.cli assembly run --db runs/symmetric_demo/sym2.db \
  --core-units 38 --fragment-ids 10,19 --layers 1 --symmetric --workers 4
```

- CORE：单片段需有 2 个 symmetry_rank 相同的位点；两片段 core 要求两个单元是**同一个 fragment**，
  且两个开放位点对称（可用 `core.open_sites` 指定，否则从 build_core 可用位点搜索对称对）。
- 生长：每层选 1 个 fragment；左右臂分别使用该 fragment 的两个对称 attach 位点；非末端层再取两个对称
  growth 位点；只产生 C2 对称产物。
- 与普通模式同样写 core/arm/product 节点与逐原子来源；`trace --verify` 可回放（实测 core=38 + 片段 10/19 的 2 个产物校验通过）。
- `max_states_per_layer` 限制计划数，`max_products` 限制产物数。
- 当前**不支持与 `xtb_filter` 同时启用**（会明确报错）；如需组合，可两阶段执行或后续扩展。

## 6. 产物查询

### 6.1 列表

```bash
# 默认：kind=product、limit=20
python3 -m molassembly.cli products list --db out/molassembly.db

# 按层 / 分数 / 状态 / 分子式 / InChIKey 过滤
python3 -m molassembly.cli products list --db out/molassembly.db --layer 2 --min-score 0.7
python3 -m molassembly.cli products list --db out/molassembly.db --status warn
python3 -m molassembly.cli products list --db out/molassembly.db --formula C18H14
python3 -m molassembly.cli products list --db out/molassembly.db --inchi-key UHOVQNZJYSORNB-UHFFFAOYSA-N

# 排序/分页/JSON
python3 -m molassembly.cli products list --db out/molassembly.db \
    --order-by score_total --descending --limit 50 --offset 0
python3 -m molassembly.cli products list --db out/molassembly.db --json
```

参数要点：`--kind {product,arm,core}`（默认 product）、`--status {pass,warn,reject,intermediate,core}`、`--min-score/--max-score`、`--order-by`（白名单字段，如 `product_id/layer/score_total/mw`）、`--descending`。

### 6.2 详情

```bash
python3 -m molassembly.cli products show --db out/molassembly.db --id 540
python3 -m molassembly.cli products show --db out/molassembly.db --id 540 --json
```

详情包含：`product_id/run_id/kind/layer/depth_l/depth_r/parent_id/fragment_id/seed_fragment_ids/smiles/inchi_key/formula/mw/n_atoms/status/assessment/atom_sources/open_sites`。

### 6.3 状态更新与删除

```bash
# 手动标记状态（仅 status 字段）
python3 -m molassembly.cli products update --db out/molassembly.db --id 540 --status warn

# 删除节点（默认级联删除所有后代，返回删除节点数）
python3 -m molassembly.cli products delete --db out/molassembly.db --id 540

# 只删除该节点（不级联；可能留下孤儿 parent_id 引用，谨慎使用）
python3 -m molassembly.cli products delete --db out/molassembly.db --id 540 --no-cascade
```

### 6.4 数据库统计

```bash
python3 -m molassembly.cli stats --db out/molassembly.db
python3 -m molassembly.cli stats --db out/molassembly.db --json
```

统计项：节点总数、片段数、运行数、按 kind/status/layer 分布、最高分、平均分，以及最近运行表。

> 片段级筛选：DB API 支持 `list_products(fragment_id=...)`（匹配**该节点自身接入的片段**）；CLI `products list` 暂未暴露 `--fragment-id`，可用 Python API（见 §8）。

---

## 7. 追溯、回放校验与导出

### 7.1 追溯

```bash
# 装配链（root core → 各层 arm → product），含每个节点的位点/来源片段/分数
python3 -m molassembly.cli trace --db out/molassembly.db --id 540

# 追溯产物中某个原子的来源片段/片段内原子
python3 -m molassembly.cli trace --db out/molassembly.db --id 540 --atom 5

# 以该节点为根的装配树（后代）
python3 -m molassembly.cli trace --db out/molassembly.db --id 540 --tree --max-depth 6
```

### 7.2 回放重建强校验

```bash
python3 -m molassembly.cli trace --db out/molassembly.db --id 540 --verify
```

`--verify` 从核心出发，按库内记录的位点与片段**重放全部拼接**，逐节点校验：

- 能否成功拼接；
- `InChIKey` 是否与库内一致；
- 最终产物 `InChIKey` 是否一致；
- 原子数/原子来源长度是否一致（`verify_provenance` 沿链累积校验逐原子来源）。

校验失败通常意味着装配链/原子映射损坏，或**片段库中该片段结构已改变**（片段不可变约定被破坏），而不是回放工具本身的问题。

### 7.3 单产物导出到 SDF

```bash
python3 -m molassembly.cli trace --db out/molassembly.db --id 540 --sdf out/mol.sdf
```

> `--sdf` 会把该产物（含 provenance 属性）单独写成 SDF（内部走 `provenance.export_sdf_records(records, path)`，不依赖 DB filters）；导出的 SDF 带按片段编号的 atom map 与 `atom_sources_rle` 属性，可被 RDKit 读回，且 `molassembly dedupe --mol out/mol.sdf` 能正确识别其身份。若只想批量导出，用 §7.4 的 `export`。

### 7.4 导出

```bash
# SDF：结构 + provenance 属性 + 按片段着色的 atom map（默认只导最终产物）
python3 -m molassembly.cli export --db out/molassembly.db --format sdf --out out/products.sdf

# CSV：摘要表（不含坐标）
python3 -m molassembly.cli export --db out/molassembly.db --format csv --out out/products.csv

# JSONL：逐行完整记录（默认不含 molblock；--include-molblock 可包含）
python3 -m molassembly.cli export --db out/molassembly.db --format jsonl --out out/products.jsonl

# 过滤：层/状态/分数；--kind all 可包含 core/arm 中间态
python3 -m molassembly.cli export --db out/molassembly.db --format sdf --out out/top.sdf \
    --kind product --layer 2 --min-score 0.7
python3 -m molassembly.cli export --db out/molassembly.db --format jsonl --out out/all.jsonl \
    --kind all --include-molblock
```

导出内容约定：

- **SDF**：每个节点一条记录；分子级属性包含 `product_id/name/smiles/inchi_key/formula/layer/kind/status/score_total/scores/flags/fragment_ids/lineage_ids/atom_sources_rle/generation_method`；`--no-atom-maps` 可关闭按片段着色的 atom map 编号；
- **CSV**：`product_id,run_id,kind,layer,depth_l,depth_r,parent_id,fragment_id,smiles,inchi_key,formula,n_atoms,n_heavy_atoms,mw,status,score_total,flags,fragment_ids`；
- **JSONL**：完整 `ProductRecord` 字段；`--include-molblock` 时包含 3D molblock；
- `export` **默认只导最终产物**；显式 `--kind all` 或无 kind 过滤（Python API）才包含中间态。

---

## 8. Python API 速查

### 8.1 片段库

```python
from molassembly.fragments import FragmentLibrary

lib_json = FragmentLibrary.from_json("examples/fragments.json")
lib_dir = FragmentLibrary.from_directory("examples/fragments")     # .mol 目录
lib = FragmentLibrary()
lib.add_from_smiles("吡啶", "c1ccncc1")
lib.add("自定义", "path/to/mol.mol")   # 也接受 Chem.Mol / molblock 字符串
```

### 8.2 数据库 CRUD

```python
from molassembly.db import Database

with Database("out/molassembly.db") as db:
    # 片段
    for frag in lib_json:
        db.upsert_fragment(frag)
    frag = db.get_fragment("frag-5904d865")

    # 运行记录
    runs = db.list_runs(limit=5)
    run = db.get_run(runs[0]["run_id"])

    # CSV 流水线：片段去重 + 导入状态（schema v2）
    db.find_fragment_by_inchi_key("UHOVQNZJYSORNB-UHFFFAOYSA-N")
    db.existing_fragment_inchi_keys(["UHOVQNZJYSORNB-UHFFFAOYSA-N"])
    db.list_ingest_rows(run_id="<ingest_run_id>", state="READY")
    db.ingest_row_stats("<ingest_run_id>")

    # 产物查询（DB API 支持 fragment_id / run_id / parent_id 等过滤）
    products = db.list_products(kind="product", layer=2, min_score=0.7,
                                order_by="score_total", descending=True, limit=10)
    n = db.count_products(kind="product")
    children = db.get_children(540)
    chain = db.get_ancestors(540)          # root-first，不含自身
    stats = db.stats()
```

### 8.3 运行组合

```python
from molassembly.assembly import run_assembly
from molassembly.config import load_assembly_config
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary

lib = FragmentLibrary.from_json("examples/fragments.json")
cfg = load_assembly_config("examples/assembly.json")
cfg.n_workers = 4
cfg.max_products = 5000

with Database("out/molassembly.db") as db:
    result = run_assembly(db, lib, cfg)
    print(result.run_id, result.ok, result.stats["final_products"], len(result.final_product_ids))
```

### 8.4 追溯/回放/导出

```python
from molassembly.db import Database
from molassembly import provenance

lib = FragmentLibrary.from_json("examples/fragments.json")
with Database("out/molassembly.db") as db:
    products = db.list_products(kind="product", limit=1)
    if products:
        pid = products[0].product_id
        print(provenance.format_lineage(db, pid, lib))          # 装配链文本
        print(provenance.trace_atom(db, pid, 0))                # 原子 0 的来源
        print(provenance.verify_provenance(db, lib, pid))       # 逐原子来源校验
        rep = provenance.replay_product(db, lib, pid)           # 从 core 重放
        print(rep.ok, rep.final_inchi_key, rep.error)

    # 导出（filters 与 db.list_products 一致；默认导最终产物）
    provenance.export_sdf(db, "out/products.sdf")
    provenance.export_csv(db, "out/products.csv")
    provenance.export_jsonl(db, "out/products.jsonl", include_molblock=False)
    # 只导某次运行/某层/某片段：传 filters
    provenance.export_csv(db, "out/run.csv", filters={"run_id": "20261130-022330-a9944b"})
    # 单条/自定义记录集合导出（不依赖 DB filters）
    provenance.export_sdf_records(products, "out/one.sdf")
```

### 8.5 直接使用单步拼接原语

```python
from molassembly import chem
from molassembly.models import SiteRef

a = chem.load_molblock(frag_a.molblock)   # 或 chem.load_mol("path/to.mol")
b = chem.load_molblock(frag_b.molblock)
sa, sb = frag_a.sites[0], frag_b.sites[0]

res = chem.splice_molecules(
    a, SiteRef(sa.atom_idx, sa.h_idx),
    b, SiteRef(sb.atom_idx, sb.h_idx),
)
if res.ok:
    print(res.inchi_key, res.formula, res.junction.bond_length)
    print("原子映射条目:", len(res.merged_to_final), "删除的 H:", res.deleted_merged)
else:
    print("拼接失败:", res.error)
```

> `splice_molecules` 是纯函数：不修改入参、失败返回 `ok=False` 的 `SpliceResult` 而不是抛异常；`merged_to_final` 可用于自建原子溯源。

### 8.6 多套唯一标识（`identity`）

```python
from molassembly import identity
from rdkit import Chem

mol = Chem.MolFromSmiles("c1ccccc1")

print(identity.DEDUPE_MODES)                    # 7 种语义模式及说明
print(identity.inchi_key(mol))                  # 默认去重键（27 字符）
print(identity.inchi_string(mol))               # 完整 InChI
print(identity.dedupe_key(mol, "connectivity")) # 去立体+去同位素后的 canonical SMILES
print(identity.same_molecule(
    mol, Chem.MolFromSmiles("C1=CC=CC=C1"), mode="inchi_key"
))  # True
print(identity.identity_keys(mol))              # 一次算出 InChI/InChIKey/SMILES/连通性/互变异构/MolHash 家族/分子式
print(identity.describe(mol))                   # formula/n_atoms/exact_mass/mw/net_charge
```

> 语义模式：`inchi_key`（默认）、`inchi`、`smiles`、`connectivity`、`tautomer`、`molhash_tautomer`、`formula`（仅预筛）。所有函数对非法输入尽量返回空串而不抛异常；身份计算前会剔除 3D 构象与 atom map（只由 2D 图 + 显式立体标签决定）。详见 [docs/05_molecule_identity.md](./05_molecule_identity.md)。

### 8.7 CSV 提供流水线 / 3D 优化 / 核心自动提取

```python
from molassembly.config import IngestConfig, PrepConfig
from molassembly.pipeline import FragmentIngestor, ingest_csv, read_smiles_csv
from molassembly import prep, core

# 1) 配置并执行 CSV 导入（等价 fragments ingest）
ingest_cfg = IngestConfig(
    smiles_col="smiles",
    name_col="name",
    prep=PrepConfig(method="auto", ff="MMFF", n_workers=2),
)
report = ingest_csv(db, "examples/fragments.csv", ingest_cfg)
print(report.run_id, report.added, report.duplicates, report.failed, report.summary())

# 或显式构造执行器（复用片段库/进度回调）
ingestor = FragmentIngestor(db, ingest_cfg)
report2 = ingestor.run("examples/fragments_batch2.csv")
rows = read_smiles_csv("examples/fragments.csv", ingest_cfg)  # [{row_index,name,smiles,...}]

# 2) 片段 3D 获取/优化（单条/批量）
res = prep.prepare_from_smiles("c1ccccc1", PrepConfig(method="ff", ff="MMFF"))
print(res.ok, res.method, res.ff, res.energy, res.inchi_key)
results = prep.prepare_many(["c1ccccc1", "c1ccncc1"], PrepConfig(method="ff", n_workers=2))
print(prep.xtb_available(), prep.xtb_version())   # xTB 为可选外部依赖

# 3) 核心自动提取
frags = db.list_fragments(limit=None)
candidates = core.rank_core_candidates(frags, strategy="auto", top=5)
best = core.pick_core(frags, strategy="most-rings")
cfg_dict = core.build_core_config(best, fragment_ids=None, layers=2)   # dict
core.write_core_config(best, "out/core.json", layers=2)               # 写 JSON 文件
```

> `prepare_*` 返回 `PrepResult`（ok/molblock/method/ff/energy/xtb_energy/error 等）；`IngestReport` 汇总 `added/duplicates/failed/skipped`；`CoreCandidate` 含位点数/对称类/环/可旋转键/评分/理由。所有 API 与 CLI 共享配置对象，行为一致。

---

## 9. 单分子评估与去重检查

### 9.1 评估单个分子（不写库）

```bash
# 用 SMILES（自动补 H + 3D 嵌入）
python3 -m molassembly.cli assess --smiles "c1ccc(-c2ccncc2)cc1"

# 用 mol 文件 / molblock 文件
python3 -m molassembly.cli assess --mol some.mol
python3 -m molassembly.cli assess --molblock some.molblock

# 开启可选 MMFF 局部松弛 / JSON 输出
python3 -m molassembly.cli assess --smiles "c1ccc(-c2ccncc2)cc1" --relax --json
```

输出：`status`（pass/warn/reject）、`scores`（validity/steric/planarity/synth/total）、`flags`、`hard_failures`、全部 `metrics`。评估语义见 [02 §3](./02_improvement_plan.md#3-需求-2结构合理性--可合成性--位阻--平面性评估)。

### 9.2 去重检查

```bash
python3 -m molassembly.cli dedupe --db out/molassembly.db --smiles "c1ccc(-c2ccncc2)cc1"
python3 -m molassembly.cli dedupe --db out/molassembly.db --mol some.mol --json
```

退出码：**找到返回 0，未找到返回 1**（便于脚本判断）；参数缺失返回 2。注意：`dedupe` 查询的是 **`products` 表（装配节点，含 core/arm/product 所有 kind）**，不含 `fragments` 片段库；片段结构查重请用 `fragments list/show`（或 DB `get_fragment`/`fragments.inchi_key` 索引）。

### 9.3 多套唯一标识 / 多语义去重键（`identify`）

```bash
# 输出分子描述 + 多套标识（InChI/InChIKey/SMILES/去立体/去同位素/连通性/互变异构/MolHash 家族/分子式）
python3 -m molassembly identify --smiles "c1ccccc1"
python3 -m molassembly identify --smiles "c1ccccc1" --json

# 只输出某个语义模式下的去重键（空键时退出码 1）
python3 -m molassembly identify --smiles "c1ccccc1" --mode inchi_key
python3 -m molassembly identify --smiles "c1ccccc1" --mode connectivity

# 两种分子按全部语义模式对比是否“同一分子”
python3 -m molassembly identify --smiles "c1ccccc1" --compare-smiles "C1=CC=CC=C1"
python3 -m molassembly identify --mol some.mol --compare-mol other.mol --json
```

输出要点：`describe`（formula/n_atoms/exact_mass/mw/net_charge）、`keys`（inchi/inchi_key/inchi_fixed_h/smiles/smiles_no_stereo/smiles_no_isotope/connectivity_key/tautomer_key/formula/molhash_*），以及 `compare`（每个语义模式下 `same/a/b`）。身份计算已剔除 3D 构象与 atom map，因此同一结构不同构象得到相同 key。

---

## 10. 命令速查表

| 命令 | 作用 | 常用参数 |
|---|---|---|
| `init-db` | 初始化/打开数据库 | `--db` |
| `fragments import` | 导入片段 | `--db --json/--dir` |
| `fragments build` | 从 SMILES 构建片段 | `--db --name --smiles [--id] [--explicit-sites]` |
| `fragments list` | 列出片段 | `--db [--json]` |
| `fragments show` | 片段详情 | `--db --id [--json]` |
| `fragments delete` | 删除片段 | `--db --id` |
| `assembly run` | 执行逐层组合 | `--db [--config] [--fragments] [--core-units id[,id] 或 auto] [--auto-core-strategy] [--layers] [--workers] [--max-products] [--relax] [--assess-intermediates]` |
| `products list` | 查询节点 | `--db [--kind] [--layer] [--status] [--min-score] [--order-by] [--json]` |
| `products show` | 节点详情 | `--db --id [--json]` |
| `products update` | 更新状态 | `--db --id --status` |
| `products delete` | 删除节点 | `--db --id [--no-cascade]` |
| `trace` | 装配链/原子/树/回放校验 | `--db --id [--atom] [--tree] [--verify] [--sdf]` |
| `export` | 导出 SDF/CSV/JSONL | `--db --format --out [--kind] [--layer] [--status] [--min-score]` |
| `stats` | 数据库统计 | `--db [--json] [--runs]` |
| `runs list` | 运行列表 | `--db [--limit] [--json]` |
| `runs show` | 运行详情 | `--db --run-id` |
| `assess` | 单分子评估 | `--smiles/--mol/--molblock [--relax] [--json]` |
| `dedupe` | 去重检查 | `--db --smiles/--mol [--json]` |
| `identify` | 多套唯一标识/语义去重键/双分子对比 | `--smiles/--mol/--molblock [--mode] [--compare-smiles/--compare-mol] [--json]` |
| `fragments export` | DB 片段注册表导出 JSON | `--db --out [--ids]` |
| `fragments validate` | 片段可用性校验 | `--db [--json] [--strict]` |
| `fragments ingest` | CSV 片段增量导入（状态机/去重/3D 优化） | `--db --csv FILE [--smiles-col] [--method] [--ff] [--workers] [--dry-run] [--overwrite] [--report-json] [--fail-on-error]` |
| `fragments ingest-log` | 查看某次导入的逐行状态 | `--db --run-id RUN [--state] [--json]` |
| `core suggest` | 推荐核心候选 | `--db [--strategy] [--top] [--json]` |
| `core extract` | 自动选核心并生成 assembly 配置 | `--db --out [--strategy] [--fragment-ids] [--layers] [--core-id] [--json]` |
| `demo` | 一键端到端演示 | `[--workdir] [--layers] [--workers] [--max-products] [--relax] [--force] [--quiet]` |

> 通用：`--db` 默认 `molassembly.db`；`--version` 查看版本；`-h/--help` 查看子命令帮助。所有子命令都可用 `python3 -m molassembly <subcommand>` 等价调用（`__main__.py` 入口）。

---

## 11. 退出码约定

| 退出码 | 含义 | 典型场景 |
|---|---|---|
| `0` | 成功 | 命令正常完成；`dedupe` 找到分子 |
| `1` | 运行期错误/未找到 | `assembly run` 失败；`products/fragments show` 不存在；`dedupe` 未找到；`identify --mode` 键为空；`fragments validate --strict` 存在无效片段；`fragments ingest --fail-on-error` 存在 FAILED 行；`core` 无合格候选 |
| `2` | 用法错误/参数缺失 | argparse 参数非法；`fragments import` 缺 `--json/--dir`；`assess` 缺输入；demo 工作目录非空且未加 `--force` |
| `130` | 用户中断 | Ctrl-C |

---

## 12. 常见问题（FAQ）

**Q1：产物数量为 0？**
检查 `assembly run` 输出的 `splice_jobs/splice_fail`；确认核心/内层片段位点足够（内层需 ≥ `min_inner_sites=2` 且能继续延伸）；确认 `fragment_ids` 与库中 id 一致（用 `fragments list` 核对）。

**Q2：产物全部 reject 或大量 warn？**
用 `products list --status reject`（需配置 `"store_rejected": true` 才会入库）或对候选单独 `assess`；关注 `flags`（`SEVERE_CLASH`/`HIGH_SA`/`JUNCTION_TWIST`…）。刚性拼接的初始位阻可先开启 `assess.relax` 或检查片段构象质量。

**Q3：组合太慢/太多？**
优先加 `--max-states` / `--max-products`、缩小 `--fragment-ids`、减小 `--layers`；`--growth-strategy all` 会显著放大组合数；性能量级见 [04](./04_benchmark.md)。

**Q4：为什么 `--dir` 导入的片段 id 和 JSON 不一样？**
`--json` 保留记录中的 `fragment_id`；`--dir` 导入按「文件名 + 结构哈希」重新生成 id。混用两种导入方式时以 `fragments list` 为准，配置里使用实际 id。

**Q5：`trace --verify` 失败？**
常见原因：片段库中该片段的结构被修改（`fragment_id` 不可变约定被破坏）、数据库被手工改动、回放配置与生成配置不同。可先用 `verify_provenance` 定位第一个失败节点；必要时用 `export` 备份数据后重建。

**Q6：SQLite 报 `database is locked`？**
SQLite 单写者：组合运行时主进程写库；请勿同时启动多个写库命令（如两个 `assembly run` 写同一文件）。读查询可并发。必要时增大 `busy_timeout` 或先等待当前运行结束。

**Q7：如何只查询/导出某一次运行或某个片段的产物？**
CLI `export` 支持 `--layer/--status/--min-score`；更细的条件（`run_id`/`fragment_id`/`parent_id`）请用 Python API：`db.list_products(...)` 或 `provenance.export_* (filters={...})`。

**Q8：如何只看最终产物、不含中间态？**
默认即是：`products list` 默认 `--kind product`、`export` 默认只导最终产物；需要中间态时显式 `--kind arm/core`（列表）或 `--kind all`（导出）。

**Q9：离线环境能跑吗？**
可以：只依赖本机已安装的 rdkit/numpy；不需要网络。`pip install -e .` 可能需要本地构建依赖，完全离线建议直接用 `python3 -m molassembly.cli ...`。

**Q10：`layers=0` 是什么意思？**
不延伸任何臂：核心本身作为最终产物，以 identity 产物节点入库（参与去重/评估/回放），用于统一数据模型。

**Q11：`store_intermediates=false` 为什么报错？**
`layers>0` 时当前实现强制为 `true`：线性链组合的 `parent_id` 与回放依赖真实中间节点入库；显式 `false` 会被 `run_assembly` 以清晰 ValueError 拒绝。`layers=0` 没有中间态，不受此限制（未来可能支持不落 molblock 的轻量中间态）。

**Q12：想让中间态也有评估结果？**
在配置 JSON 中设置 `"assess_intermediates": true`，或给 `assembly run` 加 `--assess-intermediates`：**core 种子与 arm 节点**都会并行评估并随入库写入 `assessment_json`/`score_total`；arm 的 `status` 写 pass/warn/reject，core 保留 `status=core` 但 `assessment` 有完整分数/告警。`stats.assessed` 计入 core+arm+最终产物（中间态的 reject 仍会入库；`store_rejected` 只作用于最终产物）。

---

## 13. 相关文档

| 文档 | 内容 |
|---|---|
| [`README.md`](../README.md) | 项目总览与快速开始 |
| [`01_repo_analysis.md`](./01_repo_analysis.md) | 原始原型分析 + 代码级问题清单 |
| [`02_improvement_plan.md`](./02_improvement_plan.md) | 设计/配置/算法/数据库/溯源细节 |
| [`04_benchmark.md`](./04_benchmark.md) | 性能基准方法学与实测 |
| [`05_molecule_identity.md`](./05_molecule_identity.md) | 多套分子唯一标识方案调研 + 本项目 `identity` 模块 |
| [`06_csv_pipeline.md`](./06_csv_pipeline.md) | CSV 片段提供流水线：状态机 + 3D 获取（力场/xTB）+ 核心自动提取 |
| [`molassembly_技术报告.pdf`](./molassembly_技术报告.pdf) | 项目技术报告（PDF，由 `scripts/build_report.py` 生成） |
| [`INTERFACES.md`](./INTERFACES.md) | 模块接口契约（权威） |
