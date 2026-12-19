# molassembly · 分子 3D 逐层组合系统

**Core-fragment layer-wise 3D molecular assembly** —— 从一个核心出发，左右两侧逐层接上片段，构建 `[frag-[frag-[frag-[core]_0-frag]_1-frag]_2-frag]_n` 形式的分子组合；配套 SQLite 数据库（CRUD + 去重）、结构合理性评估、并行组合引擎与片段级可追溯性。

> 本项目由原型仓库 **[Molecule_Splicing_3D](https://github.com/Tiny-Cube/Molecule_Splicing_3D)**（MIT，两分子 3D 向量对齐拼接）升级而来；原型源码不再随本项目分发，其两个输入片段保留在 `examples/original_repo/`。
> 原型分析见 [docs/01_repo_analysis.md](docs/01_repo_analysis.md)，改进方案见 [docs/02_improvement_plan.md](docs/02_improvement_plan.md)。

---

## 目录

- [项目背景](#项目背景)
- [相对原型的 4 大改进](#相对原型的-4-大改进)
- [组合语义](#组合语义)
- [系统架构](#系统架构)
- [数据库结构](#数据库结构)
- [用控制文件运行完整流程](#用控制文件运行完整流程)
- [目录结构](#目录结构)
- [快速开始](#快速开始)
- [Python API 快速示例](#python-api-快速示例)
- [配置字段说明](#配置字段说明)
- [设计约定](#设计约定)
- [测试方法](#测试方法)
- [项目状态与限制](#项目状态与限制)
- [文档索引](#文档索引)
- [License](#license)

---

## 项目背景

原始原型 `Molecule_Splicing_3D` 只能把**两个**分子按用户给定的 X–H 位点做**一次** 3D 向量对齐拼接：把分子 B 的 X–H 键旋转到与分子 A 的 X–H 键反向平行，刚性平移到位，删除两个位点 H 并建立一根新键，输出一个 `.mol` 文件。

原型验证了「**用 X–H 键方向决定新键方向、拼接不破坏片段内部构象**」的几何方案，但它只是单步脚本：

- 没有位点状态管理：不能逐层继续生长，核心位点被消耗后「失效」的语义不存在；
- 没有分子身份与去重：不产 InChIKey、不查数据库，重复运行覆盖同一文件；
- 没有结构评估：只做 `SanitizeMol`，不查位阻、平面性、可合成性；
- 没有并行与批量：一次一个分子对、串行、重复读文件；
- 没有片段级溯源：合并/删原子后无法回答「产物中每个原子来自哪个片段」；
- 且存在一个**破坏手性的数学错误**（反向向量特殊分支返回 `-I` 镜像矩阵，见 [docs/01_repo_analysis.md P01](docs/01_repo_analysis.md#p01高反向特殊分支返回--i产物被镜像手性与立体化学错误)）。

`molassembly` 将原型的单步拼接降级为引擎内部的一个几何原语（并修复上述错误），在其上重建数据层、评估层、调度层与溯源层。

---

## 相对原型的 4 大改进

| # | 改进 | 原型的问题 | 新系统实现 | 模块 / 文档 |
|---|---|---|---|---|
| 1 | **轻量数据库 + 增删改查 + 去重** | 单文件输出、无分子身份、重复覆盖 | SQLite（WAL）`runs/fragments/products` 三表；完整 CRUD、过滤/分页/lineage/统计；最终产物以完整 InChIKey 全局唯一去重（部分唯一索引），中间态保留用于回放 | `src/molassembly/db.py`；[02 §2](docs/02_improvement_plan.md#2-需求-1轻量数据库与去重sqlite) |
| 2 | **结构合理性 / 可合成性判断** | 只有 `SanitizeMol` | 硬性失败（sanitize/不连通/价态/禁用元素/自由基/电荷/severe clash）→ `reject`；validity/steric/planarity/synth 四维指标与评分 → `pass/warn`；位阻用 vdW 接触比、平面性用芳环平面拟合/连接二面角、可合成性用 SA Score + PAINS/Brenk + 小环/未定义手性；可选 MMFF 局部松弛 | `src/molassembly/assess.py`；[02 §3](docs/02_improvement_plan.md#3-需求-2结构合理性--可合成性--位阻--平面性评估) |
| 3 | **高效并行组合** | 单线程、一次一对、无枚举 | core 种子（1 或 2 个片段）→ **Phase L / Phase R** 双侧逐层扩张；按 parent 分块、`ProcessPoolExecutor` 并行 splice/assess；运行内 `(InChIKey, 开放位点签名)` 内存去重 + DB 去重；`--max-products`/`--max-states` 剪枝 | `src/molassembly/assembly.py`、`chem.py`、`fragments.py`；[02 §4](docs/02_improvement_plan.md#4-需求-3高效并行组合架构) |
| 4 | **每个片段可追溯** | 合并/删 H 后索引不可恢复 | 原子级 `AtomSource`（产物原子 → 片段/片段内原子）+ RLE 压缩；装配树 `parent_id/kind/layer/depth_l/depth_r/fragment_id/junction`；`replay_product` 从核心重放全部拼接并校验 InChIKey；SDF/CSV/JSONL 导出与按片段着色可视化 | `src/molassembly/provenance.py`、`models.py`；[02 §5](docs/02_improvement_plan.md#5-需求-4片段级可追溯模型) |

此外，单步拼接原语本身也做了增强：

- 反向平行时使用**真旋转**（`det=+1`），不再产生镜像/手性翻转；
- 位点识别可配置（C/N/O/S、重原子度、芳香性、端基 CH3、价态可行性、对称序去重、每片段上限）；
- 拼接后绕新键轴做**二面角采样**择优（`--torsion-samples`，默认 24），显著降低刚性拼接的初始位阻；
- 返回完整的**原子映射**（`merged_to_final`、被删 H 索引），供溯源使用。

---

## 组合语义

```
产物(n) = [ frag-[ frag-[ frag-[ core ]_0 - frag ]_1 - frag ]_2 - frag ]_n
```

```
                  ┌──── L 臂：n 个片段 ────┐        ┌──── R 臂：n 个片段 ────┐
   frag_n ─…─ frag_2 ─ frag_1 ─ [ core（1 或 2 个片段） ]_0 ─ frag'_1 ─ frag'_2 ─…─ frag'_n
       ↑最外层                  ↑核心层 layer=0                 ↑最外层
```

- **核心（core）**：由 1 个或 2 个片段组成；2 个片段时按 `core.joins` 指定的位点对先拼成核心，再选出 **2 个开放位点** L/R 作为左右臂起点。
- **层数 `layers = n`**：**每个臂**再延伸 n 个片段；总片段数 = 核心单元数 + 2n。**`n = 0` 时核心本身即最终产物**（以 identity 产物节点入库，参与去重/评估/追溯）。
- **位点失效**：任何 X–H 位点一旦参与成键（H 被删除）即失效、不可复用；核心的两个开放位点被第一层片段消耗后，核心不再提供开放位点。
- **片段位点约束**：内层片段至少 `min_inner_sites=2` 个位点（1 个接入、≥1 个留给下一层）；**最外层允许只有 1 个位点的端基片段**（`allow_terminal_monotopic=True`）。
- **节点类型 `kind`**：`core`（层 0）/ `arm`（中间态，`layer=max(depth_l,depth_r)`）/ `product`（最终产物，`layer=n`、`depth_l=depth_r=n`）。
- **去重**：**只有最终产物 `kind='product'`** 做全局 InChIKey 唯一去重（与「已组合数据库」比对）；`core`/`arm` 中间态允许跨 run 重复，用于可追溯与回放；同一次运行内部对任意节点先做内存去重，**中间态去重键 = `(InChIKey, 开放位点签名)`**（保留同一中间态从不同剩余位点延伸的分支；最终产物 seal 后等价纯 InChIKey）。
- **`side`**：链两端标签 `"L"/"R"`，只用于追溯展示，不参与化学判断。

---

## 系统架构

```
                     ┌───────────────────────────────────────────────┐
                     │ CLI（python3 -m molassembly.cli <subcommand>） │
                     │ init-db / fragments / assembly / products /    │
                     │ trace / export / stats / runs / assess /       │
                     │ dedupe / identify / demo                       │
                     └───────────────────────┬───────────────────────┘
                                             ▼
   ┌──────────────────────┐      ┌──────────────────────────────────────────┐
   │ 片段库 FragmentLibrary│      │ 组合引擎 assembly                         │
   │ · 3D molblock + 位点  │─────▶│ · Core 种子（1–2 片段）                   │
   │ · SMILES/目录/JSON    │      │ · Phase L：左臂逐层扩张                   │
   └──────────────────────┘      │ · Phase R：右臂逐层扩张                   │
                                  │ · 进程池并行 splice / assess              │
   ┌──────────────────────┐      │ · 内存去重 + DB 去重 + 剪枝                │
   │ chem：单步拼接原语    │◀────▶│                                          │
   │ · proper rotation     │      └───────┬──────────────────────────────────┘
   │ · 二面角采样 / 原子映射│              │
   └──────────────────────┘              ▼
   ┌──────────────────────┐      ┌──────────────────────────────────────────┐
   │ assess：结构评估      │      │ SQLite（WAL）                             │
   │ · 硬失败 → reject     │      │ · runs / fragments / products             │
   │ · validity/steric/    │      │ · product：InChIKey 部分唯一索引（去重）   │
   │   planarity/synth     │      │ · core/arm：装配树 + 回放                 │
   │ · 可选 MMFF 局部松弛  │      │ · atom_sources_json / assessment_json     │
   └──────────────────────┘      └───────────────────────┬──────────────────┘
                                                         ▼
                                  ┌──────────────────────────────────────────┐
                                  │ provenance：追溯 / 回放 / 导出            │
                                  │ replay_product · verify_provenance        │
                                  │ export_sdf / export_csv / export_jsonl    │
                                  └──────────────────────────────────────────┘
```

---

## 数据库结构

项目使用 **SQLite** 持久化片段、组合树和最终产物。一个 `.db` 文件可以存放多次 run；
schema 版本为 **v2**（`PRAGMA user_version=2`），默认 **WAL** 模式。

实现位置：`src/molassembly/db.py`；高层数据流见 [docs/architecture.md](docs/architecture.md)。

### 表关系

```
runs 1 ─────── * products           （run_id）
fragments 1 ── * products           （fragment_id，逻辑关联）
runs 1 ─────── * fragment_ingest_rows（run_id + row_index 主键）
products.parent_id ──▶ products.product_id（自关联，组合树）
```

### 1. `runs`：一次组合运行

| 列 | 类型 | 说明 |
|---|---|---|
| `run_id` | TEXT PK | 运行 ID，如 `20261209-152950-sym-90511` |
| `config_json` | TEXT | 完整运行配置（core/layers/fragment_ids/symmetric/评估/xTB 等） |
| `started_at` | TEXT | 开始时间 |
| `finished_at` | TEXT NULL | 结束时间 |
| `status` | TEXT | `running` / `completed` / `failed` |
| `stats_json` | TEXT | 运行统计（splice/产物/评估/去重/耗时） |

### 2. `fragments`：片段库

| 列 | 类型 | 说明 |
|---|---|---|
| `fragment_id` | TEXT PK | 片段 ID |
| `name` | TEXT | 名称 |
| `molblock` | TEXT | 3D V2000 molblock，含显式 H |
| `smiles` | TEXT | 规范 SMILES |
| `inchi_key` | TEXT | 完整 InChIKey（按身份去重） |
| `formula` | TEXT | 分子式 |
| `n_atoms` / `n_heavy_atoms` | INTEGER | 原子数 |
| `sites_json` | TEXT | 偶联位点列表：`atom_idx/h_idx/element/heavy_degree/aromatic/symmetry_rank/h_count` |
| `source` | TEXT | 来源（CSV/构建方式） |
| `props_json` | TEXT | 3D 获取元数据（力场/xTB、能量、生成时间等） |
| `created_at` / `updated_at` | TEXT | 时间 |

### 3. `products`：组合树 + 分子本体

**一张表存三种节点**：`kind='core'`（核心种子）、`'arm'`（中间态）、`'product'`（最终产物）。
沿 `parent_id` 向上即可还原完整组合路径。

#### 树与来源

| 列 | 类型 | 说明 |
|---|---|---|
| `product_id` | INTEGER PK | 节点 ID |
| `run_id` | TEXT | 所属运行 |
| `kind` | TEXT | `core` / `arm` / `product` |
| `layer` | INTEGER | 当前层 |
| `depth_l` / `depth_r` | INTEGER | 左/右臂深度 |
| `parent_id` | INTEGER FK | 父节点（自关联） |
| `fragment_id` | TEXT | 最后接入的片段 |
| `seed_fragment_ids_json` | TEXT | core 种子片段列表 |
| `seed_json` | TEXT | core 定义（units/joins/join_bond_type/open_sites） |

#### 分子本体

| 列 | 类型 | 说明 |
|---|---|---|
| `smiles` | TEXT | 规范 SMILES |
| `inchi_key` | TEXT | 完整 InChIKey；最终产物全局唯一 |
| `molblock` | TEXT | 3D V2000 molblock（结构真值） |
| `formula` / `exact_mass` / `mw` | TEXT/REAL | 分子式/精确质量/分子量 |
| `n_atoms` / `n_heavy_atoms` | INTEGER | 原子数 |
| `bond_type` | INTEGER | 本次拼接新键键级（1/2） |

#### 拼接与回放

| 列 | 说明 |
|---|---|
| `site_parent_atom` / `site_parent_h` | 拼接前父分子位点原子/H 索引 |
| `site_fragment_atom` / `site_fragment_h` | 拼接前片段位点原子/H 索引 |
| `side` | `L` / `R` |
| `atom_sources_json` | 逐原子来源数组：第 i 项对应最终分子第 i 个重原子的 `fragment_id/frag_atom_idx` |
| `open_sites_json` | 该中间态仍可用于继续延伸的开放位点 |

#### 评估与状态

| 列 | 说明 |
|---|---|
| `status` | `core` / `intermediate` / `pass` / `warn` / `reject` |
| `score_total` | 总分（冗余列，用于排序/索引；完整信息在 assessment） |
| `assessment_json` | 完整评估结果：硬失败、flags、scores、metrics、details、可选松弛 molblock |
| `created_at` / `updated_at` | 时间 |

### 4. `fragment_ingest_rows`：CSV 导入状态机

| 列 | 类型 | 说明 |
|---|---|---|
| `run_id` + `row_index` | TEXT + INTEGER PK | 所属导入 run 与 CSV 行号 |
| `name` / `smiles_input` / `smiles` | TEXT | 原始/规范化结构 |
| `inchi_key` / `fragment_id` | TEXT | 身份与生成的片段 ID |
| `state` | TEXT | `RECEIVED` → `VALIDATED` → `PREPARING` → `READY`；异常分支 `DUPLICATE`/`SKIPPED`/`FAILED` |
| `method` / `energy` | TEXT/REAL | 3D 获取方法（ff/xtb）与能量 |
| `error` / `history_json` | TEXT | 错误信息与状态历史 |
| `created_at` / `updated_at` | TEXT | 时间 |

### 索引与去重

- **`ux_products_final_inchi`**：`products(inchi_key) WHERE kind='product'` 的**部分唯一索引**。
  - 最终产物跨 run 全局去重；
  - `core` / `arm` 不唯一，保留用于回放与装配树。
- 其他索引：`run_id`、`kind`、`status`、`parent_id`、`fragment_id`、`formula`、`layer`、`score_total`、`smiles`、`fragments.inchi_key`、`fragment_ingest_rows(run_id,state)`。

### SQLite 设置

```text
journal_mode=WAL
synchronous=NORMAL
foreign_keys=ON
busy_timeout=30000
PRAGMA user_version=2
```

### CRUD 对应

| CRUD | 主要 API |
|---|---|
| Create | `upsert_fragment`、`create_run`、`insert_product(s)`、`upsert_ingest_row` |
| Read | `get_*`、`list_*`、`get_ancestors/descendants`、`stats`、`product_exists` |
| Update | `update_fragment`、`update_product`、`finish_run`、`upsert_ingest_row` |
| Delete | `delete_product(cascade=True)`、`delete_fragment` |

### 常用查询

```sql
-- 每个 run 的产物数量
SELECT run_id, kind, COUNT(*) FROM products GROUP BY run_id, kind;

-- 某个最终产物的祖先链
WITH RECURSIVE chain(id, parent_id, kind, layer) AS (
  SELECT product_id, parent_id, kind, layer FROM products WHERE product_id = ?
  UNION ALL
  SELECT p.product_id, p.parent_id, p.kind, p.layer
  FROM products p JOIN chain c ON p.product_id = c.parent_id
)
SELECT * FROM chain;

-- 按分子式查产物
SELECT product_id, inchi_key, formula, mw
FROM products
WHERE kind='product' AND formula='C64H34N10O10';
```

### 存储特征

`molblock` 通常占数据库体积的绝大部分（每个 core/arm/product 节点都保存完整 3D 结构）；
`atom_sources_json` 和 `assessment_json` 是次要占用。只保留最终产物、不保留中间态可显著减小 DB；
需要 SDF/CSV/PNG 时使用 `scripts/export_products.py` 按需导出，不必在组合阶段生成文件。

---

## 用控制文件运行完整流程

只需要一个 JSON 控制文件，即可完成：

```text
input_csv → frag_db（片段库，3D + 去重）→ prod_db（导入片段）
          → 自动/指定 core → 对称/普通组合 → 只写 SQLite
```

入口脚本：`scripts/run_assembly_from_control.py`；核心实现：`src/molassembly/control.py`。

### 示例

示例文件：[controls/example_csv_to_products.json](controls/example_csv_to_products.json)

```json
{
  "description": "CSV -> 片段库 -> 自动单/双 core 的 2 层对称组合 -> 产物库",
  "input_csv": "examples/fragments.csv",
  "frag_db": "runs/example_csv_pipeline/fragments.db",
  "prod_db": "runs/example_csv_pipeline/products.db",
  "clean": true,
  "fragments": "all",
  "ingest": {
    "method": "ff",
    "workers": 4
  },
  "auto_core": {
    "types": ["single", "double"],
    "max_per_type": 1
  },
  "assembly": {
    "layers": 2,
    "symmetric": true,
    "n_workers": 4,
    "max_states_per_layer": 120,
    "max_products": 200,
    "dedupe_against_db": false
  }
}
```

运行：

```bash
uv run python scripts/run_assembly_from_control.py controls/example_csv_to_products.json
```

执行顺序：

1. `input_csv` 导入 `frag_db`，生成 3D 片段库；已有片段按 InChIKey 去重；
2. 从 `frag_db` 导入 `fragments` 指定的片段到 `prod_db`；
3. 在 `prod_db` 的片段库上自动选择对称 core（或使用显式 core）；
4. 按 `layers` / `symmetric` / caps 运行组合；
5. 最终产物写入 `prod_db` 的 `products` 表；默认不生成 CSV/SDF/PNG。

### 控制文件顶层参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `description` | — | 备注，运行器忽略 |
| `input_csv` | — | 可选；CSV 片段文件，至少含 `smiles` 列 |
| `frag_db` | — | 片段库 DB；不存在自动创建 |
| `prod_db` | — | 组合产物 DB；不存在自动创建 |
| `source_db` / `db` | — | 旧字段，兼容旧控制文件 |
| `clean` | `false` | true 时运行前删除 **prod_db**（不删 frag_db） |
| `fragments` | — | `"all"` 或片段 ID 列表；决定从 frag_db 导入哪些片段 |
| `ingest` | — | CSV→片段库的可选参数，见下表 |
| `auto_core` | — | 自动对称 core；不写则用 `assembly.core` |
| `assembly` | — | 组合参数，见下表 |
| `output` | — | 可选导出 `sdf`/`csv`/`png`；组合阶段建议不写 |
| `run_id` | 自动 | 可选，指定本次 run ID |

路径均相对于执行命令的当前目录（通常是项目根目录）。

### `ingest`：CSV → 片段库

| 参数 | 默认 | 说明 |
|---|---|---|
| `method` | `ff` | `ff` / `auto` / `xtb` / `none` |
| `workers` | `8` | 片段 3D 获取/优化并行进程数 |
| `smiles_col` | `smiles` | SMILES 列名（大小写不敏感自动识别） |
| `name_col` | 自动 | 名称列；CSV 没有则留空 |
| `id_col` | `""` | 不自动使用 CSV 的 id；显式指定列名时才作为 fragment_id（高级用法） |
| `site_elements` | `("C",)` | 允许的偶联位点元素，可传 `"C,N,O"` 或列表 |
| `include_methyl` | `false` | 是否把 CH3 当位点；默认排除 |
| `ff` | `MMFF` | `MMFF` / `UFF` |
| `seed` | `0xF00D` | ETKDG 随机种子 |
| `limit` | 全部 | 只处理前 N 行（调试） |
| `overwrite` | `false` | 重复片段是否覆盖旧 3D |
| `xtb_bin` | `xtb` | xTB 可执行文件（PATH/绝对路径） |
| `xtb_gfn` | `2` | 片段 3D xTB 的 GFN 版本（可选 0/1/2） |
| `xtb_timeout_sec` | `900` | 单片段 xTB 超时 |
| `require_xtb` | `false` | xTB 不可用时是否 FAILED 而不是回退力场 |

`ingest` 可省略；默认 FF/MMFF、片段跨批次按 InChIKey 去重。
**CSV 的 `id` 列默认既不作为 `fragment_id`，也不作为 `name`**：新片段自动得到唯一 ID（12 位 UUID 十六进制，如 `9e5466eed8a8`）；没有 `name`/`title` 列时 `name` 留空，不再自动生成 `frag-<行号>`。只有显式设置 `ingest.id_col` 才沿用 CSV ID（高级用法；若与库中已有 fragment_id 冲突但结构不同，该行会 FAILED）。

### `auto_core`：自动对称 core

| 参数 | 默认 | 说明 |
|---|---|---|
| `symmetric` | 继承 `assembly.symmetric` | 加入 `auto_core` 时可覆盖 `assembly.symmetric`；自动对称 core 通常设为 true |
| `types` | `["single","double"]` | 搜索单片段 core / 双片段 core |
| `max_per_type` | `1` | 每种类型最多保留几个候选 core；`"all"` / `null` 表示不限制 |
| `all_sites` | `false` | 为每个片段枚举**所有**对称 core 位点组合（单/双片段），不只是一对最佳位点；候选数会显著增加 |
| `pick_mode` | `best` | 候选 core 排序：`best`=按开放位点距离降序；`sequential`=片段库/位点枚举顺序；`random`=随机打乱 |
| `pick_seed` | `0` | `pick_mode="random"` 的随机种子；相同种子结果可复现 |
| `join_bond_type` | `0` | 双片段 core 的 join 键级：`0`=按 H 数自动；`1`=只用 1H 单键位点；`2`=只用 2H 饱和碳双键位点；`double_bond_only:true` 是 `=2` 的别名 |
| `dedupe_cores` | `true` | 默认先按 core 分子结构（InChIKey）去重，再为该唯一 core 枚举开放位点组合；`all_sites=true` 时保留该 core 的所有对称 open_sites 组合，`all_sites=false` 时每个 core 只取最佳开放位点对；显式 false 可恢复旧行为 |
| `xtb_filter` | 关闭 | **只作用于 core join** 的 xTB 优化 + 二面角过滤 |
| `ff_filter` | 关闭 | **只作用于 core join** 的 MMFF/UFF 优化 + 二面角过滤 |

自动 core 会从 `prod_db` 片段库中选对称位点；每种 core 单独跑一次 run，结果都写入 `prod_db`。
如果不用自动 core，可在 `assembly.core` 中写 `units/joins/join_bond_type/open_sites`。

> **core 与层的过滤分工**：auto_core 模式下，`auto_core.xtb_filter` / `auto_core.ff_filter`
> 只过滤 core join；`assembly.xtb_filter` / `assembly.ff_filter` 只过滤后续每层 splice。
> 没有 `auto_core` 的显式 core 仍沿用 assembly 过滤器同时过滤 core 与层（兼容旧配置）。
>
> **扭转采样择优 `splice.sample_select`**：默认 `geometry`（原 `_best_torsion_angle` 位阻启发式）；
> 设为 `energy` 时，对每个 `torsion_samples` 角度构建候选，分别做该阶段启用的 FF/xTB 优化，
> 再按 `(最低能量, 最小 clash_count, 最大 min_contact_ratio, 最小角度)` 择优。
> 能量比较仅在同一过滤方法内进行（MMFF/UFF 或 xTB）；核心用 auto_core 过滤器，层用 assembly 过滤器。

顶层 `parallel_runs` 可让多个独立 run 同时执行。例如 `layers:[1,2]` + `auto_core` 产生
多个 `(core, layers)` job 时，会由 `ProcessPoolExecutor(parallel_runs)` 并行跑；每个
子进程使用唯一 run_id，共享同一个 `prod_db`，由 SQLite WAL/busy_timeout 串行化短写事务。
注意总并发约为 `parallel_runs × assembly.n_workers`，不要超过 CPU/内存承受范围。

### `assembly`：组合参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `layers` | `2` | 每个臂延伸层数；控制文件可写 `[1, 2]`，表示分别跑 1 层和 2 层（每项单独 run） |
| `symmetric` | `false` | 开启 C2 对称组合；每层检查 (attach, growth) 有序位点对等价，并验证整图可交换两臂 |
| `verify_3d_c2` | `false` | 图对称通过后额外验证近似三维 C2 空间旋转（Kabsch + 180°），默认关闭 |
| `c2_3d_tolerance` | `0.5` | 三维 C2 检查的 RMSD 阈值（Å） |
| `fragment_ids` | `null` | 参与组合的片段；null=全部 |
| `core` | — | 显式 core（`units`/`joins`/`join_bond_type`/`open_sites`） |
| `n_workers` | `0` | 普通模式进程池大小；对称模式用它并行候选 job（线程池 + xTB 子进程）；0=自动 |
| `chunk_size` | `64` | 每批任务大小 |
| `max_states_per_layer` | `null` | 每层中间态上限（防组合爆炸） |
| `max_products` | `null` | 最终产物上限 |
| `dedupe_against_db` | `true` | 最终产物与 prod_db 已有分子去重 |
| `assess_intermediates` | `false` | 是否评估 core/arm |
| `store_rejected` | `false` | reject 产物是否也入库 |
| `min_inner_sites` | `2` | 内层片段最少位点数 |
| `allow_terminal_monotopic` | `true` | 最外层是否允许单点片段 |
| `growth_site_strategy` | `farthest` | `farthest` / `first` / `all` |
| `assess` | 默认阈值 | 结构评估/评分参数 |
| `splice` | 默认 | 拼接几何参数；含 `allow_unsaturated_2h_as_1h`、`torsion_samples`、`sample_select`（`geometry` 默认 / `energy`） |
| `xtb_filter` | 关闭 | 每层 splice 的 xTB 优化 + 二面角过滤（与 `ff_filter` 互斥）；`gfn:"ff"` 使用 GFN-FF |
| `ff_filter` | 关闭 | 每层 splice 的 MMFF/UFF 优化 + 二面角过滤，`{"enabled":true,"ff":"MMFF","max_dihedral_deg":60,"max_iters":500}`；快于 xTB |

> **对称模式的 xTB 过滤**：按候选片段 job 递归搜索；每层先左 splice → xTB →
> 左侧二面角检查，再右 splice → xTB → 右侧二面角检查。任一侧超
> `max_dihedral_deg` 或 xTB 失败时，只淘汰当前候选片段 job，保留父状态并继续
> 尝试其他片段；统计写入 `stats.xtb_opt / xtb_rejected / xtb_fail`。
> 两片段 core join 的优化/检查由 `auto_core.xtb_filter` / `auto_core.ff_filter` 控制；
> 每层左右 splice 的过滤由 `assembly.xtb_filter` / `assembly.ff_filter` 控制。
### 对称性检查

对称模式下不只分别比较左右位点，还检查相对关系：

1. **有序位点对等价**：每层把左右片段的 `(attach, growth)` 作为有序对计算片段自同构轨道（同位素标记后的 canonical SMILES）；苯环固定 attach 后，growth 的邻/间/对位属于不同轨道。
2. **整图交换两臂**：每层左右臂拼接（及 FF/xTB 优化）完成后，对左右臂原子打标并比较 canonical SMILES，确认整个分子图存在交换两臂的图自同构；不通过则丢弃当前 job（`symmetry_rejected`）。
3. **可选三维 C2**：`verify_3d_c2=true` 时在图同构基础上查找交换左右臂的原子映射，用 Kabsch 检查 180° 手性旋转和 RMSD；不通过丢弃（`symmetry_3d_rejected`）。默认关闭，因为独立拼接/优化的几何未必精确满足三维 C2。
> 对称模式的候选片段 job 会按 `n_workers` 用线程池并行（xTB 外部进程可并行），SQLite 写入仍由主线程串行；`assess_intermediates` 仍暂不作用于对称中间态。
> **CPU 利用提示**：`ff_filter`/MMFF 是 Python 线程内的 CPU 计算，受 GIL 限制，单个 run 通常只占约 1 个 CPU 核；
> 要利用多核，可设顶层 `parallel_runs` 同时跑多个 run（推荐给每个 run 设 `n_workers:1`），
> 或改用 `xtb_filter` 的 GFN-FF（外部 xTB 进程可并行）。
>
> **xTB GFN-FF**：在 `xtb_filter` 中设 `"gfn": "ff"`，底层命令为
> `xtb --opt --gfnff`，不是 `--gfn 0`。适合每层过滤但想避开 GFN1/2 的耗时；
> 仍需安装外部 xTB。统计仍为 `xtb_opt / xtb_rejected / xtb_fail`。
>
> **力场过滤 `ff_filter`**：把 `xtb_filter.enabled` 设为 false，启用
> `"ff_filter": {"enabled": true, "ff": "MMFF", "max_dihedral_deg": 60, "max_iters": 500}`。
> 每层左右 splice 后各做一次力场最小化和二面角检查，超阈值只淘汰当前候选片段 job；
> 统计写入 `ff_opt / ff_rejected / ff_fail`。两片段 core join 同样检查。xTB 与 FF 不能同时启用。
> 大库两层仍建议限制
> `auto_core.max_per_type`、`max_states_per_layer`、`max_products` 或片段子集。
>
> 全片段两层组合增长极快，务必设置 caps 或只选片段子集。

### 组合后导出

组合阶段只写 DB；需要 SDF/CSV/PNG 时：

```bash
uv run python scripts/export_products.py \
  --db runs/example_csv_pipeline/products.db \
  --run-id latest \
  --out-sdf products.sdf --out-csv products.csv --out-png products.png
```

### 随机抽取产物几何文件

从组合数据库随机抽 N 个最终产物，把数据库里的 3D 坐标写成 SDF/MOL/XYZ：

```bash
uv run python scripts/random_sample_geometries.py \
  --db runs/example_csv_pipeline/products.db \
  --count 20 --out-dir runs/sampled_geometries \
  --seed 42 --format sdf \
  --manifest runs/sampled_geometries/manifest.csv
```

文件名格式为：

```text
product_<product_id>_<row_number>.sdf
```

其中 `row_number` 等价于：

```sql
ROW_NUMBER() OVER (ORDER BY product_id)
```

在所有最终产物中的序号；可用 `--numbering sample` 改成本次采样顺序 `1..N`。

支持 `--run-id latest|all|<id>`、`--status pass|warn|reject`、`--formula`、`--min-score`；
`--format` 可选 `sdf` / `mol` / `xyz`；默认不会覆盖已有文件，使用 `--overwrite` 覆盖。

### 从片段库导出 id,smiles

```bash
python scripts/export_fragments.py \
  --db db/fragments.db \
  --out fragments_export.csv
```

输出：

```csv
id,smiles
1,C12C3C=CC=CC=3OC1=CC1C3C=CC=CC=3OC=1C=2
2,...
```

可选参数：

- `--out` 为空时输出到 stdout；
- `--order id`（默认，数字/ID 自然排序）或 `--order db`（数据库插入顺序）；
- `--limit N` 只导出前 N 个；
- `--no-header` 不写表头。

### 从组合产物库导出片段

组合产物库（`products.db`）通常也包含 `fragments` 表；可以导出其中的片段：

```bash
python scripts/export_product_fragments.py \
  --db db/products.db \
  --out product_fragments.csv
```

只导出实际参与组合的片段：

```bash
python scripts/export_product_fragments.py \
  --db db/products.db \
  --used-only --run-id latest \
  --out used_fragments_latest.csv
```

参数：

| 参数 | 说明 |
|---|---|
| `--db` | 组合产物数据库，必填 |
| `--out` | 输出 CSV；为空输出 stdout |
| `--used-only` | 只导出在装配节点中被引用到的片段 |
| `--run-id` | 配合 `--used-only`：`all`（默认）/`latest`/具体 run_id |
| `--order` | `id`（默认自然排序）/`db`（插入顺序） |
| `--limit` | 只导出前 N 个 |
| `--no-header` | 不写表头 |

`--used-only` 统计来源：

- `products.fragment_id`：每层接入的片段；
- `products.seed_fragment_ids_json`：core 的组成片段；
- 按 `run_id` 过滤后取并集。

### 删除组合产物库中的片段及其组合树

例如删除片段 24、26、31，以及由它们参与组合的节点：

```bash
# 1. 先 dry-run 看会删什么
python scripts/delete_product_fragments.py \
  --db db/products.db \
  --fragment-ids 24,26,31

# 2. 备份后执行
python scripts/delete_product_fragments.py \
  --db db/products.db \
  --fragment-ids 24,26,31 \
  --backup db/products.before_delete.db \
  --apply
```

删除规则：

- 删除 `fragments` 表中的目标片段；
- 删除 `fragment_id` 命中目标片段的节点；
- 删除 `seed_fragment_ids_json` 命中目标片段的 core；
- 删除这些节点的全部后代（沿 `parent_id`）；
- 删除后没有节点的 run 会被删除；仍有节点的 run 会重算 `stats_json` 的节点计数；
- 默认只 dry-run；`--apply` 才写入；建议先用 `--backup` 做 SQLite 在线备份。

### 查看数据库关键字 / schema

```bash
python scripts/db_keywords.py --db db/products.db
```

输出表、列、主键、外键、索引等关键字；可选格式：

```bash
# JSON（机器可读）
python scripts/db_keywords.py --db db/products.db --format json \
  --out products_schema.json

# 建表/索引 DDL
python scripts/db_keywords.py --db db/products.db --format sql

# 写入文件
python scripts/db_keywords.py --db db/products.db --out schema.txt
```

完整字段说明另见 [controls/README.md](controls/README.md)。

---

## 目录结构

```
molecule_assemble/
├── README.md                    # 项目介绍、安装、快速开始
├── pyproject.toml               # src-layout 打包、pytest、ruff 与 dependency-groups
├── uv.lock                      # uv 锁定的完整依赖图
├── src/
│   ├── main.py                  # 应用入口（包装 molassembly.cli）
│   └── src/molassembly/             # 业务包
│       ├── cli.py               # 命令行入口
│       ├── control.py           # ControlFileRunner：JSON 控制文件运行器
│       ├── export.py            # ProductExporter：从 DB 按需导出 SDF/CSV/PNG
│       ├── assembly.py          # 普通双侧逐层组合引擎
│       ├── symmetric.py         # 对称组合模式 + AutoCoreSelector
│       ├── pipeline.py          # CSV 片段导入状态机
│       ├── core.py              # 核心候选提取
│       ├── db.py                # SQLite 持久化/CRUD/去重
│       ├── provenance.py        # 组合树、逐原子来源、回放校验
│       ├── chem.py              # 3D 拼接、位点、键级规则
│       ├── assess.py            # 结构评估与评分
│       ├── fragments.py         # 片段库
│       ├── prep.py              # ETKDG/力场/xTB 3D 获取
│       ├── models.py / config.py / identity.py
│       └── __init__.py / __main__.py
├── controls/                    # JSON 控制文件与字段说明
├── scripts/                     # 开发/部署/辅助脚本
│   ├── dev.sh                   # uv sync + pytest + ruff
│   ├── dedupe_csv.py            # CSV 分子去重（InChIKey；不写 DB）
│   ├── deploy.sh                # 构建 bundle 并传输到服务器
│   ├── run_assembly_from_control.py
│   ├── export_products.py
│   ├── random_sample_geometries.py  # 从产物 DB 随机抽样 3D 几何文件
│   ├── export_fragments.py          # 从片段 DB 导出 id,smiles CSV
│   ├── export_product_fragments.py  # 从组合产物 DB 导出片段 id,smiles
│   ├── delete_product_fragments.py  # 删除产物 DB 中指定片段及其组合树
│   ├── db_keywords.py               # 读取数据库表/列/索引等 schema 关键字
│   ├── make_examples.py / benchmark.py / build_report.py
├── docs/
│   ├── architecture.md          # 架构说明（分层/数据流/扩展点）
│   ├── INTERFACES.md            # 模块接口契约
│   ├── 01_repo_analysis.md … 06_csv_pipeline.md
│   └── molassembly_技术报告.pdf
├── tests/                       # pytest 单元/集成测试
├── examples/                    # 示例片段与配置
└── runs/                        # 运行输出（gitignore；DB/导出文件）
```

> `tests/` 中部分测试文件随对应模块交付；`examples/` 可随时用 `python3 scripts/make_examples.py` 重建。以仓库实际文件为准。架构细节见 [docs/architecture.md](docs/architecture.md)。

> `tests/` 中部分测试文件随对应模块交付；`examples/` 可随时用 `python3 scripts/make_examples.py` 重建。以仓库实际文件为准。

---

## 快速开始

### 获取代码（新机器）

```bash
git clone https://github.com/YuyiZhu/Mol_Assemble.git
cd Mol_Assemble
```

推荐用 **uv**（Python 3.11+）：

```bash
# 安装 uv（macOS/Linux）
curl -LsSf https://astral.sh/uv/install.sh | sh

uv sync --group dev
uv run molassembly --version
uv run pytest tests/ -q
```

`uv.lock` 会锁定依赖；没有 uv 时可退回 `pip`（见下方安装方式 C）。

> **老系统（CentOS 7 / glibc < 2.28）注意**：PyPI 上 RDKit 2024+ 的 Linux wheel
> 使用 `manylinux_2_28`（要求 glibc ≥ 2.28），在 `manylinux_2_17` 机器上 `uv sync`
> 会报 “no compatible wheel”。这类机器建议用 **conda-forge 的 RDKit**：
>
> ```bash
> conda create -n molassembly python=3.11 -c conda-forge
> conda activate molassembly
> conda install -c conda-forge "rdkit>=2025.9.3" "numpy>=1.26" pytest ruff
> pip install -e . --no-deps
> python -m molassembly.cli --version
> pytest tests/ -q
> ```
>
> 或者换 glibc ≥ 2.28 的机器/容器后再用 `uv sync`。

### 0. 环境要求

| 项 | 要求 |
|---|---|
| Python | **3.11+**（`pyproject.toml` `requires-python = ">=3.11"`） |
| 运行依赖 | `rdkit>=2025.9.3`、`numpy>=1.26`（**仅标准库 + rdkit + numpy**，无其他运行时依赖） |
| 开发/测试 | `pytest>=8`、`ruff`（由 uv dev 组安装） |
| 环境管理 | **uv**（推荐；`uv.lock` 锁定依赖） |
| 网络 | 不需要；测试离线运行 |

```bash
python3 -c "import rdkit, numpy; print('rdkit', rdkit.__version__)"
```

### 1. 安装

```bash
cd molecule_assemble

# 方式 A（推荐）：uv 管理虚拟环境与依赖；uv.lock 保证可复现
# 安装 uv 后（https://docs.astral.sh/uv/）
uv sync --group dev
uv run molassembly --help
uv run python -m molassembly.cli --help
uv run pytest tests/ -q
uv run ruff check src/molassembly scripts

# 若 ~/.cache 不可写，可把缓存放到项目内（已 gitignore）
UV_CACHE_DIR="$PWD/.uv-cache" uv sync --group dev

# 方式 B：不安装，直接源码运行（需要自行有 rdkit/numpy 环境）
PYTHONPATH=src python3 -m molassembly.cli --help
PYTHONPATH=src python3 -m molassembly --help   # 等价入口
PYTHONPATH=src python3 src/main.py --help     # 入口包装

# 方式 C：pip 可编辑安装（不通过 uv 时使用）
python3 -m pip install -e . --no-deps
molassembly --help

# 方式 D：构建 wheel（离线分发/离线安装，已验证可构建）
python3 -m pip wheel --no-deps .
python3 -m pip install ./molassembly-0.2.0-py3-none-any.whl --no-deps
molassembly --version
```

### 2. 一键演示（推荐先跑）

```bash
python3 -m molassembly.cli demo --workdir demo_output --force
```

该命令端到端执行：生成示例片段库 → 建库 → 逐层组合 → 评估/去重 → 查询/追溯/回放校验 → 导出。产物在 `demo_output/`：

```
demo_output/
├── fragments/            # 10 个示例片段 .mol
├── fragments.json        # 片段库
├── assembly.json         # 示例组合配置
├── assembly_two_unit_core.json
├── molassembly.db        # SQLite 数据库（runs/fragments/products）
├── products.sdf          # 产物 SDF（含 provenance 属性）
├── products.csv          # 产物摘要表
├── products.jsonl        # 逐行完整记录
└── top_product.svg       # Top 产物按片段着色的 2D 结构图
```

默认 `layers=2`、`workers=auto`（`0 → min(8, CPU)`）；可选参数：`--layers N`（每臂层数）、`--workers N`（进程数）、`--max-products N`、`--relax`（评估时做局部 MMFF 松弛）、`--quiet`（不打印进度）。完整帮助：`python3 -m molassembly.cli demo --help`。

**最终代码实测**（16 核 / RDKit 2025.09.6 / Python 3.13.5，`--layers 2 --workers 4`，4 个示例片段）：**4568** 次拼接作业、**2078** 个最终产物、**570** 个 arm 节点（core 1，DB 总节点 2649）；组合约 **7.8–7.9 s**，含查询/追溯/导出的一键 demo 约 **10.5 s**。**正式基准与扩展性数据见 [docs/04_benchmark.md](docs/04_benchmark.md)（数据文件 [docs/04_benchmark_data.md](docs/04_benchmark_data.md)）**。

### 3. 分步使用

以下以 `out/molassembly.db` 为数据库路径：

```bash
mkdir -p out
```

#### 3.1 生成 / 构建示例片段（可选）

```bash
# 生成 examples/ 下的示例片段库与配置（10 个片段、SMILES 可复现）
python3 scripts/make_examples.py

# 也可以直接往库里构建单个片段（SMILES → 3D + 显式 H + 自动位点识别）
python3 -m molassembly.cli fragments build --db out/molassembly.db --name 吡啶 --smiles c1ccncc1
```

#### 3.2 建库

```bash
python3 -m molassembly.cli init-db --db out/molassembly.db
```

#### 3.3 导入 / 查看片段

```bash
# 从 fragments.json 导入（保留片段 id，推荐）
python3 -m molassembly.cli fragments import --db out/molassembly.db --json examples/fragments.json

# 查询
python3 -m molassembly.cli fragments list --db out/molassembly.db
python3 -m molassembly.cli fragments show --db out/molassembly.db --id frag-5904d865

# 注册表导出（DB → fragments.json）与可用性校验
python3 -m molassembly.cli fragments export --db out/molassembly.db --out out/fragments.json
python3 -m molassembly.cli fragments validate --db out/molassembly.db
python3 -m molassembly.cli fragments validate --db out/molassembly.db --json --strict
```

> `--json` 导入保留片段原有的 `fragment_id`；`--dir` 目录导入会按「文件名 + 结构哈希」重新生成 id，因此与 JSON 导入的 id 可能不同（以 `fragments list` 结果为准）。后续配置/命令中的片段 id 请使用实际列表中的值。

#### 3.4 配置 core 与 layers

单片段核心（`examples/assembly.json`，默认 `layers=2`、4 个示例片段参与组合）：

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

两片段核心（`examples/assembly_two_unit_core.json`，核心由片段 A、B 先拼成，`layers=1`）：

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

关键字段：

| 字段 | 含义 |
|---|---|
| `core.units` | 核心片段 id 列表：**1 个或 2 个** |
| `core.joins` | 2 个片段时，`[(A 的位点序号, B 的位点序号)]` |
| `core.open_sites` | 核心拼好后左右臂的位点序号 `[L, R]`；缺省 = 自动选（对称类代表 + 最远位点） |
| `layers` | **每个臂**延伸的片段层数 n（总片段数 = 核心单元数 + 2n；n=0 时核心即产物） |
| `fragment_ids` | 参与组合的片段；缺省 = 库中全部 |
| `min_inner_sites` | 内层片段最少位点数（默认 2） |
| `growth_site_strategy` | 生长位点选择：`farthest`（默认；**拓扑距离最远** + 对称序/原子索引确定性打破并列，与构象细节无关）/`first`/`all` |
| `n_workers` / `chunk_size` | 进程数（0=自动）/ 每个并行 chunk 的作业数 |
| `max_products` / `max_states_per_layer` | 规模上限（剪枝） |
| `dedupe_against_db` | 最终产物与 DB 已有分子去重（默认 `true`） |
| `assess_intermediates` | 默认只评估最终产物；`true` 时 **core 种子 + 每层 arm 中间态**也并行评估并入库（arm 的 status=pass/warn/reject；core 保留 status=core 但写 assessment/scores），`stats.assessed` 计入中间态；CLI：`assembly run --assess-intermediates` |
| `symmetric` | 默认 `false`；`true` 时只枚举 C2 对称产物（CORE 对称位点 + 两臂相同 fragment/对称位点） |
| `store_intermediates` | **`layers>0` 时必须为 `true`**（线性链父节点/回放依赖中间态入库；`false` 会抛 ValueError 拒绝运行；`layers=0` 无中间态可存） |
| `xtb_filter` | 默认关闭；启用时每步 splice 后 `xtb --opt --gfn 1` 优化并用连接位点二面角过滤（默认 60°），超阈值分支丢弃；CLI：`--xtb-opt` 等 |
| `assess.relax` / `assess.pass_score` 等 | 评估与评分参数（见 [02 §6](docs/02_improvement_plan.md#6-配置参考molassemblyconfigpy已实现)） |

#### 3.5 运行组合

```bash
# 方式 1：配置文件（推荐）
python3 -m molassembly.cli assembly run --db out/molassembly.db --config examples/assembly.json

# 方式 2：命令行直接指定核心/层数/片段库（这里限定 4 个示例片段，避免组合爆炸）
python3 -m molassembly.cli assembly run --db out/molassembly.db \
    --fragments examples/fragments.json \
    --core-units frag-5904d865 \
    --fragment-ids frag-5904d865,frag-4eeeb91f,frag-6fc03e72,frag-3b858c28 \
    --layers 2 \
    --workers 8

# 方式 3：两片段核心（核心先拼，再各臂延伸 1 层）
python3 -m molassembly.cli assembly run --db out/molassembly.db \
    --fragments examples/fragments.json \
    --core-units frag-4eeeb91f,frag-6fc03e72 --core-joins "0,0" \
    --layers 1
```

常用 `assembly run` 参数：

| 参数 | 说明 |
|---|---|
| `--config PATH` | 加载 JSON 配置；命令行显式给出的 `--layers/--workers/--fragment-ids/...` 会覆盖配置中的对应字段（其余字段保持配置值） |
| `--fragments PATH` / `--fragments-dir DIR` | 片段库来源（JSON / .mol 目录）；不传则从 DB 读取 |
| `--core-units id[,id]` | 核心片段（1 或 2 个） |
| `--core-joins "i,j"` | 两片段核心的拼接位点序号 |
| `--layers N` | 每臂延伸层数 |
| `--fragment-ids a,b,c` | 参与组合的片段白名单 |
| `--workers N` | 进程数（0=自动） |
| `--max-products N` / `--max-states N` | 最终产物上限 / 每层中间态上限 |
| `--growth-strategy {farthest,first,all}` | 延伸位点策略（`farthest` = 拓扑距离最远 + 确定性 tie-break） |
| `--torsion-samples N` | 绕新键轴二面角采样数（0/1 关闭） |
| `--relax` | 评估时做局部 MMFF 松弛 |
| `--quiet` | 不打印进度 |

#### 3.6 查询产物与运行记录

```bash
# 查询最终产物（默认 --kind product、--limit 20）：按层/状态/分数/分子式/InChIKey 过滤，排序分页
python3 -m molassembly.cli products list --db out/molassembly.db --layer 2 --min-score 0.7
python3 -m molassembly.cli products list --db out/molassembly.db --kind product --order-by score_total --descending --limit 20
python3 -m molassembly.cli products list --db out/molassembly.db --json

# 查看单个节点详情（含评估、位点、装配信息）
python3 -m molassembly.cli products show --db out/molassembly.db --id 1

# 更新状态 / 级联删除子树
python3 -m molassembly.cli products update --db out/molassembly.db --id 1 --status warn
python3 -m molassembly.cli products delete --db out/molassembly.db --id 1

# 统计与运行记录
python3 -m molassembly.cli stats --db out/molassembly.db
python3 -m molassembly.cli runs list --db out/molassembly.db
python3 -m molassembly.cli runs show --db out/molassembly.db --run-id <run_id>
```

#### 3.7 追溯与回放校验

```bash
# 装配链（核心 → 各层片段 → 产物）
python3 -m molassembly.cli trace --db out/molassembly.db --id 1

# 追溯某个原子的来源片段
python3 -m molassembly.cli trace --db out/molassembly.db --id 1 --atom 5

# 打印后代装配树
python3 -m molassembly.cli trace --db out/molassembly.db --id 1 --tree

# 回放重建 + 原子来源强校验，并同时导出该分子到 SDF
python3 -m molassembly.cli trace --db out/molassembly.db --id 1 --verify --sdf out/mol.sdf
```

> 导出的 SDF 带按片段编号的 atom map 与 `atom_sources_rle` provenance 属性，可被 RDKit 读回；`molassembly dedupe --mol out/mol.sdf` 可正确识别其身份。`--verify` 会从 core 出发按库内记录的位点重放全部拼接，逐节点比对 InChIKey/原子数/原子来源。**校验失败通常意味着装配链或原子映射损坏，而不是「回放工具坏了」**。前提是片段库中对应片段的结构未变（片段以 `fragment_id` 标识，被引用后应视为不可变）。

#### 3.8 导出

```bash
# SDF：结构 + provenance 属性 + 按片段着色的 atom map
# 注意：export 默认只导最终产物（--kind product）；--kind all 可包含 core/arm 中间态
python3 -m molassembly.cli export --db out/molassembly.db --format sdf --out out/products.sdf

# CSV：产物摘要表
python3 -m molassembly.cli export --db out/molassembly.db --format csv --out out/products.csv

# JSONL：逐行完整记录（--include-molblock 可包含坐标）
python3 -m molassembly.cli export --db out/molassembly.db --format jsonl --out out/products.jsonl --include-molblock

# 只导出某一层/高于某分数的产物
python3 -m molassembly.cli export --db out/molassembly.db --format sdf --out out/top.sdf \
    --kind product --layer 2 --min-score 0.7
```

#### 3.9 单分子评估与去重检查

```bash
# 直接评估一个 SMILES（不写库）：结构合理性/位阻/平面性/可合成性 + 评分
python3 -m molassembly.cli assess --smiles "c1ccc(-c2ccncc2)cc1"
python3 -m molassembly.cli assess --smiles "c1ccc(-c2ccncc2)cc1" --relax --json

# 检查某个分子是否已在装配产物库中（InChIKey 去重查询；查 products 表，不含 fragments 片段库）
# 退出码：找到返回 0，未找到返回 1（便于脚本判断）
python3 -m molassembly.cli dedupe --db out/molassembly.db --smiles "c1ccc(-c2ccncc2)cc1"

# 多套唯一标识 / 多语义去重键（InChI/InChIKey/SMILES/连通性/互变异构/MolHash…）
python3 -m molassembly.cli identify --smiles "c1ccccc1"
python3 -m molassembly.cli identify --smiles "c1ccccc1" --json --mode connectivity
python3 -m molassembly.cli identify --smiles "c1ccccc1" --compare-smiles "C1=CC=CC=C1"
```

> 所有子命令的完整参数以 `python3 -m molassembly.cli <subcommand> --help` 为准。

#### 3.10 新增命令速查

| 命令 | 作用 | 示例 |
|---|---|---|
| `python3 -m molassembly <sub>` | 与 `python3 -m molassembly.cli <sub>` 等价的短入口 | `python3 -m molassembly --help` |
| `identify` | 计算 InChI/InChIKey/SMILES/连通性/互变异构/MolHash 等多套标识，或对比两种语义 | `python3 -m molassembly identify --smiles "c1ccccc1" [--json] [--mode inchi_key] [--compare-smiles ...]` |
| `fragments export` | 把 DB 中的片段注册表导出为 `fragments.json` | `... fragments export --db out/molassembly.db --out out/fragments.json [--ids a,b]` |
| `fragments validate` | 校验片段可用于组合（组分/3D/位点数/核心/内层/端基） | `... fragments validate --db out/molassembly.db [--json] [--strict]` |
| `fragments ingest` | CSV 片段增量导入（去重 + 3D 获取/优化） | `... fragments ingest --db out/molassembly.db --csv examples/fragments.csv [--method auto]` |
| `fragments ingest-log` | 查看某次 CSV 导入的逐行状态 | `... fragments ingest-log --db out/molassembly.db --run-id <run_id> [--state READY]` |
| `core suggest` / `core extract` | 推荐核心 / 生成 assembly 配置 | `... core suggest --db ... --top 5`；`... core extract --db ... --out out/core.json` |

#### 3.11 CSV 片段提供流水线与自动核心

```bash
# 1) 建库 + 第一批 CSV 导入（状态机：校验→去重→3D 获取→READY）
python3 -m molassembly.cli init-db --db out/molassembly.db
python3 -m molassembly.cli fragments ingest --db out/molassembly.db --csv examples/fragments.csv

# 2) 第二批 CSV（1 重复 + 2 新片段；演示跨批 InChIKey 去重）
python3 -m molassembly.cli fragments ingest --db out/molassembly.db --csv examples/fragments_batch2.csv

# 3) 查看导入批次与逐行状态（READY/DUPLICATE/FAILED/SKIPPED）
python3 -m molassembly.cli fragments ingest-log --db out/molassembly.db --run-id <run_id>

# 4) 从片段库自动推荐/生成核心配置
python3 -m molassembly.cli core suggest --db out/molassembly.db --top 5
python3 -m molassembly.cli core extract --db out/molassembly.db --out out/core.json --layers 2

# 5) 用自动核心组合（或直接 assembly run --core-units auto）
python3 -m molassembly.cli assembly run --db out/molassembly.db --config out/core.json
python3 -m molassembly.cli assembly run --db out/molassembly.db --core-units auto --auto-core-strategy most-rings --layers 2
```

> 3D 优化默认 `--method auto`：检测到外部 xTB 则用 GFN2-xTB，否则回退力场（本机未装 xTB 时即走力场）；生产环境可 `--method xtb --require-xtb` 强制 xTB。CSV 必需 `smiles` 列（可选 `name`/`id` 列），重复片段按完整 InChIKey 去重；`--dry-run` 只演练、`--overwrite` 覆盖旧记录。详见 [docs/06_csv_pipeline.md](docs/06_csv_pipeline.md)。

---

## Python API 快速示例

除 CLI 外，所有能力都可以作为库调用（相同配置、相同结果）：

```python
from molassembly import examples
from molassembly.config import load_assembly_config
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.assembly import run_assembly
from molassembly.provenance import replay_product, verify_provenance, format_lineage, export_sdf

# 1) 生成示例片段库 + 配置（等价于 scripts/make_examples.py / demo）
paths = examples.write_examples("demo_output")
lib = FragmentLibrary.from_json(paths["fragments_json"])
cfg = load_assembly_config(paths["assembly_json"])

# 2) 建库 + 运行组合（run_assembly 会把片段与 core/arm 节点写入 DB）
with Database("demo_output/molassembly.db") as db:
    result = run_assembly(db, lib, cfg)
    print("run:", result.run_id, "| 最终产物:", len(result.final_product_ids))

    # 3) 查询（按分数排序）
    top = db.list_products(kind="product", limit=5, order_by="score_total", descending=True)
    for p in top:
        print(p.product_id, p.layer, p.inchi_key, p.formula, f"{p.total_score:.3f}", p.status)

    # 4) 追溯 + 回放校验
    if top:
        pid = top[0].product_id
        print(format_lineage(db, pid, lib))          # 装配链文本
        print(verify_provenance(db, lib, pid)["ok"]) # 逐原子来源校验
        rep = replay_product(db, lib, pid)           # 从 core 重放
        print("replay:", rep.ok, rep.final_inchi_key)

    # 5) 导出
    export_sdf(db, "demo_output/products.sdf")
```

---

## 配置字段说明

配置为纯 dataclass（`src/molassembly/config.py`），可由 JSON 加载（`load_assembly_config`），未知字段忽略，所有生效配置会写入 `runs.config_json` 以便复现。完整字段表见 [02 §6](docs/02_improvement_plan.md#6-配置参考molassemblyconfigpy已实现)。

| 配置组 | 关键字段（默认） | 说明 |
|---|---|---|
| `core` | `units`（1–2 片段）、`joins`、`join_bond_type`、`open_sites` | 核心定义；`join_bond_type=0` 按两个位点 H 数自动（2H+2H→双键），也可显式 1/2；`open_sites` 缺省自动 |
| 组合 | `layers=2`、`fragment_ids=None`、`min_inner_sites=2`、`allow_terminal_monotopic=True`、`growth_site_strategy="farthest"`、`max_products=None`、`max_states_per_layer=None`、`dedupe_against_db=True`、`assess_intermediates=False`、`store_rejected=False`、`store_intermediates=True`（`layers>0` 时必须）、`n_workers=0`、`chunk_size=64`、`run_id=""` | 组合语义/规模/并行/存储 |
| `splice` | `target_bond_length=1.54`（双键默认 1.34）、`bond_type=0`（auto，按位点 H 数）、`sanitize=True`、`torsion_samples=24` | 单步拼接几何；`torsion_samples` 为绕新键轴二面角采样数（0/1 关闭）；删两个位点 H 与 proper rotation 为内部固定行为 |
| `xtb_filter`（`XtbFilterConfig`） | `enabled=False`、`xtb_bin="xtb"`、`gfn="1"`、`max_dihedral_deg=60`、`timeout_sec=600`、`require_xtb=True` | 每步 splice 后 xTB 优化 + 连接位点二面角过滤（可选，成本高） |
| `prep`（`PrepConfig`） | `method="auto"`（auto/ff/xtb/none）、`ff="MMFF"`、`seed=0xF00D`、`xtb_bin="xtb"`、`xtb_gfn="2"`、`xtb_extra_args=()`、`xtb_timeout_sec=900`、`require_xtb=False`、`n_workers=0` | 片段 3D 获取/两阶段优化：ETKDG→力场→xTB（可选 GFN2）；auto 在 xTB 不可用时回退力场 |
| `ingest`（`IngestConfig`） | `smiles_col="smiles"`、`name_col="name"`、`id_col=""`、`limit=None`、`dry_run=False`、`overwrite=False`、`report_json=""`、`prep=PrepConfig()` | CSV 片段增量导入流水线（状态机/去重/3D 获取）；由 `fragments ingest` 使用 |
| `site`（`SiteConfig`） | 通用默认 `elements=("C","N","O","S")`、`include_methyl=True`；**CSV 流水线/`fragments build` 的默认 UI 为仅 C + 排除甲基**，新键键级由两位点 H 数自动决定（见下方"化学规则"） | **仅构建 `FragmentLibrary`/片段入库时使用；不在 assembly JSON 中**（旧 JSON `site` 段静默忽略）；片段 3D 生成 seed 属 `FragmentLibrary(seed=...)` |
| `assess` | 位阻 `vdw_scale_clash=0.82`/`vdw_scale_severe=0.70`/`max_severe_clashes=0`；平面性 `aromatic_ring_rmsd_max=0.12`/`junction_dihedral_max=75`；可合成性 `max_sascore=6.5`/`reject_sascore=8.5`；评分 `weights`/`pass_score=0.62`；松弛 `relax=False`/`relax_max_iters=300`/`relax_radius=6.0` | 结构评估阈值与评分 |

> `site`/`seed`/`allow_multisite_atom`/`remove_h`/`rigid_align` 已不是 assembly JSON 字段（旧 JSON 中的这些键会被静默忽略）；`store_intermediates` 在 `layers>0` 时必须为 `true`；`growth_site_strategy="farthest"` = 拓扑距离最远 + 对称序/原子索引确定性 tie-break（与构象细节无关）。

---

## 设计约定

| 约定 | 内容 |
|---|---|
| 索引 | 所有原子索引都是**所属分子内 0-based**；跨接口不混用 1-based |
| molblock | V2000、**含显式 H 与 3D 坐标**；片段/产物都以 molblock 作为可持久化结构载体 |
| 分子身份 | 默认 **完整 27 字符 InChIKey**（`kind='product'` 全局唯一键）；`identity.py` 另提供完整 InChI / canonical SMILES / 连通性（去立体+去同位素）/ 互变异构 / MolHash / 分子式预筛等语义模式；**身份只由 2D 图 + 显式立体标签决定（计算前剔除 3D 构象与 atom map）**，InChI 失败时跨 run 去重用 canonical SMILES 兜底 |
| 去重 | **仅最终产物 `kind='product'`** 全局 InChIKey 唯一（SQLite 部分唯一索引）；`core/arm` 允许跨 run 重复，供回放/审计；运行内中间态去重键为 `(InChIKey, 开放位点签名)` |
| 确定性 | 同配置 + 同片段库 → 同产物集合与顺序；片段 3D 生成使用 `FragmentLibrary(seed=0xF00D)`（不属于 `AssemblyConfig`）；拼接无随机性；延伸位点选择基于**拓扑距离 + 对称序/原子索引确定性 tie-break**（不依赖 3D 构象，同一片段库经 JSON 往返/多 workers 结果一致） |
| 依赖 | 仅标准库 + `rdkit` + `numpy`；库模块不 `print`（CLI 除外），日志用 `logging` |
| 数据格式 | 入库/接口返回值必须 JSON 可序列化（numpy 标量显式转 float/int） |
| 禁止项 | 不访问网络、不读取项目外路径、不修改原仓库快照（源码不随项目分发） |

---

## 测试方法

```bash
cd molecule_assemble

# 全量测试（离线，pytest；pyproject 已配置 testpaths=["tests"]）
uv run pytest tests/ -q
python3 -m pytest -q

# 按模块运行
python3 -m pytest tests/test_chem.py -q
python3 -m pytest tests/test_fragments.py -q
python3 -m pytest tests/test_db.py -q
python3 -m pytest tests/test_assess.py -q
python3 -m pytest tests/test_provenance.py -q
python3 -m pytest tests/test_assembly.py -q
python3 -m pytest tests/test_config.py -q
python3 -m pytest tests/test_identity.py -q
python3 -m pytest tests/test_original_repo.py -q
python3 -m pytest tests/test_prep.py -q
python3 -m pytest tests/test_pipeline.py -q
python3 -m pytest tests/test_core.py -q
python3 -m pytest tests/test_cli.py -q
```

当前测试套件共 **204 个测试全部通过**（`uv run pytest tests/ -q`；collect 分项：chem 27 / assess 44 / db 29 / assembly 23 / provenance 15 / fragments 11 / cli 13 / config 8 / identity 9 / original_repo 2 / prep 8 / pipeline 9 / core 5）。约定：测试离线、快速（单文件 < 30 s）、使用 `tmp_path`、不写项目目录外文件。

**性能基准**（方法学与指标定义见 [docs/04_benchmark.md](docs/04_benchmark.md)；原始数据待 `docs/04_benchmark_data.md`）：

```bash
python3 scripts/benchmark.py                       # 默认 1/2/4/8 进程
python3 scripts/benchmark.py --workers 1,4,8 --layers 2
python3 scripts/benchmark.py --out docs/04_benchmark_data.md
```

基准脚本包含：单次 splice 微基准、1/2/4/8 进程并行扩展性、跨进程结果确定性校验，输出 Markdown + JSON 原始数据。

**正式基准摘要**（16 核 / Python 3.13.5 / RDKit 2025.09.6；`layers=2`、4 个示例片段、每配置独立 DB）：splice **1.79 ms/op**（558.6 ops/s）、assess **6.24 ms/op**（160.2 ops/s）；1/2/4/8 workers 组合耗时 **27.53 / 13.75 / 7.90 / 5.22 s**（speedup 1.00 / 2.00 / 3.48 / 5.27，并行效率 1.00 / 1.00 / 0.87 / 0.66），四种配置最终产物集合完全一致（**2078**）；回放校验 `product#572` 通过（13.39 ms）。完整表格/原始数据见 [docs/04_benchmark.md](docs/04_benchmark.md) 与 [docs/04_benchmark_data.md](docs/04_benchmark_data.md)。

---

## 项目状态与限制

**已实现并经过集成验证（以代码为准）**：数据模型/配置（`models.py`/`config.py`）、单步拼接与位点识别（`chem.py`）、片段库（`fragments.py`）、**CSV 片段提供流水线（`pipeline.py` 状态机 + `prep.py` 两阶段 3D + `core.py` 核心自动提取）**、多套唯一标识/多语义去重键（`identity.py`）、结构评估（`assess.py`）、SQLite 数据层（`db.py`，schema v2 + `existing_smiles` 兜底去重 + `fragment_ingest_rows`）、逐层并行组合（`assembly.py`，支持 `--core-units auto`）、溯源/回放/导出（`provenance.py`）、命令行（`cli.py` + `__main__.py`，新增 `identify`/`fragments ingest/ingest-log/export/validate`/`core suggest/extract`）、示例片段与配置生成（`examples.py` + `scripts/make_examples.py`）。

本轮要点：**身份计算剔除 3D 构象/atom map**（InChI 不再因构象差异产生不同 key）；InChI 失败时最终产物跨 run 去重使用 canonical SMILES 兜底；**原仓库清理**：预组合产物与原型源码均已删除、不再随项目分发，仅保留两个输入片段于 `examples/original_repo/`（见「已知限制」）；**CSV 片段提供流水线**：增量导入状态机 + 片段级 InChIKey 去重 + ETKDG/力场/xTB 两阶段 3D（xTB 可选、auto 回退）+ `core suggest/extract` 自动核心 + `assembly run --core-units auto`；**回放校验**模拟 arm molblock 跨进程序列化边界（修复新手性中心回放误报 InChIKey mismatch）；**中间态评估**新增 `assembly run --assess-intermediates`（core + arm 一起评估）；`python3 -m molassembly.cli demo --workdir /tmp/demo_test --layers 2 --workers 4 --force` 已由项目维护者端到端验证通过（片段→组合→评估→去重→查询→追溯回放→导出，4568 拼接/2078 产物/570 arm）；`python3 -m pip wheel --no-deps .` 可构建 `molassembly-0.2.0` wheel，安装后 `molassembly --help` 可用；`uv run pytest tests/ -q` 当前 **204 passed**。

**当前偶联化学规则（v0.2.3）**：结合位点仅允许**碳原子**、**甲基（CH3）不作为位点**；新键键级由两位点 H 数决定：**1H+1H → 单键，2H+2H → 双键，1H+2H（或其它不匹配）不成键**；**2H+2H 还要求两位点碳均为饱和 C（成键前不含双键/芳香键）**；非碳/甲基/乙基 CH2 位点直接拒绝；乙基上的 2H 碳（R–CH2–CH3）同样不作位点。**=CH2 默认作为 1H 单键位点**（删除一个 H、保留原 C=C），由 `allow_unsaturated_2h_as_1h=true` 控制，片段侧 `ingest` 与组合侧 `assembly.splice` 默认都为 true；设为 false 可恢复“排除不饱和 2H 碳”的旧规则。

**每个新键独立判定：core/中间体的左、右两侧可以一侧单键、另一侧双键**（例如左侧 1H 端基成单键、右侧 2H 端基成双键），不要求整个分子所有新键同型。 **对称组合模式**（`assembly run --symmetric`）：CORE 取对称位点（1 个或 2 个相同 fragment），两臂使用相同 fragment 的对称位点逐层生长，只枚举 C2 对称产物。

**可选：每步拼接后 xTB 优化 + 连接位点二面角过滤**（`assembly run --xtb-opt`，GFN1，默认阈值 60°）：每次 splice 后运行 `xtb --opt --gfn 1`，计算新键连接位点二面角，超过阈值则丢弃该分支继续尝试其他片段；代价很高，适合小规模/重点分支。`fragments ingest`/`fragments build` 默认 `--site-elements C` 且排除甲基；`assembly` 自动按 H 数决定键级（`--core-open-sites` 可指定核心左右臂开放位点）。

**已知限制**：

- 组合数随 `layers` 指数增长，必须结合 `fragment_ids` / `max_states_per_layer` / `max_products` / 对称去重 / 评估剪枝使用；
- 当前只做**线性链**（每层每臂接 1 个片段），不做分支/环状组合（可扩展方向）；
- 片段 `fragment_id` 被产物引用后应视为**不可变**（否则历史产物 `replay_product` 会因 InChIKey 不一致而拒绝）；
- SQLite 单写者：组合主进程串行写库，worker 不写库；
- `store_intermediates` 在 `layers>0` 时必须为 `true`（线性链 `parent_id`/回放依赖真实中间节点；显式 `false` 会被拒绝；`layers=0` 无中间态可存）；中间态入库使 DB 体积随节点数增长，轻量中间态为未来优化方向；
- **本文档不承诺任何性能数字**（绝对耗时随环境变化）；并发效率/吞吐/内存的实际数据以 [docs/04_benchmark.md](docs/04_benchmark.md) 的正式实测为准（含 1/2/4/8 workers 扩展性与确定性校验）；
- 原仓库（Tiny-Cube/Molecule_Splicing_3D，MIT）的**原型源码与预组合产物均已删除、不再随本项目分发**；
  仅保留其两个输入片段于 `examples/original_repo/`（`mol.mol` 苯、`chain.mol` 链状醚），可直接导入：
  `python3 -m molassembly.cli fragments import --db out/m.db --dir examples/original_repo/`。

---

## 文档索引

- [docs/architecture.md](docs/architecture.md) —— 架构/分层/数据流/扩展点（新人先读）

| 文档 | 内容 |
|---|---|
| [README.md](README.md) | 项目总览、快速开始、配置说明（本文件） |
| [docs/01_repo_analysis.md](docs/01_repo_analysis.md) | 原始仓库逐文件分析、算法原理、**代码级问题清单 P01–P20**、与原目标的差距 |
| [docs/02_improvement_plan.md](docs/02_improvement_plan.md) | 四条需求的改进方案：SQLite 表设计/去重、评估指标/阈值/评分、Phase L/R 并行架构与复杂度分析、AtomSource/RLE/装配树/回放/导出 |
| [docs/INTERFACES.md](docs/INTERFACES.md) | 模块接口契约（权威：数据结构、签名、工程约定） |
| [docs/03_usage.md](docs/03_usage.md) | 详细使用指南：完整 CLI 参考、配置、Python API、追溯/导出、排错 |
| [docs/04_benchmark.md](docs/04_benchmark.md) | 性能基准：方法学、指标定义、环境、实测结果与数据文件说明（数字以实测为准） |
| [docs/05_molecule_identity.md](docs/05_molecule_identity.md) | 多套分子唯一标识方案调研 + 本项目多语义去重策略（InChIKey 之外：完整 InChI/SMILES/连通性/互变异构/MolHash 等） |
| [docs/06_csv_pipeline.md](docs/06_csv_pipeline.md) | CSV 片段提供流水线：状态机 + 3D 获取（力场/xTB 两阶段）+ 核心自动提取 |
| [docs/molassembly_技术报告.pdf](docs/molassembly_技术报告.pdf) | 项目技术报告 PDF（由 `scripts/build_report.py` 生成） |

---

## License

本项目采用 **MIT License**，见根目录 [LICENSE](LICENSE)（Copyright © 2026 Tiny-Cube）。

原始原型 [Molecule_Splicing_3D](https://github.com/Tiny-Cube/Molecule_Splicing_3D) 同样以 MIT 协议发布，是本项目的算法来源与对照；
其源码不随本项目分发（可访问上游仓库），本项目仅保留其两个输入片段作为示例数据。
