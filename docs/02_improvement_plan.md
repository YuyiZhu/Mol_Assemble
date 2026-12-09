# 02 · 改进方案：core 逐层扩张的分子组合系统

> 文中的 `upstream/` 指上游原型仓库 [Tiny-Cube/Molecule_Splicing_3D](https://github.com/Tiny-Cube/Molecule_Splicing_3D)（MIT）的只读快照路径；该源码不再随本项目分发。
> **文档定位**：把原始原型 `Molecule_Splicing_3D`（两分子 3D 向量对齐拼接）升级为 `molassembly` 的总体设计说明，逐项对应四条需求：轻量数据库、结构评估、高效并行组合、片段级可追溯。
> **权威契约**：模块边界与签名以 [`INTERFACES.md`](./INTERFACES.md) 为准；本文负责解释**为什么这样设计**、**语义边界**与**验收口径**。
> **状态标注约定**：
> - **【已实现】** = 仓库当前已有实现，文中给出模块名；具体行为**以代码为准**；
> - **【进行中】** = 由其他成员实现、契约已冻结，交付前以最终代码为准；
> - **【待实现】** = 尚未落地，属于后续迭代；
> - **数字口径**：本文**不含任何 benchmark 数字**；涉及性能处只引用契约中的**设计目标/测试断言**，实际数字见基准报告 [`04_benchmark.md`](./04_benchmark.md)（方法学 + 正式实测数据；原始数据 `docs/04_benchmark_data.md/.json`）。

---

## 1. 总览

### 1.1 四条需求 → 四个子系统

| 需求 | 用户原话要点 | 子系统 | 模块 | 状态 |
|---|---|---|---|---|
| 1 | 「轻量数据库增删改查」+「每组合一个分子与已组合数据库比对去重」 | SQLite 数据层 | `src/molassembly/db.py`、`src/molassembly/models.py` | db 【已实现】（`tests/test_db.py`）；models 【已实现】 |
| 2 | 「结构合理性/可合成性/位阻/平面性判断」 | 结构评估层 | `src/molassembly/assess.py` | 【已实现】 |
| 3 | 「高效并行组合」 | 组合引擎 | `src/molassembly/assembly.py` + `src/molassembly/chem.py` + `src/molassembly/fragments.py` | assembly 【已实现】；chem 【已实现】；fragments 【已实现】 |
| 4 | 「每个片段可追溯」 | 溯源/回放/导出 | `src/molassembly/provenance.py` + `models.py` | 【已实现】（`AtomSource`/RLE/装配树/回放/导出） |
| — | 入口与配置 | CLI / 配置 | `src/molassembly/cli.py`、`src/molassembly/config.py`、`src/molassembly/examples.py` | cli 【已实现】；config/examples 【已实现】 |

### 1.2 分层架构

```
┌────────────────────────────────────────────────────────────────────────────┐
│  CLI / JSON 配置  (python3 -m molassembly[.cli] <subcommand>)              │
│  init-db │ fragments(含 ingest/ingest-log) │ core(suggest/extract) │ ...   │
│  assembly │ products │ trace │ export │ stats │ runs │ assess │ dedupe     │
│  identify │ demo                                                          │
└───────────────┬────────────────────────────────────────────────────────────┘
                │ AssemblyConfig / IngestConfig / PrepConfig
                ▼
┌────────────────────────────────────────────────────────────────────────────┐
│ 片段提供流水线（prep.py · pipeline.py · core.py）                            │
│ · pipeline：CSV 状态机 RECEIVED→VALIDATED→(DUPLICATE|PREPARING→READY/FAILED|SKIPPED) │
│ · prep：ETKDG→力场(MMFF/UFF)→xTB(GFN2，可选；失败回退或 require_xtb)        │
│ · core：自动提取核心（≥2 个 X–H 位点；auto/most-sites/most-rings/smallest…） │
└───────────────────────────────┬────────────────────────────────────────────┘
                                ▼
┌──────────────────────────┐      ┌─────────────────────────────────────────┐
│ 片段库 FragmentLibrary    │      │ 组合引擎 assembly                       │
│ · 3D molblock + 位点元数据│─────▶│ · Core 种子（1–2 片段）                 │
│ · add/add_from_smiles/    │      │ · Phase L：左臂逐层扩张                 │
│   from_directory/JSON     │      │ · Phase R：右臂逐层扩张                 │
└──────────────────────────┘      │ · ProcessPoolExecutor 并行 splice/assess │
                                  │ · 内存去重 + DB 去重 + 剪枝              │
                                  └───────┬──────────────────┬──────────────┘
                                          │                  │
                   ┌──────────────────────▼──┐   ┌───────────▼──────────────┐
                   │ chem：单步拼接原语       │   │ assess：结构评估          │
                   │ · proper rotation（修 -I）│   │ · 硬失败 → reject         │
                   │ · 二面角采样降位阻       │   │ · validity/steric/       │
                   │ · 原子映射 merged→final  │   │   planarity/synth → score │
                   └──────────────────────────┘   │ · 可选 MMFF 局部松弛      │
                                                  └──────────────────────────┘
                                          │
                                          ▼
┌────────────────────────────────────────────────────────────────────────────┐
│ SQLite（WAL）：runs / fragments / products                                 │
│ · 最终产物 kind='product'：InChIKey 部分唯一索引（全局去重）                │
│ · 中间态 kind='core'/'arm'：允许跨 run 重复，支撑装配树/回放                │
│ · atom_sources_json（RLE）/ open_sites_json / seed_json / assessment_json   │
└───────────────┬────────────────────────────────────────────────────────────┘
                │
                ▼
┌────────────────────────────────────────────────────────────────────────────┐
│ provenance：原子映射 / 装配树 / replay_product / verify_provenance          │
│ export_sdf / export_csv / export_jsonl / format_lineage / trace_atom        │
└────────────────────────────────────────────────────────────────────────────┘
```

### 1.3 一次组合运行的数据流

```
0. （新）片段提供：CSV → `fragments ingest`（状态机/去重/prep 3D）→ fragments 入库；`core suggest/extract` 可自动提取核心
1. 读配置 ──▶ AssemblyConfig（dataclass，JSON 可序列化）
2. 片段候选过滤（fragment_ids / 位点数量 / 对称类 / min_inner_sites）
3. 建核心：provenance.build_core（1 或 2 个片段；2 个片段先拼一次）
        └─ 选出 2 个开放位点 L/R；其余位点失效；写 core 节点
4. Phase L（左臂，depth_l=1..n）：
        每层：当前状态 × 候选片段 × attach 对称类 × 延伸位点 → splice → 去重 → 写 arm 节点
5. Phase R（右臂，depth_r=1..n）：对每个左臂完成态重复上述过程，得到最终产物
6. 最终产物：内存去重 ─▶ DB 去重（InChIKey） ─▶ assess ─▶ 批量写 product 节点
7. finish_run：统计写入 runs.stats_json（splice 数、去重数、reject 数、耗时）
8. 查询/追溯/导出：products / trace / export / verify
```

### 1.4 全局不变式（所有模块共同遵守）

| 不变式 | 说明 | 契约/实现依据 |
|---|---|---|
| 0-based 索引 | 所有 `atom_idx/h_idx` 都是「所属分子内 0-based」；CLI/文档不得混用 1-based | `models.py:5`；`INTERFACES.md §3.3` |
| molblock 规格 | V2000、含显式 H、3D 坐标；`Chem.MolToMolBlock(..., kekulize=True)` | `INTERFACES.md §3.1` |
| 分子身份 | 默认完整 27 字符 `InChIKey` 为唯一键；SMILES 用 isomeric `MolToSmiles`；身份由 **2D 图 + 显式立体标签**决定（计算前剔除 3D 构象与 atom map），另有 `identity.py` 的多语义模式 | `INTERFACES.md §3.2`；`chem.mol_properties`；`identity.py` |
| 原子来源 | `atom_sources` 长度必须 == 产物原子数，且顺序与产物原子一致 | `models.py:8`；`provenance.verify_provenance` |
| JSON 安全 | 所有入库/返回值必须 JSON 可序列化（numpy 标量转 float/int） | `INTERFACES.md §1`；`models._json_safe` |
| 确定性 | 同输入同输出；不依赖全局可变状态；排序/分块固定 | `INTERFACES.md §1`；`assembly.py` 的确定性编排 |
| 无网络/无外部状态 | 只依赖标准库 + rdkit + numpy；不访问网络 | `INTERFACES.md §1` |

### 1.5 术语表

| 术语 | 含义 |
|---|---|
| `core`（核心） | 组合起点，由 1 个或 2 个片段组成；有 2 个开放位点（L/R）；`kind='core'`、`layer=0` |
| `arm`（臂中间态） | 核心到最终产物之间的节点；`kind='arm'`、`layer=max(depth_l, depth_r)` |
| `product`（最终产物） | 左右臂都延伸到 `n` 层的节点；`kind='product'`、`layer=n`、`depth_l=depth_r=n`；参与全局去重 |
| `layers = n` | **每个臂**延伸的片段层数；总片段数 = 核心单元数 + 2n；`n=0` 时核心本身即最终产物 |
| 开放位点（OpenSite） | 当前仍可继续成键的 X–H 位点；成键（H 被删除）后即失效 |
| `side` | `"L"`/`"R"`，链两端标签；只用于追溯展示，不参与化学判断 |
| `junction` | 一次拼接形成的新键：原子索引、位点 H、键级、键长、两侧键角 |
| `AtomSource` | 产物中某原子来自哪个片段的哪个原子 |
| RLE | `AtomSource` 列表的行程压缩 JSON：`[["Fxxx", start_frag_atom_idx, count], ...]` |
| 回放（replay） | 从 core 出发，按库内记录的位点与片段重放全部拼接，校验分子身份与原子来源 |
| `seed_json`（核心快照） | 核心定义快照（核心单元、joins、open_sites 等） |
| 片段库 seed | `FragmentLibrary(seed=0xF00D)`：控制片段 3D 生成的随机种子，**不属于** `AssemblyConfig` |

---

## 2. 需求 1：轻量数据库与去重（SQLite）

### 2.1 设计选型

原型的产物只是一个 `.mol` 文件（`upstream/main.py:389-394`），没有身份、没有索引、重复运行直接覆盖。新系统需要承载「逐层组合产生的大量节点 + 每个节点的评估结果 + 装配树关系 + 原子级来源」，因此选择：

| 选型点 | 决策 | 理由 |
|---|---|---|
| 引擎 | **SQLite（Python 标准库 `sqlite3`）** | 零服务、单文件、可随项目分发；满足「轻量」；与 `INTERFACES.md §1` 依赖约束一致 |
| 日志模式 | **WAL** + `synchronous=NORMAL` | 读写并发友好（组合过程中单写多读）、批量写性能好 |
| 连接使用 | 主进程**单写者**；进程池 worker **不连数据库** | SQLite 写锁是库级；避免 worker 写库造成 `database is locked`，也保证去重判定唯一 |
| 事务 | 批量插入用单事务 `transaction()` 包裹 `executemany` | 契约目标：1000 条批量插入 < 0.3 s（测试断言 < 2 s）；WAL 下单事务可减少 fsync 次数 |
| 行序列化 | `models.py` 的 `product_to_row/product_from_row`、`atom_sources_to_json` 等 | 单一序列化来源，避免 db 与其他模块字段漂移 |
| 版本管理 | `PRAGMA user_version`（当前 **`SCHEMA_VERSION = 2`**；v2 新增片段导入状态表 `fragment_ingest_rows`） | 轻量 schema 迁移；`create=True` 打开 v1 旧库时自动补建 v2 表并升级 `user_version`（有回归测试） |

【已实现】`src/molassembly/db.py` 的模块 docstring 明确：`PRAGMA journal_mode=WAL; synchronous=NORMAL; foreign_keys=ON; busy_timeout=30000`；当前 `user_version=2`（v1 旧库 `create=True` 自动升级并补建 `fragment_ingest_rows`）；测试见 `tests/test_db.py`。

### 2.2 表结构（与 `db.py` 实际 DDL 对齐）

#### `runs` —— 一次组合运行

```sql
CREATE TABLE runs (
    run_id      TEXT PRIMARY KEY,      -- 形如 20261130-021530-abcdef
    config_json TEXT NOT NULL,         -- 本次 AssemblyConfig 全量快照
    started_at  TEXT NOT NULL,
    finished_at TEXT,
    status      TEXT NOT NULL DEFAULT 'running',   -- running/finished/failed...
    stats_json  TEXT NOT NULL DEFAULT '{}'         -- 各阶段计数、耗时、去重数
);
```

作用：把「这次运行用了什么参数、跑了多少任务、去重多少、耗时多少」固化下来；`stage`/`status` 支持中断/失败审计；同一片段库可以跑多组配置做对比。

#### `fragments` —— 片段库

```sql
CREATE TABLE fragments (
    fragment_id   TEXT PRIMARY KEY,    -- 稳定 id（make_fragment_id：name+inchi_key 摘要）
    name          TEXT NOT NULL DEFAULT '',
    molblock      TEXT NOT NULL DEFAULT '',  -- V2000 + 显式 H + 3D
    smiles        TEXT NOT NULL DEFAULT '',
    inchi_key     TEXT NOT NULL DEFAULT '',
    formula       TEXT NOT NULL DEFAULT '',
    n_atoms       INTEGER NOT NULL DEFAULT 0,
    n_heavy_atoms INTEGER NOT NULL DEFAULT 0,
    sites_json    TEXT NOT NULL DEFAULT '[]',  -- list[SiteSpec]
    source        TEXT NOT NULL DEFAULT '',    -- 来源说明/文件路径
    props_json    TEXT NOT NULL DEFAULT '{}',
    created_at    TEXT NOT NULL DEFAULT '',
    updated_at    TEXT NOT NULL DEFAULT '',
    UNIQUE(fragment_id)
);
CREATE INDEX idx_fragments_inchi_key ON fragments (inchi_key);
```

作用：片段的「可变元数据 + 不可变 3D 结构」集中管理；`sites_json` 让组合引擎无需每次重新识别位点；`upsert_fragment` 按主键幂等；`fragment_id + inchi_key` 是回放时定位片段的依据。

> **片段版本语义（当前约定）**：`fragment_id` 一旦被产物引用，其 `molblock` 应视为**不可变**。若需修改片段结构，建议以新 `fragment_id` 入库（或保留旧记录），否则历史产物的 `replay_product` 会因 InChIKey 不一致而报错。`update_fragment` 允许改元数据；结构级变更的版本化策略【待实现/以代码为准】。

#### `products` —— 装配节点（core/arm/product 共用一张表）

```sql
CREATE TABLE products (
    product_id            INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id                TEXT    NOT NULL DEFAULT '',
    kind                  TEXT    NOT NULL DEFAULT 'product',   -- core | arm | product
    layer                 INTEGER NOT NULL DEFAULT 0,           -- core=0；arm=max(depth_l,depth_r)；product=n
    depth_l               INTEGER NOT NULL DEFAULT 0,
    depth_r               INTEGER NOT NULL DEFAULT 0,
    parent_id             INTEGER,                              -- 装配树父节点
    fragment_id           TEXT,                                 -- 本节点新接入的片段（core 为 NULL）
    seed_fragment_ids_json TEXT   NOT NULL DEFAULT '[]',        -- 核心组成片段 id 列表
    smiles                TEXT    NOT NULL DEFAULT '',
    inchi_key             TEXT,                                 -- 分子身份（27 字符）
    molblock              TEXT    NOT NULL DEFAULT '',          -- V2000 + 显式 H + 3D
    formula               TEXT    NOT NULL DEFAULT '',
    n_atoms               INTEGER NOT NULL DEFAULT 0,
    n_heavy_atoms         INTEGER NOT NULL DEFAULT 0,
    exact_mass            REAL    NOT NULL DEFAULT 0.0,
    mw                    REAL    NOT NULL DEFAULT 0.0,
    bond_type             INTEGER NOT NULL DEFAULT 1,
    site_parent_atom      INTEGER,   -- 拼接位点在 parent 分子内的索引
    site_parent_h         INTEGER,   -- 被删除的 parent H
    site_fragment_atom    INTEGER,   -- 拼接位点在 fragment 分子内的索引
    site_fragment_h       INTEGER,   -- 被删除的 fragment H
    side                  TEXT    NOT NULL DEFAULT '',           -- L / R
    atom_sources_json     TEXT    NOT NULL DEFAULT '[]',         -- RLE 压缩的 AtomSource
    open_sites_json       TEXT    NOT NULL DEFAULT '[]',         -- 本节点仍开放的位点（供继续延伸）
    seed_json             TEXT    NOT NULL DEFAULT '',           -- 核心定义/回放所需快照
    status                TEXT    NOT NULL DEFAULT '',           -- pass/warn/reject/intermediate/core
    score_total           REAL    NOT NULL DEFAULT 0.0,          -- 冗余自 assessment.scores.total，便于索引排序
    assessment_json       TEXT    NOT NULL DEFAULT '',           -- AssessmentResult.to_dict()
    created_at            TEXT    NOT NULL DEFAULT '',
    updated_at            TEXT    NOT NULL DEFAULT '',
    FOREIGN KEY (parent_id) REFERENCES products (product_id)
);
```

> 上述列与 `INTERFACES.md §5` 的「products 列至少…」一致；`score_total` 是 `assessment_json.scores.total` 的冗余列，服务于「按分数排序/筛选」，避免解析 JSON。

#### `fragment_ingest_rows` —— 片段 CSV 导入状态（schema v2）

```sql
CREATE TABLE fragment_ingest_rows (
    run_id       TEXT    NOT NULL,   -- 复用 runs.run_id（config_json.kind = 'fragment_ingest'）
    row_index    INTEGER NOT NULL,   -- CSV 行号（0-based）
    name         TEXT    NOT NULL DEFAULT '',
    smiles_input TEXT    NOT NULL DEFAULT '',   -- CSV 原始 SMILES
    smiles       TEXT    NOT NULL DEFAULT '',   -- canonical SMILES
    inchi_key    TEXT    NOT NULL DEFAULT '',
    fragment_id  TEXT,
    state        TEXT    NOT NULL DEFAULT 'RECEIVED',  -- 状态机见 §7.2
    method       TEXT    NOT NULL DEFAULT '',          -- xtb / ff / none
    energy       REAL,                                 -- xTB 总能量(Eh) 或力场能量(kcal/mol)
    error        TEXT    NOT NULL DEFAULT '',
    history_json TEXT    NOT NULL DEFAULT '[]',        -- 状态迁移历史
    created_at   TEXT    NOT NULL DEFAULT '',
    updated_at   TEXT    NOT NULL DEFAULT '',
    PRIMARY KEY (run_id, row_index)
);
CREATE INDEX idx_ingest_rows_run ON fragment_ingest_rows (run_id, state);
```

作用：每次 `fragments ingest` 创建一个 `runs` 记录并逐行持久化导入状态，便于审计「卡在哪一步」、查看重复/失败原因；片段 3D 仍存 `fragments.molblock`，`fragments.props_json["prep"]` 保存 method/力场/xTB 能量与版本等元数据。

### 2.3 去重语义（关键：只对最终产物做全局去重）

**Lead 语义同步 + `db.py` 实现**：

| 层级 | 去重对象 | 键 | 机制 | 目的 |
|---|---|---|---|---|
| 运行内节点级 | 任意新生成的 `core/arm/product` 候选 | **`(InChIKey, 开放位点签名)`**；最终产物 seal 后 `open_sites` 为空 → 退化为纯 `InChIKey` | 主进程内存 `set`（`assembly._dedupe_results`） | 避免重复工作，同时保留「同一中间态从不同剩余位点继续延伸」的分支 |
| 运行内最终产物 | `kind='product'` 候选 | `InChIKey` | 主进程内存 `set` | 同一运行内最终产物唯一 |
| 跨 run 全局 | **仅 `kind='product'`** | `InChIKey`（InChI 失败时 canonical SMILES 兜底） | **SQLite 部分唯一索引** + 插入前 `existing_inchi_keys()` 预查；SMILES 兜底走 `existing_smiles()` + `idx_products_smiles` | 与「已组合数据库」比对去重 |
| 跨 run 中间态 | `kind='core'` / `kind='arm'` | 不去重 | 普通索引 `parent_id`、`fragment_id`；允许跨 run 重复 | 保证装配树完整、支持回放与审计 |

部分唯一索引（`db.py` 实际 DDL）：

```sql
CREATE UNIQUE INDEX ux_products_final_inchi
    ON products (inchi_key) WHERE kind = 'product';
```

> 说明：`INTERFACES.md §5` 写的是「`products.inchi_key` UNIQUE 索引」；按 Lead 的最终语义（只有最终产物全局去重、中间态允许跨 run 重复），实现采用 **partial unique index（`WHERE kind='product'`）**。若后续契约文字更新，以 `db.py` 与 Lead 同步结论为准。

> **为什么中间态去重键要带开放位点签名**：同一中间态分子可能因「从片段的不同剩余位点继续延伸」而构成不同的未来组合空间（如苯环上的邻/间/对位；`growth_site_strategy="all"` 时尤其明显）。若仅按 InChIKey 去重，会错误地把这些分支合并，导致最终产物集合缺失。最终产物 seal 后没有开放位点，因此等价于纯 InChIKey 去重。实现见 `assembly._dedupe_results`（键 `(identity, site_sig)`）。

**多语义身份与兜底（`identity.py` + `db.py`）**：

- 默认去重模式为 **`inchi_key`**（标准 InChIKey，27 字符；区分立体/同位素，不合并互变异构）；`identity.DEDUPE_MODES` 另提供可选的语义模式：
  `inchi`（完整标准 InChI，可逆、更严格）、`smiles`（canonical isomeric SMILES）、`connectivity`（去立体+去同位素）、`tautomer`（TautomerEnumerator 规范化）、`molhash_tautomer`（RDKit MolHash HetAtomTautomer）、`formula`（仅预筛，不唯一）。
  这些模式通过 `identity.dedupe_key(mol, mode)` / `identity.same_molecule(a, b, mode)` / CLI `identify` 使用；**DB 的唯一索引仍以默认 InChIKey 为准**（InChI 为空的结构没有 InChIKey 唯一约束，靠 canonical SMILES 兜底预查/索引），非默认语义去重属于按需分析/扩展能力。
- **身份与 3D 构象无关**：`chem.mol_properties` 与 `identity` 在计算身份前都会剔除 conformer 与 atom map——标准 InChI 会从 3D 坐标推断未显式指定的手性，若直接用带 3D 的分子计算，同一结构可能因构象不同得到不同 InChIKey。
- **InChI 失败的 canonical SMILES 兜底**：极少数结构（特殊价态/金属配合物等）无法生成 InChIKey；最终产物跨 run 去重时，`assembly` 对 `inchi_key` 为空的结构改用 canonical SMILES 查询 `db.existing_smiles(..., kind='product')`（只查最终产物，走 `idx_products_smiles` 索引），避免重复写入。

**插入一致性**：

- `insert_product(rec)`：`kind='product'` 且 `inchi_key` 已存在 → 返回 `None`（重复）；其他节点（core/arm）不受唯一约束。
- `insert_products(recs)`：单事务批量写入，返回 `InsertStats(inserted, duplicates)`；重复键计入 `duplicates`，不抛异常。
- `assembly` 在最终产物落库前先 `existing_inchi_keys(keys)` 分块预查（减少批量插入中的冲突判定开销），再批量插入；统计 `dedupe_db/duplicates`。
- 去重键统一由 `chem.mol_properties` / `identity` 计算（**剔除 3D 构象与 atom map**，只由 2D 图 + 显式立体标签决定），避免不同调用路径/不同构象算出不同身份；InChI 失败时最终产物以 canonical SMILES 兜底去重。

### 2.4 索引设计

| 索引 | 列 | 支撑的查询 |
|---|---|---|
| `ux_products_final_inchi`（UNIQUE, partial） | `inchi_key WHERE kind='product'` | 全局去重、`get_product_by_inchi_key`、`product_exists` |
| `idx_products_kind` | `kind` | 按 core/arm/product 过滤/统计 |
| `idx_products_layer` | `layer` | 按层筛选（含 `min_layer/max_layer`） |
| `idx_products_status` | `status` | 按 pass/warn/reject 过滤 |
| `idx_products_parent_id` | `parent_id` | 装配树：children/ancestors/descendants、级联删除 |
| `idx_products_fragment_id` | `fragment_id` | 「含该接入片段的节点」查询 |
| `idx_products_score_total` | `score_total` | 按评分排序/筛选（`min_score/max_score`） |
| `idx_products_formula` | `formula` | 分子式过滤 |
| `idx_products_smiles` | `smiles` | InChIKey 为空时的 canonical SMILES 兜底去重（`existing_smiles`） |
| `idx_products_run_id` | `run_id` | 按运行导出/统计 |
| `idx_fragments_inchi_key` | `fragments.inchi_key` | 片段按结构查重 |
| `idx_ingest_rows_run` | `fragment_ingest_rows(run_id, state)` | 导入批次/状态的审计与查询 |

索引选择原则：优先覆盖 CLI/README 暴露的高频过滤（`run_id/kind/layer/status/parent_id/fragment_id/score_total/formula`）；不建低选择度的组合索引以免写放大；`inchi_key` 的全局唯一性由部分索引承担，中间态 `inchi_key` 查询走普通列扫描/未来可加非唯一索引（当前 `load_inchi_keys` 等按 `kind` 过滤；若性能需要可加 `idx_products_inchi_key`，【待实现/以代码为准】）；`smiles` 列为 InChI 失败时的 SMILES 兜底去重提供索引（`idx_products_smiles`）。

### 2.5 CRUD / 查询 / 统计 API

| 类别 | 方法（`db.py`，契约 §5） | 验收要点 |
|---|---|---|
| fragments | `upsert_fragment/get_fragment/list_fragments/update_fragment/delete_fragment/count_fragments` | 幂等 upsert；字段校验；分页 |
| 片段去重 | `find_fragment_by_inchi_key(inchi_key)` / `existing_fragment_inchi_keys(keys)` | CSV 流水线按完整 InChIKey 做片段级去重（批内+跨批） |
| 导入状态 | `upsert_ingest_row(run_id, row)` / `list_ingest_rows(run_id, state=None)` / `ingest_row_stats(run_id)` | 逐行状态 + 迁移历史持久化；`ingest-log` 数据源 |
| runs | `create_run/finish_run/get_run/list_runs` | config 快照、状态、stats |
| products 写 | `insert_product/insert_products` | 单条/批量事务；重复返回 `None`/计入 duplicates |
| 去重兜底 | `existing_smiles(keys, *, kind='product')` | InChIKey 为空的结构用 canonical SMILES 分块预查（SMILES 兜底） |
| products 读 | `get_product/get_product_by_inchi_key/product_exists/existing_inchi_keys/load_inchi_keys/list_products/iter_products/count_products` | 过滤/排序/分页；大表流式 `iter_products` |
| 维护 | `update_product`（白名单字段）、`delete_product(cascade=True)`（递归删后代，返回删除数）、`vacuum` | 白名单防误改；级联完整 |
| 装配树 | `get_children/get_ancestors(root-first, 不含自身)/get_descendants` | 回放与 lineage 查询基础 |
| 统计 | `stats()` | 总数/分 kind/分 status/分 layer/最高分等 |

### 2.6 存储与扩展性

- **容量估算**：单节点主要体积是 `molblock`（V2000 文本）与 `atom_sources_json`（RLE 后近似「片段块数」量级）。组合层数增加时节点数指数增长，DB 体积同步增长。README 不承诺具体行数/容量（以实际部署数据为准）。
- **批量与分页**：批量插入走单事务；大结果集查询用 `iter_products(batch_size=1000)` 流式导出，避免一次性 `fetchall` 占内存。
- **可选的 molblock 压缩**：可对 `molblock` 做 zlib 压缩后存 BLOB（体积约降一个量级），但会增加读写复杂度并破坏「直接 SQL 可读」的轻量性；当前不实现【待实现/以代码为准】。
- **维护**：`vacuum()` = `VACUUM` + `wal_checkpoint(TRUNCATE)`；删除大量数据后收缩；WAL 文件会随 checkpoint 回收。
- **并发边界**：单写者（组合主进程）写、多读者（查询/导出）可并发；worker 不持有 DB 连接（见 §4.6）。

### 2.7 测试与验收（`tests/test_db.py`）

契约要求（`INTERFACES.md §5`）覆盖：建库/重开持久化、fragments CRUD、runs、products 批量插入+重复、过滤/排序/分页、lineage 父子/祖先/后代、级联删除、`stats`、WAL 生效、1000 条插入计时宽松断言（< 2 s）。【已实现】`tests/test_db.py`。

---

## 3. 需求 2：结构合理性 / 可合成性 / 位阻 / 平面性评估

> 【进行中】`src/molassembly/assess.py`（owner: assess-engineer），接口契约见 `INTERFACES.md §4`。本节描述**评估体系设计**与默认阈值；具体公式与边界以最终 `assess.py` 实现为准。

### 3.1 四层评估流水线

```
                      ┌─────────────────────────────┐
                      │ 输入：mol（sanitize + 3D）   │
                      │ junction_atoms, context      │
                      └──────────────┬──────────────┘
                                     ▼
 [第 1 层] 化学合法性硬过滤 ──失败──▶ status=reject, hard_failures=[...]
      · sanitize / 不连通 / 价态 / 禁用元素 / 自由基 / 形式电荷 / severe clash
                                     ▼ 通过
 [第 2 层] 指标计算 metrics
      · validity: n_atoms/n_heavy/mw/rotatable_bonds/fsp3…
      · steric: min_contact_ratio/n_clashes/n_severe_clashes/clashes_before/after
      · planarity: ring_max_rmsd/ring_max_dev/plane_rmsd/plane_fraction/junction_dihedral
      · synth: sascore/n_pains/n_brenk/n_undefined_stereo/n_small_rings/n_aromatic_rings
      · junction: bond_length/parent_angle/fragment_angle
                                     ▼
 [第 3 层] 评分 scores（每个 [0,1]）
      · validity / steric / planarity / synth → total（加权平均）
                                     ▼
 [第 4 层] 分级 status
      · reject（硬失败）/ pass（total ≥ pass_score 且无 major flag）/ warn（其余）
                                     ▼
 [可选] MMFF/UFF 局部松弛（relax=True）：返回 relaxed_molblock + 能量/接触前后对比
```

设计原则：

1. **硬失败与软指标分离**：化学上不合法的结构直接 reject，不参与评分；「不够漂亮」（位阻偏大、平面性差、可合成性一般）只降分/给 flag，不误杀。
2. **平面性不轻易 reject**：非平面环（如环己烷椅式）是正常结构，仅作 metric/flag；只有「芳香环严重非平面」「芳环–芳环连接二面角扭转过大」这类真问题才给 flag。
3. **评估只对连接处敏感的部分加严**：`junction_atoms` 用于局部几何（新键长、两侧键角、芳环二面角）与局部松弛固定点。
4. **纯函数/worker 安全**：`assess_molecule` 不原地修改输入 `mol`，可被进程池并发调用；非法输入返回完整 reject 结果而非抛异常（契约 §4）。

### 3.2 硬性失败清单（→ `status="reject"`, `valid=False`）

| flag | 条件 | 相关配置（默认）/实现说明 |
|---|---|---|
| `SANITIZE_FAILED` | `Chem.SanitizeMol` 抛错 | 无开关，硬失败 |
| `INVALID_VALENCE` | `Chem.DetectChemistryProblems` 检出价态问题 | 硬失败 |
| `DISCONNECTED` | 分子不连通（连接处没接上/原子丢失；`MULTIPLE_FRAGMENTS` 为其对应的 major flag） | 硬失败 |
| `FORBIDDEN_ELEMENT` | 原子元素不在允许集合 | `allowed_elements = (H,C,N,O,S,F,Cl,Br,I,P,B,Si)` |
| `RADICAL` | 存在未允许的自由基电子 | `allow_radicals=False` |
| `CHARGE` | 形式电荷超限 | `allow_charges=False`、`max_abs_charge=0` |
| `SEVERE_CLASH` | 严重原子重叠计数超限 | `max_severe_clashes=0`；比例阈值 `vdw_scale_severe=0.70` |
| `HIGH_SA` | SAscore 超过硬上限 | `reject_sascore=8.5` → 硬失败；> `max_sascore=6.5` 只给 major flag |
| `INVALID_INPUT` / `NO_CONFORMER` / `ASSESS_ERROR` | 输入非法（`mol is None`、无 3D conformer、内部异常兜底） | 返回完整 reject 结果，不抛异常 |

> `SMALL_RING`（3/4 元环超 `max_small_rings`）、`UNDEFINED_STEREO`（未定义手性超 `max_undefined_stereo`）、`STERIC_CLASH` 在实现中属于**提示性 flag**，只扣分/降分级，不阻断 pass；`NONPLANAR_AROMATIC`/`JUNCTION_TWIST`/`JUNCTION_ANGLE`/`HIGH_SA`/`PAINS`/`BRENK`/`MULTIPLE_FRAGMENTS` 为 major flag（使 pass 降为 warn）。所有 flag/hard_failure 都是**稳定大写枚举字符串**（契约 §4 列表），DB/CSV 导出直接使用，便于聚合统计（以 `assess.py` 实现为准）。

### 3.3 指标体系与默认阈值

#### 3.3.1 位阻（steric）

重原子非键接触比：

```
ratio(i,j) = d(i,j) / (r_i + r_j)
```

- `r_i` 为范德华半径：H 1.20、C 1.70、N 1.55、O 1.52、S 1.80、F 1.47、Cl 1.75、Br 1.85、I 1.98、P 1.80、B 1.92、Si 2.10，缺失元素回退 1.80（`INTERFACES.md §4`；`chem.VDW_RADII` 同源）；
- 排除拓扑距离 ≤ 2 的原子对（1–2、1–3 键合/邻接对本来就近）；
- 拓扑距离 = 3（1–4 对）使用更宽松阈值 `vdw_scale_14=0.78`（契约建议 ×0.95，实现取 0.78，以代码为准）；
- `include_h_contacts=False` 时只看重原子；评估拼接产物时建议同时看 H 接触（`clashes_before/after` 用于松弛对比）。

| 指标 | 默认阈值/字段 | 处置 |
|---|---|---|
| `vdw_scale_clash` | 0.82：`ratio < 0.82` 记 clash | 计数 `n_clashes`；超过 `max_clashes=6` → warn 级 flag `STERIC_CLASH` |
| `vdw_scale_severe` | 0.70：`ratio < 0.70` 记 severe clash | `n_severe_clashes > max_severe_clashes=0` → 硬失败 `SEVERE_CLASH` |
| `vdw_scale_14` | 0.78（1–4 对专用） | 计入 clash 但阈值更宽 |
| `min_contact_ratio` | 全局最小接触比 | metric，便于排序/诊断 |

#### 3.3.2 平面性（planarity）

| 指标 | 定义 | 默认阈值 | 处置 |
|---|---|---|---|
| `ring_max_rmsd` / `ring_max_dev` | 芳香/共轭环系最好拟合平面的 RMSD / 最大偏差 | `aromatic_ring_rmsd_max=0.12 Å` | 超标 → `NONPLANAR_AROMATIC` flag（report，不轻易 reject） |
| `plane_rmsd` / `plane_fraction` | 整分子平面性统计 | `plane_tolerance=0.25 Å` | 仅 metric，不用于 reject |
| `junction_dihedral` | 新键连接的两个芳环平面二面角（0–90°） | `junction_dihedral_max=75°` | 超标 → `JUNCTION_TWIST` flag |

设计说明：非平面脂肪环（椅式环己烷等）**不应**因「非平面」被判死；平面性评分应仅由芳香环失真、连接处扭转等真问题拉低。

#### 3.3.3 有效性（validity）

| 指标 | 含义 |
|---|---|
| `n_atoms` / `n_heavy_atoms` / `mw` | 规模与分子量 |
| `rotatable_bonds` / `fsp3` | 柔性/饱和度，辅助可合成性判断 |
| `n_aromatic_rings` | 芳香环数量 |
| `valid` / `hard_failures` | 第 1 层硬过滤结果 |

#### 3.3.4 可合成性（synth）

| 指标 | 来源 | 默认阈值/处置 |
|---|---|---|
| `sascore` | RDKit 贡献模块 `SA_Score`（`RDConfig.RDContribDir/SA_Score`；缺失时跳过） | `max_sascore=6.5` → warn；`reject_sascore=8.5` → 硬失败 `HIGH_SA` |
| `n_pains` | `FilterCatalog` PAINS | `use_pains=True`；>0 → `PAINS` flag |
| `n_brenk` | `FilterCatalog` Brenk | `use_brenk=True`；>0 → `BRENK` flag |
| `n_undefined_stereo` | 未定义手性中心数 | `max_undefined_stereo=0` → `UNDEFINED_STEREO` flag |
| `n_small_rings` | 3/4 元环数量 | `max_small_rings=0`；超出 → `SMALL_RING` 提示性 flag（不阻断 pass） |
| `bond_type` 可靠性 | 新键类型：C–C/C–N/C–O 单键最佳，N–N/O–O 等降分 | 评分项 |
| 步骤复杂度 | `context={"layer": n, "n_fragments": N, "bond_type": b}`：层数/片段数越多越难合成 | 评分项 |

#### 3.3.5 连接几何（junction）

| 指标 | 含义 | 评价 |
|---|---|---|
| `junction.bond_length` | 新键实际键长 | 与元素对理想键长比较（`SpliceConfig.target_bond_length` 默认 1.54 Å；后续可按元素对配置） |
| `junction.parent_angle` / `fragment_angle` | 新键与两侧已有键的键角 | 与 sp3 109.5°/sp2 120° 比较，偏差过大 → `JUNCTION_ANGLE` flag |
| `junction_dihedral` | 芳环–芳环连接二面角 | 见平面性 |

### 3.4 评分与状态映射

`AssessmentResult.scores` 必须包含且仅保证 `validity/steric/planarity/synth/total`（契约 §4），全部 `[0,1]`：

```
total = Σ weight_k · score_k / Σ weight_k
weights 默认：validity 0.30, steric 0.25, planarity 0.20, synth 0.25
```

**示意**（具体公式以 `assess.py` 为准）：各分项由对应指标单调映射到 `[0,1]`，例如

```
steric_score   = clamp01(1 − n_clashes/(max_clashes+1) − 2·n_severe_clashes/(max_severe_clashes+1))
planarity_score= clamp01(1 − ring_max_rmsd/aromatic_ring_rmsd_max)（无芳香环时取高分基线）
synth_score    = 由 sascore、PAINS/Brenk、小环、未定义手性、键类型、层数复杂度加权
validity_score = 硬失败=0；否则按 flags/metric 惩罚
```

状态映射（契约 §4）：

```
硬失败任一            → status = "reject"
否则 total ≥ pass_score(0.62) 且无 major flag → status = "pass"
否则                  → status = "warn"
```

补充约定：

- `assess_intermediates=False` 时中间态不经过评估层，`status` 由装配层写为 `intermediate`（arm）或 `core`；`True` 时 **core 种子与 arm 中间态都会评估**：arm 按评估状态（pass/warn/reject）入库，core 保留 `status=core` 但把评估结果写入 `assessment`/`score_total`（CLI：`--assess-intermediates`）。
- `warn_score=0.45` 当前仅记录在 `details["thresholds"]` 中，**不参与状态判定**（契约状态只有 pass/warn/reject 三档；是否拒绝由硬失败决定，不能只按分数误杀）。

### 3.5 可选 MMFF 局部松弛（relax）

| 项 | 设计 |
|---|---|
| 触发 | `AssessConfig.relax=True` 且提供 `junction_atoms` |
| 力场 | `AllChem.MMFFGetMoleculeForceField`；参数不全时退 UFF |
| 固定 | 距连接原子 > `relax_radius=6.0 Å` 的原子 `ff.AddFixedPoint`（避免整体漂移、保留远离连接处的片段构象） |
| 迭代 | `relax_max_iters=300` |
| 输出 | `metrics` 增加 `clashes_before/clashes_after/relax_energy_before/relax_energy_after`；`relaxed_molblock` 返回松弛后 molblock（失败为 `None` 并带 flag） |
| 用途 | 组合引擎可在「入库/导出」阶段对候选产物做一次局部松弛，降低刚性拼接带来的初始位阻；默认关闭以控制耗时 |
| 性能 | 契约目标：常规有机小分子（<120 原子）评估 < 30 ms（不含 relax），relax 开启 < 150 ms；实测 assess 6.24 ms/op（30–80 原子组合产物，单进程，见 [`04 §6.2`](./04_benchmark.md)） |

### 3.6 在组合引擎中的使用

| 场景 | 行为 |
|---|---|
| 最终产物（`kind='product'`） | 默认必评估：`_assess_states` → severity 分流；`reject` 默认不入库（`store_rejected=False`），`pass/warn` 入库并带 `assessment_json`/`score_total` |
| 中间态（`kind='arm'`/`kind='core'`） | 默认不评估（`assess_intermediates=False`，控制耗时）；`assess_intermediates=True` 时 **core 种子 + arm 节点**也**并行评估并入库**（arm 的 `status=pass/warn/reject`；core 保留 `status=core` 但写 `assessment`），`stats.assessed` 计入中间态；中间态的 reject 仍会入库（`store_rejected` 只作用于最终产物，以代码为准） |
| 评估输入 | `assess_molecule(mol, config, junction_atoms=splice 返回的两个成键原子, molblock=..., context={layer,n_fragments,bond_type})` |
| 评估失败 | 捕获异常 → 生成 `status="reject"`/`valid=False` 的兜底结果（不中断整次运行） |
| 剪枝 | 需要时可用 `status`/`total` 做 beam 剪枝（如 `max_states_per_layer` 按分数保留）【可选/待实现】 |

### 3.7 持久化

- `products.assessment_json` = `AssessmentResult.to_dict()`（JSON）；
- `products.score_total` = `scores["total"]` 冗余列，支持 SQL 排序/筛选（`min_score/max_score`）；
- `products.status` = pass/warn/reject/core/intermediate；
- 导出 CSV/SDF 时把 `scores`、`hard_failures`、`flags` 展平为属性，便于外部分析。

### 3.8 测试与验收（`tests/test_assess.py`，契约 §4）

要求覆盖：苯/联苯 → pass；严重原子重叠 / 五价碳 → reject；非平面环不误杀；芳香环共平面得高分；PAINS 分子出 flag；确定性（同输入同分数）；JSON 可序列化；`scores` 键齐全且 ∈[0,1]；relax 开启时有 `relaxed_molblock`。交付时以实际测试文件为准。

---

## 4. 需求 3：高效并行组合架构

> 语义与接口以 `INTERFACES.md §3/§6` 为准；实现见 `src/molassembly/assembly.py`（【已实现】）、`src/molassembly/chem.py`（【已实现】）、`src/molassembly/fragments.py`（【已实现】）。

### 4.1 组合语义形式化

```
产物(n) = [ frag-[ frag-[ frag-[ core ]_0 - frag ]_1 - frag ]_2 - frag ]_n
```

- 核心 = 1 或 2 个片段拼接（2 个片段时按 `CoreSpec.joins` 指定位点对）；
- 核心选出 **2 个开放位点** `L/R`；核心的这两个位点被第一层片段消耗后**失效**；
- 每层在每个臂末端接 1 个片段；`layers=n` ⇒ 每个臂 n 个片段，总片段数 = core 单元数 + 2n；
- 内层（`layer < n`）片段至少 `min_inner_sites=2` 个位点：1 个用于接上游，≥1 个留给下一层；
- 最外层（`layer == n`）允许只有 1 个位点的端基片段（`allow_terminal_monotopic=True`）；
- 一个片段只沿「一条链」延伸，不做分支（分支组合是后续可扩展方向，不在本需求范围）；
- `n=0` 时核心本身即最终产物（见 §4.11 的「待确认」）。

### 4.2 状态模型（内存中的装配节点）

组合引擎在内存中传播的状态（`assembly._state_from_result`）包含：

| 字段 | 说明 |
|---|---|
| `key` | 本次运行内状态序号（确定性编号） |
| `product_id` | 落库后的 DB 主键（未落库为 None） |
| `molblock` | V2000 + 显式 H + 3D（跨进程传输用字符串，worker 内解析） |
| `sources_rle` | `AtomSource` RLE JSON（原子级来源） |
| `open_sites` | `[[atom_idx, h_idx, side], ...]`：继续延伸的候选位点 |
| `inchi_key/smiles/formula/mw/exact_mass/n_atoms/n_heavy_atoms` | 分子身份与描述信息 |
| `depth_l/depth_r/layer/side` | 装配位置信息 |
| `junction` / `junction_atoms` | 本次拼接的连接信息（父/片段位点、键长/键角） |
| `parent_product_id` | 父节点 DB id（装配树边） |
| `fragment_id` | 本节点接入的片段 |
| `assessment`（最终产物） | 评估结果 |

状态在进程间只传**字符串 + 数字 + JSON**，不 pickle `Chem.Mol`；worker 收到 `molblock` 后自行 `load_molblock` 并缓存（见 §4.6）。

### 4.3 Core 种子构建（`provenance.build_core`，【已实现】）

```
输入 CoreSpec{units(1/2), joins, open_sites}
  ├─ 1 个片段：load molblock；sources = 全片段来源；候选位点 = 该片段全部位点
  └─ 2 个片段：按 joins 指定位点 splice(A,B)
        · 失败 → 返回 CoreBuildResult(ok=False, error=...)，整次运行终止（写 run 失败）
        · 成功：sources = A 的来源 + B 的来源（经原子映射合并）
               剩余位点 = 两片段各自去掉已用原子后的位点（映射到新分子索引）
选择 L/R 两个开放位点：CoreSpec.open_sites 指定（按位点列表序号，顺序为 [L,R]）
        或自动：第一个对称类代表 + 距其最远的另一个对称类代表（苯环即对位）
其余位点视为失效（不参与后续延伸）
```

核心节点写库：`kind='core'`、`layer=0`、`parent_id=None`、`seed_fragment_ids=核心片段`、`seed_json=核心快照`。核心的 `open_sites_json` 就是左右臂生长起点。

### 4.4 Phase L / Phase R 逐层扩张

```
                   core (layer 0, 开放位点 L/R)
                        │
        ┌───────────────┴────────────────┐
        ▼ Phase L（左臂）                 ▼ Phase R（右臂，对每个左臂完成态）
  depth_l=1: L 位点 + frag₁ ──▶ arm_1    depth_r=1: R 位点 + frag'₁ ──▶ ...
  depth_l=2: 末端位点 + frag₂ ─▶ arm_2   depth_r=2: ...
      ...                                   ...
  depth_l=n: 最外层 frag_n（可单点端基）  depth_r=n: 最外层 → kind='product'
                                                                      layer=n, depth=n/n
```

**Phase L**：从核心左位点逐层向左延伸，直到 `depth_l=n`，得到全部「左臂完成态」（`kind='arm'`，`layer=n`，`depth_r=0`）。

**Phase R**：对每个左臂完成态，从核心右位点逐层向右延伸；最后一层产生的状态即最终产物（`kind='product'`，`layer=n`，`depth_l=depth_r=n`）。

两阶段设计原因：

1. 把「左右臂笛卡尔积」拆成「先枚举左臂、再逐个扩展右臂」，编排简单、边界清晰；
2. 左臂状态可复用（同一左臂上做完整右臂枚举），避免重复左臂计算；
3. 每层可独立去重/剪枝，内存峰值可控；
4. `depth_l/depth_r/layer` 语义清晰，装配树 parent 链天然线性（当前每节点 1 个父节点）。

### 4.5 片段候选计划与生长位点策略

`assembly._build_plans` 为每个候选片段预计算 `FragmentPlan`：

- `attach_classes`：可用于「接入」的位点（按对称类去重，避免等价组合）；
- `growth`：`attach_atom_idx -> 下一代延伸位点候选`（决定该片段能否作为内层）；
- `can_inner`：是否存在可继续延伸的位点；
- 终端层（`terminal=True`）：所有 attach classes 都可用，`growth` 置为 `[None]`（不再延伸）。

生长位点策略（`AssemblyConfig.growth_site_strategy`，对应 `chem.choose_growth_site/growth_site_options`）：

| 策略 | 行为 | 适用场景 |
|---|---|---|
| `farthest`（默认） | 在剩余位点中选「**拓扑距离（BFS 键数）最远**」者；并列时按对称序/原子索引确定性打破（与 3D 构象细节无关）；例如苯环上自动取对位，链更舒展 | 生成线性、舒展的链；跨片段库构造路径/多 workers 可复现 |
| `first` | 取原子索引最小的位点 | 确定性优先/小规模调试 |
| `all` | 枚举所有不同原子上的剩余位点（对称性被接入点破坏，不按孤立片段对称类去重；等价产物最终按 InChIKey 合并） | 追求组合多样性（组合数显著增加） |

其他约束：实现中**同一原子只允许接一个片段**（`chem.sites_after_attachment` 会让该原子其余 H 位点一并失效；该行为固定，无单独配置项）；`sites_after_attachment` 精确实现「位点消耗即失效」。

### 4.6 并行架构（`assembly.py`，【已实现】）

```
主进程（编排/去重/DB 单写）
  ├─ 片段候选计划 FragmentPlan（主进程预计算）
  ├─ 按 parent 分块构造任务列表 _build_job_tasks（chunk_size 默认 64）
  │    每个 chunk 携带：parent 状态（molblock 只传一次）+ 若干 (fragment, attach, growth) 任务
  ├─ ProcessPoolExecutor(n_workers=0 → max(1, min(8, cpu_count())))
  │    worker 初始化 _worker_init：注入片段库 payload + 配置（一次性建缓存）
  │    worker 内缓存：parent mol（LRU 上限 32 个）+ fragment mol（按 fragment_id）
  │    splice chunk → 返回结构化 dict（molblock/smiles/inchi_key/sources_rle/open_sites/junction/...）
  │    assess chunk  → 返回 AssessmentResult.to_dict()
  ├─ 主进程：_dedupe_results（内存 InChIKey set）→ 逐层状态编排 → _insert_states（DB 批量写）
  └─ 最终产物：DB 去重 → 评估 → 批量入库 → finish_run(stats)
```

关键点：

| 设计点 | 说明 | 原因 |
|---|---|---|
| `ProcessPoolExecutor` | 进程池而非线程池 | RDKit 计算与 Python 序列化/字符串/去重混杂；进程池规避 GIL，隔离内存 |
| worker 初始化缓存 | 片段 mol、受控数量的 parent mol LRU（`_MAX_PARENT_CACHE=32`） | 避免每个任务重复 `MolFromMolBlock`；`parent` 分块只传一次 molblock |
| 只传原始数据 | worker 入参/返回值只含 JSON 可序列化数据（molblock 字符串 + int/float） | `Chem.Mol` 直接 pickle 体积大且易受 RDKit 版本影响；字符串协议稳定 |
| 主进程单写 | DB 只由主进程写 | SQLite 单写者；避免锁竞争与去重竞态 |
| 两类任务 | splice chunk / assess chunk 分开调度 | 拼接与评估成本不同，可独立并行、独立失败统计 |
| 失败隔离 | worker 异常在任务级捕获并记录（`splice_fail` 等），不杀死整次运行 | 化学上不可拼接的候选是常态，不应中断全量组合 |
| 进度回调 | `run_assembly(progress=...)` 发事件（run_start/phase_l/phase_r/run_finish） | CLI 可显示进度；库调用可静默 |

### 4.7 去重、剪枝与规模控制

| 控制项 | 默认 | 作用 |
|---|---|---|
| 运行内节点去重 | 开启 | 主进程 `set[(InChIKey, 开放位点签名)]`；避免重复工作，同时保留同一中间态从不同剩余位点延伸的分支（最终产物退化为纯 InChIKey） |
| 最终产物 DB 去重 | 开启（`dedupe_against_db=True`） | 先 `existing_inchi_keys` 预查，再依赖部分唯一索引兜底；`dedupe_db/duplicates` 统计 |
| `max_products` | `None` | 达上限即截断（`stats["truncated"]=True`） |
| `max_states_per_layer` | `None` | 每层中间态上限，防指数爆炸（按确定性顺序保留前 k 个） |
| `min_inner_sites` | 2 | 内层片段位点下限，避免接上后无位点可继续 |
| `allow_terminal_monotopic` | True | 最外层允许单点端基（否则要求 ≥2 位点） |
| `fragment_ids` | `None`（全库） | 限定参与组合的片段集合，控制候选规模 |
| 对称类去重 | 开启（`attach_classes` 按 `symmetry_rank`） | 等价位点不重复枚举 |
| 跳过不可用片段 | 自动 | 没有位点/不能继续延伸的片段不进入对应层 |
| 中间态评估 | `assess_intermediates=False` | 默认只评估最终产物；设为 True 时 **core + arm** 也并行评估并入库（arm status=pass/warn/reject；core 保留 core 状态但写 assessment），`stats.assessed` 计入中间态 |
| 存储策略 | `store_intermediates=True`（`layers>0` 时**强制**）、`store_rejected=False` | 中间态必须入库：线性链的 `parent_id`/回放依赖真实中间节点，显式 `False`（且 `layers>0`）时 `run_assembly` 抛 ValueError 拒绝运行；`layers=0` 无中间态可存；reject 默认不写库（最终产物） |

> 剪枝意味着「不再枚举被截断的候选」，会牺牲完备性换取可控时间/空间；生产使用时应记录 `max_products/max_states_per_layer` 与 `truncated` 状态，避免把「截断」误读为「穷尽」。

### 4.8 确定性与可复现性

- 片段候选按 `fragment_id` 排序，attach/growth 位点按 `(atom_idx, h_idx)` 排序；
- `farthest` 延伸位点选择使用**拓扑距离（BFS 键数）+ 对称序/原子索引确定性 tie-break**，不依赖 3D 构象：同一片段库经 JSON 往返（重新优化构象）、重复运行、1/2/4/8 workers 的最终产物 InChIKey 集合完全一致；
- 任务构造、chunk 划分、结果合并顺序固定；去重保留「首次出现」的确定性顺序；
- `run_id` 自动生成（时间戳 + 随机后缀）但写入 `runs.config_json`；产物写入顺序确定；
- 3D 生成（片段入库时的 `ensure_3d`）使用 **`FragmentLibrary(seed=...)`**（默认 0xF00D）保证同 SMILES 同构象；该 seed 属于片段库构造，不在 `AssemblyConfig` 中；
- 拼接本身无随机性（二面角采样是**确定性遍历采样**，不是随机采样）；
- 因此同一 `AssemblyConfig` + 同一片段库 → 同一组产物（DB 中 `product_id` 顺序也确定）。

### 4.9 复杂度与扩展性分析

记：

- `F`：参与组合的片段数；`A`：每个片段平均 attach 对称类数（通常 1–3）；
- `G`：每个状态的延伸位点候选数（`farthest/first` 为 1，`all` 为剩余位点数均值）；
- `n`：每臂层数；`N`：分子平均原子数；`W`：worker 数。

**状态数（未去重上界）**：

```
左臂层数 k 的状态数       B_k ≤ (F·A·G)^k
左臂完成态数              B_n ≤ (F·A·G)^n
最终产物数（未去重）      P ≤ B_n · (F·A·G)^n = (F·A·G)^(2n)
节点总数（含中间态）       ≈ Σ_{k=0..n} B_k + B_n · Σ_{k=1..n} B_k
                         = O((F·A·G)^(2n))   （被最后一层支配）
```

**计算量**：

```
总拼接次数 ≈ 节点总数（每个节点由一次 splice 产生）
单次 splice 成本 ≈ O(N)（坐标变换/合并/删 H）+ O(N log N)（InChIKey/规范化）
总耗时 ≈ (splice 次数 × t_splice + assess 次数 × t_assess) / (W × 并行效率)
       + 主进程去重/DB 写入（串行部分）
```

**空间**：内存峰值 ≈ 当前层状态数 ×（molblock + RLE + 元数据）；DB 体积 ≈ 节点总数 × 节点均体积。**`layers>0` 时当前实现要求 `store_intermediates=True`**（否则 `run_assembly` 拒绝运行：线性链装配树的 `parent_id` 与回放依赖真实中间节点；`layers=0` 无中间态），因此 DB 体积随节点总数（含 core/arm）增长；「轻量中间态」（只存 id/位点/来源、不存 molblock）是未来优化方向【待实现】。

**扩展性结论**：

1. 组合空间随 `n` **指数增长**，任何实现都不能「全量穷举大 n」；工程上必须依赖 `fragment_ids` 白名单、对称去重、`max_states_per_layer`、`max_products`、评估剪枝来控制规模；
2. 并行只降低常数因子 `W`，不改变指数；**去重与剪枝才是规模扩展的关键**；
3. 进程数不是越大越好：父进程去重/DB 写入是串行瓶颈，chunk 过小会增加进程通信开销；`chunk_size=64`、`n_workers=min(8,cpu)` 是默认折中；
4. 若要支持更大 `n`，可扩展：按层持久化 checkpoint + 断点续跑、右臂「配方」复用、按分数 beam search、片段级预筛（见 §9 待实现）；
5. **本节约数字均为复杂度量级分析；实际吞吐/内存以 [`04_benchmark.md`](./04_benchmark.md) 的实测数据为准**（1/2/4/8 workers 扩展性、微基准与确定性校验已回填）。

### 4.10 运行统计与失败处理

`AssemblyRunResult`/`stats` 至少包含（`assembly.py` 实际实现）：`layers`、`n_workers`、`splice_jobs/splice_ok/splice_fail`、`dedupe_in_run/dedupe_db`、`missing_identity`、`rejected`、`assessed`、按 kind 的 `inserted/duplicates`、`phase_l/phase_r` 每层状态数、`elapsed_sec`、`truncated`、`timings`（各阶段耗时）。其中 `assessed` 在 `assess_intermediates=True` 时包含中间态评估次数。

失败策略：

- 核心构建失败 → 抛错，运行标记失败（无法继续）；
- 单个 splice 失败（位点非法/价态/几何）→ 跳过并计数，不中断；
- 单个 assess 异常 → 兜底 reject 结果，不中断；
- worker 进程异常 → 任务级捕获；若进程池整体崩溃，`_Runner` 负责优雅退出并抛错给调用方。

### 4.11 待确认项（组合语义）

- **`layers=0` 已补齐（Lead 语义同步）**：`n=0` 时核心本身作为最终产物入库——除 `kind='core'` 节点外，额外写入一个 **identity 产物节点**（`kind='product'`、`layer=0`、分子不变、无新片段、`parent_id=core`），因此统一参与去重、评估与回放校验；`provenance` 回放对 identity 节点有专门校验。以代码为准。
- **片段结构不可变性**：`fragment_id` 被产物引用后再修改 `molblock` 会导致 `replay_product` 校验失败；需要版本化或禁止覆盖策略（见 §2.2 注）。
- **`assembly run` 运行中断/续跑**：当前未实现 checkpoint/resume；重跑依赖 DB 去重（最终产物）避免重复。`runs` 表已预留 status，可扩展【待实现】。

---

## 5. 需求 4：片段级可追溯模型

> 【已实现】`src/molassembly/provenance.py` + `models.py`（`AtomSource`、RLE、装配树、回放、导出）。本节说明数据模型与算法，细节以代码为准。

### 5.1 追溯的四个层次

| 层次 | 数据 | 存在位置 | 回答的问题 |
|---|---|---|---|
| 原子级 | `AtomSource(fragment_id, frag_atom_idx)` | `products.atom_sources_json` | 产物第 i 个原子来自哪个片段的第几个原子 |
| 连接级 | `JunctionInfo(parent_atom, fragment_atom, parent_site_atom/h, fragment_site_atom/h, bond_type, bond_length, parent_angle, fragment_angle)` | `products` 各 `site_*` 列 + `seed_json.join_junction` | 这个节点是在哪个位点、以什么几何接上来的 |
| 节点/装配树级 | `parent_id`、`kind`、`layer`、`depth_l/depth_r`、`fragment_id`、`side`、`seed_fragment_ids`、`seed_json` | `products` 表 | 节点在树中的位置、用的是哪个片段、属于哪个核心 |
| 运行级 | `runs`（config/时间/状态/统计） | `runs` 表 | 这批产物是哪次配置、什么时候、跑了多少任务产生的 |

### 5.2 `AtomSource` 与 RLE 压缩

```python
@dataclass
class AtomSource:
    fragment_id: str     # 片段库 id（核心拼接时两个片段各自保留）
    frag_atom_idx: int   # 该片段内部的 0-based 原子索引
```

**不变式**：`len(atom_sources) == mol.GetNumAtoms()`，且按产物原子顺序排列。产物原子顺序由 `CombineMols(parent, fragment)`（parent 在前、fragment 在后）+ `RemoveAtom`（删除两个位点 H 后整体前移）决定。

**RLE JSON 格式**（`models.atom_sources_to_json/from_json`）：

```json
[["F0001", 0, 6], ["F0002", 0, 7], ["F0001", 6, 3], ["F0003", 0, 5]]
```

含义：产物原子 0–5 来自 `F0001` 的 0–5；6–12 来自 `F0002` 的 0–6；13–15 来自 `F0001` 的 6–8；16–20 来自 `F0003` 的 0–4。合并条件：**同一 fragment_id 且 `frag_atom_idx` 连续递增**（`models.py:292-300`）。由于 `CombineMols` 产生连续块，拼接产物的来源列表天然是「少数长 run」；`RemoveAtom` 造成的小缺口会把 run 切开，但整体压缩率仍很高（相比逐原子 JSON 大约从 `N×(id+int)` 降到 `块数×元组`）。解压时按 run 展开（`models.py:303-311`）。

### 5.3 原子映射算法（splice 内部）

一次拼接的原子顺序变化：

```
CombineMols(parent(molA), fragment(molB)):   [A 原子 0..N_A-1] + [B 原子 N_A..N_A+N_B-1]
RemoveAtom 两个 H（降序删除）:                   剔除 parent 的 H_a、fragment 的 H_b
最终分子原子: 原合并索引中"保留"的原子按原顺序前移
```

映射公式：

```
deleted = {h_a, N_A + h_b}
merged_to_final[old] = old − count({d ∈ deleted : d < old})
```

【已实现】`chem.SpliceResult.merged_to_final`（合并索引 → 最终索引）、`deleted_merged`、`num_parent_atoms/num_fragment_atoms`，以及 `JunctionInfo` 中 **parent_atom / fragment_atom 已经是最终分子索引**、`parent_site_atom/h`、`fragment_site_atom/h` 保留父/片段本地索引。上游 `provenance.merge_atom_sources` 据此把「父节点原子来源」+「片段原子来源」拼成新节点的完整 `atom_sources`，长度校验由 `verify_provenance`/插入路径保证。

### 5.4 装配树（`products` 的 lineage 语义）

```
root: kind='core'  parent_id=NULL  layer=0  depth_l=depth_r=0
  │
  ├─ (L arm) kind='arm' parent=core  layer=1  depth_l=1 depth_r=0  fragment_id=frag_L1
  │    └─ kind='arm' layer=2 depth_l=2 …  …
  │
  └─ (R arm) —— 从"左臂完成态"继续：每一个 Phase R 节点 parent = 上一个右臂节点
       kind='arm' … 最终 kind='product' layer=n depth_l=depth_r=n
```

- 每个节点只记 1 个父节点（线性链，无分支）；`parent_id` + 自增 `product_id` 保证树结构；
- `site_parent_atom/h` 指向 **parent 节点分子内**的位点，`site_fragment_atom/h` 指向 **片段分子内**的位点（0-based），回放直接复用；
- `side ∈ {"L","R"}` 用于展示/查询，不参与化学判断；
- `seed_fragment_ids` 记录核心组成；`seed_json` 记录核心 `CoreSpec` 快照 + 实际使用的 `open_sites`（L/R）+ 核心拼接 junction，回放时从它重建核心；
- 由 `get_ancestors(product_id)`（root-first）+ 自身即可得到完整装配链。

### 5.5 回放重建（`provenance.replay_product`，【已实现】）

```
输入：db, library, product_id, splice_config, verify=True
1. 取目标记录 → get_ancestors + 自身 = 完整装配链，root 必须是 kind='core'
2. 从 root.seed_json 反序列化 CoreSpec → build_core 重建核心（并校验 InChIKey）
3. 沿链逐节点：
     frag = library.get(node.fragment_id)
     splice(cur_mol,
            parent_site=(node.site_parent_atom, node.site_parent_h),
            fragment_mol=frag 的 molblock,
            fragment_site=(node.site_fragment_atom, node.site_fragment_h)) 
     · 失败 → 报告哪一步失败
     · verify：每步 InChIKey 与库内一致；最终 InChIKey 与目标一致；原子数一致
4. 返回 ReplayResult（ok/mol/steps/final_inchi_key/error）
```

这是**强校验**：如果数据库里的装配链、位点记录、原子来源或片段版本有损坏，回放会在对应步骤报错。`verify_provenance` 进一步沿链累积校验逐原子 `AtomSource` 与分片统计。

回放的前提与限制：

- 拼接必须**确定性**（`chem.splice_molecules` 为纯函数，二面角采样是确定性枚举）；
- 片段 `molblock` 必须与拼装时一致（片段不可变，见 §2.2 注）；
- 若用不同 `SpliceConfig`（如 `torsion_samples` 不同）回放，可能得到不同构象/InChIKey → 回放使用默认配置或传入记录在 `runs.config_json` 的配置【以代码为准】。

### 5.6 追溯查询与可视化（【已实现】）

| 函数 | 用途 |
|---|---|
| `format_lineage(db, product_id, library=None)` | 把一个节点的装配链格式化为人类可读文本（片段名、位点、层数、分数） |
| `trace_atom(db, product_id, atom_idx)` | 追踪产物中某个原子 → 来自哪个片段/哪个原子；用于局部高亮/审计 |
| `format_children_tree(db, root_id, max_depth=10, library=None)` | 以树状文本打印子节点 |
| `verify_provenance(db, library, product_id)` | 沿链校验原子来源、原子数、InChIKey、RLE 一致性 |
| `depict_provenance_svg(record, size, legend)` | 生成 2D 结构 SVG，按来源片段给原子上色（可追溯性可视化） |

### 5.7 导出（【已实现】）

| 函数 | 输出 | 内容 |
|---|---|---|
| `export_sdf(db, path, *, filters=None, atom_maps=True, atom_provenance=True)` | `.sdf` | 每个产物一条记录：分子级 provenance 属性（product_id/run_id/kind/layer/parent_id/fragment_id/inchi_key/smiles/formula/score/status/seed ids…）+ 可选按片段着色的 atom map 编号；可在 PyMOL/Chimera/图像软件中直接查看；SDF 可被 RDKit 读回，`dedupe --mol` 可正确识别其身份（已实测） |
| `export_sdf_records(records, path, *, atom_maps=True, atom_provenance=True)` | `.sdf` | 把给定的若干 `ProductRecord` 直接写 SDF（单条导出/自定义筛选；`trace --sdf` 走此路径，不依赖 DB filters） |
| `export_csv(db, path, *, filters=None)` | `.csv` | 产物摘要（不含坐标/molblock）：id、run、kind、layer、depth、parent、fragment、smiles、inchi_key、formula、scores、status |
| `export_jsonl(db, path, *, filters=None, include_molblock=False)` | `.jsonl` | 完整记录逐行 JSON（可选含 molblock），适合下游脚本/流水线 |

设计选择：**SDF 负责结构可视化 + 分子级属性；CSV 负责表格统计；JSONL 负责程序化处理**；原子级来源另提供 `trace_atom`/`verify_provenance` 与 RLE 原文（`atom_sources_json`），避免把超长原子映射塞进 SDF 属性。

### 5.8 数据完整性校验清单

| 校验 | 时机 | 期望 |
|---|---|---|
| `len(atom_sources) == n_atoms` | 节点落库前/回放时 | 必须成立 |
| `n_atoms/n_heavy_atoms/mw/formula` 与 molblock 一致 | 节点落库前 | 必须成立 |
| junction 的 `parent_atom/fragment_atom` 在最终分子内有效且为新键两端 | splice 返回时 | 必须成立（`chem` 已计算） |
| RLE roundtrip 一致 | 序列化/反序列化测试 | `from_json(to_json(x)) == x` |
| 装配链 root 为 core、parent 链无环、depth 单调 | 回放/查询时 | 必须成立 |
| 回放 InChIKey == 库内 InChIKey | `replay_product(verify=True)` | 必须成立；否则数据损坏 |
| 中间态允许跨 run 重复、最终产物全局唯一 | 插入时 | 由部分唯一索引保证 |

### 5.9 测试与验收

契约要求（`INTERFACES.md` 未单列 provenance 测试节，但需求 4 的验收应覆盖）：RLE roundtrip、splice 原子映射正确、装配树 parent/ancestors 查询、`replay_product` 对正常产物成功、篡改/缺片段时失败、`export_sdf/export_csv/export_jsonl` 生成文件且字段完整、`verify_provenance` 对正常链通过。交付时以实际测试文件为准。

---

## 6. 配置参考（`src/molassembly/config.py`，【已实现】）

### 6.1 加载方式

```python
from molassembly.config import load_assembly_config
cfg = load_assembly_config("config.json")   # JSON → AssemblyConfig（纯 dataclass，asdict 可回写）
```

- 未知字段被忽略（`_filter_fields`）；嵌套 `core/assess/splice` 递归构造；**`site` 段不属于 assembly JSON**（旧 JSON 中的 `site` 会被静默忽略；`SiteConfig` 仅在构建 `FragmentLibrary`/片段入库时使用）；
- `layers` 为必需语义字段（默认 2）；
- 片段 3D 生成 seed 属于 `FragmentLibrary(seed=...)`（默认 0xF00D），不在 `AssemblyConfig`；
- CLI 的 `--config` 读取同一 JSON 文件。

### 6.2 字段说明

#### `SiteConfig`（片段位点识别；仅用于构建 `FragmentLibrary`/片段入库，不在 assembly JSON 中）

| 字段 | 默认 | 含义 |
|---|---|---|
| `elements` | `("C","N","O","S")`（通用默认；CSV 流水线/`fragments build` 默认仅 `C`） | 允许作为 X–H 偶联位点的元素 |
| `min_heavy_degree` | 1 | 非 H 重原子连接数下限（排除孤立/端基过小位点） |
| `include_aromatic` | True | 是否允许芳香 sp2 位点 |
| `include_methyl` | True（通用默认；CSV 流水线/`fragments build` 默认 False） | 是否允许端基 CH3 作为位点；**当前化学规则要求 False** |
| `max_sites_per_fragment` | 64 | 每片段位点上限（防止链状分子位点爆炸） |
| `bond_order_for_site` | 1 | 旧字段（价态可行性提示）；实际键级由 `chem.resolve_bond_order` 按两位点 H 数决定 |

**当前化学规则（v0.2.3，用户设定）**

- 结合位点**只允许碳原子**；甲基（CH3，heavy_degree=1 且 3H）**不作为位点**；
- **乙基上的 CH2（R–CH2–CH3）不作为位点**（site 识别与 splice 双重拒绝）；
- 新键键级自动决定：**1H+1H → 单键；2H+2H → 双键；1H+2H（或其它 H 数组合）→ 不成键**；
- **2H+2H 双键额外要求两个位点碳均为饱和 C**（成键前无 C=C/芳香键）；不饱和 2H 碳（=CH2 等）不作为位点，`find_coupling_sites` 直接跳过；
- **每个新键独立判定**：core/中间体的左右两侧可分别单键/双键（一侧 1H、另一侧 2H 也合法），不要求两侧键级一致；
- 非碳位点、甲基位点、混合 H 数组合在 `chem.resolve_bond_order` / `splice_molecules` 中拒绝并计入 `splice_fail`；
- `SiteSpec.h_count` 记录位点原子显式 H 数；
- CSV ingest / `fragments build` 默认 `SiteConfig(elements=("C",), include_methyl=False)`；可通过 CLI 覆盖。

#### 对称组合模式配置

`AssemblyConfig.symmetric: bool = False`。为 true 时走 `src/molassembly/symmetric.py`：CORE 必须有两个对称开放位点
（单片段取 symmetry_rank 相同的位点；两片段要求两个单元为同一 fragment 且开放位点对称），每层左右臂使用同一
fragment 的两个对称 attach 位点，非末端层再取对称 growth 位点，只枚举 C2 对称产物。
每层按候选片段 job 搜索；左侧/右侧 splice 后各做一次 xTB 优化与二面角检查，任一侧失败只淘汰当前候选片段 job，继续其他片段。统计 `xtb_opt/xtb_rejected/xtb_fail`。

#### `SpliceConfig`（单步拼接几何）

| 字段 | 默认 | 含义 |
|---|---|---|
| `target_bond_length` | 1.54 | 单键目标键长（Å）；双键默认自动 1.34（显式覆盖时尊重配置） |
| `bond_type` | 0 | 0=auto（按位点 H 数决定 1H+1H 单键 / 2H+2H 双键）；非 0 仅兼容校验，冲突则 splice 失败 |
| `sanitize` | True | 拼接后是否 sanitize |
| `torsion_samples` | 24 | 绕新键轴二面角采样数（0/1 = 不优化；采样择优可显著降低初始位阻） |

> `remove_h`/`rigid_align` 已从配置中移除：拼接内部固定删除两个位点 H；旋转固定使用 proper rotation（修复原型 `-I` 镜像 bug），不再暴露开关。

#### `XtbFilterConfig`（每步拼接后的 xTB 优化 + 连接位点二面角过滤，可选）

| 字段 | 默认 | 含义 |
|---|---|---|
| `enabled` | False | 是否在每次成功 splice 后运行 xTB 优化并做二面角过滤 |
| `xtb_bin` | `"xtb"` | xTB 可执行文件（PATH/绝对路径） |
| `gfn` | `"1"` | GFN 版本；用户要求 **GFN1** |
| `max_dihedral_deg` | 60.0 | 连接位点二面角阈值（度）；超过则丢弃该分支 |
| `timeout_sec` | 600.0 | 单次 xTB 优化超时 |
| `require_xtb` | True | 启用时必须存在 xTB；不可用时运行前报错 |

执行链路：`splice_molecules()` 成功后 → `xtb --opt --gfn 1`（外部程序）→ 用优化后几何计算新键两侧的环平面二面角（非环体系退化为绕新键四原子二面角）→ 若 > 阈值则标记该 splice 失败（计入 `stats.xtb_rejected`，不进入状态池），继续尝试其他片段；通过则用优化后 3D 坐标继续下一层。两片段 core 本身也执行一次同样过滤。

#### `AssessConfig`（结构评估，默认值）

| 分组 | 字段与默认 |
|---|---|
| 化学有效性 | `allowed_elements=(H,C,N,O,S,F,Cl,Br,I,P,B,Si)`、`allow_radicals=False`、`allow_charges=False`、`max_abs_charge=0` |
| 位阻 | `vdw_scale_clash=0.82`、`vdw_scale_severe=0.70`、`vdw_scale_14=0.78`、`include_h_contacts=False`、`max_clashes=6`、`max_severe_clashes=0` |
| 平面性 | `aromatic_ring_rmsd_max=0.12`、`plane_tolerance=0.25`、`junction_dihedral_max=75.0` |
| 可合成性 | `max_sascore=6.5`、`reject_sascore=8.5`、`max_undefined_stereo=0`、`max_small_rings=0`、`use_pains=True`、`use_brenk=True` |
| 评分 | `weights={validity:0.30, steric:0.25, planarity:0.20, synth:0.25}`、`pass_score=0.62`、`warn_score=0.45` |
| 松弛 | `relax=False`、`relax_max_iters=300`、`relax_radius=6.0` |

#### `CoreSpec`（核心定义）

| 字段 | 默认 | 含义 |
|---|---|---|
| `core_id` | `"core"` | 核心标识（写入 `seed_json`） |
| `units` | `[]` | 片段库 id 列表（1 或 2 个） |
| `joins` | `[]` | 2 个片段时：`[(unit0 位点序号, unit1 位点序号)]` |
| `open_sites` | `None` | 核心拼好后用于左右臂的位点序号（按合并后位点列表顺序，`[L, R]`）；`None` = 自动选（对称类代表 + 最远位点） |

#### `AssemblyConfig`（组合配置）

| 字段 | 默认 | 含义 |
|---|---|---|
| `core` | `CoreSpec()` | 核心定义 |
| `layers` | 2 | **每个臂**延伸的片段层数 n；总片段数 = 核心单元数 + 2n；n=0 时核心即产物 |
| `fragment_ids` | None | 参与组合的片段 id；None = 库中全部 |
| `min_inner_sites` | 2 | 内层片段最少潜在位点数 |
| `allow_terminal_monotopic` | True | 最外层允许只有 1 个位点的片段 |
| `growth_site_strategy` | `"farthest"` | `farthest` / `first` / `all`（farthest = 拓扑距离最远 + 确定性 tie-break，与构象无关） |
| `max_products` | None | 最终产物数量上限（达到即停止，标记 truncated） |
| `max_states_per_layer` | None | 每层中间态上限（防爆炸） |
| `dedupe_against_db` | True | 最终产物与 DB 已有分子去重 |
| `assess_intermediates` | False | 默认只评估最终产物；True 时 **core + arm** 也并行评估并入库（arm status=pass/warn/reject；core 保留 core 状态但写 assessment），`stats.assessed` 计入中间态 |
| `store_rejected` | False | 是否把 reject 产物也写入 DB |
| `store_intermediates` | True | **`layers>0` 时必须为 True**（线性链父节点/回放依赖中间态入库；False 会抛 ValueError 拒绝运行；`layers=0` 无中间态可存） |
| `n_workers` | 0 | 0 = 自动 `min(8, cpu)` |
| `chunk_size` | 64 | 每个并行任务 chunk 的作业数 |
| `run_id` | `""` | 空 = 自动生成（时间戳+随机后缀） |
| `assess` / `splice` | 各自默认 | 嵌套配置（无 `site` 段） |

> 片段 3D 生成 seed 在 `FragmentLibrary(seed=0xF00D)`，不属于 `AssemblyConfig`。

#### `PrepConfig`（片段 3D 获取/两阶段优化）

| 字段 | 默认 | 含义 |
|---|---|---|
| `method` | `"auto"` | `auto`（xTB 可用则用，否则回退力场）/`ff`/`xtb`/`none` |
| `ff` | `"MMFF"` | 力场：`MMFF`（MMFF94）或 `UFF`（无参数时自动退 UFF） |
| `ff_max_iters` | 500 | 力场优化最大迭代步数 |
| `seed` | 0xF00D | ETKDG 随机种子；实际按 SMILES 稳定派生，同 SMILES 可复现 |
| `xtb_bin` | `"xtb"` | xTB 可执行文件名/PATH/绝对路径（外部可选依赖） |
| `xtb_gfn` | `"2"` | xTB GFN 版本（0/1/2，默认 GFN2-xTB） |
| `xtb_extra_args` | `()` | 追加参数，如 `("--alpb","water")` |
| `xtb_timeout_sec` | 900.0 | 外部 xTB 调用超时 |
| `require_xtb` | False | True 时 xTB 不可用/失败 → 该片段 FAILED（不回退力场） |
| `n_workers` | 0 | 批量 prep 进程数（0=自动 `min(4, cpu)`） |

#### `IngestConfig`（CSV 片段提供流水线）

| 字段 | 默认 | 含义 |
|---|---|---|
| `smiles_col` / `name_col` / `id_col` | `"smiles"` / `"name"` / `""` | CSV 列名；`smiles` 必需，`name` 可缺省，`id` 可选自定义 fragment_id |
| `limit` | None | 只处理前 N 行（调试） |
| `dry_run` | False | 只演练流水线（行状态 SKIPPED），不写 fragments 表 |
| `overwrite` | False | 重复片段是否用本次 3D 覆盖旧记录 |
| `report_json` | `""` | 导入报告 JSON 输出路径 |
| `prep` | `PrepConfig()` | 片段 3D 获取/优化配置 |

### 6.3 最小可用配置示例

```json
{
  "core": {
    "core_id": "core",
    "units": ["benzene_core"],
    "joins": [],
    "open_sites": null
  },
  "layers": 2,
  "fragment_ids": null,
  "min_inner_sites": 2,
  "allow_terminal_monotopic": true,
  "growth_site_strategy": "farthest",
  "max_products": 1000,
  "max_states_per_layer": 2000,
  "dedupe_against_db": true,
  "store_intermediates": true,
  "n_workers": 0,
  "chunk_size": 64,
  "assess": { "relax": false, "pass_score": 0.62 },
  "splice": { "target_bond_length": 1.54, "torsion_samples": 24 }
}
```

> 字段名以 `config.py` 为准；`site`/`seed`/`allow_multisite_atom` 已不是 assembly JSON 字段（旧 JSON 中的这些键会被静默忽略）。CLI 参数以 `python3 -m molassembly.cli <subcommand> --help` 为准（CLI 已实现）。

### 6.4 覆盖优先级

```
代码默认值（dataclass default）
   └─ AssemblyConfig JSON（CLI --config）
        └─ CLI 参数（如 --layers/--workers/--db，具体以 cli.py 为准）
```

所有实际生效的配置会以 `config_to_dict(cfg)` 全量写入 `runs.config_json`，保证「产物可追溯到配置」。

---

## 7. 片段提供流水线（CSV 状态机 + 3D 获取 + 核心自动提取）

> 【已实现】`src/molassembly/pipeline.py`（CSV 状态机）、`src/molassembly/prep.py`（3D 获取/两阶段优化）、`src/molassembly/core.py`（核心自动提取）；CLI 见 `fragments ingest` / `fragments ingest-log` / `core suggest` / `core extract`，并有 `assembly run --core-units auto`。详细使用见 [`03_usage.md`](./03_usage.md)，设计背景见 [`06_csv_pipeline.md`](./06_csv_pipeline.md)。

### 7.1 端到端流程与定位

```
CSV（至少 smiles 列）
   │ fragments ingest
   ▼
片段提供流水线：校验 → 片段级去重 → 3D 获取/优化（力场 + 可选 xTB）→ fragments 入库
   │ core suggest / core extract（或 assembly run --core-units auto）
   ▼
core（1 个片段；显式配置或自动选择）
   │ assembly run
   ▼
组合产物（本流水线不改组合引擎/benchmark 数字）
```

设计目标：用户**只需提供片段 CSV**（没有单独 core CSV、没有几何/3D 信息），系统自动完成「3D 获取 + 核心选择」；片段可**分批增量提供**（新 CSV 可能包含旧片段），重复片段按结构去重。

### 7.2 CSV 导入状态机（`pipeline.py`）

每次 `fragments ingest` 创建一条 `runs` 记录（`config_json` 中 `kind="fragment_ingest"`）；逐行状态与迁移历史写入 `fragment_ingest_rows`。

| 状态 | 含义 |
|---|---|
| `RECEIVED` | CSV 行已读入 |
| `VALIDATED` | SMILES 可解析、可计算标准 InChIKey |
| `DUPLICATE` | 与 DB 已有片段/本批已有片段同 InChIKey，跳过入库（终态） |
| `PREPARING` | 正在生成 3D 并做力场/xTB 优化 |
| `READY` | 3D 已入库（`fragments.molblock` + `props["prep"]`） |
| `FAILED` | 某一步失败（`error` 记录原因；终态） |
| `SKIPPED` | dry-run 演练，不写 fragments 表（终态） |

迁移由 `TRANSITIONS` 显式声明，`IngestRow.transition` 只允许合法跳转并累积 history；`IngestReport` 汇总 added/duplicates/failed/skipped 等。

**去重语义**：片段身份 = 完整 `InChIKey`；批内 + 跨批都查（`find_fragment_by_inchi_key` / `existing_fragment_inchi_keys`）。`--overwrite` 时重复片段仍会以本次 3D 覆盖旧记录；`--dry-run` 只走状态机不写片段表；`--limit` 限行调试；`--report-json` 输出导入报告。CSV 至少含 `smiles` 列（列名可配置），可选 `name`/`id` 列。

### 7.3 3D 获取与两阶段优化（`prep.py`）

```
SMILES → RDKit 分子 → 补显式 H → ETKDG 3D 嵌入（seed 由 SMILES 稳定派生）
       → 力场优化（MMFF94；无参数退 UFF；记录 kcal/mol）
       → [可选] xTB GFN2-xTB 半经验优化（外部 xtb --opt）
       → 带 3D 坐标的 molblock + prep 元数据
```

| `method` | 行为 |
|---|---|
| `auto`（默认） | 检测到 xTB 可用则用 xTB，否则力场优化后回退 |
| `ff` | 仅力场优化 |
| `xtb` | 使用 xTB；不可用/失败时，`require_xtb=False` 回退力场，`True` 则记 FAILED |
| `none` | 仅 ETKDG 嵌入，不做力场/xTB 优化 |

xTB 是**外部可选依赖**：`xtb_bin` / `xtb_gfn` / `xtb_extra_args` / `xtb_timeout_sec` 可配；本机 CI 环境未安装 xTB，`auto` 会回退力场；xTB 适配器（写 XYZ → 读 `xtbopt.xyz` → 校验原子顺序 → 回写构象 → 解析总能量/版本）由 fake 可执行文件单测覆盖，生产环境安装后可用 `--method xtb --require-xtb` 强制 GFN2-xTB。元数据写入 `fragments.props_json["prep"]`（method/ff/能量/xTB 版本/generated_at 等）。

### 7.4 核心自动提取（`core.py`）

**硬条件**：核心片段至少 **2 个 X–H 偶联位点**（左右臂各需一个开放位点）。

| 策略 | 规则 |
|---|---|
| `auto`（默认） | 综合评分：位点数 + 对称位点类数 + 芳香环 + 环数 − 可旋转键 − 规模惩罚 |
| `most-sites` | 位点数优先 |
| `most-rings` | 芳香/稠环优先（更刚性、共平面） |
| `smallest` | 分子量最小 |
| `name:<子串>` / `fragment:<id>` | 人工指定 |

`evaluate_fragment` 提取候选特征并打分（`CoreCandidate`），`rank_core_candidates` 排序，`pick_core` 返回唯一候选（无合格候选抛清晰 ValueError）；`build_core_config` / `write_core_config` 生成可直接 `assembly run --config` 的单片段核心 JSON（`core.units/layers/fragment_ids/core_id`）。CLI：`core suggest`（候选表）、`core extract`（写配置）；组合时也可 `assembly run --core-units auto [--auto-core-strategy ...]`。

### 7.5 与数据库/API 的接口

- schema v2 新表 `fragment_ingest_rows`（§2.2）；`runs` 表复用为导入批次；
- 新方法：`find_fragment_by_inchi_key`、`existing_fragment_inchi_keys`、`upsert_ingest_row`、`list_ingest_rows`、`ingest_row_stats`；
- CLI `fragments ingest-log --run-id ... [--state ...] [--json]` 查询逐行状态；
- 片段库 JSON 导入（`fragments import`）仍可用于小批量/初始片段；CSV 流水线用于大批量/增量提供。

### 7.6 测试与可复现性

- ETKDG seed 按 SMILES 稳定派生：同 SMILES 重复导入得到一致 3D（除非显式 `--seed`）；
- 片段去重使用完整 InChIKey（与组合产物去重口径一致），跨批重复不会重复入库；
- 测试：`tests/test_pipeline.py`（8）、`tests/test_prep.py`（8，含 fake xTB 适配器）、`tests/test_core.py`（5）、`tests/test_db.py`（29，含 v1→v2 自动升级回归）；
- xTB 未安装环境下的行为（回退/require_xtb 失败）由单测覆盖。

---

## 8. 模块状态与契约对照（快照）

> 时点：文档编写期间的仓库快照；**最终以代码为准**。标记说明：✅ 已实现；🔧 进行中；⬜ 待实现。

| 模块 | 状态 | 契约 | 说明 |
|---|---|---|---|
| `src/molassembly/models.py` | ✅ | §2 | 数据模型 + 序列化辅助（AtomSource RLE / open_sites / product row） |
| `src/molassembly/config.py` | ✅ | — | 全部配置 dataclass + JSON 加载 |
| `src/molassembly/chem.py` | ✅ | §6 | 单步拼接（proper rotation、二面角采样、原子映射、位点识别、生长位点策略、核心位点选择） |
| `src/molassembly/fragments.py` | ✅ | §6 | `FragmentLibrary`：add/add_from_smiles/from_directory/JSON 序列化、位点检测 |
| `src/molassembly/assess.py` | ✅ | §4 | 结构评估（硬失败/指标/评分/可选松弛） |
| `src/molassembly/db.py` | ✅ | §5 | SQLite CRUD/去重/lineage/stats/WAL（`tests/test_db.py`） |
| `src/molassembly/assembly.py` | ✅ | §6 | Phase L/R、进程池、去重、批量入库、运行统计 |
| `src/molassembly/provenance.py` | ✅ | §6 | 核心构建、原子来源合并、装配树格式化、回放、校验、SDF/CSV/JSONL、SVG |
| `src/molassembly/identity.py` | ✅ | — | 多套唯一标识/多语义去重键（InChI/InChIKey/SMILES/连通性/互变异构/MolHash/分子式预筛）+ `same_molecule`/`describe`；9 个专项测试 |
| `src/molassembly/prep.py` | ✅ | — | 片段 3D 获取/两阶段优化：ETKDG + 力场（MMFF94/UFF）+ 可选外部 xTB（GFN2）；`prepare_from_smiles/prepare_many/optimize_with_ff/optimize_with_xtb`；8 个专项测试 |
| `src/molassembly/pipeline.py` | ✅ | — | CSV 增量导入状态机（RECEIVED/VALIDATED/DUPLICATE/PREPARING/READY/FAILED/SKIPPED）、逐行状态持久化、跨批 InChIKey 去重；`ingest_csv/FragmentIngestor`；8 个专项测试 |
| `src/molassembly/core.py` | ✅ | — | 从片段库自动提取核心（≥2 位点；auto/most-sites/most-rings/smallest/name:/fragment:）；`core suggest/extract`、`assembly --core-units auto`；5 个专项测试 |
| `src/molassembly/examples.py` | ✅ | — | 示例片段库（10 个）与示例配置生成 |
| `src/molassembly/cli.py` | ✅ | §6 | CLI：`init-db/fragments(import/build/list/show/delete/export/validate/ingest/ingest-log)/assembly/products/trace/export/stats/runs/assess/dedupe/identify/core(suggest/extract)/demo`；demo/全流程已集成验证 |
| `src/molassembly/__main__.py` | ✅ | — | `python -m molassembly` 短入口（等价 `python -m molassembly.cli`） |
| `tests/conftest.py` | ✅ | — | 共享 fixture（SMILES → 3D 显式 H 分子） |
| `tests/test_db.py` | ✅ | §5 | DB 测试 |
| `tests/test_chem.py` / `test_fragments.py` / `test_db.py` / `test_assess.py` / `test_assembly.py` / `test_provenance.py` / `test_config.py` / `test_cli.py` / `test_identity.py` / `test_original_repo.py` / `test_prep.py` / `test_pipeline.py` / `test_core.py` | ✅ | — | 全部测试已随模块交付（`test_original_repo.py` 校验原仓库输入片段（examples/original_repo）可导入/可用；`test_prep/test_pipeline/test_core` 覆盖 xTB 回退、CSV 状态机、核心提取） |
| `examples/fragments/` | ✅ | — | 10 个示例片段（`scripts/make_examples.py` 生成） |
| `examples/fragments.csv` / `fragments_batch2.csv` | ✅ | — | 8 片段示例 CSV（含 name/smiles 列）；batch2 = 1 重复 + 2 新片段，用于演示跨批去重 |
| `scripts/` | ✅ | — | `make_examples.py`（示例片段生成）、`benchmark.py`（基准；输出 `docs/04_benchmark_data.md`）、`build_report.py`（生成 `docs/molassembly_技术报告.pdf`） |

> 交付前会以最终文件清单校对本表。README「快速开始」中的 `init-db → fragments import/ingest → core extract/assembly run → products list → trace → export` 流程已按当前 CLI 验证（示例片段 CSV/JSON、`layers=1/2`）；一键 `demo`（`--layers 2 --workers 4`）已由项目维护者端到端验证通过（片段→组合→评估→去重→追溯回放→导出）。`benchmark` 正式数据已回填至 `docs/04_benchmark.md`（原始数据 `docs/04_benchmark_data.md/.json`）。当前测试套件 `python3 -m pytest tests/ -q` 全绿：**204 passed**（collect 分项：chem 27、assess 44、db 29、assembly 23、provenance 15、fragments 11、cli 13、config 8、identity 9、original_repo 2、prep 8、pipeline 9、core 5；以实际运行输出为准）。

---

## 9. 风险、限制与待确认事项

### 9.1 待 Lead 确认 / 后续补充

1. **CLI/demo 已验证**：`cli.py` 实现与 `demo --layers 2 --workers 4` 端到端流程已验证通过；README 已按实际 `--help` 输出与验证结果定稿。完整使用说明见 [`03_usage.md`](./03_usage.md)。
2. **benchmark 数字**：§4.9 只是复杂度分析；`scripts/benchmark.py` 产出 `docs/04_benchmark_data.md` 原始数据，方法学与指标定义见 [`04_benchmark.md`](./04_benchmark.md)。当前基准数据（最终代码，4 workers/layers=2/4 片段）：4568 次拼接作业、2078 个最终产物、570 个 arm 节点（core 1、DB 总节点 2649），组合约 7.8–7.9 s；扩展性/微基准/回放数据见 [`04_benchmark.md`](./04_benchmark.md) 与 `docs/04_benchmark_data.md`。
4. **`tests/` 与实际模块一一对应**：以最终仓库文件为准；本文 §8 状态表需在交付前复核。
5. **`examples/` 与 `scripts/` 已就绪**（10 个示例片段 + `scripts/make_examples.py` + `scripts/benchmark.py`），README 示例命令可直接执行。

### 9.2 已知限制

| 限制 | 影响 | 缓解/后续 |
|---|---|---|
| 组合空间指数增长 | 大 n/大片段库不可穷举 | `fragment_ids`/`max_states_per_layer`/`max_products`/剪枝；`all` 策略尤其昂贵 |
| 中间态必须入库 | `layers>0` 时 `store_intermediates=False` 会被拒绝；DB 体积随中间态增长 | 未来支持「轻量中间态」（只存 id/位点/来源、不存 molblock）【待实现】 |
| 只做线性链、不做分支 | 无法生成树枝/环状组合 | 当前需求即线性链；分支为可扩展方向【待实现】 |
| 片段结构不可变假设 | 修改片段会破坏历史回放 | 新 `fragment_id`/版本化【待实现】 |
| 回放依赖确定性 splice + 相同片段 molblock | 片段坐标漂移会校验失败（这是有意的强校验） | 片段版本化 / 记录配置快照 |
| SQLite 单写者 | 写吞吐上限受单进程约束 | 批量事务 + 父进程单写；大规模可换 Postgres（超出「轻量」范围） |
| 进程池平台差异 | Windows/macOS 默认 spawn，worker init 需可 pickle 的 payload | 当前实现用模块级 initializer + 简单 payload；跨平台需测试 |
| MMFF 参数缺失 | 部分元素组合无法松弛 | 退 UFF；`relaxed_molblock=None` 并带 flag |
| SA_Score 依赖 RDKit 贡献模块 | 某些 RDKit 安装缺失时跳过 synth 子项 | 契约要求「失败则跳过此项」 |
| 3D 构象质量 | 片段入库时 ETKDG+MMFF 生成的构象是单构象，可能非全局最优 | 组合阶段可用 torsion 采样/评估/relax 缓解；多构象枚举【待实现】 |

### 9.3 后续迭代与文档状态（汇总）

| 项 | 说明 |
|---|---|
| 断点续跑/checkpoint | 大组合任务的中断续跑；`runs.status` 已预留 |
| beam 剪枝 | 按评估分数保留每层 top-k（当前仅 `max_states_per_layer` 截断） |
| 片段版本化 | 结构变更时保留历史可回放性 |
| molblock 压缩 | 大规模 DB 的体积优化（可选） |

---

## 10. 需求–验收对照

| 需求 | 设计章节 | 验收要点 | 验证方式 |
|---|---|---|---|
| 1 轻量数据库增删改查 | §2 | `Database` CRUD 全通过；WAL 生效；InChIKey 去重（最终产物部分唯一索引）；批量 1000 条测试断言；lineage/级联删除/stats | `python3 -m pytest tests/test_db.py -q` |
| 2 结构合理性/可合成性/位阻/平面性 | §3 | 硬失败 reject；正常分子 pass；非平面环不误杀；scores ∈[0,1] 且 JSON 可序列化；可选 relax 返回 relaxed_molblock | `python3 -m pytest tests/test_assess.py -q`（契约场景） |
| 3 高效并行组合 | §4 | Phase L/R 正确产生 `kind=product, layer=n, depth=n/n`；核心 1/2 片段；内层≥2 位点、最外层可 1 位点；进程池并行；内存+DB 去重；`max_products/max_states_per_layer` 生效 | `python3 -m pytest tests/test_assembly.py -q` + CLI `assembly run`（示例片段已就绪） |
| 4 片段级可追溯 | §5 | `atom_sources` 长度==原子数；装配树 parent/ancestors 正确；`replay_product` 能重建并校验 InChIKey；SDF/CSV/JSONL 导出字段完整 | `pytest tests/test_provenance.py` + CLI `trace/export`（示例） |
| 横切 | §6 | 配置 JSON 可加载/覆盖/写回；非法配置报错清晰 | 配置单测/CLI 试跑 |

---

## 11. 关联文档

| 文档 | 内容 |
|---|---|
| [`01_repo_analysis.md`](./01_repo_analysis.md) | 原始原型逐文件分析、算法原理、代码级问题清单（P01–P20） |
| [`INTERFACES.md`](./INTERFACES.md) | 模块接口契约（权威） |
| `../README.md` | 项目总览与快速开始 |
| [`03_usage.md`](./03_usage.md) | 详细使用指南：完整 CLI 参考、配置、Python API、追溯/导出、排错 |
| [`04_benchmark.md`](./04_benchmark.md) | 性能基准：方法学、指标定义、环境、实测结果与数据文件；原始数据由 `scripts/benchmark.py` 输出到 `docs/04_benchmark_data.md` |
| [`05_molecule_identity.md`](./05_molecule_identity.md) | 多套分子唯一标识方案调研 + 本项目多语义去重策略与 `identity.py` 落点 |
| [`06_csv_pipeline.md`](./06_csv_pipeline.md) | CSV 片段提供流水线：状态机 + 3D 获取（力场/xTB）+ 核心自动提取的详细设计 |
| [`molassembly_技术报告.pdf`](./molassembly_技术报告.pdf) | 项目技术报告（PDF，由 `scripts/build_report.py` 生成） |
