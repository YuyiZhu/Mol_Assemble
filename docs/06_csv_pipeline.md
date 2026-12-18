# 06 · CSV 片段提供流水线：状态机 + 3D 获取（力场/xTB）+ 核心自动提取

> **适用场景**：你只有片段 CSV（通常一列 `smiles`），**没有单独的 core CSV，也没有任何几何/3D 信息**；
> 片段会分批陆续提供（新 CSV 可能包含旧片段）。系统需要在导入时自动完成：
>
> **片段提供（CSV）→ 校验 → 数据库去重 → 获取 3D 信息（力场 + 可选 xTB 半经验优化）→ 入库（READY）**
>
> 组合阶段再从片段库中**自动提取 core**，最后进入「分子拼接 → 产物」。
> 对应代码：`src/molassembly/pipeline.py`（状态机）、`src/molassembly/prep.py`（3D 获取/优化）、
> `src/molassembly/core.py`（核心自动提取）、`src/molassembly/cli.py`（命令）。

---

## 1. 端到端流程图

```
 每批新 CSV（至少含 smiles 列）
        │
        ▼
┌──────────────────────── 片段导入状态机（每次导入 = 一个 run）────────────────────────┐
│                                                                                      │
│  RECEIVED ──► VALIDATED ──► DUPLICATE（与数据库/本批重复 → 跳过）                     │
│      │             │                                                                 │
│      │             └──► PREPARING ──► READY（3D 已入库：molblock + prep 元数据）      │
│      │                      └───────► FAILED（记录 error，可排错后重导）              │
│      └──► FAILED（SMILES/InChIKey 无效）                                             │
│                                                                                      │
│  dry-run 模式：VALIDATED ──► SKIPPED（只演练，不写 fragments 表）                     │
└──────────────────────────────────────────────────────────────────────────────────────┘
        │
        ▼
 片段库（SQLite fragments 表：molblock 3D + InChIKey + 位点 + prep 元数据；跨批只存一份）
        │
        ▼
 core 自动提取（core suggest / core extract；或 assembly run --core-units auto）
        │
        ▼
 组合引擎（Phase L/R，并行）→ 产物 products 表 → 评估/查询/追溯/导出
```

---

## 2. 状态机定义

代码：`src/molassembly/pipeline.py`（`IngestState` / `TRANSITIONS` / `IngestRow`）。

| 状态 | 含义 | 后继状态 |
|---|---|---|
| `RECEIVED` | CSV 行已读入 | `VALIDATED` / `FAILED` |
| `VALIDATED` | SMILES 可解析、可生成标准 InChIKey | `DUPLICATE` / `PREPARING` / `SKIPPED` / `FAILED` |
| `DUPLICATE` | 与数据库已有片段同 InChIKey，或本批次内重复 | 终态（默认不入库） |
| `PREPARING` | 正在获取 3D（ETKDG）+ 力场/xTB 优化 | `READY` / `FAILED` |
| `READY` | 3D 构象已写入 `fragments` 表（含 `props["prep"]` 元数据） | 终态 |
| `FAILED` | 某一步失败，`error` 列记录原因 | 终态（修正后可重新导入该 CSV） |
| `SKIPPED` | `--dry-run`，只演练不写片段表 | 终态 |

**状态持久化**：每次导入复用 `runs` 表记录批次（`config_json` 里含 `kind="fragment_ingest"`），
每个 CSV 行的状态与状态迁移历史写入 **`fragment_ingest_rows`** 表（主键 `(run_id,row_index)`），
包括 `name / smiles_input / smiles / inchi_key / fragment_id / state / method / energy / error / history_json`。
即使中途中断，也能从数据库查到每一行停在哪一步；重新执行同一 CSV 是幂等的（已完成/重复行会被去重跳过）。

```bash
# 查看某次导入的逐行状态（states: READY/DUPLICATE/FAILED/...）
python3 -m molassembly.cli fragments ingest-log --db out/m.db --run-id ingest-20261201-... 
```

---

## 3. CSV 格式（增量、可分批）

### 3.1 结合位点与键级规则（v0.2.3）

导入与组合默认应用当前化学规则：

- **只保留碳位点**、**排除甲基（CH3）**（`fragments ingest` 默认 `--site-elements C`、不加 `--include-methyl-sites`）；**乙基上的 CH2（R–CH2–CH3）也不作为位点**；
- 新键键级由两个位点的显式 H 数自动决定：**1H+1H → 单键；2H+2H → 双键；1H+2H（或其它）→ 不成键**；**2H+2H 要求两位点碳均为饱和 C（成键前无双键/芳香键），=CH2 等不饱和 2H 碳不作为位点**；
- 非碳位点、甲基位点、混合 H 数组合在 `splice_molecules` 中直接拒绝（计入 `splice_fail`）；注意"混合不成键"只约束**同一个新键**的两个位点——core/中间体左右两侧是独立新键，可以一侧单键另一侧双键；
- `SiteSpec.h_count` 记录位点 H 数；`--core-open-sites` 可指定核心的左右臂开放位点；
- 若要用异原子/甲基位点，显式加 `--site-elements C,N,O,S --include-methyl-sites`（甲基仍会因 3H 被键级规则拒绝）。

### 3.2 最小输入

```csv
smiles
c1ccccc1
c1ccncc1
```

- 必须有 **`smiles`** 列（也识别 `smi`、`canonical_smiles`；可用 `--smiles-col` 指定）；
- 可选 **`name`** 列（也识别 `title`、`id`；可用 `--name-col` 指定）；缺省时自动命名 `frag-<行号>`；
- 可选 `--id-col` 指定自定义 `fragment_id`；默认不使用 CSV 的 id，自动生成唯一 12 位 UUID（如 `9e5466eed8a8`）；没有 name/title 列时 name 为空；
- 文件编码支持 UTF-8（含 BOM）与 GB18030；分隔符自动识别 `, ; tab |`；
- 空 smiles 行自动忽略。

示例文件：[examples/fragments.csv](examples/fragments.csv)（8 个片段）与
[examples/fragments_batch2.csv](examples/fragments_batch2.csv)（1 个重复 + 2 个新片段，用于演示跨批次去重）。

### 3.3 分批导入与去重语义

```bash
# 第一批
python3 -m molassembly.cli fragments ingest --db out/m.db --csv examples/fragments.csv --method ff
# 第二批（含旧片段重复 + 新片段）
python3 -m molassembly.cli fragments ingest --db out/m.db --csv examples/fragments_batch2.csv --method ff
```

- 去重键 = **完整标准 InChIKey**（与产物的去重键一致；构象/原子顺序/写法不影响）；
- 先查数据库（`Database.find_fragment_by_inchi_key` / 批量 `existing_fragment_inchi_keys`），
  再查本批次内是否重复；
- 重复行状态为 `DUPLICATE`，默认**不重复入库、不重复做 3D 优化**（省算力）；报告里给出原因
  （`exists_in_db` 或 `same_in_batch`）与已有 `fragment_id`；
- `--overwrite`：重复片段用本次 3D 结果覆盖旧记录（适合"想用更好的构象/更严格的 xTB 重新优化已入库片段"）；
- 每次导入都是独立 `run_id`，可审计；重复导入同一 CSV 是幂等的。

---

## 4. 3D 信息获取（力场 + xTB 半经验优化）

代码：`src/molassembly/prep.py`；配置：`PrepConfig`（`src/molassembly/config.py`）。

### 4.1 两阶段流程

1. **3D 嵌入**：SMILES → RDKit 分子 → 补显式 H → ETKDG 3D（随机种子由 SMILES 稳定派生，同 SMILES 可复现）；
2. **力场优化**：MMFF94（无参数时自动 UFF），记录力场能量；
3. **xTB 优化（可选）**：把当前 3D 写成 XYZ → 调外部 `xtb --opt --gfn 2`（默认 GFN2-xTB）→ 读回
   `xtbopt.xyz`（原子顺序与输入一致才采用）→ 写回 RDKit 构象，解析总能量与 xTB 版本。

### 4.2 方法与回退

| `--method` | 行为 |
|---|---|
| `auto`（默认） | 检测到 `xtb` 可执行文件 → 力场预优化 + xTB；未安装 → 只做力场，记录 `xtb_fallback` |
| `ff` | 只做力场优化（快，离线可用） |
| `xtb` | 尝试 xTB；未安装/失败时**回退力场**（除非 `--require-xtb`） |
| `none` | 只做 ETKDG 3D 嵌入，不做优化（调试用） |

- `--require-xtb`：xTB 不可用或优化失败时该行 `FAILED`（生产环境强制半经验优化）；
- `--xtb-bin`：xTB 可执行文件路径（PATH 或绝对/相对路径均可）；
- `--xtb-gfn 2`：GFN 版本（0/1/2；默认 GFN2-xTB）；
- `--xtb-args "--alpb water"`：追加 xTB 参数（如隐式溶剂）；
- `--workers N`：3D/xTB 优化按行并行（进程池；xTB 本身可能多线程，注意负载）；
- xTB 输入电荷取分子形式电荷之和，自由基取未成对电子数（`--uhf`）。

### 4.3 入库内容（可追溯）

`fragments` 表每行保存：

- `molblock`：**V2000、显式 H、3D 坐标**（优化后坐标）；
- `inchi_key` / `smiles` / `formula` / `sites_json` 等常规字段；
- `props_json` 中的 `prep` 元数据：

```json
"prep": {
  "method": "xtb",                 // xtb | ff | none
  "ff": "MMFF94",
  "ff_energy_kcal": 16.2,
  "xtb_energy_eh": -12.3456,       // method=xtb 时
  "xtb_version": "6.6.1",
  "generated_at": "2026-12-01T...Z",
  "smiles_input": "c1ccncc1",
  "inchi_key": "..."
}
```

`fragments list`/`fragments show` 已展示 3D 方法与能量，便于筛选。

### 4.4 关于 xTB 依赖

xTB 是**可选外部程序**（不是 pip 包）。生产环境安装示例（以官方发布为准）：

```bash
# 示例：从 conda-forge / 官方 release 安装后确认
xtb --version
python3 -m molassembly.cli fragments ingest --db out/m.db --csv batch.csv \
  --method xtb --xtb-bin xtb --xtb-gfn 2 --require-xtb
```

当前开发机未安装 xTB，因此默认 `auto` 会走力场路径；适配器逻辑已用 fake `xtb` 可执行文件做单测覆盖
（参数、`xtbopt.xyz` 解析、能量/版本解析、失败回退、`require_xtb`）。

---

## 5. 从片段中自动提取 core（无 core CSV）

代码：`src/molassembly/core.py`。核心的**硬性条件：至少 2 个 X–H 偶联位点**（左右臂各需一个开放位点）。
在合格候选上按特征打分/排序，支持多种策略：

| 策略 | 规则 |
|---|---|
| `auto`（默认） | `0.6*位点数 + 1.2*对称位点类数 + 2*芳香环数 + 0.5*环数 - 0.4*可旋转键 - 0.002*分子量` |
| `most-sites` | 位点数优先（可接更多层/连接位置） |
| `most-rings` | 芳香环/环数优先（更刚性、更易共平面） |
| `smallest` | 分子量最小优先（核心尽量轻） |
| `name:<子串>` / `fragment:<id>` | 人工指定（推荐在自动结果不理想时使用） |

```bash
# 推荐候选（含特征与打分，便于人工判断）
python3 -m molassembly.cli core suggest --db out/m.db --top 10

# 选定核心并生成可直接用于组合的 JSON（layers/fragment_ids 可在此指定）
python3 -m molassembly.cli core extract --db out/m.db --out out/core.json --layers 2
python3 -m molassembly.cli assembly run --db out/m.db --config out/core.json

# 或者一步到位：组合时从片段库自动选核心
python3 -m molassembly.cli assembly run --db out/m.db --core-units auto --layers 2
# 可选选择策略：--auto-core-strategy most-sites|most-rings|smallest|name:...|fragment:...
```

> 说明：自动提取当前只选**单片段核心**；如果要用"两个片段先拼成核心"，仍按原配置
> `core.units=[id1,id2] + core.joins=[[site_i,site_j]]` 手动指定（两个片段都可先用 `core suggest` 辅助挑选）。

---

## 6. 完整上手示例

```bash
# 0) 建库
python3 -m molassembly.cli init-db --db out/m.db

# 1) 第一批片段: SMILES CSV -> 3D(力场) -> 入库
python3 -m molassembly.cli fragments ingest --db out/m.db \
  --csv examples/fragments.csv --method auto --workers 4 \
  --report-json out/ingest_batch1.json

# 2) 第二批: 含旧片段重复 + 新片段（自动去重）
python3 -m molassembly.cli fragments ingest --db out/m.db \
  --csv examples/fragments_batch2.csv --method auto --workers 4
#   -> 报告里 DUPLICATE 行不会重复入库/优化

# 3) 查看片段 & 3D 元数据 & 导入状态
python3 -m molassembly.cli fragments list --db out/m.db
python3 -m molassembly.cli fragments show --db out/m.db --id <fragment_id>
python3 -m molassembly.cli runs list --db out/m.db

# 4) 自动提取 core，并组合
python3 -m molassembly.cli core extract --db out/m.db --out out/core.json --layers 2
python3 -m molassembly.cli assembly run --db out/m.db --config out/core.json --workers 8

# 或: 直接核心自动 + 组合
python3 -m molassembly.cli assembly run --db out/m.db --core-units auto --layers 2 --workers 8

# 5) 产物查询 / 追溯 / 导出（同原有流程）
python3 -m molassembly.cli products list --db out/m.db --kind product --limit 20
python3 -m molassembly.cli trace --db out/m.db --id <product_id> --verify
python3 -m molassembly.cli export --db out/m.db --format sdf --out out/products.sdf
```

---

## 7. 数据库新增

Schema 版本 v2 新增表（`create=True` 时自动幂等升级，旧库无需手工迁移）：

```sql
CREATE TABLE fragment_ingest_rows (
    run_id, row_index, name, smiles_input, smiles, inchi_key, fragment_id,
    state, method, energy, error, history_json, created_at, updated_at,
    PRIMARY KEY (run_id, row_index)
);
```

新增 `Database` 方法：`find_fragment_by_inchi_key`、`existing_fragment_inchi_keys`、
`upsert_ingest_row`、`list_ingest_rows`、`ingest_row_stats`。片段与 3D 信息仍存于
`fragments` 表（`molblock` + `props_json.prep`），**片段本身不因组合被消耗**。

---

## 8. 限制与后续方向

- **xTB 是外部依赖**：未安装时自动回退力场；如需强制半经验，安装 xTB 并加 `--require-xtb`；
- **单构象**：当前每个片段只生成/保存一个 3D 构象（ETKDG 单次 + 优化），不做构象系综搜索；
- **互变异构/质子化**：CSV 中应给出你想要的互变异构体 SMILES；去重按标准 InChIKey（与产物的身份口径一致）；
- **自动核心只支持单片段**；两片段核心需手动配置 `core.joins`（可用 `core suggest` 辅助挑选）；
- **CSV 仅 SMILES**：几何信息由系统重新生成；若已有高质量 3D，可改用 `fragments import --dir`/JSON 导入；
- **fragment_id 稳定/不可变**：片段被产物引用后不要复用同一 id 改结构（否则历史回放会不一致）；
- **并行**：3D 优化并行按行切分；xTB 大量批次建议配合 `--workers` 与队列系统使用。

## 9. 参考

- xTB 官方文档：<https://xtb-docs.readthedocs.io/>
- GFN2-xTB 原始文献：Bannwarth, C.; Caldeweyher, E.; Ehlert, S.; et al. *J. Chem. Theory Comput.* 2019.
- RDKit ETKDG：<https://rdkit.org/docs/Cookbook.html#conformer-generation-with-etkdg>
- RDKit MMFF94：<https://rdkit.org/docs/GettingStartedInPython.html>
