# 04 · 性能基准：方法学、指标与实测结果

> **文档状态**：方法学、指标定义、复现方法与**正式实测数据均已定稿**（2026-11-30 02:33 运行，v0.2.0；原始数据见 [`docs/04_benchmark_data.md`](./04_benchmark_data.md) / [`docs/04_benchmark_data.json`](./04_benchmark_data.json)）。§6.1 为最终代码的 demo 端到端记录，§6.2–§6.4 为 `scripts/benchmark.py` 正式实测数据。
> **数字纪律**：本文件只引用实际运行/脚本实测得到的数字；环境与配置随数字一起记录，跨机器/跨版本不直接比较。
> **关联**：[`02_improvement_plan.md §4.9`](./02_improvement_plan.md#49-复杂度与扩展性分析) 给出组合复杂度的量级分析；本文只讨论**实测方法**与**实测结果**。

---

## 1. 目的与原则

`molassembly` 的性能由三部分决定：

1. **单次 3D 拼接**（`chem.splice_molecules`：位点校验 → 刚性旋转/平移 → 绕新键轴二面角采样 → 合并/成键/删 H → sanitize → `InChIKey`）；
2. **结构评估**（`assess.assess_molecule`：有效性/位阻/平面性/可合成性，可选 MMFF 局部松弛）；
3. **逐层组合调度**（`assembly.run_assembly`：Phase L / Phase R、进程池并行、去重、批量入库）。

基准设计遵循：

- **可复现**：只依赖示例片段库（SMILES 确定性生成 3D），固定 `seed`、固定配置，命令行可复制；
- **可解释**：微基准与端到端分开；扩展性以 **workers=1 为基线** 计算 speedup；
- **不混淆口径**：端到端耗时包含进程池与 DB 写；微基准为单进程；demo 总耗时还包含查询/追溯/导出；
- **可回归**：脚本输出 Markdown + JSON，便于随代码版本对比；
- **不跨环境比较**：绝对耗时仅对本机有意义，跨机器只比较**speedup / 并行效率 / 确定性**。

---

## 2. 实测环境

| 项 | 值 |
|---|---|
| 机器 | 16 核 CPU（具体型号/主频待补） |
| Python | 3.13.5 |
| RDKit | 2025.09.6 |
| numpy | 随环境安装版本（以 `docs/04_benchmark_data.json` / 运行记录为准） |
| 操作系统 | 本机开发环境（Linux；发行版/内核未记录） |
| 运行日期 | 2026-11-30（基准数据生成时间 02:33:57，v0.2.0） |
| 依赖 | 仅标准库 + rdkit + numpy（无网络） |

> 基准报告应同时记录环境；**不同机器/不同 RDKit 版本的绝对耗时不可直接比较**。

---

## 3. 数据集与组合配置

### 3.1 示例片段库（10 个，`src/molassembly/examples.py`）

| fragment_id（示例） | 名称 | SMILES | 位点数（示例） |
|---|---|---|---|
| `frag-5904d865` | 苯 | `c1ccccc1` | 6 |
| `frag-4eeeb91f` | 吡啶 | `c1ccncc1` | 5 |
| `frag-6fc03e72` | 噻吩 | `c1ccsc1` | 4 |
| `frag-3b858c28` | 呋喃 | `c1ccoc1` | 4 |
| `frag-de2cff35` | 联苯 | `c1ccc(-c2ccccc2)cc1` | 10 |
| `frag-22ce9eda` | 萘 | `c1ccc2ccccc2c1` | 8 |
| `frag-dcf47579` | 苯胺 | `Nc1ccccc1` | 6 |
| `frag-adf713df` | 苯酚 | `Oc1ccccc1` | 6 |
| `frag-1a6d25b8` | 苯甲腈 | `N#Cc1ccccc1` | 5 |
| `9h-25a58e3f` | 9H-芴 | `C1c2ccccc2-c2ccccc21` | 9 |

> fragment_id 由「名称 slug + InChIKey 哈希」稳定生成（`fragments.make_fragment_id`），与 `examples/fragments.json` 一致；位点数随 RDKit 版本/显式 H 可能有细微差异，以 `fragments list/show` 为准。

### 3.2 基准组合配置

`scripts/benchmark.py` 使用与 CLI `demo` 相同的默认组合配置（`examples.default_demo_config`）：

| 配置 | 值 |
|---|---|
| 核心 | 单片段核心：苯（`frag-5904d865`） |
| 参与组合的片段（demo 子集） | 苯 / 吡啶 / 噻吩 / 呋喃（4 个） |
| `layers` | 2（每个臂延伸 2 个片段；每个产物共 1 个核心 + 4 个片段） |
| `min_inner_sites` | 2 |
| `growth_site_strategy` | `farthest`：**拓扑距离（BFS 键数）最远** + 对称序/原子索引确定性打破并列（与 3D 构象细节无关） |
| 去重 | 运行内 `(InChIKey, 开放位点签名)` 去重 + DB 最终产物去重（最终产物 seal 后等价纯 InChIKey） |
| `assess` | 默认配置（`relax=False`） |
| `n_workers` | 基准矩阵：1 / 2 / 4 / 8 |

> 该配置的精确组合规模（拼接作业数/最终产物数/arm 节点数）随版本与去重口径略有变化；**中间态去重键含开放位点签名**，因此同一中间态从不同剩余位点延伸的分支会被保留。
>
> **可复现性修复**：早期实现用 3D 距离选延伸位点，环上「对位」候选距离近似相等时会被浮点/构象差异影响（同一片段库经 JSON 往返重新优化构象后产物数出现差异）。最终实现改为**拓扑距离 + 对称序/原子索引确定性打破并列**；实测两种片段库构造路径、多次运行、1/2/4/8 workers 的最终产物 InChIKey 集合完全一致（2078）。`scripts/benchmark.py` 会把实际计数写入数据文件，本文表格直接引用，不手填。

---

## 4. 工作负载与实验设计

### 4.1 微基准：单次 3D 拼接（`bench_splice`）

- 取示例片段库前两个片段（苯 + 吡啶），各取第 1 个位点；
- 重复 `--splice-count` 次（默认 **150**）调用 `chem.splice_molecules`（含 **24 点二面角采样**、sanitize、`InChIKey`）；
- 记录总耗时、成功次数、ms/op、ops/s；
- 单进程，不涉及 DB / 进程池。

### 4.2 微基准：单分子评估（`bench_assess`）

- 取扩展性测试中某个 run 的前 60 个最终产物 molblock；
- 用默认 `AssessConfig` 调用 `assess.assess_molecule`（`relax=False`）；
- 重复 `--assess-count` 次（默认 **40**，即最多 40 个分子）；
- 若 `assess` 模块不可用则跳过并标注；
- 记录 ms/op、ops/s。

### 4.3 端到端组合（`run_assembly`）

对每个 workers 配置执行一次完整组合：

```
片段库加载 → Core 构建 → Phase L → Phase R → 最终产物去重 → 评估 → 批量入库 → finish_run
```

记录：`elapsed_sec`、`splice_jobs`、`assessed`、`final_products`、`throughput_ops_per_sec`、`ok/error`。

> 端到端结果包含进程池调度、主进程去重与 SQLite 批量写；这是用户实际感知的「组合耗时」。

### 4.4 并行扩展性（1 / 2 / 4 / 8 workers）

- `--workers 1,2,4,8`（默认）；
- 每个 workers 配置使用**独立数据库**（避免历史数据影响去重与计数）、同一临时工作目录；
- 以 `workers=1` 的 `elapsed_sec` 为基线计算：

```
speedup(W)            = elapsed(1) / elapsed(W)
parallel_efficiency(W) = speedup(W) / W
```

### 4.5 确定性校验

- 对每个 workers 配置，读取其数据库中 `kind='product'` 的全部 `InChIKey` 集合；
- 与 `workers=1` 的集合比较：完全一致 → `results_deterministic=是`；
- 该检查验证「并行不改变产物集合」这一关键不变量（产物插入顺序可能不同，但集合必须一致）。

### 4.6 回放校验耗时

- 取最后一个 workers 配置的某个最终产物，调用 `provenance.verify_provenance`；
- 记录 `ok`、`errors`、`elapsed_ms`；
- 用于说明「可追溯强校验」的额外成本（非组合主路径）。

### 4.7 一键 demo（用户路径）

`demo` 命令覆盖完整用户旅程（片段生成 → 建库 → 组合 → 查询 → 追溯/回放 → 导出），其耗时可作为「首次体验」参考，但**不用于并行扩展性分析**（包含导出/回放等 I/O 与一次性开销）。

---

## 5. 指标定义

| 指标 | 定义 | 说明 |
|---|---|---|
| `ms_per_op`（微基准） | 总耗时 / 操作数 × 1000 | 仅单进程、不含进程池/DB |
| `ops_per_sec`（微基准） | 操作数 / 总耗时 | 拼接或评估的吞吐 |
| `elapsed_sec` | `run_assembly` 实际墙钟耗时 | 含进程池/去重/DB 写 |
| `splice_jobs` | 实际执行的 splice 作业数（含失败的 attempt） | 组合调度规模 |
| `splice_ok` / `splice_fail` | 成功/失败拼接数 | 失败候选不应中断运行 |
| `assessed` | 评估次数 | 默认只评估最终产物；`assess_intermediates=True` 时计入中间态 |
| `final_products` | 入库的最终产物数（去重后） | 与 `kind='product'` 行数一致 |
| `inserted` / `duplicates` / `dedupe_db` | 入库/重复/库级去重统计 | 去重效果 |
| `throughput_ops_per_sec` | `(splice_jobs + assessed) / elapsed_sec` | 端到端综合吞吐 |
| `speedup` | `elapsed(1) / elapsed(W)` | 并行加速比（**同一机器/同一配置**） |
| `parallel_efficiency` | `speedup / workers` | 并行效率（0–1） |
| `deterministic` | 最终产物 InChIKey 集合是否与 workers=1 完全一致 | 确定性不变量 |
| `timings.splice_sec` / `assess_sec` / `insert_sec` | 各阶段累计墙钟耗时 | 判断瓶颈（真实计算 vs DB 写） |
| `replay_check.ok/elapsed_ms` | 回放重建校验结果/耗时 | 可追溯成本 |

> 严格来说 `splice_jobs` 含 dedupe 前的候选拼接；`final_products` 是去重后的产物集合，两者不是同一口径。

---

## 6. 结果

### 6.1 初步观察（CLI/demo 集成验证期间）

> 来源：项目维护者在 CLI/demo 验证期间（2026-11-30，环境见 §2）的一次运行记录；**非正式基准批次**，仅作量级参考。正式数字以 §6.3 回填为准。

| 场景 | 配置 | 组合规模 | 耗时 | 备注 |
|---|---|---|---|---|
| 一键 demo（最终代码） | `--layers 2 --workers 4`，4 个示例片段 | **4568** 次拼接作业 / **2078** 个最终产物 / **570** 个 arm 节点 / core 1 / **总节点 2649** | 组合约 **7.8–7.9 s**；demo 全流程约 **10.5 s** | 最新可复现性修复 + 去重口径（中间态键含开放位点签名）；demo 全流程含片段生成、查询、trace+verify、SDF/CSV/JSONL/SVG 导出 |
| 同一组合任务（对照） | 单 worker | 同一任务规模 | **27.53 s**（正式基准 §6.3） | 与 4 workers 7.90 s 对照：speedup 3.48×、并行效率 0.87 |

> 备注：上表「一键 demo」为最终代码的一次端到端记录（组合之外含片段生成、查询、trace+verify、导出）；正式可复现的耗时/扩展性数据见 §6.3（`scripts/benchmark.py`，每个 workers 配置独立 DB，最终产物集合跨配置一致）。

结论（初步）：

- 组合任务在 4 workers 下已从约 28 s 降到约 7.8 s，**并行收益明显**（粗算 speedup ≈ 3.5–3.6×，非严格同批次对照，正式数据待 §6.3 回填）；
- demo 全流程约 10.5 s，其中导出/回放/查询约占 2.7 s；
- 该量级下示例片段库可交互式使用；更大 `layers` / 更多片段必须使用剪枝（见 [02 §4.7](./02_improvement_plan.md#47-去重剪枝与规模控制)）。

### 6.2 微基准结果

> 由 `scripts/benchmark.py` 实测后回填（下表为脚本输出格式）。

| 操作 | ms/op | ops/s | 样本数 |
|---|---:|---:|---:|
| splice（3D align + 24 torsion samples + sanitize + InChIKey） | **1.79** | **558.6** | 150 |
| assess（validity + steric + planarity + synth） | **6.242** | **160.2** | 40 |

> 数据来自 `docs/04_benchmark_data.md`（2026-11-30 02:33:57，v0.2.0）；assess 样本为 30–80 原子的组合产物；两者均为单进程（不含进程池/DB），与端到端口径不同。

### 6.3 并行扩展性结果

> 数据来自 `docs/04_benchmark_data.md` / `.json`；每个 workers 配置使用独立数据库，最终产物 InChIKey 集合必须一致。

| workers | elapsed (s) | speedup | 并行效率 | 拼接作业 | 评估数 | 最终产物 | 结果确定 | throughput (ops/s) |
|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| 1 | 27.528 | 1.00（基线） | 1.000 | 4568 | 2078 | 2078 | 是（基线） | 241.4 |
| 2 | 13.754 | 2.00 | 1.000 | 4568 | 2078 | 2078 | 是 | 483.2 |
| 4 | 7.900 | 3.48 | 0.870 | 4568 | 2078 | 2078 | 是 | 841.3 |
| 8 | 5.220 | 5.27 | 0.659 | 4568 | 2078 | 2078 | 是 | 1273.2 |

**阶段耗时（8 workers 实测）**：splice 2.20 s / assess 2.77 s / DB 写入 0.45 s。DB 写入约占墙钟 **~8%**（0.45 / 5.22），瓶颈是真实计算（splice/assess）而非 SQLite 写；因此未做批量插入改造。8 workers 以上并行效率受主进程去重/调度与 RDKit 评估计算限制；更高吞吐建议分片多数据库/多机。

### 6.4 回放校验结果

| 项 | 值 |
|---|---|
| product_id | 572 |
| 校验结果 | **通过** |
| 耗时（ms） | 13.39 |
| errors | `[]` |

### 6.5 数据文件

`scripts/benchmark.py` 生成：

| 文件 | 内容 |
|---|---|
| [`docs/04_benchmark_data.md`](./04_benchmark_data.md) | 自动生成的 Markdown 表格（微基准 + 扩展性 + 回放校验），由脚本直接写入 |
| [`docs/04_benchmark_data.json`](./04_benchmark_data.json) | 原始数据：`version/layers/relax/micro_splice/micro_assess/scaling/replay_check/cpu_count/timestamp` |

`scaling[]` 每项字段：`workers`、`ok`、`error`、`elapsed_sec`、`splice_jobs`、`assessed`、`final_products`、`throughput_ops_per_sec`、`deterministic`、`speedup`、`parallel_efficiency`。

---

## 7. 复现方法

```bash
cd molecule_assemble

# 默认：微基准(150 次 splice / 40 个 assess) + workers 1,2,4,8 扩展性 + 确定性校验
python3 scripts/benchmark.py

# 自定义
python3 scripts/benchmark.py --workers 1,4,8,16
python3 scripts/benchmark.py --layers 2 --max-states 2000
python3 scripts/benchmark.py --relax            # 评估开启 MMFF 局部松弛（更慢）
python3 scripts/benchmark.py --workdir /tmp/bench   # 指定基准数据库目录
python3 scripts/benchmark.py --out docs/04_benchmark_data.md --json docs/04_benchmark_data.json
```

说明：

- 脚本默认在系统临时目录创建基准数据库（每个 workers 一个独立 DB），结束后保留目录路径供复盘；
- 运行前请确保没有其它重负载任务；同机测量、固定 CPU 频率/电源策略可获得更稳定结果；
- 输出目录可写；脚本不访问网络。

---

## 8. 解读注意事项与限制

| 项 | 说明 |
|---|---|
| 绝对耗时不可跨机比较 | 只用于本机版本回归；跨机器比较 speedup/效率/确定性 |
| 数据集偏小 | demo 子集 4 个片段、`layers=2`；更大组合空间下调度/DB 写占比会变化 |
| 并行瓶颈 | 主进程去重/调度 + SQLite 单写为串行部分；8 workers 实测 DB 写入仅占 ~8% 墙钟，更高 worker 数效率受主进程调度与 RDKit 评估计算限制（Amdahl 效应） |
| 端到端 vs 微基准口径 | 端到端含进程池/去重/DB/评估；微基准只测单一操作 |
| 去重与剪枝影响 | `--max-states` / `--max-products` / 片段白名单会改变作业数与产物数，比较时需固定配置 |
| 生长位点选点可复现性 | 最终实现 `farthest` 用**拓扑距离 + 对称序/原子索引确定性 tie-break**；旧 3D 距离实现受构象细节影响（JSON 往返后产物数会变化），已修复——跨片段库构造路径/多 workers 结果一致（2078） |
| 去重口径版本差异 | 运行内中间态去重键 = `(InChIKey, 开放位点签名)`；旧版本去重键/3D 距离选点不同，作业数/arm 数会不同（早期版本为历史口径，旧数字仅可作历史优化对照），**跨版本数字不可直接比较** |
| 确定性校验口径 | 比较的是最终产物 InChIKey 集合（不含插入顺序）；覆盖 1/2/4/8 workers 与两种片段库构造路径（JSON 往返） |
| RDKit/环境变动 | 升级 RDKit 或更换 CPU 后需重新跑基准，不能沿用旧数字 |
| 初步观察的数字 | §6.1 为集成验证期间的观察值；正式数据以 §6.2–§6.4 / 数据文件为准 |
| 正式数据状态 | §6.2–§6.4 已回填（2026-11-30 02:33 运行，v0.2.0）；后续代码变更需重新跑 `scripts/benchmark.py` 并保留原始数据文件作为证据 |

---

## 9. 更新记录

| 日期 | 内容 |
|---|---|
| 2026-11-30 | 建立方法学/指标/复现说明 |
| 2026-11-30 | 回填正式基准（`docs/04_benchmark_data.md/.json`）：微基准 splice 1.79 ms/op、assess 6.242 ms/op；1/2/4/8 workers 扩展性 27.528/13.754/7.900/5.220 s，speedup 1.00/2.00/3.48/5.27，效率 1.000/1.000/0.870/0.659；最终产物 2078、拼接作业 4568、评估 2078，全部配置结果确定；回放校验 product#572 通过（13.39 ms） |
| 2026-11-30 | 记录可复现性修复：`farthest` 改用拓扑距离 + 确定性 tie-break（旧 3D 距离实现结果依赖构象，已修复）；最终 demo 计数 4568/2078/570、总节点 2649 |
