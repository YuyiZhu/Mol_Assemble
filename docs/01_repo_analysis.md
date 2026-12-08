# 01 · 原始仓库分析：Molecule_Splicing_3D

> **文档定位**：对原始原型仓库（两分子 3D 向量对齐拼接）的完整技术分析，作为新系统 `molassembly` 的设计依据。
> **分析对象**：上游仓库 [Tiny-Cube/Molecule_Splicing_3D](https://github.com/Tiny-Cube/Molecule_Splicing_3D)（MIT）的只读快照
> （`main.py` 438 行、`getBackboneMergedPoint.py` 187 行、原输入片段 `mol.mol`/`chain.mol`、`uv.lock`；
> 原预组合产物 `A_B_merged_180.mol` 已删除，相关数字为删除前实测）以及**重写前**的旧版 `README.md`（157 行历史版本）。
> **重要**：原型源码**不再随本项目分发**；本文中所有 `upstream/xxx:行号` 引用指向上游仓库快照路径（便于按上游源码复核），
> 本项目只在 `examples/original_repo/` 中保留了原仓库的两个输入片段 `mol.mol`、`chain.mol`（可直接导入使用）。
> **证据口径**：所有代码引用均给出 `文件:行号`（相对上游快照）；示例分子中的原子数、分子式、位点列表、夹角、键长等数字，
> 均为对原仓库 `mol.mol`/`chain.mol`（现位于 `examples/original_repo/`）的**只读** RDKit 复核结果（见附录 A；
> 其中 `A_B_merged_180.mol` 为**删除前**实测，该文件已不存在），不是性能基准数字。
> **结论先行**：原型的「X–H 位点 + 反向平行向量对齐 + 刚性变换 + 合并删 H 成键」几何思路是正确且可复用的；但存在 1 个会破坏手性的数学错误（`-I` 镜像矩阵）、多处位点规则缺陷、索引语义矛盾，以及去重/数据库/评估/并行/片段溯源能力的整体缺失，距离「core 逐层双侧扩张组合系统」有系统性差距。逐项问题见 §5。

---

## 1. 仓库定位

### 1.1 一句话定位

`Molecule_Splicing_3D` 是一个**单次、两分子、用户指定位点的 3D 拼接原型**：读取两个带显式 H 和 3D 坐标的分子文件，让分子 B 的某根 X–H 键与分子 A 的某根 X–H 键「反向平行」，再把 B 刚性平移到 A 的位点旁，删除两个位点 H 并建立一根新键，最后输出一个 `.mol` 文件。

### 1.2 它能做什么

| 能力 | 实现位置 | 说明 |
|---|---|---|
| 读取 `.mol/.sdf/.pdb` 并保留显式 H 与 3D 坐标 | `upstream/main.py:32-66` | `removeHs=False` + 手动 `SanitizeMol` |
| 自动扫描候选 X–H 位点（C/N） | `upstream/getBackboneMergedPoint.py:33-82` | 规则见 §3.3 |
| 按对称性对位点分组（未被主流程使用） | `upstream/getBackboneMergedPoint.py:85-140` | CanonicalRank 分组 |
| Rodrigues 旋转 + 刚性平移，把 B 的 X–H 向量转到 `-vecA` | `upstream/main.py:138-186`, `188-224` | 数学核心，见 §3.4–3.6 |
| 合并两分子、删冗余 H、成新键、`SanitizeMol` | `upstream/main.py:343-384` | RDKit `CombineMols` + `EditableMol` |
| 输出一个 V2000 `.mol` 文件 | `upstream/main.py:386-401` | 默认单键、键长 1.54 Å |

### 1.3 它不能做什么（摘要，详细证据见 §4、§5）

- **只能拼一次、只能拼一对分子**：没有「组合」概念，没有片段库、没有逐层扩展、没有左右臂状态。
- **没有位点状态管理**：不记录哪些位点已消耗、哪些仍开放；核心位点被消耗后「失效」这一语义在原实现中不存在。
- **没有分子身份与去重**：不计算 `SMILES`/`InChIKey`，不查数据库，重复运行只会覆盖同一个输出文件。
- **没有任何结构合理性判断**：只有 `SanitizeMol`（价态/芳香性合法性），没有位阻、平面性、可合成性、构象松弛。
- **没有并行、没有缓存、没有批量**：一次调用处理一个分子对，串行读取文件。
- **没有片段级溯源**：合并与删原子后，产物原子来自哪个片段的哪个原子无法恢复。
- **没有 CLI 与配置**：入口硬编码文件名、原子索引和输出文件名，必须改源码才能换输入。
- **存在一个破坏手性的数学错误**：反向特殊分支返回 `-I`（行列式 −1 的镜像变换），详见 P01。

### 1.4 与 `molassembly` 的关系

```
Molecule_Splicing_3D（原型）                 molassembly（目标系统）
──────────────────────────                   ─────────────────────────────────────────
单步「两分子拼接」                 ──复用──▶  core/chem：单步拼接原子操作（需修 P01 等）
自动位点扫描（C/N 硬规则）         ──重写──▶  fragment/site 识别（元素/杂化/价态/对称性）
用户硬编码索引                     ──重写──▶  片段库 + 位点元数据 + 配置化
单文件输出                         ──重写──▶  SQLite 数据库 + 去重 + 批量写入
无评估                             ──新建──▶  assess：合理性/位阻/平面性/可合成性
单线程一次                        ──新建──▶  assembly：core 种子 + Phase L/R 逐层并行扩张
无溯源                             ──新建──▶  provenance：AtomSource/RLE/装配树/回放/导出
```

原型的价值在于验证了「**用 H 的方向作为新键方向、180° 反向平行、刚性变换不破坏片段内部构象**」这一几何方案；新系统应把它降级为引擎内部的一个**单步拼接原语**，并在其外围补齐数据层、评估层、调度层与溯源层。

---

## 2. 文件清单与逐文件解读

### 2.1 清单

| 路径 | 行数/大小 | 角色 | 结论 |
|---|---|---|---|
| `upstream/main.py` | 438 行 | 拼接主程序（加载、位点、旋转、变换、合并成键、输出、`__main__` 示例） | 算法核心可用，但含 P01 手性错误及多类工程缺陷 |
| `upstream/getBackboneMergedPoint.py` | 187 行 | 位点识别 + 对称性分组 + 演示脚本 | 规则过窄；演示脚本引用不存在的输入文件 |
| `upstream/mol.mol` | 29 行 | 示例输入 A | 苯 `C6H6`，12 原子，6 个位点（实测） |
| `upstream/chain.mol` | 56 行 | 示例输入 B | 链状醚 `C7H16O3`，26 原子，5 个位点（实测） |
| `upstream/A_B_merged_180.mol` | 77 行 | 原示例输出（**已按项目要求删除**） | 36 原子/36 键，`C13H20O3`，新键 1.54 Å（删除前实测） |
| `upstream/uv.lock` | 55320 B | 依赖锁文件 | 项目名 `molecule-splicing-3d`，`requires-python = ">=3.11"` |
| 旧版 `README.md`（重写前，历史） | 157 行 | 原型说明文档；本任务已整体重写，旧内容仅作 §2.5 证据 | 引用不存在的 `merge_molecules.py`，多处与代码矛盾 |
| `upstream/README.md` | — | 不存在 | 旧 README 实际在根目录，见 §2.5 |
| `upstream/pyproject.toml` | — | 不存在 | 只有 `uv.lock`，所以旧 README 的 `uv sync` 无法在 `upstream/` 内直接工作 |

> **项目清理说明（v0.2.2）**：按项目需求，原型源码（`upstream/main.py`、`upstream/getBackboneMergedPoint.py`、
> `upstream/uv.lock`）**不再随本项目分发**（上游 MIT 仓库可通过上面的链接获取）；原仓库预先组合好的产物
> `A_B_merged_180.mol` 也已删除（组合结果由 `molassembly` 现场生成）。
> 原仓库的两个**输入片段**保留为示例数据，位于 `examples/original_repo/`，可直接导入新系统作为构建模块：
> `python3 -m molassembly.cli fragments import --db out/m.db --dir examples/original_repo/`
> （实测得到 2 个片段：苯 `C6H6`/6 位点、链状醚 `C7H16O3`/7 位点）。
> 下文中出现的 `upstream/xxx` 均为上游快照路径（未随本项目分发），`upstream/*.mol` 的实测数据对应
> 现位于 `examples/original_repo/` 的两个片段。

### 2.2 `upstream/main.py`（438 行）

#### 2.2.1 模块头部声明（与实现对照）

| 声明 | 证据 | 实际情况 |
|---|---|---|
| 「最终输出标准 `.xyz` 格式文件」 | `upstream/main.py:7`、`:257` | 实际写 `.mol`：`:389` 拼扩展名、`:394` `Chem.MolToMolFile` |
| 「角度 180° 反向平行」 | `:5-7`、`:296-301` | 几何目标正确，但特殊分支用 `-I`，见 P01 |
| 依赖「RDKit (>=2025.9.3)」 | `:15` | 与 `upstream/uv.lock` 一致 |
| 通过裸导入使用位点模块 | `:25` `from getBackboneMergedPoint import ...` | 依赖脚本所在目录进入 `sys.path`；以包/模块方式运行时失败 |

#### 2.2.2 函数职责表

| 函数 | 位置 | 职责 | 关键实现细节 |
|---|---|---|---|
| `load_mol(path)` | `:32-66` | 按扩展名读取 `.mol/.sdf/.pdb` | `removeHs=False, sanitize=False`；`.sdf` 只取第一条记录（`:50-51`）；读入后统一 `Chem.SanitizeMol(mol)`（`:65`）；检查 3D conformer（`:61-62`）；扩展名大小写敏感（`:45/48/52`） |
| `get_H_nonH(mol, idx_pair)` | `:70-127` | 从索引对中分辨 H 与非 H、取 3D 坐标 | 只做元素判断（`:109-116`），**不验证两原子之间是否真的成键**；边界按 `0..num_atoms-1` 校验（`:94-101`），即实际按 0-based 使用；docstring 却称 1-based（`:71-86`），见 P02 |
| `normalize_vector(v)` | `:131-136` | 向量单位化 | 范数 ≤1e-8 时**原样返回**（`:136`），零向量会被静默当作合法方向 |
| `rotate_matrix_from_vectors(v1, v2)` | `:138-186` | Rodrigues 旋转矩阵 | 一般分支 `R = I + sinθ·K + (1−cosθ)·K²`（`:185`），是 det=+1 的真旋转；但「反向」特殊分支返回 `-np.eye(3)`（`:167-168`），det=−1，是**点反射/镜像**，见 P01 |
| `transform_mol_coords(mol, R, T)` | `:188-224` | 逐原子 `new = R·old + T` | 原地修改 conformer；注释称「绕 Xb 点旋转」（`:305-307`），实际先绕原点旋转（`:310`），再靠平移纠正位置（`:320-322`） |
| `merge_mols_with_vector_align(...)` | `:226-401` | 完整拼接主流程 | `target_bond_length` 自赋值无操作（`:308`）；目标位置 `Xa + vecA_norm·1.54`（`:318`）；`CombineMols`（`:348`）→ `EditableMol`（`:352`）→ `AddBond`（`:363`）→ 删两个 H（`:369-378`）→ `SanitizeMol`（`:383`）→ `MolToMolFile`（`:394`） |
| `if __name__ == "__main__"` | `:406-438` | 演示入口 | 读 `mol.mol` 的第一个 C 位点当 `pairA`（`:419-427`），`pairB` 硬编码 `(4, 5)`（`:433`），输出前缀固定 `A_B_merged_180`（`:435`）；`auto_pairA` 可能为 `None` 导致 `get_H_nonH` 解包崩溃（`:423-427`） |

#### 2.2.3 主流程 6 步（与用户原描述一致）

1. **加载**：`load_mol` 读 A、B，保留 3D 与全部 H（`:270-277`）。
2. **识别位点**：`get_H_nonH` 取出 X 与 H 的索引和坐标（`:279-284`）。
3. **方向向量**：`vecA = Ha − Xa`、`vecB = Hb − Xb`，归一化（`:286-294`）。
4. **旋转矩阵**：目标 `target_vecB = −vecA_norm`，用 Rodrigues 求 `R`（`:296-302`）。
5. **刚性变换**：绕原点旋转 B（`:310`）→ 算平移使 `Xb` 落到 `Xa + 1.54·vecA`（`:312-322`）→ 打印校验距离与向量夹角（`:324-341`）。
6. **合并成键**：`CombineMols`（`:348`）→ `AddBond(Xa, Xb+numA)`（`:357-363`）→ 删两个位点 H（`:369-378`）→ `SanitizeMol`（`:383`）→ 写出 `.mol`（`:389-401`）。

### 2.3 `upstream/getBackboneMergedPoint.py`（187 行）

| 函数 | 位置 | 规则/行为 | 问题 |
|---|---|---|---|
| `load_mol` | `:15-30` | 只接受小写 `.mol`，参数 `removeHs=False, sanitize=True` | 与 `main.py` 的同名函数语义不同（重复实现、行为不一致） |
| `find_potential_merging_sites` | `:33-82` | 遍历原子，找带显式 H 的非 H 原子；先算 `degree = GetDegree() − explicit_h`（`:69-70`）；**C：`2 ≤ degree ≤ 3`**（`:74-76`）；**N：`degree == 2`**（`:78-80`）；**没有 O/S/卤素**；返回 `{"c_sites": [(idx, [h_idx...]), ...], "n_sites": [...]}` | 规则与文档/化学直觉多处不符，见 P03；不检查杂化、芳香性、价态可行性、对称性去重；若输入分子没有显式 H（如直接从 SMILES 来）会静默返回空位点 |
| `get_symm_sites` | `:85-140` | `CanonicalRankAtoms(breakTies=False)` 分组（`:106`）；同样 C/N 规则（`:124-134`）；返回 `{"c_symm_dict": [[...], ...], "n_symm_dict": [...]}` | 未被 `main.py` 调用；docstring 称「按对称序排序」（`:136-138`），实现是 `sorted(dict.values())` 按原子索引列表排序（`:137-140`），注释与实现不符；`has_h` 只认显式 H（`:118`） |
| `__main__` 演示 | `:147-185` | 读取 `ph.mol`、`c6.mol` | **这两个文件在 `upstream/` 中不存在**（实测缺失），脚本直接运行即失败；即使存在，`:166/:171` 的 `seits['c_sites'][0][1][0]` 在空位点时抛 `IndexError` |

### 2.4 示例数据文件（只读实测）

| 文件 | 原子数 | 分子式 | 关键核对结论 |
|---|---|---|---|
| `mol.mol` | 12（6 重原子） | `C6H6` | 苯；6 个 C 全部被识别为 `c_sites`：`[(0,[6]), (1,[7]), …, (5,[11])]`；`n_sites=[]` |
| `chain.mol` | 26（10 重原子） | `C7H16O3` | 链状醚（含 3 个醚氧）；`c_sites = [(0,[1,2]), (8,[9,10]), (11,[12,13]), (15,[16,17]), (18,[19,20])]`；`n_sites=[]`；**原子 4 是端基 CH3（带 H5/H6/H7），不在 `c_sites` 中** |
| `A_B_merged_180.mol`（已删除，删除前实测） | 36（16 重原子） | `C13H20O3` | 由 12 + 26 − 2 个位点 H 得到；36 根键；**新键为原子 0–15，键长 1.540 Å**；产物 SMILES 为「苯基接在链端 CH2 上」的醚 |
| `uv.lock` | — | — | `name = "molecule-splicing-3d"`、`requires-python = ">=3.11"`、`rdkit >=2025.9.3` |

**交叉矛盾（重要）**：`main.py:433` 硬编码 `pairB=(4, 5)`，即把「链端 CH3 的某个 H」当作偶联位点；而同一个仓库的位点识别器 `find_potential_merging_sites` 明确排除了 `degree == 1` 的端基碳（`upstream/getBackboneMergedPoint.py:75`），所以**示例用法选中的位点，按仓库自己的位点规则是无效位点**。这说明原型的「位点识别」与「实际拼接入口」之间没有任何契约约束，是两套各自为政的逻辑。

### 2.5 旧 README（重写前的根目录 `README.md`，157 行）

> **证据口径说明**：旧版 README 已被本项目的 [README.md](../README.md) 整体重写。本节及 §5 P04 中所有 `旧 README:行号` 均指**重写前**的 157 行版本，作为「原型曾如此声称」的历史证据；当前 `README.md` 不再包含这些错误。

旧 README 描述的是原型仓库 `Molecule_Splicing_3D`，包含：功能特点、安装（uv/pip）、`main.py` 用法、`getBackboneMergedPoint.py` API、**`merge_molecules.py` 用法**、算法原理、文件结构、位点定义、注意事项、MIT License。

但旧 README **不能作为新项目文档基础**，因为存在一批硬性错误（详见 P04）：

| # | 旧 README 说法 | 证据 | 代码/仓库事实 |
|---|---|---|---|
| 1 | 简单拼接工具 `merge_molecules.py`，含 `--info`、位置参数用法 | `旧 README:75-93`, `:126` | `upstream/merge_molecules.py` **不存在**（实测缺失）；文件结构图也把不存在的文件画进树里 |
| 2 | `pairA`/`pairB` 是 0-based | `旧 README:41`, `:151` | `main.py:229-230` 注释写「1 开始索引」；`get_H_nonH` docstring 写 1-based 且称自动转 0-based（`main.py:71-86`）；代码实际没有 `-1` 转换，按 0-based 使用（`main.py:94-101`） |
| 3 | 输出格式 `.mol` | `旧 README:43` | `main.py:7`、`:257` 写 `.xyz`；代码写 `.mol`（`:389-394`） |
| 4 | Python >= 3.8 | `旧 README:17` | `upstream/uv.lock:3` `requires-python = ">=3.11"`；新 `pyproject.toml` 也是 3.11 |
| 5 | 示例输出「碳原子 (sp3, degree=3, ≥1H)」「氮原子 (degree=3, 1H)」 | `旧 README:66-72` | 代码 C 允许 `degree ∈ {2,3}`（`getBackboneMergedPoint.py:75`），**包括芳香 sp2 碳**（实测苯 6 个位点全部命中）；N 仅 `degree == 2`（`:79`），与其自身示例的 `degree=3` 矛盾 |
| 6 | 位点是非 H 原子（C、N、O、S 等） | `旧 README:136` | 代码只处理 C 和 N（`:74-80`），**没有 O/S/卤素** |
| 7 | 文件结构图含 `merge_molecules.py` | `旧 README:121-130` | 实际（清理前）`upstream/` 有 `mol.mol`、`chain.mol`、`A_B_merged_180.mol` 等示例，却没列；`upstream/` 也没有 `pyproject.toml`，`uv sync` 无法在存档目录内直接工作；当前已只保留输入片段 |

> 结论：新 `README.md` 必须整体重写；旧 README 只能作为「原型曾声称什么」的历史材料，不能沿用其命令/文件/规则描述。

---

## 3. 算法原理

### 3.1 总体流水线

```
输入 A.mol / B.mol（含显式 H、3D 坐标）
        │
        ▼
 [1] load_mol：保留 H、3D；Chem.SanitizeMol
        │
        ▼
 [2] get_H_nonH：pairA(1-based 文档/实际 0-based) → (Xa, Ha), (Xb, Hb)
        │        位点"自动识别"仅用于 pairA 的默认值；pairB 由用户/硬编码给出
        ▼
 [3] vecA = Ha - Xa,  vecB = Hb - Xb   （单位化）
        │
        ▼
 [4] R = Rodrigues(vecB → -vecA)      ← 目标：两根 X–H 键反向平行
        │
        ▼
 [5] B 绕原点旋转 R：Xb' = R·Xb；再平移 T = (Xa + 1.54·vecA) - Xb'
        │        刚性变换：片段内部键长/键角/手性保持不变（本意）
        ▼
 [6] CombineMols(A, B')：B 的原子索引整体偏移 numA
        │
        ▼
 [7] AddBond(Xa, Xb+numA, single) → RemoveAtom(Ha) → RemoveAtom(Hb+numA)
        │
        ▼
 [8] SanitizeMol → MolToMolFile 单个 .mol 输出
```

### 3.2 加载：为什么必须保留显式 H

拼接的「手柄」就是 X–H 键：H 既提供方向向量，又是成键后必须删除的原子。因此 `removeHs=False` 是算法前提（`upstream/main.py:40`）。原实现先 `sanitize=False` 读入、成键前再统一 `SanitizeMol`（`:47`、`:65`），这个「读取—拼接—统一 sanitize」的顺序对 3D 工况是合理的，新系统应保留。

### 3.3 位点识别规则

原实现的位点定义是「带至少一个显式 H 的非 H 原子」，再按元素加度数约束：

| 元素 | 规则（`getBackboneMergedPoint.py`） | 实际含义 | 缺陷 |
|---|---|---|---|
| C | `2 ≤ heavy_degree ≤ 3`（`:74-76`） | 既包括 sp3 的 CH2/CH3（degree 1 被排除，所以 CH3 不算）、也包括 sp2 的芳香 CH（苯的每个碳 heavy_degree=2 → 命中） | 未区分杂化/芳香性；与旧 README 的「sp3」描述不符；端基 CH3（degree=1）被排除，但 `__main__` 的 `pairB=(4,5)` 恰恰是端基 CH3 |
| N | `heavy_degree == 2`（`:78-80`） | 只覆盖仲胺型 N–H；伯胺（degree=1）与芳香 N 等被排除 | 规则过窄且无化学解释；与旧 README 示例（degree=3）矛盾 |
| O/S | 无 | 完全排除 | 醚/醇/硫醇的 O–H、S–H 无法作为偶联位点；旧 README 却声称支持 O/S |
| 其他 | 无 | 排除卤素、P、B、Si 等 | 化学空间受限 |
| 对称性 | `get_symm_sites` 按 CanonicalRank 分组 | 提供「等价位点」信息 | 未被主流程使用；无「每片段取几个位点」的约束 |
| 位点状态 | 无 | 每次重新扫描整分子 | 没有「已消耗/仍开放」状态，无法支撑逐层扩张 |

### 3.4 方向向量与「反向平行」目标

设 A 的位点为 `Xa–Ha`，B 的位点为 `Xb–Hb`，定义：

```
vecA = Ha − Xa        （Xa 指向 H，即 A 上"空出来"的方向）
vecB = Hb − Xb        （Xb 指向 H）
```

要让新键 `Xa–Xb` 同时"接在原来两根 X–H 键的位置上"，需要：

1. 从 Xa 看，新键方向应是 `vecA`（H 被替换掉后，新键沿原 H 方向伸出）→ `Xb = Xa + L·vecA_norm`；
2. 从 Xb 看，新键方向应是 `vecB`（同理）→ 即 `Xb→Xa` 方向 = `−vecB`；
3. 联立得 `vecB = −vecA`，即两根 X–H 键**反向平行**（180°）。

这个几何方案有一个很好的性质（实测验证，见 §3.8）：新键沿原 X–H 方向，因此 **X 原子周围的键角被完整保留**——sp3 位点保持约 109.5°，芳香 sp2 位点保持约 120° 且新取代基位于环平面内。这解释了为什么原型的「单步拼接」几何值得保留。

### 3.5 Rodrigues 旋转

给定单位向量 `v1`（B 的 X–H 方向）与目标单位向量 `v2`（`−vecA`）：

```
轴 k = normalize(v1 × v2)
角 θ = arccos(clip(v1 · v2, −1, 1))
反对称矩阵 K = [[0, −kz, ky], [kz, 0, −kx], [−ky, kx, 0]]
R = I + sinθ·K + (1 − cosθ)·K²
```

对一般位置（`v1` 与 `v2` 不共线）该公式给出 det=+1 的真旋转，旋转 B 不会改变其内部几何与手性。原实现的两个特殊分支是问题所在：

| 分支 | 条件（`upstream/main.py:165-168`） | 返回 | 数学性质 | 评价 |
|---|---|---|---|---|
| 已同向 | `allclose(v1, v2)` | `I` | det=+1 | 正确：不需要旋转 |
| 已反向 | `allclose(v1, -v2)` | `-I` | **det=−1**，空间点反射（镜像） | **错误**：这不是 180° 真旋转，会把 B 变成镜像，见 P01 |
| 一般情况 | 其他 | Rodrigues 公式 | det=+1 | 正确（但近平行时数值鲁棒性差，见 P06） |

> 注意分支语义：调用处 `v1 = vecB_norm`、`v2 = −vecA_norm`（`upstream/main.py:299-301`），所以「`v1 ≈ −v2`」实际等价于「`vecB ≈ vecA`」，即**两根 X–H 键方向相同**（而不是函数 docstring 字面写的「v1 与 v2 反向」）。命名与注释的错位进一步掩盖了 bug。

### 3.6 刚性变换（旋转 + 平移）

原实现分两步：

```
步骤 1：B' = R·B            （绕坐标原点旋转；代码 :310）
步骤 2：B'' = B' + T，其中 T = (Xa + 1.54·vecA_norm) − Xb'   （代码 :318-322）
```

最终变换是 `X ↦ R·X + T`，只要 `R` 是正交矩阵且 det=+1 就是**刚体变换**（保长度、保角度、保手性）。绕不绕 Xb 只是分解方式不同：

```
绕 Xb 旋转再平移 ⇔ 绕原点旋转再平移，T 差一个 (Xb − R·Xb) 修正项
```

所以「绕原点旋转」本身**不是**几何错误，真正的错误只在于 `R` 可能取了 `-I`；代码 `:305-307` 的注释「绕 Xb 点旋转 180°」与实现不一致，属于可维护性问题（P07）。

### 3.7 合并、成键、删 H

| 步骤 | 实现 | 细节/风险 |
|---|---|---|
| 合并 | `Chem.CombineMols(molA, molB_transformed)`（`:348`） | 原子顺序为 A 全部原子在前、B 全部原子在后；B 原子索引偏移 `numA`（代码假设见 `:354-358`）；只保留坐标，不建立原子级映射 |
| 编辑 | `Chem.EditableMol(merged)`（`:352`） | 允许增删键/原子 |
| 成键 | `ed.AddBond(Xa, Xb+numA, bond_type)`（`:363`） | 新键默认单键，键级/键长不随元素改变 |
| 删 H | 先删索引大的 `Hb+numA`，再删 `Ha`（`:369-378`） | 删除后 RDKit 会**重排原子索引**，代码只保证删除顺序正确，不输出任何映射；`if Ha_idx < Hb_merged_idx` 恒真（见 P09） |
| 校验 | `Chem.SanitizeMol(merged)`（`:383`） | 只校验价态/芳香性等拓扑合法性；失败抛异常且未捕获；不校验位阻、几何、能量 |

### 3.8 一次完整拼接的实算走查（`mol.mol` + `chain.mol`）

用只读脚本对仓库自带示例做数值复核（非性能基准）：

| 量 | 值 | 来源 |
|---|---|---|
| A 位点 | `Xa=0, Ha=6`（苯 C0–H6） | `main.py:425-427` 取第一个 C 位点；`getBackboneMergedPoint.py` 扫描结果 |
| B 位点 | `Xb=4, Hb=5` | `main.py:433` 硬编码；注意原子 4 是端基 CH3，不在位点识别器的 `c_sites` 中 |
| `vecA`（归一化） | `(−0.5000, −0.8660, 0.0004)` | `Ha − Xa` |
| `vecB`（归一化） | `(−0.4887, 0.0391, −0.8716)` | `Hb − Xb` |
| `angle(vecA, vecB)` | **77.87°** | 既不平行也不反平行 → 走一般 Rodrigues 分支，该示例**未触发** `-I` 镜像 bug |
| 旋转角（vecB → −vecA） | 102.13° | `arccos(vecB·(−vecA))` |
| 新键 | 原子 0–15，键长 **1.540 Å**、单键 | 对原示例输出（删除前）实测 |
| 产物 | `C13H20O3`，36 原子/36 键 | 12 + 26 − 2 个位点 H |
| 连接处键角 | 苯环 C 处三个角均 120.0°；原 CH3 碳处 109.45°–109.59° | 与「新键沿原 X–H 方向」的预期一致 |
| 非键接触 | 最紧接触为 H–H 1.904 Å（`d/(r_i+r_j)=0.79`，拓扑距离 5） | 说明刚性拼接后**已经出现临界位阻接触**，原实现没有任何检查/松弛 |

> 该走查说明：几何方案本身是对的（键角保持、键长可控），但**「几何正确」不等于「结构合理」**——位阻、构象、可合成性都需要独立评估层，这正是需求 2 的动机。

### 3.9 算法成立的前提与优点

**成立前提**：单次两分子；位点由用户给定且确实是 X–H 键；只成一根单键；两片段通过 X–H 方向"互换 H"在几何上合理；不需要去重、评估、溯源、批量。

**可复用的优点**：

- 用 X–H 键方向定义新键方向，天然保持连接处键角，是低成本、无嵌入（embedding）的 3D 拼接方案；
- 刚性变换保证片段内部构象/手性不被改变（本意；`-I` 分支除外）；
- 全流程确定性、无需力场优化即可得到可用的初始结构；
- 与 RDKit `CombineMols/EditableMol` 生态兼容，改造成本低。

---

## 4. 与「core 逐层扩张」目标的差距

### 4.1 目标语义（以 `docs/INTERFACES.md` + Lead 最新语义同步为准）

目标产物是**层层嵌套的链式组合**：

```
[frag-[frag-[frag-[core]_0-frag]_1-frag]_2-frag]_n
```

记核心单元数为 `c ∈ {1, 2}`、每个臂的延伸层数为 `n`，则：

| 语义 | 约定 |
|---|---|
| 总片段数 | `c + 2n`（核心单元 + 左臂 n + 右臂 n）；`n = 0` 时核心本身即最终产物 |
| `layer` | 核心层 = 0；最终产物 `kind='product'`、`layer=n`、`depth_l=depth_r=n` |
| 中间态 | `kind='arm'`，`layer=max(depth_l, depth_r)`；Phase L 阶段 `depth_r=0` |
| 核心 | 由 1 或 2 个片段组成：2 个片段时按 `CoreSpec.joins` 指定的位点对先拼成核心；核心再指定 2 个开放位点（L/R）用于左右臂延伸 |
| 位点失效 | 任何位点一旦参与成键（H 被删除、键建立）即「失效」，不可复用；核心的 L/R 两个位点分别被第一层片段消耗后，核心不再提供开放位点 |
| 片段位点约束 | **内层**片段至少 2 个候选位点（1 个用于接入，≥1 个留给下一层）；**最外层**允许只有 1 个位点（端基封端）；对应 `AssemblyConfig.min_inner_sites=2`、`allow_terminal_monotopic=True` |
| 生长位点选择 | 多候选位点时按 `growth_site_strategy` 选择：`farthest`（**拓扑距离 BFS 键数最远** + 对称序/原子索引确定性 tie-break，与 3D 构象无关）/`first`（确定性首个）/`all`（枚举全部，产生分支） |
| 去重 | **只有最终产物（`kind='product'`）做全局 InChIKey 唯一去重**（DB 部分唯一索引）；`core`/`arm` 中间态允许跨 run 重复，用于可追溯与回放；本次运行内部对任意节点先做内存去重 |
| 两侧 | 左臂、右臂由核心开放位点顺序决定（`side ∈ {"L","R"}`），只用于追溯展示，不参与化学判断 |

### 4.2 差距清单

| 能力维度 | 原型现状（证据） | 目标要求 | 差距性质 |
|---|---|---|---|
| 组合次数 | 一次调用拼一对（`main.py:406-438`） | core 种子 + 双侧 n 层、可枚举大量组合 | 缺失 |
| 核心构建 | 只支持 A/B 两分子拼接 | 核心可由 1 或 2 个片段按位点拼成，再保留 2 个开放位点 | 缺失 |
| 位点状态 | 无状态，每次都重新扫描整分子 | 每个节点维护开放位点列表（L/R）、消耗即失效 | 缺失 |
| 片段库 | 无；输入是文件路径 | 片段 = 3D molblock + 位点元数据（元素/重原子度/芳香性/对称序），增删改查 | 缺失 |
| 组合枚举/调度 | 无 | Phase L / Phase R 逐层 BFS 扩张、任务分块、进程池并行 | 缺失 |
| 去重 | 无分子身份（不产 SMILES/InChIKey） | 最终产物全局 InChIKey 去重 + 运行内内存去重 | 缺失 |
| 数据库 | 无，单文件覆盖输出（`main.py:389-394`、`:435`） | SQLite（WAL）CRUD、批量事务、索引、lineage 查询、导出 | 缺失 |
| 结构评估 | 只有 `SanitizeMol`（`main.py:383`） | 合理性/位阻/平面性/可合成性指标 + 硬过滤 + 评分 + 可选 MMFF 松弛 | 缺失 |
| 并行 | 单线程串行，每次调用重复读文件（`main.py:272-273`） | 进程池、worker 初始化缓存、chunk、parent 统一写库 | 缺失 |
| 片段级溯源 | 无；Merge/RemoveAtom 后原子来源不可恢复（`main.py:348-378`） | `AtomSource`（原子级来源）+ RLE 压缩 + 装配树 + 回放 + SDF/CSV 导出 | 缺失 |
| 手性/立体化学 | `-I` 镜像分支会反转手性（`main.py:167-168`） | 只用真旋转；保留/校验立体化学 | 错误 + 缺失 |
| 配置化 | 无配置文件，全硬编码 | 纯 dataclass 配置 + JSON 覆盖（`src/molassembly/config.py`） | 缺失 |
| CLI/工程化 | 无 CLI，改源码才能换输入（`main.py:432-437`） | `python3 -m molassembly.cli` 子命令 + 测试 + 打包 | 缺失 |
| 错误处理 | 裸 `Exception`、未捕获 sanitize 失败、`None` 解包崩溃 | 契约化异常/降级、评估返回 reject 而非抛错 | 缺失 |
| 测试 | 无 `tests/` | pytest 全模块覆盖、离线快速 | 缺失 |

### 4.3 可复用 vs 必须重写

| 原型资产 | 处理方式 | 落点（新系统） |
|---|---|---|
| X–H 位点方向 ≈ 新键方向、180° 反向平行、刚性变换 | **复用几何思想** | `src/molassembly/chem.py` 的 `splice_molecules`（新系统已实现，以代码为准） |
| Rodrigues 一般分支公式 | 复用但**重写特殊分支**（真旋转；正交性/det 断言） | 同上 |
| `CombineMols` + `EditableMol` + 删两个 H | 复用操作序列，但必须**同步产出原子映射** | 同上（`SpliceResult`，契约 §6） |
| `load_mol` 思路（保留 H/3D、读后 sanitize） | 重写为可复用函数（支持 molblock 字符串、多格式、错误契约） | `src/molassembly/chem.py:load_mol/load_molblock` |
| 位点扫描规则 | **重写**：按 `SiteConfig`（元素 C/N/O/S、min_heavy_degree、芳香性、每片段上限） | `src/molassembly/fragments.py`（已实现，以代码为准） |
| `get_symm_sites` 对称性思路 | 重写为片段位点元数据的一部分（`SiteSpec.symmetry_rank`，减少等价组合） | 同上 |
| 输出单 `.mol` | 重写为 `ProductRecord` → SQLite + SDF/CSV 导出 | `db.py` / `provenance.py`（已实现，以代码为准） |
| 无配置、无 CLI | 新建 | `config.py`（已实现）/ `cli.py`（进行中） |

### 4.4 结论

原型是一个「**单步几何变换脚本**」，目标系统是一个「**带数据库、评估、并行调度的组合搜索引擎**」。唯一值得原样继承的是单步拼接的几何原语；而它还包括一个必须修复的手性错误。因此新系统的正确做法不是"在 `main.py` 上加循环"，而是：

1. 把单步拼接重写为带映射的纯函数原语（修 P01/P05/P06/P09/P20）；
2. 在其上实现片段库、站点状态机、逐层扩张与并行调度（对应需求 3）；
3. 用 SQLite 与 InChIKey 去重承载产物（需求 1）；
4. 用评估层过滤不合理结构（需求 2）；
5. 用 `AtomSource`/装配树/回放承载可追溯（需求 4）。

映射到改进方案的章节见 §6。

---

## 5. 代码级问题清单

> 严重度：**高** = 会导致化学错误或需求无法实现；**中** = 特定输入下错误或明显降低可用性；**低** = 可维护性/健壮性问题。
> 修复建议只给方向，完整方案见 `docs/02_improvement_plan.md`。

### P01【高】反向特殊分支返回 `-I`，产物被镜像，手性与立体化学错误

- **证据**：`upstream/main.py:167-168`
  ```python
  if np.allclose(v1, -v2):
      return -np.eye(3)  # 两向量反向，180° 旋转
  ```
- **数学事实**：`det(-I) = (−1)³ = −1`，`-I` 是**空间点反射（中心反演）**，属于第二类正交变换（improper rotation），不是任何绕轴 180° 真旋转。绕与 `v1` 垂直的单位轴 `n` 的真 180° 旋转应为 `R = 2nnᵀ − I`（`det=+1`）。
- **触发条件**：调用处 `v1 = vecB_norm`、`v2 = −vecA_norm`（`main.py:299-301`），所以条件等价于 `vecB ≈ vecA`，即**两根 X–H 键方向相同/近平行**。当 `vecB` 恰好平行于 `vecA` 时（例如所有片段都按同一模板方向生成、或线性片段），必然触发；`np.allclose` 默认容差还会把「近平行」也吞进该分支。
- **影响**：
  1. B 片段被整体镜像：手性中心 R↔S 反转、对映体/非对映体错误、顺反与螺旋构象翻转；产物 3D 坐标无法通过旋转叠加回原始 B 片段；
  2. 由于镜像后 `vecB' = −vecB = −vecA = 目标`，向量对齐校验（`:338-341`）仍会显示「夹角 180°，正常」——**错误被自检掩盖**；
  3. 下游 `InChIKey` 去重会把错误对映体当成另一个分子（或与其他产物错误合并），评估分数基于错误构象，溯源回放会固化错误。
- **修复方向（新系统已落地，以代码为准）**：统一构造真旋转；`v1 ≈ −v2` 时取任意与 `v1` 垂直的单位轴 `n`（如把最小分量基向量投影到 `v1` 的垂面再归一化），`R = 2nnᵀ − I`；对所有分支断言 `RᵀR ≈ I` 且 `det(R) ≈ +1`。最终实现中 `chem.rotation_matrix` 固定使用 proper rotation，**无 `rigid_align` 配置项**。

### P02【高】输入索引的 1-based / 0-based 文档自相矛盾，代码无转换

- **证据**：
  - `upstream/main.py:71-86`：docstring 写「从 1-based 索引对识别」「自动将用户输入的 1-based 索引转换为程序使用的 0-based 索引」——但 `get_H_nonH` 内**没有任何 `−1` 操作**（`:89-116`）；
  - `upstream/main.py:229-230`：注释「`pairA` (54,5) - 1 开始索引」；而同一函数的参数说明 `:242-243` 写「0-based」；
  - `upstream/main.py:94-101`：边界校验按 `0 ~ num_atoms−1` 处理；
  - 根 `旧 README:41`、`:151`：写 0-based；
  - 实例：`main.py:433` 传入 `pairB=(4,5)`，实测对应 `chain.mol` 的 C4–H5（0-based），可正常执行。
- **影响**：用户若按 `get_H_nonH` docstring 传 1-based，程序会静默错位一个原子：或把相邻非 H 原子当 H（抛「无唯一 H/非 H 组合」），或把别的 H 当成位点 H 删掉，得到错误连接甚至不可 sanitize 的结构；这是仓库内部「文档之间也不一致」的典型。
- **修复方向**：全系统统一 0-based（与 `models.py:5` 契约一致），在 API/CLI 边界校验并明确报错；删除/更正一处 docstring；旧 README 的错误说法不得带入新 README。

### P03【高】位点识别规则缺陷：元素、杂化、价态、对称性与状态管理

- **证据**：`upstream/getBackboneMergedPoint.py:74-80`
  ```python
  if atomic_num == 6:
      if degree <= 3 and degree > 1:      # C：2 或 3
  elif atomic_num == 7:
      if degree == 2:                     # N：仅 2
  ```
- **具体缺陷**：
  1. **C 的 `2 ≤ degree ≤ 3` 未区分杂化**：芳香 sp2 CH（heavy_degree=2）全部命中（实测 `mol.mol` 苯的 6 个碳全部被列为位点），与旧 README「sp3」描述不符；sp2 位点做 sp3 式拼接在化学上未必合理，需要元数据（`aromatic`、杂化）供上层筛选；
  2. **N 仅 `degree == 2`**：伯胺（degree=1）、芳香 N–H、部分杂环 N 被排除；旧 README 自己的示例却写「氮原子 (degree=3, 1H)」——文档与代码矛盾；
  3. **完全没有 O/S/卤素/P/B/Si**，旧 README 却声称「C、N、O、S 等」；
  4. **无价态可行性判断**：把 H 换成一个新键后，X 的价态/形式电荷是否仍然合法没有检查（新系统 `SiteConfig.bond_order_for_site` 正是为此预留）；
  5. **无 `max_sites_per_fragment` 安全阀**：链状分子位点数随原子数线性增长，逐层扩张时会组合爆炸；
  6. **无位点失效跟踪**：识别器每次重新扫描整分子，不认识「H 已被删除、位点已被消耗」；逐层扩张必须维护每个节点的开放位点状态；
  7. **无对称性去重参与决策**：`get_symm_sites` 只分组、未用于减少等价组合；
  8. **依赖显式 H**：输入若没有显式 H（如 SMILES 直接建分子），`h_neighbors` 为空，静默返回 `[]`，没有报错（`:62-66`）。
- **影响**：位点集合既可能过宽（芳香 sp2、端基/不适价态）也可能过窄（O/S、伯胺）；无法支撑「每片段 ≥2 位点 / 最外层可 1 位点」的分类约束，也无法做等价组合压缩。
- **修复方向**：片段入库时一次性扫描并持久化 `SiteSpec`（元素、重原子度、芳香性、对称序、价态可行性），运行期只做状态管理；规则由 `SiteConfig` 配置化。

### P04【高】文档与代码不一致（旧 README 引用不存在的文件、索引/输出/版本/规则多处矛盾）

- **证据**：见 §2.5 表格。最关键三条：
  1. **`merge_molecules.py` 不存在**：`旧 README:75-93`（用法）、`:126`（文件结构）都引用了它，但 `upstream/` 实测没有该文件——按旧 README 操作会直接失败；
  2. **索引语义矛盾**：`旧 README:41/151` 说 0-based，`main.py:229-230/71-86` 说 1-based；
  3. **输出格式矛盾**：`main.py:7/257` 说 `.xyz`，`旧 README:43` 说 `.mol`，代码写 `.mol`（`main.py:389-394`）。
  4. 另有：Python 版本（README ≥3.8 vs `uv.lock` ≥3.11）、位点规则示例（README sp3/degree=3 vs 代码含 sp2/degree∈{2,3}、N degree=2）、元素范围（README 含 O/S vs 代码仅 C/N）。
- **影响**：使用者按文档操作会得到与预期不同的原子索引/文件格式，甚至找不到脚本；这类文档债务在新项目中会被放大（4 个新需求都依赖明确的配置/CLI/数据契约）。
- **修复方向**：新 README 全量重写；所有 CLI/配置/索引约定以 `docs/INTERFACES.md` 为准；文档中不出现未实现文件或命令。

### P05【中高】不校验两原子是否真的成键，也不校验位点化学可行性

- **证据**：`upstream/main.py:109-116` 只判断原子序数，不调用 `GetBondBetweenAtoms` 或检查键型/键长；随后直接用 `Ha − Xa` 当"键方向"（`:289-290`），并 `RemoveAtom(Ha)`（`:369-378`）。
- **影响**：传入非成键的 (X, H) 对时，方向向量无物理意义；删掉的 H 可能根本不在 X 上 → X 的价态不降反升或其它原子缺 H，`SanitizeMol`（`:383`）抛异常（未捕获）或产生化学上错误的结构；也允许 H 与 X 相邻但属于不同官能团、或 X 已无 H 可删的边界情况。
- **修复方向**：位点扫描与拼接入口都强制校验「X–H 之间存在单键」、成键后价态合法；失败走评估 reject/异常契约而不是静默继续。

### P06【中】旋转数值鲁棒性不足

- **证据**：
  - `normalize_vector` 对零/近零向量原样返回（`upstream/main.py:136`）；
  - 近反平行时 `cross` 接近零，`k = cross / cross_norm`（`:172-174`）方向由浮点噪声决定；
  - 无 `det(R)`/正交性校验（`:185`）；
  - `np.allclose` 用默认 `rtol=1e-5, atol=1e-8`，容差边界附近产物姿态不连续。
- **影响**：微小坐标噪声可导致 B 的方位角跳变、结果不可复现（相同化学输入不同文件数值 → 不同产物构象/能量）；零向量输入得到 NaN/异常旋转。
- **修复方向**：零向量显式报错；近共线用四元数/轴角 + 稳定轴选择；统一走「真旋转 + det/正交断言」；对 180° 情况明确选轴策略并记录，保证确定性。

### P07【低中】变换语义注释错误与自赋值

- **证据**：`upstream/main.py:305-307` 注释「绕 Xb 点旋转 180°」，实际 `:310` 绕原点；`:308` `target_bond_length = target_bond_length` 无操作；`:354-358` 用注释解释索引偏移，却把偏移规则散落在代码注释里。
- **影响**：最终坐标在数学上等价（P01 之外无误），但误导维护者，掩盖了「180° 旋转轴未定义」这一设计缺口；自赋值是死代码。
- **修复方向**：删除死代码；把「旋转轴/方位角选择策略」显式化为配置与文档。

### P08【中高】拼接后无构象松弛，也无几何/位阻/键长合理性校验

- **证据**：`upstream/main.py:324-341` 只打印距离与夹角，没有任何阈值判断；`:381-383` 仅 `SanitizeMol`；`:234`/`:318`/`:437` 新键长固定 1.54 Å，不随元素/键级变化；全流程无位阻、键角、环张力、能量检查或 MMFF/UFF 优化。
- **实测佐证**：原仓库预先组合的产物（已删除，删除前实测）中，最紧的**非键 H–H 接触为 1.904 Å**（`d/(r_i+r_j)=0.79`，按新系统 `AssessConfig.vdw_scale_clash=0.82` 会被判为 `STERIC_CLASH` 级接触），说明「几何自洽」不等于「结构合理」。
- **影响**：产物可能含严重原子重叠、非物理键长/键角、高张力环；后续筛选/合成评估没有依据；无法满足需求 2。
- **修复方向**：拼接后用评估层做硬过滤 + 评分，可选对连接处附近做 MMFF 局部松弛（固定远处原子）；键长按元素共价半径/键级查表；角度/二面角指标入评估。

### P09【中】删除冗余 H 的索引逻辑死分支，且删除后无索引映射

- **证据**：`upstream/main.py:369-378`
  ```python
  if Ha_idx < Hb_merged_idx:   # 恒真：Ha_idx ∈ [0, numA)，Hb_merged_idx ≥ numA
      ed.RemoveAtom(Hb_merged_idx); ed.RemoveAtom(Ha_idx)
  else:
      ed.RemoveAtom(Ha_idx); ed.RemoveAtom(Hb_merged_idx - 1)   # 死代码
  ```
- **事实**：示例 `numA=12, Ha_idx=6, Hb_merged_idx=17`，条件 6 < 17 恒成立；`else` 分支永不执行。
- **影响**：当前单对拼接行为正确（先删大索引），但死分支暗示作者对「同分子自拼接 / A、B 索引相同」的担忧并未真正处理；更关键的是 `RemoveAtom` 后原子索引整体重排，代码**不保留任何 旧索引→新索引 映射**，导致无法做原子级溯源（见 P11），也无法把 junction 原子索引回写到产物。
- **修复方向**：拼接函数显式返回原子映射（`CombineMols` 偏移 + `RemoveAtom` 移位表），并断言删除索引顺序；单测覆盖恒等分支与边界。

### P10【高】无去重、无数据库、无分子身份（需求 1 缺失）

- **证据**：全文件没有 SMILES/InChI/InChIKey 计算；没有 SQLite/任何持久化索引；输出固定前缀 `out_path="A_B_merged_180"`（`upstream/main.py:435`）→ 重复运行覆盖同名文件（`:389-394`）；没有 run/产物记录、没有与已有分子的比较。
- **影响**：
  - 无法回答「这个组合是否已经做过」；逐层扩张会产生大量重复产物（等价位点/对称组合），没有去重会导致组合爆炸与重复存储；
  - 产物文件互相覆盖，无历史、无统计、无查询（`docs/INTERFACES.md §5` 的 CRUD/去重/lineage 全部缺失）；
  - 需求 1「轻量数据库增删改查」完全无法承接。
- **修复方向**：产物落库为 `ProductRecord`，以完整 InChIKey 为身份；最终产物 `kind='product'` 全局唯一去重（部分唯一索引），中间态 `core/arm` 允许跨 run 重复；批量事务 + 索引（`docs/02_improvement_plan.md §2`）。

### P11【高】无片段级/原子级溯源（需求 4 缺失）

- **证据**：`upstream/main.py:348` `CombineMols` 后仅假设 B 偏移 `numA`（`:357-358`）；`:369-378` `RemoveAtom` 重排索引后不记录任何映射；产物文件只有原子坐标与键，没有「原子来自哪个片段/片段的第几个原子」、没有装配树、没有 junction 记录、没有父节点/层数。
- **影响**：
  - 无法回溯「产物由哪些片段、以什么顺序、在哪些位点拼成」；
  - 无法对单个产物做审计、复现、按片段检索、局部修改或可视化高亮；
  - 无法计算「产物中某片段贡献了哪些原子」这类统计；
  - 需求 4「每个片段可追溯」完全无法承接。
- **修复方向**：`AtomSource` 原子级来源 + RLE 压缩；装配树节点（parent/fragment/side/layer/junction）；回放重建与导出（`docs/02_improvement_plan.md §5`）。

### P12【高】无结构合理性/可合成性/位阻/平面性评估（需求 2 缺失）

- **证据**：只有 `Chem.SanitizeMol`（`upstream/main.py:383`）；无位阻、平面性、SA Score、PAINS/Brenk、小环、未定义手性、成键几何等任何检查或评分；`SanitizeMol` 失败直接抛异常，没有 reject/warn 分级。
- **影响**：产物质量不可控；无法在组合阶段剪枝坏结构；无法按分数排序/筛选；需求 2 全部缺失。
- **修复方向**：`src/molassembly/assess.py`（契约 §4）：硬性失败（sanitize/不连通/价态/元素/自由基/电荷/severe clash）→ reject；指标化 steric/planarity/synth → 评分；可选 MMFF 局部松弛（`docs/02_improvement_plan.md §3`）。

### P13【高】串行、重复 I/O、无组合枚举/并行（需求 3 缺失）

- **证据**：`upstream/main.py:272-273` 每次调用都 `load_mol` 重复读文件；`:406-438` 单线程处理单个分子对；无片段枚举、无任务分块、无进程池、无缓存；大量 `print` 调试输出（`:276-277, 283-284, 293-294, 302, 329-330, 341, 362, 384, 397-400`）。
- **影响**：组合空间随层数指数增长，原实现即使加循环也无法在合理时间内完成；重复读文件/重复 sanitize 是明显浪费；stdout 噪音不适合作为库调用。
- **修复方向**：`assembly.py`：core 种子、Phase L/Phase R 双侧逐层扩张、任务分块、进程池、parent 统一去重写库；worker 一次性初始化缓存（`docs/02_improvement_plan.md §4`）。

### P14【中】无 CLI、无配置，入口硬编码

- **证据**：`upstream/main.py:419-437` 写死输入文件名、`pairB=(4,5)`、输出前缀、键长；没有 `argparse`/配置文件；`import` 采用裸模块名（`:25`）依赖运行目录。旧 README 的「用法」只是 `uv run python main.py`（`旧 README:37`），没有任何参数。
- **影响**：换输入必须改源码；无法批量/脚本化；无法复现某次运行的参数；需求 1–4 的配置面（core/layers/片段集合/评估阈值/worker 数）无从表达。
- **修复方向**：`src/molassembly/cli.py` 子命令 + `AssemblyConfig` JSON（`config.py` 已实现配置对象）。

### P15【中低】工程与可维护性问题

- **证据**：无 type hints；`load_mol` 在两处重复实现且语义不同（`main.py:32-66` vs `getBackboneMergedPoint.py:15-30`）；裸 `Exception`（`main.py:62, 114`）；lambda 赋值（`main.py:123`）；`AllChem` 导入未使用（`main.py:21`）；`get_symm_sites` 未被主流程使用（`getBackboneMergedPoint.py:85-140`）；`get_symm_sites` docstring 称「按对称序排序」但实现按列表排序（`:136-140`）。
- **影响**：可读性/可测试性差，易引入 P02/P04 类文档漂移；新系统要求 `from __future__ import annotations` + 全量 type hints + 中文 docstring（`docs/INTERFACES.md §1`）。
- **修复方向**：单步拼接原语重写为带类型签名、返回值对象的纯函数；删除未使用代码。

### P16【低中】文件 I/O 与输入健壮性

- **证据**：`main.py:45-58` 扩展名大小写敏感、只支持 `.mol/.sdf/.pdb`；`.sdf` 只取第一条记录且不校验 `suppl[0]` 是否为 `None`（`:50-51`）；`.pdb` 依赖 RDKit 距离成键（小分子可能有误）；输出写到当前工作目录、同名覆盖；无原子数上限保护（V2000 上限 999）。
- **影响**：真实片段库（多为 SDF 多条记录/大小写混合/缺少 3D）导入时报错或静默取错分子；批量导入不可用。
- **修复方向**：片段库导入支持多记录 SDF、统一 3D 校验、原子数/元素范围校验，错误以明确异常返回。

### P17【中】化学范围假设过窄

- **证据**：位点仅 C/N（`getBackboneMergedPoint.py:74-80`）；新键元素组合不限但键级/键长固定（`main.py:234/363`）；无电荷/自由基/同位素/保护基处理；无对称性等价去重。
- **影响**：无法覆盖 O/S 偶联、复杂官能团片段；可能出现 N–N、O–O 等非目标组合；化学空间与「可合成性」目标脱节。
- **修复方向**：`SiteConfig.elements = ("C","N","O","S")`、`bond_type`/键长按元素对配置；评估层补齐 PAINS/Brenk/SA Score 等。

### P18【中低】无测试、无打包（上游原型目录）

- **证据**：`upstream/` 内无 `tests/`、无 `pyproject.toml`（仅 `uv.lock`），旧 README 的 `uv sync`（`旧 README:24`）在 `upstream/` 内无法直接运行；`getBackboneMergedPoint.py:149-150` 的 `ph.mol/c6.mol` 不存在，演示脚本必失败。
- **影响**：算法正确性无回归保障（P01 这类 bug 长期存在即为例证）；无法被新项目引用/安装。
- **修复方向**：新项目 `pyproject.toml` + `tests/`（已在根目录配置）；`upstream/` 仅作只读存档，不参与构建。

### P19【中】立体化学从未被显式处理

- **证据**：全流程没有 `Chem.AssignStereochemistry`、楔形键/手性标记处理、`FindMolChiralCenters`；`MolToMolFile` 只写 3D 坐标；`-I` 分支（P01）还会反转手性；成键位置若为前手性中心/双键几何，无任何立体选择性或后校验。
- **影响**：产物 SMILES/InChIKey 的立体层可能依赖 RDKit 默认感知；镜像 bug 之外，无「产物是否出现新的未定义手性中心」检查；去重可能把立体异构体误判为同一/不同分子。
- **修复方向**：统一 `sanitize` 后显式 `AssignStereochemistry(cleanIt=True, force=True)`；评估层统计 `n_undefined_stereo`；DB 身份用完整 InChIKey（含立体层）。

### P20【中】新键键长/键级与元素无关

- **证据**：`target_bond_length: float = 1.54`（`main.py:234`）、`:318`、`:437` 恒为 1.54 Å；`bond_type` 默认单键（`:233`），无元素对/键级对应的键长表或共价半径。
- **影响**：C–N/C–O/C–S 等新键用 1.54 Å 会偏长/偏短，引入初始张力；双键/三键用单键长度更不合理；增加后续松弛负担。
- **修复方向**：按元素对 + 键级查共价半径/标准键长；允许配置覆盖；评估层键长合理性指标兜底。

### 问题严重度汇总

| 严重度 | 编号 | 主题 |
|---|---|---|
| 高 | P01, P02, P03, P04, P10, P11, P12, P13 | 手性错误、索引语义、位点规则、文档债务、需求 1/2/3/4 全缺 |
| 中 | P05, P06, P08, P09, P14, P17, P19, P20 | 成键校验、数值鲁棒性、几何评估、索引映射、CLI、化学范围、立体化学、键长 |
| 低中 | P07, P15, P16, P18 | 死代码/注释、工程质量、I/O 健壮性、测试打包 |

---

## 6. 对改进设计的输入

| 需求 | 原型缺口（问题编号） | 改进方案落点 |
|---|---|---|
| 需求 1：轻量数据库增删改查 | P10（无身份/无去重/无持久化）、P04（无契约） | `docs/02_improvement_plan.md` §2：SQLite 表设计、WAL、InChIKey 部分唯一索引、批量事务、索引、CRUD/lineage/统计 |
| 需求 2：结构合理性/可合成性/位阻/平面性判断 | P08、P12、P19、P20、P05 | `docs/02_improvement_plan.md` §3：硬失败清单、四类指标、阈值、评分、可选 MMFF 松弛 |
| 需求 3：高效并行组合 | P13、P14、P03、P06 | `docs/02_improvement_plan.md` §4：core 种子、Phase L/R、任务分块、进程池、内存+DB 去重、剪枝、复杂度分析 |
| 需求 4：每个片段可追溯 | P11、P09、P01、P07 | `docs/02_improvement_plan.md` §5：`AtomSource`、RLE、装配树、junction、回放重建、SDF/CSV 导出 |
| 横切：几何原语修复 | P01、P02、P05、P06、P09、P20 | `src/molassembly/chem.py`（契约 §6）：真旋转 + 原子映射 + 确定性 |

---

## 附录 A · 只读核验记录

> 以下数字由对 `upstream/*.mol` 的只读 RDKit 脚本复核得到（不修改任何文件，不构成性能基准）；`A_B_merged_180.mol` 为**删除前**实测（该文件已按项目需求删除，当前 `upstream/` 只保留 `mol.mol`、`chain.mol`）。

| 核验项 | 结果 |
|---|---|
| `mol.mol` 原子/重原子/分子式 | 12 / 6 / `C6H6`（苯，显式 H） |
| `mol.mol` 位点扫描 | `c_sites` 6 个：`(0,[6]), (1,[7]), (2,[8]), (3,[9]), (4,[10]), (5,[11])`；`n_sites` 空 |
| `chain.mol` 原子/重原子/分子式 | 26 / 10 / `C7H16O3`（链状醚，3 个醚氧） |
| `chain.mol` 位点扫描 | `c_sites` 5 个：`(0,[1,2]), (8,[9,10]), (11,[12,13]), (15,[16,17]), (18,[19,20])`；`n_sites` 空；**原子 4（端基 CH3）不在列** |
| 位点向量夹角 | `angle(vecA, vecB) = 77.87°`（不触发 P01 特殊分支） |
| `A_B_merged_180.mol`（已删除，删除前实测） | 36 原子 / 36 键 / `C13H20O3`；新键 0–15，键长 **1.540 Å** |
| 连接处键角 | 苯环 C：`C1-C0-C15 = 120.00°`，`C5-C0-C15 = 120.00°`；原 CH3 碳：`109.45°–109.59°` |
| 最紧非键接触 | H–H 1.904 Å（`d/(r_i+r_j)=0.793`，拓扑距离 5）→ 按新系统阈值属 `STERIC_CLASH` 级 |
| 缺失文件核验 | `upstream/merge_molecules.py`、`upstream/ph.mol`、`upstream/c6.mol`、`upstream/README.md`、`upstream/pyproject.toml` 均不存在 |

## 附录 B · 关键行号速查

| 主题 | 位置 |
|---|---|
| 模块 docstring 声称 `.xyz` | `upstream/main.py:7`、`:257` |
| `load_mol`（主程序版） | `upstream/main.py:32-66` |
| `get_H_nonH`（1-based 错误声明） | `upstream/main.py:70-127`；`:71-86` |
| `normalize_vector` 零向量静默 | `upstream/main.py:131-136` |
| Rodrigues 一般分支 | `upstream/main.py:170-186` |
| **`-I` 镜像分支（P01）** | `upstream/main.py:167-168` |
| 刚性变换 | `upstream/main.py:188-224`；调用 `:310-322` |
| 合并/成键/删 H | `upstream/main.py:348-384` |
| 索引偏移假设 | `upstream/main.py:354-358` |
| 删 H 恒真分支（P09） | `upstream/main.py:369-378` |
| 固定 1.54 Å 键长 | `upstream/main.py:234`、`:318`、`:437` |
| 入口硬编码 | `upstream/main.py:419-437` |
| 位点规则 C/N | `upstream/getBackboneMergedPoint.py:74-80` |
| 对称性分组 | `upstream/getBackboneMergedPoint.py:85-140` |
| 位点 demo 引用不存在文件 | `upstream/getBackboneMergedPoint.py:149-150` |
| 旧 README 引用 `merge_molecules.py` | 根 `旧 README:75-93`、`:126` |
| 旧 README 索引/输出/版本矛盾 | 根 `旧 README:17`、`:41`、`:43`；`main.py:229-230`、`main.py:7/257` |

---

**下一篇**：[`02_improvement_plan.md`](./02_improvement_plan.md) —— 针对需求 1–4 的改进方案（数据库、评估、并行组合、片段溯源）。
