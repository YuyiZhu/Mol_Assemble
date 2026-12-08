# 05 · 分子唯一标识方案：InChIKey 之外还能用什么

> **文档定位**：回答"除 InChIKey 外，还能用什么来确定唯一分子"，并说明本项目最终采用的多标识/多语义去重策略与代码落点（`src/molassembly/identity.py`、`db.py`、`assembly.py`）。
> **实测环境**：RDKit 2025.09.6、Python 3.13、InChI 1.07（RDKit 内置）；本文表格中的"实测"均来自本项目脚本对真实分子的运行结果。

---

## 1. 结论先行

1. **没有单一"万能唯一分子标识"**。"同一个分子"的判定取决于业务语义：是否区分立体化学、同位素、互变异构、质子化/电荷、构象、盐/多组分。
2. 对**结构与立体化学的精确身份**，推荐组合使用：**完整 InChI 文本（ground truth）+ 标准 InChIKey（索引/交换）+ canonical isomeric SMILES（工具互操作）**。
3. InChIKey 适合做**数据库唯一索引**（27 字符、定长、跨平台），但它是**哈希**：不可逆、理论存在碰撞；严格场景应同时保存完整 InChI 并做二次核验；**不要只用 14 位连接性前缀**。
4. 若业务需要"互变异构视为同一分子"或"只按连接性判同"，需要显式做**规范化/去立体/去同位素/互变异构枚举**后再生成键——RDKit 的 `MolHash`、`TautomerEnumerator`、`Uncharger` 等工具可以做。
5. 本项目已落地：默认 InChIKey 去重 + 完整 InChI 可扩展 + **SMILES 兜底**（InChI 失败时）+ 新增 `identity` 模块/CLI（7 种语义模式 + MolHash 家族 + 双分子对比）。

---

## 2. "唯一分子"的等价关系维度

| 维度 | 问题 | 常见处理 |
|---|---|---|
| 连接性（constitution） | 原子/键的连接方式是否相同 | 图同构 / canonical SMILES / InChI 第一层 |
| 键级/芳香性 | 同一骨架不同 Kekulé/共振式 | 芳香化规范化（InChI 自带） |
| 立体化学 | 对映体/非对映体/未指定手性 | 完整 InChIKey/SMILES 区分；或去立体后判同 |
| 同位素 | ¹³C 标记 vs 未标记 | InChI 同位素层区分；或去同位素后判同 |
| 互变异构 | 酮式/烯醇式、质子迁移 | 标准 InChI 只归一化部分；需 TautomerEnumerator |
| 质子化/电荷 | 中性 vs 盐/两性离子 | 标况 InChI 有质子化层；可 Uncharger 归一 |
| 构象/3D | 同一结构不同构象 | 身份计算应"去 3D 化"（本项目已修复） |
| 组分 | 单分子 vs 盐/共晶/混合物 | 多组分需分别标识 |
| 来源/批次 | 同一结构不同合成路线 | 结构相同即同一分子，来源属于溯源信息 |

> 关键洞察：**构象不应影响分子身份**。InChI 会从 3D 坐标推断未显式指定的手性中心，因此若直接用带 3D 构象的分子计算身份，同一结构可能因构象不同得到不同 InChIKey。本项目已在 `chem.mol_properties` / `identity` 中统一"剔除 3D 构象后再计算身份"（只保留 2D 图 + 显式手性标签）。

---

## 3. 候选标识方案总览

| # | 方案 | 生成方式 | 定长/可读 | 可逆 | 立体敏感 | 互变异构敏感 | 适用场景 |
|---|---|---|---|---|---|---|---|
| 1 | **InChIKey** | 标准 InChI 的 27 字符哈希 | 定长 27 / 不可读 | 否 | 是（第二段） | 部分（依赖标准 InChI） | 数据库唯一索引、跨平台交换 |
| 2 | **完整 InChI 文本** | `InChI=1S/...` | 变长 / 半可读 | 是（可反解析） | 是 | 部分 | 精确身份 ground truth、归档 |
| 3 | **非标准 InChI（ /FixedH ）** | 固定互变异构/质子位置的 InChI | 变长 | 是 | 是 | 是（固定） | 需要保留特定互变异构体 |
| 4 | **canonical isomeric SMILES** | RDKit/OpenBabel 等规范化 | 变长 / 可读 | 是 | 是 | 是（保留输入态） | 人读、工具互操作、辅助键 |
| 5 | **canonical non-isomeric SMILES** | 去立体规范化 | 变长 | 是 | 否 | 是 | 立体不敏感判同 |
| 6 | **RDKit MolHash 家族** | `rdMolHash.MolHash(mol, func)` | 变长 canonical 串 | 否 | 依 func | 依 func | 按骨架/拓扑/官能团/电荷等语义分组 |
| 7 | **图规范化/图同构** | nauty/bliss/WL 规范化标签 | 图标签 | — | 可选 | 可选 | 严格图判等、专利/结构检索 |
| 8 | **分子指纹（ECFP/MACCS）** | 哈希指纹 | 定长 bit | 否 | 部分 | 否 | 相似性搜索，**不用于唯一性** |
| 9 | **分子式 / 精确质量 / 描述符** | 计算 | 短 | 否 | 否 | 否 | 预筛选/分组，**不唯一** |
| 10 | **外部注册号** | 外部数据库映射 | 短 | 否 | 由数据源决定 | 由数据源决定 | 法规/采购/公开库关联（需映射表） |

### 3.1 InChI / InChIKey

- **标准 InChI** 是 IUPAC 规范化的文本标识，含分子式、连接表、H 层、电荷/质子化层、立体层、同位素层；RDKit 可直接反解析（`Chem.MolFromInchi`）。
- **InChIKey** 是标准 InChI 的 27 字符哈希：前 14 位为连接性骨架，后 10 位编码立体/同位素等，末位为版本/质子化标志；**适合建唯一索引**，但不可逆、且是哈希（碰撞概率极低但非零）。
- 非标准 InChI 可用 `/FixedH` 选项生成（固定 tautomer/proton 位置），其 InChIKey 最后一组字符与标准版不同；RDKit 可用 `rd_inchi.InchiToInchiKey()` 由任意 InChI 字符串生成 key。

### 3.2 Canonical SMILES

- 优点：人可读、几乎所有化学工具支持、生成快。
- 缺点：**"canonical" 仅在同一软件/版本内成立**；芳香性、环感知、芳香化模型、互变异构表示不同，跨工具/跨版本可能得到不同字符串；也不能表示"未指定手性"的多种可能。
- 适用：展示、互操作、辅助键（需记录生成工具与版本），不作为跨系统唯一键。

### 3.3 RDKit MolHash 家族（按语义分组）

`rdkit.Chem.rdMolHash.HashFunction` 提供多种规范化/哈希函数（RDKit 官方文档）：

| MolHash 种类 | 含义/用途 |
|---|---|
| `CanonicalSmiles` | RDKit canonical SMILES（与 SMILES 键一致） |
| `AnonymousGraph` | 元素与键级无关的拓扑骨架（原子用 \* 标记） |
| `ElementGraph` | 保留元素、忽略键级/氢的拓扑图 |
| `MurckoScaffold` / `ExtendedMurcko` | Bemis–Murcko 骨架/扩展骨架，用于骨架级去重 |
| `HetAtomTautomer` / `HetAtomTautomerv2` | 杂原子/互变异构规范化串（注册用，注意它不等于"所有互变异构体合并"） |
| `HetAtomProtomer` / `HetAtomProtomerv2` | 质子化/互变异构不变的 protomer 串 |
| `Mesomer` / `RedoxPair` / `Regioisomer` | 介观异构/氧化还原对/区域异构的规范化（专利与注册常用） |
| `NetCharge` / `AtomBondCounts` / `DegreeVector` | 电荷/原子键计数/度向量（描述符、粗筛） |
| `SmallWorldIndexBR` / `SmallWorldIndexBRL` / `ArthorSubstructureOrder` | 化合物集合索引/子结构排序（集合管理） |

> 注意：MolHash 是"按语义做规范化后输出字符串/哈希"，不同种类回答的是不同问题；它不能替代完整 InChI 作为严格 ground truth。

### 3.4 图同构 / 规范化图哈希

- 严格判断两个分子图是否同构可用 nauty/bliss 等规范化算法；RDKit 内部用 Morgan/CanonicalRank 做原子规范编号，`CanonicalSmiles` 本质是图规范化的结果。
- Weisfeiler–Lehman（WL）哈希可做快速近似判等/预筛，但存在哈希碰撞，不能单独作为唯一键。
- 适用：专利/结构检索、超大规模预筛；成本高。

### 3.5 指纹与描述符

- ECFP/Morgan、MACCS、RDKit 指纹是**相似性**工具，设计上允许不同分子共享指纹，**不能用于唯一性判定**。
- 分子式/精确质量/TPSA 等只适合预筛选与分组。

### 3.6 外部注册号

- PubChem CID、CAS RN、ChEMBL ID、ChemSpider ID 等由外部维护：无法从结构直接推导，必须建立映射表；受数据源收录、盐型、立体化学、更新策略影响。适用于法规/采购/公开数据关联，不适合作为本项目内部主键。

---

## 4. 实测对比（RDKit 2025.09.6）

对同一组"语义对照分子"，用标准 InChI/InChIKey、SMILES、以及在 `identity.py` 中的语义键做实测：

| 对照 | 标准 InChIKey | 完整 InChI | canonical SMILES | connectivity（去立体/同位素） | tautomer（互变异构归一） | MolHash CanonicalSmiles |
|---|---|---|---|---|---|---|
| 联苯两种写法/原子顺序 | 相同 | 相同 | 相同 | 相同 | 相同 | 相同 |
| L-丙氨酸 vs D-丙氨酸 | **不同** | **不同** | **不同** | 相同 | 相同 | **不同** |
| 丙氨酸（未指定手性） vs L | 不同 | 不同 | 不同 | 相同 | 相同 | 不同 |
| 乙酰丙酮 酮式 vs 烯醇式 | **不同** | **不同** | **不同** | 不同（键级不同） | **相同** | 不同 |
| ¹³C-苯 vs 苯 | **不同** | 不同 | 不同 | **相同** | 相同 | 不同 |
| 乙酸 vs 乙酸根 | 不同 | 不同（p 层） | 不同 | 不同 | 不同 | 不同 |
| 同一分子不同 3D 构象 | **应相同**（本项目已修复：身份计算剔除 3D 构象） | 同左 | 同左 | 同左 | 同左 | 同左 |

**由此可得的结论**：
- InChIKey 对**立体/同位素**敏感、对**构象不敏感**（在正确"去 3D"口径下），是默认唯一键的合理选择；
- **互变异构体通常不会被标准 InChI 合并**（上例酮/烯醇 key 不同）；要合并必须显式用 `TautomerEnumerator` 归一（上表 tautomer 列相同）；
- 连接性判同需要**去立体+去同位素**，且仍保留键级，因此"酮式 vs 烯醇式"在连接性模式下仍不同——只有互变异构归一才能合并；
- 同一分子的不同 SMILES 写法/原子顺序在 RDKit canonical SMILES 下稳定（同一版本内）。

---

## 5. 选型建议（按场景）

| 场景 | 推荐键 | 说明 |
|---|---|---|
| 本项目最终产物去重（跨 run） | **完整 InChIKey**（当前默认） | 定长索引快；配合完整 InChI 存档可做碰撞核验 |
| 归档/审计/法规 | 完整 InChI + InChIKey | InChI 可反解析，是最接近"标准身份"的 ground truth |
| 人读/工具互操作/导出 | canonical isomeric SMILES（记录 RDKit 版本） | 辅助键，不作为跨工具唯一键 |
| 互变异构不敏感的注册/去重 | TautomerEnumerator 归一 + canonical SMILES（`tautomer` 模式） | 实测可合并酮/烯醇 |
| 只按连接性判同（忽略立体/同位素） | `connectivity` 模式（去立体+去同位素） | 适合"骨架级"统计，不用于精确结构唯一性 |
| 骨架级/专利族分析 | `MurckoScaffold` / `ExtendedMurcko` | 不是分子唯一键 |
| 相似性筛选 | ECFP/Morgan 指纹 | 只做相似性，不做唯一性 |
| 与公开数据关联 | 外部 ID 映射表（PubChem CID/CAS/ChEMBL） | 需外部数据与更新策略 |
| InChI 计算失败的结构 | canonical SMILES（本项目已做兜底） | 见 §6.3 |

**推荐的多键存储策略**（面向未来扩展）：
1. `inchi_key`：唯一索引（主去重键）；
2. `inchi`（完整文本）：ground truth/审计，可选唯一或与 key 联合核验；
3. `canonical_smiles`：展示/互操作/兜底；
4. 业务语义键（可选列或单独表）：`tautomer_key`、`connectivity_key`、`stereo_insensitive_key`；
5. `formula`/`exact_mass`：预筛与统计；
6. 外部 ID 映射表；
7. **版本治理**：固定 InChI 版本（1S 标志）与 RDKit 版本；如果跨版本迁移，重算并记录版本。

---

## 6. 本项目落地

### 6.1 数据库现状

- `products.inchi_key`：`kind='product'` 上的**部分唯一索引**，跨 run 去重；
- `products.smiles`：canonical isomeric SMILES，新增普通索引用于兜底查询；
- 中间态（`kind='arm'`）不参与全局 InChIKey 唯一约束，运行内用 `(InChIKey, 开放位点签名)` 去重（原因：同一中间分子不同剩余位点代表不同延伸分支）。

### 6.2 `identity.py` / `identify` 命令

```bash
# 查看一个分子的多套标识
python3 -m molassembly.cli identify --smiles "c1ccc(-c2ccncc2)cc1"

# 只输出某一种语义的去重键（脚本友好）
python3 -m molassembly.cli identify --smiles "C[C@H](N)C(=O)O" --mode inchi_key

# 对比两个分子在 7 种语义下是否"同一分子"
python3 -m molassembly.cli identify --smiles "C[C@H](N)C(=O)O" \
    --compare-smiles "CC(N)C(=O)O"
```

`identity.py` 提供：`canonical_smiles / inchi_string / inchi_key / inchi_key_from_string / molhash / strip_stereo / strip_isotopes / canonical_tautomer / dedupe_key / identity_keys / same_molecule / describe`，以及 `DEDUPE_MODES`（7 种语义模式）。身份计算统一**剔除 3D 构象**，只由 2D 图 + 显式立体标签决定。

### 6.3 InChI 失败的兜底

极少数结构（特殊价态、金属配合物等）无法生成 InChIKey：本项目在运行内用 canonical SMILES 去重，跨 run 用 `db.existing_smiles()` 做兜底查重；DB 中空 InChIKey 存 NULL（不参与唯一索引）。若此类结构在你的项目中占比高，建议再加一列 `identity_key`（= inchi_key 或 `smiles:` 前缀哈希）做统一唯一索引。

---

## 7. 限制与后续优化

1. **互变异构**：默认 InChIKey 不合并酮/烯醇等互变异构体；如需合并请在入库前用 `TautomerEnumerator.Canonicalize()`（本项目 `tautomer` 模式已提供）。
2. **构象**：InChIKey 不区分构象，同一分子的构象库需要额外键（如 `inchi_key + 能量/构象编号`）。
3. **未指定手性**：图表示未指定手性的产物在 InChIKey 中也是"未指定"；若要枚举立体异构体，需要在拼接/生成阶段显式指定并生成多个立体异构体。
4. **盐/多组分/混合物**：InChI 会给出多组分 InChI；本项目面向单分子产物，片段导入时建议清洗盐/溶剂。
5. **多合成路线**：同一最终分子的多条拼接路线在当前唯一索引下只保留首条；如需保留全部路线，建议新增 `product_routes` 表（去重键仍为 InChIKey，路线单独累积）。
6. **跨版本一致性**：RDKit/InChI 版本升级可能改变规范化结果；如要长期归档，请同时存完整 InChI 文本与版本号。

---

## 8. 参考

- RDKit `rdMolHash` 模块与 `HashFunction` 枚举：<https://rdkit.org/new_docs/source/rdkit.Chem.rdMolHash.html>
- InChI Trust 官方 InChI 用户指南（含 InChIKey 结构说明）：<https://www.inchi-trust.org/download/104/InChI_UserGuide.pdf>
- RDKit Cookbook（标准化/互变异构/Uncharger 示例）：<https://github.com/rdkit/rdkit/blob/master/Docs/Book/Cookbook.rst>
- RDKit `rdMolStandardize`（TautomerEnumerator / Uncharger 等）：<https://www.rdkit.org/docs/source/rdkit.Chem.MolStandardize.rdMolStandardize.html>
- PubChem 化合物数据文档（InChI/InChIKey 使用）：<https://pubchem.ncbi.nlm.nih.gov/docs/compounds>
