# molassembly 内部接口契约（Lead 维护，teammate 只读）

> 本文件定义模块边界、数据结构、函数签名与工程约定。所有 teammate 必须严格按本契约实现，
> **不得修改 `src/molassembly/models.py`、`src/molassembly/config.py`、本文件**；确需变更请消息通知 Lead。
> 文件所有权（写作用域）见各自任务卡片，禁止修改他人负责的文件。

## 0. 项目背景（一句话）

把上游 `upstream/main.py`（Tiny-Cube/Molecule_Splicing_3D，MIT，源码不随本项目分发）的「两分子按 X–H 位点 3D 拼接」原型，升级为
**core 逐层双侧扩张的分子组合系统**：`[frag-[frag-[frag-[core]_0-frag]_1-frag]_2-frag]_n`，
配套 SQLite 数据库（CRUD + 去重）、结构合理性评估（合理性/可合成性/位阻/平面性）、
并行组合引擎、片段级可追溯性。

## 1. 工程约定

- Python 3.11+，只允许依赖：标准库 + `rdkit` + `numpy`（+ 测试用 `pytest`）。
  **system python3 已安装 rdkit 2025.09.6 / numpy / pytest，不创建 venv，测试命令：**
  `cd molecule_assemble && python3 -m pytest tests/ -q`
- 代码风格：`from __future__ import annotations`，全量 type hints，模块 docstring 中文 + 关键注释中文。
  库模块**禁止 print**（CLI 除外），需要日志用 `logging`。
- 函数必须**确定性**：同输入同输出；不要用全局可变状态（进程池 worker 允许一次性初始化缓存）。
- 禁止网络访问、禁止读取 `/home/dav` 之外的路径；上游原型源码不随本项目分发（不修改 `upstream/` 快照）。
- 不要运行 `git` 命令（Lead 统一提交）。
- 数值必须是 JSON 可序列化（numpy 标量需转 `float`/`int`）。
- 测试必须可离线、快速（单文件 < 30 s），用 `tmp_path`、不写项目目录外文件。

## 2. 数据结构（`src/molassembly/models.py` 已实现，直接 import 使用）

```python
Status(str, Enum): PASS="pass" WARN="warn" REJECT="reject" INTERMEDIATE="intermediate" CORE="core"
Kind(str, Enum):   CORE="core" ARM="arm" PRODUCT="product"

SiteRef(frozen): atom_idx:int, h_idx:int              # 分子内 0-based 索引；h_idx 是显式 H 原子
OpenSite:        atom_idx:int, h_idx:int, side:str    # side ∈ {"L","R"}，仅在内存状态中使用
SiteSpec:        atom_idx, h_idx, element, heavy_degree, aromatic, symmetry_rank
FragmentSpec:    fragment_id:str, name, molblock:str(3D,显式H), smiles:str, inchi_key:str,
                 formula, n_atoms:int, n_heavy_atoms:int,
                 sites:list[SiteSpec], source:str, created_at, updated_at, props:dict
AtomSource:      fragment_id:str, frag_atom_idx:int   # 产物中每个原子来自哪个片段/片段的哪个原子
JunctionInfo:    parent_atom:int, fragment_atom:int, parent_site_atom, parent_site_h,
                 fragment_site_atom, fragment_site_h, bond_type:int, bond_length:float,
                 parent_angle:float, fragment_angle:float   # 角度单位 degree
AssessmentResult:
                 status:str, valid:bool, hard_failures:list[str], flags:list[str],
                 scores:dict[str,float],        # 必须含 validity/steric/planarity/synth/total，均 [0,1]
                 metrics:dict[str,float], details:dict, relaxed_molblock:str|None
ProductRecord:   product_id, run_id, kind, layer, parent_id, fragment_id, seed_fragment_ids,
                 depth_l, depth_r, smiles, inchi_key, molblock, formula, n_atoms, n_heavy_atoms,
                 exact_mass, mw, bond_type, site_parent_atom, site_parent_h,
                 site_fragment_atom, site_fragment_h, side, atom_sources, open_sites,
                 seed_json, assessment, status, created_at, updated_at
InsertStats:     inserted:int, duplicates:int
```

辅助函数（models.py 已实现）：
`utcnow_str()`, `AssessmentResult.to_dict()/from_dict()`, `ProductRecord.to_row()/from_row()`（DB 专用，见 db.py 约定），
`atom_sources_to_json()/from_json()`（RLE 压缩），`open_sites_to_json()/from_json()`。

## 3. 关键语义

1. **molblock**：V2000，含显式 H 与 3D 坐标（`Chem.MolToMolBlock`，`kekulize=True`）。
2. **分子身份**：以完整 `InChIKey`（27 字符）为唯一键；SMILES 用 `Chem.MolToSmiles(mol)`（isomeric）。
3. **原子索引**：所有接口里都是"所属分子内 0-based 原子索引"。
4. **layer**：核心层 = 0。组合层数 `layers=n` 表示**每个臂**再延伸 n 个片段（即总片段数 = core 片段数 + 2n）。
   `depth_l/depth_r` 分别记录左右臂已延伸片段数；最终产物 `kind=product, layer=n, depth_l=depth_r=n`。
   中间态 `kind=arm`，`layer=max(depth_l,depth_r)`（Phase L 时 depth_r=0）。
5. **side**：链两端标签 `"L"/"R"`，由核心开放位点顺序决定；只用于可追溯展示，不参与化学判断。
6. **开放位点**：`OpenSite` 描述当前可继续成键的 X–H 位点；端基片段封端后可无开放位点。
7. **去重**：任何节点生成后先查本次运行内存集合，再（最终产物）查 DB `inchi_key` 唯一索引。

## 4. `src/molassembly/assess.py`（owner: assess-engineer）

```python
def assess_molecule(mol: Chem.Mol, config: AssessConfig | None = None, *,
                    junction_atoms: Sequence[int] = (),
                    molblock: str | None = None,
                    context: dict | None = None) -> AssessmentResult: ...
def assess_molblock(molblock: str, config: AssessConfig | None = None, *,
                    junction_atoms: Sequence[int] = (),
                    context: dict | None = None) -> AssessmentResult: ...
```

- `mol` 已 sanitize、含 3D conformer（可能含显式 H）。函数**不得原地修改** `mol`。
- `junction_atoms`：本次新成键两个原子在 `mol` 内的索引；用于成键几何指标、局部松弛、连接处二面角。
- `context`：可选 `{"layer": int, "n_fragments": int, "bond_type": int}`，用于可合成性评分（步数/复杂度），缺失时按默认。
- `AssessmentResult` 要求：
  - `scores` 必须包含且仅保证含 `validity`, `steric`, `planarity`, `synth`, `total`，全部 `[0,1]`，`total` 为加权平均（权重来自 `config.weights`，归一化）。
  - `status`：硬性失败 → `"reject"`；否则 `total >= config.pass_score` 且无 major flag → `"pass"`；否则 `"warn"`。
  - `hard_failures`/`flags`：使用**稳定的大写枚举字符串**，如 `DISCONNECTED`, `SANITIZE_FAILED`, `FORBIDDEN_ELEMENT`,
    `RADICAL`, `CHARGE`, `SEVERE_CLASH`, `STERIC_CLASH`, `NONPLANAR_AROMATIC`, `JUNCTION_TWIST`,
    `JUNCTION_ANGLE`, `HIGH_SA`, `SMALL_RING`, `UNDEFINED_STEREO`, `PAINS`, `BRENK`, `MULTIPLE_FRAGMENTS`。
  - `metrics`：至少包含 `n_atoms`, `n_heavy_atoms`, `mw`, `min_contact_ratio`, `n_clashes`, `n_severe_clashes`,
    `ring_max_rmsd`, `ring_max_dev`, `plane_rmsd`, `plane_fraction`, `junction_dihedral`, `sascore`,
    `n_pains`, `n_brenk`, `n_undefined_stereo`, `n_small_rings`, `n_aromatic_rings`, `rotatable_bonds`, `fsp3`。
    若 `config.relax=True` 且有 `junction_atoms`：还应有 `clashes_before`, `clashes_after`, `relax_energy_before`,
    `relax_energy_after`, 并在 `relaxed_molblock` 返回松弛后的 molblock（`Chem.MolToMolBlock`）。
  - 输入非法（`mol is None`、无 conformer、sanitize 抛错）时返回 `status="reject"`、`valid=False` 的完整结果，不抛异常。
- 性能目标：常规有机小分子（<120 原子）评估 < 30 ms（不含 relax），relax 开启 < 150 ms；纯函数、worker 安全。
- 硬性失败判定至少覆盖：无法 sanitize / 不连通 / 非法价态（`Chem.DetectChemistryProblems`）/ 禁用元素 /
  非允许自由基或形式电荷 / `n_severe_clashes > config.max_severe_clashes`。
- 位阻：重原子非键接触比 `d/(r_i+r_j)`（vdW 半径见下），排除拓扑距离 ≤ 2 的原子对；1–4 对（拓扑距离 3）用
  更宽松阈值（建议 ×0.95）。`vdw` 建议：H 1.20, C 1.70, N 1.55, O 1.52, S 1.80, F 1.47, Cl 1.75, Br 1.85, I 1.98, P 1.80, B 1.92, Si 2.10
  （缺失元素回退 1.80）。`config.include_h_contacts=False` 时只看重原子。
- 平面性：芳香环/共轭环系最好拟合平面 RMSD 与最大偏差（report，不轻易 reject）；若新键连接的两个原子都是芳环原子，
  计算两芳环平面二面角 `junction_dihedral`（0–90°），> `config.junction_dihedral_max` 记 `JUNCTION_TWIST` flag；
  整分子平面性只作为 metric（`plane_rmsd`, `plane_fraction`），不用于 reject。
- 可合成性：`SA_Score`（`rdkit.Chem.RDConfig.RDContribDir/SA_Score/sascorer.py`，`sys.path` 注入；失败则跳过此项），
  PAINS/Brenk 用 `rdkit.Chem.FilterCatalog`（`FilterCatalogs.PAINS`, `FilterCatalogs.BRENK`），小环计数、未定义手性中心、
  新键类型可靠性（C–C/C–N/C–O 单键最佳）、层数/片段数带来的步骤复杂度。
- relax 实现：`AllChem.MMFFGetMoleculeForceField`（无参数退 UFF）；固定距 junction 原子 > `config.relax_radius` 的原子
  （`ff.AddFixedPoint`），`ff.Minimize(maxIts=config.relax_max_iters)`，能量前后记录；失败则 `relaxed_molblock=None`。
- 测试覆盖（`tests/test_assess.py`）：苯/联苯 → 合理 pass；构造严重原子重叠/五价碳 → reject；
  非平面环（如环己烷椅式）不因"非平面"误杀；芳香环共平面得高分；PAINS 分子出 flag；确定性；JSON 可序列化。

## 5. `src/molassembly/db.py`（owner: db-engineer）

```python
class Database:
    def __init__(self, path: str | Path, *, create: bool = True) -> None
    def close(self) -> None
    def __enter__/__exit__                 # with Database(...) as db:
    @contextmanager
    def transaction(self)                  # 批量写事务（INSERT 性能关键）

    # fragments
    def upsert_fragment(self, frag: FragmentSpec) -> str
    def get_fragment(self, fragment_id: str) -> FragmentSpec | None
    def list_fragments(self, *, limit: int|None=None, offset: int=0) -> list[FragmentSpec]
    def update_fragment(self, fragment_id: str, **fields) -> bool
    def delete_fragment(self, fragment_id: str) -> bool
    def count_fragments(self) -> int

    # runs
    def create_run(self, run_id: str, config: dict, *, started_at: str|None=None) -> None
    def finish_run(self, run_id: str, *, status: str, stats: dict) -> None
    def get_run(self, run_id: str) -> dict | None
    def list_runs(self, *, limit: int = 50) -> list[dict]

    # products (核心 CRUD)
    def insert_product(self, rec: ProductRecord) -> int | None      # 重复 inchi_key 返回 None
    def insert_products(self, recs: list[ProductRecord]) -> InsertStats  # 单事务批量
    def get_product(self, product_id: int) -> ProductRecord | None
    def get_product_by_inchi_key(self, inchi_key: str) -> ProductRecord | None
    def product_exists(self, inchi_key: str) -> bool
    def existing_inchi_keys(self, keys: Iterable[str]) -> set[str]  # 分块 IN 查询
    def load_inchi_keys(self, *, kind: str|None = None) -> set[str]
    def list_products(self, *, run_id=None, kind=None, layer=None, min_layer=None, max_layer=None,
                      status=None, min_score=None, max_score=None, formula=None, parent_id=None,
                      fragment_id=None, inchi_key=None, limit=100, offset=0,
                      order_by="product_id", descending=False) -> list[ProductRecord]
    def iter_products(self, *, batch_size: int = 1000, **filters) -> Iterator[ProductRecord]
    def update_product(self, product_id: int, **fields) -> bool     # 白名单字段
    def delete_product(self, product_id: int, *, cascade: bool = True) -> int  # 返回删除节点数
    def count_products(self, **filters) -> int
    def get_children(self, product_id: int, *, kind: str|None=None) -> list[ProductRecord]
    def get_ancestors(self, product_id: int) -> list[ProductRecord]  # root-first, 不含自身
    def get_descendants(self, product_id: int) -> list[ProductRecord]
    def stats(self) -> dict          # 总数/分kind/分status/分layer/最高分等，键见测试
    def vacuum(self) -> None
```

SQLite 要求：
- `PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL; PRAGMA foreign_keys=ON; PRAGMA busy_timeout=30000`
- 表：`schema_version`（或 `PRAGMA user_version`）、`runs`, `fragments`, `products`；
  去重语义：**只有 `kind='product'` 的最终产物做全局 InChIKey 唯一去重**，用部分唯一索引
  `CREATE UNIQUE INDEX ux_products_final_inchi ON products(inchi_key) WHERE kind='product';`
  （core/arm 中间态允许跨 run 重复，供装配树回放）。常用查询列建索引：`kind`, `layer`, `status`, `parent_id`,
  `fragment_id`, `score_total`, `formula`。
- `products` 列至少：`product_id INTEGER PRIMARY KEY AUTOINCREMENT, run_id, kind, layer, depth_l, depth_r, parent_id,
  fragment_id, seed_fragment_ids_json, smiles, inchi_key UNIQUE, molblock, formula, n_atoms, n_heavy_atoms,
  exact_mass, mw, bond_type, site_parent_atom, site_parent_h, site_fragment_atom, site_fragment_h, side,
  atom_sources_json, open_sites_json, seed_json, status, score_total REAL, assessment_json, created_at, updated_at`
- `AtomSource` RLE JSON、`open_sites_json`、`seed_fragment_ids_json`、`assessment_json`（`AssessmentResult.to_dict()`）、
  `scores` 同步冗余到 `score_total` 以便索引排序；读写用 `models.py` 的序列化辅助函数。
  ***若 models.py 里辅助函数签名略有出入，以 models.py 实际代码为准并在消息中告知 Lead。***
- 批量插入 1000 条 < 0.3 s（WAL + 单事务）；重复键计数正确；删除父节点 `cascade=True` 时递归删除所有后代（用递归 CTE 或 Python 遍历均可）。
- 测试（`tests/test_db.py`）：建库/重开持久化、fragments CRUD、runs、products 批量插入+重复、过滤/排序/分页、lineage 父子/祖先/后代、级联删除、stats、WAL 生效、1000 条插入计时断言宽松（< 2 s）。

## 6. 其余模块（Lead 负责，teammate 可读不可写）

- `src/molassembly/chem.py`：`load_mol`, `load_molblock`, `find_coupling_sites`, `splice_molecules`（返回 `SpliceResult`）。
- `src/molassembly/fragments.py`：`FragmentLibrary`（目录/SMILES 构建、site 检测、对称性去重）。
- `src/molassembly/provenance.py`：原子来源 RLE、种子构建、装配树、回放重建 `replay_product`、SDF/CSV 导出。
- `src/molassembly/assembly.py`：Phase L/Phase R 逐层扩张、并行 worker、去重、评估、批量入库。
- `src/molassembly/cli.py`：`python3 -m molassembly.cli <init-db|fragments|assemble|products|trace|export|stats|assess|dedupe|demo>`。

## 7. 协作方式

1. 先读本文件 + `src/molassembly/models.py` + `src/molassembly/config.py`，再动手。
2. 只写自己任务卡里的文件；完成后 `python3 -m pytest tests/<自己的测试> -q` 全绿。
3. 用 `send_message` 给 `lead` 发一条**自包含**完成汇报：实现了什么、测试命令与结果、已知限制/风险、需要 Lead 注意的接口假设。
4. 若被阻塞 >15 分钟，立刻消息 Lead，不要空转。

## 8. 集成后最终裁定（v0.2.0，Lead 维护）

以下为契约实现过程中经集成测试确认/修改的最终语义（与上文冲突处以本节为准）：

1. **运行内去重键**：中间态 = `(InChIKey, 开放位点签名)`；最终产物 seal 后 `open_sites=[]` → 等价纯 InChIKey。
   原因：同一中间态分子可能从片段不同剩余位点继续延伸（如苯环邻/间/对位），纯 InChIKey 会丢分支。
2. **`growth_site_strategy="farthest"`** = **拓扑距离（BFS 键数）最远 + 对称序/原子索引确定性打破**，
   不再使用 3D 距离。原因：3D 距离在环上近似并列时会受构象/浮点误差影响，导致结果依赖片段构象、不可复现。
3. **`store_intermediates` 必须为 True**（`layers>0` 时）：装配树 `parent_id` 与回放依赖真实中间态节点；
   置 False 会抛清晰 ValueError。`layers=0` 无中间态，不受限。
4. **`assess_intermediates=True`** 时 **core 种子与 arm 节点**也评估并入库：arm 的 status 为 pass/warn/reject（reject 也入库，
   `store_rejected` 只作用于最终产物）；core 保留 `status=core`，评估结果写入 `assessment`/`score_total`。CLI 对应 `assembly run --assess-intermediates`。
5. **配置字段最终集合**：
   - `AssemblyConfig`: `core, layers, fragment_ids, min_inner_sites, allow_terminal_monotopic,
     growth_site_strategy, max_products, max_states_per_layer, dedupe_against_db, assess_intermediates,
     store_rejected, store_intermediates, n_workers, chunk_size, run_id, assess, splice`
   - `SpliceConfig`: `target_bond_length, bond_type, sanitize, torsion_samples`
   - 已删除死字段：`allow_multisite_atom`（同一原子只接一个片段，线性链模型）、`seed`/`site`（属 FragmentLibrary）、
     `remove_h`（必删位点 H）、`rigid_align`（修复实现固定 proper rotation）。旧 JSON 中这些键被静默忽略。
6. **`provenance.export_sdf_records(records, path)`** 提供任意记录列表导出（`trace --sdf` 单条导出用），
   `export_sdf` 是其在 DB 查询结果上的包装。
7. **`layers=0`**：核心本身作为最终产物，额外写一个 `parent=core` 的 identity 产物节点（分子不变），
   参与 DB 去重、评估与回放校验（replay 对 identity 节点只校验分子身份与原子来源）。
8. **并行执行器**：Linux 优先 `fork` 进程池，无 fork 平台自动退回默认上下文；worker 内缓存 parent mol / fragment mol。
9. **性能事实（16 核、RDKit 2025.09.6、layers=2、4 片段、2078 产物）**：splice 1.79 ms/op、assess 6.24 ms/op；
   1/2/4/8 workers = 27.5/13.8/7.9/5.2 s，8 workers 加速比 5.27×；DB 写入仅占墙钟 ~8%。
   详见 `docs/04_benchmark_data.md`。

## 9. v0.2.0 后续增量（Lead 维护）

1. **多语义分子身份模块** `src/molassembly/identity.py`（新增，9 测试）：
   - `DEDUPE_MODES`：`inchi_key`（默认）/`inchi`（完整 InChI）/`smiles`（canonical isomeric）/
     `connectivity`（去立体+去同位素）/`tautomer`（TautomerEnumerator 归一）/`molhash_tautomer`（RDKit MolHash）/`formula`（仅预筛）。
   - API：`canonical_smiles / inchi_string(fixed_h=) / inchi_key / inchi_key_from_string / molhash /
     strip_stereo / strip_isotopes / canonical_tautomer / dedupe_key(mol, mode) / identity_keys(mol) /
     same_molecule(a, b, mode) / describe(mol)`。
   - **身份不变式**：身份只由 2D 图 + 显式立体/同位素标签决定；计算前统一移除 3D 构象（避免 InChI 从坐标
     推断未指定手性）并剥离 atom map。`chem.mol_properties` 与 `identity` 采用同一口径。
2. **去重兜底**：`db.existing_smiles(keys, *, kind='product')` + `idx_products_smiles` 索引；
   assembly 对 InChIKey 为空（InChI 失败）的最终产物用 canonical SMILES 做跨 run 去重。
3. **CLI 增量**：`identify`（多标识输出/`--mode`/`--compare-smiles|--compare-mol`/`--json`）；
   `fragments export --db --out [--ids]`（DB→fragments.json）；`fragments validate --db [--json] [--strict]`
   （组分/3D/位点数/核心·内层·端基可用性）；包入口 `src/molassembly/__main__.py` 支持 `python -m molassembly`。
4. **原仓库清理**：预组合产物 `A_B_merged_180.mol` 已删除；原型源码/锁文件**不再随本项目分发**
   （上游 MIT 仓库可获取）；原仓库的两个输入片段保留在 `examples/original_repo/`，可直接
   `fragments import --dir examples/original_repo/` 导入。
   历史分析文档中的相关测量值均标注"删除前实测"。
5. **报告生成**：`scripts/build_report.py`（新增）自动采集文件结构/API/CLI/测试/基准，用 reportlab 生成
   `docs/molassembly_技术报告.pdf`（中文字体 WQY Zen Hei 子集嵌入，可复现）。

## 10. CSV 片段流水线 / 3D 获取 / 核心自动提取（v0.2.2 增量）

1. **`src/molassembly/prep.py`（3D 获取 + 两阶段优化）**
   - `prepare_from_smiles(smiles, PrepConfig, *, seed=None) -> PrepResult`：ETKDG 3D + 力场（MMFF94/UFF）+ 可选 xTB；
   - `prepare_many(smiles_list, PrepConfig, *, progress=None) -> list[PrepResult]`：按 `n_workers` 进程池并行；
   - `optimize_with_ff` / `optimize_with_xtb` / `xtb_available` / `xtb_version`；
   - `PrepResult`：`ok/smiles/inchi_key/molblock/formula/method/ff/ff_energy/xtb_energy/xtb_version/error/props`，`metadata()` 写入 `FragmentSpec.props["prep"]`；
   - xTB 为外部可选程序；`require_xtb=False`（默认）失败回退力场，`True` 则该片段失败。
2. **`src/molassembly/pipeline.py`（CSV 增量导入状态机）**
   - 状态：`RECEIVED -> VALIDATED -> {DUPLICATE | PREPARING -> READY | SKIPPED | FAILED}`；`FAILED` 为终态；`TRANSITIONS` 显式声明；
   - `FragmentIngestor(db, IngestConfig, library=None).run(csv_path)`、`ingest_csv(...)`、`read_smiles_csv(...)`、`IngestReport`；
   - 去重键 = 完整标准 InChIKey；先查 DB（`existing_fragment_inchi_keys`）再查本批次；`overwrite=True` 时刷新已有片段的 3D/props；
   - 每行状态与 history 持久化到 `fragment_ingest_rows`；每次导入复用 `runs`（`config.kind="fragment_ingest"`）。
3. **`src/molassembly/core.py`（无 core CSV 时自动提取核心）**
   - 硬条件：`len(fragment.sites) >= 2`；
   - 策略：`auto/most-sites/most-rings/smallest/name:<子串>/fragment:<id>`；`rank_core_candidates` / `pick_core` / `build_core_config` / `write_core_config`；
   - 自动核心当前为**单片段核心**；两片段核心仍用 `CoreSpec(units=[id1,id2], joins=[(site_i,site_j)])` 手动配置。
4. **配置**：`PrepConfig`（method/ff/seed/xtb_bin/xtb_gfn/xtb_extra_args/xtb_timeout_sec/require_xtb/n_workers）、
   `IngestConfig`（smiles_col/name_col/id_col/limit/dry_run/overwrite/report_json/prep）。
5. **DB schema v2**：新增 `fragment_ingest_rows(run_id,row_index,name,smiles_input,smiles,inchi_key,fragment_id,
   state,method,energy,error,history_json,created_at,updated_at)`；新增 `find_fragment_by_inchi_key`、
   `existing_fragment_inchi_keys`、`upsert_ingest_row`、`list_ingest_rows`、`ingest_row_stats`。
   `create=True` 打开旧库时幂等建表并升级 `PRAGMA user_version=2`。
6. **CLI**：`fragments ingest|ingest-log`、`core suggest|extract`、`assembly run --core-units auto [--auto-core-strategy ...]`；
   `fragments list/show` 展示 `props["prep"]` 3D 元数据。
7. **示例数据**：`examples/fragments.csv`、`examples/fragments_batch2.csv`（演示跨批次去重）。
8. **测试**：新增 `tests/test_prep.py`、`tests/test_pipeline.py`、`tests/test_core.py`，并扩展 db/cli/assembly 测试；总计 204 passed。
9. **回放协议**：`provenance.verify_provenance` 回放时先模拟 arm 分子 molblock 跨进程序列化边界（core/arm 每步 `mol_to_molblock -> load_molblock`），否则新手性中心的显式立体标签与组装时不一致，会误报 InChIKey mismatch。
10. **偶联化学规则（v0.2.3）**：仅 C 位点、排除甲基与乙基 CH2；键级由两位点显式 H 数决定（1H+1H 单键、2H+2H 双键、同一新键混合不成键；2H+2H 还要求两个位点碳均为饱和 C，不饱和 2H 碳不作位点；**每个新键独立判定，core/中间体两侧可分别单/双键**），实现为 `chem.resolve_bond_order` 并在 `splice_molecules` 强制执行；`SiteSpec.h_count` 记录位点 H 数；`SpliceConfig.bond_type=0` 为 auto；CSV ingest/build 默认 `SiteConfig(elements=("C",), include_methyl=False)`。
