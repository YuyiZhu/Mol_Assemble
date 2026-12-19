# 分子组合控制文件

`scripts/run_assembly_from_control.py <control.json>` 读取控制文件并执行一次组合。

## 字段

| 字段 | 说明 |
|---|---|
| `source_db` / `db` | 旧格式：片段来源 DB / 产物目标 DB |
| `input_csv` | 可选：先把 CSV 导入片段库（自动识别 `smiles`/`name` 列；`id` 列默认不作 fragment_id） |
| `frag_db` | 片段库 DB；不存在自动创建；有 `input_csv` 时使用 |
| `prod_db` | 组合产物 DB；不存在自动创建 |
| `clean` | true 时运行前删除 **prod_db**（不删 frag_db；默认 false） |
| `parallel_runs` | 同时跑几个独立组合 run（默认 1）；每个 run 有独立 run_id，共享 prod_db |
| `fragments` | 从 frag_db 导入 prod_db 的片段 ID；`"all"` 全部 |
| `ingest` | 可选：`method`（默认 ff）/`workers`/`smiles_col`/`name_col`/`id_col`/`xtb_bin`/`xtb_gfn`（"ff"=GFN-FF）/`require_xtb`/`allow_unsaturated_2h_as_1h` 等 |
| `auto_core` | 自动对称 core：`symmetric` / `types` / `max_per_type` / `all_sites` / `pick_mode` / `pick_seed` / `join_bond_type`（2=只用双键位点）/`double_bond_only` / `dedupe_cores`（默认 true）/`xtb_filter` / `ff_filter`（仅 core join） |
| `assembly` | 组合参数（core/layers/fragment_ids/symmetric/verify_3d_c2/c2_3d_tolerance/n_workers/max_products/xtb_filter/ff_filter 等；`layers` 可写 `[1,2]`，对称模式会并行候选 job；过滤器作用于层 splice） |
| `output` | 可选；组合阶段建议不写，只存 DB |

所有路径相对于运行命令的当前目录（通常是项目根目录）。

## 示例

```bash
python3 scripts/run_assembly_from_control.py controls/all_double_symmetric.json
```

当前示例生成 core=38 + 片段5、layers=2 的对称产物；其中
`C64H34N10O10` 产物是用户要求的“第一层/第二层片段之间双键”结构。

## 只存数据库，按需导出

组合控制文件不要写 `output`：

```bash
python3 scripts/run_assembly_from_control.py controls/all_double_symmetric.json
```

需要文件时再从 DB 读取，不会重跑组合：

```bash
python3 scripts/export_products.py --db runs/control_all_double/all_double.db --run-id latest \
  --formula C64H34N10O10 --out-sdf target.sdf --out-csv target.csv --out-png target.png
```

## 全部片段组合

`fragments: "all"` 导入全部片段；`assembly.fragment_ids` 省略/null 表示片段库全部参与。
全片段的层数增长极快，务必设置 `max_states_per_layer` / `max_products`；全库两层不适合本地全量跑。
示例见 `controls/all_fragments_layers1.json`。

## 示例控制文件

可直接运行的最小示例：[`example_symmetric_auto_core.json`](example_symmetric_auto_core.json)

```bash
uv run python scripts/run_assembly_from_control.py controls/example_symmetric_auto_core.json
```

它使用 `source_db` 中的全部片段，自动选择单片段/双片段对称 core，跑 2 层对称组合，
只写 `db` 指定的 SQLite；不配置 `output`，所以不会生成 CSV/SDF/PNG。复制后改
`source_db`、`db`、`fragment_ids`、`layers`、`max_states_per_layer`、`max_products`
等即可。


## CSV → 片段库 → 产物库（只传控制文件）

`input_csv` 模式下，运行器会依次完成：导入 CSV 到 `frag_db` → 从 frag_db 导入片段到 `prod_db` → 自动选择 core → 组合 → 只写 prod_db。

示例：[`example_csv_to_products.json`](example_csv_to_products.json)

```json
{
  "input_csv": "examples/fragments.csv",
  "frag_db": "runs/example_csv_pipeline/fragments.db",
  "prod_db": "runs/example_csv_pipeline/products.db",
  "clean": true,
  "fragments": "all",
  "ingest": {"method": "ff", "workers": 4},
  "auto_core": {"types": ["single", "double"], "max_per_type": 1},
  "assembly": {"layers": 2, "symmetric": true, "n_workers": 4,
               "max_states_per_layer": 120, "max_products": 200,
               "dedupe_against_db": false}
}
```

```bash
uv run python scripts/run_assembly_from_control.py controls/example_csv_to_products.json
```

- 路径相对当前目录（通常是项目根目录）；
- `input_csv` 的新片段默认自动生成唯一 12 位 UUID ID（如 `9e5466eed8a8`）；CSV 的 `id` 列默认既不作 `fragment_id` 也不作 `name`；没有 `name`/`title` 列时 `name` 为空；
- 片段 3D 获取默认 `ff`（MMFF），不需要 xTB；
- 同一 `frag_db` 可反复导入不同 CSV，InChIKey 去重；
- 组合阶段只写 `prod_db`，需要 SDF/CSV/PNG 时再用 `export_products.py`。


## =CH2 作为 1H 单键位点

默认启用；片段侧和组合侧都默认按 1H 位点处理。若需恢复旧规则（排除 =CH2），显式设为 false：

```json
"ingest": {
  "allow_unsaturated_2h_as_1h": false
},
"assembly": {
  "splice": {"allow_unsaturated_2h_as_1h": false}
}
```

已有片段库需要 `"overwrite": true` 重新导入，才会把 `=CH2` 重新识别为 1H 位点。

## core 过滤失败跳过

auto_core 的某个两片段 core 在构建/MMFF/xTB 过滤阶段失败时，控制文件会跳过该 core，
继续尝试下一个候选；全部失败才报错。

## 片段 ID 规则

- CSV 的 `id` 列默认**不**作为 `fragment_id`，也不作为 `name`；只有显式配置 `ingest.id_col` 才使用指定列；
- 无 id 时自动生成 `<name>-<hash8>`；
- 相同 InChIKey 的重复片段默认跳过（`overwrite:true` 会覆盖并保留原 ID）；
- 复用已有 `fragment_id` 但 InChIKey 不同会 FAILED，不会覆盖旧片段。

## auto_core 双键 join

双片段 core 默认按位点 H 数自动决定单/双键。限制只用能形成双键的位点：

```json
"auto_core": {
  "types": ["double"],
  "max_per_type": "all",
  "all_sites": true,
  "join_bond_type": 2
}
```

或使用别名：

```json
"double_bond_only": true
```

含义：两个 join 位点都必须是有 2H 的饱和碳；`=CH2` 现在按 1H 单键位点处理，不满足双键条件。
该选项只限制 join 位点；join 之后的开放位点仍按位点对称性和 H 数规则选择。

## auto_core core 结构去重

`dedupe_cores` 默认已经是 `true`，通常无需显式写出：

```json
"auto_core": {
  "types": ["single", "double"],
  "max_per_type": "all",
  "all_sites": true,
  "pick_mode": "random",
  "pick_seed": 42
}
```

流程：生成 core 候选 → 按 core 分子结构（InChIKey）去重 → 为唯一 core 枚举 open_sites → pick_mode/max_per_type → 后续 arm。

`all_sites=true` 时同一 core 结构仍会保留**所有**对称 open_sites 组合；`all_sites=false` 时每个唯一 core 只取开放距离最大的一对。去重对象是 core 分子结构，不是 open_sites 组合。

## core 与层过滤器分工

- `auto_core.xtb_filter` / `auto_core.ff_filter`：**只优化/过滤两片段 core 的 join**；
- `assembly.xtb_filter` / `assembly.ff_filter`：优化/过滤后续每层左右 splice；
- 没有 `auto_core` 的显式 core（`assembly.core`）：仍沿用 assembly 过滤器同时处理 core 与层（兼容旧配置）。

只优化 core、不优化后续层：

```json
"auto_core": {
  "types": ["double"],
  "max_per_type": "all",
  "all_sites": true,
  "ff_filter": {
    "enabled": true,
    "ff": "MMFF",
    "max_dihedral_deg": 60,
    "max_iters": 500
  }
},
"assembly": {
  "layers": 1,
  "symmetric": true,
  "ff_filter": {"enabled": false},
  "xtb_filter": {"enabled": false}
}
```

core 过滤器失败时按 core 级处理：跳过该 core，继续其他 core。
单片段 core 没有 join，auto_core 的 core 过滤器不会执行。

## torsion 采样能量择优

在 `assembly.splice` 中设置：

```json
"splice": {
  "torsion_samples": 24,
  "sample_select": "energy"
}
```

- `sample_select: "geometry"`（默认）：用位阻启发式选一个角度；
- `sample_select: "energy"`：对每个采样角度构建候选，分别用该阶段启用的 FF/xTB 优化，按
  `(能量最小, clash_count 最小, min_contact_ratio 最大, 角度最小)` 选择。

core 使用 `auto_core.ff_filter` / `auto_core.xtb_filter`；每层使用
`assembly.ff_filter` / `assembly.xtb_filter`。如果该阶段没有启用过滤器，则不会进行
能量采样（仍按 geometry 启发式）。

代价是每个 splice 的优化次数变为约 `torsion_samples` 倍；使用 xTB 时开销尤其大。


## auto_core.symmetric

`auto_core.symmetric` 可覆盖 `assembly.symmetric`：

```json
"auto_core": {
  "symmetric": true,
  "types": ["double"],
  "max_per_type": "all",
  "all_sites": true
}
```

不写时继承 `assembly.symmetric`。自动 core 本身按对称位点选择；通常设置为 `true`。

## 对称性检查（symmetric）

对称模式下每层会执行：

1. 将 `(attach, growth)` 作为**有序位点对**判断左右片段拷贝是否处于同一片段自同构轨道；
2. 左右臂拼接/优化后检查整个分子图能否交换两臂，失败记 `symmetry_rejected`；
3. 可选 `verify_3d_c2: true`：额外用 Kabsch 检查近似 180° 三维 C2 旋转，阈值 `c2_3d_tolerance`（Å），失败记 `symmetry_3d_rejected`。

```json
"assembly": {
  "symmetric": true,
  "verify_3d_c2": false,
  "c2_3d_tolerance": 0.5
}
```

三维 C2 默认关闭：图对称只保证连接关系，不保证优化后的空间坐标严格满足 C2；打开后通常会过滤掉较多候选。
