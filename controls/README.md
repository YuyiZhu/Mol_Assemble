# 分子组合控制文件

`scripts/run_assembly_from_control.py <control.json>` 读取控制文件并执行一次组合。

## 字段

| 字段 | 说明 |
|---|---|
| `source_db` | 片段来源的 molassembly DB（必填） |
| `db` | 本次运行的目标 DB；不存在会自动创建（必填） |
| `clean` | true 时运行前删除目标 DB（默认 false） |
| `fragments` | 需要从 source_db 导入的片段 ID；写 `"all"` 导入全部片段；会自动加上 core.units/fragment_ids |
| `assembly` | 直接传给 `assembly_config_from_dict` 的配置（core / layers / fragment_ids / symmetric / max_products 等） |
| `output` | 可选；组合阶段建议**不要写**，只存 DB，事后再用 `scripts/export_products.py` 导出 |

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
