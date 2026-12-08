# 分子组合控制文件

`scripts/run_assembly_from_control.py <control.json>` 读取控制文件并执行一次组合。

## 字段

| 字段 | 说明 |
|---|---|
| `source_db` | 片段来源的 molassembly DB（必填） |
| `db` | 本次运行的目标 DB；不存在会自动创建（必填） |
| `clean` | true 时运行前删除目标 DB（默认 false） |
| `fragments` | 需要从 source_db 导入的片段 ID；会自动加上 `assembly.core.units` 和 `assembly.fragment_ids` |
| `assembly` | 直接传给 `assembly_config_from_dict` 的配置（core / layers / fragment_ids / symmetric / max_products 等） |
| `output` | `sdf` / `csv` / `png` 输出路径（可选） |

所有路径相对于运行命令的当前目录（通常是项目根目录）。

## 示例

```bash
python3 scripts/run_assembly_from_control.py controls/all_double_symmetric.json
```

当前示例生成 core=38 + 片段5、layers=2 的对称产物；其中
`C64H34N10O10` 产物是用户要求的“第一层/第二层片段之间双键”结构。
