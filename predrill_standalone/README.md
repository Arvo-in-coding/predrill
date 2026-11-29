# 四排预打孔 · 独立版

读取原始板导出，在内存中计算基线孔位，只把**外扩后的整板方案**写到 `output/outer_plan.json`。中间两排沿用基线，两条外排分别向外移动，并为 GND 留出净距。

| 输入 | 内容 |
| --- | --- |
| `input/pcb_geometry.json` | 板几何导出 |
| `input/pcb_constraints_p85.json` | Constraint Manager 规则导出 |

用 VS Code 打开含 `main.py` 的文件夹，选 Python 3.12，在终端运行：

```powershell
python -m pip install -r requirements.txt
python main.py
```

默认演示 J4800。需要换连接器时用 `--connector` 指定板上的四排连接器。示例按同排相邻孔分组，外移步长为 0.005 mm，Keepin 到 GND 的预留净距为 0.040 mm。

前端用 `vias[].id` 识别孔，用 `vias[].xy_mm` 取孔中心，用 `local_segments[].points_mm` 画接孔线。输出与接入版的同名文件一致。程序在运行时创建 `output/`，也可用 `--output-dir` 为每次请求指定单独的结果目录。
