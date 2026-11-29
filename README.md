# PCB 四排预打孔

两个版本都从板几何 `input/pcb_geometry.json` 和 CM 规则 `input/pcb_constraints_p85.json` 计算整板孔位。外扩打法保留目标连接器的中间两排孔及接孔线，将两条外排向外移动，并为地线预留净距。

| 版本 | 运行后写入本版本 `output/` 的结果 |
| --- | --- |
| [独立版](predrill_standalone/README.md) | `outer_plan.json`，外扩方案 |
| [接入版](predrill_integrated/README.md) | `via_plan.json`，原方案，以及 `outer_plan.json`，外扩方案 |

在 VS Code 中打开所选版本的目录，选择 Python 3.12，在终端运行以下命令。

```powershell
python -m pip install -r requirements.txt
python main.py
```

示例目标为 J4800。整板有 95 个孔，其中两条外排各 13 个孔，分别外移 0.240 mm 和 0.440 mm。两个版本的外扩结果相同，前端可用 `vias[].xy_mm` 画孔位，用 `local_segments[].points_mm` 画接孔线。
