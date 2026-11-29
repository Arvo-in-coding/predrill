# 四排预打孔 · 接入版

用同一份板几何和规则生成两套整板孔位，可在前端直接切换。程序运行一次，只计算一次原始方案，再据此生成外扩方案。

输入是原包中的 `input/pcb_geometry.json`（板几何）和 `input/pcb_constraints_p85.json`（CM 规则）。

| 运行后生成的文件 | 方案 |
| --- | --- |
| `output/via_plan.json` | 原打法，沿用原包的输出格式和文件名 |
| `output/outer_plan.json` | 外扩打法，调整目标连接器的两条外排及接孔线 |

用 VS Code 打开含 `main.py` 的文件夹，选 Python 3.12，在终端运行：

```powershell
python -m pip install -r requirements.txt
python main.py
```

默认演示 J4800。用 `--connector` 指定其他四排连接器，`--step` 设置外移步长，`--keepin-gap` 设置 Keepin 到 GND 的净距。示例按同排相邻孔分组，默认步长 0.005 mm、预留净距 0.040 mm。

前端用同一套字段展示两种方案。先读 `status`，成功值为 `proposed_geometry`。用 `vias[].id` 和 `local_segments[].to_via_id` 关联孔与接孔线，读取 `xy_mm` 和 `points_mm` 绘制几何。外扩方案还提供 `outer_layout.layout_report`，包含两侧位移和实测净距。可用 `--output-dir` 为每次请求指定单独的结果目录。
