# R/S-Pyd 的 RESP2 电荷与拓扑回读图

本页针对 3ABV 简化模式 B 的 42 原子 Pyd 样例。先按[正式 MD 的准备与核对](p2-live-md.md)完成真实电荷验收和零步拓扑检查。使用 `live-tests/amber/check_delivery.py` 重新核对 PB、GB 的 COM、REC、LIG 回读并生成 `charge-readback.csv`。从工作区运行以下命令，需要 Python、RDKit 和已完成的本地输入。已安装技能可将脚本路径中的 `agro-medchem` 替换为实际技能目录。

```sh
python -B -X utf8 live-tests/amber/check_delivery.py --root linux-3abv/results --out linux-3abv/charge-readback.csv
python -B -X utf8 agro-medchem/scripts/p2/charge_view_live.py --root linux-3abv/results --csv linux-3abv/charge-readback.csv --out linux-3abv/charge-map.html
```

如果直接在 Linux 项目根目录操作，两个命令都传 `--root .` 并调整对应的 CSV 和 HTML 路径。根目录需含 `live-pose/md`、`live-dft/charges`、`live-dft/charges-ready.json`、`live-md` 和 `linux-validation/charge292`。绘图命令可用 `--preflight` 指定其他零步转换目录。输出页面自带两个可交互 SVG 和数据，可在离线浏览器中直接打开。再次运行会刷新同名 HTML。

- 默认高亮 R 的 H28 以及它在 S 中对应的 H29。点击原子、下拉选择或点击表格行，都可查看体系行号、母原子、两相电荷、RESP2(0.5) 平均电荷、PRMTOP 电荷、PB/GB 半径和 SCREEN。切换构型时保留同一个 R 参考行。用 `S H28` 精确指定构型，或输入 `7576` 查找两种构型中占据该体系行的原子。勾选“仅显示编号变化”可定位全部八个编号变化的参考行。
- C9 的两个氢在 RESP 拟合第二阶段独立处理。R-H28 对应 S-H29，R-H29 对应 S-H28。S 的交付电荷已按其自身编号排列，不要再次置换。甲基组内氢即使等价也保留编号映射。
- 打印建议用 A4 纵向。第一页保留当前选中的分子和原子映射，第二页保留全部 42 对原子及输入 CSV 摘要，不受搜索和筛选影响。
- 程序只在内存副本上生成平面示意，不改变三维姿势。它会校验 12 份拓扑摘要、42 对原子及 168 条配体回读记录。真实电荷可用于已审核的 MD 建模，零步 PRMTOP 只供检查。结合自由能分析仍须从[已验收生产轨迹转换拓扑](p29-live-amber.md)。

运行 `python -B -X utf8 live-tests/amber/test_charge_view.py` 可检查已归档的本项目样例。在 Linux 项目根目录可先设置 `CHARGE_VIEW_ROOT=.`、`CHARGE_VIEW_CSV=实际回读文件路径` 两个环境变量。若已安装 Playwright 和 PyMuPDF，指定 `CHARGE_VIEW_BROWSER` 为本机兼容的 Chromium 可执行文件，可额外检验离线交互与打印。
