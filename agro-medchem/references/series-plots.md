# 雷达图、折线图与多体系对比

## 共用操作

沿用[抑制率和 EC50 绘图](assay-plots.md)的 Node.js 环境，入口为 [plots.mjs](../scripts/assays/plots.mjs)。将下面的相对脚本路径替换为技能中的绝对路径，输出目录必须是新路径。可将不同类型的输入并列在一条命令中，按类型分图。双击 `preview.html` 离线选择图表、系列及标签，导出当前 SVG、PNG 或 TSV。保留 210 mm 宽、Arial、1 pt，PNG 默认 600 dpi。

- “配色与填充”中先选统一填充或指定系列，点击色块或输入 HEX、RGB 后应用。色卡按原标注从左到右为 `#B33422 #E09C1B #5B7314 #89A6BB #D9700E #EEBE04 #C3D6CE #454B87`。默认抑制率柱为蓝灰色，多系列优先靛蓝、砖红、橄榄绿。可恢复默认配色。
- 每幅图可单独改图题和图签。非 Arial 字符使用短代号，原名和对应关系留在明细中。图例使用粗体。颜色命令行选项如 `"--colors=#454B87;179,52,34;#5B7314"`，按原序循环。命令行图组及系列编号从 1 开始，在预览中确认序号后再用 `--group`、`--show`。多系列图最多同时显示 8 条，过密时拆图。
- 分享时按需要提供图片。HTML 与 TSV 含全组数据，TSV 记录可见性及颜色。核对 `figures.json` 中的来源、图签、时间窗及 `notes`。自定义选择只影响当次导出。

主图保留坐标轴、实际数据、误差棒和图例，移除网格、参考虚线、跨链分隔线和雷达网格。数值纵轴在相邻主刻度正中绘制一条无文字、半长的次刻度。横向柱图按横轴数值应用同一规则。

## 抑制率

```text
node scripts/assays/assay.mjs analyze "统计.xlsx" "已填写.xlsx" --plots
node scripts/assays/plots.mjs "雷达图示例" --profile-demo --fungi=1-6 --show=1-3 --view=both
node scripts/assays/plots.mjs "八分区示例选图" "assay=八分区.xlsx" --group=9 --show=1,3 --fungi=1-4,7 --view=line
```

使用原有的[单页简表](assays.md)，每种真菌一行本区 CK。若每个化合物在同一组至少 3 种真菌下都有有效读数，可用左栏选择 2–3 种化合物和 3–8 种真菌。可在“雷达图”和“折线图”之间切换，勾选“数值”可在图下附整数百分比表。默认同时生成两图。上例第 9 组仅适用于前 8 组均为单真菌柱图的表格。

以化合物名称对齐，允许各区行序不同。只比较同一工作簿、同类测量且条件可比的数据。简表未记录浓度等条件，需核对。详细表按测量类型、指标、单位及扣除值分组，浓度和单位并入处理名称。缺测不补零，所选交叉项不完整时调整选择。每个点为本真菌下的处理均值。不在雷达图上做跨真菌检验，组内显著性看原柱图。负抑制率仅在图上显示为 0%，表内原值、误差统计、回归和检验保持不变。

## ESP 面积百分比

```text
node scripts/assays/plots.mjs "水相面积对比" "esp=Compound A=A/esp-water" "esp=Compound B=B/histogram.csv"
python -B -X utf8 scripts/p152/esp_rebin.py "A/esp-water" "A/water.fchk" "A/area5" --threads 4
node scripts/assays/plots.mjs "重新分组" "esp=Compound A=A/area5/multiwfn.log" --bin=10
```

优先读 [P1.5.2](p152.md) 的 `histogram.csv` 及同目录 `esp.json`，也可用含 `menu.txt` 的 Multiwfn 面积日志，或有真实面积权重的全表面 `esp,unit,area_A2` 表。核对介质、等密度面及方法。以零为区间边界，统一至 kcal/mol，按每个分子自己的表面积归一，逐分子核对合计 100%。多分子在同一分箱内并排展示。默认导出所有可用的 5、10 kcal/mol 图。

旧分箱跨越新边界时不按区间宽度猜测面积，也不用未加权顶点计数。若需重导，使用 [esp_rebin.py](../scripts/p152/esp_rebin.py) 指定原 ESP 目录、对应波函数和新输出目录。用原始摘要、表面参数和总面积校验，只调用 Multiwfn，支持 `--multiwfn` 与 `--settings`。没有匹配的波函数时保留原数据并说明可用的区间。

## 多体系轨迹分析

```text
node scripts/assays/plots.mjs "轨迹对比" "md=R-Pyd=R-Pyd/metrics" "md=S-Pyd=S-Pyd/metrics"
node scripts/assays/plots.mjs "主链对比" "md=R-Pyd=R-Pyd/metrics" "md=S-Pyd=S-Pyd/metrics" --group=2 --show=1,2 --window=0
```

读取已有 `residues.csv` 或 `rmsf.csv`、`timeseries.csv`、`sasa.csv`，也可按单文件指定。核对体系版本、参考结构和拟合方法。分开处理预演及正式输出。上述第二条假定第一组 RMSF、第二组 RMSD，前两条曲线为两个体系的蛋白质。

- RMSF 选择蛋白质拟合后的 Cα，以链名、原残基号和插入码对齐，按链名和原编号依次排列。链之间显示边界和编号范围，缺失位置或跨链处断线，不补零。异源蛋白先完成序列对应。
- RMSD 默认包含各体系蛋白质和配体的主链拟合结果。可单选蛋白质或配体，也可切换配体自拟合、口袋拟合和其他已有序列。BB fit 表示以蛋白主链为参考，self fit 反映配体内部形变。区分参考系，不根据曲线高低更改分析组。
- 同一入口支持 Rg、蛋白质与配体氢键数、SASA。长度和时间统一为 nm、ns，面积用 nm²。按原时间对齐，缺测不插值。时间图可选原序列或 0.1、0.5、1、2 ns 不重叠分段均值，最后一个时间窗包含终点。时间曲线全部默认逐帧绘制。氢键数显示两条半透明的珊瑚红和青绿色原始折线，整数主刻度，右上角图例，不添加均值线。根据实际计数确定范围，保留零和缺测之间的区别。分段后仍保留原始时序，图上注明窗口，TSV 同时记录两种数值。
