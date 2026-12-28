# 3ABV 的两个指定氢键在对接与生产轨迹中的几何对照

分析对象为 B:173 TRP 的 NE1–HE1···O16 和 D:91 TYR 的 OH–HH···O16。两者使用 Pyd 的同一个受体 O16。对应的 MD 全局行依次为 2644、2645、7564 和 6848、6849、7564。程序用链号、残基号、供体名称、氢的母原子、原始 PDB 重原子编号与配体映射核对身份。PDBQT 编号与 MD 全局行分开记录。对接受体与 MD 的氢坐标可能因加氢与结构处理不同而改变。

## 正式输入

在项目根目录手动运行。先完成 P1.4 的 `target_geometry.py` 导出，以及 [P2.8 轨迹分析](p28-live.md) 的 `contacts` 或 `all`。输出必须写入输入目录以外的新目录。

```sh
python -B -X utf8 agro-medchem/scripts/p2/target_overlay.py --dock live-dock --analysis live-analysis --out live-overlay
```

程序调用 P1.4 的只读验收，重新核对全部氢键几何与原始 Vina 选择。P2.8 需要两个成员的 `contacts/`、`cache/cache.json`、跨成员的 `contacts/` 及 `all-receipt.json` 或 `contacts-receipt.json`。保留原有文件和摘要。复核接触事件、指纹、时间序列、手性、氢编号、生产来源、42 行 RESP2 原子映射与原始对接坐标。全程使用 P2.8 连续轨迹记录的距离，不重新为配体选择最近镜像。该工具不启动对接、动力学或能量计算。

## 判据与时间范围

| 统计项 | 几何判据 |
|---|---|
| `md` | 原 MD 直接氢键，D–A ≤ 3.5 Å 且 D–H···A ≥ 150° |
| `dock_geometry` | 对接阶段几何筛查，D–A ≤ 3.5 Å、H–A ≤ 2.5 Å 且 D–H···A ≥ 120° |
| `common` | 同一帧同一原子对同时满足两套判据 |
| `residue_any_md` | 原 MD 残基内任一供体与配体任一受体形成直接氢键，含其他原子对 |

各统计行的分母为相应窗口内全部帧。两体系均使用连续 10 ps 网格，`full` 采用 [0,100] ns 共 10001 帧，`late` 采用 (20,100] ns 共 8000 帧。后者的第一帧为 20010 ps。即使与端点能量分析时窗相同，帧间隔仍为 10 ps。每个 10 ns 分块独立计数，首块含 0 和 10 ns，两端共计 1001 帧。后续各块左开右闭，每块 1000 帧。跨中断恢复的连续记录保留原有分段号。

`both_sites` 要求同一帧两个位点分别命中该列定义。其 `common` 要求两个指定原子对均通过两套判据。四个失败项分别为共享 D–A 距离、MD 角度、对接角度及对接 H–A 距离不通过的比例。在双位点行中，任一位点该项失败就记一次。失败项可以重叠，比例不可相加。MD 不单独设 H–A 截断。两套判据都报告，不按占有率高低选用。对接只提供每个成员一个起始构象，无法从该点估计占有率。

## 输出

- `occupancy.csv` 和 `blocks.csv` 给出两个时窗及十个分块的命中数、失败数和帧百分比。前者的 `window` 是时窗名，后者是块号。
- `frames.csv` 记录逐帧相对时间、原始行号、步号、分段、距离、角度和判据结果。`docking.csv` 记录四个 Vina 参照点及通过和未通过的项目。
- `geometry-full` 和 `geometry-late` 各有 PDF 和 300 dpi PNG。两图共享横轴、纵轴及对数色标。颜色为每 Å 每度的帧百分比密度，按实际网格面积归一化。超过 6 Å 时横轴远端使用对数尺度，完整保留远离事件。星号标示 Vina 参照点。H–A 距离是独立条件，无法直接用此图的二维阈值线表示。
- `result.json` 与 `result.sha256` 保存状态、输入标识、判据和文件摘要。

## 预演与离线测试

本地旧合成轨迹与新 Vina 构象的来源不同，仅可用于测试叠图和统计程序。预演图、CSV 和清单均作标记，不能用于本次实际体系的结论。测试脚本另行对照真实对接记录和现有 MD 的 `charge-map.csv`，不要求正式生产轨迹已结束。

```sh
python -B -X utf8 live-tests/contacts/test_target_overlay.py
python -B -X utf8 agro-medchem/scripts/p2/target_overlay.py --dock linux-3abv/results/live-dock --analysis live-tests/contacts/full1 --preview --out linux-3abv/validation/target-overlay-preview
```
