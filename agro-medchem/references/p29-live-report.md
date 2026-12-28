# 3ABV 模式 B 端点能量统计与报告

使用 `scripts/p2/report_live_energy.py` 对已核验的 gmx_MMPBSA 结果进行离线统计。模块仅依赖 NumPy、SciPy 与 Matplotlib。求解器、生产轨迹和原子拓扑的验收由上游负责。

```bash
python -B -X utf8 agro-medchem/scripts/p2/report_live_energy.py --source subset-90-100/tables --out subset-90-100/report --window-ns 90 100
```

用 [选窗与截取](p29-live.md) 先生成四组同窗数据。这里的 `--window-ns` 核对输入数据边界，不会再次截取。省略该参数时根据输入确定实际窗口。Python 接口为 `analyze(source, out, preview=False)`，成功后返回清单。打开输出目录下的 `index.html` 查看中文讨论、关键残基与全部图表。用 `verify(out, source)` 复核源文件、结果摘要、帧号、时间、累计均值及 S−R 差值。没有原始数据时，`verify(out)` 只核验报告内部。写入使用新目录，阻断时不发布不完整的报告。

## 输入

在 source 下按 `R-Pyd/PB`、`R-Pyd/GB`、`S-Pyd/PB` 和 `S-Pyd/GB` 分开存放。四批须使用同一生产相对时间 (起点, 终点]，间隔 100 ps，样本数 N 为 10 至 1000。默认推荐 (90, 100] ns，旧归档 (20, 100] ns 仍可读取。每批须有以下三份文件。

| 文件 | 约定 |
|---|---|
| `manifest.json` | member 为成员名，model 为 PB 或 GB，synthetic 为布尔值，files 记录各输入文件的 SHA-256，至少覆盖下面两表 |
| `energy.csv` | 表头 `frame,time_ps,vdw,eel,polar,nonpolar,total`，按时间递增，共 N 行 |
| `decomp.csv` | 表头 `frame,time_ps,site,residue,vdw,eel,polar,nonpolar,total`，以帧与位点共同定位，正式批共 480 × N 行 |

frame 在当前窗口内从 1 开始，如推荐窗共 100 帧，依次对应 90100、90200 至 100000 ps。该编号是能量抽样序号。与生产轨迹关联时应按相对时间或上游帧清单，不能将它当成原始 XTC 帧号。各能量项均使用 kcal/mol，代表同一复合物快照下 COM−REC−LIG 的差值，不含构象熵。

正式模式要求 `print_res="all"`，覆盖 B:9–247、C:6–143、D:35–136 和配体 L:1。每帧各位点出现一次，四批位点与名称必须一致。另查 B:173 TRP、C:46 ARG、D:91 TYR 及 L:1 LIG。缺失位点不补零。非有限数据、未收敛记录、异常帧号、失配摘要和分项无法闭合均阻断。四分项之和对 total 的容差为 0.03 kcal/mol，以兼容两位小数导出。全位点求和与总量之间的最大残差单列在 `checks.csv`，需结合求解器可分解项与原始精度解释，不强制将残差摊给某个残基。

只有显式指定 `--preview` 且四个清单均为 synthetic=true 时才接受合成数据。预演允许共享位点子集，须含 B:173、D:91、L:1。所有预演图及主报告均标注合成来源。独立 CSV 的预演属性由同目录的 `manifest.json` 记录。

## 统计口径

1. PB 和 GB 分开统计。每条序列给出帧均值、样本标准差、后半段减前半段的均值差。展示时按帧数连续分为 4 至 10 块，旧版 800 帧保留 8 块。总量还给出逐帧累计均值，以及全窗、前半段、后半段、末四分之三和末四分之一的差值方向。
2. 用中心化自相关估计统计低效因子 g。按相邻两项求和，从 ρ₀+ρ₁ 开始，取单调不增的初始正序列，g 取两倍累计值减 1 并限制在 1 至 N。有效帧数估为 N/g，积分时间估为 g×50 ps。短于输出间隔的波动无法可靠分辨。恒定序列不报告有效帧数和区间。
3. 用于估计标准误的分块要求每块至少 10 帧，且覆盖至少 2g 个采样间隔，最多 10 块。无法满足时保留一个整窗块。各块大小最多相差一帧，保留全部数据，按块内帧数加权。旧版 800 帧仍在 10、20、40、80 ns 中选取满足相关时间要求的最短块长。少于 4 个块或块间方差无法分辨时不提供误差区间。前后半段均值差绝对值达到帧间标准差的一半时标记漂移并隐藏区间。该阈值仅作诊断。
4. 同模型下用 S 均值减 R 均值。正数表示 R 的端点估计较低，负数表示 S 较低。两个成员各有自己的轨迹，差值标准误采用平方和开方，不把同编号快照逐帧配对。描述性 95% 区间按块数和 Welch–Satterthwaite 自由度估计。仅在比较同一成员的 PB−GB 时使用帧内配对。
5. 两条分支方向相反、时窗改变方向、区间触及零、有效块数不足或存在漂移时，保留诊断。总量或分项相对中位数偏离超过 6 倍经 1.4826 缩放的 MAD 时，写入异常表并保留该帧。MAD 为零时不计算该标记。单轨迹分块不能替代独立重复，所有区间只描述本次采样，不进行显著性判断或残基筛选。

## 输出

- `summary.csv`、`differences.csv`、`paired-models.csv` 给出各能量分项、总量、模型内 S−R 差值和成员内 PB−GB 差值。
- `timeseries.csv`、`blocks.csv`、`windows.csv` 记录逐帧及时间窗变化。`outliers.csv` 保留极端观测的编号和实际取值。
- `decomp-summary.csv` 和 `decomp-differences.csv` 报告每个位点的分项及总贡献。`decomp-blocks.csv` 按当前窗口连续分块报告各位点的总贡献。配体单行不能视为总结合能。
- `report.pdf` 与 `figures/` 提供 PDF、SVG 和 300 dpi PNG。口袋图固定显示 P2.8 的 18 个位点，正式批另有完整 479 残基热图，统一使用原始链编号与共享色标。`discussion.md` 可独立阅读。
- 诊断代码包括 `few_blocks`、`half_drift`、`constant`、`constant_blocks`、`insufficient`、`includes_zero` 和 `descriptive`。最后一项只表示可做描述性统计。模式 B 缺少膜、金属及辅因子。若存在解离、界面破坏或采样漂移，应结合相同时间窗的构象和接触检查解释。不能由单次端点估计直接推断实验亲和力或抑制活性。

## 离线回归

运行 `python -B -X utf8 live-tests/energy-report/test_offline.py` 测试口袋和配体子集，加 `--full` 测试 480 个位点、4 批共 1536000 行分解记录。可加 `--out` 指定新的预演报告目录。回归仅使用按 P2.9.1 编号生成的合成数据，不调用能量求解器。
