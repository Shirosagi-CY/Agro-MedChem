# 3ABV 的 MM/PBSA、MM/GBSA 和逐残基分解

## 先选窗口，再抽帧

3ABV 模式 B 的两条生产轨迹长 100 ns。新任务首先推荐末 10 ns，采用生产相对时间 (90, 100] ns。推荐规则仅基于时间，便于预先确定，不代表收敛判断。以相同边界处理 R、S 与 PB、GB，保留全部入选帧。用 [window_live_energy.py](../scripts/p2/window_live_energy.py) 从已有 `metrics` 验证生产时钟和摘要，输出离线选择页、帧号表、初选 JSON 和结构诊断。

```bash
python -B -X utf8 agro-medchem/scripts/p2/window_live_energy.py --analysis live-analysis --out window-choice
python -B -X utf8 agro-medchem/scripts/p2/slice_live_energy.py --source live-energy --out subset-90-100 --window-file window-choice/window.json
python -B -X utf8 agro-medchem/scripts/p2/report_live_energy.py --source subset-90-100/tables --out subset-90-100/report --window-ns 90 100
```

打开 `window-choice/index.html`，可选推荐值、相邻窗口、末 5、2、1 ns 或手填起止时间。下载 JSON 和 CSV 后使用实际下载的 JSON 替换示例路径。页面不执行计算。结构检查使用每 10 ps 的全部生产观测，比较蛋白与配体口袋拟合 RMSD 前后半段差、口袋最近距离及超过 8 Å 的帧。若有分离或漂移应提示复核，不根据能量排序选窗。历史能量仅覆盖 (20, 100] ns，范围外须走正式生产缓存准备。

以下选项互斥，适用于选择页、[已算结果截取](../scripts/p2/slice_live_energy.py)、正式驱动和审核。时间按 0.1 ns 对齐，帧间隔 100 ps。试算要求 10 帧，最短窗口 1 ns。报告命令的 `--window-ns` 仅复核输入表的边界，截表使用上面的第二条命令。

- `--recommend` 取 (90, 100] ns，100 帧。
- `--duration-ns 5` 取 (95, 100] ns，50 帧。
- `--window-ns 88.1 93.4` 取 (88.1, 93.4] ns，53 帧。
- `--window-file 路径.json` 使用保存的时间窗。

截取旧结果时校验原摘要、完整坐标、原始帧和解离证据、四批能量及全部 480 个位点的分解。子目录保留 `subset.json`、`samples/times.csv`、`samples_A.npy`、`amber/atom-map.csv` 和 `tables`。仅供重统计，不能直接作新求解批次或替代原始审核凭据。

## 输入与环境

使用已完成的 [100 ns 生产交接](p2-live-md.md) 和 [连续轨迹缓存](p28-live.md)。保留原始全体系及其批次摘要。仅单轨迹法，受体是 B/C/D 三链，配体为单残基 LIG。旧版 P2.9.2 的预演 PRMTOP 含占位电荷，禁止混入。

拓扑和轨迹处理环境使用与分析一致的 Python，并提供 ParmEd 4.3.1。能量后端独立使用 gmx_MMPBSA 1.7.1 的 `amber_MMPBSA` 命令和 AmberTools 的 sander、cpptraj、tleap、parmchk2。这一入口直接接受已验收的 COM、REC、LIG 三份 PRMTOP 和单条复合物轨迹。运行目录隔离，输入拓扑先复制并改名，避免后端清理同名文件。应记录实际后端、可执行文件和 MPI 版本。多进程用 Open MPI。Windows 原生侧可准备输入和汇总，后端在 Linux 或 WSL 内执行。先在目标环境复核摘要、二进制换行和可用空间，使用当地文件路径。

```bash
python -B agro-medchem/scripts/p2/live_energy.py prepare --parmed-dir tools/parmed-4.3.1
python -B agro-medchem/scripts/p2/live_energy.py pilot --parmed-dir tools/parmed-4.3.1 --exe /path/to/amber_MMPBSA --amberhome /path/to/ambertools --ranks 4 --execute
python -B agro-medchem/scripts/p2/live_energy.py run --parmed-dir tools/parmed-4.3.1 --exe /path/to/amber_MMPBSA --amberhome /path/to/ambertools --ranks 4 --execute
python -B agro-medchem/scripts/p2/live_energy.py verify --parmed-dir tools/parmed-4.3.1 --exe /path/to/amber_MMPBSA --amberhome /path/to/ambertools --ranks 4
```

已在 Python 中安装所需版本时可省略 `--parmed-dir`。默认使用 `live-md`、`live-raw`、`live-analysis`，新结果按起止时间分目录，如 `live-energy-90-100ns`。各阶段均传入相同选窗参数，或用同一个显式 `--out`。历史长窗使用原目录，启动求解前要显式给出原始窗口 `--window-ns 20 100`。可通过同名参数 `--md`、`--raw`、`--analysis`、`--out` 指定。只在授权进行真实计算时使用 `--execute`。

## 验收次序

1. `prepare` 核对正式生产时钟和两成员，调用 [Amber 转换](p29-live-amber.md) 检查 GAFF 2.2.30、真实 RESP2(0.5)、原子与氢、1–4、五个 improper 中心、半径及全部组分。各 10001 帧，生产首帧为 0 ps。默认取 (90,100] ns，每 100 ps 一次，90100 至 100000 ps 对应原始一基行 9011 至 10001，共 100 帧。用蛋白骨架对齐，单位 Å，去除周期盒。核对每个成员的 `samples/times.csv`。配体重原子到固定 18 个口袋残基和全蛋白重原子的最近距离分别记录为 `pocket_A` 和 `nearest_A`。严格大于 8 Å 时分别标记 `pocket_far` 和 `detached`。后者是前者的子集。离开口袋但仍贴近蛋白其他表面也需复核。
2. `pilot` 对两成员的两种模型分别等间隔选 10 帧试算。不输出正式均值。确认内存、进程数、分解和收敛。每个模型用原始 479 个蛋白残基和配体第 480 位，依据映射回填原始链号和残基号。分解采用 idecomp=2，1–4 并入相应非键项。温度 300 K，溶质和溶剂介电常数分别为 1 和 78.5。
3. GB 使用 igb=5、mbondi2、saltcon=0.154。PB 使用 ipb=2、inp=1、mbondi_pb2、radiopt=0 和 istrng=0.154 M。核对生效的 Sander 输入含 154 mM、sprob=1.4、cavity_surften=0.005 和 cavity_offset=0。引擎可能在日志中报告自动校正，保留警告与实际输入。PB 总体非极性项可能与逐残基非极性项之和不同，不将差额人为分摊。
4. `run` 先核对四个试算，再串行执行四批正式任务，每块至多 40 帧。100 帧分成 40、40、20 帧。末块仅余一帧则把最后 41 帧拆成 39 和 2 帧。各块的 MPI 进程数不得超过块长。保留原始 Sander 日志、实际拓扑及输入、完整 CSV、摘要和试算比对。已验收块只能在参数与文件摘要一致时复用。失败块保留 attempt 目录，诊断修复后重发同命令。缺失、重复、重新编号、成分不闭合或不收敛均中断。不要跨版本追加。
5. 查看结果目录的 `report/index.html` 与 [逐残基和统计说明](p29-live-report.md)。PB 与 GB 分开报告，差值取 S 减 R，注明未计熵，无独立重复，轨迹内统计误差不可解释为实验可信区间。对分离、缺乏平稳性或模型间差异应在结论中说明。

任一样本触发距离筛查时，先结合相同时间窗的轨迹和接触时序判断。若仍需描述整个窗口，在 `pilot` 或 `run` 命令加 `--reviewed-separation`。该选项只记录保留完整窗口的决定。每个触发筛查的成员写出 `separation-review.json`，与该成员的距离表摘要绑定，后续复用需匹配。两种模型的能量表清单记录相同的筛查结果。报告给出两类样本数、比例及复核状态，旧清单未记录的项目标明缺失。8 Å 是复核阈值，不能单凭某帧超限判定解离。始终保留选定窗口内的全部样本。

## 求解器重新命名和分块复核

同一批次固定 MPI 进程数，1 至 10 个，避免 10 帧试算出现空进程。示例实算用了 10 个。每个验收块保存 `backend-names.json`。在原始 PRMTOP 已与生产 TPR 逐项比对的基础上，程序从原始顺序预测 gmx_MMPBSA 1.7.1 会做的替换。固定 3ABV 模式 B 的受体中允许 30 个 ILE 的 CD 改称 CD1，3 个链末端的 OC1、OC2 改称 O、OXT，12 个有 HE2 而无 HD1 的 HIS 改称 HIE。配体不允许改名。核对标题重排，除时间戳和上述文本外所有区段逐字节匹配。不会根据输出猜测新的原子排列。

每个块逐个读回 `sample.mdcrd`、各进程的复合物、蛋白和配体坐标。先验证后两者按同一行序拼接后与复合物完全相同，再验证相对入选快照只发生不含反射的刚体拟合及定宽写出舍入。cpptraj 分别对齐至每个任务首帧，不同首帧会影响 0.001 Å 坐标舍入及 PB 网格朝向。保留同一物理快照在试算和分块的逐项差值。任一项差值大于 0.03 kcal/mol 时，复核该块首帧和触发帧组成的两帧任务。只有 `run --execute` 可以启动这一任务。两帧均须得到与原分块完全相同的求解器输入坐标和相同容差内的分项，原始差值保留在 `pilot-comparison.json`。同一首帧出现超差则直接中止。试算和重检帧不参与正式平均。

GB 总表使用每进程 cpptraj 的表面积乘 0.0072。逐残基 GB 非极性项来自 Sander 自身面积，分解总和与总表可能不同。核查两套面积的来源、单位、各帧顺序和分解的主链及侧链。PB 的非极性项也可能没有全部分解。两种模型均不强行抹平差额。

## 无求解器的跨平台回读

在 Linux 端封存同一批次的 `live-md`、`live-raw`、`live-analysis`、`live-energy`，二进制传输并保持原换行。保留 cache、完整 runs（含每个进程的 mdcrd、mdout、面积文件和所有 accepted.json 所列文件）、tables、report。缺软件时可使用另一台已安装 RDKit、NumPy、SciPy 和 ParmEd 4.3.1 的 Windows 或 Linux 电脑复核，不需要启动求解器。

~~~bash
python -B -X utf8 agro-medchem/scripts/p2/audit_live_energy.py --root results --parmed-dir tools/parmed-4.3.1 --out endpoint-audit.json
~~~

`--root` 指上述四目录的共同父目录。新增 `--pilots-only` 仅复核准备及四份试算，输出不能替代正式验收。通过 `--energy` 指定对应批次，程序重读轨迹缓存、所选源帧和分块，逐帧复算对齐和距离，对照真实电荷、有效参数、原始输出、整表和摘要。仅在全部通过后生成新的回执。回执中的程序哈希来自 Linux 请求，不代表本机安装有对应求解器。
