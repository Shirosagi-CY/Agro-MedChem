# 3ABV 简化模式 B 的结构时序和逐帧相互作用

[scripts/p2/contacts_live_analysis.py](../scripts/p2/contacts_live_analysis.py) 复用 [P2.8.3](p283.md) 的几何、事件、寿命和占有率算法。支持真实轨迹的流式输入以及明确标记的合成测试。程序不会启动模拟。

## 与生产轨迹读取器连接

从技能 scripts/p2 目录导入模块。上游负责检查实际轨迹、拓扑、时间、检查点分段和电荷来源，并按 [P2.8.1](p281.md) 处理多亚基完整性和周期边界。每帧需按时间顺序给出未拟合的完整溶质，保留配体真实远离行为。切勿将配体逐帧移回口袋。丢弃水和离子后保留全部蛋白质和配体氢。这里计算直接接触，不计算水桥。

~~~python
from contacts_live_analysis import analyze, verify, compare

r = analyze(r_context, r_frames, "contacts/R", interval_ps=10., block_ps=1000.)
s = analyze(s_context, s_frames, "contacts/S", interval_ps=10., block_ps=1000.)
verify("contacts/R")
verify("contacts/S")
compare("contacts/R", "contacts/S", "contacts/RS")
~~~

- 上下文 c 与 motion282.setup 的结果保持一致。提供 name、rows、lig、mol、adj、h、par、groups、identity、status、clock、tracker。rows 以 system_row 记录一基体系编号，lig 以 member_row、reference_row 和 parent_row 表示本地编号、R 参考编号和氢的母原子。adj、h、par、groups 中的数组为零基。status["pocket"] 仅用作标签，搜索覆盖全 479 个残基。
- frames 为只遍历一次的可迭代对象，逐帧产出 (ix, xyz_A)。ix 含整数 row、step、part 及浮点数 relative_ps。xyz_A 是形状 (7590, 3) 的 NumPy 数组，单位 Å。前 7548 行为 B、C、D 链，其后 42 行对应原始全氢配体。逐帧检查共价几何、四面体、C13 构型和全部 3812 个氢的母原子。S 的 H28、H29 对应 R 的 29、28，两者均连 C9。
- 10 ps 采样并包含 0 与 100000 ps 两个端点时恰有 10001 帧。步距由 interval_ps 和 c.clock["dt_ps"] 确定，也可传 step_stride。续跑 part 递增且 row、step、relative_ps 连续时事件可跨段。缺帧、重帧、错步或非有限坐标会阻止结果提交。分析截取的短窗口只代表所提供的数据，不能据此认定生产模拟已完成。
- 默认 preview=False。合成数据或占位电荷须显式传 preview=True，并在结果文件及图题中标记。正式与预演、判据不同或时间网格不一致的结果不能合并。输出需使用新目录。plot=False 可只写数据。

## RMSD、RMSF、回转半径和 SASA

[metrics_live_analysis.py](../scripts/p2/metrics_live_analysis.py) 使用相同上下文。c.stored 应为空元组。每次调用需从头打开帧迭代器。sasa 为相对时间与 surface282.derive 所得面积的字典列表，默认 100 ps 一次。若生产时间网格为 0–100 ns，间隔 10 ps，则按 10001 个坐标样本及 1001 个面积样本分别统计，面积不插值。

~~~python
import metrics_live_analysis as metrics

r_motion = metrics.analyze(r_context, r_frames, "motion/R", sasa=r_sasa)
s_motion = metrics.analyze(s_context, s_frames, "motion/S", sasa=s_sasa)
metrics.compare("motion/R", "motion/S", "motion/RS")
~~~

- 默认用生产首帧为坐标参考，以最小二乘法进行刚体拟合。selections.csv 逐项列明参考、拟合组和测量组。protein_A 为蛋白骨架拟合后的骨架 RMSD，ligand_internal_A 为配体重原子自拟合后的内部 RMSD，ligand_pose_A 为结合口袋骨架拟合后的配体重原子 RMSD。ligand_global_A 采用蛋白骨架拟合，ligand_dock_A 以原始对接复合物为参照并拟合口袋。各序列完整输出，不能根据预期大小更换判据。
- motion-events.csv 列出默认姿势 RMSD 持续超过 2 Å 且跨度至少 200 ps 的区段。其含义是相对参考姿势发生偏移。判断解离还要同时查看口袋距离、质心位移、接触数及轨迹本身。
- rmsf.csv 提供不同拟合组下的逐原子 RMSF，residues.csv 对齐原蛋白 479 个 Cα，pocket.csv 保留固定口袋，ligand.csv 同列成员行号及 R 参考号。双成员比较按原始残基编号和 R 参考行对齐。comparison-ligand.csv 可核对 S 的 H29 和 R 的 H28。Rg 为按原子质量计算的回转半径。
- sasa.csv 核对复合物、复合物中的蛋白和配体、口袋、独立蛋白和独立配体面积及派生埋藏量。ligand_buried_pct 以独立配体面积为分母，two_sided_nm2 是蛋白和配体两面的总埋藏面积。SD 为该轨迹样本的总体标准差，无独立重复时不视为实验误差。明细单位分别为 Å、nm²、%、ps，时间图横轴使用 ns。
- blocks.csv 和 sasa-blocks.csv 默认使用 1 ns 左闭右开的时间块，末块包含最后一个端点。按每块实际样本计数给出均值。summary.csv 从全部原始样本直接计算。两组轨迹的分块均值及差值另见 comparison-blocks.csv。motion、shape-sasa、rmsf、comparison、comparison-rmsf 图同时导出 300 dpi PNG 和 PDF。两模块的 solute_A_sha256 与直接氢键均值可交叉核对。

## 判据与解读

直接氢键沿用 P2.8.2，默认供受体距离 ≤ 3.5 Å，D–H···A 角 ≥ 150°。参数为 da_A 和 dha_deg。记录 H···O16 的距离，不另设 H···A 门槛。对接筛选对静态构象使用独立的角度和氢受体距离判据，两阶段的氢键数应分别解读。

- timeseries.csv 记录去重供受体对数、最近重原子距离、B173 NE1 和 D91 OH 至 O16 的重原子距离、氢受体距离、角度和是否成键。B173_Hbond、D91_Hbond 表示该残基有任一直接氢键。donor-O16_HB 仅指指定侧链供体与 O16 的组合。result.json 另列两残基同帧均成键的比例。
- lifetimes.csv、episodes.csv 和 survival.csv 分别记录按供受体对、三元组、残基汇总的事件统计、单次事件与生存曲线。严格连续和允许间断的结果分开提供。gap_frames 默认 1，只桥接两次命中之间实际观测到的短暂无键样本。首尾截尾事件不纳入完整事件均值。单帧事件的观测跨度为 0，采样时间不代表真实寿命分辨率。max_lag_ps 默认 1000。无命中时不估计寿命。
- occupancy.csv、blocks.csv.gz 与 fingerprints.npz 分别给出全程、分块及逐帧结果。HB 为氢键，HP 为疏水接触，PF 和 PT 分别为近似平行和边面对接的芳环接触，PI 为两者并集，XB 为满足距离及两个角度的卤键，ANY 为全部类别并集。具体阈值见 result.json 的 settings.geometry。同残基同类同帧仅计一次。默认 1 ns 分块对应 100 个采样点，最后不足一块时按实际帧数计算。
- contacts.csv.gz 保存逐事件记录，hit=0 为未通过判据的近邻。pairs.csv 保留体系行、成员行及 R 参考行。distances.csv.gz 和 distance-summary.csv 给出距离与极值、分位数。sites=("C:35",) 可追加关键位点，pairs=("B:173:HE1/O16",) 可指定原子对。
- target-dynamics 和 occupancy 输出 PDF 与 300 dpi PNG。热图优先展示 B173、D91 以及任一接触占有率最高的其他残基，至多 16 个。comparison.csv 按相同原始残基编号对齐两成员，差值为 S 减 R 的百分点。单次轨迹间的差异只支持描述性比较。

## 独立预演和复核

依赖 Python、NumPy、SciPy、RDKit、Matplotlib 及完整技能脚本。以下命令只读取历史合成数据。正式流程由上游读取真实坐标后调用 analyze。verify 复查哈希、事件几何、逐帧指纹、距离和寿命，compare 会先分别执行 verify。

~~~bash
python -B -X utf8 agro-medchem/scripts/p2/contacts_live_analysis.py preview --source P281-Windows/standard --member R-Pyd --out test-R --limit 500
python -B -X utf8 agro-medchem/scripts/p2/contacts_live_analysis.py preview --source P281-Windows/standard --member S-Pyd --out test-S --limit 500
python -B -X utf8 agro-medchem/scripts/p2/contacts_live_analysis.py verify --out test-R
python -B -X utf8 agro-medchem/scripts/p2/contacts_live_analysis.py compare --r test-R --s test-S --out test-RS
~~~
