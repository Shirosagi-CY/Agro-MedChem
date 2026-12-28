# 3ABV 与 R/S-Pyd 的运行质量报告

[quality_live_report.py](../scripts/p2/quality_live_report.py) 读取 runner_live_md.py 的批次目录。支持 EM1–3、100 ps NVT 接 100 ps NPT 的简化路线、NVT 接 NPT1–3 的四阶段路线和 100 ns 生产阶段。程序不写入原批次，不运行 grompp 或 mdrun，不签署或替代正式验收。

## 生成和复查

~~~bash
python -B -X utf8 agro-medchem/scripts/p2/quality_live_report.py --root live-md --out live-quality --gmx /path/to/gmx
python -B -X utf8 agro-medchem/scripts/p2/quality_live_report.py --out live-quality --verify
~~~

Windows 可传带引号的 gmx.exe 路径。依赖完整技能脚本、NumPy、SciPy、RDKit 和 Matplotlib。报告目录必须是原批次外的新目录。默认核对两成员的输入证据、审核记录、每阶段编译和执行回执、TPR、GRO、EDR、轨迹及检查点哈希，并检查上阶段的坐标和 CPT 交接。读取大轨迹哈希需要一定时间。报告只复核运行器已经记录的轨迹帧数、检查点和终态信息，后续逐帧编号、手性及周期边界处理仍须执行轨迹分析。

- 提供 --gmx 时须使用装配时记录的二进制文件。程序只在报告目录执行 gmx energy，在 XVG 图例中定位各能量项，复核与运行器缓存的列和数值是否一致。若省略 --gmx，则使用运行器保留的已验收能量表。新生成的能量表按 XVG 图例识别密度与体积，即使菜单编号或导出顺序变化也独立核对。旧版无图例文件应优先从原始 EDR 复验。EM 若无逐步控制台记录，只会给出终点结果。
- 运行中可出阶段性报告。PENDING 表示尚未进入，IN_PROGRESS 表示没有结束凭证，二者都会使总结果为 INCOMPLETE。HOLD 表示缺失、修改、未收敛或其他阻断项。REVIEW 表示需要复核的提示。正式完整验收为 PASS。HOLD 和 INCOMPLETE 返回退出码 2。--verify 仅检查已导出的报告文件完整性，重新检查原数据请指定另一报告目录。
- 如执行中断，自然续接后的阶段仍需完整能量时间轴。重复帧、缺帧和跨段计时不一致均进入复核。若刚好遇到运行器正在更新文件，待该阶段写完再导出一次。

## 文件与判据

index.html 汇总状态和图表，quality.pdf 可直接打印。summary.csv 列出阶段状态、续跑数和异常，assessment.json 提供数值、输入摘要和报告文件哈希。每个成员提供 300 dpi PNG 图和逐阶段明细。

- **能量最小化**采用各阶段 MDP 本身的 emtol。记录末步势能、最大力及所在一基体系行。force-atoms.csv 关联蛋白原始链、残基、PDB 序号，或配体成员行、母原子和 R 参考行。GRO 原子序号可在十万处回绕，定位使用文件行序。S-H28 对应 R-H29，S-H29 对应 R-H28。达到机器精度但未达目标、力超过阈值或明显升能均阻断通过。EM 图的横轴是实际记录的样本序号，不把试探步解释为物理时间。
- **热力学**逐阶段保存 energy.csv、drift.csv、last-half-blocks.csv。汇总见 thermodynamics.csv。每段取后半时间序列，切为五个近似等长样本块。block_change 为末块减首块，slope_per_ns 是后半段线性斜率，block_se 为五个块均值的样本标准差除以 √5。图形分箱供阅读使用，数值审核采用完整采样。生产图的色带保存每箱极值。
- **控温与控压**按照当前运行器判据，体系和两个控温组均值相对 300 K 的偏差不超过 2 K，组间均温差小于 2 K。沿用 P2.6.3 的等长半窗比较，后半时间序列再平分，两半均值差不超过 2 K。另核验五块中的末块与首块，差值超过 2 K 时保留阻断。仅在有约束的中间 NPT1、NPT2，若第二至第五块各自均在目标 ±2 K 内，最后三块的极差也不超过 2 K，并且通过前述半窗和均值检查，才将这一项作为 REVIEW 提示保留。对于受约束的 100 ps NVT，若首尾块差值触发提示，另在 (50,100] ps 按 P2.6.3 检查等长半窗。两个 25 ps 均值、两半之差和每两个相邻 10 ps 块的联合均值都在 2 K 范围内，五个 10 ps 块至多一块在 300 ± 2 K 外且无单向漂移，才允许带警告交给下一阶段。保留所有原始点与首次暂停记录，复核下一阶段前 50 ps 是否仍存在偏移。任一中间段的例外均不适用于末段 NPT 和生产。NVT 不用密度或体积作控压判断。NPT 与生产阶段要求平均密度位于 850–1200 kg/m³，体积为正，密度与体积的相对块漂移绝对值小于 0.5%，NPT1 放宽至 1%。末段 NPT 及生产阶段的平均压力与 1 bar 偏差达到 max(15 bar, 4 × block_se) 时阻断。偏差大于 max(5 bar, 2 × block_se) 或 block_se 大于 5 bar 时提示复核。单个瞬时压力尖峰不直接判为失衡。
- **性能**优先记录 mdrun 输出的 ns/day。存在带日期、步数的 Writing checkpoint 行时，按相邻记录的步数差和实际时间差另算区间吞吐量。该区间可能包含停机时间。若只有一对 RUN 与 VERIFIED 时间戳，给出含校验耗时的吞吐量并标记来源。没有足够时间戳就保留空图，不插值。具体来源见各阶段 performance.csv。

## 合成回归

项目附带的 live-tests/quality/test_quality.py 从 P2.5.3、P2.6.3 和 P2.7.3 的历史合成夹具建立演示数据。测试中的总温度是两分组温度的简单均值，首个采样点复制到零时刻，性能时间戳仅供解析测试。所有测试均明确标注 SYNTHETIC，成功状态是 TEST_OK。预演拒绝调用 --gmx，正式模式拒绝此类夹具。

~~~bash
python -B -X utf8 live-tests/quality/test_quality.py --base live-tests/quality/example-full
python -B -X utf8 live-tests/quality/test_quality.py --base live-tests/quality/example-short --short
~~~
