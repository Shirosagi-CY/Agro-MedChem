# 3ABV 与 R-Pyd、S-Pyd 的 Vina 实算和交接

本入口专用于原始 3ABV 和经过 P1.1、P1.2 验收的这对全氢分子。其他体系沿用 [P1.4](p14.md)，自行指定受体、配体及关键残基。

## 运行

使用 Python 3.9+、RDKit、NumPy、SciPy、PyYAML 与 Vina 命令行程序。请在项目根目录放好原始 3ABV.pdb、R-Pyd.mol2、S-Pyd.mol2，P11-Windows/pair-0001、P12-Vina、P13-Vina/3ABV 和完整技能脚本。跨系统传输时保留原文件名、隐藏文件及换行符。P13 的制备工具仅作为溯源信息，此处复用其已验收的质子化和极性氢。

~~~bash
python -B -X utf8 agro-medchem/scripts/p14/live.py --out live-dock --vina /path/to/vina --cpu 4
~~~

Windows 可传带引号的 vina.exe 路径。Vina 已加入 PATH 时可不传 --vina。原始 PDB 在其他目录时传 --pdb。默认串行处理六项任务，每项使用四个 CPU 线程。两个配体各用 20261、20262、20263 三个种子，每个种子最多九个模式，exhaustiveness 为 20，energy_range 为 10 kcal/mol。新批次可传 --seeds 20261 20262 20263、--exhaustiveness 20。请为新批次使用空闲目录。

- 只准备并验收运行计划时附加 --plan。启动计划或续跑时将其换为 --resume，其他选项保持不变。仅复用通过哈希校验的任务。
- 完成后用相同选项附加 --verify 复查原始结果、原子映射、排名和交接文件。复查不会启动对接。
- 输入发生改变或旧结果与原始对接不符时应使用新目录，保留原批次供复查。

## 选择规则

受体只保留 B、C、D 链，排除所有异源原子。核对原始 PDB 重原子编号及坐标、PDBQT 编号和极性氢母原子，保留 P1.3 的 20 Å 立方盒，中心为 (−22.155, −28.617, 62.710) Å。对接使用固定的蛋白质质子化状态。Tyr D91 的酚羟基取向会影响氢键判定。

先按原始行号还原全部 42 个配体原子，不优化坐标。逐一验证 C13 构型、氢的母原子、每个四面体的邻接顺序与局部取向。R 的 H28、H29 分别对应 S 的 H29、H28。这里保留的是 RESP2(0.5) 电荷映射，电荷值须等量化计算及验收完成后再写入。

1. 比较所有种子、所有模式。越界或有严重碰撞的构象仅供复核。无合格构象时停止交接。
2. 将 TRP B173、TYR D91 与配体之间的合格氢键数相加，按总数降序排列。供体至受体距离 ≤ 3.5 Å，氢至受体距离 ≤ 2.5 Å，D–H···A 角 ≥ 120°。按有方向的供受体重原子对去重，同一对仅记录 H···A 距离最短的合格氢。
3. 数量相同时取 Vina 评分较低者，再按构象 ID 字典序选取。若最高值为零，按同一规则选择并明示两处均未形成合格氢键。对接评分只用于当前批次筛选。静态氢键不代表动力学占有率。

## 文件和下游

ranking.csv 包含全部构象的分数、关键残基单独和合计氢键数、最短重原子距离、至 B173 NE1 和 D91 OH 的最短配体重原子距离、筛选状态和排名。selection.json 列出入选依据、并列数、筛选前最大值、未成键残基、氢键几何和交接哈希。batch/results/hbonds.csv 列出原始几何，protein_serial 和蛋白质供氢时的 H_id 使用 PDBQT 编号，原始重原子号见 batch/inputs/receptor/atom_map.csv 的 original_serial。batch/results/default/index.html 提供浏览器查看和比较。聚类摘要仅供比较，不限制最大氢键搜索范围。

完成对接后执行独立几何复核。这对配体没有显式供氢基团，脚本遍历两个关键残基的主链、侧链供氢原子与配体全部受体原子的组合，用向量叉积和点积复算角度。target_geometry.csv 同时记录命中与未命中组合，failed_criteria 中 D-A、H-A 和 D-H-A 分别表示供受体距离、氢受体距离和角度不合格。角度以度为单位，距离以 Å 为单位。复查已有报表时加 --verify。

~~~bash
python -B -X utf8 agro-medchem/scripts/p14/target_geometry.py --out live-dock
~~~

保留整个批次。batch/results/chosen/handoff.json 由上述规则确认，md 数组指向两个各自的全氢构象，qm 指向同一次选择中的 R 构象。每个成员的 pose.sdf 与 atoms.csv 以原始配体行为准。下游使用以下命令生成输入和 MD 坐标，不会启动 Gaussian 或分子动力学。

~~~bash
python -B -X utf8 agro-medchem/scripts/p15/prepare.py --handoff live-dock/batch/results/chosen/handoff.json --out live-pose
~~~

若需生成本例的同视角口袋图，先确认所选构象为 3ABV 简化 B 上 R 与 S 的 B173 NE1···O16 氢键，并以 D91 OH 为邻近位点。下图脚本的相机和标注仅适用于本例。原始 SDF 按原始行定位，PDB 显示名可能采用元素计数编号。

~~~bash
python -B agro-medchem/scripts/p14/draw_live.py --out live-visual/pocket
python -B agro-medchem/scripts/p14/plot_live.py --images live-visual/pocket --out live-visual/figure
~~~
