# 从 Vina 全氢构象到 RESP2 与电子结构分析

以项目根目录为工作目录，先激活含 RDKit、NumPy、SciPy、psutil、PyYAML、Matplotlib、scikit-image 和 Pillow 的 Python 环境。Gaussian 及 formchk 应来自同一个已配置的安装，Multiwfn 同目录应有对应的 settings.ini。Linux 无显示器时可直接输出 PNG、PDF 和供 VMD 进一步调整的脚本。

## 实算顺序

下面以 8 核、30 GB 为示例。根据服务器配额调整 `--cores`、`--mem` 和 Multiwfn 的 `--threads`。省略前两项时 P1.5.1 按机器物理核数及总内存的一半生成输入，实际执行前需核对共享服务器的作业配额。

```bash
python -B -X utf8 agro-medchem/scripts/p15/prepare.py --handoff live-dock/batch/results/chosen/handoff.json --out live-pose --mem 30 --cores 8
python -B -X utf8 agro-medchem/scripts/p152/live.py check
mkdir -p live-scratch
python -u -B -X utf8 agro-medchem/scripts/p152/workflow.py run --execute --job live-pose/qm --out live-gaussian --stage all --scratch "$PWD/live-scratch"
python -u -B -X utf8 agro-medchem/scripts/p152/live.py all --execute --threads 8 --multiwfn "$MULTIWFN_EXE" --scratch "$PWD/live-scratch"
python -B -X utf8 agro-medchem/scripts/p152/live.py verify
```

Windows 可使用同一组 Python 命令，将临时目录换成实际路径，并显式传入 `--gaussian`、`--formchk`、`--multiwfn`。Windows 安装未配置到 PATH 时，前三者按各自命令的帮助使用。单次只启动一个写入同一输出目录的流程。

1. `check` 仅核对已确认的 Vina 全氢坐标、原子映射、GJF 和输入记录。默认 `--profile pyd` 要求原始 42 原子编号、16 个氢、C13 的 R/S 顺序与 C9 的邻居一致。通用分子可指定 `--profile general`，沿用 P1.5.2 的结构映射及 CH₂ 规则。
2. `workflow.py run --execute` 只为 R-Pyd 串行运行优化和频率、气相单点及 SMD 水相单点。检查正常结束、振动模式、虚频、初始姿势、各阶段原子与几何。两次单点各自读取同一个优化检查点。遇到虚频或原子身份不清需复核，失败目录不作为完成结果。
3. `live.py charges` 可单独运行两相 RESP 拟合。默认复现标准第二阶段作为对照，再解除 C9 上 H28 与 H29 的等价约束，保留甲基等价和其他冻结电荷。逐行对照 Multiwfn 日志、CHG、两相算术平均和原始坐标，确认 S28 对应 R29、S29 对应 R28。映射基于分子连接与局部手性，这两组编号仅供已知样例复核。S 不再单独拟合，也不覆盖其对接坐标。
4. `live-dft/charges-ready.json` 写出后，动力学可读取 `--job live-pose/qm --analysis live-dft/charges`。接收端仍需重新校验完整包。每个成员的 `delivery/<名称>/resp2.csv` 已按自己的原子顺序排列，不要再次置换。
5. `prepare-ions` 单独生成固定气相中性几何的 N+1 和 N−1 双重态输入。`ions --execute` 运行两个单点并转换检查点。单点继承气相输入的内存和核数，允许用 `--mem` 和 `--cores` 调整。Fukui 有限差分采用同一组核坐标、相同基组中心及同一笛卡尔网格。导入时检查电子数、方法、几何、自旋及原子映射。
6. `fields` 计算气相 HOMO、LUMO、能隙、冻结轨道及轨道加权 Fukui 函数和 Hirshfeld 简缩参数。`esp` 输出气相及水相 0.001 a.u. 等密度表面电势极值、位置、面积分箱、点值和格点。单位默认 kcal/mol，可用 `--unit eV` 或 `--unit a.u.`。`fd` 计算 f⁺、f⁻、f⁰ 和 Δf，并检查积分与逐点恒等式。`--grid` 可选 low、medium、high，`--fd-spacing` 可用 bohr 指定有限差分步长。
7. `all` 按序执行以上后处理并汇总，只有显式指定 `--execute` 才会启动未完成的两个离子单点。已有任务可用原参数重入。阶段完成后按输入和文件摘要复核。存在未通过验收的残留目录时先保留现场，排查失败原因后将该阶段移到备份位置再重试。更换输入或模型应使用新的输出目录。

## 独立绘图与离子态 SCF 复核

中性态的 `charges`、`fields` 和 `esp` 已经通过验收时，单独运行 `python -B agro-medchem/scripts/p153/live_plots.py --root live-dft --out neutral-figures --neutral-only` 可生成统一比例的前线轨道、静电势、两种近似的福井函数和逐原子图，无需等待带电态。完整有限差分图仍须使用三个电子态通过验收的共同格点。

对独立离子态，可在 `ions`、`fd` 或 `all` 后指定 `--qc-ion N+1` 或 `--qc-ion N-1`，仅改变该态的 SCF 求解方法。重复选项可指定两态。先确认原任务已退出，检查失败的原因并保留未通过验收的原目录。程序拒绝覆盖已存在的目录。额外关键词只加在运行副本，保留原始 GJF 及其摘要，不改变方法、基组、核坐标、电荷或多重度。重入时保留同一选项。不得把未通过 SCF、电子数或自旋验收的密度混入差分。若垂直电子亲和能非正，须注明阴离子束缚性的疑问及弥散基组敏感性。

## 独立复核电子数和差分积分

当 CUBE 原始密度的空间积分与电子数不符，先检查长度单位、每个方向的步距、原点、边界、三个电子态的坐标和原子顺序。格距更小但原点也变动的网格可能更接近核附近的尖峰，不能仅按格距判断积分更准。应分别验收总密度积分、差分场积分、逐点代数恒等式、Hirshfeld 简缩量的和。禁止按电子数归一化后将结果声称为独立验证。

已完成本地气相三个单点和有限差分验收时，可在同一运行环境从原始 FCHK 独立取点。此项只执行 Multiwfn，不重新运行 Gaussian。要求现有 fd-inputs、N+1、N-1 和 fd 的成功记录、同版 Multiwfn 和设置文件。输入必须位于原有目录，另指定新的输出目录。

```bash
python -B -X utf8 agro-medchem/scripts/p153/fd_integral.py --root live-dft --out integral-audit --threads 6 --multiwfn "$MULTIWFN_EXE"
```

采用 [Becke 多中心积分](https://doi.org/10.1063/1.454033) 的等尺寸原子分区，三次迭代开关函数。对每个核，按 0、0.08、0.4、1.5、4、10、30 bohr 分径向区间，每区用 Gauss–Legendre 求积，极角的余弦也使用该规则，方位角等分。两次分别使用每段 12、16 个径向点，16×32 和 24×48 个角点，第二次方位角错开半格。每一档的三个电子态共用点集和权重，按原子映射变换到各自波函数坐标系，每个状态上限 600 万点。保留各态的取点、权重和输出摘要，核验 Hirshfeld CHG。此处不依赖原立方网格的插值或密度重标度。

查看 integrals.csv 和 audit.json。两档积分的最大变化低于 0.02 e 且第二档各态与电子数的最大绝对误差低于 0.005 e 才记录数值核对通过。此标准用于当前工作流排查积分误差。它不保证更大体系、弥散基组或弱束缚电子的积分收敛。保留物理警告，特别是阴离子的束缚性。原 CUBE、表面图和电子态能量不随积分核验改变。

## 大幅构象变化与检查点复核

初始对接姿势和优化末态的重原子偏差较大时，先保留原始姿势。流程仅在存在完整 opt 日志且触发大构象偏差时尝试逐步追踪。按原始中心编号读取每一张坐标表，要求优化步连续且每步有记录。逐表核验连接、氢的归属、编号、局部四面体手性及只允许刚体旋转的相邻位移，再核对末态波函数。相邻表的重原子 RMSD 应小于 0.55 Å，任意原子位移应小于 1.5 Å。这是本流程的保守复核阈值。无法证明编号连续时暂停。不能直接把 DFT 末态坐标回填到对接复合物。

若 opt 已正常完成并有原始 CHK、FCHK、日志和输入，但验收中断、尚无 `complete.json`，可使用 `python -B agro-medchem/scripts/p152/recover_opt.py --job live-pose/qm --attempt live-gaussian/gaussian/opt-实际目录名 --formchk /path/to/formchk` 单独复验。它会检查输入身份，临时从原始 CHK 再生成 FCHK，比对逐字节摘要及频率和原子证据，成功后写入完成记录。已有完成记录时不重写。后续仍使用原作业参数重新进入流程。

## 外部计算和交付

`--results` 接收同时含 opt、gas、water 三组同名日志和 FCH/FCHK 的目录。已获得离子计算结果时可在 `all` 或 `fd` 后提供 `--plus Nplus.log Nplus.fchk --minus Nminus.log Nminus.fchk`，此时省略 `--execute`。不提供外部文件时默认校验 `live-gaussian/gaussian` 中各阶段的完整记录、GJF 摘要及优化检查点依赖。

- `live-dft/summary.json` 汇总能量、频率、轨道能隙、ESP 极值、有限差分积分、警告和各证据文件。状态 REVIEW 需要查看警告，尤其关注负的垂直电子亲和能、电子密度积分偏差和轨道接近简并。
- `plots/` 提供同视角、同缩放的单图和四套组合图。PNG 和 PDF 使用实际格点与表面采样，气相原子框架叠加在轨道和反应性等值面上。图示颜色沿用各面板图例，电势以红色表示负值、蓝色表示正值，各相单独标尺。VMD 脚本保存在 `fields`、`fd` 和 `esp/analysis` 的对应目录中。可通过 `--vmd` 指定可执行文件额外渲染。
- `condensed/parameters.csv`、`fd/fd-atoms.csv` 和 `charges/analysis/trace.csv` 使用同一参考原子编号。Δf 为 f⁺ 减 f⁻。这些电子指标描述孤立 R 参考分子的反应趋势，不可当作结合自由能或两个对映体各自的蛋白环境量化结果。

工作区可用 `python -B -X utf8 live-tests/dft/test_offline.py` 回放已有小体系和 Vina 样例。该回归不启动 Gaussian、Multiwfn 或分子动力学。
