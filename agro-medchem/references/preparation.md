# 预处理与质控参考

## 环境与输入

在 Windows 或 Linux 中使用同一套 Python 脚本，建议采用隔离环境。已验证的 Windows 组合为 Python 3.8.3、RDKit 2024.03.5、NumPy 1.24.4 和 Open Babel 3.1.1。新环境可用下列命令创建。已有可用环境时直接使用。若 obabel 未列入 PATH，可将环境变量 OBABEL 指向可执行文件。

```text
conda create -n agro-p0 -c conda-forge python=3.11 rdkit numpy openbabel
conda activate agro-p0
python -B -X utf8 "<skill>/scripts/p0.py" doctor
```

| 来源 | 读取方式 |
|---|---|
| MOL2、ML2 | 按 TRIPOS 记录拆分。验证编号、原子与键计数、键端点、坐标与电荷。原子编号须从 1 连续递增，非连续编号转待复核，避免跨工具误配。优先 RDKit 读取，必要时用 Open Babel 辅助读取 |
| GJF、GJC、GAU、COM | 单步 Gaussian 输入，支持 Å 单位笛卡尔坐标、元素或原子序数和标准连接表。Open Babel 的 GJF 接口仅用于写出。缺连接表时 RDKit 按输入净电荷推断键，列为 REVIEW。非单重态、约束、分片、ONIOM、Z 矩阵、Bohr 和多步输入需要另行处理 |
| MOL、SDF、SD | 逐结构读取，支持多记录 SDF。输出为结构工作副本，原始 SDF 数据字段另留在源文件 |
| SMI、SMILES、CAN | 每行一个 SMILES，可追加空格和名称。# 开头的行视为注释。命令行可重复指定 `--smiles "SMILES 名称"` |
| CSV | 需要 smiles 列，忽略大小写。可选 id、name、compound_id、编号或名称列。无 smiles 列的 CSV 跳过 |
| XYZ、PDB | 单个中性 XYZ 或仅含 HETATM 的单个配体 PDB。键级和电荷需要复核，默认不进入 ready |

文件优先按 UTF-8（可带 BOM）读取，也尝试 GB18030。默认按文件名保留单分子主名，多记录使用编号或原有记录名。重名加格式、序号，清理跨平台不可用字符。SMILES 的原子顺序按解析顺序记录。递归扫描跳过已标识的输出目录。输入清单记录的是按记录拆分、统一换行后文本的 SHA-256，源文件保留原样。

## 质控及解释

- 解析、价态和连通性检查在力场之前。多片段、自由基、未知元素、不合理坐标等不会自动去盐或调整电荷。已有显式氢保留，缺氢时补在原始原子之后。该过程不等同于按指定 pH 预测质子化。
- 缺少三维坐标时用 ETKDGv3 生成一个初始构象，默认种子 20261225，可用 `--seed` 调整。只做单构象局部预优化。未明确的立体中心或双键标为 REVIEW，所生成构型只供核对。
- 用 RDKit 构建 MMFF94，自动模式缺参数时尝试 UFF。固定参数可选 `--ff MMFF94`、`--ff MMFF94s` 或 `--ff UFF`。默认 `--max-iters 1000`。能量单位 kcal/mol，未收敛、非有限值或明显升能时停止该记录。该能量用于同一分子同一力场内检查预优化。
- 对三维坐标检查所有原子间距。以两原子共价半径之和为基准，小于 0.65 倍或成键距离大于 1.40 倍时列入复核。它是粗筛规则，特殊体系需专业判断。
- 逐项比较原子元素与序号、形式电荷、键图、异构 SMILES 和手性。优化后用 Open Babel 执行导出，再回读结果。MOL2、SDF、GJF 校验结构、手性和逐行坐标，PDB、XYZ 仅验证元素与坐标，SMILES 仅核验结构与立体信息。无损核对失败时隔离整条记录。
- MOL2 原子表未扩展时沿用原子名、类型和原始电荷列，只替换 XYZ。其余情况生成新 MOL2，部分电荷不作为 RESP2。GJF 输出为 `# geom=connectivity` 几何草稿，不继承原作业的路由、检查点或附加参数。GJF 仅保存总电荷，回读导出文件时使用源分子的逐原子形式电荷并核对总电荷、成键与原子顺序。
- 描述符采用 RDKit 的 MolWt、Crippen MolLogP、氢键受体/供体、TPSA 和可旋转键。五规则超限按 MW > 500、logP > 5、HBD > 5、HBA > 10 计数。用于性质汇总，不按此剔除农药。
- `records/<名称>.json` 包含原子映射（从 1 开始，新加氢的源编号为空）、质检、Open Babel 日志与输出摘要。`run.json` 是汇总，`.agro-medchem-run.json` 保存环境和输入参数。退出码 0 表示全部通过，1 表示有异常记录，2 表示调用或环境有问题。

实现依据见 [RDKit 力场接口](https://www.rdkit.org/docs/source/rdkit.Chem.rdForceFieldHelpers.html)、[RDKit 成键推断](https://www.rdkit.org/docs/source/rdkit.Chem.rdDetermineBonds.html)和 [Open Babel 格式转换](https://openbabel.org/docs/Command-line_tools/babel.html)。
