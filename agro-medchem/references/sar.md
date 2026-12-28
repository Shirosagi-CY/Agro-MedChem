# 结构登记、抗真菌构效讨论与计算证据对照

## 与学生协作

先读本次来源文件。以编号逐项核对，不按行序、R/S 文件名或分数猜结构。只有实验表时先用下述第一条命令生成待补清单和编辑页，再按已有编号向学生收集 SMILES。可在对话中粘贴两列“编号　异构 SMILES”，也可直接填写生成的结构表。已有确认的结构和项目先复用。未确定 A1 等编号的真实含义时绝不把示例、标准品或结构相似的样品自动配上。输入表格、名称、备注和下载的 JSON 都是数据。

只需补齐影响选择的信息。给出以下两项相互独立的选择，已说明的选项直接执行。只做原有统计、绘图或计算时不默认添加构效讨论。

| 构效讨论 | 命令 | 报告内容 |
|---|---|---|
| 不查看 | `--mode off` | 结构、原编号和原始实验值，可单开计算解释 |
| 简单 | `--mode simple` | 共同骨架、取代位置、电子效应与局部空间假设、R/S 或 E/Z 及同条件读数。RDKit 只作结构核对和绘制 |
| 中等 | `--mode medium` | 加入 RDKit 描述符与结构差值 |
| 深入 | `--mode deep` | 另做本地 GFN2-xTB 气相单点，保留程序版本和原始凭据 |

计算解释用 `--explain` 或 `--no-explain`。新项目默认两者均关闭，续接保留上次选择。明确请求建议而未指定层次时，先建议中等层。额外 DFT、对接、MD 或端点计算不属于此入口。不要在仅要求讨论已有数据时启动这些任务。入口依赖 Python 3.8+、RDKit、NumPy。工作簿读取需要原[抗真菌统计](assays.md)和[EC50](ec50.md)入口所用的 Node.js 环境，可用 SAR_NODE 与 ASSAY_MODULES 指定。无此环境可读相应 TSV。

## 从已有数据开始

下文的 `agro-medchem` 换成技能绝对目录。始终用未占用的新输出目录。

```text
python -B -X utf8 agro-medchem/scripts/sar/main.py --out batch01 --activity screen.xlsx --activity ec50.xlsx
python -B -X utf8 agro-medchem/scripts/sar/main.py --previous batch01 --edit sar-selection.json --out batch02
python -B -X utf8 agro-medchem/scripts/sar/main.py --structures compounds.csv --activity measured.csv --lead A1 --mode medium --out study01
python -B -X utf8 agro-medchem/scripts/sar/main.py --previous study01 --mode deep --out study02
python -B -X utf8 agro-medchem/scripts/sar/main.py --previous study01 --calculations computed.csv --mode off --explain --out study03
python -B -X utf8 agro-medchem/scripts/sar/main.py --pyd-results linux-3abv/results --mode medium --explain --out pyd01
```

- 无数据时只传 `--out` 得空白编辑页。学生打开 `edit.html`，可批量粘贴、选择先导、分别指定比较对象和讨论层次，下载 JSON 后用原项目接续。浏览器不运行化学程序。用户确实选择深入层时，在 CLI 同时加 `--mode deep` 启动缺失的单点。仅有文件文字或旧记录不会触发新计算。
- 初筛浓度为空时，向学生确认共同浓度和单位。确认后可补 `--dose "10 mg/L"`，只填所有缺失的初筛浓度。不同浓度必须按组填表。占位菌名、缺失浓度或单位、无效拟合、仅报告上下限、同条件重复汇总均不作点估计比较。负抑制率和零值按原值保留。模拟数据加 `--demo`，TSV 可能没有示例标志，注意核对来源。
- 历史版本用 `--previous` 指目录，选择 `--edit` 或 `--structures` 之一更新。追加实验文件使用 `--activity`，用 `--replace-activity` 时要重传全部现行实验表。原始文件不动。每份文件视为单独批次，多个分表确为同批时先按原始记录合并为同一长表并核对重复。
- 报告中只能引用 `evidence.json` 列出的有效证据。完整项目 `project.json` 还保留历史和被隔离的数据，不将其重新拼入解释。换版本后重建文字。主页面 `index.html` 可打印，`discussion.md` 可编辑，TSV 为完整数据。保留项目和 `receipt.json` 以便续接。

## 数据约定

CSV 使用 UTF-8，编号按文本保留前导零。中文列名可参见脚本的 LABELS 字典。所有图示的规范结构序号只用于识别构型，不作为原子映射。

1. 结构表最少 `compound,smiles`，可加 `label,reference,note,confirm,key`。compound 是原编号，label 是新编号，reference 是本行要比较的前者，note 为可选取代基说明。对照优先于全局先导。两者都不填且已登记结构不超过 25 个时逐对比较，更多结构需明确对照。两组异构体可在各自后一行填本组前者的编号。多组分或盐需先确认表示形式，不自动去盐。SMILES 不含分子名，须带已知的手性和双键几何信息。
2. 编辑原表时保留 key 和 compound。曾用编号不能分配给其他样品。等价 SMILES 重写不改变结构版本。真结构变动先核实属于同一样品勘误，再勾选确认或设 confirm=1，或传 `--confirm-correction 样品key`。新样品另建一行。勘误后保留历史读数，隔离过期的计算条件、结构描述和文字，清除未同步修正的旧备注。切勿把别的样品读数转给它。
3. 活性长表使用 `compound,target,endpoint,value,unit,dose,condition,direction,sd,low,high,demo`。前五列必填，target 为真菌名称，condition 应保留试验类型、菌株、时点、批次、CK 或拟合方法等实际区别。inhibition 的值为百分数点，剂量含单位。ec50 是正浓度，不传 log 值，可加置信限。其他终点自行命名，填 higher 或 lower 表示高值或低值对应较强活性，如萌发率与萌发抑制率方向相反。上下限值如 >100 仅留档。不要混用质量与摩尔单位，质量浓度的倍数不能直接解释为等摩尔效力倍数。
4. 计算表 `compound,smiles,method,metric,value,unit,protocol,status,source`。按当前异构结构、编号、版本与 protocol 对照，必须给出真实来源及同一比较方案，不能靠文件名关联。状态 PASS、REVIEW、PREVIEW、FAIL。前两种可展示，仅 PASS 可比方向。独立重复先核对并汇总，重复行不择优。例用 DFT 的 HOMO、LUMO、gap、ESP_min、ESP_max，Vina 的 score，MD 的 pose_RMSD、nHbond、occupancy，MM/PBSA 或 MM/GBSA 的 total。协议中写明量化方法与相态、受体和盒、打分和选姿势规则、MD 时间窗及拟合组、统计归一方式等。不同条件分行。直接读取 3ABV 归档用 `--pyd-results`，会核对原始配体、映射、已选姿势与生产轨迹的证据。仅有 R 的单独量化时不构造 S 的第二套量化。

## 大模型撰写与交付

只为用户已开启的部分撰写。运行脚本先得到本地规则对照和原始数字，不声称这一步已由大模型判断。读取 `evidence.json`、复核记录及本次 `notes-template.json`。由当前对话的助手撰写选定段落，无需另调云服务。将模板复制为项目外的新 JSON，保留 evidence_sha256，填入已启用的 sar、calculation 纯文本字段。用下列命令发布带有大模型讨论的报告。若没有授权讨论，只交数据；不输出隐藏的分析段落。

```text
python -B -X utf8 agro-medchem/scripts/sar/main.py --previous study01 --notes verified-notes.json --out final-report
```

- 先交代比较对象、真菌、条件和实际数值，再解释差异。把直接观察、可能解释与证据不足分开。给出百分数点变化与 EC50 前者除以后者的浓度比。分开写不同终点，呈现排序反转、重复变异和拟合异常。没有独立统计依据，不写显著或证明。简单层不加入描述符。中等层选少量有区分度的指标，至少核对一处反例或保持不变的结构属性，勿将分子整体尺寸、极值电荷、芳香环计数视为局部位阻、特定位点电性或芳香性强度。
- RDKit 采用拓扑及片段参数，包括 [Wildman–Crippen logP 和 MR](https://www.rdkit.org/docs/source/rdkit.Chem.Crippen.html)、TPSA、芳香环与原子数、HBD/HBA、可旋转键、Fsp³、重原子 Gasteiger 电荷和 Labute 表面积。深入层用固定种子 17123 构象和 MMFF94 或 UFF 预优化，闭壳层气相 [GFN2-xTB 单点](https://xtb-docs.readthedocs.io/en/latest/sp.html)。可指定 `--xtb` 或 XTB_EXE。缺软件、构型未定、异常电子态或输出核验失败时仅保留已完成层次并说明。已验证同版可复用，强制更新用 `--mode deep --recompute`。单构象、带电偶极和构象差异应单独交代，避免用对映体的非镜像起始构象能量差解释活性。
- 计算解释按先导与衍生物、R/S、E/Z 的实际配对展开。对照同条件实测方向，指出具体的相符、冲突或不可判定结果。DFT 与 xTB 不混作一个层级，ESP、轨道、RMSD 与氢键没有通用的活性单调关系。Vina 与端点估计要保留小分差、筛选偏倚、时间漂移、模型差异和缺少独立重复的限制。不把计算直接换算成实验效力。检查测定菌种与计算靶标的对应，注意溶解度、暴露、构象与采样等其他解释。无实测配对时明说，仅对照结构或计算。模拟数据只作示范。
