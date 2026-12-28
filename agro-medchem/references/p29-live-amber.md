# 正式轨迹的 Amber 拓扑转换与验收

`scripts/p2/amber_live_energy.py` 接受 `live_md.py extract` 导出的单个 R-Pyd 或 S-Pyd 目录。每次生成两套独立的 Amber PRMTOP，并逐项回读。此步骤仅处理力场、拓扑和编号，尚未计算结合自由能。

## 输入

使用与正式计算匹配的 100 ns 交接。必要的文件包括 `handoff.json`、`md-evidence.json`、`md-review.json`、`production-acceptance.json`、`production-topology.txt.gz`、`expanded.top`、`solute.xtc` 及配套坐标、ITP、原子映射和姿势文件。保留目录原貌，在另一个新目录写入转换结果。

`production-topology.txt.gz` 保存正式全体系 `prod.tpr` 的 GROMACS dump 分子块。删减后的 `solute.tpr` 可能合并分子边界，不用它重建参数。`expanded.top` 是同一力场和电荷下无位置约束的预处理拓扑。通过正式 TPR 独立核对其中的物理相互作用。验收不依赖预演时的水分子数。

依赖 ParmEd 4.3.1 及正式 MD 入口使用的 Python 包。在 Windows、Linux、WSL 任选与当前 Python 匹配的 ParmEd 安装。若采用独立安装目录，`--parmed-dir` 或 `AGRO_PARMED_DIR` 指向含 `parmed` 包的父目录。既有 GROMACS dump 与拓扑均来自上游，此步不需要另行调用 gmx。

## 接口与输出

```sh
python -B agro-medchem/scripts/p2/amber_live_energy.py convert --src live-raw/R-Pyd --out live-amber/R-Pyd
python -B agro-medchem/scripts/p2/amber_live_energy.py convert --src live-raw/S-Pyd --out live-amber/S-Pyd
python -B agro-medchem/scripts/p2/amber_live_energy.py check --src live-raw/R-Pyd --model GB --com external/COM.prmtop --rec external/REC.prmtop --lig external/LIG.prmtop
```

Python 接口 `convert(src, out, parmed_dir=None)` 返回两层字典，外层键为 `PB`、`GB`，内层键为 `COM`、`REC`、`LIG`，值为对应的 Path。`check_existing(src, model, paths, parmed_dir=None)` 接受其中一组路径，或外部工具按相同键提交的三份拓扑。回读报告包含模型、成员、输入摘要、ParmEd 版本、逐组件统计和五个重点中心。出现不一致会报错并终止，不改动外部文件。

| 输出 | 内容 |
|---|---|
| `PB/{COM,REC,LIG}.prmtop` | mbondi_pb2 半径 |
| `GB/{COM,REC,LIG}.prmtop` | mbondi2 半径 |
| `solute-amber.top`、`type-alias.csv` | 不含溶剂的展开 TOP，17 个配体类型改为可逆的四字符内别名 |
| `atom-map.csv` | 全部 7590 行，含链、原残基、系统行、组分行、氢母原子、参考行、电荷和两套半径 |
| `pairs14.csv` | 全部有效 1–4、SCEE、SCNB、零势垒载体与 LJ 系数 |
| `improper-centers.csv` | C1、C2、C6、N7、N8 的顺序与参数处理 |
| `audit.json` | 六个 PRMTOP 回读结果、输入来源及输出文件 SHA-256 |

## 审核范围

1. 逐文件检查交接、七项审核与生产验收。检查全 10001 帧的时间和步号、CPT 终止步、原始 Vina 姿势哈希、C13 手性、全部氢母原子和 H28/H29 对应的 R 参考行。精确核对每个配体原子气相与水相电荷的十进制平均值。
2. 验证 AMBER99SB-ILDN 和 GAFF 2.2.30 的原子类型、质量、键、角、正常与 improper 扭转、排除表、LJ 全矩阵和有效 1–4。复合物包含 19974 对有效 1–4，配体包含 87 对。组分的 LJ 参数子矩阵只保留各自使用的类型，逐项对照全体系。
3. 保留 N7 估计项，N8 不添加显式项。独立配体的 C1 improper 在 Amber 负索引编码下需要整体倒序，不能任意重排外围原子。保留零势垒但承载有效 1–4 的正常扭转。
4. 对 PB、GB 分别检查逐原子 RADII 与 SCREEN。COM 7590 原子和 REC 7548 原子均为 +9 e，LIG 42 原子为中性。外部工具若截断或更改原子类型、重排原子、重设电荷、使用其他半径、丢失 1–4 或改变扭转，验收会失败。建议向外部工具提供已记录别名的 `solute-amber.top`，避免 `PYD_` 长前缀截断后发生碰撞。

### 氢与补建重原子的来源

分析表中的 parent_system 既可能记录氢的母原子，也可能指重原子补建所用的连接原子。正式 Amber atom-map.csv 将前者存为 parent_system，后者存为 construction_parent_system。两列不得重复填值。3ABV 的 B 链 Glu247 OC1（体系第 3835 行）是补建氧，连接到同残基 C（3834）。OC2（3836）来自 PDB。需从生产 TPR 的实际键、构建来源和原始残基三方确认，不能按编号位置推测。三个组分的 PRMTOP 不因侧表补充来源而修改电荷、名称或化学键。

## 隔离测试

```sh
python -B live-tests/amber/test_live_amber.py --fixtures P271-Windows/standard --both
```

测试直接从 P2.7.1 的两套零步归档构造临时参考参数，在临时目录写入含 PREVIEW 标记的六份 PRMTOP 并回读。额外检查 H28 数值被改动、PB 与 GB 拓扑混用、类型别名超长和预演材料误入正式入口。正式转换与外部验收入口都拒绝预演归档。测试通过仅验证程序与现有静态归档的相容性。
