# Agro-MedChem

Research workbench and agent skill for agrochemical and medicinal chemistry. Licensed under [AGPL-3.0-only](LICENSE).

面向农药化学与药物化学课题组的本地桌面工作台与 Agent Skill。学生在各自课题中录入数据、核对统计结果、登记化合物并归档图表。教师可查阅进展与已提交的资料。

**v2.2.0**　[版本下载](https://github.com/Shirosagi-CY/Agro-MedChem/releases) · [师生操作手册 PDF](docs/Agro-MedChem-2.2-Manual-zh.pdf) · [安装环境](agro-medchem/references/setup-runtime.md) · [本版变化](CHANGELOG.md) · [Skill 入口](agro-medchem/SKILL.md)

![演示课题中的原始直径、按编号分组和拟合预览](screens/sigmoid.png)

## 第一次使用

1. 在仓库的 **Releases** 中下载 `Lab-22.zip` 并完整解压。已克隆仓库时可以直接从仓库根目录开始。打开 `index.html` 可查看六步离线图解。
2. Windows 双击 `Start-Lab.cmd`。Linux 或带图形桌面的 WSL 在根目录运行 `sh start-lab.sh`。启动器默认检查本机环境，不会自动安装软件。
3. 如需配置，准备 Python 3.11 或 3.12、Node.js 22 或 24 与 npm。在项目根目录按需运行下列命令。Linux 请将 `python` 改为 `python3`。
4. 由教师首次建库、邀请学生。学生注册并登录，进入本人课题，打开「实验数据 → 模拟示例 → EC50 · 直径」，选 A1 后点击「拟合」。正式记录请另选「新建」。

```powershell
python -B -X utf8 agro-medchem/scripts/lab/setup_runtime.py
python -B -X utf8 agro-medchem/scripts/lab/setup_runtime.py --install --rdkit
python -B -X utf8 agro-medchem/scripts/lab/setup_runtime.py --launch
```

第二行会安装基础组件和 RDKit。仅用基础功能可以省去 `--rdkit`。运行环境、应用工作库和项目文件应分开保存。已有工作库请在升级前先[离线备份](agro-medchem/references/lab.md)。

## 常用入口

| 需要做什么 | 从这里开始 |
|---|---|
| 直接录入、从 Excel 粘贴、按真菌分区、比较版本 | [实验数据](agro-medchem/references/data-grid.md) |
| 根据直径计算抑制率，核对 EC50 与区间 | [工作簿和拟合](agro-medchem/references/ec50-diameter.md) |
| 登记真菌图签、蛋白质显示名和化合物别名 | [课题名称管理](agro-medchem/references/fungus-plots.md) |
| 查看 SMILES 结构卡和分子量 | [化合物与编号](agro-medchem/references/compound-cards.md) |
| 选择颜色、误差棒和展示项目 | [统计图选项](agro-medchem/references/assay-plots.md) |
| 核对需要的本地科学程序、参数与审批 | [计算工具说明](agro-medchem/references/science-tools.md) |
| 设置本机宿主或导出外部 Agent 模块 | [宿主配置](agro-medchem/references/host-agent.md) · [迁移](agro-medchem/references/agent-portability.md) |

## 版本和数据边界

- `agro-medchem/` 包含工作台和 Skill 的实现。根目录启动脚本会调用这里的程序。只安装 Skill 可下载 `agro-medchem-2.2.zip`。
- `screens/` 和 `examples/` 包含演示界面、空表与模拟数据。示例读数和名称仅用于试操作。工作台内支持拟合预览，完整绘图设置另有离线图页。
- 当前发布版在 Windows 做了桌面和打包测试。Linux 与 WSL 有适配入口，尚未完成本版原生端到端验证。安装包不含 Python、Node.js、字体、宿主账号及第三方科学程序。外部程序需按相应条款自行准备。
- 工作库默认位于 `~/AgroMedChem-Lab`。请勿将工作库、真实实验记录、课题对话、备份、密钥、模型配置或计算结果提交到仓库。使用宿主模型前请核对其数据处理范围。

## 开源许可

Copyright © 2026 Agro MedChem contributors

除另有说明外，本项目的原创内容（包括工作台、Skill 和配套脚本）采用 **GNU Affero General Public License 第 3 版**（`AGPL-3.0-only`）。许可全文见 [LICENSE](LICENSE)。程序按现状提供，不附带担保。

- 可以按许可使用、修改和再分发。分发时请保留版权及许可声明，并按许可要求提供对应源码。
- 如果修改后的程序支持通过网络与用户交互，请按第 13 条向这些用户显著提供免费获取相应版本源码的途径。
- 许可适用于项目本身。使用者录入的实验数据、课题对话和计算结果不会仅因使用本软件而自动公开或按本许可授权。

[源码仓库](https://github.com/Shirosagi-CY/Agro-MedChem) · [版本标签](https://github.com/Shirosagi-CY/Agro-MedChem/tags) · [第三方软件说明](THIRD_PARTY_NOTICES.md)
