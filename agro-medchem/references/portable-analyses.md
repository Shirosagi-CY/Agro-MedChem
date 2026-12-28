# 独立统计、绘图和构效分析

学生在工作台打开自己的课题后，直接通过课题助手提出需求。抑制率统计、EC50 拟合、绘图和构效分析共用课题中的文件。一般无需进入终端。下列步骤供管理员部署，命令行示例仅用于独立演示或测试。

## 运行条件

推荐使用[独立安装器](setup-runtime.md)。它会安装本模块用到的公开依赖。已有 Python 环境并且只补 Node 依赖时，在 PowerShell 中可单独执行以下命令。

```powershell
npm.cmd install --prefix "$HOME/.agro-medchem/runtime" --no-fund --no-audit --ignore-scripts --save-exact exceljs@4.4.0 jszip@3.10.1 "@napi-rs/canvas@1.2.1"
```

Linux 和 WSL 可在各自的终端中安装。

```bash
npm install --prefix "$HOME/.agro-medchem/runtime" --no-fund --no-audit --ignore-scripts --save-exact exceljs@4.4.0 jszip@3.10.1 @napi-rs/canvas@1.2.1
```

需要 Node.js，建议使用 22 或 24。构效分析还需要 RDKit，按需启用 xTB。工作簿读写无需安装 Microsoft Excel 或 Codex。项目使用 npm 中的 ExcelJS 和 JSZip 读取、保存 XLSX，绘图使用 @napi-rs/canvas。部分间接依赖可能显示弃用提示，请先在专用目录中部署和测试，不要将 node_modules 混入工作库。

| 可选环境变量 | 作用 |
| --- | --- |
| ASSAY_BACKEND | 默认 auto，先检查已有 @oai/artifact-tool，未找到时自动选择 portable。指定 portable 强制独立模式，指定 artifact 使用原工作区后端 |
| ASSAY_MODULES | 指向已安装模块的 node_modules 绝对路径。默认检查用户目录下的 .agro-medchem/runtime/node_modules、技能安装位置和 Node 随附依赖 |
| SAR_NODE | 给工作台和 Python 构效分析指定 node 可执行文件的绝对路径 |
| ARIAL_REGULAR、ARIAL_BOLD | 系统没有 Arial 时，分别指定已获授权的常规和粗体字体绝对路径 |
| ASSAY_PREVIEW | 命令行额外输出工作簿缩略图和核对文本的目录，仅用于调试。工作台会隔离该变量 |

建议在启动工作台前完成配置。字体无法加载时公开绘图程序会提示修复。无需绘图的统计和表格导出可以单独运行。Linux 上的中文工作簿缩略图建议安装可用的中文字体。缩略图近似呈现列宽、合并单元格和字体，Excel 中的自动换行与条件格式显示可能略有差异。

## 独立试算

在技能根目录运行。每次选择新文件名，避免覆盖其他结果。以下示例使用自带模拟数据。

```text
node scripts/assays/assay.mjs template test-blank.xlsx 2 8
node scripts/assays/assay.mjs demo test-filled.xlsx
node scripts/assays/assay.mjs analyze test-report.xlsx test-filled.xlsx --plots
node scripts/assays/assay.mjs detailed-demo test-detailed.xlsx
node scripts/assays/ec50.mjs template test-ec50.xlsx 2 8
```

打开 test-report.xlsx 核对两组 CK 与六条处理记录。输出目录 test-report-figures 包含离线预览、SVG、PNG 及统计数据。若只需要表格，省略 --plots。

在 test-ec50.xlsx 中按列填写原始抑制率，另存为 filled-ec50.xlsx。两种方法都可用同一份原始数据，结果分别保存。

```text
node scripts/assays/ec50.mjs fit result-linear.xlsx filled-ec50.xlsx --method=linear --plots
node scripts/assays/ec50.mjs fit result-4pl.xlsx filled-ec50.xlsx --method=sigmoid --plots
```

两种拟合均给出可计算的 95% 置信区间和 R²。按未舍入的 R² 分级，低于 0.90 提示慎重使用，低于 0.80 强烈建议补充实验数据或重新确认。没有有效区间时保留 n.a. 和相应提示。导入已有 Prism 汇总可转换单位对应的对数浓度，无法用汇总反推原始点。

## 保留工作簿与计算依据

- 两种后端共用原来的统计与拟合算法。独立后端把原始读数复算出的值和生成的 Excel 公式一起保存，导出后重新读回检查。Excel 打开时重新计算公式。
- 原始输入区拒绝公式。独立后端不执行导入文件中的公式。手改线性数据后可用 Excel 重新计算，修改 4PL 数据后需再次运行拟合。
- 论文结果、图和构效分析均可从原始输入重新生成。抑制率负值在统计中保留，作图时的显示限制不会改变构效分析数据。
- 支持既有工作区输出的带前缀 XLSX 和常见编辑器另存的 XLSX。导入旧格式时只在内存中处理 XML 命名空间和表格引用，保持原文件不变。
- 独立命令行产生常规文件。多人共用机器时请通过工作台处理真实课题资料，以便保持账号和课题边界。

详细用法见[抑制率](assays.md)、[EC50](ec50.md)、[实验图](assay-plots.md)、[计算数据组图](series-plots.md)和[构效分析](sar.md)。
