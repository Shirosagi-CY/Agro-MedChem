# 独立安装与启动

工作台可以使用系统 Python 和 Node.js。它沿用已配置的宿主 Agent，安装器不创建模型设置、不接收 API 密钥。以下命令均在技能根目录执行，即包含 SKILL.md 和 scripts 的文件夹。

## 先检查

Windows 在 PowerShell 执行以下命令。

```powershell
python -B -X utf8 scripts/lab/setup_runtime.py
```

Linux 或 WSL 在终端中执行以下命令。

```bash
python3 -B -X utf8 scripts/lab/setup_runtime.py
```

默认检查不安装软件、不创建工作库。它尝试导入 Python 模块并读取版本，检查工作簿后端、PNG 编码、Arial 和图形会话。加 --json 可查看程序位置和机器可读结果。程序能在 PATH 中找到，只说明能定位到文件。检测不会运行 Gaussian、分子模拟、对接或其他科学任务。

如果检查通过，可以直接跳到“启动”。新环境建议使用 CPython 3.11 或 3.12、Node.js 22 或 24 和随附的 npm。Python 需要能创建 venv。Windows 的旧 Anaconda 可以继续用于已有工作台。为新环境安装依赖时请明确采用准备使用的 Python 可执行文件。

## 按需安装

只有加 --install 才会调用安装命令。选择一种配置，在受信任的账户下执行。Linux 和 WSL 将下面的 python 改成 python3。

```text
python -B -X utf8 scripts/lab/setup_runtime.py --install
python -B -X utf8 scripts/lab/setup_runtime.py --install --rdkit
python -B -X utf8 scripts/lab/setup_runtime.py --install --analysis
```

| 选择 | 包含内容 |
| --- | --- |
| 基础安装 | PyQt5、PyNaCl、psutil、openpyxl、ExcelJS、JSZip 和绘图组件 |
| --rdkit | 基础安装加 RDKit、NumPy，适合结构登记和构效分析 |
| --analysis | 上一档加 SciPy、Matplotlib、ReportLab、PyYAML，供需要这些库的计算分析与报告使用 |
| --python-only | 只处理所选 Python 依赖，跳过 npm 安装和 Node、字体强制验收 |
| --uv | 用已经安装的 uv 代替 pip 安装所选 Python 二进制包 |

安装需要能访问相应包源。下载超时时可以重试，或在已安装 uv 的电脑上使用 --install --uv --rdkit。安装器只接受预编译的 Python 包，并禁用 npm 安装脚本。如果某个平台没有匹配的包，请使用提供二进制包的 Python 版本和平台。Arial、Open Babel、xTB、Vina、GROMACS、Gaussian、Multiwfn、VMD、PyMOL 和宿主 Agent 需按课题另行准备。安装器不会代为下载这些程序和字体。

运行目录默认为系统用户主目录下的 .agro-medchem/runtime。Python 虚拟环境位于 venv，Node 依赖位于 node_modules。安装内容与账号、课题库分开。如果使用 --prefix 自定义运行目录，请指定专用的空目录，后续检查、更新和启动都传入同一路径。不要将学生可写的课题目录设为运行目录。

## 启动

```text
python -B -X utf8 scripts/lab/setup_runtime.py --launch
```

使用已有的专用库时，请在启动命令末尾加 --home "工作库完整路径"。--prefix 选择依赖目录，--home 选择实验室工作库。启动时优先使用前者下的独立 Python，未安装时使用当前解释器。账号初始化、学生登录和教师管理见[工作台说明](lab.md)。

在 Linux 和 WSL 中，请使用该环境自己的 Python、Node、npm、字体和运行目录。不要复用 Windows 的 venv 或 node_modules。没有图形会话时仍可运行命令行分析。启动桌面需可用的图形会话和 Qt 平台插件，WSL 可用 WSLg。先运行检查确认 display 状态，再启动界面。显示环境变量存在仍可能缺少系统图形库。

## 怎么判断准备完成

- 检查输出 xlsx portable 表示独立 Excel 后端可用。xlsx artifact 表示使用已有工作区后端。两者的使用方法相同。
- canvas 和 arial 均为 true 时可以使用原绘图程序。字体配置、单独部署 Node 依赖和常见错误见[独立统计与绘图](portable-analyses.md)。
- --json 中 checks_passed 表示所选依赖可用，desktop 单独表示可尝试启动桌面。缺少可选科学程序不会拦截其他工作。检测退出码 0 表示通过，1 表示仍有依赖未满足，2 表示参数或安装错误。
- 需要单独指定模块路径时可设置 ASSAY_MODULES，值为受信任的 node_modules 绝对路径。已有环境变量优先。切换环境前检查是否遗留 SAR_NODE、ASSAY_MODULES 或 ASSAY_BACKEND。

Windows 已在独立 CPython 3.12 环境中完成安装、图形窗口离屏启动及案例复算。Linux 和 WSL 仅验证了平台判断与路径分支，当前测试机未安装 WSL 发行版，尚未做原生环境实机验证。
