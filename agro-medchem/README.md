# Agro MedChem 2.2.0

学生进入一个课题即可使用对话、统计、绘图、结构和模拟工具。工作台使用同一个宿主 Agent 的登录与默认模型。模型服务的选择、密钥和额度由宿主管理。旧工作库升级前先按[备份说明](references/lab.md)核查完整副本。

## 直接开始

Windows 双击 Start-Lab.cmd。Linux 或带图形环境的 WSL 执行 sh start-lab.sh。没有已配置环境时先按[独立安装](references/setup-runtime.md)准备依赖。启动器默认只检查环境，不会安装软件。请勿在程序文件夹里创建工作库。

1. 教师建库并邀请成员。学生注册、登录后进入本人课题。
2. 在「实验数据」新建初筛或 EC50 数据，也可直接选「模拟示例」试用。按真菌分区填写或从 Excel 粘贴原始数据。点击「核对明细」，需要 EC50 时选择方法并拟合，点击「分析并归档」生成结果。原有「EC50 分析」仍可处理整份工作簿。
3. 在「任务队列」核对需要批准的作业。结果自动归档。点击「最近结果」或「解读结果」，必要时从「资料与结果」整批导出。
4. 不需要模型时直接使用「工具目录」。旧版手动交接功能只为兼容历史任务保留。

在「化合物」登记编号和 SMILES，在课题表格、记录与关联图中悬停或点击编号查看结构和平均分子量。绘图可在工具目录选 `plots.draw` 调整配色和方向。专用动力学装配入口 `p2.live_md.assemble` 可以选择标准或简化平衡路线。打开设置窗口不会运行模拟。

## 查阅

- [单元格操作、分区、草稿与历史版本](references/data-grid.md)
- [真菌标签、化合物别名和蛋白质名称](references/fungus-plots.md)
- [编辑器的读写与统计接口](references/editor-engine.md)
- [直径录入、抑制率核对、单组与批量 EC50](references/ec50-diameter.md)
- [化合物结构卡及表格快览](references/compound-cards.md)
- [图形预览、配色与导出](references/assay-plots.md)

- [登录、项目隔离、任务恢复与迁移](references/lab.md)
- [宿主 Agent 检测与会话权限](references/host-agent.md)
- [受控工具、参数与科学程序](references/science-tools.md)
- [独立统计与科研绘图](references/portable-analyses.md)
- [为其他 Agent 导出模块与 MCP](references/agent-portability.md)
- [完整技能索引](SKILL.md)

已归档表示执行器完成了文件写入。请继续核验报告中的数据质量、预演标签和专业复核项。角色隔离适用于程序内操作。保护实际工作库、明文导出、临时计算目录和模型服务账号需要相应的操作系统与宿主管理措施。

## 开源许可

Copyright © 2026 Agro MedChem contributors

除另有说明外，Agro MedChem 的原创内容采用 GNU Affero General Public License 第 3 版（`AGPL-3.0-only`），不附带担保。分发时请保留声明并按许可提供对应源码。若修改后的程序支持网络交互，请按第 13 条向远程用户显著提供免费获取对应源码的途径。

请在独立 Skill 包或完整仓库的根目录查看 `LICENSE` 和 `THIRD_PARTY_NOTICES.md`。第三方软件各自适用其许可。可在[源码仓库](https://github.com/Shirosagi-CY/Agro-MedChem)按版本标签查阅代码与许可全文。使用本程序不会自动公开个人课题数据。
