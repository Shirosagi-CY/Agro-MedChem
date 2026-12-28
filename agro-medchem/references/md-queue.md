# 已有 GROMACS TPR 的串行队列

```text
python -B -X utf8 "<skill>/scripts/md_queue.py" add "A.tpr" "B.tpr"
python -B -X utf8 "<skill>/scripts/md_queue.py" list
python -B -X utf8 "<skill>/scripts/md_queue.py" work --threads 4 --nb auto
```

- 默认数据目录为当前用户主目录下的 `.agro-medchem/md`。可在子命令之前加 `--queue "项目队列目录"` 选择另一个本地目录。所有操作使用相同路径。一个用户只有一个活动执行器。避免在网络盘共享 SQLite 和文件锁。
- `add` 记录已有非空 TPR 的绝对路径和 SHA-256，按输入顺序追加，不自行启动。允许显式重复入队。使用 `list` 先检查记录，避免重复提交。仅传入可独立运行的 TPR，不支持外部表格依赖、已有检查点续算或 MPI 集群调度。
- `work` 按 ID 顺序执行直至队列为空。`--one` 只执行下一项。程序可用 `--gmx` 指定，短程非键计算可选 `--nb auto|cpu|gpu`。每项运行前复制 TPR 并比对摘要，独立保存命令、控制台输出和所有模拟文件。运行时保持当前执行器进程。P0 不设置需常驻的后台服务。
- 执行失败将记录原因并继续下一项。进程退出码为 0 且生成非空日志、能量和坐标文件才记为 finished。此状态只说明命令完成，模拟是否达标还需检查日志与轨迹。
- 中断留下 running 时，先检查对应工作目录、日志及进程。确定 mdrun 已停止后使用 `mark-stopped 作业编号 --confirmed-stopped` 标记，再运行剩余任务。不要对仍在运行的任务解除状态。新入队会从 TPR 重新开始。
