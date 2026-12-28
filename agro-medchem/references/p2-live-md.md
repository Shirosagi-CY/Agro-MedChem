# 3ABV 与 R-Pyd、S-Pyd 的正式 MD

`scripts/p2/live_md.py` 是针对本项目的独立执行入口。需要 Python 3.9 或更高版本、RDKit、NumPy、SciPy、GROMACS 和上游 P1 完整归档。旧预演流程保留原有禁运行标记，不复用其坐标、占位电荷、模拟日志、TPR 或 CPT。新版只复用通过固定 SHA-256 检查的 P2.4.5 蛋白和 P2.2.2 配体参数表。更换蛋白、分子、原子顺序或参数库时，先重新验证对应模板。

## 准备与核对

以下示例从项目根目录运行。Windows 可将 `python` 和 `gmx` 换成可执行文件完整路径。已有 `live-tests/md/assets` 时跳过打包。若需另行打包，用 `--ff` 指向原始 GROMACS 2020.6 安装中的 `amber99sb-ildn.ff`。仅复制所需组件及其原始出处，Windows 和 Linux 使用同一参数版本。务必二进制传输，不改动换行符。

```sh
python -B agro-medchem/scripts/p2/live_md.py pack --ff /path/to/amber99sb-ildn.ff --out live-tests/md/assets
python -B agro-medchem/scripts/p2/live_md.py inspect --assets live-tests/md/assets --job live-pose/qm --out live-mapping.json
python -B agro-medchem/scripts/p2/live_md.py assemble --assets live-tests/md/assets --job live-pose/qm --analysis live-dft/charges --out live-md --gmx gmx
```

- `inspect` 读取已确认的 Vina 全氢姿势和原子双射。检查 42 行原子、键级、1–4 邻接、C13 的 R/S 标记、所有四配位中心的局部有向体积及 C9 上 H28/H29。分别报告新姿势与受体的最近接触、N7 和 N8 面外距离。检查早于 DFT 完成时，仅提供几何证据。
- `assemble` 重新检查 P1.5.2 两相计算记录、量化输入与波函数的哈希、Multiwfn 原生拟合日志、CH2 解除等价及两相等价组、相电荷和逐原子 RESP2(0.5) 混合值。R-Pyd 原子映射到 S-Pyd 后逐行写入，禁止二次置换。两种姿势各自平移到同一十二面体盒，保留原始 SDF 和平移向量。预编译仅生成零步 TPR。
- 模式 B 保留 B/C/D 链、479 个残基和 7548 个受体原子。该水溶液近似省略了 A 链、辅因子、金属和膜。12 个 His 选 HIE，18 个 Cys 选中性含氢形式。蛋白总电荷 +9 e。各配体局部 1–42 对应全局 7549–7590，H28 和 H29 对应 7576、7577，具体 R 参考行见各自 `charge-map.csv`。GRO 第 100000 行后显示序号回卷，以行序为准。
- AMBER99SB-ILDN 与 SPC/E，GAFF 2.2.30。1–4 Lennard-Jones 缩放 0.5，电荷缩放 5/6。配体含 87 对 1–4 相互作用及 11 项 improper。C1/C2/C6 使用原库。N7 的 24-6-7-4 为估计的周期项，180°、周期 2、4.6024 kJ/mol。N8 缺乏可靠直接参数，暂不补入显式 improper。两项尚无面外扫描验证。审阅时结合 `assets/gaff/sites.csv`、`order-sensitivity.csv` 及新构象面外距离，保留模型局限。
- 盒边长 11.814 nm，最小边界余量 1.2 nm。逐分子去除周期边界和溶质附近的严重重叠水，替换水生成 108 Na⁺、117 Cl⁻，其中 9 个 Cl⁻ 中和受体。按初始盒体积得到约 0.153814 mol/L NaCl，目标为 0.154 mol/L。两分子使用同一盒形及加盐种子 243。水分子数量按实际结构记录。
- `evidence.json` 保存各分子坐标证据、协议、输入校验、拓扑回读和逐氢信息。检查 `force_field`、`N7`、`N8`、`simplified_model`、`protonation`、`geometry`、`charge_mapping` 七项，在 `review-template.json` 的独立副本填写真实审核者和理由，批准项设 `decision` 为 `approved`。缺项、重复键、未批准或证据变动将停止。保留既有审核文件。

## 分阶段运行

`assemble` 默认 `--route standard --barostat auto --seed 20261225`。两套初速种子相差 10，首次 NVT 才生成速度。能量最小化用最速下降，力常数单位为 kJ mol⁻¹ nm⁻²，最大力阈值单位为 kJ mol⁻¹ nm⁻¹。

| 阶段 | 长度或上限 | 蛋白位置约束 | 配体位置约束 | 判据或控压 |
|---|---|---|---|---|
| EM1 | 10000 步 | 重原子 1000 | 重原子 1000 | Fmax ≤ 1000 |
| EM2 | 15000 步 | N、CA、C 250 | 重原子 500 | Fmax ≤ 500 |
| EM3 | 25000 步 | 无 | 无 | Fmax ≤ 250 |
| NVT | 100 ps | 重原子 1000 | 重原子 1000 | 定容 |
| NPT1 | 200 ps | N、CA、C 250 | 重原子 500 | 早期控压，τ 2 ps |
| NPT2 | 200 ps | CA 100 | 重原子 100 | 早期控压，τ 2 ps |
| NPT3 | 500 ps | 无 | 无 | Parrinello–Rahman，τ 5 ps |
| prod | 100 ns | 无 | 无 | Parrinello–Rahman，τ 5 ps |

`--route short` 保留 100 ps NVT，替换三段 NPT 为 100 ps 无约束 NPT。早期控压自动选项在旧版采用 Berendsen，2022 及以后采用 C-rescale，以适配新版静态编译。可显式设为 `--barostat Berendsen` 或 `--barostat C-rescale`。不以忽略警告的方式强制通过编译。

动力学步长 2 fs，LINCS 约束含氢键长，PME 静电和 1 nm 截断，V-rescale 分别控温 Protein_LIG 与 Water_and_ions 至 300 K，NPT 目标 1 bar。每段单独生成 TPR，使用上一段末帧和动力学 CPT，逐项核对坐标、速度及盒矩阵。生产期记录能量每 1 ps、全体系 XTC 每 10 ps。

```sh
python -B agro-medchem/scripts/p2/live_md.py run --root live-md --review review.json --gmx gmx --gpu gpu --gpu-id 0 --threads 6 --execute
python -B agro-medchem/scripts/p2/live_md.py status --root live-md
```

`--gpu auto` 交给 GROMACS 调度，显式 `--gpu gpu` 需要 CUDA 构建，`--gpu cpu` 走 CPU 路径。可添加 `--em3-cpu` 仅让两体系的第三段最小化使用 `-nb cpu -pme cpu -reprod`，平衡和生产阶段仍按 GPU 选项运行。出现单精度平台而最大力未达标时，应保留原始输出、定位最大力原子并复查其结构和邻近接触。以相同 TPR 独立复验后需核对输入摘要、命令、最大力及端点，禁止把精度停止提示直接当成收敛。单 MPI rank，禁用绑核，同一目录只允许一个工作进程，R-Pyd 后 S-Pyd。可用 `--until em3` 等限制到指定阶段。继续已启动队列需在原命令附加 `--resume`，使用原审核文件、编译版本和 TPR，已有验收结果逐文件核对。只接受同阶段的真实中途 CPT，使用 `-cpi` 和 `-append`，由 GROMACS 复核输出校验和。已完成的阶段不重复启动。异常时保留 `events.jsonl`、`*.stdout`、日志和检查点。缺失、截断或跨阶段检查点不会自动续跑。

查询 `status` 会拒绝带合成或预演标志的批次，校验正式审核和原始输入，并复算已验收阶段的文件摘要。检查大型 XTC 时需要读取整个文件，可先跟踪 `events.jsonl` 中的阶段和异常事件。只有存在相应验收文件、身份和摘要匹配时才返回 VERIFIED。

遇到温度块间差异先复核原始时序。受约束中间段的提示和末段的阻断条件见[阶段质量指南](p2-live-quality.md)，不能用某个中间段的复核规则放行最终平衡或生产结果。阶段末检查 EM 最大力、数值异常、温度组、后半程密度和体积漂移、压力区间、末帧手性和全氢顺序。压力的五块标准误仅用于诊断，不能直接作为独立重复的统计误差。通过这些检查未必达到统计收敛，解离与构象变化留给轨迹分析。每阶段 `*-pass.json` 记录验收和文件摘要，只有 `prod-pass.json` 可供完整生产交接。

## 分析交接和测试

```sh
python -B agro-medchem/scripts/p2/live_md.py extract --root live-md --member R-Pyd --gmx gmx --out live-raw/R-Pyd
python -B agro-medchem/scripts/p2/live_md.py extract --root live-md --member S-Pyd --gmx gmx --out live-raw/S-Pyd
python -B live-tests/md/test_live_md.py
python -B live-tests/md/static_test.py --job live-pose/qm --gmx gmx --both
```

XTC 用 `gmx check` 解码，并逐帧核对时间、步号、盒矩阵、压缩精度和完整字节跨度。重复、漏帧、截断和时间错位均阻断交接。每个 `handoff.json` 记录生产验收文件哈希、轨迹摘要和逐文件哈希。导出 `solute.xtc`、`solute.tpr`、终点 `solute.gro`、起点 `complex.gro`、`complex.top`、全部配套 ITP、原始 `pose.sdf` 及映射表。仅选 Protein_LIG 的 7590 个全氢原子，不在导出阶段做 PBC 修复或拟合。标准路线 1000 至 101000 ps，短路线 200 至 100200 ps，均包含起点和终点共 10001 帧。

工作区内另有 `python -B live-tests/amber/test_live_charges.py --root live-md --gmx /path/to/gmx --parmed-dir tools/parmed-4.3.1 --out preflight-amber`。此检查取已装盒体系的真实 RESP2 电荷，在独立目录编译零步 TPR 并回读两成员的 PB 和 GB 拓扑，输出均标记为预演，正式计算仍需从生产模拟交接重新转换。

单元测试用临时数据验证审核、H28/H29、队列互斥、恢复及异常轨迹判定。`static_test.py` 在临时目录以人工电荷标志交叉检查编号和静态编译，所有 TPR 为零步。该测试不会启动真实动力学，不产生可用于生产的审核材料。
