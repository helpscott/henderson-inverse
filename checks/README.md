# 64 项基础复算

本目录包含 64 个有限程序，附参考输出、一个逐行的硬杆候选表和统一入口。检查对象分为有限离散模型、可逐项核对的代数恒等式、数值例子与带严格余项的区间估计。每一项的数学范围由相应源码决定。

**边界。** 即使全部输出一致，仍需单独证明无限体积极限、解析邻域、算子可逆性、量词次序和作用势所属的函数空间。这里没有实现覆盖一般输入的无限层反演算法。

本目录的程序名和短码沿用早期研究记录。部分程序检查六篇主稿以外的变体，便于交叉复核。按本版篇次选择程序见[依赖与复算路线](../materials/Dependencies.md)。八项专项见[专项复算](../verification/README.md)。

## 从仓库根目录复跑

使用启用断言的 Python 3.11 或更新版本。参考输出来自 Python 3.12.16。快速组是标准库组的子集。

```sh
python3 checks/run.py smoke
python3 checks/run.py core --jobs 3
python3 checks/run.py all --list
```

| 组 | 数量 | 内容 |
|---|---:|---|
| `smoke` | 7 | 插入、标记、信息量、分箱、勘误和高斯展开的快速核对 |
| `core` | 55 | 仅用标准库，包括硬杆候选表的整数区间认证 |
| `arb` | 9 | 需要 python-flint，完整网格交叉复核还需要 NumPy |
| `all` | 64 | 标准库组与扩展组的并集 |

若要复跑扩展组，下面以 macOS 或 Linux 的独立环境为例。安装依赖需要本机有相应的软件包或可访问包索引。安装完成后各检查均可离线执行。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r checks/requirements.txt
.venv/bin/python checks/run.py all --jobs 3
```

只复算指定项目可用 `--only`，例如

```sh
python3 checks/run.py --only verify_amplification verify_kacbounds verify_pairtransfer check_errata
.venv/bin/python checks/run.py --only certify_grid export_grid audit_grid
```

[入口](run.py) 逐项起独立进程，禁用 Python 环境变量与用户软件包。标准库组还禁用站点包。默认要求进程成功、输出与存档一致，比较时统一换行符与末尾空行。重新导出的 CSV 须与存档逐字节相同。并发只影响完成顺序。参考运行中 64 项均通过上述比较。

**遇到差异时。** 保留原始输出和第一处差异。核对 [cases.json](cases.json) 中的参数、解释器、[依赖版本](requirements.txt)、系统和浮点环境。`--assertions-only` 可用于诊断，它跳过文本比较，保留进程退出状态及选中时的 CSV 比较。这个模式通过不等同于完整复现。部分程序故意删除一项或对照旧版舍入来检查反例，输出中的负面对照有其数学含义。

## 硬杆有限表

这个有限算例沿用程序组 R 的编号。[grid.csv](R/grid.csv) 每行给出四个真实势值、场、密度、四个分箱积分、四组获胜参数和严格间隔下界。每个目标有 10,625 个场与格值组合。四组共检查 26,562,500 个带惩罚的目标值，得到 2,500 个全局最优项。正确恢复要求场与全部四个势值同时命中。

| 边界 | 惩罚系数 | 正确恢复 | 全组最小间隔下界，以 $10^{-10}$ 为单位 |
|---|---:|---:|---:|
| 空边界 | 0 | 0 / 625 | 6,165 |
| 空边界 | 0.001 | 0 / 625 | 6,271 |
| 周期边界 | 0 | 625 / 625 | 8,158,738 |
| 周期边界 | 0.001 | 600 / 625 | 3,661 |

[整数区间法](R/certify_grid.py) 使用 $2^{-88}$ 网格向外舍入。[另一套复核](extras/audit_grid.py) 以 224 位球算术核对全部获胜项和每行间隔下界。两套程序中的基础分数值可在不同惩罚之间复用。该表只说明这组有限输入对边界与惩罚敏感。一般反演另见[第二篇](../papers/02.md)。

## 按有限计算的主题查找

首列为程序对应的早期研究稿短码，仅用来辨识算例来源。点程序名查看推导的实现，点“记录”查看该程序的完整标准输出。同一项可同时服务几篇分稿。

### 1　存在性

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `E` | [checks](E/checks.py) | core | 插入补偿、重合指标及五位置精确枚举 | [记录](expected/checks.txt) |
| `E` | [rodchecks](E/rodchecks.py) | core | 硬杆区间卷积、等峰与分块界 | [记录](expected/rodchecks.txt) |
| `E` | [renewal](E/renewal.py) | core | 更新过程、区间配分和及远距平台 | [记录](expected/renewal.txt) |
| `E` | [supplement](E/supplement.py) | core | 参照变化、外部两点因子与负方差反例 | [记录](expected/supplement.txt) |

### 2　反演与有限盒

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `R` | [check_inversion](R/check_inversion.py) | core | 四位置最大熵反演与有序对倍数 | [记录](expected/check_inversion.txt) |
| `R` | [check_links](R/check_links.py) | core | 带标记图的条件律、矩和正交分解 | [记录](expected/check_links.txt) |
| `R` | [check_rods](R/check_rods.py) | core | 三角核、计数、压力割线及双空穴 | [记录](expected/check_rods.txt) |
| `R` | [check_continuum](R/check_continuum.py) | core | 空边界硬杆一步全候选积分 | [记录](expected/check_continuum.txt) |
| `R` | [check_grid](R/check_grid.py) | core | 四组硬杆逐目标排名 | [记录](expected/check_grid.txt) |
| `R` | [check_bounds](R/check_bounds.py) | core | 平移积分、取整和边界估计 | [记录](expected/check_bounds.txt) |
| `R` | [check_adjustment](R/check_adjustment.py) | core | 两个观测方向的有限盒校准 | [记录](expected/check_adjustment.txt) |
| `R` | [certify_grid](R/certify_grid.py) | core | 整数区间认证及严格最小间隔 | [记录](expected/certify_grid.txt) |
| `R` | [export_grid](R/export_grid.py) | core | 逐行重新导出 grid.csv | [记录](expected/export_grid.txt) |

### 3　局部输入与条件反演

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `I` | [check_center_partition](I/check_center_partition.py) | core | 循环移位、跨缝点对和中心划分 | [记录](expected/check_center_partition.txt) |
| `I` | [check_information](I/check_information.py) | core | 条件相对熵与互信息分解 | [记录](expected/check_information.txt) |
| `I` | [check_return](I/check_return.py) | core | 候选激活、预算更新和历史记录 | [记录](expected/check_return.txt) |
| `I` | [check_spectral](I/check_spectral.py) | core | 频率取样及协方差 | [记录](expected/check_spectral.txt) |
| `I` | [check_theorem_i](I/check_theorem_i.py) | core | 局部通道、有限表与次梯度 | [记录](expected/check_theorem_i.txt) |
| `I` | [crosscheck](I/crosscheck.py) | core | 附录三角核、局部扰动、阈值界及混用整数与浮点数的负面对照 | [记录](expected/crosscheck.txt) |
| `I` | [independent_checks_exact](I/independent_checks_exact.py) | core | 有理通道积分、次梯度及跨缝检验，另含浮点熵算例 | [记录](expected/independent_checks_exact.txt) |

### 4　整列下界及相关变体

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `Z` | [verify_amplification](series/verify_amplification.py) | core | 谱放大构造的积分与形状不等式 | [记录](expected/verify_amplification.txt) |
| `J` | [verify_cellentropy](series/verify_cellentropy.py) | core | 周期位移、格核、计数和空区熵 | [记录](expected/verify_cellentropy.txt) |
| `Q` | [verify_exactwindow](series/verify_exactwindow.py) | core | 精确窗口的有限递推与消元 | [记录](expected/verify_exactwindow.txt) |
| `F` | [verify_fullwindow](series/verify_fullwindow.py) | core | 符号导数、窗口拼接及接触条件 | [记录](expected/verify_fullwindow.txt) |
| `G` | [verify_gasibi](series/verify_gasibi.py) | core | 固定密度迭代与空穴函数 | [记录](expected/verify_gasibi.txt) |
| `G` | [verify_gasseries](series/verify_gasseries.py) | core | 有限环上的逆级数与桥图 | [记录](expected/verify_gasseries.txt) |
| `T` | [verify_ibistability](series/verify_ibistability.py) | core | 删点、计数方差及步长界 | [记录](expected/verify_ibistability.txt) |
| `K` | [verify_kacbounds](series/verify_kacbounds.py) | core | 重叠图、树界、谱间隔与重合项 | [记录](expected/verify_kacbounds.txt) |
| `Y` | [verify_limits](series/verify_limits.py) | core | 卷积、零频和条件信息 | [记录](expected/verify_limits.txt) |
| `U` | [verify_limsup](series/verify_limsup.py) | core | 盒间计数、共同平移与熵修正 | [记录](expected/verify_limsup.txt) |
| `M` | [verify_macrocounts](series/verify_macrocounts.py) | core | 大盒计数、矩、随机门槛和稀释 | [记录](expected/verify_macrocounts.txt) |
| `L` | [verify_oneweight](series/verify_oneweight.py) | core | 单权重包络与卷积 | [记录](expected/verify_oneweight.txt) |
| `D` | [verify_pairtransfer](series/verify_pairtransfer.py) | core | 固定密度投影、累积量分割与响应 | [记录](expected/verify_pairtransfer.txt) |
| `W` | [verify_phases](series/verify_phases.py) | core | 同二体数据的不同长期统计 | [记录](expected/verify_phases.txt) |
| `X` | [verify_plateau](series/verify_plateau.py) | core | 二进层级、周期窗口与远距平台 | [记录](expected/verify_plateau.txt) |
| `B` | [verify_rangeproof](series/verify_rangeproof.py) | core | B 的变分比较、通道改动与分箱 | [记录](expected/verify_rangeproof.txt) |
| `H` | [verify_shape](series/verify_shape.py) | core | 形状根、导数符号与盒排除 | [记录](expected/verify_shape.txt) |
| `S` | [verify_slow](series/verify_slow.py) | core | 慢拟合构造的质量及矩恒等式 | [记录](expected/verify_slow.txt) |
| `P` | [verify_sparseprobe](series/verify_sparseprobe.py) | core | 稀疏插入、删点和零集排序 | [记录](expected/verify_sparseprobe.txt) |
| `N` | [verify_spike](series/verify_spike.py) | core | 受保护的切口、剖面和接触段 | [记录](expected/verify_spike.txt) |
| `H` | [verify_thermo](series/verify_thermo.py) | core | 热力学读数组合、秩及路径 | [记录](expected/verify_thermo.txt) |
| `O` | [verify_thermowindow](series/verify_thermowindow.py) | core | 热力学约束下的精确窗口消元 | [记录](expected/verify_thermowindow.txt) |
| `V` | [verify_transfer](series/verify_transfer.py) | core | 联合旋转与保守转移 | [记录](expected/verify_transfer.txt) |
| `K` · `Z` | [verify_zero_mode](series/verify_zero_mode.py) | core | 圆周硬杆均匀耦合与零频响应 | [记录](expected/verify_zero_mode.txt) |
| `H` | [shape_arb](series/shape_arb.py) | arb | 形状根及非退化性球算术检查 | [记录](expected/shape_arb.txt) |
| `H` | [harmonic_arb](series/harmonic_arb.py) | arb | 谐波截断和行列式球算术检查 | [记录](expected/harmonic_arb.txt) |

### 5　交叉检查与勘误

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `RC` | [audit_bounds](extras/audit_bounds.py) | core | 局部尖峰尺度和加权误差 | [记录](expected/audit_bounds.txt) |
| `RD` | [audit_freeze](extras/audit_freeze.py) | core | 冻结外场及相邻条件分布 | [记录](expected/audit_freeze.txt) |
| `R` | [audit_grid](extras/audit_grid.py) | arb | 另一种分箱积分与全表球算术核对 | [记录](expected/audit_grid.txt) |
| `R` | [audit_entropy](extras/audit_entropy.py) | arb | 四位置熵斜率球算术核对 | [记录](expected/audit_entropy.txt) |
| `RF` | [check_calibration](extras/check_calibration.py) | arb | 校准首阶项及核幂 | [记录](expected/check_calibration.txt) |
| `RC` | [check_report](extras/check_report.py) | arb | 更新密度的单侧导数与舍入反例 | [记录](expected/check_report.txt) |
| `N` · `G` · `K` · `L` · `Z` | [check_errata](extras/check_errata.py) | core | N7、G109、K58、L94、Z62 等局部修订 | [记录](expected/check_errata.txt) |

### 6　长程涨落与响应

| 短码 | 程序 | 组 | 检查对象 | 输出 |
|---|---|---|---|---|
| `KX` · `LX` | [01_exact](analytic/01_exact.py) | core | 指数、连通图、树及配对枚举 | [记录](expected/01_exact.txt) |
| `KX` | [02_rod](analytic/02_rod.py) | arb | 硬杆基点和长程系数 | [记录](expected/02_rod.txt) |
| `FR` | [03_condition](analytic/03_condition.py) | core | 共享输入下的条件因子分解 | [记录](expected/03_condition.txt) |
| `FR` | [04_operators](analytic/04_operators.py) | core | 高斯配方、补齐及投影 | [记录](expected/04_operators.txt) |
| `AC` | [05_coupling](analytic/05_coupling.py) | arb | 零耦合闭环、开链与展开系数 | [记录](expected/05_coupling.txt) |
| `FR` · `DR` | [06_independent](analytic/06_independent.py) | core | 支撑反例、响应系数和积分 | [记录](expected/06_independent.txt) |
| `FR` | [07_support](analytic/07_support.py) | core | 活跃块末单元及扩展支撑 | [记录](expected/07_support.txt) |
| `DR` | [08_projection](analytic/08_projection.py) | core | 固定密度投影及遗漏项对照 | [记录](expected/08_projection.txt) |
| `C4` | [09_partition](analytic/09_partition.py) | core | 连通系数与分割恒等式 | [记录](expected/09_partition.txt) |
| `C4` | [10_wick](analytic/10_wick.py) | core | 高斯对数导数和 Wick 配对 | [记录](expected/10_wick.txt) |
| `DR` | [11_coefficient](analytic/11_coefficient.py) | arb | 自由能首阶系数的 256 位区间核对 | [记录](expected/11_coefficient.txt) |
