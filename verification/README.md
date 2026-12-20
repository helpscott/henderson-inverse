# 八项专项复算

下列检验随程序保存参考输出。另有[基础组的 64 项](../checks/README.md)和[分篇核查路线](../materials/Dependencies.md)。

| 程序 | 核对对象 | 输出 |
|---|---|---|
| [entropy](check_entropy.py) | 纯硬杆转移、等高参数与三角核、有限表抽取 | [记录](entropy.log) |
| [sharpness](check_sharpness.py) | 三点改动、隐藏平移、有限窗口、稀有事件与两个杆长的分界 | [记录](sharpness.log) |
| [bridge](check_bridge.py) | 稀疏盒熵、插点方差、二阶差分和符号 | [记录](bridge.log) |
| [markers](check_markers.py) | 重复指标、标记与着色多项式的系数 | [记录](markers.log) |
| [expansion](check_expansion.py) | 连通消项、Wick 配对和卷积权 | [记录](expansion.log) |
| [matching](check_matching.py) | 条件响应的两种跨对、投影消项和秩一修正 | [记录](matching.log) |
| [diagonal](check_diagonal.py) | 两种形状、移位、多轮余量和有限读数重放 | [记录](diagonal.log) |
| [methods](check_methods.py) | 总量插值、稳定性例、低密度展开与标记方程 | [记录](methods.log) |

一些程序同时计算故意遗漏一个项的错误版本，检查测试是否具有区分能力。检测到的个数与测试样本相关。例如 [methods](methods.log) 的 900 次二体计算有 887 次能区分删除桥项的版本。未能区分的个例不能计为成功识别错误。有理数、区间运算、离散模型枚举和有限模拟的证据范围以各个程序为准。

## 运行

在仓库根目录，用已安装 `requirements.txt` 中依赖的 Python 执行。请先阅读代码，勿加 `-O`，它会关闭用于检验的断言。

```sh
python3 -B tools/verify.py --strict --run new
python3 -B tools/verify.py --strict --run base --jobs 3
python3 -B tools/verify.py --strict --run all --jobs 3
```

三条命令分别运行专项组、基础组和全部。也可以单独执行 `python3 -B verification/check_sharpness.py`。运行器仅将标准输出与随包保存的记录逐行比较，不重写基准记录。并行运行时基础组程序完成次序可变。完整环境说明见[复算与构建](../materials/BUILD.md)。

**证据限制**　有限计算无法验证无限体积平衡态的构造、对全部尺度统一的余项、极限交换、最少极限层数或任意算法面对同一真实输入时的无穷次失败。
