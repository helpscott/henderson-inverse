# 分篇证明与复算路线

[返回六篇目录](../README.md) · [按证明风险阅读](Review.md) · [程序环境](BUILD.md)

正文提出问题和主张，下面列出复核该主张时还应阅读的材料。程序列只选便于入手的有限检验。完整清单见 [64 项基础程序](../checks/README.md)与 [8 项专项](../verification/README.md)。同一算例可供多篇使用。

| 主张 | 要连读的证明 | 可先复算的部分 |
|---|---|---|
| [Ⅰ](../papers/01.md)　存在性、最大熵、非闭性 | [EN](../proofs/EN.md) 第 1–4 节、[VB](../proofs/VB.md)、[PC](../proofs/PC.md) 至 (PC6)。硬杆反例和最优阶见 [ME](../proofs/ME.md) 第 1–9 节。 | [双峰与熵](../verification/check_entropy.py)、[窗口与三点扰动](../verification/check_sharpness.py)、[方差和插点](../verification/check_bridge.py) |
| [Ⅱ](../papers/02.md)　分箱反演、两层与三层 | [Ⅰ](../papers/01.md) 的模型及变分式、[EN](../proofs/EN.md) 含第 6–7 节、[VB](../proofs/VB.md)、[PC](../proofs/PC.md)。下界在本篇第 7、8 节，严格递减约定见第 9 节。 | [分箱比较](../checks/series/verify_rangeproof.py)、[有限最大熵](../checks/R/check_inversion.py)、[网格复算](../checks/extras/audit_grid.py) |
| [Ⅲ](../papers/03.md)　普通硬核、单列下界 Z1 | [AR](../proofs/AR.md) 建立起点。[K](../lemmas/K.md) 列命题，[AK](../proofs/AK.md) 证长程估计，[AD](../proofs/AD.md) 处理固定密度匹配，[AZ](../proofs/AZ.md) 处理反复延续与极限。两层上界回查 [Ⅱ](../papers/02.md) 的 (II.14)–(II.15)。 | [标记](../verification/check_markers.py)、[消项](../verification/check_expansion.py)、[响应匹配](../verification/check_matching.py)、[有限轮回放](../verification/check_diagonal.py) |
| [Ⅳ](../papers/04.md)　熵下界与热力学读数 | 充分性见 [SR](../proofs/SR.md)、[Ⅱ](../papers/02.md) 的读出及本篇第 2–4 节。上界不足调用 [Ⅲ](../papers/03.md)。变密度分类下界还需第 5 节、[H](../lemmas/H.md) 与 [H-R](../lemmas/H-refs.md)。 | [读数组合](../checks/series/verify_thermo.py)、[形状盒排除](../checks/series/verify_shape.py)、[球算术核对](../checks/series/shape_arb.py) |
| [Ⅴ](../papers/05.md)　加权控制与最坏误差 | [PC](../proofs/PC.md)、[VB](../proofs/VB.md)、[AR](../proofs/AR.md) 第 1 节和本篇第 1–7 节。低密度窗口结论另用 [Ⅵ](../papers/06.md) 中的响应估计。 | [单权重卷积](../checks/series/verify_oneweight.py)、[精确窗口](../checks/series/verify_exactwindow.py)、[线性化与有限检验](../verification/check_methods.py) |
| [Ⅵ](../papers/06.md)　固定密度与 IBI | [EN](../proofs/EN.md)、[VB](../proofs/VB.md)、[PC](../proofs/PC.md) 及 [SR](../proofs/SR.md) 的 (SR1)。有限分箱边界见 [Ⅱ](../papers/02.md) 第 7 节。 | [迭代与空腔函数](../checks/series/verify_gasibi.py)、[逆级数与桥图](../checks/series/verify_gasseries.py)、[标记方程](../verification/check_methods.py) |

## 三处需要分开核对

1. **第二篇与第三篇。** 第二篇的两项层数下界各有构造，可以先行核查。第三篇在更具体的势类、更强的局部读数下要求同一固定体系和同一合法记录导致无穷多次失误。有限例子不能验证最后这一步。
2. **第四篇的方向。** 充分性用到下界最终可靠且趋于真值。必要性针对覆盖所有密度的相应任务。附录保留了引理 H4 的原陈述，证明只覆盖本版所用的第一项，即 $\Lambda\ne0$。第二项的秩结论和固定三元组的加强未纳入本集。H3 的两套计算存在共同的覆盖思路。
3. **第五篇与第六篇。** 第五篇只在调用低密度响应时回查第六篇。第六篇的收敛论证不以第五篇的最优误差下界为前提。

## 编号和来源

- 合订本内圆括号指式号。`式 H3` 与 `引理 H3`、`式 I.1` 与 `定理 I.1` 各自定位。`定理 Z1` 对应第三篇的定理 III.1。
- 附录沿用部分早期稿件的短码。K 的命题见附录 K，证明见 AK。D 的响应与校正在 AD，N、S 的接触段材料在 AR，Z 的两侧构造在 AZ。H-R 补录所用的 D、N、Z 公式和 T 的解析邻域片段。更早的专题扩展不作为本版结果。
- [源文表](sources.tsv)列出 21 个阅读单元及文件摘要。[定位表](anchors.tsv)与[页码表](pages.tsv)可按 `anchor` 字段连接。用本地浏览器打开 [index.html](../index.html)，在地址末尾加 `#ME21` 或 `#ME/L313` 即可跳到示例公式。
