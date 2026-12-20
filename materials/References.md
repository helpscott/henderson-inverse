# 相关文献与本集的研究边界

**Yuchuan Shi　香港科技大学（广州）**

**研究分工**　Yuchuan Shi 确定研究方向、提出问题并组织研究。主要数学推导、文稿整理和验证均由 AI 完成。以下文献用于对照问题与假设，不能为本集的候选证明提供独立认证。

## 1　可实现性、唯一性和变分取等

**R. L. Henderson（1974）。** [A uniqueness theorem for fluid pair correlation functions](https://doi.org/10.1016/0375-9601%2874%2990847-0). Physics Letters A 49, 197–198. 这是唯一性问题的历史出处。使用无限体积结论时应核对势的衰减、硬核与平衡态约定。

**F. Frommer、M. Hanke、S. Jansen（2019）。** [A note on the uniqueness result for the inverse Henderson problem](https://doi.org/10.1063/1.5112137). Journal of Mathematical Physics 60, 093303. [作者定稿第 VI 节](https://www.numerik.mathematik.uni-mainz.de/files/2019/11/henderson_final.pdf#page=7) 提出指定温度、密度、化学势及二体统计的一般存在条件问题。第一篇从该问题出发。未知场、读取模型和极限层数各有额外约定。

**F. Frommer、M. Hanke（2022）。** [A variational framework for the inverse Henderson problem of statistical mechanics](https://doi.org/10.1007/s11005-022-01563-w). Letters in Mathematical Physics 112, 71. 该文研究比相对熵、变分最小化、严格凸性和气相导数。可对照 Remark 4.5 与本集 (EN7)、(VB6) 和 ME 第 6.1 节中关于取到与同统计实现的不同问题。

**T. Kuna、J. L. Lebowitz、E. R. Speer。** [Realizability of point processes](https://arxiv.org/abs/math-ph/0612075). 给定低阶统计，能找到一个点过程实现它们后，仍可追问该实现能否来自规定的成对势 Gibbs 规格。第一篇在这一差别上讨论熵极值与对偶参数。

## 2　稳定性与线性响应

**F. Frommer、M. Hanke（2026）。** [(Non-)Hyperuniformity of Second Order Statistics of Point Processes](https://arxiv.org/abs/2607.00587). 可对照定理 4.4、5.3 与 PC 的方差及曲率估计。要区分固定基底上的单射性、共同界下的定量控制以及硬核是否允许变化。

**F. Frommer、M. Hanke（2026）。** [Spectral analysis of the linearized Henderson problem](https://arxiv.org/abs/2612.28304v1). arXiv:2612.28304v1，12 月 17 日提交。本文献号按 [PDF 第 6–7 节](https://arxiv.org/pdf/2612.28304#page=17) 计。推论 6.2 涉及原非线性问题在加权上确界下的不连续性。定理 7.1 给出谱和预解算子界，适用条件还应连同附录阅读。对照第五篇第 9 节时，请分别列出扰动所在的距离、密度和场约束、数据范数与势范数。

## 3　低密度反演和算法

**L. Koralov。** [An Inverse Problem for Gibbs Fields with Hard Core Potential](https://arxiv.org/abs/0903.0433). 低密度硬核逆问题的相关工作。比较第六篇时还须核对容许的零集、函数类和迭代初值。

**M. Hanke（2018）。** [Well-Posedness of the Iterative Boltzmann Inversion](https://doi.org/10.1007/s10955-017-1944-2). Journal of Statistical Physics 170, 536–553. 该文研究真势邻域内 IBI 的适定性。定理 VI.2 讨论从平均力势出发、每轮重调活度以保持密度的精确迭代，在给定共同界和充分低密度下的几何收敛。

**D. Tsagkarogiannis。** [Cluster expansions, trees, inversions and correlations](https://arxiv.org/abs/2304.12896). 可与第六篇第 6–7 节的逆级数及有限阶递推对读。

**F. Frommer、T. Kuna、D. Tsagkarogiannis（2026）。** [An inversion formula for the 2-body interaction given the correlation functions](https://arxiv.org/abs/2604.14681v2). 该展开以全部阶数的截断关联为输入。本集的基本观测为一、二体统计，第四篇及第六篇的附加信息与模型限制分别列出。
