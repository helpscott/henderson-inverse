# 联合改变场与成对势时的加权曲率

**Yuchuan Shi　香港科技大学（广州）**

**研究分工**　Yuchuan Shi 确定研究方向、提出问题并组织研究。主要数学推导、文稿整理和验证均由 AI 完成。以下为待独立复核的候选证明。

共用证明 · PC · 一次权重的压力中点界

## 1　陈述与适用范围

采用 VB 的记号及共同界。$\Lambda$ 为有界盒，$V=|\Lambda|$，$G$ 为空边界 Gibbs 律。令 $R_{xy}=\exp(-v(x-y))$，$B_{xy}=R_{xy}-1$，$a_x$ 为 (VB2) 中的插入因子。$v=b+w$。假定 $|t|+A(w)$ 有共同上界，$b$ 有共同支撑和共同近零排斥下界。则

$$
 \|R\|_\infty+\|B\|_\infty+\sup_x\int |B_{xy}|\,dy\le C.
 \tag{PC1}
$$

远处用 $|e^{-w}-1|\le e^{\|w\|_\infty}|w|$，近处只需核体积及上界。

对实有界对称函数 $f_{xy}$，$H_f$ 为无序对和，$A_f=\int_{\Lambda^2} R_{xy} f_{xy}^2\,dx\,dy$。对有界实函数 $l$，记 $N_l=\sum_{x\in\gamma}l(x)$。有

$$
 \operatorname{Var}_G(H_f-N_l)\ge c A_f,\qquad
 \operatorname{Var}_G(N_l)\ge c\int_\Lambda l^2 .
 \tag{PC2}
$$

第一项允许任意一体扣除。两条界分开使用。没有断言第一条可在右侧无条件再加 $c\int l^2$。

证明使用 [Frommer 与 Hanke，第 4.2 节式 (4.17)](https://arxiv.org/pdf/2607.00587#page=12) 中补偿组合的思路。这里按有限盒实方向逐项重算，保留一份 $e^{-b}$ 权重。下文采用无序对归一化。

## 2　两次插入

令 $\nabla_x U=U(\gamma\cup\{x\})-U(\gamma)$，

$$
 Z_f=H_f-\sum_{x\in\gamma}\int f_{xy}a_y\,dy
    +\tfrac12\int f_{xy} R_{xy}a_xa_y\,dx\,dy .
$$

由 (VB2) 及 $a_y(\gamma\cup\{x\})=R_{xy}a_y(\gamma)$，

$$
 \mathbb E(Z_fU)=\tfrac12\int f_{xy}R_{xy}
       \mathbb E[a_xa_y\nabla_x\nabla_y U]\,dx\,dy .
 \tag{PC3}
$$

所有插入均是在原构型上按位置积分。非法位置的被积权为零。对 $U=1,H_f-N_l,Z_f$，固定盒点数多项式乘以指数可积，故可直接使用。取前两个得到 $\mathbb E Z_f=0$ 及

$$
 \mathbb E[Z_f(H_f-N_l)]=\tfrac12\int f_{xy}^2R_{xy}\mathbb E[a_xa_y]\ge c A_f .
 \tag{PC4}
$$

一体项在交错差中消失。

记 $P_{xy\cdots}=\mathbb E(a_x a_y\cdots)$，约定下式各位置在盒内积分。再取 $U=Z_f$，

$$
 \begin{aligned}
 \mathbb E Z_f^2
 &=\tfrac12\int f_{xy}^2 R_{xy}P_{xy}\\
 &\quad-\int f_{xy}f_{xu}R_{xy}R_{xu} B_{yu} P_{xyu}\\
 &\quad+\tfrac14\int f_{xy} f_{us} R_{xy}R_{us} P_{xyus}\,Q_{xyus},\\
 Q_{xyus}
 &=B_{xu}B_{ys}+B_{xs}B_{yu}-B_{xu}B_{xs}B_{yu}B_{ys}.
 \end{aligned}\tag{PC5}
$$

为核对第二行，单点求和项在增加两点时，分别选新增点作求和指标，给 $\int(f_{xu}R_{xu}B_{yu}+f_{yu}R_{yu}B_{xu})a_u\,du$，符号取负，交换 $x,y$ 抵掉 $1/2$。原有点作指标则另有 $\sum_u\int f_{us}a_s B_{xs}B_{ys}\,ds$。再按 (VB2) 提出 $u$，外面的 $a_xa_ya_s$ 贡献 $R_{xu}R_{yu}R_{us}$。交换 $u,s$ 取平均，与 $Z_f$ 最后一项的交错差合并。若 $A,B,C,D$ 依次表示四条跨边的 Mayer 值，则核系数化为

$$
 \begin{aligned}
 &(A+B+AB)(C+D+CD)\\
 &\ - (1+A)(1+C)BD-(1+B)(1+D)AC\\
 &=AD+BC-ABCD.
 \end{aligned}
$$

因此 $Q$ 的每一项都含两条不共端点的连线。固定 $x,y$，对 $u,s$ 积分其绝对值有共同界，反向同理。$P$ 的固定阶上界见 VB 第 2 节。对三、四点项用 $2|ab|\le a^2+b^2$，保留平方所对应的 $R$，其余 $R$ 取上界，按 (PC1) 或 $Q$ 的行列积分界积分。故 $\mathbb E Z_f^2\le C A_f$。与 (PC4) 和 Cauchy 不等式合用即得 (PC2) 第一项。

令 $Y_l=N_l-\int l(x)a_xdx$。一次插入给均值零，

$$
 \begin{aligned}
 \mathbb E Y_l N_l&=\int l(x)^2\mathbb E a_x\,dx\ge c\|l\|_2^2,\\
 \mathbb E Y_l^2&=\int l(x)^2\mathbb E a_x\,dx
    -\int l(x)l(y)B_{xy}P_{xy}\,dx\,dy\le C\|l\|_2^2 .
 \end{aligned}
$$

由此得第二项。相同的局部计算适用于无限体积真实 Gibbs 律的紧支撑测试，$a_x$ 仍保留全部外部。用 (VB3) 后的固定阶指数矩及局部点数矩保证可积。此时 $f$ 的两个位置和 $l$ 都限在固定有界区域内。

## 3　压力及固定密度响应

用同一个 $b$，取两组 $(t_i,w_i)$，记压力为 $p_i$，中点压力为 $p_{\rm m}$。有限盒沿两端点的线性插值求两次导数，得到 $(H_{w_2-w_1}-(t_2-t_1)N)$ 的方差除以体积。由 $R\ge e^{-M}e^{-b}$ 及 (PC2)，再用二阶导至少为 $A$ 的函数中点差至少为 $A/8$，得

$$
 \frac{p_1+p_2}2-p_{\rm m}
      \ge c\int_{\mathbb R^d}e^{-b(h)}|w_2(h)-w_1(h)|^2\,dh.
 \tag{PC6}
$$

取热力学极限只需用重叠比例趋于一及 Fatou。$w_1=w_2$ 时另有 $c|t_2-t_1|^2$ 的下界。附加仿射项不改变中点差。硬核可变时先用第五篇的压力比较把两次插值都改为固定各自的 $b_i$，不能对两个无穷势直接插值求导。

第三篇 D 的初始情况取一维光滑有限程基底 $u$。在无限体积中，对区间内正向距离取 $f(x,y)=f_0(|x-y|)$，$f_0$ 紧支撑于核外，一体项取常数 $\zeta$。核外 $R$ 严格离零，(PC2) 给

$$
 \inf_{\zeta\in\mathbb R}\lim_{L\to\infty}
 \frac{\operatorname{Var}(H_f-\zeta N)}{L}
 \ge c_u\int_1^\infty |f_0(h)|^2\,dh .
 \tag{PC7}
$$

这里对固定 $\zeta$ 先取极限。由 (AR3) 的指数混合，展开二至四阶普通点计数累积量，各相对位移有可积支配，矩的每长度极限与 (AD3) 所用的环极限相同。投影掉点数方向即得初始固定密度响应正下界。若取 $l(x)=\cos(\xi x),\sin(\xi x)$ 两个实方向相加，第二个方差下界又给 (AD6) 后所用的结构因子正下界。
