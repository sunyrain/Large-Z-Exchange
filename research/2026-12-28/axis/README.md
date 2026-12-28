# 五电子原子节点轴附近的势剖面与范数常数

Jiangjie Qiu，2026 年 12 月 28 日。英文工作预印本，尚待独立数学审读。OpenAI Codex 协助推导、编程、有限核验和排版。

[英文论文 PDF](Kohn-Sham-Potentials-near-an-Atomic-Nodal-Axis.pdf) · [LaTeX 源文](Kohn-Sham-Potentials-near-an-Atomic-Nodal-Axis.tex) · [核验程序](check_axis.py) · [区间证书](axis.csv) · [运行摘要](axis.log)

## 这份补稿解决了什么

固定充分大的核电荷 $Z$，在两自旋五电子的相互作用基态项中，自旋求和密度有实对称矩阵表示

$$
m_D(r\omega)=B(r)+(A(r)-B(r))\,\omega^T D\omega,\qquad
D\ge0,\quad \operatorname{tr}D=1 .
$$

这里的节点指最低离子通道的首项消失，自旋求和密度仍处处为正。论文研究分数占据能级取零时的标量 Kohn–Sham 势 $V_s$。缩放坐标为 $x=Z x_{\rm phys}$，去掉核奇性的势为 $F_s=V_s+1/r$。普通表示适用于 $s>0$，边界 $s=0$ 使用半有界的 Friedrichs 实现。

令 $s\downarrow0$。两族情形的横向维数为 $d$，沿节点方向的维数为 $m=3-d$。

| 几何 | $D_s$ | 极限剖面 $P_d$ |
|---|---|---|
| 平面，$d=1$ | $\operatorname{diag}(s,s,1-2s)$ | $(1-\kappa_Z^2)/(2(1+y^2)^2)$ |
| 轴，$d=2$ | $\operatorname{diag}(s,a_s,b_s)$，$a_s\to a>0$，$b_s\to b\ge a$ | $(1+ab\lVert y\rVert^2)/(2(1+a y_1^2+b y_2^2)^2)$ |

取沿节点方向的半径 $S\to\infty$，且 $S\sqrt{s}\to0$。局部宽度满足 $w^2\sim sS^2+\sigma S^{-6}$。定理 1 证明，空间坐标在中心附近放大 $1/w$ 倍后，$w^2 F_s$ 在紧集的本质上确界意义下趋于上表剖面。

节点面结果来自配套稿 *Kohn–Sham potentials near an atomic nodal plane* 的定理 2，$0<\kappa_Z<1$。本稿新证的节点轴情形中，归一化占据轨道趋于常方向，一阶导数趋零。不同之处来自横向维数。第 4 节用加权 Sobolev 估计和轴外连通性证明有界轨道比必为常数，第 5 节把这个结论用于真实的动能极小矩阵。

## 常数和可检验的预言

记 $\mathcal N_{p,q}(F)=\inf_{F=c+g+h}(\lVert g\rVert_{L^{p,q}}+\lVert h\rVert_\infty)$。洛伦兹表达式使用递减重排 $g^*$ 及测度 $dv/v$，精确约定见第 2 节。令

$$
C_d=\frac{|\mathbb S^{m-1}|}{3}\int_{\mathbb R^d}P_d(y)^{3/2}\,dy,\qquad
\nu=\frac{4d-3}{8}.
$$

对 $1\le q<\infty$，定理 2 得到

$$
\mathcal N_{3/2,q}(F_s)\sim C_d^{2/3}s^{-m/3}\big(\nu\log(1/s)\big)^{1/q}.
$$

对 $q=\infty$，等价式右端的对数因子换成 $K_d$。节点轴严格给出 $K_2=1$。节点面可解析证明 $K_1>1$，有限有理数证书再给出 $1.0019<K_1<1.0021$。这说明用中间尺度的幂律直接外推，会低估节点面弱端点的主因子。

对于圆对称节点轴 $a=b=1/2$，式 (36) 有一个不含未定离子参数的结果

$$
\lim_{s\downarrow0}
\frac{\mathcal N_{3/2,3/2}(V_s)}{s^{-1/3}\big(\log(1/s)\big)^{2/3}}
=\left[\frac{5\pi}{192}\big(7\sqrt{2}+3\log(1+\sqrt{2})\big)\right]^{2/3}.
$$

该常数介于 $1.017405916495$ 和 $1.017405916496$ 之间。定理 3 同时给出 $1\le p<3/2$、$3/2<p<\infty$ 及 $p=\infty$ 的普通和空间范数精确常数。第 10 节说明回到物理坐标时哪些常数保持不变。

## 复算入口

把 `check_axis.py` 放入可写空目录，使用 Python 3.10 或更新版本的标准库。

```text
python check_axis.py
```

程序重建 `axis.csv` 和 `axis.log`。它把式 (10) 的一维最大化化为在完整参数区间上的包围计算。对每个参数子区间同时控制 32768 个积分中点，平方根使用整数开方。总变差给出统一的中点法误差上界。证书包含 74 个首尾相接的二分区间，最大深度 31。脚本另做 1140 个轴剖面有理数检验和 10 组指数代换检验，并以有理数包围圆对称常数。计算不需要拟合数据，也没有求出 $\kappa_Z$ 的数值。

在另一可写空目录内放入英文源文，用 XeLaTeX 运行下列命令三次，直至引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Kohn-Sham-Potentials-near-an-Atomic-Nodal-Axis.tex
```

本地复编得到 13 页，最终构建日志无未解析引用或版心溢出警告。

## 前提与适用范围

论文使用 [Friesecke–Goddard 的高电荷极限](https://arxiv.org/abs/0807.0628)、[五电子基态项的矩阵分类与势估计](https://github.com/sunyrain/Large-Z-Exchange/tree/2b01be4fb62c17b6e639444107bec003580bd437/research/2026-12-28/rank)、配套稿 *Kohn–Sham potentials for atomic ground-state densities* 的定理 3 与引理 6，以及节点面稿的定理 1、2。第 3 节列明具体输入。分类稿已有较宽参数范围的一致阶估计。本稿确定上述两族的常数，未处理 $s\ll a_s\ll1$ 的全部过渡情形。五电子高电荷结论没有确定中性硼的电荷阈值，也没有给出中性大 $Z$ 原子交换能的对数项。
