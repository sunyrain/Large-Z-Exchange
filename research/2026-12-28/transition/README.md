# 五电子 Kohn–Sham 势从节点轴到节点面的过渡

Jiangjie Qiu，2026 年 12 月 28 日。英文工作预印本，尚待独立数学审读。OpenAI Codex 协助推导、编程、有限核验和排版。

[英文论文 PDF](The-Transition-between-Atomic-Nodal-Axes-and-Planes.pdf) · [LaTeX 源文](The-Transition-between-Atomic-Nodal-Axes-and-Planes.tex) · [核验程序](check_transition.py) · [角向区间表](transition.csv) · [运行摘要](transition.log)

## 什么随路径而变

固定充分大的核电荷 $Z$ 与五个电子。对相互作用原子的整个 $^{2}P^{\rm o}$ 基态项，旋转坐标后，自旋求和密度写成

$$
 n(r\omega)=B(r)+(A(r)-B(r))\omega^T D\omega,\qquad
 D=\operatorname{diag}(s,a,b),\qquad 0\le s\le a\le b,\quad s+a+b=1.
$$

电子密度处处为正。节点描述最低离子移除通道的首项。在 $s=0$ 时，$a>0$ 给出节点轴，$a=0$ 给出节点面。已有的两个极限剖面不同。前者的归一化占据轨道趋于常方向，后者的轨道在横向发生有限转动。本稿处理以任意相对速率趋近其交界的路径，包括 $s\ll a\ll1$。

取 $x=Zx_{\rm phys}$，能量除以 $Z^2$。令 $V$ 为分数占据能级取零的标量 Kohn–Sham 势，$F=V+1/r$。对水平中心 $x_*=(S\cos\varphi,S\sin\varphi,0)$，记

$$
 d^2=\frac{n(x_*)}{A(S)},\qquad w=S d,\qquad
 \widehat\kappa=\kappa_Z\exp\left[-\frac4{\pi^2}\sqrt a\log(1/d)\right].
$$

定理 1 证明，在 $a\to0$、$S\to\infty$、$w\to0$ 的联合极限下，以下公式在紧集的本质上确界意义下成立

$$
 w^2 F(x_*+wY)
 =\frac{1-\widehat\kappa^2}{2(1+Y_3^2)^2}+o(1).
$$

归一化占据轨道相应转过 $\widehat\kappa\arctan Y_3$，误差在局部 $C^1$ 意义下趋零。即使 $\widehat\kappa\to0$，这里保证的也是绝对误差趋零。$0<\kappa_Z<1$ 来自节点面稿，数值尚未求出。

## 证明的关键环节

- 第 3 节证明任意实自旋平衡动能极小矩阵具有三平面反射对称性。对复自旋矩阵只取自旋平均的实部。固定半径的紧性先于半径趋向无穷。
- 第 4 至 6 节先处理 $d\ge a^{10}$。在剩余范围，横截面上带权半圆的最低 Dirichlet 本征值给出齐次指数 $\gamma_a\sim4\sqrt a/\pi^2$。
- 第 7 节把真实轨道匹配到该角向解。引理 5 构造一个趋零的非负补偿函数，吸收其余轨道方向对转角方程造成的非线性误差。
- 第 8 节先比较到角半径 $\rho_0=d a^{-2}$，再进入横向宽度 $w$。两个尺度之间留下的因子为 $\rho_0^{\gamma_a}=\widehat\kappa/\kappa_Z+o(1)$。阈值 $a^{10}$ 是证明中的分区选择。

## 统一的范数常数

记 $\mathcal N_{p,q}$ 为扣除任意加法常数后 $L^{p,q}+L^\infty$ 代价的下确界，递减重排按第 2 节的约定。令

$$
 h=(sa)^{1/3},\quad v_*=\frac{s^{5/8}}{\sqrt a},\quad
 \ell=\frac{s}{a},\qquad T=1-\kappa_Z^2 s^{4\sqrt a/\pi^2}.
$$

定理 2 给出对全部 $s\le a\le (1-s)/2$ 一致的临界等价式。对每个固定 $1\le q<\infty$，

$$
 \mathcal N_{3/2,q}(F)
 \sim h^{-1} C(a)^{2/3}T\big(\log(1/v_*)\big)^{1/q}\qquad(s\downarrow0).
$$

$C(a)$ 为式 (6) 的二维积分。当 $a\log^2(1/s)\to\lambda$ 时，$T\to1-\kappa_Z^2\exp(-4\sqrt\lambda/\pi^2)$。普通临界情形 $q=3/2$ 对 $V$ 本身也成立。

弱端点 $q=\infty$ 需将上式的对数因子替换为式 (49) 的 $K(\ell)$。其中 $K(0)=1$，$1<K(\ell)\le K(1)$ 对每个 $\ell>0$ 成立。命题 7 给出 $K(\ell)-1$ 在零端的首项，正比于 $\sqrt\ell$。这是系数函数的展开，未给范数余项同样的速度。定理 8 还给出全部非临界普通指数的首项和物理坐标下的换算。

## 复算

在可写空目录内放入 `check_transition.py`，使用 Python 3.10 或更高版本的标准库运行

```text
python check_transition.py
```

程序逐字节重建 `transition.csv` 和 `transition.log`。区间计算使用整数开方和有理数。它检验 11 组 $a=4^{-m}$ 的齐次指数和衰减因子，给出 $0.75508725181625<2^{-4/\pi^2}<0.75508725181626$。弱端点两项严格下界为 $K(1/4)>1.0013$ 和 $K(1/16)>1.0007$，每项采用 48 个区间和每段 8192 个积分中点。另有 810 组补偿函数 Hessian 核验与 486 组角向屏障导数核验。有限计算只核对指定恒等式和区间，不估计真实离子的有限半径误差。

将英文源文单独放入可写目录，以 XeLaTeX 运行下列命令三次，直至引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error The-Transition-between-Atomic-Nodal-Axes-and-Planes.tex
```

复编版本共 19 页，最终构建日志无未解析引用或版心溢出警告。

## 依赖与范围

主要输入包括 [Friesecke–Goddard 的高电荷极限](https://arxiv.org/abs/0807.0628)、[五电子基态项的分类与势的双边估计](https://github.com/sunyrain/Large-Z-Exchange/tree/2b01be4fb62c17b6e639444107bec003580bd437/research/2026-12-28/rank)、[同组的势表示、节点面与节点轴稿](https://github.com/sunyrain/Large-Z-Exchange/tree/5d7dce3145416e1a2fa444ffe6e78e40bbba8686/research/2026-12-28)。第 3 节给出所用命题。$s=0$ 使用局部势的 Friedrichs 实现，普通和空间表示适用于 $s>0$。本文的联合极限固定充分大的 $Z$，不确定中性硼是否达到所需阈值，也不推导中性大 $Z$ 原子的对数交换系数。
