# Local ball averages and pairs in the atomic core

**Jiangjie Qiu · 28 December 2026 · Research supplement · Independent mathematical review pending**

[Manuscript · 13 pages](Ball-Averages-and-Pairs.pdf) · [LaTeX](Ball-Averages-and-Pairs.tex) · [Verification](check_balls.py) · [Log](check_balls.log) · [中文导读](#中文导读)

## The local estimate

Theorem 1 is independent of atomic physics. Let $M_t$ be normalized averaging on three-dimensional balls. If $0<s\le R$ and $\phi$ is smooth with support in $B_R$, put $D=\|\phi\|_\infty+R\|\nabla\phi\|_\infty+sR\|\nabla^2\phi\|_\infty$. For Hilbert-space-valued measures as in the paper,

$$
\int_s^\infty t\int_{\mathbb R^3}\|M_t(\phi T)\|^2\,dz\,dt
\le C D^2\int_s^{8R}t\int_{|z|\le12R}\|M_t T\|^2\,dz\,dt.
$$

The right side samples a bounded region at radii no smaller than $s$. A wave identity reconstructs the test at consecutive dyadic scales. Its last term uses the sphere as the derivative of the volume integral. Page 4 gives a family for which the second derivative loss is necessary in this estimate.

## The conditional application

Use any ensemble attaining the kinetic minimum followed by the repulsion minimum at the spin-summed density of a neutral interacting atomic ground-state ensemble. Keep its spin-summed ordered pair law. With lengths in nuclear units of $Z^{-1}$ Bohr, let $F_\Gamma$ integrate the positive exchange magnitude less the local density approximation, and $F_\gamma$ the corresponding Fock quantity for its averaged matrix. Write $L=1+\log Z$.

* Theorem 2 controls the pair-to-matrix difference against Hölder profiles with some fixed exponent $\alpha<1$ through $Z^{2/3}L^{-40}$. The radial integral difference on $[R,2R]$ in normalized measure has an $L^{1/\alpha}$ power saving.
* Corollary 3 combines this with the [one-body comparison](../inner-interval/README.md). At $R=Z^{2/3}\exp[-(\log L)^2]$ the mean absolute difference between $F_\Gamma(uR)$ and $7\log(uR)/(24\pi^2)+C_{\rm H}$ for $1\le u\le2$ is $O(L^{-3})$. This is an inner contribution. Neither the full atomic coefficient nor comparison at every sharp radius is asserted.

The required inputs include the active-occupation and exceptional-region bound (11), averaging, rounding and Lemma 5 in [the successive-minimum paper](../successive-pairs/README.md), with the analytic work of [the nonradial draft](../../Nonradial-Exchange.tex#L1081-L1123). We use the Hartree budget and the coarse spectral estimates of [the fixed-density paper](../bridge/README.md). The Lipschitz corollary alone also follows by subtracting the earlier weighted conclusions of [the spatial draft](../../Local-Exchange.tex) and using the one-body comparison. The new proof avoids the global weighted Thomas–Fermi comparison and a separate estimate on the squared density of the active projection in that draft.

## 中文导读

**局部球平均的恢复。** 假设只知道附近球上的平均量，半径还不能小于分辨率 $s$。把一个局部权重放进被平均的量之后，怎样控制半径至少为 $s$ 的所有球，包括远处球心的贡献？第 2 到 4 页给出一个三维恒等式，结合有限传播和分尺度求和回答这个问题。第 4 页的高频例子说明，单靠权重的一阶导数不能得到这里的一致界。

**为什么能保留真正的极小系综。** 先选定一个依次实现动能、排斥能两次极小值的系综。第 6 页把问题化成控制球内粒子数的波动。把权重在核半径平方根的尺度磨光，大球部分可用上面的局部定理。小球和磨光误差由能量分组支付，最后一组包含全部高能尾。这一步保留原先选中的有序电子对，第二个电子没有空间截断。

**两种误差。** 第 5 页中有序对与平均一体矩阵之间的半径误差，可在某个 $q>1$ 的 $L^q$ 范数下控制。第 11 页再与纯库仑核比较，用的是半径平均绝对误差。所得 $7/(36\pi^2)$ 只是内区对数项系数。整个原子的外区还须另算。两条原子结论的关键前提包括此前非径向稿中分数占据轨道和例外集合的估计，尚待独立审读。

## Reproduction

The recorded run used Python 3.12.10 and NumPy 1.26.4. Run these commands in this folder. Repeat the pdfLaTeX command to stabilize the references.

~~~sh
python -I -B check_balls.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode Ball-Averages-and-Pairs.tex
~~~

The program checks the Taylor identities through degree 96 with rational arithmetic and integrates the ball and sphere multipliers from plane sections on 54 scale and frequency combinations. It checks both dyadic and nondyadic ratios, on two quadrature grids. This tests the algebra and normalizations. The operator estimates and the atomic inputs require mathematical review.

OpenAI Codex assisted with derivations, verification and typesetting. [Back to the research collection](../README.md).
