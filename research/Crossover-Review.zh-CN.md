# 核区临界半径上的极限曲线

[34 页研究稿](output/pdf/Nuclear-Crossover.pdf) · [TeX](Nuclear-Crossover.tex) · [计算](check_crossover.py) · [Lean](NuclearCrossover.lean) · [临界半径的前置论证](Threshold-Review.zh-CN.md)

这份稿件研究中性原子的精确基态系综。用核坐标 $x=Z x_{\rm ph}$，在 $R=A Z^{1/3}$ 的球上比较真实局域态 $\sigma_Z$ 和填满氢原子负能壳层得到的局域态 $\rho_Z$。先固定 $A>0$，再让 $Z\to\infty$。这里的范数距离最大为 2。

## 候选结论

令 $c_{\rm TF}$ 为单位质量中性 Thomas–Fermi 密度在原点产生的库仑势，$s=c_{\rm TF} A^2/\sqrt6$，$\kappa=1-4/\pi^2$。

| 比较量 | 固定 $A$ 时提出的极限 |
|---|---|
| $\|\rho_Z-\sigma_Z\|_1$ | 第 2 节定义的严格递增连续函数 $\mathcal D(s)$ |
| $\|\sqrt{\rho_Z}\sqrt{\sigma_Z}\|_1$ | $e^{-s^2/2}$ |
| $\operatorname{Tr}(\sqrt{\rho_Z}\sqrt{\sigma_Z})$ | $e^{-\kappa s^2}$ |

最后两行的区别是先取算子绝对值还是直接求迹。球内压缩会破坏可交换性，两者确有不同的极限。只读出一个正态变量可以得到 $4\Phi(s)-2\le\mathcal D(s)$。允许在纯化的整个空间测量给出 $\mathcal D(s)\le 2\sqrt{1-e^{-s^2}}$。最优局域测量由介于二者之间的算子代数确定。

第 12 节得到一个显式近似。记

$$
\begin{aligned}
\Psi(u)&=\frac4{\pi^2}\left[-1+2\pi u\tanh(\pi u)+\frac{\pi^2(1/4+u^2)}{\cosh^2(\pi u)}\right],\\
H(s)&=\int_\mathbb R\frac{e^{-s^2\Psi(u)}}{\cosh(\pi u)}\,du.
\end{aligned}
$$

则 $0\le2-\mathcal D(s)-H(s)\le e^{-(4-8/\pi-8/\pi^2)s^2}$。因此在原子极限之后，

$$
2-\mathcal D(s)\sim \sqrt{\frac{\pi}{12-\pi^2}}\,\frac{e^{-\kappa s^2}}s
\qquad (s\to\infty).
$$

小信号还联系到[固定球第一修正](Correction-Review.zh-CN.md)。其导数范数 $\mathfrak l_R$ 除以 $R^2$ 后趋于 $\mathcal D'_+(0)/\sqrt6$，在 $[2/\sqrt{3\pi},\sqrt{2/3}]$ 内。第 13 节先截掉谱端点，证明 Wick 展开的二次误差与截断位置无关，然后才取单侧导数。

## 优先复核的推理

1. **第 3–5 节的谱测度。** [前稿](Nuclear-Threshold.tex)把真实原子换成以 $-v_0$ 为负能边界的氢投影。把径向能量放大为 $\zeta=E R^{3/2}$。利用角动量升阶矩阵和边界 Wronskian，在 $\ell/\sqrt R\to z<\sqrt2$ 时得到正弦核，长度参数为 $(1+z^2)\sqrt{2-z^2}/3$。先对试向量截掉远端能量，再取压缩算子的幂。极限是区间上负频投影的压缩，常数向量看到的归一化谱测度恰是 $[0,1]$ 上的均匀分布。
2. **第 6 节的端点。** 需要把占据数权重的幂从 $-1/4$ 加强到 $-3/8$。先给两态加同一份小噪声，分别在零能量两侧做解析插值。截断后每个角动量通道只留一个秩一改变量，态范数误差的上极限为 $O_A(\epsilon^{1/8})$。未经截断的近似协方差未必正。
3. **第 7–10 节的测量范围。** 将每个通道的两态纯化成行列式，再比较所有固定长度的酉算子乘积。单个探针的极限只给迹距离下界。上界需把任意最优测量沿子列取极限，利用它和全部右侧探针对易，再用 [Dereziński 定理 54(6)](https://arxiv.org/abs/math-ph/0511030) 识别左侧 Weyl 代数。
4. **第 11–12 节的首项。** 先在有限维用 [Nuradha 等定理 4.18](https://arxiv.org/abs/2611.30038) 的调和重叠误差界。计算本模型的四分之一次幂交替乘积，证明其指数严格大于 $\kappa$。调和重叠本身由一条复指数直线上的积分给出，二阶展开的系数是 $12-\pi^2$。这里的多通道乘积中，各块的维数和谱都在变化。

## 复核范围

脚本逐组比较 40 组 Kummer 解和升阶边界值，检查 60 组径向重叠、16 组 Fock 幂迹与二阶变分、4 组调和界与四因子变分、12 组左右探针乘积和 7 组复指数积分。28 条 Lean 声明覆盖有限代数，包括任意有限次升阶保持同能量 Wronskian、最小旋转代价和两个指数的严格排序。OpenAI Codex 参与推导及核验。前置谱估计、无限维极限和测量上界仍需独立数学审读。这里没有给出 $A$ 与 $Z$ 同时增大时的统一误差。
