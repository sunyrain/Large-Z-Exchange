# Hartree–Dirac 中性原子的非径向交换

Jiangjie Qiu · 2026 年 12 月 28 日 · 英文研究补稿，独立数学审读待完成。OpenAI Codex 协助推导、代码、核验和排版。

[阅读 26 页英文稿](Nonradial-Hartree-Dirac.pdf) · [LaTeX 源文](Nonradial-Hartree-Dirac.tex) · [标准库核验脚本](check_dirac.py) · [小表](dirac.csv) · [复算日志](dirac.log)

## 研究对象和结果

固定核电荷和电子数同为正整数 $Z$，采用两自旋一体收缩，局域项为 $-c_{\rm D}\int n^{4/3}$，其中 $c_{\rm D}>0$ 固定，含通常 Dirac 系数。任取该模型的一个极小密度 $n$。再在**同一密度**和**固定电子数**下，先极小化动能，再在第一步极小态中极小化电子排斥。所有比较都保留第二步系综 $\Gamma$ 自己的一体矩阵 $\gamma$。

- 定理 1 与第 2 节给出存在性、固定迹和费米填充。分裂论证允许实数迹，包含奇数 $Z$。连续空间费米能写成 $-\mu$，其中 $0\le\mu\lesssim Z^{20/27}$。不要求球对称、闭壳层、唯一密度或有限维零能空间。
- 第 5–9 节在 $d=Z^{-5/27}$ 内建立带权比较。旋转平均仅作为线性化方程的竞争者。若 $n_\perp$ 为扣除球平均后的密度，则其库仑能 $D(n_\perp,n_\perp)\lesssim Z^{1-\sigma}$，其中 $\sigma>0$ 与参考投影的谱估计有关。
- 第 7–8 节的引理 6、命题 7 也适用于满足式 (46) 的一般矩阵。若 $\rho$ 是该矩阵的密度，$q$ 是中性 Thomas–Fermi 势完整负谱投影的密度，$\tau$ 是经典密度，则存在 $\eta>0$ 使
  $$\int_{|x|<d}|\rho-q|\lesssim Z^{2/3-\eta},\qquad
  \int_{\mathbb R^3}\left|\rho^{4/3}-q^{4/3}-\tfrac43\tau^{1/3}(\rho-q)\right|
  \lesssim Z^{1-\eta/2}.$$
  这里线性项用经典密度的导数，增量以量子参考密度为基准。式 (46) 的粒子数上界、全局谱超额和带权谱超额均在本模型中逐项验证。对其他矩阵需另验。
- 第 10–13 节在内区估计完整费米能级的交换积分，外区只对实际占据求和。定理 2 对任意中心 $y$ 给出
  $$\left|\int w(d_\Gamma^{\rm pair}-d_\gamma)\right|
     \lesssim Z^{1-\varepsilon}
      \left(\|w\|_\infty+\operatorname*{ess\,sup}_x |x-y|\,|\nabla w(x)|\right).$$
  这里的配对密度来自实际第二步极小系综。式 (67) 用到第二步极小性，第一步动能极小单独不能替代该符号。
- 第 14 节结合前稿的一体结果，令 $h=Z^{-1/3}$，对紧支 Lipschitz 测试 $f$ 以及 $f=1$ 得到
  $$\frac{108\pi^2}{Z\log Z}\int f(x/h)d_\Gamma^{\rm pair}(x)\,dx
    \longrightarrow 21f(0)-4\int f(s)\tau_{\rm TF}(s)\,ds.$$
  总量为 17。交换采用正的交换幅值减局域项的符号，第二个电子的空间位置始终不限。球截断给出半径平均意义下的收敛，未由此推出指定锐半径的配对结论。

## 建议审读顺序

1. 先查第 2 节的守迹分裂、逸出团簇的零能占据情形及费米能符号。存在性沿用 [Anantharaman 与 Cancès](https://doi.org/10.1016/j.anihpc.2009.06.003) 的变分思路，文中给出本幂次所需论证。
2. 查式 (22)、(27)–(31)、(39)。径向部分用牛顿公式和 Hardy 不等式，零角均值部分用球面谱隙 2。试探密度参数没有预设上界。非线性项在证明带权估计时单独吸收。
3. 查第 7 节的两种缩放。$\Phi_s=s^{-1}\Phi(\cdot/s)$ 的电子源为 $s^{-3}\tau(\cdot/s)$，Weyl 密度为 $s^{-3/2}\tau(\cdot/s)$。两者分开估计。第 8 节保留初始谱窗迹，在 $\lambda=Z^{\theta/7}$ 处改用局部带权谱超额。
4. 查式 (61) 的绝对谱矩、式 (68) 的外端占据数、式 (70) 的全空间乘子。后者逐分量处理，允许零能空间无限维。仅在最后一步调用前稿的一体极限。

## 有限例与复算

第 15 节把三个电子限制在旋转不变的四个空间轨道及两种自旋中。一个径向核轨道与完整的三个 $p$ 轨道径向分离。用实对称占据矩阵刻画所有允许密度。命题 9 直接证明两种系数下的全局极小密度。表中 $Q_k$ 为占据与空穴项，$T_k$ 是实际涨落积分，末列是式 (75) 的差值，等于有序对修正的两倍。

| 局域系数 | 极小密度 | $D(n_\perp,n_\perp)$ | $Q_k$ | $T_k$ | $Q_k-T_k$ |
|---|---|---:|---:|---:|---:|
| $1/50$ | 球对称 | 0 | 0.581237 | 0.198988 | 0.382249 |
| $c_x$ | 轴对称 | 0.079595 | 0.289046 | 0 | 0.289046 |

有限例的窄径向壳使费米能为正，体现了缺少远处低能态的有限基组效应。该例仅检验旋转与协方差机制，不能作为连续原子破缺球对称或大 $Z$ 系数的数值证据。

在文件所在目录运行 Python 3.10 以上版本，无需第三方包和网络。

```text
python check_dirac.py --output reproduced.csv
```

脚本用有理数核验指数和有限例的极小性充分条件，另以 24、48、96 阶 Gauss–Legendre 积分核算径向库仑核、角矩、费米能分裂、占据与空穴项以及真实方差。末两阶逐项差异须小于或等于 $5\times10^{-10}\max(1,|\mathrm{value}|)$。浮点结果不作严格区间包络。默认输出 `dirac.csv`，标准输出见 `dirac.log`。可在新目录单独运行脚本。

源文使用 XeLaTeX，建议执行三次或直至交叉引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Nonradial-Hartree-Dirac.tex
```

## 依赖与边界

费米能级与二步配对估计不以系数 17 为前提。文中使用 Fefferman–Seco 对中性参考负谱投影的库仑误差估计，见 [Bach 第 297 页式 (11)](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3)，还使用 [12 月 25 日核窗稿](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25) 的定理 1 和前稿 *A spatial limit for atomic exchange and an exterior obstruction* 的第 3 节局部谱估计。空间极限另依赖该前稿定理 1、5，包含此前参考投影计算，尚待独立审读。

本文的自洽密度属于局域 Hartree–Dirac 模型。与库仑多体原子相互作用基态的密度、非局域 Hartree–Fock 交换算子及自旋分辨局域泛函之间的转换均未在这里证明。
