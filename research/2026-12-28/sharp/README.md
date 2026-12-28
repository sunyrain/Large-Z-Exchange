# 自洽中性约化 Hartree–Fock 原子在任意凸集上的二步极小交换

Jiangjie Qiu · 2026 年 12 月 28 日 · 研究增补稿，数学论证待独立审读。OpenAI Codex 协助推导、编程、核算和排版。

[英文稿，20 页](Sharp-Ordered-Pairs.pdf) · [LaTeX 源文](Sharp-Ordered-Pairs.tex) · [复算脚本](check_sharp.py) · [36 行数据](sharp.csv) · [运行日志](sharp.log)

## 直接结论

取两自旋中性约化 Hartree–Fock 模型的自洽极小密度 $n$。固定该密度和粒子数 $Z$，先极小化系综动能，再在全部动能极小者中极小化真实两体库仑排斥。任取两步都达到极小的系综 $\Gamma$，始终使用它自己的有序对密度 $p_\Gamma$ 和完整一体矩阵 $\gamma$。不要求 $\Gamma$、$\gamma$ 或 $p_\Gamma$ 具有球对称性。

按正交换幅值减局域近似的约定，记

$$
d_\Gamma^{\rm pair}(x)=\frac12\int\frac{n(x)n(y)-p_\Gamma(x,y)}{|x-y|}\,dy-c_x n(x)^{4/3},\qquad
d_\gamma(x)=\frac12\int\frac{\|\gamma(x,y)\|_{\rm HS}^2}{|x-y|}\,dy-c_x n(x)^{4/3}.
$$

定理 1 给出

$$
\sup_{C\ {\rm convex}}\left|\int_C (d_\Gamma^{\rm pair}-d_\gamma)\right|
\lesssim Z^{107/108}(1+\log Z).
$$

凸集 $C$ 可以随 $Z$ 任意移动、伸缩，也可无界。只限制第一个坐标，另一个坐标积分覆盖全空间。这个比较不使用对数项系数，也没有取被积函数绝对值后的全空间结论。

## 对数项如何分布

写 $X=Z^{1/3}$、$h=X^{-1}$。在 Thomas–Fermi 坐标 $z=x/h$ 上，令

$$
d\nu_Z(z)=\frac{\mathbf1_{\{X^{-2}<|z|<1\}}}{8\pi\log X\,|z|^3}\,dz.
$$

这是从核长度到 Thomas–Fermi 长度之间按对数半径均分的概率质量。定理 2 在第 11 节列明的一体比较与参考谱输入基础上给出

$$
\sup_{C\ {\rm convex}}
\left|\frac{108\pi^2}{Z\log Z}\int_{hC}d_\Gamma^{\rm pair}
      -21\nu_Z(C)+4\int_C\tau_{\rm TF}(z)\,dz\right|\longrightarrow0.
$$

这里 $\tau_{\rm TF}$ 是质量一的中性 Thomas–Fermi 密度。该式也适用于同密度下任意动能极小矩阵的 $d_G$ 和中性参考投影的 $d_Q$。几个直接检验如下。

* 全空间取值趋于 $17$，过核半空间取值趋于 $17/2$。
* 物理半径 $Z^{-1+\alpha}$ 的中心球，$0<\alpha<2/3$ 固定，取值趋于 $63\alpha/2$。
* 固定凸集的核项为 $21$ 乘以从核向外、在足够小正半径内属于该集合的立体角比例。与核相切的球取得一半核项，与边界是否纳入无关。

## 证明的关键检查点

| 位置 | 独立作用 |
| --- | --- |
| 第 2 至 4 节 | 只借用前稿的自洽屏蔽与基本对角估计，证明实际径向场的局部 $C^2$ 比较。在两个势峰分别重新定心，再迁移 Fefferman–Seco 的参考作用量曲率。 |
| 第 5 至 6 节 | Airy 转折点的内区保留一阶系统，避免依赖实际场的三阶导数。按短角动量区间计数，以控制完整费米能级 $M$，包括未占据部分。 |
| 第 7 至 8 节 | 得到 $\operatorname{rank}M\lesssim X^{5/3}$、$I(M)\lesssim X^{8/3}(1+\log Z)$ 和 $\sup_{t>0} t^{5/2}h^3 n_M(ht)\lesssim X^{7/4}$。 |
| 第 9 至 10 节 | 二次极小只提供全局积分符号。以实际计数涨落的库仑能、点态上界和凸集界面迹估计处理锐边界。相对宽度 $X^{-11/18}$ 平衡两个误差。 |
| 第 11 节 | 单独控制锐截断最后一个环带，扩展参考谱的全半径累计公式。对凸集按射线取区间差，避免在球对称性未知的配对密度上直接作径向替换。 |

定理 1 和 3 不假设无偶然简并。第 4 节引用的 [Fefferman–Seco 曲率定理](https://empslocal.ex.ac.uk/people/staff/mrwatkin/zeta/seco4.pdf) 是已有计算机辅助证明，本稿没有重做其区间算术。定理 2 另依赖此前关于一体交换、纯库仑投影、核区比较和中性参考外区的工作稿，这些输入各自保留待审状态。文末列出论文名和章节。

**适用范围**　本稿使用自洽直接场。另稿 *An order Z log Z discrepancy for screened atoms* 的反例说明，外加正的中性屏蔽本身不足以保证二步配对替换。这里没有认定真实相互作用原子的密度等于直接模型密度，也没有把非径向 Hartree–Dirac 场包括在定理 1 中。

## 独立复算

Python 3.10 以上，需 NumPy 与 SciPy。验证环境为 Python 3.12.10、NumPy 1.26.4、SciPy 1.13.1。在本目录执行

~~~text
python check_sharp.py
~~~

脚本不读取外部数据，单线程重建 [sharp.csv](sharp.csv)。它以分数精确核对估计的指数平衡，比较 21 个移动半空间的解析和数值质量，并在可解场、中性参考场、仅具两阶连续导数的扰动场上核对 36 个径向相位。每组比较三个网格与两种求积阶数。可解场 $\alpha_n$ 的最大绝对误差小于 $2\times10^{-12}$。表中相位与曲率是浮点诊断，没有定向误差认证。它们不构成自洽场的数值构造、曲率定理的区间验证或对数项系数的拟合。

用带 Latin Modern 的 XeLaTeX 编译下列命令三次，或运行至交叉引用稳定。

~~~text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Sharp-Ordered-Pairs.tex
~~~
