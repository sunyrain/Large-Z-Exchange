# 五电子离子的占据轨道展开与关联能常数

Jiangjie Qiu，2026 年 12 月 29 日。英文工作预印本，数学审读待定。OpenAI Codex 协助推导、编程、核验和排版。

[英文稿 PDF](Occupied-Orbitals-and-the-Correlation-Constant-of-Five-Electron-Ions.pdf) · [TeX 源文](Occupied-Orbitals-and-the-Correlation-Constant-of-Five-Electron-Ions.tex) · [独立复算脚本](check_coefficients.py) · [日志](coefficients.log) · [各通道区间](coefficients.csv)

## 研究结论

研究固定五个电子、两种自旋、非相对论点核的高电荷离子。给定任意真实基态系综的总空间密度，先做固定密度的动能极小化，再在全部动能极小态中最小化电子排斥。允许混合态。空间主轴上的 $d=(d_1,d_2,d_3)$ 满足 $d_i\ge0$、$\sum d_i=1$。结果覆盖整个闭单纯形，也允许主轴退化和 $d$ 随 $Z$ 变化。

**定理 2** 将原有的 $O(1/Z)$ 轨道逼近推进到任意固定阶。设 $\lambda=1/Z$，核坐标下把各实轨道乘以其自旋合计占据数的平方根，组成五分量函数 $v_\lambda$。每个固定整数 $N\ge1$ 都有

$$
v_\lambda=\sum_{k=0}^N\lambda^k v_k(d)+O_{H^1(\mathbb R^3)}(\lambda^{N+1}).
$$

系数随 $d$ 在闭单纯形邻域实解析，按同一个有约束线性方程递推。归一化轨道、实际占据、固定球上的局部势也有相应展开。未断言级数收敛，也未要求有限电荷的势具备统一全空间范数界。

**定理 1** 给出物理单位下的关联能常数与秩一附近的过渡。设 $e_2$ 为真实相互作用能量的二阶系数，$Q(d)$ 为式 (13) 的一阶轨道响应最小值。令 $\alpha_\parallel$ 为秩一顶点处主方向占据数关于 $\lambda$ 的一阶导数，$\nu_*\simeq0.12208555286$。

$$
\begin{aligned}
 T_{\rm c}^Z&=-e_2-Q(d)+O(Z^{-1}),\\
 E_{\rm c}^Z&=e_2+Q(d)-\nu_*[\alpha_\parallel-Z(1-\gamma)(1-\max_i d_i)]_++O(Z^{-1}).
\end{aligned}
$$

式中各系数均由与 $Z$ 无关的问题确定。$Q$ 对称、凸且解析，在球对称参数取最小值，在顶点取最大值。固定非顶点参数的正部项最终消失。若 $\alpha_\parallel>0$，该项描述宽度 $1/Z$ 的过渡层。这里没有确定其符号，没有给出 $Q$ 或 $e_2$ 的完整数值。

第 12 节用有限个双核心激发证明 $-e_2-Q(d)>0.03501377540406$ 哈特里，因此对充分大的 $Z$，整族满足 $T_{\rm c}^Z>0.035$、$E_{\rm c}^Z<-0.035$ 哈特里。该数字是统一严格界。未给出适用的具体电荷阈值。

式 (10) 给出交换能的常数项。第 13 节结合[同期行列式响应稿](../response/README.md)，用式 (48) 把行列式代价中的实际有限电荷输入替换为固定的氢样响应问题。式 (49) 表明三个方向系数的一阶项仅测试一阶标量乘子的四次球谐通道。式 (50) 对任意固定阶提取 $(d_i-d_j)^2$ 因子。定理 1–2 不依赖第 13 节。

## 复核路线

| 位置 | 关键检查 |
| --- | --- |
| §§3–5 | 四电子剩余通道的 $1/8$ 能隙给出指数加权控制。核心与 $2s$ 的低模混合依靠占据差保持严格正性。 |
| §§6–8 | 按阶递推，再在对数半径上截断并修正总密度。用两次紧支核心与 $2s$ 旋转校正两个全局约束。余项估计只用形式乘子与真实密度。 |
| §§9–10 | 局部势的规范取分数能级为零。变量变换使约束的线性部分与 $d$ 无关，从而得到凸性。 |
| §11 | 参考态的轨道提升未保留真实占据导数。公共乘子在活跃轨道平方上的积分为零，恰好消掉所缺项。式 (39) 得到非负二次余差。 |
| §12 | 挑选失去两个原核心电子的激发空间。先做低壳正交修正，再在未归一化的对称张量列表上有理消元。 |

前提包括 [Friesecke 与 Goddard 的原子基态分裂](https://arxiv.org/abs/0807.0628)、[Spectrum](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/spectrum) 定理 1–2 的占据空间与收敛界、[Pairs](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/pairs) 第 7 节的二步排斥展开。第 13 节另用 [Determinants](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/determinants) 及同期响应稿。文中区分了 [Kaplan 等的纯态讨论](https://arxiv.org/abs/2007.01917) 和 [Whittingham 与 Burke 的非退化情形](https://doi.org/10.1063/1.1872832)。本稿没有推断中性大原子的交换或关联能渐近。

## 独立复算

Python 3.10 以上，只用标准库。可将脚本单独复制到空目录运行，会重写脚本同目录的 CSV 和日志。

```sh
python -I -B check_coefficients.py
```

核算含 $l=0,\ldots,13$ 的 14 个角动量通道。两种径向积分顺序给出相同有理数。446 个消元主元均严格为正，线性方程逐行代回通过，子空间贡献落在 $[0.03501377540406650,0.03501377540406651]$。另核对三次与四次调和多项式、低模转动、伸缩例和截断指数。这些有限检查不代替连续变分证明，也未离散求解完整的氢样响应问题。

使用含 Latin Modern、AMS、hyperref 和 microtype 的 pdfLaTeX 编译至引用稳定。本版三遍编译，检查了全部 16 页。

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Occupied-Orbitals-and-the-Correlation-Constant-of-Five-Electron-Ions.tex
```
