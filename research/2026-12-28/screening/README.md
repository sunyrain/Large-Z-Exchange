# 中性约化 Hartree–Fock 原子的屏蔽估计与二步极小对密度

**Jiangjie Qiu，2026 年 12 月 28 日，独立研究增补稿。** 数学论证待独立审读。OpenAI Codex 协助推导、代码、核算和排版。

[英文论文 PDF](Screening-and-Ordered-Pairs.pdf) · [TeX 源文](Screening-and-Ordered-Pairs.tex) · [复算代码](check_rhf_screening.py) · [核验记录](rhf_screening.log) · [24 组数值](rhf_screening.csv)

## 结论的对象

固定核，两个自旋，Hartree 单位。先在 $0\le G\le1$、$\operatorname{Tr}G\le Z$ 上极小化

$$
\mathcal E_{\rm rHF}(G)=\operatorname{Tr}(-\Delta/2)G-Z\int\frac{n_G(x)}{|x|}\,dx+\frac12 D(n_G,n_G).
$$

$D$ 表示不含 $1/2$ 的库仑双积分。这个模型只含直接排斥。连续问题的极小矩阵粒子数恰为 $Z$，共同的空间密度 $n$ 唯一且径向。再固定这个 $n$，在恰有 $Z$ 个电子的系综中先使动能最小，再使真实两体库仑排斥最小。任取达到这两步极小的系综 $\Gamma$，使用它自己的有序对密度 $p_\Gamma$ 和一体矩阵 $\gamma$。

本稿在上述模型内验证了此前 *A dual test for ordered pairs in atomic exchange* 的全部试算条件。文中还给出独立的配对证明。取正交换量减局域近似

$$
d_\Gamma^{\rm pair}(x)=\frac12\int\frac{n(x)n(y)-p_\Gamma(x,y)}{|x-y|}\,dy-c_x n(x)^{4/3},\qquad
c_x=\frac34(3/\pi)^{1/3}.
$$

结合第七稿的一体定理，$108\pi^2/(Z\log Z)$ 归一化后的空间极限在 Thomas–Fermi 坐标 $s=Z^{1/3}x$ 为

$$
21\delta_0-4\tau_{\rm TF}(s)\,ds,\qquad \int \tau_{\rm TF}=1.
$$

允许共同紧支撑的有界 Lipschitz 测试族。常数测试另证，给出全空间系数 $17$。尖球累积量按半径作 $L^1$ 平均，尚未证明任一指定半径的逐点极限。第 11 节还说明其总量与同密度约束搜索在零耦合处的右导数的关系。

**这项结论使用约化 Hartree–Fock 模型的自洽密度。** 完整 Hartree–Fock 模型含非局域交换项，真正的相互作用中性原子又有不同的基态密度。本稿没有把两种密度与这里的 $n$ 等同，也没有证明它们达到同一对偶精度。此前稿件中的近核谱窗和一体极限仍需共同审读。

## 两条证明路线

设 $h=Z^{-1/3}$，$r=|x|$，$k(r)=\min(Z,\sqrt{Z/r},r^{-2})$。记 $\tau$ 为物理坐标的中性 TF 密度，$H=-\Delta/2-\Phi$ 为对应算子，$U=(n-\tau)*|x|^{-1}$，$K=H+U+\mu$。$\mu\ge0$ 用于把自洽费米能级移至零。

### 一、直接核对标量势与对偶缺口

$G_*$ 为任一模型极小矩阵。定理 1 给出某个 $\sigma>0$，使

$$
|U|\lesssim Z^{1/3-\sigma}k(r),\qquad
0\le\mu\lesssim Z^{52/79},\qquad
\operatorname{Tr} K G_*-\operatorname{Tr}K\mathbf 1_{\{K<0\}}=0.
$$

这三项分别满足对偶判据要求的 $o((1+\log Z)^{-2})$ 势包络系数、$O(Z^{3/4})$ 常数平移和 $o(Z^{1/3}(1+\log Z)^2)$ 缺口。这里 $G_*$ 与约束密度严格相同。极小矩阵和费米能级都允许简并。

| 论文位置 | 主要步骤 |
| --- | --- |
| 第 2、3 节 | 从中性公式分成局部允许区与外部禁阻区。前者放入互不相交的 Dirichlet 小立方体，后者对已占据态做能量截断，得到 $N(4r)\lesssim r^{-1}+r^{-3/5}N(r/4)^{4/5}$，故球外电子数 $N(r)\lesssim r^{-3}+r^{-1}$。 |
| 第 4 节 | 截取 TF 全负能投影作试算，只需其严格负能投影的库仑偏差估计，导出总谱超额和电场能量的幂次节约。 |
| 第 5、6 节 | 取 $\kappa=61/20>3$，权重 $a$ 在中段如 $r^\kappa$，末段调和。有权试算在外段保留参考投影，粒子数裕量消去未知的正平移。在 $\lvert U/\Phi\rvert\le1/100$ 的区间上得到 $\int a(\lvert\nabla U\rvert^2+U^2/r^2)\lesssim h^{\kappa-5}$。 |
| 第 7 节 | 径向积分把相对误差改进至 $1/200$，连续延拓到 $d_*=c h^{39/79}$。该处球外电子数有匹配下界，局域能量给出 $\mu\lesssim d_*^{-4}$。外段 $h d_*^{-2}=O(Z^{-1/237})$，式 (34) 补齐中段。 |

### 二、绕开对偶定理，直接控制真实有序对

1. 取 $P=\mathbf 1_{\{K<0\}}$ 和 $M=\mathbf 1_{\{K=0\}}$。同一密度的每个动能极小矩阵都写成 $P+\eta$，$0\le\eta\le M$。$M$ 覆盖整个费米本征空间，包括可能未占据的轨道。第 3、8、9 节用角动量截断、近核窄窗、相邻整数核电荷的 TF 缩放与局域谱比较，证明
   $$
   \operatorname{rank}M\lesssim Z^{2/3},\qquad
   I(M)=\iint\frac{\lVert M(x,y)\rVert_{\rm HS}^2}{|x-y|}\,dx\,dy\lesssim Z^{1-\sigma/8}.
   $$
2. 第 10 节保留实际系综。固定粒子数舍入和二次极小性只控制全空间的积分符号。将费米本征空间上的计数波动写成向量值密度，借用库仑核的 $\dot H^{-1}$ 范数与 Hardy 不等式，得到对任意中心 $y$ 的估计
   $$
   \left|\int w(d_\Gamma^{\rm pair}-d_\gamma)\right|
      \lesssim \big(\lVert w\rVert_\infty+
             \operatorname*{ess\,sup}_x |x-y|\,|\nabla w(x)|\big)\,I(M).
   $$
   $w$ 只需实值、有界、在 $y$ 外局部 Lipschitz。常数对平移和伸缩一致。$d_\gamma$ 使用同一系综的 Fock 核。这个幂次估计没有从动能极小性直接推断对密度等于单个行列式的对密度。
3. 第 11 节直接核对第七稿 *A spatial limit for atomic exchange and an exterior obstruction* 定理 1、5 的一体假设，特别是截顶二阶矩。因此第二条路线独立于对偶定理的证明。

## 用到的前期结果

- [Bach 1993，第 297 页式 (11)](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3) 记载 Fefferman–Seco 的 TF 全负谱投影库仑偏差界。对其指数 $\delta_0>0$，文中可取 $\sigma=\min(\delta_0,1/9)/160$。没有优化其值。
- [Solovej 1991](https://doi.org/10.1007/BF01245077) 是约化模型存在性和电离问题的前期工作。本稿给出所用尾部估计的直接证明。
- [12 月 17 日主稿](https://doi.org/10.5281/zenodo.25314882) 第 O 章提供权重试算思路。[近核谱窗增补](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25) 定理 1 用在式 (35)，采用未平移的自洽算子。第七稿第 3 节给出参考谱窗和局域集中估计。所用的是光滑 TF 参考场上的估计。

## 复算方法与数值边界

下列命令在本目录运行，无需下载数据。`--exact` 只需 Python 标准库，核对 Hardy 常数、连续延拓和壳层幂次。完整复算需要 Python 3.10 以上、NumPy 和 SciPy。记录环境为 Python 3.12.10、NumPy 1.26.4、SciPy 1.13.1。

```text
python -I -B check_rhf_screening.py --exact
python -I -B check_rhf_screening.py --csv recomputed.csv
```

径向有限盒的离散算法沿用此前 *Fixed-density exchange on growing nuclear balls* 的质量集中网格和凸组合修正。本次每次线性极小均严格填满 $Z$ 个电子，允许有限盒中的正能级。代码独立求解两种区间的 TF 边值问题，在网格点计算 $|U|/(Z^{1/3}k)$。`max_ratio` 取全部节点，`bulk_ratio` 取 $h/2\le r\le2h$，`core_ratio` 取 $r\le1/Z$。`max_count_weight` 为球外计数乘 $\min(r^3,r)$ 的节点最大值。

- 8 个电荷、每个 3 种网格。粒子数最大绝对误差 $2.8422\times10^{-14}$，离散线性优化缺口最大绝对值 $2.0591\times10^{-6}$ Hartree。浮点末位可能随平台变化。
- $Z=248,500$ 时，定迹有限盒最后填到正能级，表中 `mu_Ha` 为该能级的相反数。以 $Z=248$ 为例，在 2400 节点下把盒半径从 20 改到 40 Bohr，平移由约 $-0.01266$ 变为 $-0.00369$ Hartree。此现象说明尾部对边界敏感。连续模型中 $\mu\ge0$ 由变分原理论证。
- 此处没有拟合 $17$，没有以网格收敛代替连续谱证明，也没有计算实际相互作用原子的二步极小态。

英文稿用 XeLaTeX 编译三次，或运行至交叉引用不再变化。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Screening-and-Ordered-Pairs.tex
```
