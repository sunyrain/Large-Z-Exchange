# 五电子原子节点面附近的 Kohn–Sham 势

Jiangjie Qiu，2026 年 12 月 28 日。英文工作预印本，尚待独立数学审读。OpenAI Codex 协助推导、程序、复算和排版。

[英文论文 PDF](Kohn-Sham-Potentials-near-an-Atomic-Nodal-Plane.pdf) · [LaTeX 源文](Kohn-Sham-Potentials-near-an-Atomic-Nodal-Plane.tex) · [核验程序](check_equator.py) · [结果表](equator.csv) · [运行摘要](equator.log)

## 结论与研究价值

研究对象是固定点核、两种自旋的五电子体系。先取充分大的整数核电荷 $Z$ 并固定，选择真实相互作用基态项中 $L=1,L_z=0,S=S_z=1/2$ 的实 $p_z$ 分量。坐标用 $x=Z x_{\rm phys}$，能量除以 $Z^2$。节点面指首项移除振幅为零的平面。自旋求和密度 $m$ 在每个有限点均严格为正。

### 一、离子响应决定了谷底的前两项

以 $x=r\omega$ 记

$$
m(r\omega)=A(r)\omega_z^2+B(r)(1-\omega_z^2).
$$

定理 1 给出赤道密度相对极轴密度的任意阶渐近展开，且前两阶径向导数可逐项展开。前两项为

$$
\frac{B(r)}{A(r)}
=\sigma_8 r^{-8}+\sigma_9 r^{-9}+O(r^{-10}),\qquad
\sigma_8=16\lambda^2\|\mathcal R^2d_z\Phi\|^2,\qquad
\sigma_9=384 k\lambda^2\langle d_z\Phi,\mathcal R^5d_z\Phi\rangle .
$$

其中 $\lambda=1/Z$，$k=\sqrt{2(E_4-E_5)}$，$\Phi$ 为四电子离子单重基态，$\mathcal R$ 为 $2(H_4-E_4)$ 在其正交补上的逆并在基态线上置零，$d_z$ 是离子四个电子纵坐标之和。两个系数均严格为正。第 3–5 节逐阶控制多极展开的余项，再用两个固定角向积分提取赤道和极轴值，避免对误差直接取角向导数的点值。

### 二、轨道转角给出了势峰中密度反演遗漏的因子

令 $m_t=(1-t)m+t\overline m$，其中 $\overline m=(A+2B)/3$。记对应极轴和赤道系数为 $A_t,B_t$，在赤道中心 $x_S=(S,0,0)$ 定义

$$
w=S\sqrt{B_t(S)/A_t(S)},\qquad
w^2\sim\sigma_8 S^{-6}+t S^2/3 .
$$

令 $S\to\infty$ 且 $S\sqrt t\to0$，允许始终 $t=0$。定理 2 给出一个只依赖该固定离子的常数 $0<\kappa_Z<1$，满足

$$
w^2 V_t(x_S+w y)\ \longrightarrow\
\frac{1-\kappa_Z^2}{2(1+y_3^2)^2}.
$$

收敛在每个固定紧集的本质上确界意义下成立。归一化占据轨道向量在相同尺度上沿大圆弧转过 $\kappa_Z\arctan y_3$，并有一阶导数收敛。单独使用 $\Delta\sqrt{m_t}/(2\sqrt{m_t})$ 会漏掉因子 $1-\kappa_Z^2$。推论 7 进一步给出固定高度 $H>0$ 下的有符号横向积分

$$
w\int_{-H}^{H}V_t\big((S,0)+h,z\big)\,dz
\ \longrightarrow\ \frac{\pi}{4}(1-\kappa_Z^2)
$$

对任意水平半径 $o(S)$ 内的位移 $h$，按水平变量的本质上确界收敛。

### 三、如何排除不同路径的不同极限

- 第 6–7 节用高电荷占据权重锁定唯一负能空间轨道，以及两个反射奇的零能轨道。横向奇轨道在外锥中给出统一正下界。
- 第 8 节在 $t=0$ 以 $r^{3/2}\xi^2 e^{-kr\xi^2/2}$ 作权重，$\xi=z/r$。式 (35) 使径向漂移和横向扩散的伴随主项相消，得到沿半径可积的角向能量。由此找到一列球面，在高度约 $\sqrt r$ 处归一化轨道方向近乎恒定。
- 第 9–10 节以次调和函数和移动边界的比较式 (38) 把这些方向传到任意大半径。先固定比较起始球面并令 $t\to0$，再增大起始半径。两侧极限方向由此确定。
- 第 11 节用整个水平薄层上的极大值原理，把无限维轨道的极限压到一个平面内，解出反正切角。纯态不同极小矩阵共享零能分数占据规范下的局部势，从而决定相同的 $\kappa_Z$。式 (11) 用纯态在高度 $\sqrt R$ 的归一化纵向奇轨道表征该常数。

## 输入与边界

本稿使用两篇配套工作稿。第一篇 *A one-centre obstruction to Kohn–Sham ensemble representation* 的引理 6、命题 7 及其证明给出最低离子通道不消失、尾部和壳上的估计。第二篇 *Kohn–Sham potentials for atomic ground-state densities* 的定理 1、定理 3 和引理 6 给出标量势、填充规则和局部梯度估计。源文在参考文献 [5]、[6] 中列出精确题名与文件名。另有 [Friesecke–Goddard 的高电荷极限](https://arxiv.org/abs/0807.0628) 和 [Fournais 等的球均正性定理](https://arxiv.org/abs/math-ph/0608022)。

- $t>0$ 时使用两种自旋共用的普通标量势 $V_t\in L^{3/2}+L^\infty$。$t=0$ 的势只按局部平方可积且半有界的 Friedrichs 实现理解。两者都将分数占据的能级取零。
- 论文证明 $\kappa_Z$ 的存在、严格范围与路径无关性，没有给出它的数值。式 (5) 的两个离子系数是解析表达式。无一致于 $Z$ 的误差常数，也不涉及固定正 $t$ 的更远尾部。
- 这些结论限于充分高电荷的五电子体系。稿件没有确定中性硼是否满足电荷阈值，也没有导出中性大 $Z$ 交换能的对数项系数。

## 独立复算

在可写的空目录放入 `check_equator.py`，使用 Python 3.10 或更高版本，仅用标准库。

```text
python check_equator.py
```

程序重建 `equator.csv` 和 `equator.log`。36 个有限离子模型共含 108 个方向检验，另有 120 项高斯伴随恒等式、243 次屏障导数和 791 次复轨道方程核对。计算使用精确有理数，全部比较差值为零。模型显式包含两个能隙可混合的奇宇称偶极三重态和一个偶宇称张量。它们检验式 (5) 与逐阶展开的相容性，不能代替真实四电子离子求解或无限维证明。

在另一个可写的空目录放入英文源文，用 XeLaTeX 运行下列命令三次，直至交叉引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Kohn-Sham-Potentials-near-an-Atomic-Nodal-Plane.tex
```

本地核验得到 18 页 PDF，最终构建日志无未解析引用或溢出版心警告。
