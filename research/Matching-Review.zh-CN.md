# 临界壳与接触谱的两项匹配

正文见 [Matched-Transition.tex](Matched-Transition.tex)。本稿把 [Transition-Weyl](Transition-Weyl.tex) 的固定指标比例与 [Edge-Profile](Edge-Profile.tex) 的对数临界层联系起来。还使用 [Nuclear-State](Nuclear-State.tex)、[Natural-Orbitals](Natural-Orbitals.tex)、[Contact-Weyl](Contact-Weyl.tex) 的解析估计。全文为待独立审读的研究草稿。

第 4 节沿用 [Guruswami 和 Sinop 的列体积抽样方法](https://arxiv.org/abs/1104.1732)，把有限维的期望恒等式推广到通道内可数个平方可和列，再用相邻奇异值阈值控制子空间。

## 新结论

取 \(2w\log w=\log Z\) 的精确正根 \(w>1\)，\(L=\log w\)，\(\Delta_*=w^3/L\)。以 \(p=\Pi_{\rm sc}(x,x)\) 表示单自旋氢密度，\(B_R\) 表示 Edge-Profile 的角动量第二系数，\(H_R=2\int_0^1 a B_R(a)\,da\)。令 \(c=R^2-(x\cdot\theta)^2\)，\(\alpha=|x\times\theta|/\sqrt c\)，\(b_*=4\pi p(x)c^2\)。对任何固定正阈值紧区间，一致地有

\[
 \#\{i:Zw^4\sqrt{\lambda_i(G_d)}>t\}
 =\frac{dw^3}{6}\mathcal N_R(t)
  +\frac{d\Delta_*}{4}\mathcal P_R(t)+o(\Delta_*).
\]

第一项为 Transition-Weyl 的函数，第二项为

\[
 \mathcal P_R(t)=\frac1{4\pi^3}
 \int_{D\times S^2} c^{-3/2} B_R(\alpha)
                        {\bf1}_{b_*\le t}\,dx\,d\theta.
\]

中心必须取精确根，一阶等价的 \(L_Z/2\) 不足以代入这条二阶公式。固定比例 \(s_i=6i/(dw^3)>1\) 在紧区间内，令 \(t_i=\mathcal N_R^{-1}(s_i)\)，则归一化振幅的修正为 \(-3\mathcal P_R(t_i)/(2L\mathcal N'_R(t_i))\)。

设 \(W_i=(6i/d)^{1/3}\)，\((W_i-w)L/w\to\beta\)，\(t_*=4\pi R^4p(0)\)。当 \(2\beta>H_R\) 时，

\[
 Zw^4\sqrt{\lambda_i(G_d)}
 =t_*\left[1-\left(\frac{48\pi R^3(2\beta-H_R)}{L}\right)^{1/4}
                 +o(L^{-1/4})\right].
\]

这消除了 Edge-Profile 在临界层右侧的对数间隔。左侧 \(2\beta<H_R\) 的指数尺度仍由 Edge-Profile 描述。若只有 \(2\beta=H_R\)，取两侧的对角序列可分别得到极限 \(t_*\) 或无穷，因而该中心条件仍不能唯一指定振幅。

## 审查时建议特别关注

1. **接触项的有限指标误差。** Contact-Weyl 的统一首项本身不足以处理第二项。这里只考虑大 \(Z\)，可以把能量截止固定在 1。对高能列 \(v\)，局部 \(H^2_x\) 范数为 \(O(Z^{-1})\)，而带 \(A^{2b}\) 计数权重后范数一致有界，在各导数上使用 Cauchy 得带 \(A^b\) 权重的 \(O(Z^{-1/2})\)。离核区取 \(\varepsilon=L^{-10}\)，有限阶导数和局部截断的代价只增长为固定的 \(\varepsilon^{-1}\) 幂。核内小区域用 \(\varepsilon^{3/2}\) 的小集估计。在 \(r_0=\lfloor w^3/L^2\rfloor\) 处，放大 \(w^4\) 后的列误差为 \(o(L^{-10})\)，足以再做 Gram 比较。不能把定性弱奇异值极限直接当成该误差。

2. **两个阈值与选列。** 用氢振幅 \(Z^{-1}e^{\pm\sqrt w}\) 定义两组方向。它们的秩差是 \(o(\Delta_*)\)，可直接丢掉。每个通道取低阈值给出的列数 \(k\)，按所选列 Gram 行列式赋权。剩余平方误差的平均等于 \((k+1)e_{k+1}/e_k\)，因为每个 \(k+1\) 元子集被计数 \(k+1\) 次。所选列的张成空间几乎包含高阈值方向。两个阈值间的方向按秩处理，避免被 \(w^4 K\) 的大范数放大。再用对任意选列均成立的径向行列式界换成多项式投影，总 Hilbert–Schmidt 距离平方 \(O_R(w^2)\)。

3. **联合多项式算子。** 球上的次数算子与角拉普拉斯有共同本征基，对应 \(n(n+3)\)、\(\ell(\ell+1)\)。多项式筛选的临界次数随 \(\ell/w\) 变化。先固定端点裁剪 \(\eta\)，使 \(B_\eta\) 有有限 Lipschitz 常数，最终再令 \(\eta\downarrow0\)。丢弃两端方向的秩代价是 \(O_R(\eta\Delta_*)+o_\eta(\Delta_*)\)。

4. **定量波包计数。** 波包宽度 \(w^{-1/2}\)，谱边界排除宽度 \(w^{-1/16}\)。对两个算子同时应用近似本征向量估计，并直接检验正算子的谱投影。相空间边界改用 \(\rho=\sqrt c|\xi|\)，此时角动量是 \(\alpha\rho\)，边界的径向增量有固定正下界。权重 \(c^{-3/2}\) 在 \(D\times S^2\) 上的积分为 \(4\pi^3\)。频率尾先由外层乘子和 Parseval 控制，不需要把多项式投影与 Fourier 截断交换。

5. **二阶系数的符号。** 已占方向贡献完整 \(H_R\)。移动边界还从接触谱中扣去 \(b_*>t\) 部分的角平均。两者相减才留下 \(b_*\le t\) 的积分。若把两个谱的计数直接相加，就会重复计算边界内的方向。临界层右侧的 \(48\pi R^3\) 来自一阶计数的上端点四次幂 \(1/(32\pi R^3)\) 和两项计数归一化之比 \(6/4\)。

## 校验与限制

- [check_matching.py](check_matching.py) 以 SymPy 精确核验 9 组复矩阵的选列恒等式，并在 84 维单项式空间直接构造两个微分算子，检验交换性及联合特征多项式。另以常密度、线性角函数的可解模型对四个阈值独立积分，导数与二阶公式之差均小于 \(10^{-17}\)。
- [MatchedTransition.lean](MatchedTransition.lean) 由 Lean 4.24.0 在零信任、警告视为错误的模式下通过，25 份公理日志检查通过。它验证有限加权选择、投影代数、符号和阈值常数等部分，未形式化多体解析估计和连续谱极限。
- 固定核球、固定正阈值紧区间和真实基态集合是适用范围。本文没有给出 \(2\beta=H_R\) 内更窄子层的统一能级公式，也没有声称能在任意伸缩半径下交换极限。
