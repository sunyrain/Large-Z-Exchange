# 任意固定对数阶的隐式占据计数

正文见 [Implicit-Count.tex](Implicit-Count.tex)。这是固定核球上自然占据数的研究草稿，依赖 [Nuclear-State](Nuclear-State.tex)、[Spectral-Response](Spectral-Response.tex)、[Natural-Orbitals](Natural-Orbitals.tex)、[Contact-Weyl](Contact-Weyl.tex)、[Transition-Weyl](Transition-Weyl.tex)、[Edge-Profile](Edge-Profile.tex) 与 [Matched-Transition](Matched-Transition.tex) 的解析输入，需独立同行审读。

## 统一公式

令 \(w>1\) 满足 \(2w\log w=\log Z\)，\(L=\log w\)，\(s_i=6i/(dw^3)\)，\(A_i=Zw^4\sqrt{\lambda_i(G_d)}\)。记 \(p=\Pi_{\rm sc}(x,x)\)，\(c=R^2-(x\cdot\theta)^2\)，\(a=|x\times\theta|/\sqrt c\)，\(b_*=4\pi p(x)c^2\)。以 \(B_R(a)\) 表示 Edge-Profile 的角向第二系数，取 \(\sigma=w^{-1}\log(t/w^4)\)，对各 \(a\) 解

\[
  2L(\rho-1)+2\rho\log\rho-\rho B_R(a)+\sigma=0,\qquad 1/2\le\rho\le2.
\]

记根为 \(\rho_{L,\sigma}(a)\)。对 \(t\ge t_0>0,\ \sigma\le L/4\)，存在固定 \(\delta>0\)，使

\[
 \frac6{dw^3}\#\{i:A_i>t\}
 =\frac{1}{4\pi^3}\int_{D\times S^2}c^{-3/2}
     \max\{\rho_{L,\sigma}(a)^3,(b_*/t)^{3/4}\}\,dx\,d\theta+O_{R,t_0}(w^{-\delta}).
\]

对氢负谱压缩，同一计数去掉最大值中的接触项，误差为 \(O_R(w^{-1/2})\)。真实谱的余项小于每个固定的 \(L^{-q}\)。在固定正阈值紧区间内可将 \(\sigma\) 改为零，得到只含 \(L,t\) 的统一隐式表达。

写 \(\rho_L=\rho_{L,0}\)，\(S_L=2\int_0^1 a\rho_L(a)^3\,da\)，\(T_L=4\pi R^4p(0)/\rho_L(0)^4\)。任取固定 \(q,\gamma>0\)，有

- 若 \(s_i-S_L\sim\gamma L^{-q}\)，则 \(A_i=T_L(1-(32\pi R^3\gamma)^{1/4}L^{-q/4}+o(L^{-q/4}))\)。
- 若 \(S_L-s_i\sim\gamma L^{-q}\)，则 \(\log A_i\sim(2/3)\gamma wL^{1-q}\)。

这里的 \(T_L\) 不能一律替换成 \(4\pi R^4p(0)\)，在足够窄的对数层中，自身的位移会超过所求修正项。

## 上一稿中心内的下一临界层

用 \(\langle f\rangle=2\int_0^1 a f(a)\,da\)，\(H_R=\langle B_R\rangle\)。则

\[
 S_L^{1/3}=1+\frac{H_R}{2L}+
    \frac{\gamma_*}{L^2}+O_R(L^{-3}),\qquad
 \gamma_*=\frac{\langle B_R^2\rangle-H_R}{2}-\frac{H_R^2}{4}.
\]

若 \(s_i^{1/3}=1+H_R/(2L)+\gamma/L^2+o(L^{-2})\)，当 \(\gamma>\gamma_*\) 时首个相对修正为 \(-(96\pi R^3(\gamma-\gamma_*))^{1/4}L^{-1/2}\)。当 \(\gamma<\gamma_*\) 时，\(\log A_i\sim2(\gamma_*-\gamma)w/L\)。正好落在 \(\gamma=\gamma_*\) 的条件仍不足以唯一决定振幅，取 \(s_i\) 最接近 \(S_L\pm L^{-3}\) 即得到不同极限。

## 审读重点

1. **正交范数无需先取连续极限再求导。** 在 \(z=x^{-1/2}\) 坐标上，Edge-Profile 的极值测度密度至多一。将其累积质量乘 \(\ell\) 后在氢能级网格舍入，增量只能是零或一，且全部饱和节点均被选中。所得点计数与连续累积质量在所有区间的差有统一上界。反正弦测度的局部质量界又保证最后一个节点的主量子数至多 \(O((\ell+j+2)^2)\)。截断对数、比较总变差，误差为 \(O(\log(\ell+j+2))\)。上界用 \(j\) 个零点，未选节点势不超过内区势。下界用 \(j+1\) 点的 Lagrange 首项公式，被选节点势不低于内区势。

2. **通道端点和指标计数。** \(B_R(a)=\log(R/2)+2+a\int_a^1\log(v(u)/2)u^{-2}\,du\)，其中 \(u=\sin v/v\)。此式把 \(a\downarrow0\) 时的表观对数发散抵消。模型对固定角动量的总次数导数至多 \(-2\log N+C_R\)，故通道误差只移动 \(O_R(1+w/((\ell+1)L))\) 个级次，计入磁简并和自旋后的总移动为 \(O_R(w^2)\)。格点计数用总次数步长二，边界有统一 \(1/2\)-Hölder 模。

3. **零能小窗的稳定外推。** 深壳截止只需 \(M=m^{40}\)，\(m=\lfloor w\rfloor\)。径向梯算符给出小窗首项泛函的精确阶乘上界。选 \(n_i=\lfloor m^5/i\rfloor\)，缩放后的能量接近 \(i^2\)。理想插值系数绝对值为 \(2(m!)^2/((m-i)!(m+i)!)\le2\)，舍入后保持有界。小窗相对误差 \(O_R(m^{-32})\)，中间正能带可用 \(O_R((\log w)^3)\) 秩近似。

4. **真实接触谱的误差。** Matched-Transition 的有限指标估计保留截止半径与奇异指标的参数，改取 \(\varepsilon=w^{-\kappa_0}\)，\(r_0=\lfloor w^{3-\lambda}\rfloor\)，先选小的 \(\kappa_0\)，再取 \(0<\lambda<\kappa_0/16\)。联合多项式算子和波包计数的频率截断改为 \(w^{\pm1/1000}\)，坏区域宽度为 \(w^{-1/32}\)。所有归一化误差均有负幂，但没有主张最优幂次。

5. **隐式边界的几何。** 联合主符号满足 \(J/A=|x\times\theta|/\sqrt c=a\)，与频率径长无关。用 \(r=\sqrt c|\xi|\) 后只需与标量根 \(\rho_L(a)\) 比较。角向模为 \(O_R(r(1+|\log r|)/L)\) 的根偏移，足以在每个固定对数层内保留核位置的四次幂体积系数。

## 有限检查

- [check_implicit.py](check_implicit.py) 对 7 组参数用两种积分网格复核共 29 个离散选点。342 组有理数插值算例的最大绝对系数约 1.95918。另核验 75 组边界根和符号级数、第二临界位移。
- [ImplicitCount.lean](ImplicitCount.lean) 经 Lean 4.24.0 零信任及警告视为错误的模式通过，27 份公理日志通过检查，含累积舍入、节点间距、阶乘界、幂次比较及临界系数。有限检查未形式化连续谱与多体估计。
- 固定 \(R>0\) 和 \(t_0>0\) 是本稿范围。本文没有解析比幂次余项还窄的所有子层，也没有给出相邻单个能级间距。
