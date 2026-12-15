# J　共同径向势与零模交换

## 1　局部 Bessel 界

在固定稍大环上设 $h=1/L$，$L=bk\gg1$。将各已占零模按半径 $b$ 酉缩放为 $u_j$，每个角动量只取一条实归一化解。在 P 的范围内，公共势 $\mathcal V$ 满足 (P9)。取 $Z$ 与内端常数充分大，右侧的半经典一阶范数项可被动能吸收。特别地，不要求这些零模的占据数有正下界。

对任一固定实截断 $\psi$，用 $\psi^2u_j$ 测试零模方程并舍去非负的离心项，有 $\|\psi u_j'\|_2\le C L$，常数与 $j$ 无关。于是对任意 $J\ge1$ 及有限系数列，
$$
 \left\|\sum_{j\ge J}a_j\psi u_j\right\|_2^2
 \le C(1+L/J)\sum_{j\ge J}|a_j|^2 .
 \tag{J1}
$$
事实上，令 $w=r\psi$。对 $j\ne l$，两条方程交叉测试后相减，公共势完全抵消，得到
$$
 (j-l)(j+l+1)\int \psi^2u_ju_l\,dr
 =2\int ww'(u_j u_l'-u_j'u_l)\,dr .
$$
矩阵 $1/(j-l)$ 取零对角，在向量值 $\ell^2$ 上的范数至多 $\pi$，因为对应的 Fourier 乘子为绝对值不超过 $\pi$ 的锯齿函数。再写 $1/(j+l+1)=\int_0^1 t^{j+l}dt$。以右端第一项为例，取两组向量 $t^ja_jw'u_j$ 和 $t^la_lwu_l'$，应用该范数界后对 $t$ 积分，得到
$$
 C L\sum_j |a_j|^2\int_0^1t^{2J}dt\le C(L/J)\sum_j|a_j|^2 .
$$
第二项相同，原 Gram 阵对角至多为常数。这就证明了 (J1)。

## 2　按多极次数估计零模交换

仍在上述环上。$A$ 是任意一组 $j\ge0$ 的已占零模完整壳投影之和。$0\le\chi\le1$ 是固定径向截断，$p_b=L^{-2}\operatorname{Tr}\chi^2 A$。则
$$
 p_b\le C,\qquad
 X[\chi A\chi]\le C\frac{L^2}{b}(1+\ln L)
 \left[\min(1,\sqrt{p_b})+L^{-2}\right].
 \tag{J2}
$$

先取 $1\le J$，对 $J\le j<2J$ 的一组壳，记其投影和为 $A_J$，$N_J=\operatorname{Tr}\chi^2 A_J$。令 $P_j$ 为 $P_j(1)=1$ 的 Legendre 多项式。记 $P_jP_l=\sum_{p=0}^{j+l} c_{jlp}P_p$，其中 $c_{jlp}\ge0$，这是因为每个 $P_j$ 由球谐加法定理给出球面正定核，乘积仍然正定，故各次球谐上的本征值均非负。对倍增块 $P\le p+1<2P$，
$$
 \sum_{p\ {\rm in\ block}}c_{jlp}\le C P/J .
 \tag{J3}
$$
为证此式，取 $q=e^{-1/P}$。块内 $q^p\ge e^{-2}$。用 Legendre 生成函数及正交性得到
$$
 \sum_p q^p c_{jlp}
 =\tfrac12\int_0^\pi
 P_j(\cos\beta)P_l(\cos\beta)
 \frac{(1-q^2)\sin\beta}{(1-2q\cos\beta+q^2)^{3/2}}\,d\beta .
$$
由 Bernstein 界 $|P_j(\cos\beta)|\le C[(j+1)\sin\beta]^{-1/2}$，分子中的 $|P_jP_l|\sin\beta\le C/J$，其余因子积分至多
$C P^{-1}\int_0^\pi(P^{-2}+\beta^2)^{-3/2}d\beta\le CP$。这证明 (J3)。

令 $v_j(r)=r^{-1/4}\chi(r)u_j(r)$。对 $a>0$ 定义
$$
 I_a(j,l)=\int_{\mathbb R}
 |\langle v_l,r^{i\xi}v_j\rangle|^2
 \frac{a\,d\xi}{\pi(a^2+\xi^2)} .
$$
此积分非负。利用 $e^{-a|t|}$ 的 Fourier 表示及恒等式
$$
 \frac{r_<^p}{r_>^{p+1}}
 =(rr')^{-1/2}\exp[-(p+1/2)|\ln r-\ln r'|],
$$
由球谐加法和库仑展开得
$$
 X[\chi A_J\chi]
 =\frac1{4b}\sum_{j,l}d_jd_l
 \sum_{p=0}^{j+l}\frac{c_{jlp}}{2p+1} I_{p+1/2}(j,l).
 \tag{J4}
$$
这里两端都限制在本组中。对 $P\le p+1<2P$，$a=p+1/2$ 与 $a=P$ 的两个 Fourier 权重逐点可比，故 $I_{p+1/2}\le C I_P$。由 (J1) 的对偶式，对每个 $\xi$ 以 $r^{i\xi}v_j$ 作测试，再对总质量为 1 的权重积分，有
$$
 \sum_l I_P(j,l)\le C(1+L/J)\|v_j\|^2.
$$
把 (J3) 代入 (J4)，每个倍增块的系数 $d_jd_l\sum c_{jlp}/(2p+1)$ 至多 $CJ$，总共 $O(1+\ln J)$ 块。于是
$$
 X[\chi A_J\chi]\le C b^{-1}(1+\ln J)(1+L/J)N_J .
 \tag{J5}
$$

在 $J\le C_1L$，使用 $N_J\le C\min(J^2,L^2p_b)$。对交换平方根用三角不等式。令 $s=\min(p_b,1)$，在 $J=L\sqrt s$ 处分开倍增和，可得
$$
 \sum_{J\le C_1L}\sqrt{(1+L/J)N_J}
 \le C\sum_{J\le C_1L}\min\big(\sqrt{LJ},L\sqrt{Ls/J}\big)
 \le CL s^{1/4}.
$$
若 $s=0$ 结论直接成立。

取 $C_1$ 充分大。在 $j>C_1L$，离心势在稍大环上支配公共势。以 $\psi^2u_j$ 测试零模方程，吸收 (P9) 的误差，得 $j^2\|\psi u_j\|^2\le C\|\psi'u_j\|^2$。用两层嵌套截断即得 $\|\chi u_j\|\le Cj^{-2}$，故 $N_J\le CJ^{-2}$。由 (J5)，这些组的交换平方根之和至多 $C b^{-1/2}\sqrt{1+\ln L}/L$。最后 $j=0$ 至多有一条径向解，角积分直接给 $X[\chi A_0\chi]\le C/b$，局部质量至多为 2。合并即得 (J2)。

**外环还会用到一个粗界。** 对任意 $J\le j<2J$，保留 (J3)、(J4)，仅以 $I_P(j,l)\le\|v_j\|^2\|v_l\|^2$ 代替 (J1)。于是
$$
 X[\chi A_J\chi]\le C\frac{1+\ln J}{b J}N_J^2.\tag{J6}
$$
此式只用球谐结构与归一化，对更远的环同样成立。
