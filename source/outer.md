# O　屏蔽区加权谱超额的变分估计

本节采用[外电子半径研究](https://github.com/openai/math/tree/main/preprints/Uniform-excess-charge-for-Coulomb-molecules-and-the-outer-radius-of-neutral-atoms-September-24-2026)中的条件测量与两份费米空间混合的思路。所需电子数估计将由同一变分不等式推出。试探输出允许粒子数波动。我们专门选择径向权和密度响应来控制输出粒子数，避免使用各粒子数扇区的精细能差估计。

沿用 E 的 $G,\tau,\Phi,H,Q,q$。取密度为 $n\in\mathcal N_Z$ 的基态系综，其一体矩阵为 $G$。对 $G$ 的估计先在系综的每个归一化纯态 $\Psi$ 上证明，再按谱权重求和。记 $P_u=u*|x|^{-1}$，$D(u,v)=\int uP_v$，双线性型不含 $1/2$。对有界实截断 $f$ 与正收缩 $P$ 写
$$
\mathcal D_f(P)=\operatorname{Tr}H f P f-\operatorname{Tr}(HQf^2)\ge0 .
$$
非负性由 $H\ge HQ$ 及 $fPf\le f^2$ 得到。取
$$
\kappa=5/2,\qquad h=Z^{-1/3},\qquad B=h^{\kappa-5}=Z^{5/6},
\qquad d=Z^{-5/27},\qquad d^{\kappa-7}=B.
$$

**命题。** 存在光滑非减径向权 $a\asymp\min(d,\max(r,h))^\kappa$，使
$$
\mathcal D_{\sqrt a}(G)+\mathcal D_{\sqrt a}(\gamma)\le C B, \tag{O1}
$$
其中 $\gamma$ 为密度 $n$ 的任意一体动能极小矩阵。对 $h\le b\le d$，若 $\chi_b(x)=\chi(x/b)$，$\chi$ 光滑紧支于固定离核环上，或光滑且在一个固定球外恒为 1、在核旁恒为零，则
$$
\mathcal D_{\chi_b}(\gamma)\le C_\chi b^{-\kappa}B,\qquad
 b^2\mathcal D_{\chi_b}(\gamma)\le C_\chi Z(b/h)^{2-\kappa}. \tag{O2}
$$
同样的估计适用于 $G$。在此范围内还将得到 $\mathbb E N_{>b}^2\le C b^{-6}$，其中 $N_{>b}$ 是构型中半径大于 $b$ 的电子数。

## 1　径向权与谱工具

以下只需处理充分大的 $Z$。在 Hartree 单位下 $\tau=(2\Phi)^{3/2}/(3\pi^2)$。由 TF 尺度律和 Sommerfeld 远尾，$4\pi r^2\tau/\Phi\longrightarrow12$ 于 $r/h\to\infty$，并且全局有界。固定 $L$ 足够大，使 $r\ge H_0=Lh$ 时 $4\pi r^2\tau/\Phi\ge11.9$。此区 $\Phi\asymp r^{-4}$，各阶导数为 $O_j(r^{-4-j})$。

设 $s=\ln r$，$g=\partial_s\ln a$，$u=r^2\Delta a/a=\partial_s g+g+g^2$。取 $a(H_0)=H_0^\kappa$。令 $g=0$ 于 $r\le H_0$，随后在一个固定对数长度内光滑非减至 $\kappa$，使 $0\le\partial_s g\le1/10$。保持 $g=\kappa$ 至 $r=d/2$，再解
$$
\partial_s g=-\eta(r/d)(g+g^2),
$$
其中光滑 $0\le\eta\le1$ 在 $[0,1/2]$ 为零，在 $[1,\infty)$ 为 1。这样 $0\le g\le\kappa$，$0\le u\le8.85$，而 $r\ge d$ 时 $a$ 为有界径向调和函数，$a(\infty)=a(d)(1+g(d))$。所需的可比性随即成立。记
$$
t=\frac{\Phi\Delta a}{4\pi a\tau},\qquad
0\le t\le\tfrac34,\qquad \operatorname{supp}t\subset[H_0,d].
$$
$t$ 对 $s$ 的一阶导数一致有界。这个函数同时决定静电型的补偿和试探粒子数。

令 $Q_\nu=\mathbf1_{-\Delta/2-\nu\Phi<0}$，$q_\nu=\rho_{Q_\nu}$。对 $\nu\ge 1/4$ 及 $H_0/2<r\asymp R<2d$，
$$
|q_\nu-\nu^{3/2}\tau|\le C\nu R^{-5}. \tag{O4}
$$
这里的谱投影可随参数作可测选择。势的相对界为零，在 $\nu$ 的紧区间上预解式依范数连续，再以有界连续函数逐点逼近负半轴的指标函数即可。式 (O4) 是短时局部 Weyl 对角估计。按 $R$ 缩放长度，按 $\nu R^{-4}$ 缩放能量，半经典参数为 $R/\sqrt\nu$。归一化势在单位环上一致光滑，严格负且离零。单点余项为 $O(R^{-3}(R/\sqrt\nu)^{-2})$，深负谱用 E 的局部引理。$Q_\nu$ 对每个 $\nu$ 都有有限秩，因为 $\int\Phi^{3/2}<\infty$，可用 Cwikel–Lieb–Rozenblum 界。对于 $r\ge1$、$\nu=1$，同一局部引理取 $k=K_0/r$，$K_0$ 固定充分大，给出 $q\le C r^{-3}$。

由 E 的内环界、核尺度界和 $q\le C r^{-3}$ 于 $r\ge1$，
$$
\int a r^2|q-\tau|^2\le C B,\qquad
\int_{r\le H_0}a|q-\tau|\le C h^{\kappa-2}. \tag{O5}
$$
确实，$r<h$ 时 $|q-\tau|\le C Z/r^2$，$h<r<1$ 用 $C r^{-5}$，$r>1$ 用 $C r^{-3}$。同理 $\int a\tau\le C h^{\kappa-3}$。

## 2　中性样本的计数与静电型

对真实电子位置样本 $X=(x_1,\ldots,x_Z)$，记 $r_i=|x_i|$。令 $S_i$ 是中心 $x_i$、半径 $u_i$ 的非负光滑径向单位球团，采用同一单位球模板。固定小常数 $\zeta>0$。取 $u_i=\zeta\sqrt{\max(r_i,Z^{-1})/Z}$ 于 $r_i\le h$，在 $h<r_i<1$ 取 $\zeta r_i^2$，在 $r_i\ge1$ 取 $\zeta$。宽度函数 Lipschitz。写
$$
S=\sum_iS_i,\quad \sigma=S-\tau,\quad
\phi=P_\sigma,\quad \phi_0(r)=\frac1{4\pi}\int_{\mathbb S^2}\phi(r\omega)d\omega,\quad
\mathcal I=\int a(|\nabla\phi|^2+\phi^2/r^2).
$$
每个样本的总质量为 $Z$。由 Newton 定理，
$$
\Phi(r)-\phi_0(r)=\int_{|y|>r}(1/r-1/|y|) S(y)\,dy\ge0.
$$
记 $z=\phi_0/\Phi\le1$。若 $h\le R\le1$，则中心在 $|x_i|>R$ 的球团都在 $|y|>3R/4$，故 $R/4<r<R/2$ 时上式右端至少为 $c N_{>R}/R$。在该环上平方积分得
$$
N_{>R}^2\le C R^{-6}+C R\mathcal I/a(R). \tag{O3a}
$$
下界半径可放宽到 $c_0 h$，常数依赖固定的 $c_0>0$。特别地，对 $h\le R\le d$，
$$
a(R)R^{-2}N_{>R}\le C a(R)R^{-5}
 +C\sqrt{a(R)R^{-3}}\,\sqrt{\mathcal I}.
$$
按倍增环求和，$\sum a(R)R^{-5}\le C B$，$\sum\sqrt{a(R)R^{-3}}\le C h^{(\kappa-3)/2}$。$r>d$ 处可直接用 $a\le C d^\kappa$ 和 $N_{>d}$。因此每个 $\epsilon>0$ 都有
$$
\int (|\nabla\sqrt a|^2+|\nabla\sqrt{1-a}|^2)n_G
\le\epsilon\mathbb E\mathcal I+C_\epsilon B . \tag{O3}
$$
对 $q$ 相应左端为 $O(B)$，直接用投影对角界即可。这里和以下各处 $\mathcal I$ 对固定 $Z$ 有一致有限上界，因为球团有正的最小宽度，且可用无权 Hardy 不等式。以下各吸收步骤并未假设其所求的渐近界。

取 $F=\sqrt{ra}\,\phi$。由 $-\Delta\phi=4\pi\sigma$ 和分部积分，
$$
\begin{aligned}
4\pi D(\sigma,a\sigma)
&=\int a|\nabla\phi|^2-\tfrac12\int (\Delta a)\phi^2\\
&=\int_{\mathbb R\times\mathbb S^2}
\left(|\partial_s F|^2+|\nabla_\omega F|^2+\tfrac{1-g^2}{4}F^2\right)ds\,d\omega .
\end{aligned} \tag{O6}
$$
$\mathcal I$ 等价于圆柱上的 $H^1$ 范数平方。非球对称部分有球面谱隙 $2$，且 $2+(1-\kappa^2)/4>0$。径向部分用第一行，得到
$$
D(\sigma,a\sigma)+\int a(\tau/\Phi)t(1-t)^{2/3}\phi_0^2\ge c\mathcal I . \tag{O7}
$$
为核实这一点，将左端乘 $4\pi$，径向梯度能之外的系数为 $u[(1-t)^{2/3}-1/2]$，所乘的是 $a\phi_0^2/r^2$。由 $t\le3/4$ 及 $0\le g\le5/2$，
$$
 (1-t)^{2/3}\ge4^{-2/3}>3/8,\qquad
 0\le u\le1/10+(7/2)g\le(7/4)(1+2g).
$$
故该系数不小于 $-7(1+2g)/32$。展开 $\int a|\nabla v+xv/(2r^2)|^2$ 即得
$$
\int a|\nabla v|^2\ge\int a\frac{1+2g}{4r^2}v^2.
$$
用径向梯度能的 $7/8$ 就能吸收负部，余下部分仍控制两个径向范数。上述恒等式可先加截断再取极限。

令 $a_i=a(r_i)$，$e_a=\sum_i(a_i-a)S_i$，$\alpha=\sup a\le C d^\kappa$。对任意 $\epsilon>0$，取 $\zeta$ 足够小有
$$
\left|\int e_a\phi\right|\le\epsilon\mathcal I+C_\epsilon B,\quad
D(e_a,e_a)\le C\alpha(\mathcal I+B),\quad
D(a\sigma,a\sigma)\le C\alpha\mathcal I . \tag{O8}
$$
事实上 $|e_a|\le C\zeta\min(r,1)aS$，且支于 $r\ge H_0/2$。取稍大的光滑截断 $\xi$，$|\nabla\xi|\le C/r$。在 $\int\xi\min(r,1)aS|\phi|$ 中代入 $S=\sigma+\tau$。第一项用 $-\Delta\phi=4\pi\sigma$ 分部积分，至多 $C\mathcal I$。第二项用 Cauchy–Schwarz 和 $\int_{r>H_0/4} a r^4\tau^2\le C B$。第二式以测试函数 $v$ 代替 $\phi$，用 $|\nabla |v||\le|\nabla v|$ 和 Hardy 界得 $|\int e_a v|\le C\sqrt\alpha(\mathcal I+B)^{1/2}\|\nabla v\|_2$，再用库仑型对偶性。第三式直接对 $\int a\sigma v$ 分部积分。

以下两条质量关系对每个样本都成立。令 $U_X=\sum_i a_i$，则
$$
U_X\le\int a S\le(1+C d^2)U_X,\qquad
\int a S=\int a\tau-\int a\tau t z. \tag{O8a}
$$
第一条下界来自 $\Delta a\ge0$。中心在 $2d$ 以外时，整个球上 $a$ 调和，均值等于中心值。在 $H_0/2$ 以内同样成立。其余球由二阶 Taylor 公式和径向模板的一阶矩为零，误差至多 $C a_i u_i^2/r_i^2\le C d^2 a_i$。第二条用 $\int\sigma=0$，对 $a-a(\infty)$ 和 $\phi$ 分部积分，即 $\int a\sigma=-(4\pi)^{-1}\int(\Delta a)\phi_0$。

## 3　测量径向场并确定试探密度

固定小的对数宽度 $\ell>0$。取光滑实径向平方分区
$$
\chi_{\rm in}^2+\sum_j\chi_j^2+\chi_{\rm out}^2=1.
$$
内、外两片分别支于 $r\le H_0$、$r\ge d$。中间片支于 $H_0/2<r<2d$ 且 $|\ln(r/R_j)|\le\ell$，重叠一致有界，每个倍程 $O(1/\ell)$ 片。内外两片分别在 $r<H_0/2$、$r>2d$ 恒为 1。各片对数坐标下导数为 $O_\ell(1)$。取固定形状的平移覆盖后作平方归一化，可令 $T_j=\int a\chi_j^2\tau\asymp\ell a(R_j)R_j^{-3}$。记
$$
m_j(X)=T_j^{-1}\int a\chi_j^2\tau t z,\qquad
Y_j=m_j(X)+R_j\xi_j .
$$
各 $\xi_j$ 独立，密度为 $w^2$，其中 $w\ge0$ 光滑紧支于 $(-1,1)$，$\int w^2=1$。令 $K>2$ 为固定的大常数，$0<\rho<1/2$ 为稍后固定的小常数，设
$$
C_j=1-Y_j-K R_j,\qquad c_j=C_j-\rho(C_j-2)_+ .
$$
由 $tz\le3/4$，大 $Z$ 时 $c_j\ge1/5$。这些选择使试探粒子数有确定的单侧余量。

以下 $\mathbb E$ 表示构型和测量的联合平均。由一维 Poincaré 不等式以及 $|\partial_s(tz)|\le C(r|\phi_0'|+|\phi_0|)/\Phi$，
$$
\sum_j\int a\chi_j^2\Phi\tau |c_j-1+tz|^2
\le C(\ell^2+\rho^2)\mathcal I+C_\ell B. \tag{O9}
$$
事实上，$m_j$ 是片上的加权平均，权的归一化密度对 $ds$ 至多 $C/\ell$。各片上 $a,\Phi,\tau$ 的最大最小值之比一致有界。对数导数的平方积分按 $a\Phi\tau\,dx$ 加权，由 $r^2\tau/\Phi\le C$ 受 $C\mathcal I$ 控制。偏置与噪声每片代价至多 $C a(R_j)R_j^{-5}$，而 $(C_j-2)_+\le |m_j|$。同样用 Jensen 界得
$$
\sum_j a(R_j)R_j^{-7}\big(m_j^2+|c_j-1|^2\big)
\le C_\ell(\mathcal I+B). \tag{O10}
$$

将 $\Psi(X)$ 乘以条件密度 $p(Y|X)=\prod_j R_j^{-1}w((Y_j-m_j(X))/R_j)^2$ 的平方根，再归一化为 $\Psi_Y$。测量结果按归一化前的范数平方乘 $dY$ 分布。各 $m_j$ 对电子标签对称，保留反对称性与固定粒子数。平均后所有位置项不变。动能增加
$$
\frac{\|w'\|_2^2}{2}\sum_j R_j^{-2}\mathbb E\sum_i|\nabla_{x_i}m_j|^2
\le\epsilon\mathbb E\mathcal I+C_{\ell,\epsilon} B. \tag{O11}
$$
这里交叉项由 $\int ww'=0$ 消失。球团的方向平均势是 $1/\max(r,|x_i+u_i y|)$ 对模板 $y$ 的平均。其 $x_i$ 导数在 $r_i<R_j/3$ 为零，其余至多 $C r_i^{-2}$，由宽度函数的 Lipschitz 界成立。因此
$|\nabla_i m_j|\le C R_j^4 r_i^{-2}\mathbf1_{r_i\ge R_j/3}$。
所求代价至多 $C\sum_j R_j^2\mathbb E N_{>R_j/3}$，由 (O3a) 控制在
$C_\ell(h^{-1}+\sum_{R} R^{(5-\kappa)/2}\mathbb E\sqrt{\mathcal I})$，这里 $R$ 按倍增取值。先给各波函数乘以任意固定的一体空间权再展开同一导数恒等式，平均局部动能也只增加非负项。

## 4　带粒子数余量的局部谱

给定 $Y$，取
$$
P_Y=\chi_{\rm in}Q\chi_{\rm in}+\sum_j\chi_j P_j\chi_j,\qquad
p_Y=\rho_{P_Y},\qquad \delta=p_Y-\tau .
$$
外片放空，中间片直接取 $P_j=Q_{\nu_j}$，$\nu_j=c_j^{2/3}>1/4$。由 (O4)，存在与 $K,\rho$ 无关的常数 $C_*$，使
$$
T_j^{-1}\int a\chi_j^2\rho_{P_j}\le c_j+C_* R_j c_j^{2/3}
\le 1-m_j-\tfrac\rho2(C_j-2)_+ .
$$
确实，$C_j\le4$ 时先选 $K>1+4^{2/3} C_*$，用 $C_j\le1-m_j-(K-1)R_j$。$C_j>4$ 时取 $Z$ 充分大，利用 $R_j\le2d$ 和 $c_j\le C_j$ 得 $C_*R_j c_j^{2/3}\le(\rho/2)(C_j-2)$。这样不必要求谱投影的秩连续变化。

$P_Y$ 是有限秩正收缩。将其自然轨道独立取 0 或 1 的占据，得到一体矩阵为 $P_Y$、各粒子数扇区之间无相干项的混合态，排斥期望为直接项减交换项。

**试探代价。** 写 $\delta=-\tau tz+e$。对任意 $\epsilon>0$，先取 $\ell,\rho$ 充分小，则
$$
\int a r^2 e^2\le\epsilon\mathcal I+C_\epsilon B,\qquad
D(a\delta,a\delta)\le C\alpha(\mathcal I+B). \tag{O12}
$$
内片用 (O5)，外片用 $\int_{r>d}a r^2\tau^2\le C d^{\kappa-7}=C B$。中间片用 (O9) 以及
$|\rho_{P_j}-c_j\tau|\le C R_j^{-5}c_j^{2/3}$。后一误差的平方积分每片至多 $C a(R_j)R_j^{-5}(1+|c_j-1|^{4/3})$，由 $R_j^2 v^{4/3}\le\epsilon'v^2+C_{\epsilon'}R_j^2$ 和 (O10) 求和。第二式用 Hardy 对偶界 $D(f,f)\le C\int r^2 f^2$。

令 $A=\sqrt a$。有
$$
\mathcal D_A(P_Y)+\int a\delta\phi
\le-\int a(\tau/\Phi)t(1-t)^{2/3}\phi_0^2
+\epsilon\mathcal I+C_\epsilon B. \tag{O13}
$$
证明时按平方分区展开。内片代价是 $\frac12\int |\nabla(A\chi_{\rm in})|^2 q=O_\ell(B)$。外片令 $f=A\chi_{\rm out}$，则
$$
\mathcal D_f(0)=-\operatorname{Tr}(HQf^2)
\le\int(\Phi f^2+|\nabla f|^2/2)q\le C_\ell d^{\kappa-7}.
$$
此处使用 $q\le C r^{-6}$ 于 $d\le r\le1$ 和 $q\le C r^{-3}$ 于 $r>1$。

中间片令 $f=A\chi_j$。以 $H_\nu=-\Delta/2-\nu\Phi,Q_\nu$ 替换 $H,Q$ 定义 $\mathcal D_f^\nu$。因 $f$ 与 $\Phi$ 对易，局部动能恒等式给
$$
\begin{aligned}
\mathcal D_f(Q_\nu)&\le\mathcal D_f(Q_\nu)+\mathcal D_f^\nu(Q)\\
&=\tfrac12\int |\nabla f|^2(q_\nu+q)
 +(\nu-1)\int f^2\Phi(q_\nu-q).
\end{aligned}
$$
用 (O4)，主项为 $\int f^2\Phi\tau F(\nu^{3/2})$，其中 $F(v)=(v^{2/3}-1)(v-1)$。令 $v_j=|c_j-1|$。取 $\nu=\nu_j$，梯度项和 Weyl 余项合计至多
$$
C_\ell a(R_j)R_j^{-7}
\left[R_j^2(1+v_j)+R_j(v_j+v_j^{4/3})\right].
$$
这里用 $|\nu_j-1|\nu_j\le C(v_j+v_j^{4/3})$。括号可界为 $\epsilon' v_j^2+C_{\epsilon'}R_j^2$，由 (O10) 求和。再把 $F(c_j)$ 换成 $F(1-tz)$，用 $|F'(v)|\le C|v-1|$、(O9) 及 Cauchy–Schwarz。这里 $\int a\Phi\tau|tz|^2\le C\mathcal I$，故由 (O9) 直接有 $\sum_j\int a\chi_j^2\Phi\tau|c_j-1|^2\le C\mathcal I+C_\ell B$，第一项系数与分片宽度无关。因试探密度径向对称，$\int a\delta\phi=\int a\delta\phi_0$，(O12) 控制其中 $e$ 的误差。合并主项时，$1-tz\ge1-t$，令 $v=1-tz$。由幂函数的凹性，连接 $1$ 与 $v$ 的割线斜率至多为 $[1-(1-t)^{2/3}]/t$，对 $z<0$ 同样成立。因此
$$
F(1-tz)-tz^2\le -t(1-t)^{2/3}z^2 .
$$
$t=0$ 时直接成立。先取 $\ell,\rho$ 充分小，再取各 Young 不等式中的参数，即证 (O13)。

**粒子数余量。** 令 $T_Y=\int a p_Y$，$V_Y=\sum_j T_j(C_j-2)_+$。由 (O8a)、$m_j$ 的精确权重和本节开头的粒子数上界，
$$
\begin{aligned}
T_Y&\le \int a S+\int a\chi_{\rm in}^2(q-\tau)
 -\int a\chi_{\rm out}^2\tau-\tfrac\rho2 V_Y\\
&\le (1+C d^2)U_X-c d^{\kappa-3}-\tfrac\rho2 V_Y,\\
U_X&\le C h^{\kappa-3}+V_Y .
\end{aligned} \tag{O13a}
$$
第二行用 (O5) 和 $2d<r<4d$ 上的 TF 质量。末行用 $U_X\le\int a S$，以及 $-m_j\le C_j-1+(K+1)R_j\le2+(C_j-2)_+$。这些不等式在整个条件分布的支撑上成立，不需要先将 $X$ 积分掉。外片只花费 $O(B)$ 却留下 $d^{\kappa-3}=Z^{5/54}$ 的加权粒子数余量。

## 5　混合后的粒子数与能量

记 $G_Y$ 是归一化条件态的一体矩阵，$\bar A=\sqrt{1-a}$。把条件态和独立的 $P_Y$ 试探态放入两份正交的一体空间，施加一体幺正算子
$$
\begin{pmatrix}\bar A&A\\ -A&\bar A\end{pmatrix}
$$
在反对称各粒子扇区的外幂，最后只保留第一份。所得一体矩阵为 $\bar A G_Y\bar A+A P_Y A$。

**超过中性粒子数的概率。** 记第一份输出粒子数为 $N'$，$s>0$，$v=e^s-1$。有
$$
\langle e^{s(N'-Z)}\rangle_Y
\le e^{v T_Y}\int |\Psi_Y(X)|^2\prod_i[1-(1-e^{-s})a_i]dX . \tag{O13b}
$$
其中积分含自旋求和。为证此式，将 $P_Y$ 的本征对写作 $(p_j,e_j)$，添加一份不参与混合的辅助空间，选正交归一族 $e'_j$。第二份试探混合态是占据 $\sqrt{p_j}e_j\oplus\sqrt{1-p_j}e'_j$ 的单个 Slater 态取辅助空间偏迹所得。记 $J$ 的列向量为 $\sqrt{p_j}e_j$，则 $JJ^*=P_Y$。将输出 $e^{sN'}$ 拉回输入，得到一体算子 $I+v\Pi$ 的外幂，其中 $\Pi$ 是拉回的输出投影。在原始空间和上述已占据辅助轨道张成的空间上，其压缩为
$$
\begin{pmatrix}
I+v\bar A^2&v\bar A A J\\
vJ^*A\bar A&D_v
\end{pmatrix},
\qquad D_v=I+vJ^*aJ .
$$
对任意两组第一份的 $Z$ 重外积向量，用分块行列式公式求矩阵元，消掉第二份全部已占轨道，得到 $\det D_v$ 乘 Schur 补的第 $Z$ 外幂。线性延拓和稠密性允许任意 $\Psi_Y$。$\det D_v\le e^{vT_Y}$，Schur 补非负且至多 $I+v\bar A^2$。正算子的同阶张量幂对序单调，压到反对称空间仍成立。最后除以 $e^{sZ}$ 即得 (O13b)。

取 $s=Z^{-1/12}$。由 (O13a)，对条件支撑上的每个 $X$，
$$
\begin{aligned}
vT_Y-(1-e^{-s})U_X
&\le C(s^2+sd^2)U_X-cs d^{\kappa-3}-\tfrac\rho2 sV_Y\\
&\le C-c Z^{1/108}.
\end{aligned}
$$
因为 $(s^2+sd^2)h^{\kappa-3}=O(1)$，且 $s+d^2=o(\rho)$。这同时控制概率和第一尾矩，
$$
\langle\mathbf1_{N'>Z} N'\rangle_Y
\le (Z+s^{-1})\exp(C-cZ^{1/108}).
$$
任意 $N'\le Z$ 的扇区能量不低于 $E_Z$，可将缺少的电子置于无穷远。对 $N'>Z$，舍去排斥有下界 $-Z^2 N'/2$。因此输出态能量至少为 $E_Z-o(1)$，一致于 $Y$。这里只用了中性基态的变分原理和氢原子单电子下界。

**能量比较。** 来自原态的有序对密度乘上 $(1-a(x))(1-a(y))$。来自试探态的对能至多为 $D(ap_Y,ap_Y)/2$。交叉项至多为两份输出密度的直接能。事实上，将第一份输出的两个产生和两个湮灭算符各展开为两项，只有各份内产生、湮灭等数的项保留。交叉交换积分非负，因为两个一体矩阵的谱分解将其写成轨道乘积的正库仑型之和。这些公式可先对光滑轨道使用，再以有限动能和 Hardy 界取极限。

混合后的一体能量由 IMS 恒等式直接给出，
$$
\begin{aligned}
 &\operatorname{Tr}H(\bar A G_Y\bar A+A P_Y A-G_Y)\\
 &\qquad=\mathcal D_A(P_Y)-\mathcal D_A(G_Y)
 +\tfrac12\int (|\nabla A|^2+|\nabla\bar A|^2)\rho_{G_Y}.
\end{aligned}
$$
写 $\mu=\sum_i\delta_{x_i}$，$w_{ik}=a_i+a_k-a_i a_k$。测量前后动能差由 (O11) 控制，混合的 IMS 误差由 (O3) 控制，且 $\mathbb E\mathcal D_A(G_Y)\ge\mathcal D_A(G)$。把核吸引写为 $-\Phi-P_\tau$，原能减去试探能给
$$
\mathcal D_A(G)\le\epsilon\mathbb E\mathcal I+C_\epsilon B
+\mathbb E\left[\mathcal D_A(P_Y)-\mathcal J\right], \tag{O14}
$$
其中
$$
\begin{aligned}
\mathcal J={}&\tfrac12\sum_{i\ne k}\frac{w_{ik}}{|x_i-x_k|}
-D((1-a)\mu,ap_Y)-\tfrac12D(ap_Y,ap_Y)\\
&-D(\tau,a\mu-ap_Y).
\end{aligned}
$$
$X,Y$ 始终按同一联合分布平均。记 $W=\sum_i a_iS_i$，$M=W-ap_Y=a\sigma+e_a-a\delta$。由 Newton 定理和 $w_{ik}\ge0$，两粒子项可从下方用各球团替换，计入自能的代价至多 $C\sum_i a_i/u_i$。在其余项将 $(1-a)\mu$ 换成 $S-W$、$a\mu$ 换成 $W$ 时，对 $p\ge0$ 用
$$
0\le P_p(x_i)-\int S_iP_p\le
\int_{|y-x_i|<u_i}\frac{p(y)}{|y-x_i|}\,dy .
$$
总误差由下式控制，
$$
C\sum_i a_i/u_i+
\sum_i\int_{|y-x_i|<u_i}
\frac{a_i\tau(y)+(1-a_i)a(y)p_Y(y)}{|y-x_i|}\,dy .
$$
其期望至多 $\epsilon\mathbb E\mathcal I+C_\epsilon B$。具体估计如下。

- 对 $r_i\le h$，试探密度在球上为 $q$。由核尺度界和内环对角界，每电子代价至多 $C h^\kappa(Z/r_i)^{1/2}$。当 $r_i\le Z^{-1}$ 时直接用 $q\le C Z^3$、$\tau\le C(Z/r)^{3/2}$，以球半径 $O(Z^{-1})$ 缩放得 $C h^\kappa Z$。由 E 的粗动能界 $\|n_G\|_{5/3}\le C Z^{7/5}$，Hölder 给出本区总代价至多 $C h^\kappa Z^{1/2+7/5}h^{7/10}=C B$。
- 对 $h\le R\asymp r_i\le4d$，有 $u_i\asymp R^2$，$a(y)\asymp a_i$，$p_Y(y)\le C R^{-6}(1+\sum_{j\sim R}|c_j-1|)$，只计与稍大环相交的片。记 $N_R$ 为环上原始粒子数。每环代价至多 $C a(R)R^{-2}N_R(1+\sum_{j\sim R}|c_j-1|)$。常数项由 (O3a) 后的求和估计控制。每个乘积用 Young 界为 $\epsilon' a(R)R^{-7}|c_j-1|^2+C_{\epsilon'}a(R)R^3 N_R^2$。第一项用 (O10)。第二项由 (O3a) 求和至多 $C_{\epsilon',\ell}(h^{\kappa-3}+d^4\mathcal I)$。先固定 $\epsilon'$ 足够小，再取 $Z$ 足够大。
- 对 $r_i>4d$，球上 $p_Y=0$。由 $\tau\le C r^{-6}$ 和球半径定义，总代价至多 $C d^{\kappa-2}N_{>4d}$，仍用 (O3a)。

代入球团后，第一项连同自能恰为 $[D(S,S)-D(S-W,S-W)]/2$。合并其余项后得到
$$
\begin{aligned}
&\tfrac12[D(S,S)-D(S-W+ap_Y,S-W+ap_Y)]-D(\tau,M)\\
&\qquad=D(\sigma,M)-D(M,M)/2 \\
&\qquad=D(\sigma,a\sigma)-\int a\delta\phi+\int e_a\phi-D(M,M)/2 .
\end{aligned}
$$
由 (O8)、(O12)，$D(M,M)\le C\alpha(\mathcal I+B)$，$\alpha=O(d^\kappa)$。因此把 (O13) 代入 (O14)，用 (O7) 吸收，得到
$$
\mathcal D_A(G)+c'\mathbb E\mathcal I\le C B. \tag{O15}
$$
这里先选定 $K$，按 (O7) 的正余量固定 $\epsilon$，依次选取 $\ell,\rho,\zeta$ 及各 Young 参数，最后取 $Z$ 足够大。由 (O3a)，当 $h\le b\le d$ 时 $\mathbb E N_{>b}^2\le C b^{-6}$，因为 $B b^{7-\kappa}\le1$。所有结论都可对基态系综取平均。

## 6　传给同密度动能极小态

回到密度为 $n$ 的基态系综及其一体矩阵 $G$。由于 $\bar A\gamma\bar A+AGA$ 仍为正收缩且密度为 $n$，由动能极小性、IMS 和 (O3)、(O15)，
$$
\mathcal D_A(\gamma)\le\mathcal D_A(G)+C B .
$$
以下对 $G$ 与 $\gamma$ 均适用。给定 $b$ 取 $\theta=c_\chi b^{\kappa/2}\chi_b/A$，其中 $c_\chi>0$ 足够小使 $|\theta|\le1/2$。由 $a|\nabla\theta|^2\le C b^\kappa r^{-2}\mathbf1_{r\ge c b}$，$\sqrt{1-\theta^2}$ 的导数也满足同一估计。对 $A\gamma A$ 作 IMS 分割，舍去非负的 $\mathcal D_{A\sqrt{1-\theta^2}}$，分割误差至多 $C b^{\kappa-2}\mathbb E N_{>c b}\le C b^{\kappa-5}\le C B$。除以 $c_\chi^2 b^\kappa$ 即得 (O2)。
