# L　费米面上的一阶抵消

令 $K_Q(x,y)=Q(x,y)/|x-y|$，$v_q=(3/\pi)^{1/3}q^{1/3}$。由平移 Hardy 不等式，$\|K_Q\|_{\rm HS}^2\le4\operatorname{Tr}(-\Delta)Q$。对固定 $Z$，$q$ 有界，$R$ 为迹类，故下列迹有定义。对单位环上的实光滑紧支权 $w$，本节证明
$$
 |\operatorname{Tr}w(\cdot/b)(K_Q-v_q)R|
 \le C H_b^0 \Lambda_b(\sqrt{z_b}+z_b).\tag{L1}
$$
常数对固定有限阶导数一致有界的权族统一。关键是在一阶算子中提出一个 $H$ 因子。与异号谱配对时，这个因子恰可用一次交换子控制。

## 1　先在库仑权下换核

令 $x=bz$，把 $H$ 酉缩放后除以 $k^2$，得到
$$
P=-\lambda^2\Delta_z/2+V(z),\qquad V(z)=-\Phi(bz)/k^2,\qquad
\kappa(z)=\sqrt{-2V(z)}.
$$
沿用 B1 的测地坐标 $y=\exp_z(s\omega)$，度规为 $\kappa^2 dz^2$，$dy=s^2 J\,ds\,d\omega/\kappa(y)^3$。令 $m=\sqrt J$，$f_0(v)=(\sin v-v\cos v)/v^3$，$\zeta$ 为近零等于 1 的小邻域光滑截断。定义每个自旋上的算子
$$
\begin{aligned}
Au(z)&=w(z)\left[\frac{2\kappa(z)}{\pi\lambda^2}
\int_0^\infty \zeta(s)s f_0(s/\lambda) M_z(s)\,ds
 -\frac{v_q(bz)}k u(z)\right],\\
M_z(s)&=\frac1{4\pi}\int_{S^2}m\sqrt{\frac{\kappa(z)}{\kappa(y)}}u(y)\,d\omega .
\end{aligned}\tag{L2}
$$
两个端点都在 $D'_b/b$ 内。记 $U$ 仍为缩放后的 $\chi R\chi$，故 $\operatorname{Tr}A U=\operatorname{Tr}A R$。

令 $S_0$ 为 B1 的短时平滑投影，$Q_s$ 为使 (L2) 的积分项写成核 $w(z)\lambda Q_s(z,y)/|z-y|$ 的算子。B1 式 (8) 在短时间平台内给
$$
 |Q_s-\zeta S_0|\le C\lambda^{-3}(s+\lambda)(1+s/\lambda)^{-2}.
$$
确实，在 $s=0$ 两个振幅均为 $\kappa(z)^3 f_0(s/\lambda)/(2\pi^2)$，这里固定 $s/\lambda$，体积与距离因子光滑。由径向积分，差核的库仑权平方积分至多 $C\lambda^{-2}\Lambda_b$。B1 式 (7) 的有界版本和固定距离外的短时核界对 $\mathbf1_{P<0}-\zeta S_0$ 给相同上界。这两步只用统一短时估计。恢复物理坐标乘 $1/b$，得 $CH_b^0 \Lambda_b$。与 (W5) 作库仑权 Cauchy–Schwarz，得到
$$
 |\operatorname{Tr} w(\cdot/b)(K_Q-v_q)R-k\operatorname{Tr}A U|
 \le C H_b^0 \Lambda_b\sqrt{z_b}.\tag{L3}
$$
远端配对在这一步已全部计入。

## 2　提出一个能量因子

取 $\xi=1$ 覆盖 (L2) 的两端，支于 $D'_b/b$。对 $T=A,A^*$ 均有 $\|T\|\lesssim \Lambda_b$，且可写成
$$
\begin{aligned}
 T&=\mathcal B P+\mathcal C,\qquad
 \|\mathcal B\|+\lambda^{-1}\|\mathcal C\|\lesssim \Lambda_b,\\
 \|[P,\mathcal B]u\|&\lesssim \lambda \Lambda_b(\|\xi u\|+\|\xi\lambda\nabla u\|).
\end{aligned}\tag{L4}
$$
$\mathcal B,\mathcal C$ 核的两端都在 $\xi=1$ 内。第一条粗界由 Schur 估计即得。其余结论先对光滑函数证明。

**振荡积分。** 在 $s\asymp r\ge\lambda$ 上，核 $r^{-3}e^{\pm i s/\lambda}a$ 若满足 $|(r\partial_{z,y})^j a|\le C_j$，则算子范数为 $O(\lambda/r)$。将两变量各分成边长为小常数乘 $r$ 的方块，每块只配有界个邻块。放大为单位尺度后，$s/r$ 接近常数乘欧氏距离，混合 Hessian 的横向二阶子矩阵一致可逆。固定两个纵坐标，在横向两维作算子与伴随的乘积。块足够小时，两个相位之差对输入的梯度下界为输出横向距离 $d$ 的常数倍，分部积分给核界 $C_N(1+rd/\lambda)^{-N}$。取 Schur 界的平方根并积分纵坐标即得。于是 $A^*-A$ 的范数至多 $C\lambda \Lambda_b$。事实上，两核的光滑振幅在对角线上相同，差额在每个倍增环含额外因子 $r$。在 $s<\lambda$ 则直接对 $C\lambda^{-2}s^{-1}\cdot s$ 用 Schur 界。因此只需对 $A$ 构造分解。

**球均值。** B1 第 6 节的共形变换及角向分部积分给出
$$
\begin{aligned}
M_z(s)&=u(z)\operatorname{sinc}(s/\lambda)
+\frac{\lambda}{s}\int_0^s\sin((s-t)/\lambda)tD_z(t)\,dt,\\
D_z(t)&=\int_{S^2}[c_0(z,t,\omega)u(y)+\lambda^{-2}c_1(z,t,\omega)(Pu)(y)]\,d\omega .
\end{aligned}
$$
这里 $y=\exp_z(t\omega)$，$c_i$ 光滑有界，角向项的 $t^{-2}$ 由 $m-1=O(t^2)$ 抵消。对齐次项使用
$$
\int_0^T v f_0(v)\operatorname{sinc}v\,dv=(1-\operatorname{sinc}^2 T)/2
$$
并对截断分部积分，得到乘子 $w\kappa/\pi+O(\lambda^2)$。由局部 Weyl 对角式 $q(bz)=k^3[\kappa(z)^3/(3\pi^2)+O(\lambda)]$，减去原乘子后只余 $O(\lambda)$。

对积分项交换 $s,t$ 次序，令
$$
G(t)=\int_t^\infty\zeta(s)f_0(s/\lambda)\sin((s-t)/\lambda)\,ds .
$$
作用于 $Pu$ 的核即 $\mathcal B$，形式为 $\lambda^{-3}G(t)c(z,t,\omega)/t$，$c$ 光滑。作用于 $u$ 的核另有 $\lambda^2$ 因子。对 $t\ge\lambda$，写 $s=t+v$，展开 $f_0$ 中的指数，对 $v$ 作绝对值积分，得到
$$
G(t)=\sum_\pm e^{\pm it/\lambda}g_\pm(t),\qquad
 |\partial_t^j g_\pm(t)|\le C_j\lambda^2 t^{-1-j}.
$$
所以 $t\asymp r$ 上 $\mathcal B$ 为上述振荡核乘 $r/\lambda$，范数每环 $O(1)$。

**一次交换子。** 令 $X=(z+y)/2,Y=z-y$。在大于 $\lambda$ 的距离环，去掉相位后的核振幅 $a$ 在 $\partial_X,r\partial_Y$ 下仍为 $O(r^{-2}/\lambda)$，因为 $t=s$ 可写为 $|Y|$ 乘 $X,|Y|,Y/|Y|$ 的光滑函数。将 $P_z-P_y$ 作用于核，零阶相位项由两端的程函方程抵消。余项为常数倍的
$$
\lambda(\nabla_z s\cdot\nabla_z-\nabla_y s\cdot\nabla_y)a,
\quad \lambda(\Delta_z s-\Delta_y s)a,
\quad \lambda^2(\Delta_z-\Delta_y)a.
$$
因 $\nabla_z s+\nabla_y s=O(r)$、$\Delta_z-\Delta_y=2\partial_X\cdot\partial_Y$，均多出因子 $O(\lambda)$，微分后仍成立。故每环交换子范数为 $O(\lambda)$。

在 $t\lesssim\lambda$，有 $|G^{(j)}(t)|\lesssim_j\lambda^{1-j}$。将核写成平移积分 $\int a(z,Y)u(z-Y)\,dY$，固定 $Y$ 的 $z$ 导数至二阶均受 $C\lambda^{-2}|Y|^{-1}\mathbf1_{|Y|\lesssim\lambda}$ 控制。交换动能只产生 $\lambda^2\Delta_z a$ 和 $\lambda\nabla_z a$ 乘输入的 $\lambda\nabla$，势差为 $O(\lambda)$。积分后即得 (L4)。各距离段用光滑分割，结论由局部 $H^2$ 逼近延拓。

## 3　同号压缩与异号配对

以下只在 Hilbert–Schmidt 范数中使用谱间距。记 $E_d=\mathbf1_{|P|\le d}$，$e=\epsilon_b/k^2$，则 $\lambda e=\eta_b$。对任意谱片 $F$ 记 $e_F=\operatorname{Tr}F|P|S_b$。若该片满足 $|P|\ge d$，则 (W0) 给
$$
\|UF\|_{\rm HS}^2\le 2e_F/d.
$$
若 $F$ 还位于单一符号中，则 $\|FUF\|_1\le e_F/d$，因为正负部分的迹可分别按其支撑投影用 (W0) 控制。相邻同号两片可对并集应用此界。

由 (W2)、(L4)，令 $a'=\lambda/M$，有
$$
\begin{aligned}
\|T E_d\|&\lesssim \Lambda_b(\lambda+d),\qquad
\|T E_d\|_{\rm HS}\lesssim \Lambda_b(\lambda+d)\|\xi E_d\|_{\rm HS},\\
\|\xi E_{a'}\|_{\rm HS}&\le \lambda^{-1}\sqrt{m_b},\qquad
\|\xi E_d\|_{\rm HS}^2\lesssim\lambda^{-3}d\quad(\lambda\le d\le1).
\end{aligned}
$$
在第一行用了 $\|\xi P E_d\|_{\rm HS}\le d\|\xi E_d\|_{\rm HS}$。当两端均在 $E_{a'}$ 中，将 $\xi$ 插入输出端，用 $\|U\|\le1$ 得配对至多 $C \Lambda_b m_b/\lambda$。两端均在 $E_\lambda$ 中的其余部分，至少一端离零超过 $a'$，故用 $\|T E_\lambda\|_{\rm HS}\lesssim \Lambda_b$，配对至多 $C\Lambda_b\sqrt{e/a'}$。

其余配对按较大的 $|P|$ 分片。取 $(\lambda,1]$ 的倍增分片并按正负分开，再把 $|P|>1$ 的两种符号各作一片，零能归入非负谱。令较大端为 $F$，有限片取上端 $d$、下端至少 $d/2$，末片记 $d=1$。两端同号且另端也有 $|P|\ge d/4$ 时，用并集上的迹范数界及 $\|T E_d\|\lesssim \Lambda_b d$，末片改用 $\|T\|\lesssim \Lambda_b$。每个片段被计有界次，总贡献 $O(\Lambda_b e)$。

其余情形令 $G$ 为另一端。若两端的谱值分别为 $p,q'$，则 $|q'|\lesssim |p-q'|$。由左右谱测度在 Hilbert–Schmidt 空间上的联合谱定理，
$$
\|F\mathcal B P G\|_{\rm HS}\lesssim\|F[P,\mathcal B]G\|_{\rm HS}.
$$
确实，$F\mathcal B G$ 由核的输入支撑和局部谱迹界属于 Hilbert–Schmidt 类。左右谱投影定义正交的双变量分解，只须在同一个平方积分内比较 $|q'|^2$ 与 $|p-q'|^2$。可先在有界谱段上使用，再取极限。对 $G\le E_d$，在稍大环上用 (W2) 和局部动能恒等式给
$$
 \|\xi G\|_{\rm HS}+\|\xi\lambda\nabla G\|_{\rm HS}\lesssim\lambda^{-3/2}\sqrt d.
$$
当两端都超过 1 且异号时，取 $G$ 为负谱端，上界以 $d=1$ 仍成立。此时对每个负能本征态用同一动能恒等式，舍去负能项，再用 $q$ 的局部上界即可。由 (L4) 得
$$
\|F T G\|_{\rm HS}\lesssim \Lambda_b\sqrt{d/\lambda}.
$$
与 $UF$ 配对，每片至多 $C\Lambda_b\sqrt{e_F/\lambda}$。每个较大端只配有界个这样的集合，可用伴随交换方向，同片的配对只计一次。对 $O(\Lambda_b)$ 片用 Cauchy–Schwarz，合计
$$
 |\operatorname{Tr}A U|\lesssim
 \frac{\Lambda_b}\lambda\left[m_b+\sqrt{(M+\Lambda_b)\eta_b}+\eta_b\right].\tag{L5}
$$
结合 (L3) 即得 (L1)。

## 4　一次求和

按 $B=2^j$ 作光滑分割，所有估计允许环放大固定倍数。取 $T\ge1$ 固定，令 $M=T\max(1,B^{-3/8})$。由 (W1)，
$$
 \sum_b H_b^0(M+\Lambda_b)\eta_b
 \lesssim (T+\ln Z) Z^{1-\sigma/5}.
$$
内环用 $\sum_{B\le1} B^{1/8}<\infty$，外环在 $B=Z^{2\sigma/5}$ 两侧分别作几何求和。因 $\sum H_b^0=O(Z\ln Z)$，平方根项用 Cauchy–Schwarz 也得 $o(Z)$。

对小 $B$，缩窄能窗只会减少其迹，故 (V) 取 $r_*=bB^{-1/4}$ 得 $m_b\lesssim B^{1/16}$。内环 $H_b^0=Z$，外环 $H_b^0=ZB^{-3}$，故 $Z^{-1}H_b^0(m_b+\sqrt{m_b})$ 有与 $T,Z$ 无关的可和上界。对固定 $B$ 先取 $Z\to\infty$ 的上极限，再由固定环窄窗界令 $T\to\infty$。于是 (W5)、(W6)、(L1) 的总贡献依次为 $o(Z\ln Z)$、$o(Z)$、$o(Z\ln Z)$。

**核球。** 令 $D=\{|x|<K/Z\}$，$K$ 固定。由 E 第 4 节，$P=\gamma,Q$ 在 $2D$ 的质量为 $O_K(1)$，稍大球上的截断动能为 $O_K(Z^2)$，故 Lieb–Thirring 与插值给出 $\int_{2D}\rho_P^{4/3}\le C_K Z$。当 $x\in D$、$y\in2D$，对截断矩阵用交换界，贡献为 $O_K(Z)$。若 $y\notin2D$，用 $|x-y|^{-1}\le Z/K$ 和 $P^2\le P$，贡献至多为 $(Z/K)\int_D\rho_P$。因此核球上的平方交换、密度凸余项和一阶项均为 $O_K(Z)$，最后一项用 Cauchy–Schwarz 和 Hölder 即可。

**远尾。** 在 $|x|\gtrsim Z^{-1/5}$，由 (Y1) 至 (Y2) 对 $\gamma,Q$ 的界，平方交换和密度的 $4/3$ 次幂积分均为 $O(Z)$，一次项同理。由此 $X[R]=o(Z\ln Z)$，$\mathcal L(\mathbb R^3)=O(Z)$，且 $\operatorname{Tr}(K_Q-v_q)R=o(Z\ln Z)$。展开后得到
$$
\begin{aligned}
 &(X[\gamma]-L[n])-(X[Q]-L[q])\\
 &\quad=\operatorname{Tr}(K_Q-v_q)R+X[R]-C_x\mathcal L(\mathbb R^3)
 =o(Z\ln Z).
\end{aligned}\tag{T}
$$
