# B2　从固定紧区到屏蔽势的库仑内环

沿用 B1 的记号。内环比较需要控制随半径变化的谱窗。窄窗使用径向乘子，其余窗口使用一个沿轨道单调的量。远离对角后只需固定时间的输运公式。

## 1　缩放与求和目标

把核电荷归一为 1。中性 TF 势及其一体算子为
$$
 V(x)=-\frac{\chi(|x|/a)}{|x|},\qquad
 a=\tfrac12(3\pi/4)^{2/3},\qquad H=-h^2\Delta/2+V .
$$
其中 $\chi(0)=1$、$\chi(\infty)=0$。给定远离原点的光滑环权 $w$，记
$$
\begin{aligned}
V_R(z)&=R V(Rz),\qquad \lambda=h/\sqrt R,\\
H_R&=-\lambda^2\Delta/2+V_R,\qquad P_R=\mathbf1_{(-\infty,0)}(H_R),\\
D_R(w;\lambda)&=\int w(z)(X_{P_R}(z)-L_{P_R}(z))\,dz .
\end{aligned}
$$
端点局部化的原尺度交换差为 $R^{-1}D_R$，故 $h^2$ 乘原尺度积分恰等于 $\lambda^2D_R$。取 $V_0(z)=-1/|z|$ 定义 $D_0$。目标为下式，$R,\lambda$ 均取小正数，$\gamma>0$ 足够小，
$$
\lambda^2D_R(w;\lambda)=
\frac{\log(1/\lambda)}{36\pi^3}\int w\Delta V_R+
\lambda^2D_0(w;\lambda)
+O_w(R^\gamma(1+\log(1/\lambda)))+o_w(1).
\tag{1}
$$
这里 $o_w(1)$ 表示 $R,\lambda$ 联合趋零。核环上 $\Delta V_R=O(R^{3/2})$，但不能仅因 $R\to0$ 就断言其乘以 $\log(1/\lambda)$ 也趋零。式 (1) 对逐环比较给出的充分条件为 $R^\gamma\log(1/\lambda)\to0$，对所有内环求和则不需要这个附加限制。

## 2　径向乘子与窄谱窗

在以下两节中，$R=0$ 也允许。取稍大于起点环的固定光滑紧支截断 $\phi$，在起点环上为 1。记
$$
r=|x|,\quad V_R=-1/r+cR+O(R^{3/2}r^{1/2}),\qquad
|\partial_r^j(V_R+1/r-cR)|\le C_j R^{3/2}r^{1/2-j}
\quad(Rr\ll1).
\tag{2}
$$
这些界由 $\chi''=\chi^{3/2}/\sqrt{x}$ 和有限的 $\chi'(0)$ 积分两次，再用方程归纳求导得到。

设 $M$ 充分大，$R\le M^{-10}$，$\lambda$ 充分小。记 $H=H_R$。先证
$$
\lambda^2\operatorname{Tr}\phi\mathbf1_{|H|\le\lambda/\sqrt M}\phi
\le C M^{-1/12}.
\tag{3}
$$
用 W 式 (V) 的径向乘子，取 $\alpha=1/4$。具体地，将 $H$ 除以 $\lambda^2$，在该式中置 $Z'=\lambda^{-2}$、$b=1$、$r_*=M^{1/3}$，则窗宽正为 $\sqrt{Z'}\,r_*^{-3/2}$。该乘子只需以下局部条件。对 $\Phi=-V_R/\lambda^2$，由 (2) 在 $r<2r_*$ 有 $\Phi\asymp Z'/r$ 和 $2(1-\alpha)\Phi+r\Phi'\ge c Z'/r$，因为 $Rr_*\ll1$。在 $s\asymp r_*$ 的放大环上，局部参数为 $\lambda/\sqrt{s}$，相应窗宽是该参数的固定倍数。因此 B1 的短时窗估计给质量 $O(Z's)$。式 (V) 的分部积分遂给出 $O(Z' r_*^{-1/4})$，即 (3)。这一应用无须假定 $R$ 与 $Z'$ 有特定关系。

## 3　一个排除空间回返的交换子

按 B1 第 2 节取 $S$ 并令 $Q=P_R-S$，$Q_j=(H/\lambda)^jQ$。下面证明存在固定的 $\beta>0$，当 $M\le\lambda^{-\beta}$ 时，
$$
\frac{\lambda^2}{d}\int_{\operatorname{supp} w} dz
\int_{|y-z|<d} |Q_j(y,z)|^2dy
\le C M^{-1/12},\qquad j=0,1,\quad \lambda\le d\le M^{-10}.
\tag{4}
$$
常数允许依赖固定紧环。下文 $M^C$ 表示某一固定幂，每次可不同。只使用有限个这样的界，最后统一选 $\beta$。

### 3.1　分解谱窗和初始方向

写 $v=H/\lambda$，在 B1 固定能量截断 $\chi_0(H)$ 之前，把 $Q_j$ 的乘子拆成
$$
v^j(\mathbf1_{v<0}-f(Mv))+F_j(v),
\qquad F_j(v)=v^j(f(Mv)-f(v)).
$$
对 $0\le j\le2$，第一项乘 $\chi_0(H)\phi$ 的 Hilbert–Schmidt 范数平方乘 $\lambda^2$ 至多 $CM^{-1/12}$。在 $|v|\le M^{-1/2}$ 用 (3)，其外乘子是 $O_N(M^{-N})(1+|v|)^{-N}$，用 B1 的短时正主控。$F_j$ 在实轴上由与 $M$ 无关的快速衰减包络控制，且 $\widehat F_j$ 的支集在 $t_0\le |t|\le C_0 M$，其中 $t_0>0$ 固定。由 B1 的 Fourier 表达，$\|\widehat F_j\|_1\le C M^C$。

记 $p=|\xi|^2/2+V_R(x)$，$L=x\times\xi$，$l=|L|$。在起点环上方固定紧动量带内选 $0\le a_g\le1$，在 $\operatorname{supp}\phi$ 上方 $p=0$ 附近且 $l\ge 4/M$ 时为 1，在 $l\le 3/M$ 时为 0。其所有固定阶符号半范数至多为 $CM^C$。以 $a^w$ 表示参数为 $\lambda$ 的 Weyl 量子化，核在 $|x-y|<M^{-6}$ 内适当截断，近对角处不变，截断实且对称。令 $A_b=(1-a_g^w)\phi$。由 B1 式 (2) 的短时正主控，
$$
\lambda^2\|F_j(v)\chi_0(H)A_b\|_{\rm HS}^2\le C M^{-2}+C\lambda M^C.
\tag{5}
$$
主项只计两个小极帽的面积。余项只需一次带参短时驻相，有限阶符号导数的损失为 $M$ 的固定幂。

在好方向取 $a=\theta(M^4p)a_g$，其中 $\theta$ 在 $[-1,1]$ 上为 1、在 $[-2,2]$ 外为 0。对 $j\le2$ 有
$$
\|F_j(v)\chi_0(H)a_g^w\phi-F_j(v)a^w\phi\|_{\rm HS}
\le C\lambda^{-1/2}M^C .
$$
实际上 $a_g-a=pq$，$q$ 光滑紧支且有同样的多项式导数界。由核公式 $\|q^w\|_{\rm HS}\le C\lambda^{-3/2}M^C$，并且
$\|Hq^w-(pq)^w\|_{\rm HS}\le C\lambda^{-1/2}M^C$。后一式直接由微分核、将势在中点 Taylor 展开一次及对动量分部积分得到。再用 $\|H F_j(v)\|\le C\lambda$ 和 $(1-\chi_0(H))F_j(v)$ 的快速衰减即可。这种因式分解避免对收缩的能窗另作函数演算。

### 3.2　空间分离

将 $\phi$ 分成直径至多 $M^{-4}$ 的光滑小片 $\nu_z$，这里 $z$ 暂指各片中心，片数及固定阶截断导数有多项式上界。写 $A_z=a^w\nu_z$，$U(t)=\exp(-itH/\lambda)$。对 $t_0\le t\le C_0 M$、$\varepsilon=\pm1$，我们将证明
$$
\|\mathbf1_{|y-z|\le 10 M^{-4}} U(\varepsilon t)A_z\|_{\rm HS}
\le C\lambda^{-1/2} M^C .
\tag{5a}
$$

记 $e_r=x/r$，取
$$
a_* = \xi-\frac{L\times e_r}{l^2},\qquad
F_z=(x-z)\cdot a_*=x\cdot\xi-z\cdot a_* .
$$
以 $H_p=\xi\cdot\partial_x-\nabla V_R\cdot\partial_\xi$ 表示哈密顿向量场。由 $H_pL=0$ 及 $H_p e_r=L\times e_r/r^2$，
$$
H_p a_*=(r^{-2}-V_R')e_r,\qquad
H_p F_z=2(p-V_R)-r V_R'-(r^{-2}-V_R')z\cdot e_r .
$$
在
$$
|p|\le4 M^{-4},\quad l\ge M^{-1},\quad r\le (2+C_0)M
$$
上，$l^2/r^2\le 2(p-V_R)$ 保证 $r\ge c M^{-2}$，故 $|a_*|\le CM$。由 (2) 得
$$
H_p F_z\ge (2r)^{-1},\qquad M H_p F_z\ge 2c_1
$$
其中 $c_1>0$ 固定。特别地，即使起始径向速度向内，此函数也始终沿流增加。

取实值符号
$$
b(t)=\Theta(M^4 p)\,\ell(M^2 l^2)\,
\sigma(\varepsilon M F_z-c_1 t)\,
\tau((r-t)/M),\qquad 0\le t\le C_0M .
$$
各因子在 $[0,1]$ 内。$\Theta$ 在 $[-3,3]$ 为 1，支于 $[-4,4]$。$\ell$ 在 $[0,1]$ 为 0，在 $[4,\infty)$ 为 1。$\sigma$ 递增，在 $(-\infty,-c_1t_0/2]$ 为 0，在 $[-c_1t_0/4,\infty)$ 为 1。$\tau$ 递减，在 $(-\infty,1]$ 为 1，在 $[2,\infty)$ 为 0。符号在不满足角动量或能量限制处延为零。因 $|a_*|\le CM$，当 $|x-z|\le 12M^{-4}$ 时有 $M|F_z|\le CM^{-2}$。故 $b(0)=1$ 在 $a(x,\xi)\nu_z(x)$ 的支集上，而当 $t\ge t_0$ 时，$b(t)$ 在 $|x-z|\le12M^{-4}$ 上恒为 0。

置 $D=\partial_t+\varepsilon H_p$。前两个因子的 $D$ 导数为零。第三、四个因子的导数分别为
$$
\sigma'(\varepsilon M F_z-c_1t)\,(M H_pF_z-c_1),
\qquad
-\tau'((r-t)/M)\,(1-\varepsilon \xi\cdot e_r)/M.
$$
在第四个因子的变化带 $r\ge M$ 有 $|\xi|\le CM^{-1/2}$。因此 $Db\ge0$。更准确地，
$$
2(1-b)Db=\sum_{j=1}^{J} c_j^2
$$
为固定有限个光滑实符号的平方和，所有固定阶导数均有多项式界。每个过渡可由 $S(u)=e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ 在 $0<u<1$ 上作仿射变换，端点外接 0 和 1。$S,1-S,S'$ 都有光滑平方根。用 $1-\prod b_i=\sum_i(1-b_i)\prod_{k<i}b_k$ 展开，其余需开方的速度因子在相应支集上有严格正下界。

### 3.3　有限阶量子估计

令 $B(t)=b(t)^w$，$C_j=c_j^w$。在算子范数下，
$$
\begin{aligned}
\partial_t B+\frac{i\varepsilon}{\lambda}[H,B]&=(Db)^w+O(\lambda^2 M^C),\\
(1-B)(Db)^w+(Db)^w(1-B)&=\sum_j C_j^*C_j+O(\lambda^2 M^C).
\end{aligned}
$$
第一式的动能部分在未截断的核上精确，势差在核中点展开至二阶后只剩三阶余项，除以 $\lambda$ 得所列精度。第二式由 Weyl 乘积的一阶反对称项成对抵消得到。所有符号支于 $r\gtrsim M^{-2}$，$r+|\xi|\lesssim M$，导数逐阶至多为 $M$ 的幂。故可在核截断管上使用光滑势，管外对动量分部积分任意固定次。具体地，核的 $\lambda\partial$ 导数至任一固定阶可由 $C_N\lambda^{-3}M^{C_N}(1+|x-y|/\lambda)^{-N}$ 控制，截断导数再付固定次 $M$ 的幂。三阶余项多出 $|x-y|^3$，作 Schur 积分后得到 $O(\lambda^3 M^C)$。用通常的二阶 Weyl 乘法余项估计只需有限个同类半范数。截断核的两个端点均避开奇点，交换子恒等式先在算子定义域上使用，再由连续性延拓。

对 $u(t)=U(\varepsilon t)u_0$ 因此有
$$
\frac{d}{dt}\|(1-B(t))u(t)\|^2
\le -\sum_j\|C_j(t)u(t)\|^2+C\lambda^2M^C\|u_0\|^2 .
$$
取 $u_0$ 遍历 $A_z$ 作用于一组正交基所得向量并求和。由 $b(0)=1$ 于输入主符号支集，
$$
\|(1-B(0))A_z\|_{\rm HS}\le C\lambda^{-1/2} M^C,\qquad
\|A_z\|_{\rm HS}\le C\lambda^{-3/2}M^C.
$$
第一式仅需主符号乘法，余项带一个 $\lambda$，再用 Weyl 核的 Plancherel 恒等式。积分至 $t\le C_0M$，得 $\|(1-B(t))U(\varepsilon t)A_z\|_{\rm HS}^2\le C\lambda^{-1}M^C$。当 $t\ge t_0$，$B(t)$ 在 (5a) 的输出球内核恒为零，因其中点距球心不超过 $12M^{-4}$。这就证明 (5a)。

### 3.4　恢复小球半径

对 $F_j$ 作 Fourier 反演，由 (5a) 在同一输出球内有
$$
\|F_j(v) A_z\|_{{\rm HS},\mathrm{loc}}\le C\lambda^{-1/2}M^C,
\qquad 0\le j\le 2.
$$
取 $\psi_z=1$ 于 $|y-z|\le 3M^{-4}$、支于 $|y-z|<5M^{-4}$ 的光滑截断。对 $j\le1$，记 $u$ 为 $F_j(v)A_z$ 的一列，则 $Hu/\lambda$ 为 $F_{j+1}(v)A_z$ 的相应列。局部动能恒等式和 $[H,\psi_z]$ 的显式表达给出
$$
\|\psi_z u\|+\|H(\psi_z u)/\lambda\|
\le CM^C(\|u\|_{\rm loc}+\|Hu/\lambda\|_{\rm loc}).
$$
这里局部范数取 (5a) 的较大球。具体地，用中间截断 $\psi'$ 的平方乘 $\bar u$ 测试方程，可将 $\|\lambda\psi'\nabla u\|$ 由右侧控制。B1 式 (6) 用于 $\psi_z u$，即得以该列的实际起点为中心、半径 $d$ 的质量多出一个 $d$ 因子，因 $d\le M^{-10}$。所有小片用三角不等式相加，片数吸收到 $M^C$ 中。第 3.1 节的窄余窗、坏方向及能量替换误差直接逐列使用 B1 式 (6)，此时同样只需将 $j$ 提高一阶。故 (4) 左侧至多为
$$
C(M^{-1/12}+M^{-2}+\lambda M^C).
$$
上述各步只需有限阶，最后选 $\beta>0$ 使 $M\le\lambda^{-\beta}$ 时末项至多为 $M^{-1}$，即得 (4)。

按相对距离逐环选取
$$
M=\min\big(R^{-1/10},\lambda^{-\beta},d^{-1/10}\big).
$$
取 $0<\gamma\le\min(1/240,\beta/24)$ 后，在 (4) 右侧开平方可用
$$
C\,e(d),\qquad e(d)=R^\gamma+\lambda^\gamma+d^\gamma.
\tag{6}
$$
对纯库仑势去掉第一项。若用 Jacobi 距离而非欧氏距离，同一估计只改变固定常数。对 $d\asymp\lambda$，用放大到单位球后的内点 $H^2$ 估计和 Sobolev 嵌入还得到
$$
\int_{\operatorname{supp} w}|Q(z,z)|^2dz\le C \lambda^{-4}e(\lambda)^2.
\tag{7}
$$
具体地，逐列有 $|Q(z,z)|^2\le C\lambda^{-3}\int_{|y-z|<C\lambda}(|Q|^2+|H_yQ|^2)dy$。同一放大估计给出左边取 $|y-z|\le\lambda$ 内 $|Q(y,z)|$ 上确界的版本。这项估计是将紧区余项从对数级推进到常数级所必需的。

## 4　近距离交换差的统一比较

取固定 $\delta>0$ 很小和光滑截断 $\zeta(d/\delta)$，在 $d\le\delta$ 为 1，在 $d\ge2\delta$ 为 0。以 $X^{\rm near}$ 表示在交换积分中插入此权重，$D^{\rm near}$ 减去完整的同密度 LDA。下文的 $S$ 均使用一个与 $\delta$ 无关的短时平台，在 $d\le2\delta$ 对正负短轨道都等于 1。

由 (4)–(7) 加上 B1 的 Jacobi 球均值，得到
$$
\begin{aligned}
&\lambda^2\left|\int w\big[(X_{P_R}^{\rm near}-L_{P_R})-(X_S^{\rm near}-L_S)\big]\right|\\
&\qquad \le C_w\big[\delta^\gamma+(R^\gamma+\lambda^\gamma)(1+\log(1/\lambda))\big]+o_\delta(1).
\end{aligned}
\tag{8}
$$
这里 $o_\delta(1)$ 表示固定 $\delta$ 后 $R,\lambda$ 联合趋零，括号前的常数不依赖 $\delta$。逐项说明如下。

- 在 $\lambda\le d\le2\delta$ 的每个倍增环上，$\lambda^2 X_Q$ 的加权上界为 $C e(d)^2$，短时核与 Jacobian 的线性替换误差为 $C e(d)$。令 $s$ 为 Jacobi 距离，原截断 $\zeta(d/\delta)$ 用 $\zeta(s/(k(z)\delta))$ 代替仅在 $s\asymp\delta$ 处有 $O(s)$ 的变化，故亦有此界。
- B1 第 6 节的 Duhamel 球均值误差在每个 $s\ge\lambda$ 不超过 $C e(s)/\lambda$，已对起点积分。在 $0<s<\lambda$ 使用 (4) 中 $d=C\lambda$ 的界，得到 $C e(\lambda)\sqrt{\lambda/s}/\lambda$，与 $s\,ds$ 配对可积。尺度 $\lambda$ 以下的 $\lambda^2 X_Q$ 和线性核替换用 (7) 的上确界形式，分别是 $O(e(\lambda)^2)$ 和 $O(e(\lambda))$。同密度 LDA 的二阶 Taylor 项由 (7) 控制为 $O(e(\lambda)^2)$，只用粗对角界会在这里留下一个未定常数。
- 主球均值积分含有光滑截断，但 $\int_0^\infty u f_0(u)\operatorname{sinc}u\,\zeta(\lambda u/(k\delta))du=1/2+O((\lambda/\delta)^2)$，由 $\partial_u\operatorname{sinc}^2u=-2u f_0(u)\operatorname{sinc}u$ 可见。乘以缩放因子及 $Q(z,z)$ 后，未抵消项至多 $C\lambda/\delta^2=o_\delta(1)$。

各倍增环对 $d^\gamma$ 的和至多为 $C\delta^\gamma$，得 (8)。

接着比较两个平滑投影。由 B1 式 (9c)，固定小 $\delta$ 时有
$$
\begin{aligned}
&\lambda^2\int w\big[(X_{S_R}^{\rm near}-L_{S_R})-(X_{S_0}^{\rm near}-L_{S_0})\big]\\
&\quad-\frac{\ln(1/\lambda)}{36\pi^3}\int w\Delta V_R
=O_w(\delta)+o_{w,\delta}(1).
\end{aligned}
\tag{9}
$$
具体地，两个冻结球各自的近处差等于负的冻结远处交换。乘以 $\lambda^2$ 后，后者在固定 $\delta$ 时有关于 $k$ 连续的极限。由自由核的显式表达式，固定距离以上只保留 $\cos^2(kd/\lambda)$ 的平均值，其余项为低阶。故两个冻结球之差趋零。B1 式 (9c) 的 $|\nabla V|^2/k^2$ 项连续相消，$\Delta V_0=0$，而 $\Delta V_R\to0$，所以只有上式中显式取出的对数项必须保留。这里 $O_w(\delta)$ 对 $R,\lambda$ 一致，在最后一步令 $\delta\downarrow0$ 即可。

## 5　固定距离以外的双时间迹公式

令 $W_\delta(z,y)=w(z)(1-\zeta(|y-z|/\delta))/|y-z|$。证明
$$
\lambda^2\int W_\delta(z,y)(|P_R(y,z)|^2-|P_0(y,z)|^2)\,dy\,dz=o_\delta(1).
\tag{10}
$$
在本节独立选取时间平台，取 $f_*=\mathbf1_{(-\infty,0)}*\rho_*$，$\widehat\rho_*$ 在零点附近等于 1，光滑紧支。规定 $\widehat b(t)=\int e^{itv}b(v)\,dv$。固定 $\delta>0$ 后，取 $\tau>0$ 充分小，使 $t\in\tau\operatorname{supp}\widehat\rho_*$ 内从起点环及局部能量带出发的经典位移均小于 $\delta/2$。固定 $T$ 充分大，记
$$
f_\tau(v)=f_*(\tau v),\qquad f_T(v)=f_*(Tv),\qquad
B_R=b(H_R/\lambda)\chi_0(H_R),\quad b=f_T-f_\tau .
$$
则 $b$ 为 Schwartz 函数，$\widehat b$ 支于离开零的固定有限时间集。由 B1 第 4 节的短时局部化和 E 的深负谱引理，$f_\tau$ 对应的完整平滑投影在 $|y-z|\ge\delta$ 的局部 Hilbert–Schmidt 范数是 $O_{\delta,N}(\lambda^N)$。再由第 3.1 节的窄余窗估计，取 $M=T$，得
$$
\limsup_{R,\lambda\to0}\lambda^2
\|(\mathbf1_{H_R<0}-f_T(H_R/\lambda))\chi_0(H_R)\phi\|_{\rm HS}^2
\le C T^{-1/12}.
$$
短时正主控给出 $\lambda^2\|B_R\phi\|_{\rm HS}^2\le C_\tau$，因为 $|b|$ 的快速衰减包络可以取为与 $T$ 无关。因此由 Cauchy–Schwarz，远区二次型中以 $B_R$ 代替 $P_R$ 产生 $O_\delta(T^{-1/24})$ 的上极限误差。纯库仑情形也成立。

### 5.1　局部迹的极限

仍固定 $T$。因 $W_\delta$ 在 $|y|\to\infty$ 一致趋零，可在一致范数下用有限个 $\psi(z)^2 c(y)$ 的实线性组合逼近，其中 $\psi,c$ 实值光滑紧支，$\psi$ 支于稍大起点环。这里用到任一实值光滑紧支起点权可用平方差表示。上述局部 Hilbert–Schmidt 界控制逼近误差。对每个乘积权有
$$
\begin{aligned}
\lim_{R,\lambda\to0}\lambda^2
\operatorname{Tr}(\psi B_R^* c B_R\psi)
&=(2\pi)^{-4}\int dz\,d\xi\,\delta\big(|\xi|^2/2-1/|z|\big)\,\psi(z)^2\\
&\quad\times\int_{\mathbb R}|\widehat b(t)|^2 c(Y_0(t;z,\xi))dt .
\end{aligned}
\tag{11}
$$
这里 $Y_R$ 为经典流 $\Phi_R^t$ 的位置分量。只用局部 Hilbert–Schmidt 范数定义迹，允许纯库仑投影的总秩无限。

固定 $\epsilon>0$，剔除 $l\le 2\epsilon$ 的两极帽。在保留方向上零能库仑流避开奇点，在任一固定时间段内留在紧集。确实，$l^2\le 2r$ 给出正的半径下界，能量守恒随即给出速度上界。取第 3.2 节的 $F_z$，当 $R=p=0$ 时有 $H_pF_z=1/r$。因 $F_z$ 在 $x=z$ 恒为 0，故非零时间不能回到起点。令 $\operatorname{supp}\widehat b\subset[-T_1,T_1]$。由紧性和连续依赖，对固定充分小的 $v_0>0$，可使 $l\ge\epsilon$、$p$ 足够接近零的起始点在 $|t|\le 3T_1$ 一致留在光滑紧集，且在 $v_0\le |v|\le 2T_1$ 的终点与起点间有一致正距离。这些界对小 $R$ 一致。

取 $a(z,\xi)=\psi(z)g(z,\xi)$，其中 $0\le g\le1$ 光滑，支于上述好方向与窄能带，在起点环上方 $l\ge2\epsilon$ 且 $p=0$ 的邻域为 1。取 $A=a^w$。与第 3.1 节相同的短时正主控给出
$$
\lambda\|B_R\psi-b(H_R/\lambda) A\|_{\rm HS}
\le C_\tau\epsilon+o_{\epsilon,T,\tau}(1).
$$
事实上 $\psi-A$ 在能量面上只留下极帽，且 $(1-\chi_0(H_R))b(H_R/\lambda)A$ 是任意高阶小量。固定 $\epsilon,T$ 后本节各符号按与 $\lambda$ 无关的尺度截断，$g$ 可取为随 $R$ 光滑势局部收敛的截断。

### 5.2　只用主符号的固定时间输运

若 $D=d^w$ 为支于上述好集的实符号量子化，则在所需固定时间段上
$$
U(s)D=(d\circ\Phi_R^{-s})^w U(s)+O_{\rm HS}(\lambda^{1/2}).
\tag{11a}
$$
事实上，输运后的符号满足 $\partial_s d_s+H_p d_s=0$。按第 3.3 节在核中点将势差展开至二阶，余项对核乘 $O(|x-y|^3/\lambda)$。核由 $C_N\lambda^{-3}(1+|x-y|/\lambda)^{-N}$ 控制且中点在固定紧集，故此余项的 Hilbert–Schmidt 范数是 $O(\lambda^{2-3/2})$。核在固定的细管外切除，代价为任意高阶，管内两个变量均避开奇点。由酉性和 Duhamel 公式即得 (11a)。

用 (11a) 前后各一次，中间将乘法 $c$ 与量子化作一次主符号乘法，得到
$$
cU(t)A=U(t)D_t+O_{\rm HS}(\lambda^{-1/2}),
\qquad D_t=(c(Y_R(t;z,\xi))a(z,\xi))^w .
$$
中间的乘法余项带一个 $\lambda$，故只得此精度。先对右侧的 $b(H_R/\lambda)A$ 作 Fourier 反演，以本式替换 $cU(t)A$。因左侧 $\lambda\|b(H_R/\lambda)A\|_{\rm HS}$ 有界，归一化误差为 $O_{\epsilon,T,\tau}(\lambda^{1/2})$。再展开左侧并以 $v=t-s$ 表示时间差，余下
$$
\frac{\lambda^2}{(2\pi)^2}
\iint \widehat b(t)\overline{\widehat b(t-v)}
\operatorname{Tr}(A^* U(v)D_t)\,dt\,dv .
$$

当 $v_0\le |v|\le 2T_1$ 时，将 $A,D_t$ 的符号按位置分成固定有限个直径小于分离距离十分之一的片。核截断管可以选得更细。若两片的输入支集不交，则其 Hilbert–Schmidt 内积为零，因 $U(v)$ 只作用于输出变量。若输入相交，则由 (11a) 传播 $D_t$ 的这一片。所得主项的输出支集与相应 $A$ 片的输出支集不交。余项配对后乘 $\lambda^2$ 至多为 $C\lambda^2\lambda^{-3/2}\lambda^{1/2}=C\lambda$。这就删去了离开零的时间差。

在 $v=0$ 附近用光滑截断。与 B1 式 (2) 相同，对 $v$ 和能量作两变量驻相，振幅在 $v=0$ 取值。因 $A,D_t$ 均支于固定光滑紧集，此推导对 $t$ 一致，也适用于复值的时间权。驻相给 $2\pi\lambda$，乘以 $\lambda^2(2\pi)^{-2}(2\pi\lambda)^{-3}$ 得 $(2\pi)^{-4}$。能量面上的乘积为 $a^2 c(Y_R(t))$，时间权为 $|\widehat b(t)|^2$。先取 $R,\lambda\to0$，再令 $\epsilon\downarrow0$，得到 (11)。

式 (11) 对 $R=0$ 给出同一极限，故两式相减再令 $T\to\infty$ 得 (10)。结合 (8)–(10)，先固定 $\delta$，再令 $R,\lambda\to0$，最后令 $\delta\to0$。若 $E$ 表示 (1) 中扣掉两个明确项的差额，所得结论为
$$
\limsup_{R,\lambda\to0}
\big(|E|-C R^\gamma(1+\log(1/\lambda))\big)_+=0 .
$$
这正是 (1)，其中显式常数不依赖 $\delta$。

## 6　各尺度的局部化与极端半径

在放大后的固定环上，若 $U$ 的各阶导数及函数值一致有界，E 的局部引理适用于 $-\eta^2\Delta/2+U$，取 $0<\eta\le1$。深负谱的任意阶衰减只用该环的稍大邻域，常数与负谱总秩无关。其余光滑紧能量截断用 B1 第 7 节的嵌套预解式交换子局部化。以下分别处理求和的两端。

**外部。** 当原始半径 $R\gg1$，改用势 $U_R(z)=R^4 V(Rz)$ 和参数 $\eta=hR$。中性 TF 远尾 $V(r)\sim-c_\infty r^{-4}$，由方程可得 $U_R$ 在固定放大环上各阶一致有界、严格负。若 $\eta$ 小，只用固定紧区证明中无需无回返的 $O$ 版本，单环有
$$
h^2\left|\int w(x/R)(X_P-L_P)\,dx\right|
\le C h^2 R^{-1}\eta^{-2}(1+\log(1/\eta))
=C R^{-3}(1+\log(1/(hR))).
$$
若 $\eta$ 有正下界，把算子再除以 $\eta^2$，局部动能系数固定、势有界，故放大环的负谱投影对角有一致上界。回原尺度后 $P(x,x)\lesssim R^{-3}$，在 $|y-x|<cR$ 处由两个对角核的 Cauchy–Schwarz 估计，在其余区域由 $P(x,x)/(cR)$ 控制交换。因此整环 $\int (X_P+L_P)\le C/R$。合并这两类环后，在 $R>A$ 区域除以 $\log(1/h)$ 的缩放误差的上极限为 $O(A^{-3})$。

**最内侧。** 在 $|x|\lesssim B h^2$，$B$ 固定，令 $x=h^2z$。缩放后算子势在 $-1/|z|$ 和 0 之间，半经典参数为 1。对整个负谱子空间使用库仑相对界。算子由纯库仑基态给出一致下界 $-1/2$，故归一化负谱向量 $u$ 满足 $\|A u\|_2\le1/2$。由三维 Hardy 不等式 $\|u/|z|\|\le2\|\nabla u\|$ 及插值，得到 $\|u\|_{H^2}\le C$，于是 $|u(z)|\le C$ 一致成立。按单位距离分开近远端积分，放大球上 $X+L$ 的积分有界。故最内侧只有 $O_B(h^{-2})$，纯库仑情形亦然。


## 7　逐环求和

取非增光滑函数 $\varphi(r)$ 在 $[0,1]$ 为 1，在 $[2,\infty)$ 为 0。固定 $0<a_1<1/2$，记 $\varphi_{a_1}(x)=\varphi(|x|/a_1)$，$L_h=\log(1/h)$。以 $P_V,P_C$ 分别表示原参数 $h$ 下的固定屏蔽势和纯库仑势负谱投影。我们证明
$$
\begin{aligned}
&\lim_{h\downarrow0}\frac{h^2}{L_h}
\int\varphi_{a_1}\{(X_{P_V}-L_{P_V})-(X_{P_C}-L_{P_C})\}\,dx\\
&\qquad=\frac{1}{36\pi^3}\int_{|x|>0}\varphi_{a_1}(x)\Delta V(x)\,dx .
\end{aligned}
\tag{12}
$$
右侧取穿孔空间上的普通 Laplace 导数。

令 $R_j=a_1 2^{-j}$、$\lambda_j=h/\sqrt{R_j}$ 和 $w(z)=\varphi(|z|)-\varphi(2|z|)$，则 $\varphi_{a_1}$ 在 $|x|>0$ 是 $w(x/R_j)$ 的和。第 $j$ 环在左侧除以 $L_h$ 之前的贡献为 $\lambda_j^2(D_{R_j}-D_0)(w;\lambda_j)$。由缩放及 (2)，
$$
\int w\,\Delta V_{R_j}=\int w(x/R_j)\Delta V(x)\,dx=O(R_j^{3/2}).
$$
给定充分小的 $\eta>0$，将环分为三组。

- 对 $R_j>\eta$ 的固定有限个环用 B1，纯库仑势满足第 5.1 节的无回返条件。故各环除以 $L_h$ 后的极限恰为相应的右侧积分。
- 在 $R_j\le\eta,\ \lambda_j\le\eta$ 时用 (1)。其中显式对数项的和除以 $L_h$ 后至多为 $C\eta^{3/2}$，带 $R_j^\gamma$ 的误差和同样至多为 $C\eta^\gamma$，均由几何级数得到。联合 $o(1)$ 项逐环至多为 $\omega(\eta)$，其中 $\omega(\eta)\to0$。环数为 $O(1+L_h)$，故这部分的归一化上极限至多为 $C\omega(\eta)$。
- 当 $\lambda_j>\eta$ 时，所余权重望远镜相消，全在 $|x|\le 2h^2/\eta^2$ 的球内，由第 6 节其贡献为 $O_\eta(1/L_h)$。

右侧积分在 $R_j\le\eta$ 的尾部绝对收敛并且为 $O(\eta^{3/2})$。先令 $h\downarrow0$，再令 $\eta\downarrow0$，得 (12)。

**纯库仑环。** 由 B3 式 (K1)，$\lambda^2D_0(w;\lambda)$ 趋于 $7\ln 2/(24\pi^2)$，因为 $\int w(z)|z|^{-3}dz=4\pi\ln 2$。满足 $\lambda_j\le\eta$ 的环数是 $2L_h/\ln 2+O_{a_1,\eta}(1)$。取 $\eta$ 充分小使每环误差任意小，其余仍由最内球估计控制。于是
$$
\lim_{h\downarrow0}\frac{h^2}{L_h}
\int\varphi_{a_1}(X_{P_C}-L_{P_C})dx
=\frac{7}{12\pi^2}.
$$

**合并。** 对固定 $A>2a_1$ 在权重 $\varphi_A-\varphi_{a_1}$ 上使用 B1。外端 $1-\varphi_A$ 按第 6 节在 $A\to\infty$ 时消去。加上 (12)，全部屏蔽积分正好合为穿孔空间上的 $\int\Delta V=-4\pi$。这是散度定理的直接结果，外球通量趋零，内球通量趋于 $-4\pi$。因此
$$
\boxed{\displaystyle
\lim_{h\downarrow0}\frac{h^2}{\log(1/h)}
\int_{\mathbb R^3}(X_{P_V}-L_{P_V})\,dx
=\frac{7}{12\pi^2}-\frac{1}{9\pi^2}
=\frac{17}{36\pi^2}.}
$$
令 $h=Z^{-1/3}$，物理坐标与 TF 坐标之间的交换能缩放因子为 $Z^{1/3}$，故该模型中正交换幅度减 LDA 对 $Z\log Z$ 的系数为 $17/(108\pi^2)$。这里只处理零能阈值下全部负谱双占据的投影。该投影的粒子数可以不同于 $Z$。E 在总能上界里单独处理计数差，式 (T) 比较的是两边各自同密度扣除后的量。
