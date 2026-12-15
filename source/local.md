# B1　固定紧区的交换对数项

本节使用[标准的局部半经典函数演算、有限时间传播与带参数驻相](https://math.berkeley.edu/~zworski/semiclassical.pdf)。[Ivrii 的局部交换估计](https://arxiv.org/abs/0708.3934) 给出了相关的 Weyl 近似。论证的适用范围是固定的光滑紧区。所有小量均取紧区不变后令 $h\downarrow0$，没有假定误差在紧区趋近原子核或移向无穷时一致。核心问题是尖锐投影与短时平滑投影的交叉项，直接使用 Cauchy–Schwarz 估计会损失所需的一个 $h$ 次幂。下面的球均值抵消用于避免这一损失。

## 1　局部命题

令 $H_h=-h^2\Delta/2+V$，$P=\boldsymbol1_{(-\infty,0)}(H_h)$，$k(x)=\sqrt{-2V(x)}$。令 $K$ 为 $V$ 光滑且严格为负的开集内的紧集。所有常数可依赖于它的小邻域。以 $P$ 表示单自旋投影，定义
$$
X_P(x)=\int \frac{|P(y,x)|^2}{|y-x|}\,dy,
\quad L_P(x)=\frac34(3/\pi)^{1/3}(2P(x,x))^{4/3}.
$$

所用的局部假设如下。

1. 以下条件在 $K$ 的稍大紧邻域内成立。零能经典流从该邻域上方出发，除 Liouville 零测集外在任意有限时段上留在光滑部分。记 $p=|\xi|^2/2+V$，$Y$ 为轨道位置，$K_+$ 为该邻域，$d\Sigma=dx\,d\xi\,\delta(p)$。要求整个时间段内曾回到起点的初值合在一起仍为零测，不要求动量回到原值。等价地，
$$
\forall\,0<a<b<\infty,\qquad
\Sigma\bigl(\{(x,\xi)\in p^{-1}(0):x\in K_+,\;
\exists\,t,\ a\le |t|\le b,\ Y(t;x,\xi)=x\}\bigr)=0.
$$

2. 使用局部标准半经典演算。具体需要光滑紧支能量截断的局部伪微分展开，紧相空间内的有限时间传播，及远低于局部势的负谱在 $K$ 上的任意阶衰减。对光滑有下界、无边界的标准 Schrödinger 实现，这些是常规局部性质。对库仑奇点，以下只沿避开奇点的紧轨道段传播。第 7 节说明模型局部化方式。

目标是对任意 $w\in C_c^\infty(K^\circ)$ 得到
$$
\int w(x)(X_P(x)-L_P(x))\,dx
=\frac{h^{-2}\log(1/h)}{36\pi^3}\int w\,\Delta V\,dx
+o_K(h^{-2}\log(1/h)).
\tag{1}
$$
若缺少无回返假设，下面的方法仍给出同一尺度的 $O_K$ 上界，但不再确定系数。

## 2　短时投影和局部谱窗

选择实偶函数 $\rho\in\mathcal S$，使 $\widehat\rho$ 在原点邻域恒为 1，支集位于充分短的时间内。用 $f=\boldsymbol1_{(-\infty,0)}*\rho$ 定义 $S=f(H_h/h)$ 和 $Q=P-S$。$f$ 可以不是正的，它在负无穷趋于 1，在正无穷趋于 0，差于阶跃的部分两侧快速衰减。严格地说，可取 $\chi\in C_c^\infty$ 在 $0$ 附近恒为 1，把 $S$ 改写为 $\chi(H_h)f(H_h/h)+[(1-\chi)\boldsymbol1_{(-\infty,0)}](H_h)$，并相应定义 $Q$。下面采用后一种定义，所有谱窗均局限于小的固定能量带。

以下使用两种短时估计。第一种对任意固定的非负快速衰减函数 $b$，其 Fourier 支集足够短，及固定微局部截断 $A$ 成立。设 $A$ 的主符号为 $a$，起点支集紧且靠近 $K$，$p=|\xi|^2/2+V(x)$，$d\Sigma=dx\,d\xi\,\delta(p)$。则
$$
h^2\operatorname{Tr} A^* \chi(H_h)^2 b(H_h/h)A
=(2\pi)^{-3}\int b\, \int|a|^2d\Sigma+o_A(1).
\tag{2}
$$
能量截断 $\chi$ 在零能附近恒为 1。对空间点的对角核，将 $dx$ 去掉后有相同的主项。证明用传播核与 Fourier 反演，近 $t=0$ 以 $(t,p)$ 为两个法向变量作驻相，其 Hessian 行列式为 $-1$。短时间无其他回返。由非负主控可得单位 $h$ 窗的对角核一致为 $O(h^{-2})$。对任意快速衰减的可测窗函数也可用主控。取带极短 Fourier 支集的非负 Schwartz 函数 $b_0$，使其在 $[-1,1]$ 上大于 1。用各个整数区间上的上确界作系数叠加 $b_0$ 的整数平移，即得非负、快速衰减、带极短 Fourier 支集的上界。特别地，
$$
|Q(y,x)|+|h^{-1}(H_yQ)(y,x)|\le C h^{-2}
\tag{3}
$$
在紧区内成立。这里使用谱的 Cauchy–Schwarz 不等式和上述对角估计。

第二种估计是第 3 节需要的窄窗上界。对于固定非负 Schwartz 函数 $b$ 具有任意固定紧 Fourier 支集，及 $\phi$ 为光滑空间截断，在假设 1 下，
$$
\lim_{h\to0}h^2\operatorname{Tr}\,\phi\, b(H_h/h)\chi(H_h)^2\phi
=(2\pi)^{-3}\int b\,\int \phi^2d\Sigma.
\tag{4}
$$
为验证这一延伸，将 $\widehat b$ 分为短时部分与离开 0 的有限时间部分。后一部分对应的函数记为 $b_1$。在起始能量面上去掉不光滑路径及发生空间回返的零测集，以任意小的开集及其平滑截断覆盖坏方向。对保留的紧好集，传播的终点在相关时间段内与起点有一致正距离。由有限时间传播，好集部分在对角邻域内是 $O(h^\infty)$。在离开 $p=0$ 的区域用时间非驻相，或用 $b_1(E/h)$ 的快速衰减。坏集部分的迹可用谱 Cauchy–Schwarz 和 $|b_1|$ 的短时非负上界估计。具体地，若 $A$ 为坏集上的起点截断，则
$$
|\operatorname{Tr}\,\phi b_1(H_h/h)\chi(H_h)^2 A|
\le
\big(\operatorname{Tr}\,\phi |b_1|(H_h/h)\chi(H_h)^2\phi\big)^{1/2}
\big(\operatorname{Tr}\,A^* |b_1|(H_h/h)\chi(H_h)^2 A\big)^{1/2}.
$$
乘 $h^2$ 后，(2) 给出的上极限为坏集测度平方根的常数倍。截断导数的依赖只进入固定截断的 $o(1)$ 项。取极限时先令 $h\downarrow0$，再缩小坏集。由此得到 (4)。在此证明中可先选由好方向组成的紧子集，截下其邻域后把其余部分视为坏集，不需要假设回返集合本身闭合。

## 3　尖锐谱误差在对角附近的行质量

记 $Q_j=(H_h/h)^jQ$。所需的核心结论为
$$
\lim_{d\downarrow0}\limsup_{h\downarrow0}
\sup_{h\le r\le d}
\frac{h^2}{r}\int_K dx\int_{|y-x|<r}|Q_j(y,x)|^2dy=0,
\qquad j=0,1.
\tag{5}
$$
去掉无回返假设后可以把右侧换成有限常数。

首先，对任意 $u\in\operatorname{Dom} H_h$ 和 $x\in K$，有局部拟模估计
$$
\int_{|y-x|<r}|u(y)|^2dy
\le C r\big(\|u\|_2^2+\|H_hu/h\|_2^2\big),
\quad h\le r\le d_0 .
\tag{6}
$$
在 $p=0$ 上 $|\xi|$ 一致远离 0，可按有限多个方向分块。每块上旋转坐标，使 $p=e(y,\xi)(\xi_1-a(y,\xi'))$，其中 $e$ 椭圆，$a$ 实值。设 $B$ 是该块的局部截断。用横向自伴量子化 $a^w(y_1,y',hD')$，则
$$
(hD_1-a^w)Bu=R H_hu+O_{L^2\to L^2}(h)u
$$
且 $R$ 一致有界。此式由符号相乘直接得到，截断可取适当支撑，使所有微分均处于光滑区。沿 $y_1$ 积分能量不等式并在固定有界坐标片内选一个 $L^2_{y'}$ 切片作为初值，有 $\sup_{y_1}\|Bu(y_1,\cdot)\|_2\le C(\|u\|+\|H_hu/h\|)$。积分长度至多 $2r$。椭圆补集由 $O(\|H_hu\|+h\|u\|)$ 的 $L^2$ 界处理。这证明 (6)。

取 $0<\epsilon<1$，拆分
$$
Q=R_\epsilon+F_\epsilon(H_h/h)\chi(H_h),
\quad R_\epsilon=\big(\boldsymbol1_{H_h<0}-f(H_h/(\epsilon h))\big)\chi(H_h),
\quad F_\epsilon(v)=f(v/\epsilon)-f(v).
$$
令 $\phi=1$ 于 $K$，支集稍大但仍符合假设。对 $0\le j\le2$，由非负主控和 (4) 得
$$
\limsup_{h\to0} h^2\|(H_h/h)^j R_\epsilon\phi\|_{\rm HS}^2\le C\epsilon.
$$
因为 $|v|^{2j}|\boldsymbol1_{v<0}-f(v/\epsilon)|^2$ 可由一个与 $\epsilon$ 无关的短时非负函数 $b(v/\epsilon)$ 控制，且其积分为 $O(\epsilon)$。把 (6) 用于每一列 $u(y)$，再对起点 $x$ 积分，即可控制窄余窗对 (5) 的贡献。

另一方面，$\widehat F_\epsilon$ 光滑且支集位于固定离开零的时间段，因为它正比于 $(\widehat\rho(\epsilon t)-\widehat\rho(t))/t$。对 $v^j F_\epsilon(v)$ 亦如此。像证明 (4) 一样，只在输入端即 $x$ 变量上把 $\phi$ 分成好集与坏集。好集在统一小的对角管中为 $O(h^\infty)$。对坏集截断 $A$，给 $|v|^{2j}|F_\epsilon(v)|^2$ 取一个短时正上界再用 (2)，得到
$$
\limsup_{h\to0}h^2\|(H_h/h)^j F_\epsilon(H_h/h)\chi(H_h)A\|_{\rm HS}^2
\le C_\epsilon\int |a|^2d\Sigma,\quad 0\le j\le2 .
$$
因为截断只作用于输入端，(6) 中 $H_y$ 作用时没有坏集截断的交换子。先固定 $\epsilon$，再令坏集测度充分小并选定相应的对角管半径。最后令 $\epsilon\downarrow0$。这给出 (5)。不做时段拆分而直接用 (2) 和 (6)，得到无任何回返限制的 $O$ 版本。

由 (3)、(5) 及 $\|Q\phi\|_{\rm HS}^2=O(h^{-2})$ 可知
$$
\int_K dx\int\frac{|Q(y,x)|^2}{|y-x|}\,dy=o(h^{-2}\log(1/h)).
\tag{7}
$$
在 $r<h$ 用 (3)，在 $h\le r\le d$ 分成倍增区间用 (5)，在 $r>d$ 用 Hilbert–Schmidt 界。这个论证尚未控制线性项。

## 4　短时投影在两个距离尺度上的统一表达

在 $K$ 的邻域定义 Jacobi 度规 $g=k^2dy^2$。设 $s=d_g(x,y)$，$y=\exp_x^g(s\omega)$，$\omega\in S^2$ 用正交标架表示。写
$$
d=|y-x|,\qquad d\operatorname{vol}_g=J(s,\omega)s^2ds\,d\omega,
\quad dy/d= s B(s,\omega) ds\,d\omega,
\quad B=\frac{sJ}{d k(y)^3}.
$$
有 $J=1+O(s^2)$，$B(0,\omega)=k(x)^{-2}$。下文的 $s$ 导数固定 $u=s/h$，作用于截到足够高阶的短时参数解。原核与该近似在此紧区上的 $O(h^N)$ 误差先按绝对值积分去掉，取 $N$ 足以吸收所需的有限个负幂。库仑权在局部可积。这里不对尖锐谱余项求参数导数。设
$$
U(s,\omega,u)=h^3 S(y,x),\qquad
U_0(u)=\frac{k(x)^3}{2\pi^2}\frac{\sin u-u\cos u}{u^3}.
$$
取 $d_0$ 足够小，使正负两条短轨道的时间都在 $\widehat\rho=1$ 的平台内。在 $0\le s\le d_0$、$u\ge1$ 上，局部短时构造给出
$$
U(0,\omega,u)=U_0(u),\qquad
U(s,\omega,u)=-a(s,\omega)\frac{\cos u}{u^2}+O_{C_s^3}(u^{-3}),
\tag{8}
$$
其中 $a$ 为光滑实振幅。$\partial_sU(0,\omega,u)$ 对 $\omega$ 为奇函数。等式允许舍去任意高阶的光滑核误差。对 $0\le u\le1$，改用 $h$ 展开 $h^3S(\exp_x^g(hu\omega),x)$，零阶仍为 $U_0$，一阶为奇角函数，余项 $O(h^2)$。此外 $S(x,x)=k^3/(6\pi^2h^3)+O(h^{-1})$。

下面说明这里所需的一致性。局部谱截断 $\chi(H_h)$ 的短时传播核可写成
$$
(2\pi h)^{-3}\int e^{i(\Phi(t,y,\xi)-x\cdot\xi)/h}
b(t,y,\xi;h)\,d\xi,
\quad \Phi(0,y,\xi)=y\cdot\xi,\quad
\partial_t\Phi(0,y,\xi)=-p(y,\xi),
$$
其中动量在紧的非零速度带内，$b$ 有任意有限阶光滑展开。实际使用可先取足够高阶近似，使余项在 $h^3 S$ 中统一为 $O(h^N)$，$N$ 任意大。采用 $\widehat\rho(t)=\int e^{itv}\rho(v)\,dv$，则
$$
 f(v)=\frac12+\frac1{2\pi}\operatorname{pv}\int e^{-itv}
 \frac{\widehat\rho(t)}{it}\,dt .
$$
令 $t=s\tau$，$h=s/u$。相位为 $u\Psi$，其中
$$
\Psi=\frac{\Phi(s\tau,\exp_x^g(s\omega),\xi)-x\cdot\xi}{s}.
$$
在有界 $\tau$ 上 $\Psi$ 延拓到 $s=0$，其值为 $\omega\cdot\xi/k(x)-\tau p(x,\xi)$。对 $|\tau|$ 足够大且 $|s\tau|$ 不超过短时时限的情形，$|\partial_\xi\Psi|\ge c|\tau|$，因为 $\partial_\xi\Phi=y-t\xi+O(t^2)$ 且速度远离零。有限次参数导数只增加有限次 $u$ 和 $1+|\tau|$ 的幂。任意多次动量分部积分因此控制整个尾段。近 $\tau=0$ 同样对动量非驻相，对 $1/\tau$ 用对称主值减去零点值，所需的一次 $\tau$ 导数也由动量分部积分控制。半个恒等分量及光滑低能截断的局部伪微分核在 $u$ 上快降。低能部分先在局部势下方充分远处光滑截断，误差对缩放势族的一致界见 B2 第 6 节。

其余紧时段内仅有两个非退化驻点。在 $s=0$ 时它们为 $(\tau,\xi)=(\pm k(x)^{-2},\pm k(x)\omega)$，Hessian 在两个切向方向上为 $-\tau I_2$，在时间与径向动量上的子式为 $-k(x)^2$。对小 $s$，两者分别给出去往 $y$ 的短轨道及其负时间伙伴，驻相值恰为 $\pm1$，因为零能约化作用量是 $\pm s$。四变量带参驻相给出下述稍强于 (8) 的形式。对任意预先指定的有限阶数，先把参数解取至足够高阶，有
$$
\begin{aligned}
U&=e^{iu}a_+(x,\omega,s,u)+e^{-iu}a_-(x,\omega,s,u)+a_\infty,\\
|\partial_{x,\omega,s}^{\alpha}\partial_u^j a_\pm|
 &\le C_{\alpha j}u^{-2-j},\qquad
|\partial_{x,\omega,s}^{\alpha}\partial_u^j a_\infty|
 \le C_{\alpha j N}u^{-N},\qquad u\ge1 .
\end{aligned}
\tag{8a}
$$
这里 $N$ 可事先任取。取出两个指数后，驻点附近可作依赖参数的 Morse 坐标变换，归结为固定非退化二次型的驻相。每次 $u$ 导数作用于指数时带出一个二次型，因而多得 $u^{-1}$。作用于振幅里的 $h=s/u$ 也满足同一界。非驻相余项用前述分部积分。这样同时控制了固定 $u$ 的 $s$ 导数和光滑参数的混合导数。对应原核的高阶误差可在任意预先指定的有限个 $x,y$ 导数下取至 $O(h^N)$，此处微分固定 $h$。主系数由实主振幅、驻相符号及主值因子 $1/(i\tau)$ 给出，两支的主振幅相等且为实数。

由相位在 $s=0$ 的值和各分量的 Fourier 反演，零阶核为冻结势的完整费米球。对 $0\le u\le1$ 用 $t=h\tau$，大 $|\tau|$ 时仍用动量分部积分，小 $|\tau|$ 时只需主值减法。两种展开的一阶角函数的奇性也可从下节式 (9a) 推出。固定 $u$ 时，
$$
\frac{\exp_x^g(hu\omega)-x}{h}
=\frac{u\omega}{k(x)}+h u^2 C_x(\omega,\omega)+O_u(h^2)
$$
中 $C_x$ 为双线性映射。冻结核是偶函数，其梯度与 $C_x(\omega,\omega)$ 之积为奇函数。欧氏坐标下一阶核本身也是奇函数。$B$ 的一阶项由同一展开及 $J=1+O(s^2)$ 可知为奇函数。

若终点离开固定小邻域，可选短时支集使该处核在局部输入到全空间的 Hilbert–Schmidt 范数为 $O(h^\infty)$。这里还可取输入变量的有限个导数，因传播近似的初值误差和方程残差均可预先提高阶数。对输入变量用取值于 $L^2_y$ 的 Sobolev 嵌入，即得逐个 $x$ 一致的行范数估计。对任何固定的更小距离阈值 $d_1$，阈值以外而仍可由短轨道到达处，驻相证明给 $O_{d_1}(h^{-1})$。此处时间截断不必为 1。故整个阈值以外的交换为 $O_{d_1}(h^{-2})$。

## 5　用同一个积分求出对数项和近核常数

令 $g=\nabla V(x)$，$H=\nabla^2 V(x)$。本节 $g$ 指向量，距离 $s$ 仍按前节度规定义。取光滑非增函数 $\zeta$，在 $[0,1]$ 等于 1，在 $[2,\infty)$ 等于 0。距离权取 $\zeta(d/\delta)$，$d=|y-x|$。令 $u=kd/h$，$f_0(u)=(\sin u-u\cos u)/u^3$。将 $S$ 与起点处的冻结费米球核 $k^3 f_0(u)/(2\pi^2 h^3)$ 比较。选 $\delta$ 充分小，使该权重支集内全部短轨道均位于时间平台。

### 5.1　为什么可以固定欧氏变量求导

先固定 $x$ 及额外参数 $L\ge1$，定义
$$
I_L(h)=h^4\int\frac{|S(y,x)|^2}{d}\,\zeta\left(\frac{kd}{Lh}\right)dy .
$$
只考虑 $hL$ 充分小。用第 4 节的 Jacobi 坐标，令 $v=s/h$，则
$$
\begin{aligned}
I_L(h)&=\int_{S^2}\int_0^\infty v\,G_L(hv,\omega,v)\,dv\,d\omega,\\
G_L(s,\omega,v)&=B|U|^2
 \zeta\!\left(\frac{v}{L}\frac{k d(s,\omega)}{s}\right).
\end{aligned}
$$
对 $v\ge1$，$G_L$ 和前三阶 $s$ 导数均为 $O((1+v)^{-4})$，支撑于 $v\le C L$。在小坐标片内 $kd/s$ 有严格正下界，截断在导数非零处有 $v/L=O(1)$。式 (8a) 中的驻相值恒为 $\pm1$，故固定 $v$ 时对 $s$ 求导不损失 $v$ 的幂次。对 $v\le1$ 直接按 $h$ 展开。以上对 $L\ge1$ 一致。可先统一限制 $v\le CL$ 再展开，这保证了整个 Taylor 线段在坐标片内。记 $I_{j,L}$ 为 $h^j$ 的系数。由三阶余项估计，
$$
\left|I_L(h)-\sum_{j=0}^2 h^j I_{j,L}\right|
\le C h^3\left(1+\int_1^{CL}\frac{v^4}{(1+v)^4}\,dv\right)
\le C h^3(1+L).
$$
此处展开的是有限阶光滑参数解。原核的高阶误差取足够高阶后，纵使乘以 $O(L^2)$ 的积分体积，仍可并入此界。

对每个固定 $L$，精确地有另一表示
$$
I_L(h)=\int_{\mathbb R^3}\frac{|h^3 S(x+hz,x)|^2}{|z|}
                 \zeta(k|z|/L)\,dz .
$$
此时只在有限 $z$ 区间求渐近系数。由系数唯一性，它们就等于同一 $I_{j,L}$。零阶为同样截断的冻结积分，一阶球平均为零。至此方可代入 $L=k\delta/h$。交换积分乘 $h^2$ 后，余项至多 $Ch(1+L)=O(h+\delta)$。欧氏坐标下的展开只用来识别每个 $L$ 的系数，未在增长的 $z$ 区间上使用其余项。

### 5.2　求出三个局部系数

令 $z=u\omega/k$，$\omega$ 在此指欧氏单位方向。在固定 $z$ 上写 $h^3 S(x+h z,x)=P_0+h P_1+h^2P_2+O_z(h^3)$。只需要
$$
\begin{aligned}
P_0&=\frac{k^3}{2\pi^2}f_0(u),&
P_1&=-\frac{g\cdot\omega}{4\pi^2}\sin u,\\
\overline{P_2}
&=P_{2,g}+P_{2,\Delta},\\
P_{2,g}&=\frac{|g|^2}{48\pi^2 k^3}
  \big[(u^2-1)\cos u-u\sin u\big],\\
P_{2,\Delta}&=-\frac{\Delta V}{2\pi^2 k}
\left(\frac{u\sin u}{18}+\frac{\cos u}{12}\right).
\end{aligned}
\tag{9a}
$$

下面直接用右量子化计算。设 $F$ 是光滑紧支谱乘子，$p=|\xi|^2/2+V(x)$。将 $F(H_h)(y,x)$ 写成相位 $(y-x)\cdot\xi/h$ 的积分，振幅取在输入点 $x$。其二阶右符号为
$$
\begin{aligned}
\mathcal R(F)
={}&F(p)+\frac{ih}{2}(\xi\cdot g)F''(p)\\
&-h^2\left[\frac{\Delta V}{4}F''(p)
+\frac{\xi^T H\xi+|g|^2}{6}F^{(3)}(p)
+\frac{(\xi\cdot g)^2}{8}F^{(4)}(p)\right].
\end{aligned}
$$
确实，右乘 $H_h$ 在此符号上作用为 $p+ih\xi\cdot\partial_x-h^2\Delta_x/2$。上式逐阶满足
$$
\mathcal R(pF)=\left(p+ih\xi\cdot\partial_x-h^2\Delta_x/2\right)\mathcal R(F)
\pmod {h^3},\qquad \mathcal R(1)=1.
$$
因此对 $F(p)=(p-\mu)^{-1}$，$\operatorname{Im}\mu\ne0$，即给出唯一的二阶预解式符号。近解析延拓积分便给出光滑乘子的公式。

对平滑阶跃的能量带，先固定 $\tau$，代入 $F(p)=\chi(p)e^{-i\tau p}$。此时所得系数等于第 4 节短时参数解在 $t=h\tau,\ y=x+hz$ 的系数，这是固定 $\tau,z$ 的两个展开的唯一性。再对 $\tau$ 作主值积分。对任意固定有界 $z$ 集，当 $|\tau|$ 足够大时，传播相位除以 $h$ 后的动量梯度大小至少为 $c|\tau|$。取至多三次 $h$ 导数，至多多出固定次 $1+|\tau|$ 的幂。故对有限阶参数解先作动量积分后，尾部连同这些导数任意次快降。零点附近由主值减法处理。这样可以逐项计算系数，$\widehat\rho(h\tau)$ 在求系数时只留下常数 1。于是含半恒等项的能带在系数中给出 $\chi(p)\mathbf1_{p<0}$ 及其分布导数。这里 $p=0$ 时 $\partial_\xi p\ne0$。光滑低能项加回后，乘积法则使所有 $\chi$ 导数消去。此论证用到了固定 $z$ 上的短时参数解，没有把光滑函数演算的余项界用于阶跃。

令 $P_{0,E}=(2\pi)^{-3}\int_{p<E} e^{iz\cdot\xi}\,d\xi$，$D_j=\partial_E^jP_{0,E}|_{E=0}$。按 $\xi$ 分部积分，利用
$$
\partial_{\xi_i}\partial_{\xi_j} F^{(m)}(p)
=\delta_{ij} F^{(m+1)}(p)+\xi_i\xi_j F^{(m+2)}(p),
$$
得
$$
\begin{aligned}
P_1&=-\tfrac12(g\cdot z)D_1,\\
P_2&=-\tfrac16(z^THz)D_1+
\left(\tfrac18(g\cdot z)^2-\tfrac1{12}\Delta V\right)D_2
+\tfrac1{24}|g|^2D_3 .
\end{aligned}
$$

记 $k_E=\sqrt{2(E-V(x))}$，冻结核 $P_{0,E}$ 的前两阶导数为
$$
\partial_E P_{0,E}=\frac{k_E\operatorname{sinc}(k_E|z|)}{2\pi^2},
\qquad
\partial_E^2 P_{0,E}=\frac{\cos(k_E|z|)}{2\pi^2 k_E}.
$$
再求一次导数，代入 $\overline{z^THz}=|z|^2\Delta V/3$ 和 $\overline{(g\cdot\omega)^2}=|g|^2/3$ 即得 (9a)。

### 5.3　积分和同密度扣除

先算 $|g|^2$ 项。将 $\overline{P_1^2}+2P_0 P_{2,g}$ 乘 $4\pi u\,du/k^2$，得到近处交换的二阶系数
$$
\frac{|g|^2}{12\pi^3 k^2}\int_0^\infty \zeta(u/L)
 \left[-u\cos(2u)+\sin(2u)+\frac{d}{du}\frac{\sin(2u)}{2u}\right]du .
$$
当 $L\to\infty$，三项分别趋于 $1/4,1/2,-1$。前两项对光滑截断反复分部即可，末项保留原点边界值。由 (9a) 的对角值，LDA 中相应的二阶系数为 $2kP_{2,g}(0)/\pi=-|g|^2/(24\pi^3 k^2)$。相减后，这一部分留下
$$
\boxed{\displaystyle \frac{|g|^2}{48\pi^3 k^2}.}
\tag{9b}
$$

再看 $\Delta V$ 项。乘以 $\pi^3/\Delta V$ 后的交换系数为
$$
-2\int_0^\infty\zeta(u/L)\,u f_0(u)
\left(\frac{u\sin u}{18}+\frac{\cos u}{12}\right)du .
$$
在 $u\ge1$ 上，把乘积展开。产生对数的只有
$$
-\frac2u\left(\frac{\sin^2u}{18}-\frac{\cos^2u}{12}\right).
$$
其常数 Fourier 分量为 $1/(36u)$。其余项是 $\sin(2u)$ 的倍数、频率 2 的振荡项除以 $u$，以及绝对可积项。乘光滑截断后各有有限极限。LDA 的对应系数由对角核给出 $-1/12$，不影响对数。

将短时交换积分按 $\zeta(d/\delta)$ 截断，减掉完整的平滑 LDA，记为 $D_S^{\rm near}$。同理定义 $D_{\rm fr}^{\rm near}$。上面计算给出统一表达式
$$
\begin{aligned}
h^2(D_S^{\rm near}-D_{\rm fr}^{\rm near})
&=\frac{|g|^2}{48\pi^3 k^2}
+\frac{\Delta V}{\pi^3}\left(\frac{\ln(k\delta/h)}{36}+c_\zeta\right)\\
&\quad +O_K(\delta)+o_{K,\delta}(1).
\end{aligned}
\tag{9c}
$$
$c_\zeta$ 为与势无关的有限常数。最后一项在固定 $\delta$ 后令 $h\downarrow0$，对局部光滑有界、$k$ 一致远离零的势族一致。$O_K(\delta)$ 的常数与小 $\delta$ 无关。冻结球全交换恰为其 LDA，故固定 $\delta$ 时 $D_{\rm fr}^{\rm near}$ 由冻结远处项控制，为 $O_{K,\delta}(h^{-2})$。短时平滑核自身的远处项同阶。于是
$$
X_S-L_S=\frac{\Delta V}{36\pi^3h^2}\ln(1/h)+O_K(h^{-2})
$$
在固定紧区成立。

## 6　交叉项与同密度 LDA 的严格抵消

目标是证明
$$
\int w(x)\left(2\operatorname{Re}\int\frac{\overline{S(y,x)}Q(y,x)}{|y-x|}dy-
\frac{2k(x)}{\pi h}Q(x,x)\right)dx=o(h^{-2}\log(1/h)).
\tag{10}
$$
远于任意固定小距离 $d_1$ 的部分，由第 4 节末的估计与 $\|Q\phi\|_{\rm HS}^2=O(h^{-2})$，至多为 $O_{d_1}(h^{-2})$。任选 $\delta>0$，由 (5) 可取充分小的固定 $d_1$，以便当 $h$ 足够小时
$$
\int_K dx\int_{s<r}\left(|Q|^2+|Q_1|^2\right)dy
\le C\delta^2 r h^{-2},\qquad h\le r\le d_1.
\tag{11}
$$
这利用了 Jacobi 距离与欧氏距离在紧区的一致等价，必要时扩大常数。

固定 $x$ 后，设
$$
v_x(y)=\sqrt{k(x)/k(y)}\,Q(y,x),\qquad
A_x(s)=\frac1{4\pi}\int_{S^2} J(s,\omega)^{1/2}v_x(y)\,d\omega .
$$
由 (8) 及 $B(0,\omega)=k(x)^{-2}$，在每个 $h\le r\le d_1$ 的倍增环域 $r/2<s<r$ 内，用 $U_0$ 替代 $U$，用 $k(x)^{-2} J^{1/2}\sqrt{k(x)/k(y)}$ 替代 $B$，在带权交叉项中合计产生至多 $C\delta h^{-2}$ 的误差。事实上，替换前后的归一化振幅差为 $O(r(1+r/h)^{-2})$。由 (11) 与 Cauchy–Schwarz，$\int_Kdx\int_{s<r}|Q|dy\le C\delta r^2/h$。乘以 $h^{-3}r^{-1}$ 及振幅差即得所述界。$s<h$ 段由 (3) 和一致 $O(h)$ 的振幅差得到 $O(h^{-2})$。因此，只需在交叉项中把球均值 $A_x(s)$ 替换为 $Q(x,x)\operatorname{sinc}(s/h)$。

这一步通过共形变换实现。由直接微分，
$$
H_h(k^{1/2}v)=\frac{k^{5/2}}2\left(-h^2\Delta_g-1+h^2 W\right)v,
\qquad W=-k^{-5/2}\Delta k^{1/2},
$$
故 $(\Delta_g+h^{-2})v_x=Wv_x-2\sqrt{k(x)}k(y)^{-5/2}h^{-1}Q_1$。写 $m=J^{1/2}$。在测地极坐标中，
$$
\Delta_g=\partial_s^2+(2/s+\partial_s\log J)\partial_s+s^{-2}\Delta_{\gamma_s},
$$
其中 $\gamma_s$ 为缩放到单位球的角向度规，体积元为 $Jd\omega$。把径向导数作用到 $m v_x$，再对角向部分用 $\int m\Delta_{\gamma_s}v_x d\omega=\int Jv_x\Delta_{\gamma_s}(m^{-1})d\omega$。因 $m=1+O_{C^2_\omega}(s^2)$、$m'=O(s)$，有
$$
(s A_x)''+h^{-2}(s A_x)=s\,D_x(s),\qquad
|D_x(s)|\le C\int_{S^2}(|Q|+h^{-1}|Q_1|)\,d\omega .
$$
初值为 $sA_x|_{s=0}=0$、$(sA_x)'(0)=Q(x,x)$。由 Duhamel 公式，
$$
A_x(s)-Q(x,x)\operatorname{sinc}(s/h)
=\frac{h}{s}\int_0^s \sin((s-t)/h)\,tD_x(t)dt.
$$
对 $h\le s\le d_1$，利用 (11) 得
$$
\int_K |A_x(s)-Q(x,x)\operatorname{sinc}(s/h)|dx
\le \frac{C}{s}s^{1/2}\left(\int_K dx\int_{d_g(x,y)<s}(|Q|^2+|Q_1|^2)dy\right)^{1/2}
\le C\delta/h.
$$
对 $s<h$ 用 (3) 得右边可以取 $C/h$。由于归一化自由振幅满足 $|U_0(s/h)|\le C(1+s/h)^{-2}$，球均值替换的积分误差为 $O(h^{-2})+O(\delta h^{-2}\log(1/h))$。

剩下的主项恰可积分。记 $f_0(u)=(\sin u-u\cos u)/u^3$，则
$$
\int_0^T u f_0(u)\operatorname{sinc}u\,du=\frac12(1-\operatorname{sinc}^2T).
$$
因此交叉项中 $Q(x,x)$ 的系数为
$$
\frac{4k(x)}{\pi h}\int_0^{d_1/h}u f_0(u)\operatorname{sinc}u\,du
=\frac{2k(x)}{\pi h}+O_{d_1}(h).
$$
乘 $Q(x,x)=O(h^{-2})$ 后最后余项是低阶的。先令 $h\downarrow0$，再令 $\delta\downarrow0$，得 (10)。

最后，从 $S(x,x)\asymp h^{-3}$ 及 (3) 可知
$$
L_P(x)-L_S(x)=\frac{2k(x)}{\pi h}Q(x,x)+O(h^{-2})
$$
一致成立。二阶余项为 $O(h^2 |Q(x,x)|^2)$，而 $S$ 的密度修正使一阶导数只变动 $O(h)$。结合 (7)、(10) 和第 5 节，得到 (1)。

## 7　中性 Thomas–Fermi 固定势的适用性和边界

先验证第 1 节的假设 1。[Fefferman 与 Seco](https://doi.org/10.4171/RMI/142) 给出了更强的作用量曲率估计。这里从 TF 方程直接验证所需的零测性质。

沿用 E 中的无量纲变量 $r=ax$、$t=\ln x$ 和函数 $\chi,p,v$。其中 $V(r)=-\chi(x)/r$，$p$ 从 0 严格增加到 3，$v$ 严格增加到 12。

取 $\delta=3-p$、$y=(12-v)/\delta$。有
$$
 \dot y=y^2-7y-6+\tfrac32\delta y,\qquad
 -\dot\delta/\delta=y-7+\delta .
$$
若 $y$ 达到 $(7+\sqrt{73})/2$，此后严格上升并在有限时发散。因此固定 $(\sqrt{73}-7)/2<\beta<1$，大 $t$ 时 $-\dot\delta/\delta\le\beta$，故 $\delta\ge c e^{-\beta t}$。

记 $U(t)=-2r^2V(r)=2ax\chi(x)$，$r=ax$。由 $\dot U/U=1-p$，$U$ 仅有一个非退化极大值 $U_*$。对 $0<u<U_*$，令 $W(u)$ 为 $U(t)=u$ 的两支逆函数的 $|dt/d\ln u|$ 之和。左支大于 1，右支大于 $1/2$，且 $W(0+)=3/2$。右支上 $u\asymp e^{-2t}$，故 $u$ 充分小时
$$
 W(u)\ge 1+(2-\delta)^{-1}\ge 3/2+c u^{\beta/2}.
$$
角动量 $0<l<\sqrt{U_*}$ 的轨道在两转向点间的扫角为
$$
 \Theta(l)=\int_{l^2}^{U_*}\frac{l W(u)}{u\sqrt{u-l^2}}\,du .
$$
它在此开区间内实解析。事实上，解析常微分方程给出 $U$ 的实解析性，在极大点写 $U=U_*-s^2$，两支合并后 $\sqrt{U_*-u}\,W(u)$ 在上端解析。再令 $u=l^2+(U_*-l^2)\sin^2\alpha$ 即可。把 $W$ 换成 $3/2$ 时积分为 $3\arccos(l/\sqrt{U_*})$。因此 $\Theta(0+)=3\pi/2$，因为远离零的固定区间贡献 $O(l)$，近零则用 $W(0+)$。另一方面，仅在 $[l^2,2l^2]$ 保留 $W-3/2$ 就得 $\Theta(l)\ge3\pi/2+c l^\beta-O(l)$。故 $\Theta$ 非常数，$\Theta(l)/\pi$ 为有理数的 $l$ 构成零测集。

上述轨道在有限时间内均避开核并留在紧区。径向、圆形及从转向点出发的初值是零测例外。回到起点且径向速度同号要求完整周期扫角为 $2\pi$ 的有理倍数，已予排除。

空间回返还可能反向穿过同一点。固定 $l$ 和一个允许径向区间，向外与向内两次经过 $r$ 的角度变化，除去固定数目的完整径向周期，等于
$$
2\int_{r}^{r_+(l)}\frac{l\,dq}{q^2\sqrt{-2V(q)-l^2/q^2}}
$$
或相应的内转向点积分。它对 $r$ 严格单调。对固定绕行次数及周期数，回到同一点时该角度必须等于某个固定值，因此仅有零测的起始半径。对整数取可数并，再对 $l$ 作 Fubini 积分即可。这个论证只要求几乎处处性质，无需回返率。

局部化时 $H_h$ 取通常的库仑 Friedrichs 实现。在避开原点的紧区，光滑紧能量乘子的局部演算可用替换势和带截断的 resolvent 恒等式。对两个在稍大光滑邻域内相同的算子，嵌套使用 $[H_h,\chi_j](H_h-z)^{-1}$，每层在局部椭圆估计下产生 $O(h|\operatorname{Im}z|^{-m})$，每次只在固定光滑带上交换。取任意阶近解析延拓积分即可。在短时局部传播和有限时好轨道传播中，选紧支的相空间截断包围该段轨道，标准局部参数解留在光滑区。代入原算子后的全空间 $L^2$ 残差可取任意高阶，由酉性及 Duhamel 公式控制。局部椭圆正则性允许恢复所需的有限阶核范数。这里没有传播穿越库仑点的坏方向。

深负谱的局部化由 E 的局部引理给出。将固定紧区移向原点时还需处理与半径有关的回返误差，见 B2。
