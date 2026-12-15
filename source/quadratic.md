# W　局部谱超额与两种二次余项

记 $R=\gamma-Q$，$n=\rho_\gamma$，$q=\rho_Q$。关于真实一体矩阵只用 (E)、(O2)、(Y1) 至 (Y2) 的上界，允许 $\gamma$ 取原始基态一体矩阵或同密度动能极小矩阵。写
$$
\begin{aligned}
\mathcal X_F(D)&=\int_D dx\int_{\mathbb R^3}\frac{\|F(x,y)\|_{\rm HS}^2}{|x-y|}\,dy,\\
\mathcal L(D)&=\int_D[n^{4/3}-q^{4/3}-\tfrac43 q^{1/3}(n-q)].
\end{aligned}
$$
这里 $\mathcal X$ 不含 $1/2$。本节和 L 将在同一组环上控制平方差、密度凸余项和 Fock 与 LDA 的一阶差。

## 1　从一个端点到两个端点

取 $D_b=\{b<|x|<2b\}$，以 $D'_b$ 表示固定倍数的稍大环。令 $B=Z^{1/3}b$，置
$$
k=\begin{cases}(Z/b)^{1/2},&B\le1,\\ b^{-2},&B>1,\end{cases}
\quad \lambda=(bk)^{-1},\quad t=k/b,\quad
H_b^0=b k^2=k/\lambda,\quad \Lambda_b=1+\ln(bk).
$$
只考虑 $C_0/Z\le b\lesssim Z^{-1/5}$，其中 $C_0$ 充分大。在 $D'_b$ 上 $\Phi\asymp k^2$，$|\partial^j\Phi|\lesssim_j k^2 b^{-j}$。

令 $\chi$ 恒等于 1，或取 $0\le\chi\le1$ 在 $D'_b$ 上为 1、紧支于又稍大的同尺度环。对正收缩 $G$ 写
$$
S_\chi(G)=(1-Q)\chi G\chi(1-Q)+Q\chi(1-G)\chi Q,
\quad \operatorname{Tr}|H|S_\chi(G)=\mathcal D_\chi(G).
$$
令 $S_b=S_\chi(\gamma)+S_\chi(Q)$，$F=\chi R$，$U=\chi R\chi$。有
$$
 U^2\le FF^*\le 2S_b,\qquad
 -E S_b E\le E U E\le E S_b E
 \quad(E=Q,1-Q).\tag{W0}
$$
确实，$(\chi G-Q\chi)(\chi G-Q\chi)^*=S_\chi(G)-\chi G(1-G)\chi$，对 $G=\gamma,Q$ 相减左因子即得平方界。同号压缩直接由两项正性得到。$F$ 在环上保留 $R$ 的整行，$U$ 则保留两个端点都在 $D'_b$ 内的配对。

每环选择使 $\epsilon_b=\operatorname{Tr}|H|S_b$ 较小的截断。全局取法给 (E)，外环还可用 (O2) 及 $\mathcal D_\chi(Q)=\tfrac12\int q|\nabla\chi|^2\lesssim b^{-5}$。于是
$$
\frac{\epsilon_b}{k}\le C Z
\begin{cases}
 Z^{-\sigma}\sqrt B,& B\le1,\\
 \min(Z^{-\sigma}B^2,B^{-1/2}),& B\ge1 .
\end{cases}\tag{W1}
$$
置 $P_e=\mathbf1_{|H|\le e}$，取 $M\ge1$，$a=t/M$。定义
$$
m_b=\lambda^2\operatorname{Tr}\mathbf1_{D'_b}P_a\mathbf1_{D'_b},
\qquad \eta_b=\frac{\epsilon_b}{k H_b^0},\qquad
z_b=m_b+(M+\Lambda_b)\eta_b .
$$
短时局部 Weyl 估计给
$$
q\asymp k^3,\qquad \rho_{P_e}\le C k(e+t)\quad(0<e\le k^2),\qquad
\rho_{\mathbf1_{H\le u}}\le C(k^3+u^{3/2})\quad(u\ge0).
\tag{W2}
$$
最后一式对正谱也可在半径 $(k^2+u)^{-1/2}$ 的球上用内点 $H^2$ 估计和 Sobolev 嵌入得到。负谱用 $q$ 的界。故 $m_b\le C$，固定 $B,M$ 时由 B1 式 (4) 的非负窗主控，$\limsup_{Z\to\infty}m_b\le C_B/M$。

## 2　内环窄窗的径向乘子

设 $b\ll r_*\ll Z^{-1/3}$，$Zb$ 充分大，取
$$
M=(r_*/b)^{3/2},\qquad a=t/M=\sqrt Z\,r_*^{-3/2},
\qquad P=\mathbf1_{|H|\le a}.
$$
取 $\alpha=1/4$。有
$$
\operatorname{Tr}\mathbf1_{D'_b}P\mathbf1_{D'_b}
\le C Zb(b/r_*)^\alpha,\qquad m_b\le C(b/r_*)^\alpha.
\tag{V}
$$
取 $r_*=bB^{-1/4}$ 即可用于 L 和 P 的内环求和。证明只需 $r\le 3r_*$ 的势的界和外截断环上的短时窗估计。

令 $g=(b^2+r^2)^{-\alpha/2}$，取非负 $G=g$ 于 $r\le r_*$，在 $r\ge 2r_*$ 光滑截为零。写
$$
w=xG,\qquad A=w\cdot\nabla+\tfrac12\operatorname{div}w.
$$
记 $\sum_u$ 为对 $\operatorname{Ran}P$ 的一组正交基求和。即使谱窗含连续谱，也有
$$
\sum_u 2\operatorname{Re}\langle Hu,Au\rangle
=\operatorname{Tr}[HP,PAP]=0,\qquad
\left|\sum_u\langle Hu,Gu\rangle\right|
\le a\int G\rho_P.
$$
确实，$HP$ 有界且 $A$ 反对称，$PAP$、$PGP$ 都是两个局部 Hilbert–Schmidt 因子之积。为证明有限性，固定参数后由 Hardy 不等式和椭圆估计，$P$ 与 $HP$ 从 $L^2$ 映入 $H^2$，故对点值的平方和有界。对任意紧支截断 $\psi$，下式取 $G=\psi^2$ 后又给出梯度的局部平方可和性。这里仅用 $\Phi$ 在紧集可积，并不需要该粗界对 $Z$ 一致。

由分部积分，
$$
\begin{aligned}
2\operatorname{Re}\langle Hu,Au\rangle
&=\int\nabla\bar u\cdot Dw\,\nabla u
-\tfrac14\int\Delta\operatorname{div}w\,|u|^2
+\int w\cdot\nabla\Phi\,|u|^2,\\
\int G|\nabla u|^2
&=2\int G\Phi |u|^2+2\operatorname{Re}\langle Hu,Gu\rangle
+\tfrac12\int\Delta G\,|u|^2.
\end{aligned}\tag{W3}
$$
核点可用弱导数，$w=O(r)$ 使势项仅有 $1/r$ 奇性。在 $r<r_*$ 上 $Dw\ge(1-\alpha)g I$，且
$$
2(1-\alpha)(\Phi-a)+r\Phi'
\ge(1-2\alpha)Z/r-CZ^{4/3}-2a\ge c_\alpha Z/r.
$$
这里用 $\Phi\ge Z/r-CZ^{4/3}$、$r\Phi'\ge -Z/r$ 及 $ar_*/Z=(Zr_*)^{-1/2}$。导数项 $|\Delta G|+|\Delta\operatorname{div}w|\le Cg/(r+b)^2$ 可吸收，因为 $Zb$ 足够大。将第一式求和，在梯度项中提出 $(1-\alpha)G$ 并使用第二式，得到
$$
\int_{r<r_*}(Z/r)g\,\rho_P
\le C r_*^{-\alpha}\sum_u\int_{r_*\le r\le 2r_*}
\big(|\nabla u|^2+(Z/r_*)|u|^2\big).
$$
在外截断环的稍大邻域，$a$ 正是短时谱窗宽度，故 (W2) 给出 $\int\rho_P\le C Zr_*$。第二个分部积分恒等式取外环截断的平方，给出右侧所需的梯度积分至多为 $CZ^2$。因此右侧至多为 $CZ^2 r_*^{-\alpha}$。在 $D'_b$ 上取权重下界 $cZb^{-1-\alpha}$ 得 (V)。

## 3　库仑权与谱分片

对下述核均在第一变量作用 $H$。先对局部 $H^2$ 的列推导，最后用内点椭圆估计和逼近即可。若核 $K$ 满足 $\|\mathbf1_{D'_b} K\|_{\rm HS}\le N$，$\|\mathbf1_{D'_b} H K\|_{\rm HS}\le e N$，则
$$
\mathcal X_K(D_b)\le C N^2
\begin{cases}
 \Lambda_b(1/b+e/k),& e\le k^2,\\
 \sqrt e,&e>k^2 .
\end{cases}\tag{W4}
$$
取截断 $\xi=1$ 于 $D_b$，紧支于 $D'_b$，导数按 $b$ 缩放。对 $u=\xi K(\cdot,y)$ 用 (W3)，取 $w=\nabla\varphi$，$\varphi=(|x-y|^2+d^2)^{1/2}$。因 $D^2\varphi\ge d^2/\varphi^3$、$-\Delta^2\varphi=15d^4/\varphi^7$，且平移 Hardy 界给 $\|Au\|\lesssim\|\nabla u\|$，
$$
d^{-1}\int_{B(y,d)}|\nabla u|^2+d^{-3}\int_{B(y,d)}|u|^2
\lesssim J=\|Hu\|\|\nabla u\|+(k^2/b)\|u\|^2 .
$$
另以二倍球截断乘 $\bar u$ 测试 $Hu$，用 $\Phi\gtrsim k^2$ 于支集上，得
$$
 k^2\int_{B(y,d)} |u|^2\lesssim \int_{B(y,2d)}(|\nabla u|^2+d^{-2}|u|^2)+\|Hu\|\|u\|\lesssim dJ+\|Hu\|\|u\|.
$$
在 $d<1/k$ 用 $d^3J$ 界，在 $1/k\le d\le b$ 用后一式，按倍增距离求和，远处用 $1/b$。由局部动能恒等式和交换子，
$$
\|\nabla(\xi K)\|_{\rm HS}\lesssim(k+\sqrt e)N,\qquad
\|H(\xi K)\|_{\rm HS}\lesssim(e+k/b)N .
$$
沿 $y$ 积分即得第一种上界，第二种直接用平移 Hardy 界。

对 $F=\chi R$ 在左端按 $|H|$ 分片。最低片 $P_aF$ 可取 $N^2=\lambda^{-2}m_b$，因 $FF^*\le1$。对 $(a,t]$ 取 $N^2=2\epsilon_b/a$。其余以 $t,k^2$ 为分点倍增，片 $I_j$ 的上端为 $e_j$，下端至少为 $e_j/2$。由 (W0) 可取
$$
N_j^2=4\epsilon_j/e_j,\qquad \epsilon_j=\operatorname{Tr}\mathbf1_{I_j}(|H|)|H|S_b .
$$
对 $\mathcal X^{1/2}$ 应用三角不等式。中间区有 $O(\Lambda_b)$ 片，高区 $\sum e_j^{-1/2}\lesssim1/k$，故由 Cauchy–Schwarz 得
$$
\mathcal X_R(D_b)=\mathcal X_F(D_b)\le C H_b^0 \Lambda_b z_b .\tag{W5}
$$
右侧也控制高谱尾的加权收敛，极限由无权 Hilbert–Schmidt 收敛确定。

## 4　密度的凸余项

令 $P=\mathbf1_{H\le k^2}$。对 $G=\gamma,Q$ 同时取
$$
p_G=\rho_{P\chi G\chi P},\qquad d_G=\rho_{(1-P)\chi G\chi(1-P)},\qquad d=d_\gamma+d_Q.
$$
有 $p_G\le Ck^3$，$\int d\le\epsilon_b/k^2$。低谱差 $p_\gamma-p_Q$ 是 $PUP$ 的对角自旋迹。按两端 $|H|$ 较大者分组，最低块 $P_aUP_a$ 的对角迹绝对值至多 $\rho_{P_a}$，故平方积分除以 $k^2$ 至多 $CH_b^0m_b$。其余每片 $E_j$ 与截至该片的投影 $E$ 配对，另一三角块取伴随并去掉重复的对角块。由 (W0)，
$$
|\operatorname{tr}_{\rm spin}(E_j U E)(x,x)|^2
 \le \rho_E(x)\rho_{E_j U^2 E_j}(x)\le 2\rho_E(x)\rho_{E_j S_b E_j}(x).
$$
对 $(a,t]$ 用 $\rho_E\lesssim kt$，其余至 $k^2$ 用 $\rho_E\lesssim ke_j$，最后全部深负谱 $H<-k^2$ 为一片，用 $\rho_P\lesssim k^3$。与上节同样先取范数再求和，
$$
 k^{-2}\int_{D_b}|p_\gamma-p_Q|^2\lesssim H_b^0 m_b+(M+\Lambda_b)\epsilon_b/k .
$$
在环上 $|n-q|\le |p_\gamma-p_Q|+C k^{3/2}\sqrt d+d$。若 $d\le C_1 k^3$，由 $q\asymp k^3$，凸余项至多 $C|n-q|^2/k^2$。余下区域由 $Cd^{4/3}$ 控制。为估计它，置 $D=(1-P)\chi(\gamma+Q)\chi(1-P)\le2$。把 $\sqrt D$ 按左端 $H\le u$ 和 $H>u$ 拆开。由 (W2)，取 $C_1$ 足够大、$c$ 足够小，在 $d>C_1k^3$ 及 $0<u<c d^{2/3}$ 时，低段核行的范数至多 $\sqrt d/2$。高段平方范数先对 $x,u$ 积分至多 $\operatorname{Tr}H_+D\le\epsilon_b$，故该区 $\int d^{5/3}\lesssim\epsilon_b$。综上
$$
\mathcal L(D_b)\le C H_b^0 z_b.\tag{W6}
$$
