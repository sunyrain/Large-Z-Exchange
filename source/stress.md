# P　由径向轨道恢复共同势

本节使用 W 的局部谱估计、B1 的短时核展开与 R 的轨道方程、填充不等式。设 $B=Z^{1/3}b$、$h=(bk)^{-1}$，$k$ 同 W。取
$$
 1/12<\eta<2/21,\qquad B\le Z^\eta,\qquad h\ll1.
$$
下界 $1/12$ 使最外环的势能单位为 $o(Z)$，上界 $2/21$ 保证局部密度有正下界。以 $b$ 为长度单位，$r=|x|/b$，令
$$
 H_b=-h^2\Delta/2+V,\qquad V=-\Phi(br)/k^2,\qquad
 \mathcal V=v_Z(br)/k^2 .
$$
以下一体矩阵均已作酉缩放，$I=[1/2,2]$，估计也适用于任意预先固定的稍大环。对径向矩阵 $G_l=\sum_i\theta_{li}|u_{li}\rangle\langle u_{li}|$，记
$$
\begin{aligned}
 \nu(G)&=h^3\sum_{li} d_l\theta_{li}|u_{li}|^2,\\
 t(G)&=h^3\sum_{li} d_l\theta_{li}|hu_{li}'|^2,\qquad
 s(G)=h^3\sum_{li} d_l\theta_{li}h^2 L_l |u_{li}|^2/r^2.
\end{aligned}
$$
这里 $d_l=2(2l+1)$，$L_l=l(l+1)$，三个对角量均按线性延拓。令 $m=\nu(\gamma)$、$q=\nu(Q)$。

**结论。** 取 $e_b^2\ge z_b$ 控制 W 的误差参数，计算 $m_b$ 时使用覆盖所有所需截断的稍大环。则
$$
 \|m-q\|_2+h\|(m-q)'\|_2\le Ch e_b,\qquad
 \|m-q\|_\infty\le C\sqrt h\, e_b .
 \tag{P1}
$$
设 $\omega=\sqrt{m/q}$。存在实常数 $c_b$ 和两个函数 $B_0,B_1$，使
$$
\begin{aligned}
 \mathcal V-V&=\frac{h^2}{2}\frac{\omega''}{\omega}+c_b+B_0+B_1,\\
 \omega&\asymp1,\qquad \|(\ln\omega)'\|_2\le C e_b,\\
 \|B_0\|_\infty&\le Ch(e_b+e_b^2),\qquad \|B_1\|_2\le Ch e_b.
\end{aligned}
\tag{P2}
$$
二阶导数项在 M 中由轨道的同一乘法变换精确消去。常数 $c_b$ 的控制见第三节。

若 $B\ll1$，取 $M=B^{-3/8}$，(V) 给 $m_b\lesssim B^{1/16}$，又 $\eta_b=\epsilon_b/(b k^3)\lesssim Z^{-\sigma}\sqrt B$，故 $e_b\lesssim B^{1/32}$。固定 TF 紧环上先取固定 $M$，最后令 $M\to\infty$，可取 $e_b=o(1)$。当 $B\ge1$，由 (W1) 取 $M=1$ 得
$$
 e_b^2\lesssim 1+\min(Z^{-\sigma}B^5,B^{5/2})(1+\ln Z)
 \lesssim B^{5/2}(1+\ln B).
$$
最后一步以 $B=Z^{\sigma/10}$ 分界。为兼容各界，可对各环取 $e_b^2=Z^{-1}+2\inf_{M\ge1}z_b$，证明时选取使 $z_b\le e_b^2$ 的 $M$。固定 TF 紧环的一致性也可用有限覆盖，因为稍大环的投影质量控制邻近半径较小环的投影质量，能窗放大固定倍数无碍。总有 $h(1+e_b)^2$ 充分小，外侧用 $Z^{-1/3} B^{7/2}(1+\ln B)=o(1)$。

## 一　谱分块与局部动能

本节中的空间截断均取径向函数。谱分块与这些截断都保持角动量分解。

记 $P_u=\mathbf1_{|H_b|\le u}$，$P=\mathbf1_{H_b\le1}$。由 (W2) 和局部椭圆估计，
$$
 \nu(G)+t(G)+s(G)\le
 \begin{cases} C(u+h),&G=P_u,\quad 0<u\le1,\\ C,&G=P.\end{cases}
\tag{P3}
$$
在有界谱带上，对投影各列在半径 $h$ 的小球上使用内点估计再求和。因 $H_b^j G H_b^j\le C_jG$，有界阶半经典导数平方密度均有同阶界。深负谱的导数平方密度由 E 的局部引理控制。又有
$$
 q=4\pi r^2(-2V)^{3/2}/(3\pi^2)+O(h),\qquad
 c\le q\le C,\quad \|q'\|_\infty+h\|q''\|_\infty\le C .
\tag{P4}
$$
这里在短时光滑阶跃核上用局部 Weyl 展开。尖锐阶跃与光滑阶跃之差在宽 $h$ 的逐个谱窗上快降，用 (P3) 同样的导数界估计，每次普通微分至多损失 $h^{-1}$。

采用 (W0) 的 $U=\chi(\gamma-Q)\chi$、$S_b$，其中 $\chi=1$ 于所需环。局部核不变，$U^2\le 2S_b$，且 $h^3\operatorname{Tr}|H_b|S_b=h^2\eta_b$。有
$$
 \|\nu(PUP)\|_2+h\|\nu(PUP)'\|_2+
 \|t(PUP)\|_2+\|s(PUP)\|_2\le Ch e_b .
\tag{P5}
$$
按 (W6) 对 $PUP$ 作相同的三角分块。每个对角量只需在核的两端各取至多一次半经典导数。对 $EUF$，逐行 Cauchy–Schwarz 将对角量平方控制在 $F$ 端的相应平方密度乘 $2ES_b E$ 端的平方密度，利用了 $EUFUE\le2ES_b E$。在径向表示中这也直接适用于 $h\sqrt{L_l}/r$ 的乘子。

对任一谱带 $E\subset\{|H_b|\ge u\}$，写 $z_E=h^3\operatorname{Tr}|H_b|ES_bE$。有
$$
 \int_I[\nu(ES_bE)+t(ES_bE)+s(ES_bE)]\le C(1+u^{-1})z_E .
\tag{P6}
$$
事实上对光滑局部截断 $\xi$，内点椭圆估计给 $\|\xi f\|_{H^2_h}\le C\|(1+|H_b|)f\|_2$，所用范数以 $h\nabla$ 为微分单位。与 $L^2$ 界插值得 $\|\xi f\|_{H^1_h}\le C\|(1+|H_b|)^{1/2}f\|_2$，也可对 $(1-h^2\Delta)^z\xi(1+|H_b|)^{-z}$ 用三线定理。对 $E\sqrt{S_b}$ 逐列求和即得 (P6)。径向导数与三维径向梯度在固定环上只差一个有界零阶项。

最低块 $P_a U P_a$，$a=h/M$，因 $\|U\|\le1$，一侧用 (P3) 的 $Ch$，另一侧局部积分至多 $Ch m_b$，导数也有此界。后者由局部动能恒等式对 $P_a$ 各列求和及 $H_bP_a H_b\le a^2P_a$ 得到。其余各块用 (P3)、(P6)，在 $a<|H_b|\le h$ 的平方上界为 $CMz_E$，在 $h$ 至 $1$ 的每个倍增带及全部 $H_b<-1$ 的一带均为 $Cz_E$。由 $\sum z_E\le h^2\eta_b$ 对各带求和即得 (P5)。

对 $G=\gamma,Q$ 令 $D_G=(1-P)\chi G\chi(1-P)$。二者之和为 $(1-P)S_b(1-P)$，由 (P6) 其局部质量、动能均至多 $Ch^2 e_b^2$。用 $h^2|(\sqrt{\nu(D_G)})'|^2\le t(D_G)$ 及一维 Sobolev 插值，
$$
 \|\nu(D_G)\|_\infty\le Ch e_b^2,\qquad
 \|\nu(D_G)\|_2+h\|\nu(D_G)'\|_2\le Ch^{3/2}e_b^2 .
$$
交叉块分别取 $P\chi\sqrt G$ 和 $(1-P)\chi\sqrt G$ 的核行。低端的平方密度由 (P3) 一致控制，高端的平方积分至多 $Ch^2e_b^2$。故各交叉项在 $L^2$ 中至多 $Ch e_b$。与 (P5) 合并并用一维插值，得 (P1) 及
$$
\begin{aligned}
 t(\gamma)-t(Q)&=T_1+T_2,\qquad s(\gamma)-s(Q)=S_1+S_2,\\
 \|T_1\|_2+\|S_1\|_2&\le Ch e_b,\qquad
 \|T_2\|_1+\|S_2\|_1\le Ch^2e_b^2 .
\end{aligned}
\tag{P7}
$$

## 二　用归一化径向轨道恢复势

由 (P1)、(P4) 及 $h(1+e_b)^2$ 足够小，
$$
c\le m,q\le C,\quad \|m'\|_2\le C(1+e_b),\qquad
h^2\int |m'|^2\le Ch .
$$
令 $F$ 的各分量为 $h^{3/2}\sqrt{d_l\theta_{li}}\,u_{li}$。写
$$
 w=F/\sqrt m,\quad
 D=\operatorname{diag}\left(h^2 L_l/r^2+2C_{li}^{(b)}\right),\quad
 p=\langle w,Dw\rangle,\quad \beta=h^2|w'|^2,
$$
其中 $C_{li}^{(b)}$ 是 R 式 (6) 的非负乘子除以 $k^2$。则 $|w|=1$、$D\ge0$。将轨道方程按 $w$ 及其正交补分解，得到
$$
2\mathcal V=h^2 R_m-p-\beta,\quad R_m=\frac{(\sqrt m)''}{\sqrt m},\qquad
h^2(mw')'+m\beta w=m(D-p)w .
\tag{P8a}
$$

**局部有界性。** 先控制长度为 $h$ 的区间平均。固定环内任意长度为 $h$ 的区间 $J$。因 $m\beta=t(\gamma)-h^2(m')^2/(4m)\le t(\gamma)$，由 (P3)、(P7) 有
$$
\int_J\beta\le C(h+h^{3/2}e_b+h^2e_b^2)\le Ch .
$$
另取 $\psi=1$ 于 $J$、支撑长至多 $3h$、$|\psi'|\le C/h$ 的平滑截断。在 $l\le K/h$ 的每个通道以 $\psi\sqrt m$ 应用 R 式 (7)，按 $d_l$ 加权平均。用
$$
\int\bigl(|(\psi\sqrt m)'|^2+\psi^2m R_m\bigr)=\int m|\psi'|^2,
\qquad |\langle u_{li},\psi\sqrt m\rangle|^2\le 3h\int\psi^2 m |u_{li}|^2 .
$$
由于 $\sum_{l\le K/h}d_l\gtrsim K^2/h^2$，且非零乘子只对应满占列，得到
$$
\int \psi^2m(p+\beta)
\le C(1+K^2)h+\frac C{K^2}\int \psi^2 m^2 p .
$$
选取固定大 $K$ 吸收末项，即得 $\int_J p\le Ch$。

用 $x=(r-r_0)/h$ 放大任一环内点附近，以下点号表示 $x$ 导数，积分用 $dx$。此时 $\int_{-2}^2 (p+\beta)\le C$，$\beta=|\dot w|^2$，且 $|\dot D|\le C h D$ 为对角矩阵不等式。取固定 $\xi\in C_c^\infty(-2,2)$，在 $[-1,1]$ 为 1，记 $v=(D-p)w$、$U^2=\int \xi^2 m|v|^2$。对 (P8a) 的向量方程以 $\xi^2v$ 测试，得
$$
 U^2+\int \xi^2m\langle\dot w,D\dot w\rangle
 =\int\xi^2 m p\beta-2\int\xi\dot\xi m\langle\dot w,v\rangle
 -\int\xi^2m\langle\dot w,\dot D w\rangle .
$$
末项绝对值至多为左侧第二项的一半加 $Ch^2\int\xi^2mp$。故 $U^2\le C(1+U+\sup \xi^2 p)$。另一方面
$$
 \dot p=2\langle \dot w,v\rangle+\langle w,\dot D w\rangle,
 \qquad (m^2\beta)^{\cdot}=2m^2\langle\dot w,v\rangle .
$$
对 $\xi^2 p$ 与 $\xi^2m^2\beta$ 的导数取 $L^1$ 范数可得二者上确界均至多 $C(1+U)$，从而 $U\le C$，$p+\beta\le C$ 于中心。所有常数与环内点及占据列数无关。

**势差的原函数。** 回到 $r$ 坐标，记
$$
 t_*(\gamma)=m\beta=t(\gamma)-\frac{h^2(m')^2}{4m},\qquad
 U_m=\mathcal V-\tfrac12 h^2 R_m .
$$
由 $U_m=-(p+\beta)/2$ 及上面两条导数恒等式，
$$
 mU_m'=-t_*(\gamma)'+s(\gamma)/r .
\tag{P8b}
$$
对比较投影 $Q$ 同理，令 $U_q=V-h^2R_q/2$。写 $d=m-q$、$T_*=t_*(\gamma)-t_*(Q)$、$S_*=s(\gamma)-s(Q)$。由刚证的有界性和 (P3)，$\|T_*\|_\infty\le C$。在
$$
 \frac{(m')^2}m-\frac{(q')^2}q
 =\frac{(d')^2}m+\frac{2d'q'}m-\frac{(q')^2d}{mq}
$$
中，第一项乘 $h^2$ 后的 $L^1$ 范数不超过 $Ch^2e_b^2$，其余项乘 $h^2$ 后的 $L^2$ 范数不超过 $Ch^2e_b$。由 (P7)，$T_*$ 是 $L^2$ 范数至多为 $Che_b$ 与 $L^1$ 范数至多为 $Ch^2e_b^2$ 的两项之和。两边乘 $T_*$ 积分，即得 $\|T_*\|_2\le Che_b$。

由 $\sqrt m=\omega\sqrt q$ 有
$$
 R_m-R_q=\frac{\omega''}{\omega}+\frac{q'}q\frac{\omega'}{\omega},
 \qquad g=2\frac{\omega'}{\omega}=\frac{d'}m-\frac{dq'}{mq},\qquad (d/m)'=(q/m)g .
$$
将两式 (P8b) 相减，得到 $m(U_m-U_q)'=-T_*'+S_*/r-dU_q'$。除以 $m$ 后将 $T_*'$ 和 $dR_q'$ 各分部一次，再代入上式，得到 (P2) 的分解，其中
$$
\begin{aligned}
 B_0&=\int_{r_0}^r\left[-\frac{T_* m'}{m^2}
 +\frac{S_*/r-dV'}m-\frac{h^2}2(d/m)'R_q\right]ds,\\
 B_1&=-T_*/m+\frac{h^2 d R_q}{2m}+\frac{h^2 q'g}{4q}.
\end{aligned}
$$
由 (P1)、(P4)，$\|g\|_2\le C e_b$。再用 $h\|R_q\|_\infty\le C$、$\|m'\|_2\le C(1+e_b)$ 和 (P7)，即得 (P2) 的全部估计。

## 三　用最外环确定常数

由 (P8a) 和 $p+\beta\le C$，在每一环以固定单位积分的光滑检验函数测 $\mathcal V$，所得绝对值至多为常数。这里 $R_m=(m'/m)'/2+(m'/m)^2/4$，分部一次即可。对 (P2) 也只需分部一次，因为 $\omega''/\omega=g'/2+g^2/4$。因 $V$ 有界，得 $|c_b|\le C$。特别地，对环内紧支的 $f$，以 $\|f\|_\infty\le Ch^{-1/2}\|f\|_{H^1_h}$ 估计 (P2) 的非常数项，有
$$
 |\langle \mathcal V,|f|^2\rangle|
 \le C\|f\|^2+C[\sqrt h\,e_b+h(1+e_b)^2]\|f\|_{H^1_h}^2 .
\tag{P9}
$$
末项系数在所有所用环上可任意小。这就足以在外侧使用局部能量估计。

对内环和固定 TF 紧环，还须将共同势的常数误差控制到 $o(h)$。记
$$
 F_b=k_b^2 c_b,\qquad \zeta_b=e_b+e_b^2,\qquad
 T_b=h_b k_b^2=\begin{cases}ZB^{-3/2},& B\le1,\\ ZB^{-3},& B\ge1.\end{cases}
$$
在相邻环 $b,2b$ 交集上，以按物理半径缩放的同一个单位积分检验函数比较两式 (P2)，得到
$|F_b-F_{2b}|\le C T_b(\zeta_b+\zeta_{2b})$。若 $b_*=2^J b$ 为仍满足 $B_*\le Z^\eta$ 的最外环，则
$$
 \frac{|c_b|}{h_b}\le C\left(\frac{k_{b_*}^2}{T_b}
 +\sum_{j=0}^J\frac{T_{2^jb}}{T_b}\zeta_{2^j b}\right).
$$
首项对固定 TF 紧环趋零，因为 $k_{b_*}^2/Z\asymp Z^{1/3-4\eta}=o(1)$。和式在外侧有几何权 $2^{-3j}$，而 $\zeta_{2^j b}\lesssim (2^j B)^{5/2}(1+\ln(2^j B))$。先固定前若干项，再控制一致可和的尾部，得 $|c_b|/h_b=o(1)$。内环用 $T_{2^j b}/T_b=2^{-3j/2}$ 直到固定尺度，结合 $\zeta_b\lesssim B^{1/32}$，得 $|c_b|/h_b\lesssim B^{1/32}$。因此后两种情形下，(P2) 中 $c_b$ 可直接并入 $B_0$，误差参数可分别取 $o(1)$ 和 $C B^{1/32}$。
