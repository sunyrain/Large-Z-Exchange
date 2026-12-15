# E　中性原子的全局谱超额

取 Hartree 原子单位，令 $E_Z$ 为 $N=Z$ 的真实基态能，$G$ 为任一基态或基态系综的一体矩阵，$n=\rho_G$ 为计入两自旋的密度。记 $\tau$ 为中性 Thomas–Fermi 密度，
$$
\Phi=Z/|x|-\tau*|\cdot|^{-1},\quad H=-\Delta/2-\Phi,\quad
Q=\mathbf1_{H<0},\quad q=\rho_Q.
$$
$Q$ 也计入两自旋。取 $\tau=(2\Phi)^{3/2}/(3\pi^2)$，$\int\tau=Z$。$U,X$ 沿用开头的约定。对正收缩 $P$ 置
$$
S_P=Q(1-P)Q+(1-Q)P(1-Q)=(P-Q)^2+P(1-P),
\qquad
\epsilon(P)=\operatorname{Tr}H(P-Q)=\operatorname{Tr}|H|S_P.
$$
最后一个恒等式来自 $Q$ 与 $H$ 的共同谱分解。若 $\gamma$ 是密度 $n$ 的任意一体动能极小矩阵，则
$$
0\le\epsilon(\gamma)\le\epsilon(G),\qquad
\boxed{\epsilon(G)+U[n-\tau]\le 2U[q-\tau]+C Z^{29/18}
\le C Z^{5/3-\sigma},\quad \sigma>0.}\tag{E}
$$
以下估计的常数与所选基态系综无关。

## 中性 TF 势的尺度与远尾

用[中性 TF 方程的正径向解](https://doi.org/10.1016/0001-8708(77)90108-6)。若 $r_{\rm ph}$ 表示物理半径，$r=Z^{1/3}r_{\rm ph}$，则 $-\Phi(r_{\rm ph})=Z^{4/3}V(r)$。写 $V(r)=-\chi(r/a)/r$，其中 $a=\tfrac12(3\pi/4)^{2/3}$，$\chi(0)=1$、$\chi(\infty)=0$，$\chi''(x)=\chi(x)^{3/2}/\sqrt{x}$。令 $x=e^t$，
$$
 p=-x\chi'(x)/\chi(x),\qquad v=x^{3/2}\sqrt{\chi(x)} .
$$
则 $\dot p=p+p^2-v$、$\dot v=(3-p)v/2$。因 $\chi$ 正、递减且严格凸，$p>0$，且 $p(-\infty)=0$。若 $p$ 首次达到 3，则 $\dot p>0$，因为等号意味着达到平衡点 $(3,12)$。此后 $v$ 不增且 $\dot p$ 递增，$p$ 终将满足 $\dot p\ge p^2/2$ 而在有限时间发散，矛盾。故 $p<3$。若某时刻 $\dot p\le0$，则只要 $\dot p\le0$ 就有 $\ddot p=(1+2p)\dot p-\dot v<0$，与 $p>0$ 矛盾。因此 $\dot p>0$，$v<p+p^2<12$。两者递增且有界，极限必为 $(3,12)$，特别地 $\chi(x)\sim144x^{-3}$。

于是 $\Phi\asymp\min(Z/r_{\rm ph},r_{\rm ph}^{-4})$，且 $4\pi r_{\rm ph}^2\tau/\Phi=v\to12$ 于 $r\to\infty$。两条自治方程也给出 $p,v$ 的各阶 $t$ 导数有界，所以每作一次径向求导，势的上界只需多乘 $C/r_{\rm ph}$。在原点由 $\chi''=O(x^{-1/2})$ 有 $\chi(x)=1+O(x)$。下文回到物理半径，除非另作说明。

## 一个与负谱总秩无关的局部引理

设 $A=-\Delta/2+V$ 的负谱由本征态组成。若 $B(x,2/k)$ 上 $V\ge-Ck^2$，则负谱投影的密度在 $x$ 处至多为 $C'k^3$。证明时先取任意有限组正交负能本征态，记其投影为 $P$、密度为 $p$。以 $x$ 为中心，记半径 $(2-2^{-j})/k$ 的球内质量为 $N_j$。取 $f=1$ 于该球、支于下一球，$|\nabla f|\le C2^jk$。由动能 Lieb–Thirring 界、Hölder 和本征方程，
$$
 c k^2 N_j^{5/3}\le\operatorname{Tr}(-\Delta/2)fPf
 \le\int (Ck^2 f^2+|\nabla f|^2/2)p\le C4^j k^2N_{j+1}.
$$
迭代 $N_j\le(C4^jN_{j+1})^{3/5}$。因 $N_j\le\operatorname{rank}P$ 且 $\sum j(3/5)^j<\infty$，得到与所取轨道数无关的 $N_0\le C$。又有 $\Delta p\ge-Ck^2p$。在额外坐标 $y$ 上，$e^{\sqrt Cky}p$ 次调和。四维球均值给 $p(x)\le Ck^3 N_0$。最后取单调极限。

**深负谱。** 对 $A_h=-h^2\Delta/2+V$，设稍大固定环上 $V$ 及各阶导数一致有界。取固定 $K>2\sup|V|+1$。内环上 $A_h<-K$ 的投影及其任意固定阶局部核导数均为 $O_N(h^N)$。事实上，先对 $A_h/h^2$ 用前段结论，得到负谱局部质量 $O(h^{-3})$。对本征值 $-E$，$E\ge K$，有
$$
 \tfrac{h^2}{2}\|\nabla(fu)\|^2+\int (V+E)|fu|^2
 =\tfrac{h^2}{2}\int|\nabla f|^2|u|^2 .
$$
用 $m$ 层嵌套截断，$E\in[D,2D]$ 的轨道在内环上的总质量至多为 $C_m h^{-3}(h^2/D)^m$。在半径 $h/\sqrt D$ 的小球上作内点估计，每个 $j$ 阶导数的点值平方至多再乘 $C_j(\sqrt D/h)^{3+2j}$。先选 $m$，再按 $D$ 倍增求和，用 Cauchy–Schwarz 得核估计。此证明也控制一端局部化的 Hilbert–Schmidt 范数，对无限秩的纯库仑投影仍然成立。

**核尺度。** 对 $H\le Z^2$ 的谱带按 $Z^{-1}$ 缩放长度、按 $Z^2$ 缩放能量。因 $H\ge-Z^2/2$，缩放算子在此谱带上范数至多为 1。势的绝对值至多为 $1/|x|$，由 Hardy 不等式与插值，归一化谱带向量的 $H^2$ 范数有统一上界。Sobolev 嵌入给物理谱密度上界 $CZ^3$。对 $u\ge Z^2$ 同理按 $u^{-1/2}$ 缩放得 $Cu^{3/2}$。短时局部 Weyl 界见 B1 第 2、4 节，其证明只用上述局部化，不依赖下文的能量比较。

## 1　比较上界

用 [Bach 1993，第 297 页式 (11) 及式 (12) 后的负谱秩估计](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3) 汇集的两个已知结论
$$
U[q-\tau]\le C Z^{5/3-\delta_0},\quad \delta_0>0,\qquad
\operatorname{Tr}Q\le Z+C Z^{2/3}.
$$
由坐标伸缩换到本文动能单位只改变常数。试探矩阵 $P$ 的 Hartree–Fock 能写成
$$
\operatorname{Tr}HP-U[\tau]+U[\rho_P-\tau]-X[P].
$$
若 $\operatorname{Tr}Q\le Z$，直接用 $Q$，不足的电子置于无穷远。若秩过大，取 $a=c Z^{-2/9}$，$c>0$ 固定充分小。Sommerfeld 尾及局部 Weyl 界给出 $a<r<2a$ 中的 $Q$ 质量为正的常数乘 $a^{-3}(1+o(1))$，超过秩差。取支于 $a/2<r<3a$ 的光滑径向角函数，在中间环上等于 $\pi/2$，将它从零等比例放大，记其余弦、正弦为 $\chi,\eta$。由连续性可使 $Q'=\chi Q\chi$ 的迹恰为 $Z$，且 $|\nabla\chi|+|\nabla\eta|\le C/a$。有限秩正收缩的整数迹允许逐对调整分数占据直至取整。固定每对占据数之和后，能量对转移量为凹函数，因为两轨道直接积分减交换积分非负，故总可选能量不增的端点。

由 IMS 和支于该环的函数满足 $H\ge-Ca^{-4}$，
$$
\operatorname{Tr}H(Q'-Q)
=-\operatorname{Tr}(H\eta Q\eta)+\tfrac12\int q(|\nabla\chi|^2+|\nabla\eta|^2)
\le Ca^{-7}.
$$
去掉的径向密度 $b=\eta^2q$ 质量至多 $Ca^{-3}$，由 Newton 定理 $U[b]\le Ca^{-7}$，故 $U[\rho_{Q'}-\tau]\le2U[q-\tau]+Ca^{-7}$。用 $1-\chi(x)^2\chi(y)^2\le\eta(x)^2+\eta(y)^2$、Cauchy–Schwarz 和对第二端点的平移 Hardy 不等式，
$$
0\le X[Q]-X[Q']\le C\big(\textstyle\int b\big)^{1/2}
 (\operatorname{Tr}(-\Delta)Q)^{1/2}\le CZ^{3/2}.
$$
此处用 $Q^2=Q$。由 $\operatorname{Tr}HQ\le0$、Lieb–Thirring 及 $\int\Phi^{5/2}\le CZ^{7/3}$ 得 $\operatorname{Tr}(-\Delta)Q\le CZ^{7/3}$。因 $a^{-7}=O(Z^{14/9})$，两种情形合并为
$$
 E_Z\le\operatorname{Tr}HQ-U[\tau]-X[Q]+2U[q-\tau]+CZ^{14/9}.\tag{E1}
$$

## 2　从谱超额到偏离投影的迹

由库仑维里定理及原子能量的粗下界 $E_Z\ge-CZ^{7/3}$，
$\operatorname{Tr}(-\Delta)G\le CZ^{7/3}$。粗下界也可直接丢掉电子排斥并填充氢原子轨道。Lieb–Thirring 与插值给
$\int n^{5/3}\le CZ^{7/3}$、$\int n^{4/3}\le CZ^{5/3}$。Lieb–Oxford 下界于是给出
$$
E_Z\ge\operatorname{Tr}HQ-U[\tau]+\epsilon(G)+U[n-\tau]-CZ^{5/3}.
$$
比较 (E1) 得 $\epsilon(G)\le CZ^{5/3}$。

以下取 $S=S_G$、$t=Z$。由谱分解，
$$
\operatorname{Tr}S=Z-\operatorname{Tr}Q+2\operatorname{Tr}Q(1-G)
\le Z-\operatorname{Tr}Q+2\epsilon(G)/t+2\operatorname{Tr}\mathbf1_{[-t,0)}(H).
$$
为估计右端，两种秩情形都取 $a=c Z^{-2/9}$，写 $h=Z^{-1/3}$，$r=|x|$，并在 $Z^{-1}\le r\le a$ 上取
$$
k=(Z/r)^{1/2}\quad (r\le h),\qquad k=r^{-2}\quad(r>h).
$$
标准短时局部 Weyl 对角界给
$$
|q-\tau|\le C k^2/r,\qquad
\rho_{\mathbf1_{[-t,0)}(H)}\le C(kt+k^2/r).
$$
第二式在 $t\gtrsim k^2$ 时由 $q\le C k^3$ 即得。更窄窗口由相空间体积及两个端点的 Weyl 余项得到。在 $r<Z^{-1}$，核尺度对角界 $q\le CZ^3$ 及 $\tau\le C(Z/r)^{3/2}$ 给出有界质量。因
$$
\int_{Z^{-1}<r<a} k^2/r\,dx\le C(Zh+h^{-2})\le CZ^{2/3},\qquad
\int_{r>a}\tau\le Ca^{-3}\le CZ^{2/3},
$$
有 $\int_{r<a}q=Z+O(Z^{2/3})$。结合上引秩上界，$|Z-\operatorname{Tr}Q|+\int_{r>a}q\le CZ^{2/3}$。窗口剩余一项为
$$
t\int_{Z^{-1}<r<a} k\,dx\le CZ\left(Z^{1/2}h^{5/2}+a\right)\le CZ^{7/9}.
$$
因此
$$
\operatorname{Tr}S\le CZ^{7/9}.\tag{E2}
$$

## 3　交换与关联误差

令 $R=G-Q$。由 $R^2\le S$、两矩阵的动能界和 $0\le G\le1$，
$$
\operatorname{Tr}R^2\le CZ^{7/9},\qquad
\|\nabla R\|_{\rm HS}^2\le C\operatorname{Tr}(-\Delta)(G+Q)\le CZ^{7/3}.
$$
平移 Hardy 和 Cauchy–Schwarz 给出
$$
X[R]\le C\|R\|_{\rm HS}\|\nabla R\|_{\rm HS}\le CZ^{14/9}.
$$
同理 $X[Q]\le CZ^{5/3}$，故
$$
|X[G]-X[Q]|\le 2\sqrt{X[Q]X[R]}+X[R]\le CZ^{29/18}.\tag{E3}
$$

对真实态只需 [Bach、Knörr 与 Menge，定理 4.1](https://arxiv.org/pdf/1203.3086) 在可表示情形下的估计。下面直接证明。记 $d=\rho_{G(1-G)}$，$D=\|d\|_1\le\operatorname{Tr}S$，$\mathcal M$ 为中心 Hardy–Littlewood 极大算子。

**球内数目涨落。** 对球 $B$，置 $F=\mathbf1_B$、$m=\int_B n$、$b=\int_B d$。记 $N_B=\mathrm d\Gamma(F)$，其中 $\mathrm d\Gamma(T)=\sum_{i=1}^Z T_i$。写 $V=\operatorname{Var}N_B$、$V_0=\operatorname{Tr}GF(1-G)F$。由 $F^2=F$，球内有序对数相对直接项减交换项的亏损为
$$
 m^2-\operatorname{Tr}GFGF-\langle N_B(N_B-1)\rangle=V_0-V.
$$
取 $\Pi=\mathbf1_{G>1/2}$、$J=1-\Pi$、$A=\mathrm d\Gamma(JF\Pi)$。由一体算子的对易关系，在 $G$ 的本征基中有
$$
 \omega=\langle[N_B,A]\rangle=\langle[A^*,A]\rangle
 =\sum_{i\in\Pi,\,j\in J}(g_i-g_j)|F_{ij}|^2\ge0,
$$
其中 $g_i$ 为占据数。展开 $V_0=\sum g_i(1-g_j)|F_{ij}|^2$，同在 $\Pi$ 或同在 $J$ 的两项之和至多为 $\operatorname{Tr}F[\Pi(1-G)+JG]\le2b$。跨块两项扣除 $\omega$ 后的系数为 $2g_j(1-g_i)\le2g_j$，其和至多 $4b$。故 $0\le V_0-\omega\le6b$，且 $\omega\le V_0\le m$。

用 $\Psi$ 表示真实态，混态可在辅助空间纯化。取 $\operatorname{Ran}F$ 的正交归一基 $(e_k)$，则
$$
 A^*=\sum_k a^*(\Pi e_k)a(J e_k).
$$
应用费米产生算子的范数界与 Cauchy–Schwarz，
$$
 \delta^2:=\|A^*\Psi\|^2
 \le\sum_k\|\Pi e_k\|^2\sum_l\|a(J e_l)\Psi\|^2
 =(\operatorname{Tr}F\Pi)(\operatorname{Tr}FJG)\le4mb .
$$
这里 $\Pi\le2G$，$JG\le2G(1-G)$，同一估计保证级数在 $\Psi$ 上收敛。因 $\|A\Psi\|^2=\omega+\delta^2$，将第一个对易子中的 $N_B$ 换成 $N_B-m$ 得
$$
 \omega\le\sqrt V(\sqrt{\omega+\delta^2}+\delta),
 \qquad V\ge(\sqrt{\omega+\delta^2}-\delta)^2
 \ge\omega-2\delta\sqrt\omega .
$$
因此 $V_0-V\le6b+4m\sqrt b$。又由 $V\ge0$ 和 $N_B(N_B-1)\ge0$，亏损分别至多为 $m$ 和 $m^2$。用 $\min(b,m^2)\le m\sqrt b$，得到
$$
 V_0-V\le C\left(\int_B n\right)\min\left(1,\sqrt{\int_B d}\right).
$$
把库仑核写成两点同属半径 $s$ 球的指标函数对球心和尺度的积分，尺度权为常数乘 $s^{-5}ds$。若 $x\in B$ 则 $\int_Bd\le Cs^3\mathcal Md(x)$，球心积分体积为 $O(s^3)$。用
$\int_0^\infty s^{-2}\min(1,s^{3/2}u^{1/2})\,ds=Cu^{1/3}$，得到电子排斥能下界
$$
\langle W\rangle\ge U[n]-X[G]-C\int n(\mathcal Md)^{1/3}.
$$
由极大算子弱型 $(1,1)$、Hölder 和上面的 $L^{5/3}$ 界，
$$
 \int_{\mathcal Md>s}n\le\min\{Z,CZ^{7/5}(D/s)^{2/5}\}.
$$
按层积分，在 $s=ZD$ 处分开两段，得
$$
 \int n(\mathcal Md)^{1/3}\le CZ^{4/3}D^{1/3}\le CZ^{43/27}.
$$
若 $D=0$ 此项直接消失。由于 $43/27<29/18$，结合 (E3) 得
$$
 E_Z\ge\operatorname{Tr}HQ-U[\tau]-X[Q]+\epsilon(G)+U[n-\tau]-CZ^{29/18}.
$$
与 (E1) 比较即证 (E)，可取 $\sigma=\min(\delta_0,1/18)$。同密度动能极小矩阵的势能迹不变，故其谱超额不增。整个论证对 $E_Z$ 始终固定 $N=Z$，没有使用不同粒子数扇区的能量比较。

## 4　球内电子数及动能

取 $Z^{-1}\le b\le c Z^{-1/3}$，记 $M_b=(Zb)^{3/2}$、$E_b=(Z/b)M_b$。以下推导同样适用于原始基态一体矩阵，只用 $\epsilon\le CZ^{5/3}$。

**局部能量。** 对平滑实截断 $\chi^2+\chi_o^2=1$，将动能分区。外块满足
$$
\operatorname{Tr} H\chi_o\gamma\chi_o\ge
\operatorname{Tr}(HQ\chi_o^2),
$$
因为 $H\ge HQ$、$HQ\le0$，且 $\chi_o\gamma\chi_o\le\chi_o^2$。内块同理。故
$$
0\le \mathcal D_\chi(\gamma):=\operatorname{Tr}H\chi\gamma\chi-\operatorname{Tr}(HQ\chi^2)
\le\epsilon+\tfrac12\int n(|\nabla\chi|^2+|\nabla\chi_o|^2).
\tag{E4}
$$
此式对 $Q$ 也成立，此时将 $\epsilon$ 置零、$n$ 换成 $q$。

先用球截断，在 $|x|\le b$ 为 1，在 $|x|\ge 2b$ 为 0，两个截断的梯度均为 $O(b^{-1})$。写 $N_b=\int_{|x|<b}n$。对 $-\Delta/4-(\Phi+Z/b)\mathbf1_{|x|\le2b}$ 用 Lieb–Thirring 负谱和界，因 $\Phi\le Z/r$，代价至多 $C E_b$。留出另一半动能，结合 (E4) 及 $HQ\le0$，得
$$
\tfrac14\operatorname{Tr}\big[(-\Delta)\chi\gamma\chi\big]+(Z/b)N_b
\le C E_b+\epsilon+C b^{-2}N_{2b}.
$$
此步对一切 $b\ge Z^{-1}$ 都成立。除以 $E_b$ 后，$N_{2b}/M_{2b}$ 的系数为 $C/(Zb)$。迭代 $j$ 次的尾系数至多 $C^j(Zb)^{-j}2^{-j(j-1)/2}$。利用 $N_{2^jb}\le Z$ 及 $\epsilon/E_b\le C Z^{-1/3}$，得 $N_b\le C M_b$，球内动能亦至多 $C E_b$。对 $Q$ 的论证相同，负谱秩有限即可。
