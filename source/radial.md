# R　从定密度变分到径向方程

## 1　密度的正性与正则性

取 $n\in\mathcal N_Z$，记 $m=4\pi r^2 n$、$a=\sqrt m$。本节需要 $n(r)>0$、开半轴光滑和 $\sqrt n\in H^1$。前两点来自 [Fournais 等的正性定理 1.2](https://arxiv.org/pdf/math-ph/0608022#page=3) 和[密度解析性定理](https://arxiv.org/abs/math-ph/0211075)。具体地，将基态系综在有限维基态空间中作谱分解，对每个纯态按自旋分量展开。固定自旋数后，非零分量在相同自旋的电子间反对称，并在这一对称类内达到最低能量，否则反对称延拓可降低原基态能。将各分量的电子密度求和、对方向平均，再按谱权重相加即可。最后一点由 Hoffmann–Ostenhof 不等式和 Cauchy–Schwarz 给出。此处只用固定 $Z$ 的定性结论。

## 2　只需跟踪满占轨道的 Pauli 约束

采用 S 第 2 节中已平均的极小矩阵。分解球谐后，角动量 $\ell$ 的每一个磁量子数和自旋都对应相同的实径向块。记
$$
d_\ell=2(2\ell+1),\quad L_\ell=\ell(\ell+1),\quad
f_{\ell i}=\sqrt{\theta_{\ell i}}\,u_{\ell i},\qquad 0<\theta_{\ell i}\le1.
$$
$u_{\ell i}$ 是 $L^2(0,\infty;dr)$ 中规范正交的约化径向函数，三维轨道的径向部分为 $u_{\ell i}(r)/r$。变分时允许列不再正交。令 $f_\ell$ 为这一组列组成的向量，$F=(\sqrt{d_\ell} f_{\ell i})_{\ell i}$。由球谐加法公式和径向动能恒等式，
$$
\begin{aligned}
 |F(r)|^2&=m(r),&
 G_\ell&=\int_0^\infty f_\ell f_\ell^{\mathsf T}\,dr\le I,\\
 T(F)&=\frac12\int_0^\infty
 \sum_{\ell i} d_\ell\left(|f_{\ell i}'|^2+\frac{L_\ell}{r^2}|f_{\ell i}|^2\right)dr .
\end{aligned}
\tag{3}
$$
列算子乘其伴随即为径向一体矩阵，互换乘法次序即得 Gram 矩阵 $G_\ell$，两者非零谱相同。故 (3) 正好包含密度和 Pauli 两组约束。$F\in H^1_0(0,\infty;\ell^2)$ 有连续代表。

把 $\theta=1$ 的列称为满占列，记它们在各块的下标空间为 $P_\ell$。下文也用 $P_\ell$ 表示投向该空间的矩阵。因总迹有限，满占列只有有限个。其余列与 1 之间存在统一的正间隙。由此只需跟踪有限维的满占块，而无需预设轨道总数有限。

## 3　从定密度变化得到一个共同势

对有限列、紧支于开半轴的光滑实增量 $Y$，逐点归一化
$$
\mathcal N(F+tY)=a\,\frac{F+tY}{|F+tY|},\qquad
D\mathcal N_F(Y)=Y-F\,\frac{F\cdot Y}{m}.
\tag{4}
$$
在增量支撑上 $a$ 有正下界。一维 $H^1$ 的乘法性质使任意有限参数的上述变化在动能范数中光滑，包括对其余所有列的共同缩放。角动量项有相同控制。列算子在 Hilbert–Schmidt 范数中光滑，故 Gram 矩阵在迹范数中可微至任意固定阶。

令 $\mathcal L Y$ 为 (4) 下各 $P_\ell G_\ell P_\ell$ 的一阶增量。对称矩阵以 $\langle C,H\rangle_d=\sum_\ell d_\ell\operatorname{Tr}(C_\ell H_\ell)$ 配对。以下事实决定能否使用乘子。

**满占块的变化范围。** 若有分数占据列，则 $\mathcal L$ 满射。若全为满占列，其像为 $\operatorname{Tr}_d H=\sum_\ell d_\ell\operatorname{Tr}H_\ell=0$ 的超平面。

证明只需确定像的正交补。把正交补中的矩阵 $C$ 在非满占列上延拓为零。由 (4) 对每个有限列测试得
$$
 CF(r)=c(r)F(r),\qquad c(r)=\frac{F(r)\cdot CF(r)}{m(r)}.
$$
$c$ 连续，取值于有限谱，因半轴连通而恒定。若有分数列，该常数为零。再对满占列用正交性得 $C=0$。全满时只剩 $C=cI$，对应粒子数不变。证毕。

**动能驻定性。** 存在半正定矩阵 $C$，仅作用在各满占块上，使
$$
\mathcal J=T+\sum_\ell d_\ell\operatorname{Tr}(C_\ell G_\ell)
\tag{5}
$$
在所有 (4) 的变化下一阶导数为零。

若有分数列，任何 $\mathcal L Y$ 在所有非空满占块上严格负定的方向都对充分小的正 $t$ 可行。其余列有谱隙，非对角块在 Schur 补中只产生二阶项。故这些方向的动能导数非负。在 $\ker\mathcal L$ 中的正反两个方向上各加任意小的严格负方向再取极限，得到动能导数消灭此核。由满射性，它等于 $-\langle C,\mathcal L Y\rangle_d$，负定方向上的符号给出 $C\ge0$。若无满占列则直接取 $C=0$。

全满时，在现有列内按 (4) 变化，Gram 变化的加权总迹恒为零。为像空间选有限个右逆方向，由有限维隐函数定理，可将任意核方向用 $O(t^2)$ 的调整提升成保持所有 Gram 块等于 $I$ 的曲线。因此同样有乘子，且可加共同常数。令其最小本征值为零。将各满占块正交对角化，记所有列上的乘子为 $C_{\ell i}$，分数列上为零。

**共同势。** 令 $B(r)$ 为对角矩阵，条目 $L_\ell/r^2+2C_{\ell i}$。对 (5) 使用 (4)，把 $F\cdot F'=m'/2$ 分部积分一次，得到
$$
\begin{aligned}
 v(r)&=\frac{m''}{4m}-\frac{|F'|^2+F\cdot BF}{2m},\\
 -\frac12 u_{\ell i}''+\left(\frac{L_\ell}{2r^2}+v\right)u_{\ell i}
 &=-C_{\ell i}\,u_{\ell i}.
\end{aligned}
\tag{6}
$$
具体地，对标量 $\beta$，有 $D\mathcal J_F(\beta F)=\int\beta(|F'|^2+F\cdot BF-m''/2)$。在 (4) 取 $\beta=F\cdot Y/m$ 即得。此时只知 $v\in L^1_{\rm loc}(0,\infty)$，方程按弱形式成立。单独的驻定方程尚不能排除有空轨道的能量更低。

## 4　用一个空轨道证明填充顺序

记
$$
q_\ell[\psi]=\frac12\int\left(|\psi'|^2+\frac{L_\ell}{r^2}|\psi|^2\right)dr
+\int v|\psi|^2\,dr .
$$
对任意角动量 $l$ 和 $\psi\in C_c^\infty(0,\infty)$，我们将证
$$
\boxed{\displaystyle
q_l[\psi]\ \ge\ -\sum_{i\ {\rm 满占}} C_{li}|\langle u_{li},\psi\rangle|^2 .}
\tag{7}
$$
这一步允许一个原来完全空的角动量通道加入竞争。

在 $l$ 块增添原本为零的一列 $t\psi$，同时把旧列的加权向量改为 $F+t^2Y$，一起用 (4) 归一化。新列在加权向量中是 $\sqrt{d_l}t\psi$。设原满占块变为 $I+t^2H+o(t^2)$，其中 $H=H_0+\mathcal L Y$。新列与本块满占列之间为 $t b+O(t^3)$，$b_i=\langle u_{li},\psi\rangle$，其他块置零。旧分数列与满占块的变化是 $O(t^2)$。对 $I-G$ 消去非满占块，得到
$$
-t^2 S+o(t^2),\qquad S=H+bb^{\mathsf T}.
$$
此处 $bb^{\mathsf T}$ 只在 $l$ 块出现。旧分数列与新列之间即便有一阶项，逆矩阵的新列对角仍趋于 1。因此 $S$ 在各非空满占块严格负定就足以保证精确可行。

归一化导致旧加权向量的二阶系数为 $D\mathcal N_F(Y)-d_l\psi^2 F/(2m)$。由 (5)、(6)，增广能量之变的二阶系数为 $d_lq_l[\psi]$。动能极小性遂给
$$
0\le d_lq_l[\psi]-\langle C,H\rangle_d
=d_l\left(q_l[\psi]+\sum_i C_{li}|b_i|^2\right)-\langle C,S\rangle_d .
\tag{8}
$$
有分数列时，由满射性可令 $S$ 从严格负定侧趋于零。全满时记 $\Pi_l$ 为径向满占函数张成空间上的投影。由粒子数守恒，
$$
\operatorname{Tr}_d S=-d_l\|(1-\Pi_l)\psi\|^2.
$$
若右侧严格负，所有具有该加权迹的严格负定矩阵均可选取。令其趋于只在 $C$ 的一条零本征方向上承担全部负迹的矩阵，则 $\langle C,S\rangle_d\to0$。若右侧为零，先给 $\psi$ 加一个有非零正交分量的小光滑扰动，再用连续性。由 (8) 得 (7)。对复测试函数分别取实虚部即可。

### 有限性与光滑性

在同一 $\ell$ 中，任意两条零能占据解的 Wronskian 为常数。因两解及导数均在 $L^2$，该常数可积，故为零。于是每个角动量至多一条零能径向占据解。

若 $\ell$ 块有零能占据解 $u$，对每个 $j<\ell$ 用 $\chi u$ 测试。其中 $\chi$ 在原点和无穷远平滑截断，趋于 1。方程给出
$$
q_j[\chi u]=\frac12\int|\chi'|^2u^2\,dr
-\frac{L_\ell-L_j}{2}\int\frac{\chi^2u^2}{r^2}\,dr .
$$
测试可由局部 $H^1$ 逼近，因 $v$ 局部可积。第一项由 $u\in H^1_0$ 和 Hardy 不等式趋于零，第二项有严格负极限。由 (7)，每个 $j<\ell$ 必有一条严格负能满占径向轨道。计入简并得到 $N\ge\sum_{j<\ell}d_j=2\ell^2$。因此分数列也只有有限条。由 (6) 先得各分量局部 $W^{2,1}$，再将有限和代回势公式，反复求导给出开半轴上的光滑性。

## 5　局部填充不等式及角动量计数

记上述局部势为 $v_Z$。写 $H^s_l$ 为 (6) 的微分表达式，$P_l^-$ 为所有 $C_{li}>0$ 的已占径向列的正交投影。零能列指 $C_{li}=0$ 且占据数严格为正的列。对任一含 $P_l^-$、其余部分只取自零能列的投影 $P_l$，任一离核紧支测试 $g$ 有
$$
 \Re\langle P_l g,H^s_l g\rangle
 =-\sum_i C_{li}|\langle u_{li},g\rangle|^2
 \le 0,\qquad
 \Re\langle(1-P_l)g,H^s_l g\rangle\ge0.\tag{9}
$$
第一式直接由 (6) 在支撑内部作分部积分。第二式由 (7) 得到。G 只需在固定环上使用这一符号。

令 $\mathcal Z$ 为有正占据零能列的角动量集。对不同的 $l,j\in\mathcal Z$，零能方程相减给
$$
 \int_0^\infty u_l u_j r^{-2}\,dr=0 .
$$
确实，先用 $\xi^2u_j,\xi^2u_l$ 交叉测试，两端截断 $\xi$ 的导数满足 $|\xi'|\le C/r$。交叉导数项趋零，因为两轨道及其导数平方可积，且 $u_j/r,u_l/r\in L^2$。对固定 $k$，考虑所有 $l>k$ 的这样的列。把 $q_k$ 限制到它们共同乘 $\xi$ 后张成的空间。由相同测试及 (6)，型矩阵趋于对角阵，条目为 $-(L_l-L_k)\|u_l/r\|^2/2<0$。由 (7)，其维数不能超过第 $k$ 通道的严格负能已占径向列数。乘 $d_k$ 求和即得
$$
 2\sum_{l\in\mathcal Z} l^2\le N_-\le Z-1,\qquad
 \sum_{l\in\mathcal Z}d_l\le C Z^{2/3}.\tag{10}
$$
这里 $N_-$ 是上述严格负能列计自旋及磁量子数的总数。由乘子选法，至少有一条零能列。故 $N_-\le Z-1$。第二个由 $|\mathcal Z|=O(Z^{1/3})$ 和 Cauchy–Schwarz 给出。

## 6　精确交换的系综余项

记 $\mathcal A\subseteq\mathcal Z$ 为严格部分占据壳的集合，$A_l$ 为相应磁量子数和两自旋构成的完整壳投影。写 $A=\sum_{l\in\mathcal A} A_l$，$\eta=A\gamma A=\sum_{l\in\mathcal A}\theta_l A_l$，$k=\operatorname{Tr}\eta$ 为整数。由 S 第 2 节的选择，限定一体矩阵为 $\gamma$ 仍能达到最小排斥期望。写
$$
 -E_x[n]=X[\gamma]+\mathcal C_A.\tag{11}
$$

动能极小系综平均后的每个满占轨道都必定有一个电子，每个空轨道都必定无人占据。这是因为单轨道数算子的谱只有 0 和 1。因此多体问题中只剩 $\bigwedge^k\operatorname{Ran}A$ 上的系综 $\Gamma_a$。满占轨道的内部相互作用等于直接项减交换项。它们与其余轨道的相互作用也恰等于相应的直接项减交换项，后者只依赖 $\eta$，由固定满占行列式展开即可。反过来，任意一体矩阵为 $\eta$ 的外层系综同满占行列式反对称相乘，都给出所需密度及最小动能。

设 $\rho_\eta$ 是 $\eta$ 的密度，$W_a$ 是该有限空间上的排斥算子。于是
$$
\boxed{\displaystyle
\mathcal C_A=U[\rho_\eta]-X[\eta]-
\min_{\substack{\Gamma_a\ge0,\ \operatorname{Tr}\Gamma_a=1\\
                 \gamma_{\Gamma_a}=\eta}}\operatorname{Tr}(W_a\Gamma_a) .}
\tag{12}
$$
空的部分占据空间约定 $\mathcal C_A=0$。这是一个有限维半正定优化问题。

由 (S3)，$\mathcal C_A\ge0$。对上界，使用球交叠表示
$$
|x-y|^{-1}=c\int_0^\infty t^{-5}dt\int_{\mathbb R^3}
 \chi_{z,t}(x)\chi_{z,t}(y)\,dz ,
$$
其中 $\chi_{z,t}$ 为半径 $t$ 的球示性函数。该式由旋转、缩放和交叠积分收敛得到。固定一个球，令 $B=A\chi_{z,t}A$，在 $k$ 电子空间记 $\widehat B=\sum_{j=1}^k B_j$。压缩后的球内有序对数算子是 $\widehat B^2-\sum_j (B^2)_j$。因此任意可行系综给出的直接项减有序对期望为
$$
(\operatorname{Tr}B\eta)^2-\langle\widehat B^2\rangle
 +\operatorname{Tr}(B^2\eta)
=\operatorname{Tr}(B^2\eta)-\operatorname{Var}(\widehat B).\tag{13}
$$
扣掉 $\operatorname{Tr}(B\eta B\eta)$，按球交叠权积分并除以 2 即得该系综对 (12) 的值。G 仅对其正部作上界。
