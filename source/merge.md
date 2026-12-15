# G　系综余项的求和

## 1　先从两端截断

沿用 R 的部分占据投影 $A$、占据矩阵 $\eta$ 和极小系综。令 $b_+=Z^{-1/5}$、$b_-=K/Z$，$K$ 充分大且固定。置 $D=\{b_-\le|x|\le b_+\}$。只需控制环域上的无权投影，
$$
 0\le\mathcal C_A\le C_K Z+
 C\iint_{D\times D}\frac{\|A(x,y)\|_{\rm HS}^2}{|x-y|}\,dx\,dy .
\tag{G1}
$$
只估计球交叠表示的正部。对半径为 $t$ 的球 $B$，置 $H_B=A\mathbf1_B A$、$N_B=\int_B\rho_\eta$。由 R 第 6 节，球内直接项减有序对期望再减一体交换项，至多为
$$
 \min\{\operatorname{Tr}(H_B^2\eta),N_B^2\}
 \le\min(N_B,N_B^2).
$$
平方界只用有序对算子非负。若所考虑的球完全落在某一区域，$N_B$ 至多为该球内 $n$ 的质量。对这些球用 Y 中的极大函数积分估计，代价至多为 $C$ 乘该区上 $n^{4/3}$ 的积分。

当 $t\ge b_+/4$，积分 $N_B$ 只需 $C\operatorname{Tr}\eta/b_+=O(Z)$，因为 R 式 (10) 给 $\operatorname{Tr}\eta\le C Z^{2/3}$。更小的球若碰到外部，整球都在 $r>b_+/2$，由 (Y1) 只需 $O(Z)$。当 $t<b_-$ 且碰到内球时，整球在 $r<3b_-$。由 E 第 4 节，该区质量为 $O_K(1)$，局部动能为 $O_K(Z^2)$，Lieb–Thirring 和插值给 $\int_{r<3b_-} n^{4/3}=O_K(Z)$。

对余下的球，用
$$
 \operatorname{Tr}(H_B^2\eta)
 =\|A\mathbf1_B\sqrt\eta\|_{\rm HS}^2
 \le 2\int_{B\cap\{r<b_-\}}\rho_\eta+
 2\operatorname{Tr}[(A\mathbf1_{B\cap D}A)^2].
$$
第一项只在 $t\ge b_-$ 时出现，故积分为 $O_K(b_-^{-1})$。第二项非负，扩大到所有球后由球交叠公式给出 (G1)。这一截断也涵盖零角动量壳。

## 2　共同势适用的环

按较大半径 $\max(|x|,|y|)\asymp b$ 作倍增分割，令 $B=Z^{1/3}b$、$L=bk$。若两端半径之比在 $[1/2,2]$，用稍大环上为 1 的截断 $\chi$ 控制，代价至多 $C X[\chi A\chi]$。否则距离至少为 $cb$，对另一端用 $A^2=A$，代价至多 $C b^{-1}\operatorname{Tr}\chi^2 A$。

取 $1/12<\eta_*<2/21$，P 中的终点指数也取 $\eta_*$。在 $B\le Z^{\eta_*}$，由 (J2)，以上两项合计至多
$$
 C\frac{L^2}{b}(1+\ln L)\big(\sqrt{p_b}+L^{-2}\big),
 \qquad p_b=L^{-2}\operatorname{Tr}\chi^2 A\le C .
$$
在 $B\le1$ 时，$L^2/b=Z$。除以 $Z\ln Z$ 后，对 $B\le\beta\ll1$ 应用 (M1)。其中 $B^{\delta/2}$ 的和至多为 $C\beta^{\delta/2}$，而 $L$ 按 $\sqrt2$ 倍增，故含 $L$ 的负幂的项求和为 $O(1/\ln Z)$。对 $\beta\le B\le1$ 仅有固定多个环，每环由 M 第 4 节趋零。先令 $Z\to\infty$，再令 $\beta\downarrow0$。在 $1\le B\le Z^{\eta_*}$，$L^2/b=ZB^{-3}$，以 $B^{-3}$ 作可和主控，每个固定环仍趋零。

## 3　余下的外环

此时 $Z^{\eta_*}<B\lesssim Z^{2/15}$，$L=b^{-1}$。取稍大环截断 $\xi$，在 $\chi$ 的支撑邻域为 1。由 (O2)，可置
$$
 D_*=b^2\mathcal D_\xi(\gamma)\le C Z^{5/6} b^{-1/2},\qquad
 J_*=C_0\max(L,D_*^{1/4}).
$$
以下径向变量使用物理单位。对 $j\ge J_*$ 的任一已占零模，我们证明
$$
 \|\chi u_j\|^2\le Cj^{-2}. \tag{G2}
$$
在 $j/4\le l\le j/2$ 时，$\xi$ 支撑内有 $l(l+1)/(2r^2)-\Phi\ge c j^2/r^2$，因为 $\Phi\lesssim b^{-4}$。因此 $H_l$ 的局部二次型控制动能和离心势。记 $P_l^-$ 为 R 的严格负能已占列投影。由 $P_l^-\le\gamma_l$、$H_l Q_l\le0$ 和其他通道谱超额非负，
$$
 b^2\sum_{j/4\le l\le j/2} d_l\operatorname{Tr} H_l\xi P_l^-\xi\le D_* .
$$
选取其中一个 $l$，使每个 $f=P_l^-g$ 满足
$$
 b\|f'\|_{\operatorname{supp}\chi}+bj\|f/r\|_{\operatorname{supp}\chi}
 \le a j\|g\|,\qquad a=C\sqrt{D_*}/j^2 .
$$
这里用 $\sum d_l\asymp j^2$ 及正算子的范数不超过迹。取 $g=\chi u_j$，$\Delta=[j(j+1)-l(l+1)]/2\asymp j^2$。由 $H_l^s u_j=-\Delta u_j/r^2$，对 R 式 (9) 右式分部积分，得
$$
\Delta\|g/r\|^2\le\tfrac12\|\chi'u_j\|^2+
 \Delta|\langle f/r,g/r\rangle|+
 \left|\int(\chi'\bar f'+\tfrac12\chi''\bar f)u_j\right|.
$$
令 $x=b\|g/r\|$，则 $x^2\le Cj^{-2}+Ca\|g\|(x+j^{-1})$。因 $\|g\|\le Cx$，选 $C_0$ 足够大即可吸收，得到 (G2)。

对倍增组 $J\le j<2J$，局部质量 $N_J$ 在 $J<J_*$ 时至多为 $C J^2$，在 $J\ge J_*$ 时由 (G2) 至多为常数。由 (J6) 对交换平方根求和，并单独计入 $j=0$，得
$$
 X[\chi A\chi]+b^{-1}\operatorname{Tr}\chi^2 A
 \le C b^{-1}(1+\ln Z) J_*^3 .
$$
质量项用到 $j\le\sqrt{Z/2}$。由上式及 $b=Z^{-1/3}B$，
$$
 b^{-1}J_*^3\le C\big(Z^{4/3}B^{-4}+Z^{13/12}B^{-11/8}\big).
$$
在 $B\ge Z^{\eta_*}$ 上求和，因 $\eta_*>1/12$，即使乘上 $\ln Z$ 仍为 $o(Z)$。结合 (G1)，得到
$$
\boxed{\mathcal C_A=o(Z\ln Z).}\tag{G}
$$
