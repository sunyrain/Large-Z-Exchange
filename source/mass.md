# M　零能壳的局部质量

令 $A$ 为任意一组完整的已占零能壳投影之和，$\chi$ 为支于固定比例环的径向截断。沿用 $B=Z^{1/3}b$、$L=bk$、$h=L^{-1}$。对某个 $\delta>0$，
$$
 p_b=L^{-2}\operatorname{Tr}\chi^2 A
 \le C(B^\delta+L^{-\delta})\qquad (B\ll1,\ L\gg1).
 \tag{M1}
$$
在任一固定紧区间 $0<B_-\le B\le B_+<\infty$ 上还有 $p_b=o(1)$，收敛一致。关键在于先以密度比消去势中的二阶导数，再把全部零模同时当作 TF 算子的近似零模。

## 1　用密度比消去二阶导数

在 P 的单位环上置 $\omega=\sqrt{m/q}$。由 (P1)、(P4) 及 $g=m'/m-q'/q$，
$$
 \omega\asymp1,\qquad
 2\omega'/\omega=g,\qquad \|g\|_2\le C e_b .
$$
$\omega$ 等于物理密度比 $\sqrt{n/\rho_Q}$ 在该尺度的取值，因而在各环交叠处定义相容。在 $v\mapsto\omega v$ 的变换下，
$$
 \left(-\tfrac{h^2}{2}\partial_r^2+\tfrac{h^2}{2}\frac{\omega''}{\omega}\right)(\omega v)
 =-\tfrac{h^2}{2}\omega(v''+gv').
$$
设 $H_{b,j}$ 是 TF 算子除以 $k^2$ 后在 $b$ 尺度的第 $j$ 个径向块。对该尺度上的零模 $u_j$ 置 $v_j=u_j/\omega$，代入方程得到
$$
 H_{b,j}v_j=a_b h v_j'+c_b^*v_j,\qquad
 a_b=hg/2,\qquad c_b^*=-(c_b+B_0+B_1).
 \tag{M2}
$$
由 P 第 3 节，$\|a_b\|_2+\|c_b^*\|_2\le C h \varepsilon_b$，其中内环可取 $\varepsilon_b=B^{1/32}$，固定 TF 紧环上可取 $\varepsilon_b=o(1)$。下文只在这些环上使用 (M2)。变换只在所需截断的邻域内进行，无须控制无穷远处的密度比。

## 2　集体残差

先考虑内环。取 $D=\min(B^{-\rho},L^\rho)$，$\rho>0$ 充分小，最后选定。由 (J2) 可设 $D\gg1$。只保留
$$
 \mathcal J=\{j:\ L/D\le j\le C_1L,\ \text{属于所选壳}\}.
$$
小角动量壳总秩为 $O(L^2/D^2)$，而 J 的大角动量估计给 $j>C_1 L$ 的壳对 $p_b$ 贡献 $O(L^{-4})$。

在 $cD^{-2}\le s\le C D$ 间取尺度 $bs$。以 $u_{js}(r)=(bs)^{1/2}u_j^{\rm phys}(bsr)$ 表示归一化轨道，$v_{js}=u_{js}/\omega_{bs}$，$h_s=h/\sqrt s$，$L_s=L\sqrt s$，此时 $k_s^2=k^2/s$。以下 $D^C$ 表示与 $\rho$ 无关的固定次幂，可逐行增大。对所有所需的稍大单位环，
$$
 \sup_r\sum_{j\in\mathcal J} d_j\big(|v_{js}(r)|^2+|h_s v_{js}'(r)|^2\big)
 \le C D^C L^2 .
 \tag{M3}
$$
为证此式，取 $\sum|b_j|^2=1$。记 $U=\sum b_j v_{js}$、$F=\sum b_j h_s^2 j(j+1)v_{js}$。由 (J1) 取 $J=L/D$，用 $\omega_{bs}^{-1}$ 有界、$1+L_s/J\le C D^{3/2}$ 及 $h_s^2j(j+1)\le C D^2$，有 $\|U\|_2+\|F\|_2\le C D^C$。组合方程为
$$
 -h_s^2U''/2+V_s U+F/(2r^2)
 =a_{bs}h_s U'+c_{bs}^*U,\qquad V_s=-\Phi(bsr)/k_s^2 .
$$
在稍小环上 $\|h_s U'\|_2\le C D^C$。事实上，用 $\psi^2\bar U$ 测试，$\psi$ 为中间截断。右侧绝对值由
$$
 (\|a_{bs}\|_2+\|c_{bs}^*\|_2)
 \|\psi U\|_\infty(\|\psi h_s U'\|_2+\|\psi U\|_2)
 \le C\sqrt{h_s}\varepsilon_{bs}\big(\|U\|_2^2+\|\psi h_s U'\|_2^2\big)
$$
控制，可以吸收。令 $Y=h_s U'$。方程给 $h_sY'$ 为 $L^2$ 范数至多 $C D^C$ 的项与 $L^1$ 范数至多 $C D^C h_s$ 的项之和。对 $Y$ 在长度 $h_s$ 的区间上以平均值和全变差控制点值，再对 $U$ 用一维 Sobolev 界，得到 $\|U\|_\infty+\|Y\|_\infty\le C D^C h_s^{-1/2}$。在每一点对系数取上确界，用 $\max_{\mathcal J}d_j\le C L$ 即得 (M3)。

将 (M2) 平方后按轨道求和，由 (M3) 直接得到
$$
 \left(\sum_{j\in\mathcal J}d_j
 \|H_{bs,j}v_{js}\|_{L^2(I)}^2\right)^{1/2}
 \le C D^C L h_s\varepsilon_{bs}.
 \tag{M4}
$$
这里 $I$ 是任一所需的固定单位环。

## 3　投影到窄谱窗

取 $0\le\chi_*\le1$，在 $\chi$ 支撑上为 1，两端在 $s_-=cD^{-2}$ 和 $s_+=D$ 的固定比例环过渡。选 $c$ 足够小。在内端 $h_{s_-}^2j(j+1)\ge 1/c$，离心势占优，故 $\|v_{js_-}\|_{H^1_{h_{s_-}}}\le C(hD)^3$。具体地，沿用上节的局部能量测试，取单个 $v$，把离心项留在左侧。吸收 (M2) 的右端后，得 $\|\psi v\|_{H^1_{h_s}}\le C h_s\|\psi' v\|_2$，其中 $\|\cdot\|_{H^1_{h_s}}^2=\|\cdot\|_2^2+\|h_s\partial_r\cdot\|_2^2$。迭代三次并用 $\|v\|_{2,\rm loc}\le C$ 即可。外端只需用同一测试舍去离心项，取得 $O(1)$ 的局部一阶界。换回 $b$ 尺度时，各环的无量纲能量乘 $s^{-1}$。故
$$
 \|[H_{b,j},\chi_*]v_{j1}\|_2
 \le C h\big[D^{-3/2}+D^3(hD)^3\big].
 \tag{M5}
$$

令 $a=hD^{-1/2}$、$E_j=\mathbf1_{\{|H_{b,j}|>a\}}$。对 $\chi_* H_{b,j}v_{j1}$ 分倍增环应用 (M4)，每环乘 $s^{-1}$。因 $s^{-1}h_s\varepsilon_{bs}\le C D^C h B^{1/32}$，环数也可并入固定次幂。由谱定理及 (M5)，
$$
\begin{aligned}
 L^{-1}\Big(\sum_{\mathcal J} d_j\|E_j\chi_*v_{j1}\|^2\Big)^{1/2}
 &\le (La)^{-1}\Big(\sum_{\mathcal J} d_j\|H_{b,j}(\chi_*v_{j1})\|^2\Big)^{1/2}\\
 &\le C\big[D^{-1}+D^{7/2}(hD)^3+D^C B^{1/32}\big]\le C D^{-1}.
\end{aligned}
\tag{M6}
$$
这里 $D$ 的各个损失幂都已固定。取 $\rho<\min\{2/5,1/[32(C+1)]\}$，则 $D^{15/2}\le L^3$ 且 $D^{C+1}\le B^{-1/32}$。同时 $BD\ll1$、$L/D\gg1$，故所用各环均在 P 的内环范围内。

记 $P_a=\mathbf1_{|H_b|\le a}$，$A_{\mathcal J}$ 为所保留的完整壳投影之和。因 $\omega$ 与倒数均有界，
$$
 (\chi_*/\omega)A_{\mathcal J}(\chi_*/\omega)\le C,\qquad
 \|\chi P_a(\chi_*/\omega)A_{\mathcal J}\|_{\rm HS}^2
 \le C\operatorname{Tr}\chi^2P_a .
$$
利用 $\chi u_{j1}=\chi\omega \chi_* v_{j1}$，将 $P_a+(1-P_a)$ 插在 $\chi\omega$ 与 $\chi_*v_{j1}$ 之间。由 (M6) 及 (V) 取 $r_*/b=D^{1/3}$，因 $a k^2=(k/b)D^{-1/2}$，得
$$
 p_b\le C\big[D^{-2}+L^{-4}+L^{-2}\operatorname{Tr}\chi^2P_a\big]
 \le C\big[D^{-2}+L^{-4}+D^{-1/12}\big].
$$
由 $D$ 的定义得 (M1)。

## 4　固定 TF 尺度

在 $B_-\le B\le B_+$ 上先固定 $d>0$，保留 $dL\le j\le C_1L$。内端取充分小的固定半径，外端取充分大的固定半径。由 $\Phi\le Z/r_{\rm phys}$ 与 $\Phi\le C r_{\rm phys}^{-4}$，两端均有离心势占优并保留只依赖 $d,B_\pm$ 的正余量。所有半径都属于固定 TF 紧环，故在原尺度 $b$ 直接用 (M2) 的 $\varepsilon_b=o(1)$，常数允许依赖 $d,B_\pm$。(M3) 和 (M4) 以依赖 $d,B_\pm$ 的固定常数替代 $D^C$，两端局部能量估计使交换子为 $O_d(h^2)$。对固定 $T>1$ 取 $a=h/T$，(M6) 左侧至多为 $C_{d,T}(h+o(1))$。固定时间窄窗界给
$$
 \limsup_{Z\to\infty}\sup_{B\in[B_-,B_+]}p_b\le C d^2+C/T.
$$
低能部分的乘法算子界与 $d$ 无关，因为在任意固定 TF 紧环上 $\omega$ 一致趋于 1，先固定 $d$ 再取 $Z\to\infty$。最后令 $T\to\infty$、$d\downarrow0$。
