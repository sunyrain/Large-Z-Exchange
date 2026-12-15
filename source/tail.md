# Y　远尾的交换与密度

令 $b_+=Z^{-1/5}$。取 $b$ 为 $b_+$ 的任意固定正倍数，$n$ 是所选的基态系综密度。由 O 的计数结论和 Cauchy–Schwarz，
$\int_{|x|>b}n\le Cb^{-3}$。

选光滑 $\chi$ 在 $r\ge b$ 为 1，在 $r<b/2$ 为零，过渡区导数 $O(1/b)$。由 (O2)、$HQ\le0$ 和 $\Phi\le Cb^{-4}$，有
$$
 \operatorname{Tr}(-\Delta/2)\chi\gamma\chi
 \le \mathcal D_\chi(\gamma)+C b^{-4}\int_{|x|>b/2}n
 \le C(Z^{5/6}b^{-5/2}+b^{-7})\le C b^{-7}.
$$
最后一步用 $Z^{5/6}b^{9/2}=O(Z^{-1/15})$。动能 Lieb–Thirring 界与 Cauchy–Schwarz 立刻给
$$
 \int_{|x|>b} n\le C b^{-3},\qquad
 \int_{|x|>b}n^{4/3}\le C b^{-5}=O(Z).\tag{Y1}
$$


**局部 Fock 项。** 设 $0\le G\le1$ 为任意密度 $n$ 的一体矩阵。将至少一个端点在 $|x|>b$ 的交换积分写作 $X_{\rm ext}[G]$，不重复计数。令 $P=\mathbf1_{|x|>b/2}$。仅涉及两端点都在 $P$ 内的部分由 $X[PGP]\le C\int_{|x|>b/2}n^{4/3}$ 控制。为证此式，令 $f=\mathbf1_{|x|>b/2}n$。球 $B=B(z,t)$ 中的质量 $N_B=\int_B f$ 至多为 $Ct^3\mathcal M f(z)$。正收缩 $C_B=\mathbf1_B PGP\mathbf1_B$ 满足 $\operatorname{Tr}C_B^2\le\min(N_B,N_B^2)$。用 E 第 3 节的球交叠公式和极大函数的强型界，
$$
 X[PGP]\le C\int dz\int_0^\infty t^{-5}
 \min(t^3\mathcal Mf,t^6(\mathcal Mf)^2)\,dt
 \le C\int (\mathcal Mf)^{4/3}\le C\int f^{4/3}.
$$
其余端点间距至少 $b/2$，由 $G^2\le G$ 得上界 $C b^{-1}\int_{|x|>b}n\le Cb^{-4}$。故
$$
X_{\rm ext}[G]\le Cb^{-5}. \tag{Y2}
$$
对比较投影 $Q$，由 E 的局部引理，$q\le C r^{-6}$ 于 $Z^{-1/3}\le r\le1$，$q\le C r^{-3}$ 于 $r\ge1$。因此 $\int_{r>b/2}q^{4/3}\le C b^{-5}$。对两端距离至少为第一端半径 $r$ 的一半的配对，用 $Q^2=Q$，贡献至多 $C\int_{r>b}q/r\le C b^{-4}$。这证明了 (Y2) 对 $Q$ 也成立。对 $R=G-Q$ 逐点用 $|R|^2\le2|G|^2+2|Q|^2$ 即可。
