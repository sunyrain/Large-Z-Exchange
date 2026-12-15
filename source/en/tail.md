# Y. Exchange and density in the far tail

Let $b_+=Z^{-1/5}$. Take $b$ to be any fixed positive multiple of $b_+$ and $n$ the chosen ground-state ensemble density. The counting result in O and Cauchy–Schwarz give
$\int_{|x|>b}n\le Cb^{-3}$.

Choose smooth $\chi$ equal to one for $r\ge b$ and zero for $r<b/2$, with derivatives $O(1/b)$ in the transition region. By (O2), $HQ\le0$ and $\Phi\le Cb^{-4}$,
$$
 \operatorname{Tr}(-\Delta/2)\chi\gamma\chi
 \le \mathcal D_\chi(\gamma)+C b^{-4}\int_{|x|>b/2}n
 \le C(Z^{5/6}b^{-5/2}+b^{-7})\le C b^{-7}.
$$
The last step uses $Z^{5/6}b^{9/2}=O(Z^{-1/15})$. Kinetic Lieb–Thirring and Cauchy–Schwarz now give
$$
 \int_{|x|>b} n\le C b^{-3},\qquad
 \int_{|x|>b}n^{4/3}\le C b^{-5}=O(Z).\tag{Y1}
$$

**Localized Fock term.** Let $0\le G\le1$ be any one-body matrix of density $n$. Write $X_{\rm ext}[G]$ for the exchange integral with at least one endpoint in $|x|>b$, counting each pair once. Put $P=\mathbf1_{|x|>b/2}$. The part with both endpoints in $P$ is bounded by $X[PGP]\le C\int_{|x|>b/2}n^{4/3}$. To prove this let $f=\mathbf1_{|x|>b/2}n$. The mass in a ball $B=B(z,t)$ is $N_B=\int_B f$, at most $Ct^3\mathcal M f(z)$. The positive contraction $C_B=\mathbf1_B PGP\mathbf1_B$ satisfies $\operatorname{Tr}C_B^2\le\min(N_B,N_B^2)$. Using the ball overlap formula of E §3 and the strong maximal inequality gives
$$
 X[PGP]\le C\int dz\int_0^\infty t^{-5}
 \min(t^3\mathcal Mf,t^6(\mathcal Mf)^2)\,dt
 \le C\int (\mathcal Mf)^{4/3}\le C\int f^{4/3}.
$$
The remaining endpoints are separated by at least $b/2$. Using $G^2\le G$ gives the bound $C b^{-1}\int_{|x|>b}n\le Cb^{-4}$. Hence
$$
X_{\rm ext}[G]\le Cb^{-5}. \tag{Y2}
$$
For the comparison projector $Q$ the local lemma in E gives $q\le C r^{-6}$ on $Z^{-1/3}\le r\le1$ and $q\le C r^{-3}$ on $r\ge1$. Thus $\int_{r>b/2}q^{4/3}\le C b^{-5}$. For pairs separated by at least half the radius $r$ of the first endpoint, use $Q^2=Q$ to bound their contribution by $C\int_{r>b}q/r\le C b^{-4}$. This proves (Y2) for $Q$ as well. For $R=G-Q$ apply $|R|^2\le2|G|^2+2|Q|^2$ pointwise.
