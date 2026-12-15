# B3. The exact coefficient on a zero-energy Coulomb annulus

Let $V(x)=-1/|x|$, $r=|x|$, $k=\sqrt{2/r}$ and $g=\nabla V(x)$. Put $P=\mathbf 1_{(-\infty,0)}(-\lambda^2\Delta/2+V)$. For any fixed smooth compactly supported weight $w$ away from the origin we compute

$$
\boxed{\displaystyle
\lim_{\lambda\downarrow0}\lambda^2D_0(w;\lambda)
=\frac{7}{96\pi^3}\int\frac{w(x)}{|x|^3}\,dx .}
\tag{K1}
$$

The propagation estimates are those of B2 §§2–5 for $R=0$. All limits below are taken after integrating the starting point against $w$. We suppress this integration in intermediate formulas. A bar denotes spherical averaging.

## 1. Subtracting a complete free Fermi ball

Let $d=|y-x|$ and $u=kd/\lambda$. Choose smooth nonincreasing $\zeta$ equal to one on $[0,1]$ and zero on $[2,\infty)$. Write
$$
P^{\rm fr}_x(y)=\frac{k^3}{2\pi^2\lambda^3}f_0(u),\qquad
 f_0(u)=\frac{\sin u-u\cos u}{u^3}.
$$
This kernel freezes the potential at the starting point. Its full-space exchange integral equals its LDA there exactly. Subtract its exchange in both near and far regions, then subtract the difference between actual and frozen LDA in the near region. The weights are $\zeta(d/\delta)$ and $1-\zeta(d/\delta)$, respectively. Take $\lambda\downarrow0$ first and only then $\delta\downarrow0$.

## 2. Near contribution

By B2, Eq. (8), replace $P$ by the short-time smoothed projector $S$ in the near term including LDA. After multiplication by $\lambda^2$ the upper limit of the error is $O(\delta^\gamma)$. Take $h=\lambda$ in B1, Eq. (9c). On the initial annulus $\Delta V=0$, so all terms containing $\ln(k\delta/\lambda)$ and all cutoff-dependent constants vanish. The net near contribution relative to the frozen ball is
$$
\frac{|g|^2}{48\pi^3 k^2}+O(\delta^\gamma)+O(\delta)+o_\delta(1).
\tag{K2}
$$
This already subtracts the full same-density LDA difference. It remains to compute the far exchange difference.

## 3. Far contribution from Kepler trajectories

Write $D(t)=|Y(t)-x|$, where $Y$ is the zero-energy trajectory with initial velocity $k\omega$. By B2, Eq. (11), and the narrow-window estimate, the far exchange difference multiplied by $\lambda^2$ tends to
$$
\frac{k}{2\pi^3}\ \overline{\int_0^\infty
\left[\frac{1-\zeta(D(t)/\delta)}{D(t)}
-\frac{1-\zeta(kt/\delta)}{kt}\right]\frac{dt}{t^2}}.
\tag{K3}
$$
Indeed radial integration over the momentum energy shell gives $k$, and the positive- and negative-time spherical averages agree. Choose the shorter plateau so all displacements in its support are below $\delta$. As the longer plateau tends to infinity, wherever the far weight is nonzero we have $|\widehat b(t)|^2\to 1/t^2$, dominated by $C_\delta\mathbf1_{t\ge c\delta}/t^2$. The frozen term also follows by averaging the squared cosine in the leading term of $f_0^2$.

Use length unit $r$ and time unit $r/k$, temporarily writing $D,t$ for dimensionless quantities. Let $m=\omega\cdot e_r$. The zero-energy trajectory has the representation
$$
\begin{aligned}
Y&=e_r+2u\omega+u^2(2m\omega-e_r),\\
t&=2u(1+mu+u^2/3),&
D&=2u\sqrt{1+mu+u^2/4}.
\end{aligned}
$$
Differentiation gives $dt/du=2|Y|$ and $d^2Y/dt^2=-Y/(2|Y|^3)$. Radial collision directions have measure zero. First impose a sharp cutoff $D>e$ with $0<e<1$ and write
$$
I_e=\frac12\int_{-1}^1dm\int_{D>e}\frac{dt}{t^2 D}.
$$

### 3.1. Flattening the angle-dependent boundary

Use $w'=D/u^2$, dropping the prime for the next two paragraphs. Define $z$ by $4/u^2=1+w^2+2wz$. For fixed $w$ the condition $-1\le m\le1$ is equivalent to $2/(1+w)\le u\le2/|1-w|$, hence to $-1\le z\le1$. From $m=u(w^2-1)/4-1/u$ we obtain at fixed $u$ the derivative $\partial m/\partial w=uw/2$ and at fixed $w$ the derivative magnitude $|\partial u/\partial z|=wu^3/4$. Substitution gives
$$
I_e=\int_{-1}^1\int_{w_-}^{w_+} F(w,z)\,dw\,dz,\qquad
F=\frac{9w((1+w^2)^2-4w^2z^2)}{32(1+3w^2)^2}.
$$
Let $W=4/e$ and let $w_\pm$ be the ordered roots of $w+1/w=W-2z$. Integrate first on $0<w<W$. Since $\int_{-1}^1 F(w,z)dz=w/16+w/(2(1+3w^2)^2)$, the rectangular integral is
$$
\frac{W^2}{32}+\frac1{12}\left(1-\frac1{1+3W^2}\right).
$$

At the lower endpoint $w_-=O(W^{-1})$ the removed integral is $O(W^{-2})$. At the upper endpoint uniformly $w_+=W-2z-W^{-1}+O(W^{-2})$ and $F=w/32+O(1/w)$. The displacement is bounded, so the upper correction is
$$
\int_{-1}^1\frac{w_+^2-W^2}{64}\,dz
=\frac1{64}\int_{-1}^1(4z^2-2)\,dz+o(1)=-\frac1{48}+o(1).
$$
The linear term is odd in $z$. The free term is $W^2/32=1/(2e^2)$, so
$$
\lim_{e\downarrow0}\left(I_e-\frac1{2e^2}\right)=\frac1{12}-\frac1{48}=\frac1{16}.
$$
The smooth far cutoff averages sharp cutoffs $e=a\delta/r$ with probability weight $-\zeta'(a)\,da$ on $1\le a\le2$. Thus the same constant applies in (K3) without an additional boundary term.

### 3.2. Restoring units

The far term equals $k^2/(32\pi^3r^2)=|g|^2/(8\pi^3k^2)$. Add (K2) and substitute $|g|=r^{-2}$ and $k^2=2/r$ to obtain
$$
\frac{|g|^2}{\pi^3k^2}\left(\frac1{48}+\frac18\right)=\frac7{96\pi^3 r^3}.
$$
Integration against the initial weight gives (K1). The near and far parts use the same distance variable. Only the combined result enters the annular sum in B2.
