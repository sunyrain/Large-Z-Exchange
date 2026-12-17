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

Measure length in units of $r$ and time in units of $r/k$. Let $m=\omega\cdot e_r$. The zero-energy trajectory has the representation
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

Set $w=D/u^2$ and $4/u^2=1+w^2+2wz$. Take $-1<m<1$. Then $t(u,m)$ increases from zero to infinity since $t'=2((u+m)^2+1-m^2)>0$. At fixed $u$, the positive root $w=\sqrt{1+4m/u+4/u^2}$ is unique. At fixed $w>0$, the inverse radius $u=2/\sqrt{1+w^2+2wz}$ has positive denominator on $-1<z<1$, and
$$
 1-m^2=\tfrac14 u^2w^2(1-z^2).
$$
This describes both open ranges. The singular point $(w,z)=(1,-1)$ lies on the excluded boundary. All changes of order use Tonelli on the nonnegative cutoff integrand before the free subtraction.

From $m=u(w^2-1)/4-1/u$ we obtain at fixed $u$ the derivative $\partial m/\partial w=uw/2$ and at fixed $w$ the derivative magnitude $|\partial u/\partial z|=wu^3/4$. Substitution gives
$$
I_e=\int_{-1}^1\int_{w_-}^{w_+} F(w,z)\,dw\,dz,\qquad
F=\frac{9w((1+w^2)^2-4w^2z^2)}{32(1+3w^2)^2}.
$$
Let $W=4/e$ and let $w_\pm$ be the ordered roots of $w+1/w=W-2z$. Integrate first on $0<w<W$. Since $\int_{-1}^1 F(w,z)dz=w/16+w/(2(1+3w^2)^2)$, the rectangular integral is
$$
\frac{W^2}{32}+\frac1{12}\left(1-\frac1{1+3W^2}\right).
$$

For $W\ge6$ the roots satisfy $0<w_-\le2/W$, $|w_+-W|\le3$ and
$w_+^2=(W-2z)^2-2-w_-^2$. On either displaced strip use $|F-w/32|\le w/(1+3w^2)$. The error from this remainder is at most $w_-^2$ at the lower end and $3/W$ at the upper end. The correction from $w/32$ integrates to
$$
 \int_{-1}^1\frac{w_+^2-W^2-w_-^2}{64}\,dz
 =\int_{-1}^1\frac{4z^2-2-2w_-^2}{64}\,dz
 =-\frac1{48}+O(W^{-2}),
$$
since the linear term is odd. Thus the moving boundary changes the rectangular constant from $1/12$ to $1/12-1/48=1/16$, with error at most $12/W$. Subtract the free term $\int_e^\infty dt/t^3=W^2/32$ and include the rational remainder from the rectangle to obtain
$$
 \left|I_e-\frac1{2e^2}-\frac1{16}\right|\le\frac{13e}{4}
 \qquad(0<e\le 2/3).
$$
The smooth far cutoff averages sharp cutoffs $e=a\delta/r$ with probability weight $-\zeta'(a)\,da$ on $1\le a\le2$. Its error is at most $13\delta/(2r)$ for $\delta/r\le1/3$, uniformly on a fixed starting annulus. Thus (K3) has the same finite part.

### 3.2. Restoring units

The far term equals $k^2/(32\pi^3r^2)=|g|^2/(8\pi^3k^2)$. Adding (K2) gives the integrand in (K1),
$$
\frac{|g|^2}{\pi^3k^2}\left(\frac1{48}+\frac18\right)=\frac7{96\pi^3 r^3}.
$$
