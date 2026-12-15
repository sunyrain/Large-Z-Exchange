# B3　零能库仑环的精确系数

令 $V(x)=-1/|x|$，$r=|x|$，$k=\sqrt{2/r}$，$g=\nabla V(x)$。设 $P=\mathbf 1_{(-\infty,0)}(-\lambda^2\Delta/2+V)$。对任意远离原点的固定光滑紧支权 $w$，本节计算

$$
\boxed{\displaystyle
\lim_{\lambda\downarrow0}\lambda^2D_0(w;\lambda)
=\frac{7}{96\pi^3}\int\frac{w(x)}{|x|^3}\,dx .}
\tag{K1}
$$

所需传播估计是 B2 第 2 至 5 节在 $R=0$ 的情形。以下所有极限均在对起点乘 $w$ 积分的意义下使用。中间为简洁省略该积分。球面平均用横线表示。

## 1　先扣除一份完整的自由费米球

令 $d=|y-x|$，$u=kd/\lambda$，取光滑非增函数 $\zeta$，在 $[0,1]$ 等于 1，在 $[2,\infty)$ 等于 0。记
$$
P^{\rm fr}_x(y)=\frac{k^3}{2\pi^2\lambda^3}f_0(u),\qquad
 f_0(u)=\frac{\sin u-u\cos u}{u^3}.
$$
这是在起点冻结势得到的核。它的全空间交换积分精确等于它在该点的 LDA。故可在近处和远处同时减去其交换积分，在近处再减去实际 LDA 与冻结 LDA 的差。两处各自使用 $\zeta(d/\delta)$ 和 $1-\zeta(d/\delta)$。先令 $\lambda\downarrow0$，最后才令 $\delta\downarrow0$。

## 2　近处的贡献

由 B2 式 (8)，近处连同 LDA 可把 $P$ 换成短时平滑投影 $S$。乘以 $\lambda^2$ 后误差的上极限为 $O(\delta^\gamma)$。B1 式 (9c) 取 $h=\lambda$。在起点环上 $\Delta V=0$，因此所有 $\ln(k\delta/\lambda)$ 的项及依赖截断函数的常数都消失。近处相对于冻结球的净贡献为
$$
\frac{|g|^2}{48\pi^3 k^2}+O(\delta^\gamma)+O(\delta)+o_\delta(1).
\tag{K2}
$$
这一项已扣掉完整的同密度 LDA 差。下面只需计算远处交换的差。

## 3　远处的 Kepler 轨道积分

写 $D(t)=|Y(t)-x|$，$Y$ 为零能经典轨道，初速 $k\omega$。由 B2 式 (11) 和窄谱窗估计，远处的交换差乘 $\lambda^2$ 后趋于
$$
\frac{k}{2\pi^3}\ \overline{\int_0^\infty
\left[\frac{1-\zeta(D(t)/\delta)}{D(t)}
-\frac{1-\zeta(kt/\delta)}{kt}\right]\frac{dt}{t^2}}.
\tag{K3}
$$
确实，动量能量壳的径向积分给 $k$，正负时间球平均相等。较短的平台取到其支集内所有轨道的位移均小于 $\delta$。较长的平台趋于无穷时，在远处权不为零处 $|\widehat b(t)|^2\to 1/t^2$。可用 $C_\delta\mathbf1_{t\ge c\delta}/t^2$ 控制。冻结项也可直接对 $f_0^2$ 的首项取余弦平方平均得到。

以 $r$ 为长度单位、$r/k$ 为时间单位，此后暂用 $D,t$ 表示无量纲量。令 $m=\omega\cdot e_r$。零能轨道可写为
$$
\begin{aligned}
Y&=e_r+2u\omega+u^2(2m\omega-e_r),\\
t&=2u(1+mu+u^2/3),&
D&=2u\sqrt{1+mu+u^2/4}.
\end{aligned}
$$
直接求导得 $dt/du=2|Y|$ 及 $d^2Y/dt^2=-Y/(2|Y|^3)$。径向碰撞方向为零测集。先取硬截断 $D>e$，$0<e<1$，记
$$
I_e=\frac12\int_{-1}^1dm\int_{D>e}\frac{dt}{t^2 D}.
$$

### 3.1　把随角度移动的积分边界展平

改用 $w'=D/u^2$，下面两段略去撇号。定义 $z$ 使 $4/u^2=1+w^2+2wz$。固定 $w$ 时，$-1\le m\le1$ 等价于 $2/(1+w)\le u\le2/|1-w|$，即 $-1\le z\le1$。由 $m=u(w^2-1)/4-1/u$ 得固定 $u$ 时 $\partial m/\partial w=uw/2$，固定 $w$ 时 $|\partial u/\partial z|=wu^3/4$。代入得到
$$
I_e=\int_{-1}^1\int_{w_-}^{w_+} F(w,z)\,dw\,dz,\qquad
F=\frac{9w((1+w^2)^2-4w^2z^2)}{32(1+3w^2)^2}.
$$
令 $W=4/e$，$w_\pm$ 是 $w+1/w=W-2z$ 的两根，按大小排列。先在 $0<w<W$ 积分。因 $\int_{-1}^1 F(w,z)dz=w/16+w/(2(1+3w^2)^2)$，矩形积分为
$$
\frac{W^2}{32}+\frac1{12}\left(1-\frac1{1+3W^2}\right).
$$

下端 $w_-=O(W^{-1})$，删去的积分为 $O(W^{-2})$。上端一致满足 $w_+=W-2z-W^{-1}+O(W^{-2})$，且 $F=w/32+O(1/w)$。由于移动距离有界，上端修正为
$$
\int_{-1}^1\frac{w_+^2-W^2}{64}\,dz
=\frac1{64}\int_{-1}^1(4z^2-2)\,dz+o(1)=-\frac1{48}+o(1).
$$
一次项关于 $z$ 为奇函数。自由项为 $W^2/32=1/(2e^2)$，故
$$
\lim_{e\downarrow0}\left(I_e-\frac1{2e^2}\right)=\frac1{12}-\frac1{48}=\frac1{16}.
$$
光滑远处截断是硬截断 $e=a\delta/r$ 对概率权 $-\zeta'(a)\,da$ 的平均，$1\le a\le2$。因此同一个常数适用于 (K3)，没有额外边界项。

### 3.2　还原量纲

远处项等于 $k^2/(32\pi^3r^2)=|g|^2/(8\pi^3k^2)$。加上 (K2)，代入 $|g|=r^{-2}$、$k^2=2/r$，得到
$$
\frac{|g|^2}{\pi^3k^2}\left(\frac1{48}+\frac18\right)=\frac7{96\pi^3 r^3}.
$$
乘起点权并积分得到 (K1)。近、远两部分分别依赖同一个距离变量，只有合并后的结果用于 B2 的逐环求和。
