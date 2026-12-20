# 接触谱边缘的小球临界层

英文稿见 [Displaced-Edge.tex](Displaced-Edge.tex)。用 [Implicit-Count](Implicit-Count.tex) 的角向根和 [Cusp-Count](Cusp-Count.tex) 的显式计数误差，另用 [Transition-Weyl](Transition-Weyl.tex) 与 [Spectral-Response](Spectral-Response.tex) 的氢密度估计。研究稿需独立审读。

## 三种幂次区间

令 \(2w\log w=\log Z\)，\(L=\log w\)，\(s_i=6i/(dw^3)\)，\(A_i=Zw^4\sqrt{\lambda_i(G_d)}\)。用 \(\rho_L\)、\(S_L=2\int_0^1a\rho_L(a)^3\,da\)、\(T_L=4\pi R^4p(0)/\rho_L(0)^4\) 表示前稿的隐式根、占据计数中心、核点对应阈值。在 \(\Delta_i=s_i-S_L\sim\gamma w^{-q}\)、\(\gamma>0\)、\(0<q<3/17\) 时，本文提出以下一致渐近式。

| 区间 | \(\log(A_i/T_L)\) 的等价量 |
|---|---|
| \(q<4R\) | \(-(\gamma/K_{R,q})^{1/4}w^{-q/4}\) |
| \(q=4R\) | \(-(6\sqrt3\,\gamma\sqrt R)^{1/4}w^{-R}(\log L/L)^{5/8}\) |
| \(q>4R\) | \(4(\pi R/4)^{R/2}w^{-R}/(\pi L)\) |

这里
\[
 K_{R,q}=\frac1{4\pi R^3}\int_0^1
             (2-q\sqrt{1-\mu^2}/(2R))^{-3}\,d\mu .
\]
当 \(q=0\) 此式恢复此前全部固定对数层中的系数。后两种幂次区间要求 \(R<3/68\)，这是由现有计数误差导出的充分范围，不能外推为原子的内在半径界。

## 最大点和过渡轮廓

角向系数的闭式为
\[
 B_R(a)=\log(R/2)+2+\log(v(a)/2)-a\log\tan(v(a)/2),\qquad
                     a=\sin v(a)/v(a).
\]
因此 \(B_R'(a)=-\log\tan(v(a)/2)\)。在核点一侧它有对数发散的导数，和氢密度 \(p(r)=p(0)(1-2r+O(r^2))\) 的斜率竞争。设
\[
 \tau=L+\log\rho_L(0)+1-\tfrac12B_R(0),\qquad
 h=\tfrac2\pi e^{-R\tau},\qquad
 \lambda=2h/\tau,\qquad D_L=h^4/(\sqrt R\,\tau^{3/2}).
\]
对固定频率方向 \(\theta\)，以 \(b=x\cdot\theta/R\)，\(a=|x\times\theta|/(R\sqrt{1-b^2})\) 为坐标。定义
\[
 g_L(a,b)=\log(p(r)/p(0))+2\log(1-b^2)-4\log(\rho_L(a)/\rho_L(0)).
\]
最大点位于 \(b=0\)、\(a\sim h\)，对应半径约 \(Rh\) 的圆，最大值 \(M_L\sim\lambda\)。这一结论描述相空间计数函数，不能据此认定真实电子密度或某个轨道在该圆上取最大值。

在 \(a=hx,\ b=h y/\sqrt{R\tau}\) 下，\(g_L/\lambda\to x(1-\log x)-y^2/(2x)\)。使用相空间测度的准确雅可比，阈值 \(T_L\exp(\lambda z)\) 的超额体积除以 \(D_L\) 收敛到
\[
 \mathfrak F(z)=\frac{4\sqrt2}\pi\int_0^\infty
                      x^{3/2}[x(1-\log x)-z]_+^{3/2}\,dx.
\]
当 \(e\downarrow0\)，\(\mathfrak F(1-e)\sim 3e^2\)。当 \(Q\to\infty\)，\(\mathfrak F(-Q)\sim (3\sqrt2/32)Q^4/(\log Q)^{5/2}\)。本文给出两端同时取极限的直接证明，靠近最大点时用准确的 \(M_L\) 定心。若 \(\Delta_i\to0\)、\(w^{3/17}\Delta_i\to\infty\)、\(\liminf\log(1/\Delta_i)/L\ge4R\)，则
\[
 M_L-\log(A_i/T_L)\sim
             \lambda\left(1-\mathfrak F^{-1}(\Delta_i/D_L)\right).
\]

## 核点阈值中更细的位置

保留缩放后轴向距离的平方根，可使紧区间的轮廓误差降到 \(O_R(h\tau)\)。核点处相应的中心为
\[
 Y_L^*=\rho_L(0)^3\frac{3e^4}{2\pi}
       \int_0^\infty e^{-4s}\sqrt{2s+s^2/(R\tau)}\,ds .
\]
当 \(4R<3/17\)，真实计数在 \(T_L\) 处为 \(S_L+D_L(Y_L^*+O_R(h\tau+w^{-3/17}/D_L))\)。括号内的误差小于任意固定的负对数幂。设 \(v=1/(16R)\)、\(t_*=B_R(0)+v\)，则
\[
 \frac{Y_L^*}{\mathfrak F(0)}
     =1+\frac{\gamma_0}{L}+\frac{\gamma_1}{L^2}+O_R(L^{-3}),
\quad
 \gamma_0=\frac32t_*>0,\qquad
 \gamma_1=\frac32(t_*^2-t_*-\tfrac94v^2)<0 .
\]
按 \(\Delta_i/D_L\) 分别最接近 \(\mathfrak F(0)\) 和 \(\mathfrak F(0)(1+\gamma_0/L)\) 选择整数指标，前一振幅严格高于 \(T_L\)，后一振幅严格低于 \(T_L\)。本稿未解析小于测量计数误差的全部区间，也没有相邻能级间距的结论。

## 有限检查

- [check_displaced.py](check_displaced.py) 用变元代换检验角向原始积分与闭式。6 组轴向参数下，二维差分积分与一维积分的最大差约 \(1.8\times10^{-15}\)。另对具有相同斜率的测试密度 \(p(r)/p(0)=e^{-2r}\) 求 3 组有限参数最大点，并用 SymPy 检查各系数。这些测试未涉及真实原子的数值求解。
- [DisplacedEdge.lean](DisplacedEdge.lean) 在 Lean 4.24.0 零信任模式及警告视为错误设置下通过，26 条公理日志通过项目检查。连续谱和多体估计尚未形式化。
