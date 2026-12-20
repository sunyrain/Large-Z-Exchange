# 核点奇性分离和占据数计数的显式幂次

英文稿见 [Cusp-Count.tex](Cusp-Count.tex)。本文沿用 [Implicit-Count](Implicit-Count.tex) 的核坐标、固定核球和两组自旋约定。多体与谱估计仍需独立审读。

## 结果

令 \(2w\log w=\log Z\)，\(L=\log w\)，\(\sigma=w^{-1}\log(t/w^4)\)。用 [Implicit-Count](Implicit-Count.tex) 的角向隐式根、占据质量 \(S_{L,\sigma}\) 和接触体积 \(\mathcal N_{L,\sigma}\)。在 \(t\ge t_0>0,\ \sigma\le L/4\) 下，

\[
 \frac{6}{dw^3}\#\{i:Zw^4\sqrt{\lambda_i(C_d)}>t\}
       =S_{L,\sigma}+O_R(w^{-1}),
\]
\[
 \frac{6}{dw^3}\#\{i:Zw^4\sqrt{\lambda_i(G_d)}>t\}
       =\mathcal N_{L,\sigma}(t)+O_{R,t_0}(w^{-3/17}).
\]

第二式对所有基态系综一致。若 \(t\ge w^4\)，其误差可改为 \(O_R(w^{-1})\)。半径固定，未主张 \(3/17\) 最优。

对单个指标，令 \(W=(6i/d)^{1/3}\)，\(l=\log W\)，以 \(S_{l,\beta_i}=1\) 定义 \(\beta_i\)。写 \(\langle f\rangle=2\int_0^1 af(a)\,da\)，\(H_R=\langle B_R\rangle\)。则
\[
 \log \sqrt{\lambda_i(C_d)}=-2W\log W+\beta_i W+O_R(\log W),\qquad
 \beta_i=H_R+\frac{\langle B_R^2\rangle-H_R^2}{\log W}
                 +O_R((\log W)^{-2}).
\]
在 \(s_i=6i/(d w^3)\)、\(S_{L,0}-s_i\to0\)、\(w(S_{L,0}-s_i)\to+\infty\) 下，真实谱也满足上式首个等式。此时 \(\log(Zw^4\sqrt{\lambda_i(G_d)})\sim (2/3)wL(S_{L,0}-s_i)\)。不能从对数精度推断相邻能级间距。

## 关键论证

1. 局部 \(H^2\) 列 \(f\) 满足 \((f-f(0))/|x|\in H^1\)。先逐射线用一维 Hardy，再对一次导数用三维 Hardy。若 \(Hf\in H^1\)，则 \(f-e^{-|x|}f(0)\in H^3\)。这个步骤给出了低通列在核点附近有界的一次导数，允许在剩余变量积分之前取空间上确界。

2. 设 \(\mathcal L\ge0\) 为其余变量的算子。若定点源为 \(F(x)\otimes g\)，则 \((1-\Delta/2+\mathcal L)^{-1}(F\otimes g)\) 可以用 \(m^2\) 个简单张量逼近，误差至多 \(2^{-m}\|F\|_2\|g\|\)。对 \(1+\mathcal L\) 的谱变量分成 \(m\) 个二进制区间，在各自中点展开 \(m\) 项几何级数，高尾直接舍去。这里无需假设 \(\mathcal L g\) 存在。

3. 固定能量滤波的接触近似 \(U_f\) 取自 [Matched-Transition](Matched-Transition.tex)。对 \(q=Zv-C_0l\) 保留固定核点源 \(\xi(x)q(0)/|x|\)，其余的移动核差分仅需 \(O_R(Z^{-1/2}|h|^{1/2}+|h|)\)。冻结低通因子时，再扣除 \(\exp(-|x|)C_0(0)l(0)\) 这一个有限秩项。这样每个奇点附近三阶导数都至多留下可积平方的简单极点，得到
\[
                  s_j(U-U_f)\le C_R\big(j^{-3/2}+Z^{-1/2}j^{-4/3}\big).
\]
先用此估计替换高能映射，再对冻结后的算子取 Gram 矩阵。否则在乘法中会引入额外误差。

4. 原有占据空间 \(P_-\) 与角向截止多项式空间 \(\mathsf P\) 的 Hilbert–Schmidt 距离平方为 \(O_R(w^2)\)。取 \(J=\lceil w^{3-\delta}\rceil\)，则 \(s_{2J}(w^4M_p KD(P_--\mathsf P))=O_R(w^{-1/2+11\delta/6})\)。该项在 \(\delta=3/17\) 与计数误差平衡。其余有限指标损失更小。

5. 低频平面波在球内以多项式逼近的误差指数小，故低频截止可固定。高频端使用调制后 Parseval 求和，不花费整段频率体积。角向部分用旋转生成元估计 \(\sqrt{\mathcal C}\) 的波包误差，在角动量为零时仍有效。最后对联合选择误差和谱阈值误差分别取一次平方，所得波包误差为 \(O_R(w^{-1+4\delta})\)。

## 有限核验

- [check_cusp_count.py](check_cusp_count.py) 检查 2160 个有理数预解式算例、5 组离散调制晶格、18 组角动量矩阵、各误差幂次和二阶方差系数。
- [CuspCount.lean](CuspCount.lean) 经 Lean 4.24.0 零信任模式且警告视为错误通过，24 条公理日志通过项目审计。以上检查没有形式化 PDE、谱估计或多体极限。
