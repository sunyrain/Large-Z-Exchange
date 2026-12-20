# 核区连通四点函数的一阶响应

2026 年 12 月 20 日 · [英文稿](output/pdf/Connected-Pairs.pdf) · [TeX](Connected-Pairs.tex) · [有限检查](check_connected.py) · [Lean](ConnectedPairs.lean)

## 结论

取核坐标 $x=Zx_{\rm ph}$。两体矩阵 $\Gamma_Z$ 用归一化外积，迹为 $\binom Z2$。令

$$
 C_Z=\Gamma_Z-(G_Z\otimes G_Z)|_{\wedge^2},\qquad
 H=-\Delta/2-|x|^{-1},\quad \Pi=\mathbf1_{H<0},\quad J=1-\Pi .
$$

被减去的一体矩阵 $G_Z$ 来自实际相互作用基态，已包含完整屏蔽效应。对任意固定的紧支撑光滑自旋轨道 $f,g,h,k$，稿件提出

$$
 Z\langle f\wedge g,C_Z(h\wedge k)\rangle
 \longrightarrow -\langle f\wedge g,(T+T^*)(h\wedge k)\rangle ,
$$

$$
 T=\int_0^\infty (e^{-tH}J)^{\otimes2}
 \frac1{|x-y|}(e^{tH}\Pi)^{\otimes2}\,dt.
$$

右端在任意正半径开球内都能由合适测试探测到。因此局域真态到**任何规范不变准自由态**的迹距离至少为 $c_B/Z$。这个矩阵元结论不包含在电子重合点取值的断言，也未给出整个迹距离的一阶上界。

## 复核重点

1. **§2 激发串。** 负能轨道的产生与正能轨道的湮灭都消去理想氢基态。令 $w=Z^{-2/3}$，在真实基态上，单个、两个与三个此类场的作用范数依次为 $O(\sqrt w)$、$O(w(1+|\log w|))$、$o(w)$。第三个小阶必不可少。证明先剔除靠近零的窄带，再对固定离零轨道用[增长窗口稿](Windows-Review.zh-CN.md)的减均值场及 $v_Z-v_Z(0)$ 逐点小阶。
2. **§3 精确消去一体项。** 用同一协方差的准自由态做比较。反对易产生的低阶收缩完全相同，含产生和湮灭两类激发场的四次项均为 $o(Z^{-1})$。只剩全湮灭项和它的伴随。
3. **§4 纯四次项。** 沿 $e^{-t|H|}$ 对四条轨道同时衰减，利用基态平稳性。两个物理湮灭与相互作用的嵌套反对易留下库仑双湮灭项。其算子范数粗估有 $\sqrt Z$ 损失，直接在矩阵元中把库仑核拆成相对坐标的可积项和有限测度的 Fourier 变换，得到统一可积的时间控制。
4. **§5 非零性。** 对极限形式与自由两体算子取交换子，消去时间积分。让两条相反自旋输出轨道在球内同一点附近收缩，直接项保留逆距离奇性，其余项有界。这也解释了[固定氢轨道稿](Deep-Review.zh-CN.md)中双空穴概率为何具有 $Z^{-2}$ 级别。

## 测试

```sh
python -B research/check_connected.py
cd lean
lake env lean --trust=0 -DwarningAsError=true ../research/ConnectedPairs.lean
```

有限外积模型检查 1,600 个相互作用反对易式和 675 个一阶响应矩阵元，包括 88 个非零的一体乘积项和 48 个非零连通跃迁。Lean 检查 10 个有限命题。上述计算不代替无限维论证，稿件仍需独立审查。
