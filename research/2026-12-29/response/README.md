# 五电子行列式代价的一致响应公式

Jiangjie Qiu，2026 年 12 月 29 日。英文预印工作稿，数学审读待定。OpenAI Codex 协助推导、编程、核验和排版。

[英文稿 PDF](A-Uniform-Response-Formula-for-the-Determinant-Penalty.pdf) · [TeX 源文](A-Uniform-Response-Formula-for-the-Determinant-Penalty.tex) · [独立核验脚本](check_response.py) · [复算日志](response.log) · [系数区间表](response.csv)

## 为什么需要这一稿

固定五电子高核电荷原子的任一基态系综总空间密度，先最小化动能。核尺度下，在动能极小集合中最小化排斥得到 $W_{\rm s}$。要求系综是任意复自旋行列式的概率混合则得到 $W_{\rm C}$。只固定混合的总密度。前稿证明物理代价 $Z(W_{\rm C}-W_{\rm s})=\kappa Z+O(1)$，其中 $\kappa\simeq0.009142679171325$。

本稿定理 1 的式 (11) 把实际轨道和占据数作为输入，物理单位的剩余误差降到 $O(Z^{-1})$，对所有密度参数一致，包含退化、秩一和随 $Z$ 变秩。主要计算分成三部分。

- 式 (8) 用实际活跃轨道的直接、交换积分给出轴向值。两种搜索的核层项完全抵消。这一部分与 $s$ 占据的一次修正合在一起。
- 式 (9) 仅用三个系数 $J_{ii}+J_{jj}-2J_{ij}-4K_{ij}$ 构成一个三阶实对称半正定优化。可行矩阵要逐项非负，行和为密度参数的特征值。至多三个方向平方向量就能实现最优值。
- 设 $\delta=(\max_i m_i-1)_+$，其中 $m_i$ 为三个实际 $p$ 占据数。一次修正另含 $(\tau_*-\nu_*)\delta$。$\nu_*$ 来自无行列式限制的第二步极小化。行列式的普适斜率 $\tau_*$ 由式 (6) 的固定维数变分给定。第 6–7 节证明 $0.001\le\tau_*<0.073888185008<\nu_*$，故系数严格为负。直接双占据给出的约 $0.073967304248$ 已被显式切向试探曲线严格改进。

第 4–5 节分别处理变分下确界能否由单个投影达到。对不能达到的情形，正负两个切向试探点抵消奇次余量。反射分解控制下界，避免平方根损失。定理 2 允许最优混合本身不对称，将活跃标签下轨道角动量**期望向量的二阶矩**误差降到 $O(Z^{-1})$。此结论还适用于物理排斥超额 $O(Z^{-1})$ 的可行混合。未估计实际无界角动量算子的平方期望。

## 输入和未解决部分

- [Spectrum](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/spectrum) 定理 1–2、第 9 节及 [Pairs](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/pairs) 第 1–4 节提供有限维化与真实轨道、占据数收敛。Pairs 第 7 节给出 $W_{\rm s}$ 的带单侧项展开。
- [Determinants](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/determinants) 定理 2 和第 5–14 节提供参考支撑线、复类二次稳定性和自旋缺陷估计。本稿可以独立于同期的支持数分类稿阅读。
- 尚未确定 $\tau_*$ 的精确数值。表中的 `tau_trial` 只给上界。真实有限电荷原子的 $\delta$ 是否可能严格为正也未确定。若 $\delta=0$，式 (11) 不需要该普适斜率。轨道和占据的一阶极限未另行求出，故尚未得到只依赖密度参数的固定常数次项。此处始终为五电子问题，未推导中性原子的交换系数。

## 独立复算

Python 3.10 以上，只用标准库。脚本能单独复制到空目录运行，在脚本所在目录重写系数 CSV 与日志。

```sh
python -I -B check_response.py
```

用整数端点在 $10^{-40}$ 尺度向外舍入，参考方程二分 66 次。用反对称积分余子式直接构造活跃矩阵，在 21 个独立系数方向核对 336 次角向公式及 63 次能差。独立核对 Hessian 的 5 个对角和 26 个混合系数，包括零系数和复共轭选择。所有复数比较的残差区间含零且宽度小于 $10^{-19}$。数值检查不代替连续变分证明与前稿谱输入。

使用带 Latin Modern、AMS、hyperref 和 microtype 的 pdfLaTeX 编译至引用稳定。本版已三遍编译，检查了全部 12 页。

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error A-Uniform-Response-Formula-for-the-Determinant-Penalty.tex
```
