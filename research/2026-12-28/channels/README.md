# 五电子原子赤道上的两个离子通道

Jiangjie Qiu，2026 年 12 月 28 日。英文研究预印本，尚待独立数学审查。OpenAI Codex 协助推导、编程、有限核验和排版。

[英文稿 PDF](Two-Ionic-Channels-at-the-Equator.pdf) · [独立 TeX 源码](Two-Ionic-Channels-at-the-Equator.tex) · [复算脚本](check_channels.py) · [常数区间](channels.csv) · [运行记录](channels.log)

## 这次解决了什么

对大核电荷 \(Z\) 的五电子相互作用原子，取基态项的实 \(p_3\) 分量和自旋投影 \(1/2\)。令 \(A,B\) 表示轴上和赤道密度，\(\beta=B/A\)。下文以 \(r=Zr_{\rm phys}\) 记核坐标半径，\(\lambda=1/Z\)，能量除以 \(Z^2\)。

在 \(Z\to\infty\)、\(r/Z\to\infty\) 的任意联合极限，定理 1 给出总量的相对渐近式

\[
\beta(r)=\left[C_B(G_{\rm e}/G)^2+C_{\rm s}/(\lambda^2 r^8)\right](1+o(1)).
\]

第一项来自自旋一的离子三重态。第二项来自自旋零的离子单重态，经偶极和角向耦合产生。\(G_{\rm e},G\) 用两个真实离子能级定义，见式 (3)。\(C_B\approx1.48499906\)，\(C_{\rm s}\approx55224.95502\)。余项相对两项之和控制，较小一项单独的相对精度可以较差。

- 当 \(r=(Z/d)(3\log Z+4\log\log Z+t)\) 时，\(Z^6(\log Z)^8\beta\) 趋于 \(C_Be^{-2t}+C_{\rm s}(d/3)^8\)。其中 \(d\approx0.1297392871\)。两项极限值相等时 \(t\approx7.3014844240\)。
- 前稿在较早的 \(r=(Z/d)(\log Z+\log\log Z+t)\) 得到 \(r^2\beta\) 的有限正极限。这里确定了更大半径上主导密度的物理机制何时改变。
- 在共同外区，式 (6) 给出不依赖 \(Z\) 的双侧界和 \(|(\log\beta)'|\le C\log r/r\)。第 8 节另算出 \(r/Z\) 有界时六组离子通道的角向权重及密度曲率首项，覆盖混合轨道矩阵的任意秩。

## 证明的关键检查点

1. 第 2–4 节调用[电离阈值与氢极限稿](https://github.com/sunyrain/Large-Z-Exchange/tree/a6cf1b783e7a22f6596a40e84810db98dc5e9f69/research/2026-12-28/essential)第 4–6 节的离子全低壳投影和径向估计。库仑算符保持离子自旋，最低单重态不会直接向三重态提供源项。这使三重态的首项能够延伸到任意大半径。
2. 第 5 节高能子空间的切向导数估计会损失一个 \(r\)。式 (25) 单独减掉高能部分的下一阶系数，使角导数仍满足式 (23)。
3. 第 6 节用横向投影消掉径向源项，式 (26) 的交换子保留正确的因子 2。以缩放后的约化逆算符 \(K\) 处理闭合的离子间隙，式 (30) 由偶极矩 \(-3\) 和单重态投影的相对符号确定。
4. 第 7 节按正交自旋通道相加。第 8 节的式 (32)–(37) 列明六组能量、角向强度与其衰减加权平均。该部分只计算 \(\Delta\sqrt n/(2\sqrt n)\)，求 Kohn–Sham 势还需要控制轨道项。

[Friesecke–Goddard 的原子谱工作](https://arxiv.org/abs/0807.0628)提供氢壳分裂和基态极限。固定电荷的[赤道展开及相关工作稿](https://github.com/sunyrain/Large-Z-Exchange/tree/5d7dce3145416e1a2fa444ffe6e78e40bbba8686/research/2026-12-28)用于比较。这里没有把依赖 \(Z\) 的固定电荷尾项直接用于联合极限。结论没有指定数值核电荷门槛，也没有处理 \(N=Z\) 的中性大原子。

## 独立复算

仅需 Python 3.10 或更高版本的标准库。脚本会在其自身所在目录生成或覆盖 `channels.csv` 和 `channels.log`。

```text
python -I -B check_channels.py
```

脚本以有理数重算 28 维离子矩阵和五电子空间的 3 个相关列。六组角向强度在 90 个决定全部多项式系数的插值节点上检验。平方根用整数平方根做外包，对数经归约后用反双曲正切级数并控制余项。上述有限计算不代替解析估计。

用 XeLaTeX 连续运行下列命令三次，直到交叉引用稳定。无需外部图片、参考文献库或其它源文件。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Two-Ionic-Channels-at-the-Equator.tex
```
