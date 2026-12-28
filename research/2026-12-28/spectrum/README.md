# 五电子原子的 Kohn–Sham 占据谱

Jiangjie Qiu，2026 年 12 月 28 日。英文工作预印本，尚待独立数学审读。OpenAI Codex 协助推导、编程、有限核验和排版。

[英文稿 PDF](The-Occupied-Kohn-Sham-Spectrum-of-Five-Electron-Atoms.pdf) · [LaTeX 源文](The-Occupied-Kohn-Sham-Spectrum-of-Five-Electron-Atoms.tex) · [核验程序](check_spectrum.py) · [行列式混合表](spectrum.csv) · [运行摘要](spectrum.log)

## 谱隙究竟在哪里

取充分大的整数核电荷 $Z$、五个电子和两种自旋，给定相互作用基态项中任意系综的自旋求和密度。在主轴坐标下，

$$
 n(r\omega)=A(r)q(\omega)+B(r)(1-q(\omega)),\qquad
 q=\omega^T D\omega,\qquad D=\operatorname{diag}(d_1,d_2,d_3),\quad d_i\ge0,\quad \sum_i d_i=1 .
$$

取缩放坐标 $x=Zx_{\mathrm{phys}}$，能量除以 $Z^2$，把分数占据能级定为零。定理 1 证明，在整个矩阵参数域上，标量 Kohn–Sham 空间算子恰有一个简单负能级 $-3/8+O(1/Z)$ 和四个零能轨道。其余谱都在某个固定的 $\eta>0$ 之上。这个 $\eta$ 对所有充分大的 $Z$ 及全部 $D$ 一致。计入自旋后，第五和第六个单电子能级都在零点。正隙位于整个零能子空间之上。

$D$ 退秩时，采用由紧支撑光滑函数出发的 Friedrichs 实现。定理没有假设边界势属于普通势空间，也没有假设外区势在所有方向一致趋于常数。轨道趋向 $1s,2s,2p_1,2p_2,2p_3$ 的误差在全空间 $H^1$ 和固定球 $H^2$ 中均为 $O(1/Z)$。势趋向 $-1/r+1/8$ 的误差在固定球 $L^2$ 中也是 $O(1/Z)$。

## 从谱到同密度搜索

定理 2 给出所有动能极小态共有的实空间矩阵 $P=\tfrac12\operatorname{Re}\operatorname{Tr}_{\mathrm{spin}}G$。核心占据为一。其余四条占据线满足

$$
 \theta_s=1-\gamma+O(Z^{-1}),\qquad
 \theta_i=\frac{\gamma+(1-\gamma)d_i}{2}+O(Z^{-1}),\qquad
 0.0271583383187019<\gamma<0.0271583383187020 .
$$

完整复自旋矩阵和多体系综可以有额外自由度。由此固定密度下，先极小化动能、再极小化排斥能的第二步可在 $\binom83=56$ 维空间中精确进行。式 (35) 保留四条轨道的实自旋迹矩阵约束，粒子数为三个外层电子加一对核心电子。

定理 7 证明，任何同密度系综只要动能超额为 $\delta\le1$，就可找到**某个同密度的第一步极小系综**，使系综迹范数差和自旋求和有序对密度在权 $1+|x-y|^{-1}$ 下的 $L^1$ 差均为 $O(\sqrt\delta)$。这里没有指定第二步极小态。推论 8 得到一致的弱耦合二次余项。回到物理单位，在真实耦合处，动能差和排斥能差各为 $O(1)$。

## 证明中值得独立审读的部分

1. 第 4 节从实际物理密度不等式 $\Delta n\ge4(E_4-E_5-1/r)n$ 出发。令 $\tau=q(1-q)$，得到径向对数导数上界 $-k_0-1/r+C/(r^2\tau)$。这里只需电离能下界。
2. 第 5 节使用 $1+(\tau+\epsilon)^{3/4}+K\tau/(1+r\tau)$，使径向修正的导数在 $\tau=0$ 上消失。由此在六个锥区上分别得到一个正奇轨道的平方与物理密度可比。
3. 第 6 节按 $r^2\tau$ 划分区域。大值区径向分部积分，小值区球面分部积分，合成统一的密度加权 Poincaré 不等式，再用正解变换得到外区正下界。
4. 第 7 至 8 节把外区下界与固定球上的氢极限拼接，证明总维数至多五。氢壳层占据给出反向维数下界。四个零能轨道的十个实乘积线性无关，从而确定实自旋平均矩阵。

## 复算

在可写空目录内放入 `check_spectrum.py`，使用 Python 3.10 或更高版本的标准库运行

```text
python check_spectrum.py
```

程序重建 `spectrum.csv` 与 `spectrum.log`。它在 900 组有理参数上从笛卡尔坐标重新计算角向与径向导数，逐一核对 2700 个完整比较函数的微分恒等式。另对 91 个矩阵参数，按区间长度选出恰含三个自旋轨道的行列式混合，检查八个边际占据数。脚本还以整数开方包围 $\gamma$。有限检验不计算 $Z_0$ 或 $\eta$ 的数值。

将英文源文单独放入可写目录，以 XeLaTeX 运行下列命令三次，直至引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error The-Occupied-Kohn-Sham-Spectrum-of-Five-Electron-Atoms.tex
```

本地复编共 13 页，最终日志无未解析引用或版心溢出警告。

## 依据与边界

[Friesecke–Goddard 的定理 3.1、7.1 与表 2、15](https://arxiv.org/abs/0807.0628) 给出高电荷极限和有限库仑矩阵的最低项。[原子局部势构造稿](https://github.com/sunyrain/Large-Z-Exchange/tree/5d7dce3145416e1a2fa444ffe6e78e40bbba8686/research/2026-12-28) 的定理 3、引理 4、6 与第 5 节给出局部反演、填充和梯度界。[五电子基态项分类稿](https://github.com/sunyrain/Large-Z-Exchange/tree/2b01be4fb62c17b6e639444107bec003580bd437/research/2026-12-28/rank) 提供矩阵参数化与严格正性。[Kaplan 等的附录 A](https://arxiv.org/abs/2007.01917) 讨论固定电子数下纯态关联能的一次项消失。本文的能量口径采用同密度系综的二步搜索。本文没有给出中性硼的电荷阈值，也不推导中性大原子的对数交换系数。
