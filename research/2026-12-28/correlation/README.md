# 中性原子关联能的对数阶上界

**Jiangjie Qiu，2026 年 12 月 28 日，研究工作稿。** 数学结果待独立审读。OpenAI Codex 协助推导、编程、核算及排版。

[英文论文 PDF](Correlation-in-Neutral-Atoms.pdf) · [LaTeX 源文件](Correlation-in-Neutral-Atoms.tex) · [复算脚本](check_correlation.py) · [尺度表](correlation.csv) · [记录](correlation.log)

## 进展

在点核、非相对论、两种自旋和严格 $N=Z$ 的设定中，记 $E_Z$ 为真实基态能量，$E_{\rm HF}$ 为全体 Slater 行列式上的能量下确界，$\mathcal F$ 为只保留直接库仑能的约化 Hartree–Fock 泛函。对任意真实基态系综的一体矩阵 $G_{\rm ph}$，本稿定理 1 推导出

$$
0\le E_{\rm HF}-E_Z\lesssim Z(1+\log Z),\qquad
0\le\mathcal F(G_{\rm ph})-\min\mathcal F\lesssim Z(1+\log Z).
$$

固定其自旋求和密度 $n$，令 $T_s[n]$ 为最小动能，$W_*(n)$ 为动能极小之后的最小排斥能，$W_{\rm ph}$ 为真实基态排斥能。式 (5) 还给出 $0\le W_*(n)-W_{\rm ph}=T(G_{\rm ph})-T_s[n]-E_c[n]\lesssim Z(1+\log Z)$。动能差和关联能绝对值分别受控。无需球平均。

这一阶数改进了同系列早期的 $Z^{4/3-\delta}$ 上界。若 [12 月 20 日的独立下界稿](https://github.com/sunyrain/Large-Z-Exchange/blob/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/Correlation-Lower.tex) 成立，则 Hartree–Fock 与精确能量的差具有 $Z\log Z$ 阶。当前上界证明不使用该下界。**未算出关联能首项常数。**

## 对原交换问题意味着什么

给定系综 $\Gamma$，用它自己的矩阵 $G$、排斥能 $W_\Gamma$ 和直接能 $U[n_G]$ 定义 $\mathcal C_\Gamma=U[n_G]-W_\Gamma-\mathcal X(G)$，其中 $\mathcal X$ 是正 Fock 交换量。对于实物原子密度上的二步极小态，本稿给出 $0\le\mathcal C_\Gamma\lesssim Z\log Z$。转移全空间的 $17$ 系数仍需 $\mathcal C_\Gamma=o(Z\log Z)$。

定理 2 把这一问题和可审计的谱能分布联系起来。取约化自洽的一体算子 $H_*$，化学能原点置于费米能级，按式 (6) 取 $S_*(G)$。令 $X=Z^{1/3}$、$L=1+\log Z$，定义

$$
E_j(G)=\operatorname{Tr}|H_*|\mathbf 1_{\{2^jX^3<|H_*|\le 2^{j+1}X^3\}}S_*(G),
\qquad 0\le j\le\lfloor\log_2X\rfloor.
$$

若 $\sum_j\sqrt{E_j(G)}=o(X^{3/2}L)$，则 $\mathcal C_\Gamma$ 的正部是 $o(ZL)$。反过来，若 $\mathcal C_\Gamma\ge cZL$，则至少 $c_1 L$ 个频带各自有 $E_j\ge c_2 Z$。例如能量集中于 $o(L)$ 个频带且余带总能为 $o(ZL)$ 时可排除对数阶正部。**尚未证明二步极小态满足集中条件。** 全相互作用基态与二步极小态的谱能分布不必一致。

## 建议审读路线

| 位置 | 核验要点 |
| --- | --- |
| 第 2 节 | 从前稿 Interacting-Atomic-Density 的粗能量界、端点、局部谱窗和 Fock 差估计出发。核内用 12 月 25 日的窄窗引理，先移去化学位移再放宽谱窗。 |
| 式 (25)–(28) | 真实矩阵不必和参考算子对易。只在填满的核心投影处展开平方，保留通过中窗的线性项。小球计数必须另外抵消未填块的平方。 |
| 式 (29)–(33) | 每次跃迁先选较大能量一端支付超额。两次跃迁再按较大能量排序，第二次跃迁只需较窄的谱范围。换序时式 (31) 的对易子不可丢弃。 |
| 式 (35)–(39) | 关键积分 $\int t^{-1/2}\min(1,\ell/(s_i t))\,dt\le4\sqrt{\ell/s_i}$ 抵消另一端的 $\sqrt{s_i}$。对能带求和仅付一次 Cauchy–Schwarz。 |
| 式 (41)–(44) | 先选截点参数，再选核区常数，最后放大 $Z$。平方剩余项的系数可任意小，再用固定粒子数舍入的变分上界完成吸收。 |
| 式 (45)–(49) | 核对中间窗包含连续谱时的局域迹、覆盖核的大球、固定 TF 区间的两次截断及最后的物理能带换算。 |

前期依赖及其数学审读状态列于英文第 2 节和文献表。上界与能带必要条件都不预设混合态可由某个局部势精确表示，也不借用原稿二步有序对的结论。

## 独立复算

将六个文件放在可写目录，使用 Python 3.10 以上版本和 NumPy 运行

    python check_correlation.py

脚本无需网络或输入文件，会覆盖当前目录的 correlation.csv 和 correlation.log。采用 8 或 10 个复模式的完整固定粒子数空间，测试纯态和三列纯化混态，合计 24 组。最大恒等式误差约 $2.23\times10^{-16}$，漏掉换序对易子的向量误差最大约 $0.03368$。另有 11 个有理数幂次检查和 7 个尺度积分实验。末位浮点值可随平台变化。有限维检查不验证连续谱或原子渐近系数。

使用 XeLaTeX 编译论文，执行下列命令至引用稳定，本次为三遍。

    xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Correlation-in-Neutral-Atoms.tex
