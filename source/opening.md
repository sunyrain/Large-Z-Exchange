```{=latex}
\pdfbookmark[1]{中性大原子的球对称基态密度与交换修正}{title}
\thispagestyle{plain}
\begin{center}
{\LARGE\bfseries 中性大原子的球对称基态密度与交换修正\par}
\vspace{7pt}
{\large 邱江杰\par}
{\small 清华大学化学工程系\par}
{\small 2026 年 12 月 15 日\quad\ensuremath{\cdot}\quad \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}\par}
\end{center}
\begingroup\small
```

`\noindent\textbf{摘要。}\enspace{}`{=latex}我们研究非相对论中性原子的精确系综交换能与局域密度近似在同一密度上的差。对所有球对称的基态系综密度，本文推导出一致的 $Z\ln Z$ 渐近式。以 $Z\ln Z/(108\pi^2)$ 为单位，正交换幅度的修正由库仑内区的 $21$ 和屏蔽区的 $-4$ 相加得到。证明的关键是控制两次替换。第一次从 Thomas–Fermi 势的谱投影转到同密度动能极小矩阵，第二次从一体交换转到系综约束搜索的右导数。

```{=latex}
\par\endgroup
```

## 原子与基态密度

取 Hartree 原子单位。$Z$ 个自旋 $1/2$ 的电子在电荷为 $Z$ 的固定点核附近运动。在反对称 $Z$ 电子空间上令
$$
\mathscr H_Z=T-\sum_i Z/|x_i|+W_{ee},\qquad
T=-\tfrac12\sum_i\Delta_i,\qquad W_{ee}=\sum_{i<j}|x_i-x_j|^{-1}.
$$
记 $\Pi_Z$ 为基态空间的正交投影。下文的系综 $\Gamma$ 均为这一粒子数空间上迹为 1 的正算子，$\rho_\Gamma$ 是自旋求和的电子密度。用归一化 Haar 测度定义
$$
 \bar\rho(x)=\int_{SO(3)}\rho(R^{-1}x)\,dR,\qquad
 \mathcal N_Z=\{\rho_\Gamma:\Gamma=\Pi_Z\Gamma\Pi_Z,\ \rho_\Gamma=\bar\rho_\Gamma\}.
$$
由 [Zhislin 束缚定理和 HVZ 定理](https://www.nielsbenedikter.de/advmaphys2/maxionisation.pdf#page=3)，$0<\operatorname{Tr}\Pi_Z<\infty$。由于 $\Pi_Z$ 与空间旋转对易，$\Pi_Z/\operatorname{Tr}\Pi_Z$ 对每个 $Z$ 都给出一个例子。更一般地，$\mathcal N_Z$ 恰由所有基态系综密度的球平均组成。旋转平均保持基态空间，也保持已经球对称的密度。因而无须挑选闭壳层子列。

## 同一密度上的交换修正

对 $n\in\mathcal N_Z$ 定义
$$
\begin{aligned}
 F_\lambda[n]&=\inf_{\Gamma\mapsto n}\operatorname{Tr}[(T+\lambda W_{ee})\Gamma],
 &U[n]&=\frac12\iint\frac{n(x)n(y)}{|x-y|}\,dx\,dy,\\
 E_x[n]&=F'_{0+}[n]-U[n],
 &E_x^{\rm LDA}[n]&=-L[n]=-\frac34(3/\pi)^{1/3}\int n^{4/3}.
\end{aligned}
$$
这里先选定一个球对称密度，再对它计算两项交换能。约束搜索遍历具有这一密度的全部 $Z$ 电子系综。先在固定 $Z,n$ 下取右导数，再让 $Z$ 沿整数趋于无穷。

**主定理。** 在上述约定下，
$$
 \boxed{\displaystyle
 \lim_{Z\to\infty}\ \sup_{n\in\mathcal N_Z}
 \left|\frac{E_x[n]-E_x^{\rm LDA}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0 .}
 \tag{I}
$$
[Argaman 等，式 (19)](https://dft.uci.edu/pubs/ARCB22.pdf#page=5) 从 Bohr 原子外推的猜想对应 $27/(108\pi^2)$ 的正幅度。以中性 Thomas–Fermi（TF）轮廓上的二阶梯度展开 $10/(108\pi^2)$ 为基准，式 (I) 给出的比值为 $17/10$，猜想给出 $27/10$。

# 三个可单独检验的命题

任取 $n=n_Z\in\mathcal N_Z$。令 $Q$ 是中性 TF 势的一体负能投影，计入两种自旋，$q$ 为它的密度。令 $\gamma$ 为密度 $n$ 下达到最小动能及相应最小排斥期望的系综的一体矩阵，经空间旋转、自旋旋转和复共轭平均。其存在性见 S。用正号表示 Fock 交换幅度，
$$
 X[P]=\frac12\iint\frac{\|P(x,y)\|_{\rm HS}^2}{|x-y|}\,dx\,dy,\qquad
 \mathcal D(P)=X[P]-L[\rho_P].
$$
这里的核范数只对自旋指标求和。置 $\mathcal C_A=-E_x[n]-X[\gamma]$。恒等式
$$
\boxed{\displaystyle
 -E_x[n]-L[n]
 =\underbrace{\mathcal D(Q)}_{\text{屏蔽模型}}
 +\underbrace{\mathcal D(\gamma)-\mathcal D(Q)}_{\text{一体矩阵替换}}
 +\underbrace{\mathcal C_A}_{\text{系综修正}}}
\tag{II}
$$
规定了每一步的比较对象。尤其是 $Q$ 的秩可以与 $Z$ 有差别，计算 $\mathcal D(Q)$ 时两项都使用 $Q$ 自己的密度。

**屏蔽模型，B1 至 B3。** 以第一个电子的位置分配交换积分。在 TF 长度单位下令 $h=Z^{-1/3}$，库仑内环每个倍程产生相同的有限贡献。固定屏蔽区的对数项则正比于势的 Laplace 算子。回到物理单位，这两部分给出
$$
\lim_{Z\to\infty}\frac{\mathcal D(Q)}{Z\ln Z}
=\frac13\left(\frac7{12\pi^2}-\frac1{9\pi^2}\right)
=\frac{17}{108\pi^2}.\tag{B}
$$
分项大小与空间分配约定有关，只有总和进入主命题。

**一体矩阵替换，E、O、Y、W、L。** E 给出全局能量比较。O 用带权变分把这一比较延伸到外环，Y 控制远尾。W 估计交换与密度的二次余项，L 证明费米面上的一阶抵消。由此得到
$\mathcal D(\gamma)-\mathcal D(Q)=o(Z\ln Z)$，见式 (T)。

**系综修正，S、R、P、J、M、G。** S 确定右导数，R 由定密度变分得到共同径向势，并将精确交换与一体交换的差限制在部分占据壳层。P 从径向动能恢复势差。J 利用不同角动量共用同一径向势的事实，M 控制这些轨道的局部总质量，G 得到 $\mathcal C_A=o(Z\ln Z)$。最后将 (B)、(T)、(G) 代入 (II)。

**阅读顺序。** S 到 G 负责证明两次替换对主项没有影响。若只关心系数，可以先读 B1、B2 第 1 至 5 节与 B3，再回到 B2 第 6、7 节。两条推导共用 E 的局部谱引理、W 的窄窗引理 (V) 和 B1 的短时估计。纯数字式号按所在章引用。
