# 结论

在 B2 第 7 节的缩放下，$Z^{1/3}h^{-2}=Z$，$\ln(1/h)=(\ln Z)/3$。因此式 (K1) 与穿孔空间的通量给出 (B)。由 (T)、(G) 和 (II)，
$$
\begin{aligned}
 \frac{-E_x[n_Z]-L[n_Z]}{Z\ln Z}
 &=\frac{\mathcal D(Q)}{Z\ln Z}
 +\frac{\mathcal D(\gamma)-\mathcal D(Q)}{Z\ln Z}
 +\frac{\mathcal C_A}{Z\ln Z}\\
 &\longrightarrow \frac{21-4}{108\pi^2}+0+0 .
\end{aligned}
$$
这里 $n_Z\in\mathcal N_Z$ 的选择完全任意。E 和 O 的比较对每个基态系综成立，R 中固定 $Z$ 的定性正则性仅用于得到精确的变分恒等式。P 至 G 的渐近估计从谱超额重新取得所需的界。若 (I) 不成立，沿某个子列可选取误差有统一正下界的密度，其他 $Z$ 上取归一化基态投影的密度。对这条序列应用上式，与 $E_x^{\rm LDA}=-L$ 矛盾。

**与梯度展开的比较。** 在 $Z^{-1}\ll r\ll Z^{-1/3}$，TF 轮廓满足 $k_F\sim\sqrt{2Z/r}$、$\tau=k_F^3/(3\pi^2)$。取约化梯度 $s=|\nabla\tau|/(2k_F\tau)$，二阶梯度项的正幅度在此区的径向主项为
$$
 4\pi r^2 C_x\mu\tau^{4/3}s^2\,dr
 \sim \frac{9\mu Z}{8\pi^2}\frac{dr}{r},\qquad
 C_x=\tfrac34(3/\pi)^{1/3},\quad\mu=\frac{10}{81}.
$$
两个尺度之间有 $(2/3)\ln Z$ 的对数长度，给出 $3\mu/(4\pi^2)=10/(108\pi^2)$。这是以核尺度截断的 TF 参考系数。B3 的计算显示，库仑环有限项中只有 $1/7$ 来自短距离部分。其余部分要对完整的零能轨道积分。另有穿孔空间的屏蔽通量。仅凭核附近的局部梯度，无从读出这两项的和。

**大语言模型（LLM）使用说明。** OpenAI Codex 将全部 16 章从中文译成英文，并协助排版、编写说明、绘图、编写核验脚本与 Lean 证明，以及整理存档元数据。英文译文尚未经过独立复核。

## 主要参考文献

1. N. Argaman, J. Redd, A. C. Cancio, K. Burke. [Leading correction to the local density approximation for exchange in large-Z atoms](https://doi.org/10.1103/PhysRevLett.129.153001). Phys. Rev. Lett. **129**, 153001 (2022).

2. J. J. Redd, A. C. Cancio, N. Argaman, K. Burke. [Investigations of the exchange energy of neutral atoms in the large-Z limit](https://doi.org/10.1063/5.0179278). J. Chem. Phys. **160**, 044101 (2024).

3. V. Bach. [Accuracy of mean field approximations for atoms and molecules](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3). Commun. Math. Phys. **155**, 295–310 (1993).

4. V. Bach, H. K. Knörr, E. Menge. [Fermion correlation inequalities derived from G- and P-conditions](https://arxiv.org/abs/1203.3086). arXiv:1203.3086, Theorem 4.1.

5. C. Fefferman, L. Seco. [Aperiodicity of the Hamiltonian flow in the Thomas–Fermi potential](https://doi.org/10.4171/RMI/142). Rev. Mat. Iberoam. **9**, 409–551 (1993).

6. S. Fournais, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, T. Ø. Sørensen. [Analyticity of the density of electronic wavefunctions](https://arxiv.org/abs/math-ph/0211075). arXiv:math-ph/0211075. [Positivity and lower bounds to the decay of the atomic one-electron density](https://arxiv.org/abs/math-ph/0608022). arXiv:math-ph/0608022.

7. OpenAI. [Uniform excess charge for Coulomb molecules and the outer radius of neutral atoms](https://github.com/openai/math/tree/main/preprints/Uniform-excess-charge-for-Coulomb-molecules-and-the-outer-radius-of-neutral-atoms-September-24-2026). Preprint (2026), §3.
