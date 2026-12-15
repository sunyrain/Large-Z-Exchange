# 中性大原子的球对称基态密度与交换修正

**Jiangjie Qiu**<br>
清华大学化学工程系 · 2026 年 12 月 15 日

[英文论文（59 页）](Large-Z-Exchange.pdf) · [English](README.md) · [论文源码](source/main.tex) · [复现指南](docs/README.md) · [Lean 证明](lean/README.md) · [引用](CITATION.cff) · [中文原稿](supplement/Large-Z-Exchange-CN.pdf)

下文页码和章节链接指向中文原稿。[英文稿](Large-Z-Exchange.pdf) 有独立的页码索引。

在大原子中，精确系综交换能与局域密度近似相差多少？本文在**同一个球对称基态密度**上比较两项交换能，提出 $Z\ln Z$ 项的系数为 **$-17/(108\pi^2)$**。第 1 页的主命题为

$$
\lim_{Z\to\infty}\sup_{n\in\mathcal N_Z}
\left|\frac{E_x[n]-E_x^{\mathrm{LDA}}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0.
$$

模型取 Hartree 原子单位，固定电荷为 $Z$ 的点核，考虑 $Z$ 个自旋为 $1/2$ 的非相对论电子。$Z$ 取遍正整数，密度类 $\mathcal N_Z$ 包含所有自旋求和后球对称的基态系综密度。任意基态系综密度的球平均都在此类中，无须挑选闭壳层子列。

固定 $Z$ 和 $n$，在密度为 $n$ 的全部 $Z$ 电子系综上对 $T+\lambda W_{ee}$ 的期望取下确界，记为 $F_\lambda[n]$。先求右导数，定义 $E_x[n]=F'_{0+}[n]-U[n]$，再令 $Z$ 趋于无穷。式 (S1) 对系综作旋转平均，说明三种约束搜索的下确界相同。

## 系数 17 从哪里来

![以 Z ln Z 除以 108π² 为单位，库仑内区的两项贡献是 3 和 18，屏蔽通量贡献为负 4，合计 17。另列梯度展开基准 10 和外推猜想 27。](docs/figures/coefficient-zh.svg)

图中采用**正交换幅度**，即 $-E_x[n]-L[n]$。由于 $E_x^{\mathrm{LDA}}[n]=-L[n]$，换回主命题中的能量差时要变号。

- **库仑内区贡献 21。** 按 B2、B3 的空间分配约定，短距离部分给出其中的七分之一，即 3。其余 18 来自完整的零能 Kepler 轨道。B3 计算有限部分时，移动上界贡献 $-1/48$，故 $1/12-1/48=1/16$。
- **屏蔽通量贡献 −4。** 穿孔空间的通量抵消了部分内区贡献。分项大小依赖空间分配约定，只有总和进入式 (I)。
- **两个参照值。** 第 55 页以中性 Thomas–Fermi（TF）轮廓上的二阶梯度展开得到 10。第 1 页列出的 Argaman 等人从 Bohr 原子外推的猜想对应 27。图中的数值均来自系数公式。

## 如何核对证明

第 2 页有可点击的页码索引。先看式 (II)，令 $\mathcal D(P)=X[P]-L[\rho_P]$，每个一体矩阵的交换幅度都与**自身密度**上的近似值比较。中性 TF 势的负能谱投影 $Q$ 的秩可以与 $Z$ 不同。$\gamma$ 为约束搜索中所选极小系综的一体矩阵。

$$
-E_x[n]-L[n]=\mathcal D(Q)+\bigl[\mathcal D(\gamma)-\mathcal D(Q)\bigr]+\mathcal C_A.
$$

第一项给出主系数。式 (T) 和 (G) 分别将后两项控制到 $o(Z\ln Z)$。

| 结论 | 起始页与分章源文件 | 所用输入 |
| --- | --- | --- |
| 约束搜索与取整 (S1)–(S3) | [S · 3](source/zh/search.md) | 旋转不变性、紧性、固定粒子数 |
| 带权能量与远尾 (E)、(O2)、(Y1) | [E · 4](source/zh/energy.md)、[O · 8](source/zh/outer.md)、[Y · 14](source/zh/tail.md) | 中性 TF 方程、已知谱估计、条件变分 |
| 一体矩阵替换 (T) | [W · 16](source/zh/quadratic.md)、[L · 19](source/zh/linear.md) | 能量界、局部谱窗、短时核 |
| 部分占据壳的方差公式 | [R · 22](source/zh/radial.md) | 密度的正性与光滑性、(S2)、(S3) |
| 集体零模估计 (M1) | [P · 26](source/zh/stress.md)、[J · 30](source/zh/angular.md)、[M · 32](source/zh/mass.md) | 定密度变分、(P2) 的密度比、(J1)、(V) |
| 系综修正 (G) | [G · 34](source/zh/merge.md) | 方差公式、(J2)、(M1)、外环与远尾界 |
| 屏蔽投影的系数 (B) | [B1 · 36](source/zh/local.md)、[B2 · 45](source/zh/core.md)、[B3 · 53](source/zh/kepler.md) | E 的局部引理、(V)、固定时间传播及 Kepler 轨道 |
| 一致极限 (I) | [开篇 · 1](source/zh/opening.md)、[结论与参考文献 · 55](source/zh/finish.md) | (II) 与 (B)、(T)、(G) |

只关心系数时，可先读 B1、B2 第 1 至 5 节和 B3，再回到 B2 第 6、7 节。B1 的短时估计与 E 的局部引理都不需要能量比较的结论。B2 第 2 至 5 节给出 B3 的传播输入，第 7 节才调用 B3 的积分值。

## Lean 证明

[Lean 工程](lean/README.md) 的 12 个模块检查了 77 条公开定理和 5 条私有引理，涵盖约束搜索与取整的部分步骤、含移动边界的 Kepler 计算，以及从 (B)、(T)、(G) 推出 (I) 的条件推导。这三个分析估计仍是形式证明的假设。详见[公理检查记录](lean/checks.txt)。安装指定工具链后，在仓库根目录执行 `python lean/check.py --fetch`。

## 检查与复编

阅读 PDF 无需安装工具。以下命令从项目根目录执行，测试环境为 Python 3.12。第一条仅用标准库核对 [SHA-256 清单](SHA256SUMS.txt)。后两条安装[固定版本的依赖](requirements.txt)，重跑符号计算和 PDF 检查，并与[存档输出](checks/)比对。

```sh
python -S verify.py
python -m pip install -r requirements.txt
python verify.py --full
```

[符号检查](calculations/check.py)覆盖 15 组计算，包括代数恒等式、指数余量、有限维例子和定粒子数取整。[版面检查](source/zh/verify.py)逐页渲染，核对元数据、页边距、主要公式标签和 15 个章节链接。[两版对照程序](checks/compare.py)逐段比对 2,496 处行内数学表达式和 332 个独立公式，核对 113 个式号和 16 个不同的外部链接目标，允许翻译公式内的五处文字标记。[手动工作流](.github/workflows/verify.yml)另会[重绘两张系数图](docs/figures.py)并核对差异。

**校验范围。** 这份研究稿仍待独立同行审查。无限维变分和半经典余项尚未形式化验证。复编一致只说明源文件能重现发行稿。

### 从 16 个分章文件复编

默认的 `--rebuild` 从英文源文件复编主文，使用 Pandoc 3.1.11.1、XeLaTeX（MiKTeX 25.12）、Latin Modern 和 TeX Gyre Heros。`--rebuild-all` 还会复编中文稿，需另备 Noto Serif CJK SC 2.003 与 Noto Sans CJK SC 2.004。可安装两种字体的常规和粗体，也可将环境变量 `LZ_FONT_DIR` 指向含四个静态 OTF 文件的目录，文件名见[导言](source/zh/preamble.txt)。同时安装 Tectonic 时，可设置 `USE_XELATEX=1` 选择 XeLaTeX。

```sh
python checks/reproduce.py --rebuild
```

脚本先执行上述检查，再在临时目录重编，对比 TeX 字节、检查报告、书签、链接目标和各页渲染结果。字体和 TeX 版本差异可能影响逐像素比对。使用 Tectonic 时，首次编译可能需要联网，资源缓存齐全后可设置 `TECTONIC_OFFLINE=1`。

### 更新发行包

1. 英文和中文分章分别位于 `source/en/` 和 `source/zh/`。在根目录执行 `python source/en/build.py` 和 `python source/zh/build.py`，两份生成稿分别写入对应的分章目录。添加 `--tex-only` 可单独生成 TeX。
2. 核对排版后，将英文 TeX 保存为 `source/main.tex`，英文 PDF 保存为根目录的 `Large-Z-Exchange.pdf`，中文 PDF 和 TeX 放入 `supplement/`。从根目录运行 `python calculations/check.py`、`python source/zh/verify.py --archive`、`python source/en/verify.py --archive` 和 `python checks/compare.py`。核实输出后按 UTF-8、LF 分别保存至 `checks/check.log`、`checks/verify.log`、`checks/verify-en.log` 和 `checks/compare.log`。
3. 在根目录运行 `python docs/figures.py` 和 `python checks/package.py`，刷新校验清单并生成 `build/Large-Z-Exchange.zip`。仅需更新清单时使用 `python checks/package.py --manifest-only`。最后运行 `python checks/reproduce.py --rebuild-all` 复核。

## 大语言模型（LLM）使用说明

OpenAI Codex 将全部 16 个章节从中文译为英文，协助排版、编写导读、绘制图示、完善复编脚本、编写 Lean 证明、运行校验并准备存档元数据。译文尚未经过独立审校，核对措辞时请对照中文原稿。

## 引用与许可

邱江杰（2026）。《中性大原子的球对称基态密度与交换修正》，英文预印本。英文题名及机器可读的引用信息见 [CITATION.cff](CITATION.cff)。

© 2026 邱江杰。主文与仓库原创内容（含脚本、图示）采用 [CC BY 4.0](LICENSE)。第三方文献、字体和软件保留各自许可。

## 同项目的其他论文

[AB-Annihilation](https://github.com/sunyrain/AB-Annihilation) · [Forward-Dissipation](https://github.com/sunyrain/Forward-Dissipation) · [Planar-LJ-Crystallization](https://github.com/sunyrain/Planar-LJ-Crystallization)
