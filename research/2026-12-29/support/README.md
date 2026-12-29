# 达到五电子原子行列式极小值需要几项混合

Jiangjie Qiu，2026 年 12 月 29 日，英文工作预印本，数学审读待定。OpenAI Codex 协助推导、编程、核验和排版。

[英文稿 PDF](How-Many-Determinants-Attain-the-Atomic-Minimum.pdf) · [TeX 源文](How-Many-Determinants-Attain-the-Atomic-Minimum.tex) · [核验脚本](check_support.py) · [日志](support.log) · [六个示例](support.csv)

## 研究问题和结论

固定足够大核电荷的五电子离子任一物理基态系综的总空间密度，先使动能最小。再在这组态上使电子排斥最小，并分别考察三种行列式混合限制。每个行列式可以另选自旋基。密度约束施加在混合整体上。固定的是一体矩阵自旋偏迹的实部，各成员的完整自旋矩阵无需相同。

记 $q=2\gamma\simeq0.0543166766$，$D$ 是标记空间密度的三阶实对称半正定矩阵，迹为 1。令 $B=\gamma I+(1-\gamma)D$，其最小特征值记为 $\lambda_3$。下表给出氢样极限模型中达到各类最小值所需的**最少行列式数**。

| 每个成员允许的自由度 | 最少项数 |
| --- | --- |
| C，任意复自旋轨道 | $\operatorname{rank}D$，沿用前稿 |
| R，某个自旋基中取实 | $\lambda_3\le q$ 时为 2，其余为 3 |
| L，某个自旋基中共线，允许复空间轨道 | $q$ 是 $B$ 的特征值时为 2，其余为 3 |

例如秩一极限密度在三类中分别需要 1、2、3 项。第 6 节给出 R、L 的全部取等构型和二次稳定性。L 类的有向轴还要满足均值为零，忽略这一约束会低估所需项数。第 7 节给出构造及有限电荷非球对称情形的必要条件。L 类的项数判据没有额外加入实空间轨道要求。

第 8 节说明当 $D=I/3$ 时，**充分大但有限的核电荷**下，C、R、L 三类各恰需三项。第 3 节式 (8)–(9) 可直接用实际动能极小轨道的径向积分和占据数计算无行列式限制与三种有限电荷最小值。这些是核尺度下的排斥期望，恢复物理单位需乘 $Z$。有限非球对称原子的完整分类、适用的具体电荷阈值及中性大原子交换渐近均未在此解决。

## 前稿审查与依赖

基准为 [2026 年 12 月 28 日归档提交](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28)。

- [Spectrum](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/spectrum) 的定理 1–2 和第 9 节给出真实密度下的占据空间与实自旋偏迹唯一性。球对称应用用到此唯一性，未要求每个极小系综旋转不变。
- [Pairs](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/pairs) 第 1–4 节提供五电子的精确有限维化和参考积分。这里把该有限维化视为已有工作稿的输入。
- [Determinants](https://github.com/sunyrain/Large-Z-Exchange/tree/4732d1a1e68be3b79e71c869ad627af6298522c3/research/2026-12-28/determinants) 已给出三类首项及复类的全部取等构型。本次按第 1–18 节逐段复审。总密度与个体密度之别、换位符号、成对转移相位、各项非负性、取等与有限荷对角修补均未发现影响结论的错误。本稿第 4–6 节重新推导支撑线，式 (18) 直接用算术几何平均把原来的 $0.088$ 降至 $0.066$。式 (19) 明示了可能有符号的缺陷项怎样估计。

## 复算

在本目录运行 Python 3.10 或更高版本，只用标准库。脚本重新写入同目录下的 CSV 和日志。可在空目录单独复制脚本复算。

```sh
python -I -B check_support.py
```

十个自旋模式含满占据核心的反对称双体积分，与八个活跃模式的自旋换位、配对扇区式分别构造。氢样点和十个积分基方向共比较 $11\times56^2=34496$ 个有理矩阵元。以 $10^{-40}$ 精度向外舍入，检查 $a,h,h_3,u,v,q$ 每项独立变化 $10^{-6}$ 的整个盒子。另核对 7381 个三角网格点与 6 个有理示例的支持数构造。各项均通过。有限检查不代替连续变分证明和前稿谱定理。

使用带 Latin Modern、AMS、hyperref 和 microtype 的 pdfLaTeX 编译至交叉引用稳定。已完成三遍编译和 11 页逐页检查。

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error How-Many-Determinants-Attain-the-Atomic-Minimum.tex
```
