# 五电子原子的 Rydberg 谱计数

Jiangjie Qiu，2026 年 12 月 28 日。英文工作预印本，尚待独立数学审查。OpenAI Codex 协助推导、编程、数值核验和排版。

[英文稿 PDF](Rydberg-Counting-for-Five-Electron-Atoms.pdf) · [TeX 源码](Rydberg-Counting-for-Five-Electron-Atoms.tex) · [独立核验脚本](check_rydberg.py) · [数值表](rydberg.csv) · [运行记录](rydberg.log)

## 计数对象与结论

固定五电子、两种自旋、充分大的整数核电荷 \(Z\)，取真实相互作用基态系综的自旋求和密度。\(D\) 是基态轨道矩阵的实部，允许秩一、二或三。坐标乘 \(Z\)，能量除以 \(Z^2\)，分数占据能级为零。以 \(N_{Z,D}(\varepsilon)\) 记标量 Kohn–Sham 空间算符严格低于 \(I_Z-\varepsilon\) 的能级总重数，\(I_Z=E_4-E_5\) 是电离阈值。奇异 \(D\) 使用 Friedrichs 实现。

定理 1 给出统一首项

\[
3(2\varepsilon)^{3/2}N_{Z,D}(\varepsilon)
=(1-4/Z)^3\mathcal F(Z\varepsilon,D)+o(1).
\]

- 固定 \(Z\) 先接近阈值，再取高电荷，归一化计数趋于 1。
- 先取高电荷再接近阈值也得到 1。若截断恰落在极限氢壳上，第 10 节分别处理上下极限。
- 联合极限 \(Z\varepsilon\to\tau\in(0,\infty)\) 时，式 (5) 的相空间积分严格介于 0 与 1 之间。两端 \(\tau\to0,\infty\) 的不同速率是极限函数本身的性质。

当 \(Z\varepsilon=1/20\)，三种密度的积分区间互不相交。

| 轨道矩阵 \(D\) | 归一化计数极限的外包 |
| --- | --- |
| \(\mathrm{diag}(0,0,1)\) | 0.5315 至 0.5368 |
| \(\mathrm{diag}(1/2,1/2,0)\) | 0.5867 至 0.5919 |
| \(I_3/3\) | 0.6175 至 0.6211 |

## 证明与依赖

第 3 节列出[占据谱](https://github.com/sunyrain/Large-Z-Exchange/tree/573924558405179b2631cb4ba64e0ef037d73adf/research/2026-12-28/spectrum)、[电离阈值](https://github.com/sunyrain/Large-Z-Exchange/tree/a6cf1b783e7a22f6596a40e84810db98dc5e9f69/research/2026-12-28/essential)与同批补稿 *Two ionic channels at the equator* 的输入。固定 \(Z\) 的结论可用较早的[赤道展开](https://github.com/sunyrain/Large-Z-Exchange/tree/5d7dce3145416e1a2fa444ffe6e78e40bbba8686/research/2026-12-28)替换联合的离子通道估计。

第 4–6 节从归一化占据轨道构造正坐标，用积分因子消去漂移导数，得到径向与转动导数控制。第 7–9 节对窄角带作独立二次型比较及矩形盒计数，在其余区域用立方体的谱上下界得到相空间积分。该稿没有给出有限电荷余项的数值上界，也没有处理电子数随核电荷增长的中性大原子。

## 复算

在本目录用 Python 3.10 或以上版本运行 `python -I -B check_rydberg.py`。脚本只依赖标准库，按整数和有理区间运算，以 2048 个径向格和 256 个角向格夹逼积分，生成或覆盖 `rydberg.csv` 和 `rydberg.log`。该核验针对显式极限函数，不能替代解析证明。

独立编译英文稿时将下列命令运行三次，直至交叉引用稳定。

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Rydberg-Counting-for-Five-Electron-Atoms.tex
```
