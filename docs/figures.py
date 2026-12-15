"""Draw the two README figures from the rational coefficients in (B) and (K1)."""
from fractions import Fraction as F
from pathlib import Path
from xml.sax.saxutils import escape

here = Path(__file__).resolve().parent / "figures"
inner = 108 * F(7, 12) / 3
flux = 108 * F(1, 9) / 3
short = inner * F(1, 48) / (F(1, 48) + F(1, 8))
orbit = inner - short
total = inner - flux
gradient = 108 * F(3, 4) * F(10, 81)
conjecture = 108 * F(1, 4)
ink, muted, teal, rust = "#102f42", "#465f6d", "#006c66", "#aa4624"


def figure(zh):
    def tr(en, cn):
        return cn if zh else en

    def x(value):
        return 254 + int(24 * value)

    def label(px, y, value, size=19, color=ink, weight=400, align="start"):
        svg.append(f'<text x="{px}" y="{y}" fill="{color}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{align}">{escape(str(value))}</text>')

    def line(x1, y1, x2, y2, color="#ccd8d8", width=1, dash="none"):
        svg.append(f'<path d="M{x1} {y1} L{x2} {y2}" stroke="{color}" stroke-width="{width}" '
                   f'stroke-dasharray="{dash}"/>')

    def bar(y, start, end, color, height=28):
        svg.append(f'<rect x="{x(start)}" y="{y-height//2}" width="{x(end)-x(start)}" '
                   f'height="{height}" fill="{color}"/>')

    title = tr("The exchange correction in magnitude", "交换幅度修正的系数")
    desc = tr("The Coulomb terms give 3 + 18. Screening subtracts 4, leaving 17. "
              "The gradient benchmark is 10 and the extrapolated conjecture is 27.",
              "库仑内区的两项贡献为 3 和 18，减去屏蔽项 4，得到 17。梯度展开基准为 10，外推猜想为 27。")
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="388" viewBox="0 0 1000 388" '
           'role="img" aria-labelledby="title desc">',
           f'<title id="title">{title}</title><desc id="desc">{desc}</desc>',
           '<rect width="1000" height="388" fill="#f8faf8"/>',
           '<g font-family="Arial, Microsoft YaHei, Noto Sans CJK SC, sans-serif">']
    label(32, 44, title, 27, ink, 700)
    label(966, 44, tr("Units of ", "单位  ") + "Z ln Z / (108π²)", 21, muted, 400, "end")
    line(32, 65, 966, 65)
    line(x(0), 83, x(0), 356, "#b8cbce", 2)
    for value in (gradient, total, inner, conjecture):
        line(x(value), 83, x(value), 356, "#c9d7d9", 1, "4 5")
    label(32, 111, tr("Coulomb region", "库仑内区"), 21)
    bar(104, 0, short, "#427d94", 36)
    bar(104, short, inner, "#246075", 36)
    label((x(0)+x(short))//2, 111, short, 20, "white", 700, "middle")
    label((x(short)+x(inner))//2, 111, orbit, 20, "white", 700, "middle")
    label(x(inner)+14, 112, inner, 23, ink, 700)
    label(32, 164, tr("Screening flux", "屏蔽通量"), 21)
    line(x(inner), 122, x(inner), 157, rust, 2, "3 4")
    line(x(inner), 157, x(total)+8, 157, rust, 4)
    svg.append(f'<path d="M{x(total)} 157 l15 -9 v18 Z" fill="{rust}"/>')
    label(x(inner)+14, 165, "−" + str(flux), 23, rust, 700)
    label(32, 217, tr("This preprint", "本文结果"), 21, teal, 700)
    bar(210, 0, total, teal, 36)
    label(x(total)+14, 219, total, 27, teal, 700)
    line(32, 250, 966, 250)
    label(32, 295, tr("TF gradient term", "TF 二阶梯度项"), 20, muted)
    bar(288, 0, gradient, "#8299a4", 14)
    label(x(gradient)+14, 295, gradient, 21, muted, 700)
    label(32, 347, tr("Bohr extrapolation", "Bohr 原子外推猜想"), 20, muted)
    bar(340, 0, conjecture, "#8299a4", 14)
    label(x(conjecture)+14, 347, conjecture, 21, muted, 700)
    svg.extend(["</g>", "</svg>"])
    path = here / ("coefficient-zh.svg" if zh else "coefficient.svg")
    path.write_text("\n".join(svg) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    figure(False)
    figure(True)
