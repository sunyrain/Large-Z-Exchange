"""Generate the standalone preprint from its 16 chapters."""
from pathlib import Path
import argparse
import re
import subprocess

HERE = Path(__file__).resolve().parent
STEM = "Large-Z-Exchange"
CHAPTERS = [
    ("opening", "Problem and main theorem"),
    ("search", "S. Constrained search"),
    ("energy", "E. Global spectral excess"),
    ("outer", "O. Weighted spectral excess"),
    ("tail", "Y. The far tail"),
    ("quadratic", "W. Quadratic remainders"),
    ("linear", "L. First-order cancellation"),
    ("radial", "R. Radial equations"),
    ("stress", "P. Recovering the potential"),
    ("angular", "J. Zero-mode exchange"),
    ("mass", "M. Local zero-mode mass"),
    ("merge", "G. Ensemble correction"),
    ("local", "B1. The logarithmic term"),
    ("core", "B2. Inner Coulomb annuli"),
    ("kepler", "B3. Kepler trajectories"),
    ("finish", "Conclusion and TF comparison"),
]


def navigation():
    parts = [r"\subsection{Guide to the proof}", r"\begingroup\small",
             r"\newcommand{\navlink}[2]{\hyperref[chap:#1]{#2\hfill\pageref*{chap:#1}}}",
             r"\noindent\begin{minipage}[t]{0.47\linewidth}"]
    for i, (key, label) in enumerate(CHAPTERS[1:]):
        if i == 8:
            parts.extend([r"\end{minipage}\hfill", r"\begin{minipage}[t]{0.47\linewidth}"])
        parts.append(r"\navlink{" + key + "}{" + label + "}" + (r"\\" if i not in (7, 14) else ""))
    parts.extend([r"\end{minipage}", r"\endgroup"])
    return "\n".join(parts) + "\n"


def generate():
    tex = (HERE / "preamble.txt").read_text(encoding="utf-8")
    for key, label in CHAPTERS:
        source = (HERE / (key + ".md")).read_text(encoding="utf-8")
        source = (source.replace(r"\boldsymbol1", r"\mathbf{1}").replace(r"\boldsymbol 1", r"\mathbf{1}")
                  .replace(r"\mathscr", r"\mathcal").replace(r"\fint", r"\frac1{4\pi}\int"))
        if key not in ("opening", "merge", "core", "kepler"):
            tex += "\\clearpage\n"
        tex += r"\phantomsection\label{chap:" + key + "}\n"
        tex += r"\renewcommand{\parthead}{" + label + "}\n"
        body = subprocess.run(["pandoc", "-f", "markdown", "-t", "latex", "--wrap=none"],
                              input=source, encoding="utf-8", stdout=-1, check=True).stdout
        body = re.sub(r"\\label\{[^}]*\}", "", body)
        for section in ("4. Electron count and kinetic energy in balls", "4. Summing the estimates"):
            heading = r"\subsection{" + section + "}"
            body = body.replace(heading, r"\clearpage" + heading)
        if key == "opening":
            body = body.replace(r"\section{Three steps", r"\clearpage\section{Three steps")
            body += navigation()
        tex += body + "\n"
    (HERE / (STEM + ".tex")).write_text(tex + "\\end{document}\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex-only", action="store_true", help="stop after Pandoc")
    args = parser.parse_args()
    generate()
    if not args.tex_only:
        for _ in range(2):
            subprocess.run(["xelatex", "-halt-on-error", "-interaction=nonstopmode", STEM + ".tex"],
                           cwd=HERE, check=True)
