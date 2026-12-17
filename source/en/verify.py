"""Check the document in the current directory, including its chapter index."""
from pathlib import Path
import re
import sys

import fitz

archive = "--archive" in sys.argv
base = Path(__file__).resolve().parents[2] if archive else Path.cwd()

if not __debug__:
    raise RuntimeError("Run without Python optimization.")

stem = "Large-Z-Exchange"
title = "Spherically symmetric ground-state densities and the exchange correction in large neutral atoms"
log = base / (stem + ".log")
if log.is_file():
    problems = r"Overfull|Missing character|Undefined control sequence|Emergency stop|There were undefined references"
    assert not re.search(problems, log.read_text(encoding="utf-8", errors="replace"))
tex = (base / ("source/main.tex" if archive else stem + ".tex")).read_text(encoding="utf-8")
assert not re.search(r"[\u3400-\u9fff]|\\textbackslash|\\\$\$|\\fint|\bF1\b", tex)
assert tex.count(r"\tag{") == 115
for tag in ("I", "II", "B", "T", "G", "K1", "F", "A"):
    assert r"\tag{" + tag + "}" in tex, tag
assert not re.search(r"\b(?:version|revision)\s*\d|\bv\d+\.\d+", tex, re.I)
with fitz.open(base / (stem + ".pdf")) as pdf:
    assert pdf.metadata["title"] == title
    assert pdf.metadata["author"] == "Jiangjie Qiu"
    assert "CC BY 4.0" in pdf.metadata["subject"]
    assert any(a.get("uri") == "https://creativecommons.org/licenses/by/4.0/" for a in pdf[0].get_links())
    outline = pdf.get_toc()
    chapters = [t[2] for t in outline if t[0] == 1][2:]
    assert len(chapters) == 15 and chapters == [a["page"] + 1 for a in pdf[1].get_links()]
    for page in pdf:
        raw = page.get_text()
        assert len(raw.strip()) > 300 and not re.search(r"�|\$|\?\?|\\[a-zA-Z]+", raw), page.number + 1
        blocks = page.get_text("blocks")
        assert all(50 < b[0] < b[2] < page.rect.width - 50 for b in blocks), page.number + 1
        assert all(page.rect.contains(a["from"]) for a in page.get_links())
        pixels = page.get_pixmap(matrix=fitz.Matrix(0.75, 0.75))
        assert pixels.width > 400 and pixels.height > 600
    print(stem, len(pdf), "pages", len(outline), "bookmarks", sum(len(p.get_links()) for p in pdf), "links")
    print("All 15 chapter links match the outline. Checked metadata, margins and rendered every page.")
