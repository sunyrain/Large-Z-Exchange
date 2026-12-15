"""Compare the mathematical notation and reference links of both editions."""
from collections import Counter
from pathlib import Path
import re
import fitz

if not __debug__:
    raise RuntimeError("Run without Python optimization.")

root = Path(__file__).resolve().parent.parent
source = root / "source/zh"
english = root / "source/en"
labels = {
    "屏蔽模型": "screened model",
    "一体矩阵替换": "one-body replacement",
    "系综修正": "ensemble correction",
    "属于所选壳": "in the selected shells",
    "满占": "full",
}


def blocks(text):
    # A translation may reorder inline expressions within a paragraph.
    return [Counter(re.findall(r"\$\$.*?\$\$|\$[^$]*?\$", para, re.S))
            for para in re.split(r"\n\s*\n", text) if "$" in para]


chapters = sorted(english.glob("*.md"))
assert len(chapters) == 16
assert [f.name for f in chapters] == sorted(f.name for f in source.glob("*.md"))
inline = displays = 0
for path in chapters:
    en = path.read_text(encoding="utf-8")
    zh = (source / path.name).read_text(encoding="utf-8")
    for old, new in labels.items():
        zh = zh.replace(old, new)
    assert not re.search(r"[\u3400-\u9fff]", en), path.name
    assert blocks(zh) == blocks(en), f"Expression mismatch in {path.name}"
    assert re.findall(r"\$\$.*?\$\$", zh, re.S) == re.findall(r"\$\$.*?\$\$", en, re.S), path.name
    assert re.findall(r"^#{1,3} ", zh, re.M) == re.findall(r"^#{1,3} ", en, re.M), path.name
    displays += en.count("$$") // 2
    inline += re.sub(r"\$\$.*?\$\$", "", en, flags=re.S).count("$") // 2

names = ["Large-Z-Exchange-CN", "Large-Z-Exchange"]
zh = (root / "supplement" / (names[0] + ".tex")).read_text(encoding="utf-8")
en = (root / "source/main.tex").read_text(encoding="utf-8")
tags = re.findall(r"\\tag\{([^}]+)\}", zh)
assert tags == re.findall(r"\\tag\{([^}]+)\}", en)
for tex in (zh, en):
    body = tex.split(r"\begin{document}", 1)[1]
    # A line break with vertical spacing (\\[3pt]) is not a math delimiter.
    assert body.count(r"\(") == inline == body.count(r"\)")
    assert len(re.findall(r"(?<!\\)\\\[", body)) == displays == body.count(r"\]")
links = []
for name in names:
    with fitz.open((root / "supplement" if name == names[0] else root) / (name + ".pdf")) as pdf:
        links.append({a["uri"] for p in pdf for a in p.get_links() if "uri" in a})
assert links[0] == links[1]
print(f"Matched {len(chapters)} chapters, {displays} displays, {inline} inline expressions, "
      f"{len(tags)} equation tags and {len(links[0])} distinct external targets.")
