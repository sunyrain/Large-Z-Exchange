"""Check chapter order, mathematical notation and external PDF destinations."""
import ast
from pathlib import Path
import re

import fitz

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "source/en"


def read(path):
    return path.read_text(encoding="utf-8")


def normalized(formula):
    # The chapter builder makes four typographic substitutions before Pandoc.
    text = (formula.replace(r"\boldsymbol1", r"\mathbf{1}").replace(r"\boldsymbol 1", r"\mathbf{1}")
            .replace(r"\mathscr", r"\mathcal").replace(r"\fint", r"\frac1{4\pi}\int"))
    return "".join(text.split())


def check():
    if not __debug__:
        raise RuntimeError("Run without Python optimization.")
    build = ast.parse(read(SOURCE / "build.py"))
    chapters = next(ast.literal_eval(n.value) for n in build.body if isinstance(n, ast.Assign)
                    and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "CHAPTERS")
    keys = [key for key, title in chapters]
    assert len(keys) == len(set(keys)) == 16
    assert set(keys) == {p.stem for p in SOURCE.glob("*.md")}
    tex = read(ROOT / "source/main.tex")
    body = tex.split(r"\begin{document}", 1)[1]
    sections = re.split(r"\\label\{chap:([^}]+)\}", body)
    assert keys == sections[1::2], "Unexpected chapter order"
    displays = inline = tags = 0
    for key, section in zip(keys, sections[2::2]):
        source = read(SOURCE / (key + ".md"))
        # The builder appends one navigation heading to the opening chapter.
        if key == "opening":
            assert section.count(r"\subsection{Guide to the proof}") == 1
        for depth, command in enumerate(("section", "subsection", "subsubsection"), 1):
            headings = re.findall(r"^" + "#" * depth + r" +\S", source, re.M)
            extra = int(key == "opening" and depth == 2)
            assert len(headings) + extra == section.count("\\" + command + "{"), f"{key}: {command} headings"
        assert r"\#\#\#" not in section, f"{key}: unparsed heading"
        equations = re.findall(r"\$\$(.*?)\$\$", source, re.S)
        expressions = re.findall(r"\$(.*?)\$", re.sub(r"\$\$.*?\$\$", "", source, flags=re.S), re.S)
        # A line break with extra space is not a display delimiter.
        typeset = re.findall(r"(?<!\\)\\\[(.*?)\\\]", section, re.S)
        text_math = re.findall(r"\\\((.*?)\\\)", section, re.S)
        assert list(map(normalized, equations)) == list(map(normalized, typeset)), f"{key}: display"
        assert list(map(normalized, expressions)) == list(map(normalized, text_math)), f"{key}: inline"
        labels = re.findall(r"\\tag\{([^}]+)\}", source)
        assert labels == re.findall(r"\\tag\{([^}]+)\}", section), f"{key}: tag"
        displays += len(equations)
        inline += len(expressions)
        tags += len(labels)

    urls = {target.replace(r"\#", "#") for target in re.findall(r"\\href\{([^}]+)\}", tex)}
    with fitz.open(ROOT / "Large-Z-Exchange.pdf") as pdf:
        actual = {link["uri"] for page in pdf for link in page.get_links() if "uri" in link}
    assert actual == urls, f"Different external destinations: {urls ^ actual}"
    print(f"Matched {len(keys)} chapters, {displays} displays, {inline} inline expressions, "
          f"{tags} equation tags and {len(urls)} external destinations.")


if __name__ == "__main__":
    check()
