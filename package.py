"""Refresh the manifest and package the manuscript, sources and checks."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import ast
import argparse
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--manifest-only", action="store_true")
args = parser.parse_args()
root = Path(__file__).resolve().parent
plan = ast.literal_eval(next(n.value for n in ast.parse((root/"source/build.py").read_text(encoding="utf-8")).body
                             if isinstance(n, ast.Assign) and n.targets[0].id == "plans"))
files = ["README.md", "requirements.txt", "reproduce.py", "package.py",
         "README.zh-CN.md", "LICENSE", "CITATION.cff", ".gitattributes", ".gitignore",
         ".github/workflows/verify.yml", "docs/figures.py", "docs/coefficient.svg", "docs/coefficient-zh.svg",
         "checks/check.log", "checks/verify.log", "checks/compare.log", "checks/verify-en.log",
         "source/compare.py", "source/en/build.py", "source/en/preamble.txt", "source/en/verify.py",
         "source/build.py", "source/check.py", "source/verify.py", "source/preamble.txt"]
for name, (_, contents) in plan.items():
    files.extend([name+".pdf", name+".tex"])
    files.extend([name+"_EN.pdf", name+"_EN.tex"])
    files.extend("source/en/"+s+".md" for _, parts in contents for s in parts.split())
    files.extend("source/"+s+".md" for _, parts in contents for s in parts.split())
lean = root / "lean"
files.extend("lean/" + name for name in (".gitignore", "Audit.lean", "LargeZExchange.lean",
             "README.md", "check.py", "checks.txt", "lake-manifest.json", "lakefile.toml", "lean-toolchain"))
files.extend(path.relative_to(root).as_posix() for path in (lean / "LargeZExchange").glob("*.lean"))
files.sort()
manifest = "SHA256SUMS.txt"
(root/manifest).write_text("".join(sha256((root/f).read_bytes()).hexdigest()+"  "+f+"\n" for f in files), encoding="utf-8", newline="\n")
print("Updated", manifest, "for", len(files), "files")
if args.manifest_only:
    raise SystemExit(0)
out = root / "build" / "Large-Z-Exchange.zip"
out.parent.mkdir(exist_ok=True)
with ZipFile(out, "w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
    for f in files+[manifest]:
        archive.write(root/f, out.stem+"/"+f)
with ZipFile(out) as archive:
    if archive.testzip() is not None:
        raise SystemExit("ZIP integrity check failed")
    print(out.name, len(archive.namelist()), "files", out.stat().st_size, "bytes")
