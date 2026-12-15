"""Check the archive in place. Rebuild only in a temporary directory."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
from shutil import copytree, ignore_patterns
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent.parent
STEM = "Large-Z-Exchange"
PDF = ROOT / (STEM + ".pdf")
TEX = ROOT / "source/main.tex"
ENV = dict(os.environ, PYTHONUTF8="1")


def verify_hashes():
    entries = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    seen = set()
    for line in entries:
        digest, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if path in seen or not path.is_relative_to(ROOT) or not path.is_file():
            raise SystemExit(f"Invalid or missing file: {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Checksum mismatch: {name}")
        seen.add(path)
    if not seen:
        raise SystemExit("Empty manifest.")
    print(f"Verified {len(seen)} SHA-256 checksums.", flush=True)


def run_script(script, cwd, *args):
    result = subprocess.run([sys.executable, str(script), *args], cwd=cwd, env=ENV,
                            encoding="utf-8", errors="replace", stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    if result.returncode:
        raise SystemExit(result.stdout[-4000:] or f"Failed to run {script}")
    return result.stdout


def check_report(name, work, scripts):
    args = ["--archive"] if work == ROOT and name == "verify" else []
    report = run_script(scripts / (name + ".py"), work, *args)
    expected = (ROOT / "checks" / (name + ".log")).read_text(encoding="utf-8")
    if report != expected:
        raise SystemExit(f"Report differs from reference: {name}\n{report}")
    print(report, end="", flush=True)


def compare_pdf(work):
    import fitz

    def links(page):
        return [(a["kind"], a.get("page"), a.get("uri")) for a in page.get_links()]

    filename = STEM + ".pdf"
    with fitz.open(PDF) as ref, fitz.open(work / filename) as new:
        if len(ref) != len(new) or ref.get_toc() != new.get_toc():
            raise SystemExit("Page count or bookmarks differ.")
        changed = []
        for i, (p, q) in enumerate(zip(ref, new), 1):
            if links(p) != links(q):
                raise SystemExit(f"Link targets differ on page {i}.")
            if p.rect != q.rect or p.get_pixmap().digest != q.get_pixmap().digest:
                changed.append(i)
        if changed:
            raise SystemExit(f"Rendering differs on pages {changed}. Check fonts and TeX versions.")
        print(f"TeX, reports, bookmarks, link targets and all {len(ref)} rendered pages match.")


def rebuild():
    with TemporaryDirectory(prefix="exchange_") as temp:
        work = Path(temp) / "source"
        copytree(ROOT / "source/en", work, ignore=ignore_patterns(
            "__pycache__", "*.pdf", "*.tex", "*.log", "*.aux", "*.out"))
        print(f"Building {STEM} in a temporary directory.", flush=True)
        run_script("build.py", work)
        if (work / (STEM + ".tex")).read_bytes() != TEX.read_bytes():
            raise SystemExit("Generated TeX differs. Check the Pandoc version and line endings.")
        check_report("verify", work, work)
        compare_pdf(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true", help="also check the algebra and published PDF")
    modes.add_argument("--rebuild", action="store_true", help="check and rebuild the preprint")
    args = parser.parse_args()
    verify_hashes()
    if args.check or args.rebuild:
        if not __debug__ or os.getenv("PYTHONOPTIMIZE") not in (None, "", "0"):
            raise SystemExit("Run without Python optimization to enable all assertions.")
        check_report("check", ROOT, ROOT / "calculations")
        check_report("verify", ROOT, ROOT / "source/en")
        check_report("compare", ROOT, ROOT / "checks")
    if args.rebuild:
        rebuild()
