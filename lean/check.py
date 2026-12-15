"""Build the Large-Z Exchange proofs and check their transitive axiom dependencies."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
LIB = "LargeZExchange"
VERSION = "4.24.0"
MATHLIB = "f897ebcf72cd16f89ab4577d0c826cd14afaafc7"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="fetch the imported Mathlib cache")
    parser.add_argument("--lean-bin", type=Path, help="directory containing lake and lean")
    args = parser.parse_args()
    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    if args.lean_bin:
        env["PATH"] = str(args.lean_bin.resolve(strict=True)) + os.pathsep + env["PATH"]
    env.setdefault("LEAN_NUM_THREADS", "3")
    lake = shutil.which("lake", path=env.get("PATH"))
    if not lake:
        raise SystemExit("Lake missing. Install Lean with elan or use --lean-bin.")

    def run(*options: str) -> str:
        result = subprocess.run([lake, *options], cwd=ROOT, env=env, text=True, encoding="utf-8",
                                errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(result.stdout or f"Lake exited with code {result.returncode}")
        return result.stdout.strip()

    manifest = json.loads((ROOT / "lake-manifest.json").read_text(encoding="utf-8"))
    locked = [pkg["rev"] for pkg in manifest["packages"] if pkg["name"] == "mathlib"]
    if locked != [MATHLIB]:
        raise SystemExit("Unexpected Mathlib revision.")
    modules = {LIB + "." + f.stem: f.read_text(encoding="utf-8")
               for f in sorted((ROOT / LIB).glob("*.lean"))}
    umbrella = (ROOT / f"{LIB}.lean").read_text(encoding="utf-8")
    names = re.findall(r"^import (LargeZExchange\.\w+)$", umbrella, re.M)
    if not modules or sorted(names) != sorted(modules):
        raise SystemExit("LargeZExchange.lean must import every proof module exactly once.")
    source = "\n".join([umbrella, *modules.values()])
    blocked = re.search(r"\b(?:sorry|admit|axiom|unsafe|native_decide|implemented_by)\b", source)
    if blocked:
        raise SystemExit(f"Review unexpected proof token {blocked.group()!r}.")
    if args.fetch:
        deps = sorted(set(re.findall(r"^import (Mathlib\.[.\w]+)$", source, re.M)))
        run("exe", "cache", "get", *deps)
    version = run("env", "lean", "--version")
    if f"version {VERSION}," not in version:
        raise SystemExit(f"Expected Lean {VERSION}. Got {version}")
    print(f"Lean {VERSION}\nMathlib {MATHLIB}", flush=True)
    run("--wfail", "build")
    print(f"Build passed for {len(modules)} modules with warnings treated as errors.", flush=True)
    audit = run("env", "lean", "-DwarningAsError=true", "Audit.lean")
    if f"across {len(modules)} proof modules." not in audit:
        raise SystemExit(f"Module count mismatch.\n{audit}")
    print(audit)
    public = re.findall(r"^(?:@\[simp\] )?theorem (\w+)", source, re.M)
    private = re.findall(r"^private theorem (\w+)", source, re.M)
    print(f"Checked {len(public)} public theorems and {len(private)} private lemmas.")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
