"""Compare the isolated rerun with the saved neutral projector tables.

The precision thresholds diagnose floating-point reproducibility of this
particular finite calculation. They are not continuum error bounds.
"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "experiments"
RERUN = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "projector"
COUNTS = {"meshes": 112, "levels": 969, "large_meshes": 24,
          "large_levels": 3021, "summary": 22, "windows": 8, "refinement": 1}
EXACT = {"Z", "l", "radial_index", "ds", "left", "right", "rank", "radial_levels",
         "levels", "ranks_all", "first_Z", "last_Z", "n"}


def read(root, stem):
    with (root / (stem + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def compare(stem, expected):
    a, b = read(ARCHIVE, stem), read(RERUN, stem)
    if len(a) != expected or len(b) != expected or list(a[0]) != list(b[0]):
        raise ValueError((stem, len(a), len(b)))
    print(stem, len(b), "rows")
    for name in a[0]:
        if name in EXACT:
            if any(x[name] != y[name] for x, y in zip(a, b)):
                raise ValueError((stem, name))
            continue
        pairs = [(float(x[name]), float(y[name])) for x, y in zip(a, b)]
        if not all(math.isfinite(x) and math.isfinite(y) for x, y in pairs):
            raise ValueError((stem, name))
        absolute = max(abs(x-y) for x, y in pairs)
        print(f"  {name:26s}  max absolute difference {absolute:.6g}")
        if name in {"residual", "max_residual"}:
            if any(v < 0 or v >= 1e-7 for pair in pairs for v in pair):
                raise ValueError((stem, name, "solver tolerance"))
        elif name == "refinement_ratio":
            if absolute > 1e-4:
                raise ValueError((stem, name, absolute))
        elif not all(math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-8) for x, y in pairs):
            raise ValueError((stem, name, absolute))
    if stem == "refinement":
        for col in ("C_extra_extrapolated", "C_previous_extrapolated", "change"):
            print(" ", col, "archive", a[0][col], "rerun", b[0][col])


if __name__ == "__main__":
    if RERUN.resolve() == ARCHIVE.resolve():
        raise ValueError("supply a separate output directory")
    for table, count in COUNTS.items():
        compare(table, count)
    print("PASS  All row keys, ranks, counts and discrete shell labels agree.")
