"""Mesh and radial-box checks followed by an exploratory finite-range slope."""
from pathlib import Path
import csv
import numpy as np
from projector import HERE, ZLIST


def save(name, rows):
    with (HERE/name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def main():
    table, sensitivity = [], []
    for prefix in ["", "large_"]:
        with (HERE/(prefix+"meshes.csv")).open() as f:
            rows = list(csv.DictReader(f))
        with (HERE/(prefix+"levels.csv")).open() as f:
            levels = list(csv.DictReader(f))
        for z in sorted({int(x["Z"]) for x in rows}):
            rr = [r for r in rows if int(r["Z"]) == z]
            assert len(rr) == (4 if prefix else 7)
            fine = rr[-4:]
            assert [float(x["ds"]) for x in fine] == [.005, .0025, .00125, .00125]
            assert [int(x["right"]) for x in fine] == [10, 10, 10, 12]
            coarse, mid, small, wide = [float(t["coefficient"]) for t in fine]
            # Extrapolate only a fixed set of occupied angular shells.
            ranks = [int(x["rank"]) for x in fine]
            assert len(set(ranks)) == 1, (z, ranks)
            occ = [t for t in levels if int(t["Z"]) == z]
            assert sum(2*(2*int(t["l"])+1) for t in occ) == ranks[-1]
            assert all(float(t["scaled_energy"]) < 0 for t in occ)
            old, new = (4*mid-coarse)/3, (4*small-mid)/3
            table.append(dict(Z=z, rank=ranks[-1], levels=len(occ), X_wide=fine[-1]["X"],
                              L_wide=fine[-1]["L"], C_wide=wide, C_extrapolated=new,
                              fine_mesh_change=abs(small-mid), domain_change=abs(wide-small),
                              richardson_change=abs(old-new), refinement_ratio=(coarse-mid)/(mid-small),
                              max_residual=max(float(t["residual"]) for t in rr),
                              ranks_all=" ".join(t["rank"] for t in rr)))
    assert len(table) == len(ZLIST)+6 and table[-1]["Z"] == 32768
    save("summary.csv", table)
    for first in [10, 118, 512, 1024, 2048, 4096, 8192, 12288]:
        selected = [r for r in table if r["Z"] >= first]
        x = np.log([r["Z"] for r in selected])
        y = x*np.array([r["C_extrapolated"] for r in selected])
        a, b = np.polyfit(x, y, 1)
        sensitivity.append(dict(first_Z=first, last_Z=table[-1]["Z"], n=len(x), slope=a,
                                intercept=b, rms=np.sqrt(np.mean((y-a*x-b)**2))))
    save("windows.csv", sensitivity)
    print(table[-1])
    print("Window slopes", [round(t["slope"],3) for t in sensitivity])


if __name__ == "__main__":
    main()
