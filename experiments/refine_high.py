"""A fourth, wider grid for every high-Z point, independent of the coarsest grid."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
from time import perf_counter
import numpy as np
from threadpoolctl import threadpool_limits
from annuli import evaluate
from extend_annuli import CHARGES, LABELS, meshes, occupation, rank
from projector import screen, HERE
from summarize import save


def run(solution, workers):
    old = list(csv.DictReader((HERE/"extended_meshes.csv").open()))
    token = sha256()
    for filename in [__file__, HERE/"projector.py", HERE/"annuli.py", HERE/"extend_annuli.py"]:
        token.update(open(filename, "rb").read())
    work = HERE.parent/"build"/"radial"/token.hexdigest()[:16]
    work.mkdir(parents=True, exist_ok=True)
    table, extra = [], []
    left, right = -23., 14.
    with ThreadPoolExecutor(workers) as pool:
        for z in CHARGES:
            steps, occ, _ = meshes(solution, z)
            ds = steps[-1]/2
            rows = [r for r in old if int(r["Z"]) == z]
            assert [float(r["ds"]) for r in rows] == steps
            assert occupation(solution, z, ds, left, right) == occ
            assert all(rank(occ) == int(r["rank"]) for r in rows)
            record = work/f"{z}_{ds}.json"
            start = perf_counter()
            if not record.exists():
                n, arr = evaluate(solution, z, ds, pool, left, right, occ)
                assert n == rank(occ) and np.isfinite(arr).all()
                record.write_text(json.dumps(arr.tolist()), encoding="utf-8")
            fine = np.asarray(json.loads(record.read_text()))
            extra.append(dict(Z=z, rank=rank(occ), ds=ds, left=left, right=right,
                              **dict(zip(LABELS, fine, strict=True))))
            a, b, c = np.array([[float(r[k]) for k in LABELS] for r in rows])
            first, last = (a-20*b+64*c)/45, (b-20*c+64*fine)/45
            diff = last-first
            table.append(dict(Z=z, rank=rank(occ), **dict(zip(LABELS, last, strict=True)),
                              outside=sum(last[1:]), total=sum(last), C=sum(last)/np.log(z),
                              core_change=diff[0], max_change=max(abs(diff)), total_change=sum(diff)))
            print(z, ds, "shift", np.round(diff, 7), round(perf_counter()-start, 1), "s", flush=True)
    save("high_grid.csv", extra)
    save("high_check.csv", table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=8)
    args = cli.parse_args()
    with threadpool_limits(1):
        run(screen()[0], args.workers)
