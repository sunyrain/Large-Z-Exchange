"""High-charge tests of the radial allocation. Preserve the occupied rank on refinement."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from time import perf_counter
import numpy as np
from threadpoolctl import threadpool_limits
from annuli import evaluate, test_pair, flux
from projector import count, HERE, screen
from summarize import save

CHARGES = (32768, 49152, 65536, 98304, 131072, 196608, 262144)
LABELS = ("core", "inner", "middle", "outer", "exterior")


def occupation(solution, z, ds, left=-18., right=10.):
    s = np.linspace(left, right, int(round((right-left)/ds))+1)[1:-1]
    x = np.exp(s)
    xc = x*np.exp(solution(s)[0])
    h2 = z**(-2/3)
    off = -.5*h2/ds**2
    occupied = []
    for ell in range(1000):
        barrier = .5*h2*(ell+.5)**2 - xc
        if barrier.min() > 0:
            break
        n = count(barrier-2*off, off, x*x, 0.)
        if not n:
            break
        occupied.append(n)
    return tuple(occupied)


def rank(occ):
    return sum(2*(2*ell+1)*n for ell, n in enumerate(occ))


LEFT, RIGHT = -22., 13.


def meshes(solution, z):
    # Check the whole vector of radial state counts, not just its weighted sum.
    target = occupation(solution, z, .0003125, LEFT, RIGHT)
    assert target == occupation(solution, z, .00015625, -23., 14.), (z, "top level")
    spacing = .0025
    for _ in range(4):
        ds = [spacing, spacing/2, spacing/4]
        occ = [occupation(solution, z, v, LEFT, RIGHT) for v in ds]
        if occ[-1] == target and all(len(v) >= len(target) and all(v[l] >= k
                for l, k in enumerate(target)) for v in occ):
            return ds, target, list(map(rank, occ))
        spacing *= .5
    raise RuntimeError(f"Cannot fix occupations for Z={z}.")


def stratified():
    # One predetermined offset in each cell of inverse semiclassical parameter.
    g = (np.sqrt(5.)-1)/2
    return tuple(round((32+2*(i+((i+1)*g % 1)))**3) for i in range(16))


def run(solution, workers, charges=CHARGES, prefix="extended"):
    token = sha256()
    for filename in [__file__, HERE/"projector.py", HERE/"annuli.py"]:
        token.update(open(filename, "rb").read())
    work = HERE.parent/"build"/"radial"/token.hexdigest()[:16]
    work.mkdir(parents=True, exist_ok=True)
    check = {z: meshes(solution, z) for z in charges}
    print("Grids and ranks", [(z,ds,rank(o),counts) for z,(ds,o,counts) in check.items()], flush=True)
    test_pair()
    rows, table = [], []
    with ThreadPoolExecutor(workers) as pool:
        for z in charges:
            steps, occupied, counts = check[z]
            target = rank(occupied)
            values = []
            for ds in steps:
                record = work/f"{z}_{ds}.json"
                start = perf_counter()
                if not record.exists():
                    n, arr = evaluate(solution, z, ds, pool, LEFT, RIGHT, occupied)
                    assert n == target and np.isfinite(arr).all()
                    record.write_text(json.dumps(arr.tolist()), encoding="utf-8")
                y = np.asarray(json.loads(record.read_text()))
                values.append(y)
                rows.append(dict(Z=z, rank=target, raw_rank=counts[steps.index(ds)], ds=ds, **dict(zip(LABELS, y, strict=True))))
                print(z, ds, np.round(y, 4), round(perf_counter()-start, 1), "s", flush=True)
            first = (4*values[1]-values[0])/3
            last = (4*values[2]-values[1])/3
            estimated = (16*last-first)/15
            table.append(dict(Z=z, rank=target, **dict(zip(LABELS, estimated, strict=True)),
                              outside=sum(estimated[1:]), total=sum(estimated),
                              C=sum(estimated)/np.log(z), max_change=max(abs(last-first)),
                              total_change=sum(last-first)))
            print("Extrapolation", z, np.round(estimated, 5), flush=True)
    save(prefix+"_meshes.csv", rows)
    save(prefix+"_exchange.csv", table)
    mass = flux(solution)
    expected = -4*mass
    expected[0] += 21
    results = []
    for low in charges[:4]:
        selected = [r for r in table if r["Z"] >= low]
        x = np.log([r["Z"] for r in selected])
        for key, theory in zip([*LABELS, "outside", "total"],
                               [*expected, sum(expected[1:]), 17.], strict=True):
            y = np.array([r[key] for r in selected])
            a, b = np.polyfit(x, y, 1)
            results.append(dict(region=key, first_Z=low, last_Z=charges[-1], n=len(x),
                                target=theory, slope=a, intercept=b, rms=np.sqrt(np.mean((y-a*x-b)**2))))
    save(prefix+"_slopes.csv", results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=8)
    cli.add_argument("--stratified", action="store_true", help="Test a different distribution of charges.")
    args = cli.parse_args()
    with threadpool_limits(1):
        if args.stratified:
            run(screen()[0], args.workers, stratified(), "stratified")
        else:
            run(screen()[0], args.workers)
