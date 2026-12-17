"""Independent refinement of the last radial grid and a direct Slater sum test."""
import csv
import numpy as np
from threadpoolctl import threadpool_limits
from projector import HERE, screen, compute, radial, angular


def check_kernel():
    ds = .03
    x = np.exp(np.arange(-3., 4., ds))
    rng = np.random.default_rng(8892)
    p = rng.normal(size=len(x))*np.exp(-x)
    for k in [0, 1, 2, 5, 13, 32]:
        ratio = np.minimum.outer(x, x)/np.maximum.outer(x, x)
        direct = p@(ratio**k/np.maximum.outer(x, x))@p
        running = radial(p/np.sqrt(x), np.exp(-(k+.5)*ds))
        assert abs(direct-running) < 1.e-9*max(abs(direct), 1.)
    # Integral of three Legendre polynomials divided by two.
    z, w = np.polynomial.legendre.leggauss(96)
    polys = np.polynomial.legendre.legvander(z, 80)
    for l, m in [(0,0), (2,1), (8,8), (24,21), (40,40)]:
        for k in range(l-m, l+m+1, 2):
            numerical = .5*w@(polys[:,l]*polys[:,m]*polys[:,k])
            assert abs(numerical-angular(l,m,k)) < 1.e-12


if __name__ == "__main__":
    check_kernel()
    with (HERE/"large_meshes.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    mid, fine, wide = rows[-3:]
    assert int(fine["Z"]) == 32768
    with threadpool_limits(1):
        sol, _ = screen()
        extra, _ = compute(sol, 32768, .000625, -18, 10)
    assert int(fine["rank"]) == extra["rank"]
    new = (4*extra["coefficient"]-float(fine["coefficient"]))/3
    old = (4*float(fine["coefficient"])-float(mid["coefficient"]))/3
    extra.update(C_extra_extrapolated=new, C_previous_extrapolated=old, change=abs(new-old))
    print(extra)
    with (HERE/"refinement.csv").open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=extra)
        w.writeheader()
        w.writerow(extra)
