"""Finite fermion checks for A dual test for ordered pairs in atomic exchange.

Run with Python 3.10+ and NumPy. No input files are required. The optional
--csv PATH writes the per-run summary instead of changing any stored table.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

SEED = 28122026


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def gaussian(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def hs(a):
    return float(np.linalg.norm(a))


def tr(a):
    return float(np.trace(a).real)


def dot(a, b):
    return float(np.vdot(a, b).real)


def comm(a, b):
    return a @ b - b @ a


class Sector:
    """Basis states ordered by increasing occupied one-particle labels."""

    def __init__(self, d, n):
        self.d, self.n = d, n
        self.basis = list(combinations(range(d), n))
        index = {state: i for i, state in enumerate(self.basis)}
        self.occ = np.array([[int(k in state) for k in range(d)]
                             for state in self.basis])
        terms = []
        for j, state in enumerate(self.basis):
            for pos, b in enumerate(state):
                tail = state[:pos] + state[pos + 1:]
                for a in range(d):
                    if a in tail:
                        continue
                    i = index[tuple(sorted(tail + (a,)))]
                    sign = (-1) ** (pos + sum(k < a for k in tail))
                    terms.append((i, j, a, b, sign))
        self.i, self.j, self.a, self.b, self.sign = np.array(terms).T

    def second(self, a):
        out = np.zeros((len(self.basis), len(self.basis)), complex)
        np.add.at(out, (self.i, self.j),
                  self.sign * a[self.a, self.b])
        return out

    def one_body(self, psi):
        # <dGamma(A)> = tr(gamma A). Columns are purification labels.
        rho = psi @ psi.conj().T
        out = np.zeros((self.d, self.d), complex)
        np.add.at(out, (self.b, self.a),
                  self.sign * rho[self.j, self.i])
        return out

    def positions(self, psi):
        # Compute ordered pairs independently from the occupation law.
        probability = np.sum(abs(psi) ** 2, axis=1)
        density = probability @ self.occ
        pair = self.occ.T @ (probability[:, None] * self.occ)
        pair -= np.diag(density)
        return density, pair

    def wedge(self, u):
        idx = np.array(self.basis)
        return np.linalg.det(u[idx[:, None, :, None], idx[None, :, None, :]])


def proj(u):
    return u @ u.conj().T


def random_checks():
    rng = np.random.default_rng(SEED)
    space = Sector(8, 4)
    eye = np.eye(space.d)
    fixed = np.array([all(k in state for k in (0, 1)) and max(state) < 5
                      for state in space.basis])
    rows = []
    max_error = max_ratio = max_mixed = max_comm = 0.0
    for run in range(10):
        u, _ = np.linalg.qr(gaussian(rng, (8, 8)))
        wedge = space.wedge(u)
        check(hs(wedge.conj().T @ wedge - np.eye(70)) < 1e-11, "wedge")
        p, m, j = proj(u[:, :2]), proj(u[:, 2:5]), proj(u[:, 5:])
        good = gaussian(rng, (70, 2)) * fixed[:, None]
        bad = gaussian(rng, (70, 2)) * (~fixed)[:, None]
        good /= hs(good)
        bad /= hs(bad)
        for amp in (0., 1e-5, 1e-3, .03, .21):
            psi = wedge @ (np.sqrt(1 - amp ** 2) * good + amp * bad)
            gamma = space.one_body(psi)
            density, pair = space.positions(psi)
            deficit = np.outer(density, density) - pair - abs(gamma) ** 2
            eta = m @ gamma @ m
            g0 = p + eta
            beta = p @ (eye - gamma) @ p + j @ gamma @ j
            eps = max(0., tr(beta))
            check(eps <= 1., "total defect")
            check(hs(density - np.diag(gamma)) < 1e-12, "diagonal")
            check(abs(np.sum(pair) - 12) < 1e-11, "ordered pair mass")
            check(hs(gamma - g0) ** 2 <= 8 * eps + 1e-12, "coherences")
            csize = hs(comm(gamma, p)) + hs(comm(gamma, j))
            max_comm = max(max_comm, csize)
            errors = []
            ratios = []
            mixed_ratios = []

            def tri(x):
                return m @ x @ p + j @ x @ (p + m)

            def centred(x):
                return space.second(x) @ psi - tr(gamma @ x) * psi

            def wfield(x):
                c = tri(x)
                return space.second(c - c.conj().T) @ psi

            def free(g, x, y):
                return tr(g @ x @ (eye - g) @ y)

            def qmid(x, y):
                return tr(eta @ x @ (m - eta) @ y)

            def direct(x, y):
                return float(np.diag(x) @ deficit @ np.diag(y))

            for _ in range(16):
                length = rng.integers(1, 9)
                mask = np.zeros(8)
                mask[rng.choice(8, length, replace=False)] = 1.
                x = np.diag(mask * rng.uniform(-1, 1, 8))
                y = np.diag(mask * rng.uniform(-1, 1, 8))
                f = np.diag(mask)
                bcost = max(0., tr(f @ beta))
                mcost = tr(f @ (p + m))
                tx, ty = centred(x), centred(y)
                wx, wy = wfield(x), wfield(y)
                dx, dxy = direct(x, x), direct(x, y)
                c = tri(x)
                cstar = c.conj().T
                bigc = space.second(c)
                ca, cb = bigc @ psi, bigc.conj().T @ psi
                diag = x - c - cstar
                norm_order = (diag @ diag + c @ c + cstar @ cstar
                              + 2 * (c @ diag + diag @ cstar + c @ cstar))
                normal = tr(gamma @ norm_order - gamma @ x @ gamma @ x)
                errors.extend((
                    dxy - free(gamma, x, y) + dot(tx, ty),
                    dot(ty, wx) - tr(gamma @ comm(y, c)),
                    dot(ca, ca) - dot(cb, cb) - tr(gamma @ comm(cstar, c)),
                    dx + dot(tx - wx, tx - wx) - normal
                    - 2 * dot(cb, cb) + 2 * dot(ca, cb),
                    free(g0, x, y) - tr(g0 @ comm(y, c)) - qmid(x, y),
                    tr(g0 @ norm_order - g0 @ x @ g0 @ x) - qmid(x, x),
                ))
                check(dot(cb, cb) <= 4 * mcost * bcost + 1e-11, "reverse")
                # Polarization of the local subtraction and outer split.
                local = dxy + dot(tx - wx, ty - wy) - qmid(x, y)
                scale = bcost + mcost * np.sqrt(bcost)
                check(abs(local) <= 200 * scale + 1e-11, "local bound")
                if amp:
                    ratios.append(abs(local) / scale)
                chi = np.diag(rng.integers(0, 2, 8))
                inner, outer = chi @ x, (eye - chi) @ x
                wi = wfield(inner)
                ti = centred(inner)
                rhs = (direct(inner, inner) + dot(ti - wi, ti - wi)
                       + free(gamma, outer, outer)
                       + 2 * (free(gamma, inner, outer)
                              - tr(gamma @ comm(outer, tri(inner)))))
                errors.append(dx + dot(tx - wi, tx - wi) - rhs)

                # Distinct, nested triples use (P*, M*, J*) as the
                # wider middle. Neither triple reduces the test state.
                pstar, jstar = proj(u[:, :1]), proj(u[:, 6:])
                mstar = eye - pstar - jstar
                ci = mstar @ x @ pstar + jstar @ x @ (pstar + mstar)
                cj = tri(y)
                wi = space.second(ci - ci.conj().T) @ psi
                wj = space.second(cj - cj.conj().T) @ psi
                cai = space.second(ci) @ psi
                caj = space.second(cj) @ psi
                cbi = space.second(ci.conj().T) @ psi
                cbj = space.second(cj.conj().T) @ psi

                def combined(g):
                    return (free(g, x, y)
                            - tr(g @ (comm(x, cj) + comm(y, ci)))
                            + tr(g @ comm(ci.conj().T, cj)))

                mix = dxy + dot(tx - wi, ty - wj)
                reverse = (2 * dot(cbi, cbj) - dot(cai, cbj)
                           - dot(cbi, caj))
                errors.extend((combined(g0) - qmid(x, y),
                               mix - combined(gamma) - reverse))
                fine = [pstar, p - pstar, m, j - jstar, jstar]
                beta_fine = sum(z @ beta @ z for z in fine)
                fine_b = max(0., tr(f @ beta_fine))
                fine_m = tr(f @ (pstar + mstar))
                check(abs(tr(beta_fine) - eps) < 1e-12, "refined mass")
                width = fine_b + fine_m * np.sqrt(fine_b)
                mixed_error = mix - qmid(x, y)
                check(abs(mixed_error) <= 300 * width + 2e-11,
                      "unequal bands local subtraction")
                if amp:
                    mixed_ratios.append(abs(mixed_error) / width)
                # Repeat with disjoint spatial masks to test the
                # actual use of the unequal-band identity.
                left, right = x @ chi, y @ (eye - chi)
                cl = (mstar @ left @ pstar
                      + jstar @ left @ (pstar + mstar))
                cr = tri(right)
                spatial = (free(g0, left, right)
                           - tr(g0 @ (comm(left, cr) + comm(right, cl)))
                           + tr(g0 @ comm(cl.conj().T, cr)))
                errors.append(spatial - qmid(left, right))

            residual = max(abs(v) for v in errors)
            ratio = max(ratios, default=0.)
            max_error = max(residual, max_error)
            max_ratio = max(ratio, max_ratio)
            mixed = max(mixed_ratios, default=0.)
            max_mixed = max(max_mixed, mixed)
            rows.append([run, amp, eps, csize, residual, ratio, mixed])
    check(max_error < 1e-11, "identity residual")
    check(max_comm > .01, "noncommuting test")
    return rows, max_error, max_ratio, max_mixed, max_comm


def two_sites():
    sector = Sector(4, 2)
    # Site-major order with two spins at each site.
    s = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
    transform = sector.wedge(np.kron(s, np.eye(2)))
    err = max_gap = 0.
    for amp in (1e-5, 1e-3, .02, .1, .4):
        found = []
        for sign in (-1., 1.):
            psi = (np.sqrt(1 - amp ** 2) * transform[:, 0]
                   + sign * amp * transform[:, -1])[:, None]
            g = sector.one_body(psi)
            n, pair = sector.positions(psi)
            fock = hs(g[:2, :2]) ** 2
            value = np.sum(n[:2]) ** 2 - pair[:2, :2].sum() - fock
            err = max(err, abs(value + sign * amp * np.sqrt(1 - amp ** 2)))
            found.append((g, value))
        check(hs(found[0][0] - found[1][0]) < 1e-12, "same matrix")
        max_gap = max(max_gap, abs(found[0][1] - found[1][1]))
    check(err < 1e-13, "two sites")
    return err, max_gap


def exact_second_minima():
    # With zero kinetic operator, one electron on each site minimizes
    # a repulsion 2 on the same site and 1 on different sites.
    sector = Sector(4, 2)
    sites = sector.occ[:, :2].sum(axis=1)
    energy = np.where(sites == 1, 1., 2.)
    basis = np.eye(6)
    pure = basis[:, [sector.basis.index((0, 2))]]
    mixed = basis[:, sites == 1] / 2
    results = []
    for psi in (pure, mixed):
        n, p = sector.positions(psi)
        g = sector.one_body(psi)
        group = np.array([[1., 0.], [1., 0.], [0., 1.], [0., 1.]])
        obs_n, obs_p = n @ group, group.T @ p @ group
        e = np.sum(energy[:, None] * abs(psi) ** 2)
        check(e == min(energy) and np.all(obs_n == 1.), "second minimum")
        results.append((obs_p, 1 - hs(g[:2, :2]) ** 2))
    check(hs(results[0][0] - results[1][0]) == 0, "same ordered pairs")
    check(abs(results[0][1]) < 1e-12 and
          abs(results[1][1] - .5) < 1e-12, "different one-body exchange")
    return tuple(round(v[1], 8) for v in results)


def rounding_bound():
    # Rational arithmetic, six spin orbitals in three radial shells.
    p = (Q(7, 8), Q(7, 8), Q(1, 2), Q(1, 2), Q(1, 8), Q(1, 8))
    r = (1, 1, 3, 3, 7, 7)
    count = sum(p)
    check(count == 3, "odd count")
    states = []

    def branch(row, probability):
        frac = [i for i, x in enumerate(row) if 0 < x < 1]
        if not frac:
            states.append((row, probability))
            return
        i, j = frac[:2]
        left = min(row[i], 1 - row[j])
        right = min(1 - row[i], row[j])
        for shift, pr in ((-left, right), (right, left)):
            values = list(row)
            values[i] += shift
            values[j] -= shift
            branch(tuple(values), probability * pr / (left + right))

    branch(p, Q(1))
    check(sum(pr for _, pr in states) == 1, "rounding weights")
    check(all(sum(row) == count for row, _ in states), "fixed count")
    n = len(p)
    coeff = [[Q(0) for _ in p] for _ in p]
    for i, j in combinations(range(n), 2):
        cov = p[i] * p[j] - sum(row[i] * row[j] * pr
                                  for row, pr in states)
        check(cov >= 0, "joint occupations")
        coeff[i][j] = coeff[j][i] = cov
    beta = [x * (1 - x) for x in p]
    for i in range(n):
        check(sum(row[i] * pr for row, pr in states) == p[i], "same means")
        check(sum(coeff[i]) == beta[i], "row sum")
    direct = sum(coeff[i][j] / (r[i] + r[j])
                 for i, j in combinations(range(n), 2))
    shell = Q(0)
    for radius, next_r in ((1, 3), (3, 7), (7, None)):
        outer = sum(v for v, t in zip(beta, r) if t > radius)
        delta = Q(1, radius) - (Q(1, next_r) if next_r else 0)
        shell += max(Q(0), sum(beta) - 2 * outer) * delta / 4
    check(sum(beta) >= Q(1, 2), "odd spin scalar defect")
    check(direct >= shell >= Q(1, 16 * 7), "radial lower bound")
    return direct, shell


def exponents():
    tf, outer, s = Q(1, 3), Q(1, 5), Q(4, 3)
    gap = Q(1, 3)
    stretch = tf - outer
    initial = gap - 1
    final = initial + 2 * stretch
    checks = [
        (stretch, Q(2, 15), "outer radius in TF coordinates"),
        (Q(4, 3) + initial / 2, 1, "bulk square-root tail"),
        (final, -Q(2, 5), "largest tail"),
        (s + final, Q(14, 15), "linear tail"),
        (Q(7, 5) * (-s) + Q(14, 5), Q(14, 15), "tiny balls"),
        (2 * (tf - s) + Q(7, 3), Q(1, 3), "smoothing variance"),
        (Q(3, 4) - 1 + Q(3, 2) * stretch, -Q(1, 20), "chemical shift"),
        (-Q(1, 3) + 2 * stretch, -Q(1, 15), "outer band"),
        (Q(3, 4) + Q(2, 3) + Q(1, 12), Q(3, 2), "shift deficit"),
        (Q(3, 4) - 1 + Q(3, 2) * Q(1, 6), 0, "capped shift power"),
        (Q(1, 2) - Q(3, 2) * Q(3, 2), -Q(7, 4), "capped shift log"),
        (Q(2, 3) + Q(1, 3), 1, "outer density bound"),
        (Q(1, 3) - 2 * Q(1, 5), -Q(1, 15), "rough perturbation"),
        (Q(1, 3) * Q(5, 2) + Q(2, 3), Q(3, 2), "potential integral"),
        (Q(3, 4) * Q(3, 4) - Q(5, 9), Q(1, 144), "count margin"),
        (-Q(3, 2) * Q(1, 10), -Q(3, 20), "logarithmic tail"),
    ]
    for left, right, name in checks:
        check(left == right, name)
    return len(checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    rows, residual, ratio, unequal, noncomm = random_checks()
    pair_err, gap = two_sites()
    minima = exact_second_minima()
    print("seed", SEED)
    print("one-particle dimension 8, sector dimension 70, particles 4")
    print("states", len(rows), "paired tests", 16 * len(rows))
    print(f"max identity residual {residual:.4e}")
    print(f"max sampled local ratio at nonzero amplitude {ratio:.6f}")
    print(f"max sampled unequal-band ratio at nonzero amplitude {unequal:.6f}")
    print(f"max noncommutation measure {noncomm:.6f}")
    print(f"two-site identity residual {pair_err:.4e}")
    print(f"two-site ordered count difference at fixed matrix {gap:.8f}")
    print("site deficits at two exact successive minima", *minima)
    print("rational rounding gain and radial lower bound", *rounding_bound())
    print("rational power checks", exponents())
    print("PASS. Finite checks only. No interacting atomic density was used.")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["run", "amplitude", "defect", "noncommutation",
                             "max_identity_residual", "max_local_ratio",
                             "max_unequal_ratio"])
            for run, *values in rows:
                writer.writerow([run, *(f"{x:.10e}" for x in values)])


if __name__ == "__main__":
    main()
