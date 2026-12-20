"""Replay the floating-point tables of Finite-Exchange.tex.

Run this file from any directory. The default compares the small grids;
--full includes all recorded nuclear and orbit grids. The program reads
the three recorded CSVs and writes only to stdout and the temporary BLAS
and compiler workspaces. There is no fit to atomic data.
"""
import argparse
import csv
from math import fsum, pi
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.special import polygamma

from boundary import boundary
from nuclear import evaluate
from orbit import TF, Orbit, atotal, central, ctotal, first_total, windings
from reparam import TimeChange

ROOT = Path(__file__).resolve().parent
# X, N. The radial variable is x^2 and all recorded grids use 21 Gauss points.
NUC = [(512, 1024), (1536, 3072), (3072, 5120), (4096, 7168)]
# Outer order, phase order, interpolation grid, extended domain.
MIDDLE = [(9, 72, 6144, False), (14, 96, 8192, False),
          (17, 144, 12800, False), (20, 188, 16384, True),
          (20, 232, 18432, True)]
# Outer order, half phase order, midpoint transformation count, interpolation grid.
FIRST = [(9, 28, 1, 4096, False), (12, 36, 2, 5120, False),
         (16, 48, 2, 6144, False), (18, 56, 1, 8192, False),
         (20, 68, 2, 10240, True), (24, 88, 2, 12288, True)]
# Tag, last return, outer order, half phase order, grid, extra cuts,
# midpoint transformation count, log cutoff, extended potential.
LAPS = [('split', 32, 13, 22, 2048, True, 1, 14., False),
        ('long', 100, 10, 17, 1536, False, 1, 14., False),
        ('fine', 52, 15, 32, 2560, False, 2, 14., False),
        ('extended', 160, 14, 25, 3072, False, 2, 18., True)]


def read(name):
    with (ROOT / name).open(newline='', encoding='ascii') as file:
        return list(csv.DictReader(file))


def compare(tag, calculated, recorded, tol, rtol=0):
    a, b = np.asarray(calculated), np.asarray(recorded)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ArithmeticError(tag+' shape or non-finite values')
    err = np.abs(a-b)
    scale = tol+rtol*np.abs(b)
    print(tag, 'maximum absolute difference', np.max(err), flush=True)
    if np.any(err > scale):
        i = np.unravel_index(np.argmax(err/scale), a.shape)
        raise ArithmeticError(f"{tag} at {i}: {a[i]} vs {b[i]}")


def blocks(table, lo):
    x = np.sqrt(2*table[:, 0])
    if x[-1]+4 < 2*lo:
        raise ValueError("incomplete radial block")
    w = np.maximum(0., 1-((x-1.5*lo)/(.5*lo))**2)**4
    return [w@table[:, j]/w.sum() for j in (3, 5)]


def nuclear(full):
    entries = read('nuclear.csv')
    for X, N in (NUC if full else NUC[:1]):
        xs = list(range(4, min(640, int(X*.33)), 4))
        m = int(48+.225*X**3/N**2)
        print(f'Nuclear X={X}, N={N}, m={m}', flush=True)
        out, norm = evaluate(X, xs, N=N, m=m, order=21, h=4)
        tab = [row for row in entries if int(row['X']) == X]
        ref = np.array([[float(row[k]) for k in (
            'B', 'exchange', 'lda', 'renormalized', 'mass_deficit', 'outer_estimate')]
                        for row in tab])
        # Replay diagnostics only. Roundoff amplified by the mass subtraction
        # depends strongly on platform and the linear algebra implementation.
        compare(str(X), out, ref, np.array([0., 2e-7, 2e-7, 2e-7, 2e-4, 5e-10]),
                rtol=2e-11)
        print('tail variation', norm)
        for lo in (32, 64, 96, 128, 160, 192):
            if xs[-1]+4 >= 2*lo:
                print('block', lo, *blocks(out, lo), flush=True)
    if full:
        N0, size = blocks(out, 160)
        return N0+size/2


def gauge(tf):
    values = []
    for f in (.001, .01, .1, .3, .5, .8, .95, .999):
        z = Orbit(tf, f, 12288)
        a = [z.eta*central(TimeChange(z, v), 144, 120)
             for v in (0., .35, -.4)]
        values.append(max(a)-min(a))
    if not max(values) < 1e-7:
        raise ArithmeticError('change of phase')
    print('phase reparameterization, maximum spread', max(values))


def classical(full):
    tab = read('orbit.csv')
    wt = read('windings.csv')
    tf = {False: TF(), True: TF(lo=-34., hi=28., tol=3.e-11)}
    mass, entropy, local = tf[True].entropy()
    peak = np.log(tf[True].peak)/(12*pi*pi)
    compare('screening', [mass, entropy, local, peak],
            [1., -2.1123044198982185, .035325519236403062, -.001261993732119381],
            5e-11)
    a, b, cut = boundary(96, 4)
    compare('Coulomb cutoffs', [a, b, cut], [7/48, 1/24, -.0099998689531550], 3e-11)
    gauge(tf[False])
    scale = atotal(tf[True], 36, 176, 4096)
    compare('angular mean', [scale], [.009619966267913454], 5e-11)
    for label, settings in (('central', MIDDLE), ('first', FIRST)):
        for row in (settings if full else settings[:1]):
            if label == 'central':
                order, n, grid, extended = row
                out = ctotal(tf[extended], order, n, grid, False, extended)
                middle = fsum(out)
            else:
                order, n, pc, grid, extended = row
                out = first_total(tf[extended], order, n, grid, False, pc, 2, extended)
                first = fsum(out)
            ref = [float(r['term']) for r in tab
                   if r['part'] == label and int(r['n']) == n]
            compare(f'{label} n={n}', out, ref, 3e-8)
            print('total', fsum(out), flush=True)
    for tag, m, order, n, grid, edges, pc, end, extended in (LAPS if full else LAPS[:1]):
        if not full:
            m = 6
        out = windings(tf[extended], 2, m, order, n, grid, edges, pc, 2, xmax=end)
        ref = [float(r['term']) for r in wt if r['grid'] == tag and int(r['lap'])<=m]
        compare(tag, out, ref, 2e-10, 2e-5)
        returns = fsum(out)+scale*polygamma(1, m+1)
        print('partial', fsum(out), 'with leading tail', returns)
    if full:
        return local-cut+peak+middle+first+returns


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    flag = parser.add_mutually_exclusive_group()
    flag.add_argument('--full', action='store_true', help='recompute every grid')
    flag.add_argument('--quick', action='store_true', help='small grids only (default)')
    parser.add_argument('--part', choices=('all', 'nuclear', 'classical'), default='all')
    args = parser.parse_args()
    start = monotonic()
    if args.part != 'classical':
        N0 = nuclear(args.full)
    if args.part != 'nuclear':
        C = classical(args.full)
    if args.full and args.part == 'all':
        print('C_TF, floating diagnostic', N0+C)
    print('Replay passed. Seconds', round(monotonic()-start, 1))
