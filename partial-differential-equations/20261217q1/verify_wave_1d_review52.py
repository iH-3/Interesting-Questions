#!/usr/bin/env python3
"""Exact finite checks for the third review of 20261217q1.

Default: run the checks (Python 3.9+ and SymPy).
--table PATH: one oriented position table as a nonempty JSON matrix, in
increasing time and oriented initial label order. An entry is an integer,
a rational string, or a closed pair [lower, upper] of these. Use equal
label spacing for the uniform grid of p.12. This mode uses only the stdlib.

No PDE solution or enclosure is generated or validated by this program.
For interval entries the reported chain is a certified lower bound.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path


def rational(x):
    if type(x) not in (str, int):
        raise ValueError("use integers or quoted rationals, never floats")
    return F(x)


def bounds(x):
    if isinstance(x, list):
        lo, hi = map(rational, x)
        if lo > hi:
            raise ValueError("reversed interval")
        return lo, hi
    a = rational(x)
    return a, a


def widths(rows):
    if not isinstance(rows, list) or not rows or not isinstance(rows[0], list):
        raise ValueError("a nonempty matrix is required")
    n = len(rows[0])
    ans = []
    for row in rows:
        if not isinstance(row, list) or len(row) != n or n < 2:
            raise ValueError("all rows need the same number of nodes (>=2)")
        z = [bounds(x) for x in row]
        w = [(c - b, d - a) for (a, b), (c, d) in zip(z, z[1:])]
        if any(lo <= 0 for lo, _ in w):
            raise ValueError("strictly ordered positions must be certified")
        ans.append(w)
    return ans


def admissible(w, k, l, i, j):
    # Compare 8P with 9Q in both directions, using outward bounds.
    def larger(i, j):
        return 8*w[l][i][0]*w[k][j][0] > 9*w[k][i][1]*w[l][j][1]
    return larger(i, j) or larger(j, i)


def longest(rows):
    """Return a longest certified list of (k, l, i, j), all zero-based."""
    w = widths(rows)
    times, cells = len(w), len(w[0])
    d = [[0]*(cells + 1) for _ in w]
    parent = {}
    for l in range(1, times):
        for i in reversed(range(cells)):
            d[l][i] = d[l-1][i]
            parent[l, i] = (l-1, i, None)
            if d[l][i+1] > d[l][i]:
                d[l][i] = d[l][i+1]
                parent[l, i] = (l, i+1, None)
            for j in range(i+1, cells):
                for k in range(l):
                    size = 1 + d[k][j+1]
                    if size > d[l][i] and admissible(w, k, l, i, j):
                        d[l][i] = size
                        parent[l, i] = (k, j+1, (k, l, i, j))
    l, i = times-1, 0
    result = []
    while d[l][i]:
        l, i, record = parent[l, i]
        if record is not None:
            result.append(record)
    return list(reversed(result))


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def independent(rows):
    # Direct enumeration and longest path, using exact ratios.
    z = [[F(e) for e in row] for row in rows]
    v = [[b-a for a, b in zip(row, row[1:])] for row in z]
    paths = {}
    for l in range(1, len(v)):
        for k in range(l):
            ratios = [b/a for a, b in zip(v[k], v[l])]
            for i, j in combinations(range(len(ratios)), 2):
                u = ratios[i]/ratios[j]
                if max(u, 1/u) > F(9, 8):
                    paths[k, l, i, j] = 1 + max(
                        (d for (_, ll, ii, _), d in paths.items()
                         if ll <= k and ii > j), default=0)
    seq = longest(rows)
    check(len(seq) == max(paths.values(), default=0), "longest path")
    check(all(rec in paths for rec in seq), "valid witness")
    check(all(a[1] <= b[0] and a[2] > b[3] for a, b in zip(seq, seq[1:])),
          "ordered projections")
    return len(seq)


def bumps(n):
    # Samples from p.15, taken only at starts and peaks. Choose phi
    # with sup |phi'| <= 10 and a mollified linear tent as in the note.
    data, labels = [], []
    for k in range(1, n+1):
        b = F(1, 2**k)
        h = b/4
        ell = h*h/64
        data.append((b, 1-b, h, ell))
        labels.extend(b + ell*j/32 for j in (1, 2, 8, 9))
    rows = []
    for b, a, h, ell in data:
        for peak in (0, 1):
            row = []
            for y in sorted(labels):
                v = (y-b)/ell
                psi = (v - F(1, 8))/4 if F(1, 4) <= v <= F(9, 32) else F(0)
                row.append(str(y + a + h*peak/2 + ell*psi*peak))
            rows.append(row)
    return rows


def test_grid():
    check(independent([[0, 8, 16], [0, 9, 17]]) == 0, "strict 9/8")
    check(independent([[0, 9, 17], [0, 8, 16]]) == 0, "strict 8/9")
    check(len(longest([[0, 1, 2], [0, ["6/5", "5/4"], "11/5"]])) == 1,
          "strict interval lower bound")
    check(not longest([[0, 1, 2], [0, [1, "5/4"], "9/4"]]), "uncertain")
    for bad in ([], [[0]], [[0, 1], [0, 0]], [[0, 0.4]], [[0, [3, 2]]],
                [[0, 1, 2], [0, 2]], [[[0, 1], [1, 2]]]):
        try:
            longest(bad)
        except ValueError:
            continue
        raise AssertionError("invalid matrix accepted")
    for bits in product((1, 2), repeat=8):
        rows = [[0, 1, 2, 3, 4]]
        for i in (0, 4):
            row = [10*(i+1)]
            for step in bits[i:i+4]:
                row.append(row[-1]+step)
            rows.append(row)
        independent(rows)
    counts = [independent(bumps(n)) for n in range(1, 7)]
    # The nonuniform mesh also compares the gaps, including recovery
    # from a peak. This count can exceed the number of bumps.
    check(counts == [1, 2, 4, 6, 8, 10], "all neighboring cells")
    for n in range(1, 7):
        w = widths(bumps(n))
        for k in range(n):
            i = 4*(n-k-1)
            check(admissible(w, 2*k, 2*k+1, i, i+2), "equal-length pair")
    print("Grid: strict thresholds, interval bounds and input checks passed.")
    print("Grid: 256 exhaustive binary width tables agree with direct enumeration.")
    print("Moving bumps: longest chains =", *counts)


def fit(slopes, lengths):
    """Weighted least-squares nonincreasing fit, supplied as exact data."""
    if not slopes or len(slopes) != len(lengths):
        raise ValueError("need one positive length per slope")
    stack = []
    for value, size in zip(slopes, lengths):
        value, size = rational(value), rational(size)
        if size <= 0:
            raise ValueError("lengths must be positive")
        stack.append((size*value, size, 1))
        while len(stack) >= 2:
            a, w, k = stack[-2]
            b, v, l = stack[-1]
            if a*v >= b*w:
                break
            stack[-2:] = [(a+b, w+v, k+l)]
    fitted = [a/w for a, w, n in stack for _ in range(n)]
    err = sum(rational(w)*(rational(x)-y)**2
              for x, y, w in zip(slopes, fitted, lengths))
    return fitted, err


def test_fit():
    # Independent upper hull via the maximum of all bracketing chords.
    for slopes in product((-2, 0, 3), repeat=6):
        lengths = [1, 3, 2, 1, 2, 4]
        x, y = [0], [0]
        for a, d in zip(slopes, lengths):
            x.append(x[-1]+d)
            y.append(y[-1]+d*a)
        hull = [max(F(y[i]*(x[j]-s) + y[j]*(s-x[i]), x[j]-x[i])
                    for i, j in combinations(range(len(x)), 2)
                    if x[i] <= s <= x[j]) for s in x]
        z, err = fit(slopes, lengths)
        check(z == [(v-u)/d for u, v, d in zip(hull, hull[1:], lengths)],
              "upper hull slopes")
        # The squared defect equals the loss of squared slope energy.
        check(err == sum(d*(a*a-b*b) for a, b, d in zip(slopes, z, lengths)),
              "projection")
    check(fit([3, -1, 1, -2], [1]*4) == ([3, 0, 0, -2], 2), "worked example")
    print("Drift: 729 weighted fits agree with all bracketing chords and energy loss.")



def test_forms():
    import sympy as sp
    x, t, s = sp.symbols("x t s")

    def integral(f, var=t):
        poly = sp.Poly(f, var)
        return sum(c/(k+1) for (k,), c in poly.terms()).expand()

    basis = []
    for i in range(9):
        p = t**i
        for r in basis:
            p -= r * integral(p*r*(1-t))/integral(r*r*(1-t))
        p = sp.expand(p)
        basis.append(p)
        if i <= 2:
            expected = [1, t-sp.Rational(1, 3), t**2-4*t/5+sp.Rational(1, 10)]
            check(sp.expand(p-expected[i]) == 0, "examples")
        h = (1-t)*p
        check(h.subs(t, 1) == 0 and sp.LC(sp.Poly(p, t)) == 1, "basis")
        for j in range(i):
            check(integral(h*t**j) == 0, "vanishing moment")
        L = sp.legendre(i, 2*t-1)
        check(sp.expand(sp.diff(t*(1-t)*sp.diff(L, t), t)+i*(i+1)*L) == 0,
              "Legendre equation")
    print("Moments: degrees 0 through 8, endpoint and Legendre identities passed.")

    W = x*(1-x)*(1+x*t+x**2*t**2)
    q = -W*sp.diff(W, x, 2)
    for d in range(10):
        a = integral(x**d*sp.diff(W, x)**2, x)
        b = 0 if d < 2 else d*(d-1)*integral(x**(d-2)*W**2, x)/2
        check(sp.expand(a-b-integral(x**d*q, x)) == 0, "spatial moment")
    for k in range(5):
        h = (1-t)*basis[k]*(x**k+t*x+1)
        diff = sp.diff(W*h, x)**2 - W**2*sp.diff(h, x)**2 - q*h**2
        check(integral(diff, x) == 0, "spatial form")
    print("Space: 10 moments and 5 integrated product identities passed.")

    # Bilinear form of the mean-subtracted primitive against min(t,s)-ts.
    for i, j in product(range(6), repeat=2):
        pi, pj = t**(i+1)/(i+1), t**(j+1)/(j+1)
        lhs = integral((pi-integral(pi))*(pj-integral(pj)))
        # Integrate s on [0,t] and [t,1] separately.
        v = sp.integrate((1-t)*s**(j+1), (s, 0, t))
        v += sp.integrate(t*(1-s)*s**j, (s, t, 1))
        check(lhs == integral(t**i*v), "Green kernel")
    print("Time: 36 signed primitive and Dirichlet Green kernel pairings passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="JSON position matrix")
    args = parser.parse_args()
    if args.table:
        rows = json.loads(args.table.read_text(encoding="utf-8"))
        chain = longest(rows)
        print(json.dumps({"length": len(chain), "records_k_l_i_j": chain}))
        return
    test_forms()
    test_fit()
    test_grid()
    print("PASS. Finite algebra and sampled positions only. See review 52 for proofs.")


if __name__ == "__main__":
    main()
