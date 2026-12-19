#!/usr/bin/env python3
"""20261217q1, note 54. Python 3.9+. Self-tests also use SymPy.

With --table cells.json only the standard library is needed. Each row is
[left/D, right/D, lower_mass], with positions in tau/D, D=2 log 3,
and mass IN ORIGINAL TAU coordinates. Entries are integers or exact
rational strings. Rows are ordered, nonoverlapping, and may have gaps.
The input must certify lower bounds on entire cells of the same measure.
The program returns a LOWER bound on R, never an upper bound on zeros.
This is not a solver or a certificate of existence for the wave equation.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path


def check(ok, title):
    if not ok:
        raise AssertionError(title)


def rational(x):
    if type(x) not in (int, str, F):
        raise ValueError("use integers or exact rational strings")
    return F(x)


def excess(rows):
    """Best family of disjoint windows made of consecutive whole cells."""
    if not isinstance(rows, list):
        raise ValueError("table must be an array")
    cells, prefix, best, start = [], [F(0)], [F(0)], []
    for j, row in enumerate(rows):
        if not isinstance(row, list) or len(row) != 3:
            raise ValueError("need triples")
        a, b, mass = map(rational, row)
        if not a < b or mass < 0 or (cells and a < cells[-1][1]):
            raise ValueError("invalid cell or ordering")
        cells.append((a, b))
        prefix.append(prefix[-1] + mass)
        value, arg = best[-1], None
        for i in range(j, -1, -1):
            if b - cells[i][0] > 1:
                break
            score = best[i] + prefix[-1] - prefix[i] - F(1, 8)
            if score > value:
                value, arg = score, i
        start.append(arg)
        best.append(value)
    take = []
    j = len(rows)
    while j:
        i = start[j - 1]
        if i is None:
            j -= 1
        else:
            take.append([i, j-1])
            j = i
    return best[-1], take[::-1]


def window_checks():
    # Six half-width cells, in units of 1/16. Compare packing with
    # exhaustive minimization of the integer mass to remove.
    count = 0
    for a in product(range(4), repeat=6):
        table = [[F(i, 2), F(i+1, 2), F(x, 16)] for i, x in enumerate(a)]
        v, blocks = excess(table)
        check(all(b < c for (_, b), (c, _) in zip(blocks, blocks[1:])),
              "overlap")
        check(all(j-i < 2 for i, j in blocks), "window too wide")
        check(sum(sum(a[i:j+1])-2 for i, j in blocks) == 16*v,
              "reported intervals")
        kept = max(sum(k) for k in product(*(range(min(u, 2)+1) for u in a))
                   if all(x+y <= 2 for x, y in zip(k, k[1:])))
        check(sum(a)-kept == 16*v, "minimum removal")
        count += 1
    print("Disjoint packing and minimum removal:", count, "tables passed.")
    table = [[F(i, 2), F(i+1, 2), F(x, 16)]
             for i, x in enumerate((1, 3, 1, 0, 2, 3))]
    check(excess(table)[0] == F(5, 16), "page 5 example")
    check(excess([[0, 2, 3], [3, 4, 1]]) == (F(7, 8), [[1, 1]]),
          "oversize cell and gap")
    check(excess([[0, "1/5", "1/8"], ["4/5", 1, "1/8"]])[0] == F(1, 8),
          "gap included in length")
    for bad in (1, [[0, 0, 1]], [[0, 1, -1]], [[1, 2, 1], [0, 1, 1]],
                [[0, 1.0, 0]], [[0, 1, 1], ["1/2", 2, 0]], [[0, 1]]):
        try:
            excess(bad)
        except ValueError:
            continue
        raise AssertionError("invalid table accepted")
    print("Example lower bound 5/16, gaps and invalid inputs passed.")


def atan_pair(q, terms=15):
    a = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))
    b = a + F((-1)**terms, (2*terms+1)*q**(2*terms+1))
    return min(a, b), max(a, b)


def bounds():
    # tan(4 arctan(1/5)-arctan(1/239))=1, with angle in (0, pi/2).
    def dbl(t):
        return 2*t/(1-t*t)
    x, y = dbl(dbl(F(1, 5))), F(1, 239)
    check((x-y)/(1+x*y) == 1, "Machin angle")
    l1, h1 = atan_pair(5)
    l2, h2 = atan_pair(239)
    p, q = 16*l1-4*h2, 16*h1-4*l2

    # int_0^(pi/2) sin^(2k) x cos^2 x dx = pi*C(2k,k)/(4^(k+1)*(k+1)).
    def factor(n):
        return sum(F((-1)**k*comb(2*k, k)**2, 4*(k+1)*128**k)
                   for k in range(n))

    lo, hi = 2*(p*factor(14))**2, 2*(q*factor(15))**2
    check(F(119712049, 10**8) < lo < hi < F(119712050, 10**8),
          "kappa bounds")
    print("Exact rational enclosure: 1.19712049 < kappa < 1.19712050.")


def identities():
    import sympy as s

    t, u, S, x, k, z, w = s.symbols("t u S x k z w", real=True)
    y, J = (s.Function(a)(t) for a in ("y", "J"))
    W = s.diff(J, t)/J
    h = y/J**2
    q = s.diff(J**3*s.diff(h, t), t)+2*J**3*W**2*h
    check(s.simplify(q - J*(s.diff(y, t, 2)-W*s.diff(y, t)
                            - 2*y*s.diff(W, t))) == 0, "ray equation")
    rho = x*(S-x)/S
    d = s.diff(rho, x)
    check(s.simplify(d*d/4-rho*s.diff(d, x)/2-F(1, 4)) == 0, "clock")
    check(s.simplify(s.tanh(s.log(3)/2).rewrite(s.exp)-F(1, 2)) == 0,
          "window threshold")
    Zp = -(z+w)*(z+2*w)
    check(s.expand(-Zp/2+z**2/4-(3*(z+w)**2+w*w)/4) == 0,
          "convex weight")
    rem = s.Poly(1+(w-k)**2-u*(z+w)*(z+2*w), w)
    a, b, c = rem.all_coeffs()
    H = 1+u/4
    check(s.expand(a*c-b*b/4 - (1-2*u-u*(H*z*z+3*k*z+2*k*k))) == 0,
          "quadratic feasibility")
    check(s.simplify(H*(z+3*k/(2*H))**2-(1-2*u)*k*k/(4*H)
                     - (H*z*z+3*k*z+2*k*k)) == 0, "level centers")
    L = (z*z+2+s.sqrt((z*z+1)*(z*z+4)))/2
    b = 2*(L-z*z)/(3*z)
    check(s.expand(L*(1+b*b)-(z+b)*(z+2*b)) == 0, "optimal ratio")
    print("Ray transform, log clock, threshold, compatibility and levels passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    if args.table:
        value, blocks = excess(json.loads(args.table.read_text(encoding="utf-8")))
        print(json.dumps({"R_lower": str(value), "windows_0_based": blocks}))
    else:
        identities()
        bounds()
        window_checks()
        print("PASS. Finite checks only. See note 54 for analytic arguments.")


if __name__ == "__main__":
    main()
