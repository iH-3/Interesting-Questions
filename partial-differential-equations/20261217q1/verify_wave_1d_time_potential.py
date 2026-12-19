#!/usr/bin/env python3
"""Finite checks for 20261217q1, note 53 (Python 3.9+, SymPy for self-tests).

--table FILE needs only the standard library. Rows are
[t_left,t_right,phi_left,phi_right,lower_r,upper_r] in increasing time.
Give exact integers or rational strings. All rows refer to one spatial
point, one solution and one horizon. Separate windows and the ends of
the table require zero test values. The user supplies enclosures valid
on each whole cell as well as existence and nonvanishing there.
The code verifies neither PDE data nor the analytic limiting arguments.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path


def rat(x):
    if type(x) not in (int, str, F):
        raise ValueError("expected exact rationals, use strings for fractions")
    return F(x)


def lower_bound(rows):
    """A lower bound for (16). The sign is taken after summing."""
    end = last = None
    num = den = F(0)
    for row in rows:
        if not isinstance(row, list) or len(row) != 6:
            raise ValueError("need six entries per cell")
        left, right, a, b, p, q = map(rat, row)
        if not (0 < left < right and min(a, b) >= 0 and p <= q):
            raise ValueError("invalid time, test value or enclosure")
        if end is None:
            if a:
                raise ValueError("first test value must vanish")
        elif left < end or (left == end and last != a):
            raise ValueError("overlap or discontinuity")
        elif left > end and (last or a):
            raise ValueError("nonzero value across a gap")
        length = right-left
        d = (b-a)/length

        def minimum(y):
            return min(p*d-p*p*y, q*d-q*q*y)

        num += length*(minimum(a)+minimum(b))/2
        den += length*d*d
        end, last = right, b
    if last or not den:
        raise ValueError("require zero final value and positive energy")
    return num, den, max(num, F(0))**2/den


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def example(n):
    def r(t):
        return 1/t-1/(1-t)

    def phi(t):
        return 1-4*abs(t-F(1, 2))

    nodes = [F(1, 4)+F(i, 4*n) for i in range(2*n+1)]
    return [[a, b, phi(a), phi(b), r(b), r(a)]
            for a, b in zip(nodes, nodes[1:])]


def log_bounds(y, k=12):
    # Positive atanh series with geometric tail, y>1.
    z = (y-1)/(y+1)
    lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(k))
    return lo, lo+2*z**(2*k+1)/((2*k+1)*(1-z*z))


def check_cells():
    l1, u1 = log_bounds(F(3, 2))
    l2, u2 = log_bounds(F(2))
    lo, hi = 12*l1-4*u2, 12*u1-4*l2
    check(0 < lo < hi, "log bounds")
    check(hi*hi*10**6//8 == lo*lo*10**6//8 == 547577, "tent quotient")
    prev = F(-100)
    for n in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        val, energy, lower = lower_bound(example(n))
        check(prev <= val <= lo and energy == 8, "test integral")
        check(lower <= lo*lo/8, "positive part")
        print(f"N={n:3}   floor(10^6 * lower bound) = {lower*10**6//1}")
        prev = val
    print("Exact tent quotient between adjacent millionths:",
          lo*lo*10**6//8, hi*hi*10**6//8+1)
    # Taking the positive part cell by cell gives a false positive.
    rows = [[1, 2, 0, 1, 1, 1], [2, 3, 1, 0, 1, 1]]
    check(lower_bound(rows) == (-1, 2, 0), "signed sum before clipping")
    good = [[1, 2, 0, 1, 1, 1], [2, 3, 1, 0, -1, -1]]
    check(lower_bound(good+[[5, 6, 0, 1, 1, 1], [6, 7, 1, 0, -1, -1]])
          == (2, 4, 1), "addition on separated windows")
    for bad in ([], [[1, 1, 0, 1, 0, 2]], [[1, 2, 1, 0, 1, 1]],
                [[1, 2, 0, 0, 1, 1]], [[1, 2, 0, 1, 0, 0]],
                [[1, 2, 0, 1, 3, 2]], [rows[0], rows[0]],
                [rows[0], [2, 3, 0, 0, 1, 1]], [rows[0], [3, 4, 1, 0, 1, 1]],
                [[1, 2, 0, 1.0, 1, 2]]):
        try:
            lower_bound(bad)
        except (ValueError, ZeroDivisionError):
            continue
        raise AssertionError("invalid data accepted")
    print("Cell arithmetic, two windows, signed sum and input checks passed.")


def loss(a):
    # Unit-weight nonincreasing regression. The fitted slopes are
    # successive differences of the upper hull of the partial sums.
    y = [0]
    for u in a:
        y.append(y[-1]+u)
    hull = [max(F(y[i]*(j-s)+y[j]*(s-i), j-i)
                for i in range(s+1) for j in range(s, len(y)) if i < j)
            for s in range(len(y))]
    return sum((u+w-v)**2 for u, w, v in zip(a, hull, hull[1:]))


def check_split():
    vals = (-1, 0, 2)
    cache = {a: loss(a) for k in range(1, 7) for a in product(vals, repeat=k)}
    count = 0
    for a in product(vals, repeat=6):
        for k in range(1, 6):
            check(cache[a[:k]]+cache[a[k:]] <= cache[a], "segment distance")
            count += 1
    check(loss((0, 0, 2, 2)) == 4 and loss((0, 0))+loss((2, 2)) == 0,
          "upward step")
    print(f"Nonincreasing fits: {count} split comparisons passed.")


def symbolic_checks():
    import sympy as s
    t, M, L, v, J, l, n, d = s.symbols("t M L v J l n d", positive=True)
    rho = s.Function("rho")(t)
    r = 1/t + rho
    check(s.simplify(-s.diff(r, t)-r**2+s.diff(rho, t)+2*rho/t+rho**2)
          == 0, "pole cancellation")
    check(s.simplify(4*L/s.pi**2-4*M**2+s.pi**2*M**4/L
                     -(s.pi*M**2-2*L/s.pi)**2/L) == 0, "peak estimate")
    powers = s.Matrix([[s.Integer(i)**(s.Rational(1, 2)+k)
                        for i in (1, 2, 3)] for k in (0, 1, 2)])
    c = s.Matrix([1, -s.sqrt(2), 1/s.sqrt(3)])
    check(powers*c == s.Matrix([0, 0, 2]) and powers[:2, :2].det() != 0,
          "two constraints and positive third direction")
    beta = v/J
    scale = l*s.sqrt(beta)
    # F''(z)=z^2 F(z), then y=-scale*t.
    coeff = s.sqrt(l)*scale**4/(v*scale**2)
    check(s.simplify(coeff-l**s.Rational(5, 2)/J) == 0, "pulse mass")
    check(s.simplify((d*n**s.Rational(3, 4))/s.sqrt(n)
                     -d*n**s.Rational(1, 4)) == 0, "time rescaling")
    u = t*(1-t)
    z = s.diff(u, t)/u
    check(s.simplify(-s.diff(z, t)-z**2-2/u) == 0, "toy potential")
    check(s.simplify((4*t-1)/u+1/t-3/(1-t)) == 0, "tent integral")
    print("Riccati, peak bound, pulse coefficients and toy integral passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    if args.table:
        rows = json.loads(args.table.read_text(encoding="utf-8"))
        num, den, value = lower_bound(rows)
        print(json.dumps(dict(signed_lower=str(num), energy=str(den),
                              quotient_lower=str(value))))
        return
    symbolic_checks()
    check_split()
    check_cells()
    print("PASS. Finite identities only. Analytic proofs are in note 53.")


if __name__ == "__main__":
    main()
