#!/usr/bin/env python3
"""Exact polynomial checker for 20261217q1, manuscript 40. Python 3.9+, SymPy.

    python3 verify_wave_1d_certificate.py                  # self-tests
    python3 verify_wave_1d_certificate.py --example        # JSON for page 26
    python3 verify_wave_1d_certificate.py --file node.json # single node / chain
    python3 verify_wave_1d_certificate.py --profile 3      # page 23, Theorem E

The --profile form works on the core interval in (22) with scaled polynomial
perturbation 2^(-3300*N^2)*p(x). Optional --perturb takes a JSON list of
coefficients in increasing powers. This uses the analytic comparison theorem.

Rationals are integers or strings such as "7/16". Polynomials p and V
are lists [x_power, t_power, coefficient] of monomials, e.g. [[0,0,1]].
walls is a list [time,left,right] of vertices. Each cell is divided into
2**depth pieces in time and space. windows lists [start,end] pairs.
mode="bracket" requires exactly m windows. mode="exclude" requires fewer
and checks the entire last gap. A JSON list of nodes checks a finite
prefix of Theorem D, starting from m=1. Single-node certificates do
not imply an infinite path. Rejection can reflect coarse enclosures.
"""
import argparse
import json
from fractions import Fraction as Q
from math import factorial, ceil
from pathlib import Path
import sympy as sp

x, t = sp.symbols("x t")
ONE = Q(1)
ZERO = Q(0)


class NotCertified(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise NotCertified(reason)


def rat(s):
    need(type(s) in (int, str), "expected integer or rational string")
    return Q(s)


def poly(rows, space_only=False):
    expr = sp.Integer(0)
    for i, j, c in rows:
        need(type(i) is int and type(j) is int and min(i, j) >= 0, "powers")
        need(not space_only or j == 0, "initial data depend on time")
        expr += sp.Rational(rat(c))*x**i*t**j
    return sp.Poly(expr, x, t, domain=sp.QQ)


def deriv(p, var, order=1):
    return p.diff((var, order)) if order else p


def scale(p, number):
    return p.mul_ground(sp.Rational(number))


def terms(p):
    return [(i, j, Q(int(c.p), int(c.q))) for (i, j), c in p.terms() if c]


def power(iv, k):
    a, b = iv
    if k == 0:
        return ONE, ONE
    if k % 2:
        return a**k, b**k
    return (ZERO if a <= 0 <= b else min(a**k, b**k), max(a**k, b**k))


def bounds(ts, X, T=(ZERO, ZERO)):
    lo = hi = ZERO
    for i, j, c in ts:
        values = [c*u*v for u in power(X, i) for v in power(T, j)]
        lo += min(values)
        hi += max(values)
    return lo, hi


def mag(ts, X, T=(ZERO, ZERO)):
    a, b = bounds(ts, X, T)
    return max(abs(a), abs(b))


def pieces(a, b, steps):
    h = (b-a)/steps
    for i in range(steps):
        yield a+i*h, a+(i+1)*h


def center(ts, interval, sign, margin, steps, reason):
    for cell in pieces(*interval, steps):
        a, b = bounds(ts, (ZERO, ZERO), cell)
        need((a if sign == 1 else -b) > margin, reason)


def verify_windows(V, windows, end, mode, steps, eps, P):
    val, vel = terms(V), terms(deriv(V, t))
    start, sign = ZERO, 1
    for a, b in windows:
        need(start < a < b < end, "window order")
        center(val, (start, a), sign, eps/P, steps, "before window")
        center(vel, (a, b), -sign, eps, steps, "crossing velocity")
        center(val, (b, b), -sign, eps/P, 1, "end of window")
        start, sign = b, -sign
    if mode == "exclude":
        center(val, (start, end), sign, eps/P, steps, "terminal gap")


def node(data):
    fields = {"mode", "m", "K", "lambda", "eta", "delta", "p", "V",
              "walls", "windows", "depth"}
    need(isinstance(data, dict) and set(data) == fields, "node fields")
    m, depth, mode = data["m"], data["depth"], data["mode"]
    need(type(m) is int and m >= 1 and type(depth) is int and depth >= 0, "m or depth")
    steps = 2**depth
    K, l, eta, delta = (rat(data[k]) for k in ("K", "lambda", "eta", "delta"))
    need(0 < l <= 1 and K >= 1 and eta > 0 and delta > 0, "scale parameters")
    p, V = poly(data["p"], True), poly(data["V"])
    walls = [(rat(a), rat(b), rat(c)) for a, b, c in data["walls"]]
    need(len(walls) >= 2 and walls[0][0] == 0, "wall times")
    need(all(-1 < a < 0 < b < 1 for _, a, b in walls), "wall range")
    for (s, a, b), (u, c, d) in zip(walls, walls[1:]):
        need(s < u and a < c and b > d, "wall orientation")
    S = walls[-1][0]
    windows = [(rat(a), rat(b)) for a, b in data["windows"]]
    need((mode == "bracket" and len(windows) == m) or
         (mode == "exclude" and len(windows) < m), "window count")
    P = 16*(m+1)*K
    M = 64*P**2/l
    exponent = ceil(6*P*S)
    factor = eta*(2*M)**(m-1)
    # Reject oversized exponents before creating an enormous integer.
    need(exponent <= factor.denominator.bit_length(), "error budget")
    eps = factor*2**exponent
    need(eps*2**m < l**2, "error budget")
    Vt = deriv(V, t)
    R = deriv(Vt, t) - V*V*deriv(V, x, 2)
    c = [l**i/factorial(i) for i in range(m+3)]
    checks = []
    for i in range(m+3):
        limit = K*l**min(i, 2)/2**max(i-2, 0)
        for h in (V, Vt):
            checks.append((terms(deriv(h, x, i)), limit/c[i], "profile jet"))
        if i <= m:
            for h in (R, deriv(R, t)):
                checks.append((terms(deriv(h, x, i)), eta/c[i], "residual"))
    for (s, a, b), (u, e, f) in zip(walls, walls[1:]):
        vl, vr = (e-a)/(u-s), (b-f)/(u-s)
        for T in pieces(s, u, steps):
            L = (a+(T[0]-s)*vl, a+(T[1]-s)*vl)
            Rr = (b-(T[1]-s)*vr, b-(T[0]-s)*vr)
            need(vl > mag(terms(V), L, T)+eps/P, "left speed")
            need(vr > mag(terms(V), Rr, T)+eps/P, "right speed")
            for X in pieces(L[0], Rr[1], steps):
                for ts, bound, reason in checks:
                    need(mag(ts, X, T) < bound, reason)
    for X in pieces(walls[0][1], walls[0][2], steps):
        need(bounds(terms(p), X)[0] > delta, "positive base")
        pmax = mag(terms(p), X)+delta
        for i in range(m+1):
            gap = mag(terms(deriv(p-V, x, i)), X)+delta
            need(P*c[i]*gap < eta, "base difference")
            vel = mag(terms(deriv(Vt, x, i)), X)
            grad = mag(terms(deriv(p-V, x, i+1)), X)+delta
            need(c[i]*(vel+pmax*grad) < eta, "base derivative")
    verify_windows(V, windows, S, mode, steps, eps, P)
    return m, p, delta, windows, S, mode, steps, eps


def nested(prev, curr):
    m, p, d, win = prev[:4]
    j, q, e, new = curr[:4]
    need(j == m+1, "successive indices")
    need(len(win) == m and len(new) == j, "prefix window lengths")
    for (a, b), (c, h) in zip(win, new):
        need(a < c < h < b, "non-nested windows")
    for k in range(m+3):
        diff = terms(deriv(p-q, x, k))
        for X in pieces(Q(-2), Q(2), curr[6]):
            need(mag(diff, X)+e < d, "non-nested data")


def verify(data):
    if isinstance(data, dict):
        m, _, _, win, S, mode, _, eps = node(data)
        if mode == "exclude":
            return "Certified exactly %d crossing(s) up to %s, gamma_%d > %s; eps=%s" % (
                len(win), S, m, S, eps)
        return "Certified first %d central crossing window(s); eps=%s" % (m, eps)
    need(isinstance(data, list) and data, "empty prefix")
    prev = None
    for index, row in enumerate(data, 1):
        curr = node(row)
        m, _, delta, win, S, mode, _, _ = curr
        need(index == m and mode == "bracket" and S < 1, "prefix")
        need(delta*2**m <= 1 and all((b-a)*2**m <= 1 for a, b in win), "prefix widths")
        if prev is not None:
            nested(prev, curr)
        prev = curr
    return "Certified finite prefix of length %d" % len(data)


def example():
    p = [[0, 0, 1], [2, 0, "1/274877906944"]]
    return dict(m=1, mode="exclude", depth=1, K=2, **{"lambda": 1},
                eta="1/1073741824", delta="1/1099511627776",
                walls=[[0, "-3/4", "3/4"], ["1/16", "-5/8", "5/8"]],
                p=p, V=p, windows=[])


def profile_budget(n, check):
    """Theorem E. Binary logarithms are compared by integer inequalities."""
    check(type(n) is int and n >= 1, "profile count")
    kappa, m = 5*n, n+1
    P = 16*(m+1+kappa)
    check(64*(m*m+kappa*m+m)+73 < P*P, "drift forcing")
    check(1+4*kappa+4 <= 5*kappa**2, "vertical ODE")
    check(13*kappa+2*(2*m+1) <= P, "drift characteristic bound")
    check(P <= 128*n and 2*(m+1) <= P, "profile P")
    # exp((5*n+1)^2/2 + exp(1/2)) < exp(20*n^2) < 2^(30*n^2)
    # using e^2 < 8, e^(1/2) < 2.
    check((5*n+1)**2+4 <= 40*n*n, "Cauchy estimate")
    check(P.bit_length()+30*n*n < (3300-3200)*n*n, "initial error")
    check(24*n*P <= 3072*n*n, "time exponent")
    check(128*P**2 <= 2**21*n*n, "transition factor")
    check((21+2*n)*n <= 23*n*n, "total transition exponent")
    check((3200-3072-23)*n*n >= 105*n*n > m, "comparison error")
    check(105*n*n > 100*n*n+1, "crossing margin")
    check(100*n*n > n+3, "rational windows")


DEFAULT_POLY = ["1/4", "1/4", "1/4"]


def profile(n, coefficients):
    """g(x)=Q(2*n*tau*x)+2^(-3300*n^2)*p(x) on the core of page 23."""
    profile_budget(n, need)
    need(type(coefficients) is list and len(coefficients) > 0, "coefficient list")
    c = [rat(a) for a in coefficients]
    for i in range(min(n+3, len(c))):
        need(sum(abs(a) for a in c) <= 1, "perturbation derivative %d" % i)
        c = [j*a for j, a in enumerate(c) if j]
    # b > 2*n. Theorem E puts each zero within 2^(-100*n^2)/b.
    radius = Q(1, n*2**(n+3))
    centers = (Q(2*i-1, 2*n) for i in range(1, n+1))
    return [(a-radius, a+radius) for a in centers]


def show_profile(n, c):
    w = profile(n, c)
    print("Theorem E, page 23 core: g=Q(2*N*tau*x)+2^(-3300*N^2)*p(x), p =", c)
    for i, (a, b) in enumerate(w, 1):
        print("%s < gamma_%d < %s" % (a, i, b))
    print("Exactly %d crossings by t=1, gamma_%d > 1" % (len(w), len(w)+1))


def drift_tests(check):
    # Formula (21) with x standing for z. No use of the PDE for u or y.
    u = poly([[0, 0, "1/3"], [1, 0, -2], [1, 1, 1], [4, 1, "1/5"], [2, 2, 1]])
    y = poly([[0, 0, 1], [0, 1, 2], [0, 2, "-1/4"]])
    z = poly([[1, 0, 1]])
    d = u-y
    G = u*u+u*y+y*y
    error = deriv(d, t, 2)-u*u*(deriv(d, x, 2)-z*deriv(d, x))+G*d

    def jet(p, i):
        return scale(deriv(p, x, i), Q(1, factorial(i)))

    C = [jet(u*u, i) for i in range(13)]
    F = []
    for k in range(13):
        w = jet(d, k)
        f = -jet(G*d, k)
        for i in range(2, k+1):
            f += (k-i+1)*(k-i+2)*C[i]*jet(d, k-i+2)
        for i in range(1, k+1):
            f -= z*C[i]*(k-i+1)*jet(d, k-i+1)
        for i in range(k):
            f -= C[i]*(k-i)*jet(d, k-i)
        F.append(f)
        L = 2*k*u*deriv(u, x)-z*u*u
        lhs = deriv(w, t, 2)-u*u*deriv(w, x, 2)-L*deriv(w, x)
        check(lhs == f+jet(error, k), "profile equation")
        if k:
            prev = L-2*u*deriv(u, x)
            check(f == scale(deriv(F[k-1], x), Q(1, k))+deriv(prev, x)*w,
                  "profile source derivative")
    for n in range(1, 129):
        profile_budget(n, check)
    print("OK  drift identities through order 12 and profile budgets for N=1..128")


def tests():
    count = 0

    def check(test, label):
        nonlocal count
        need(test, label)
        count += 1

    def reject(func, reason):
        try:
            func()
        except NotCertified as exc:
            check(str(exc) == reason, ("unexpected rejection", str(exc), reason))
        else:
            raise AssertionError(("missing rejection", reason))

    # Test the exact Leibniz factors on nonsymmetric, time-dependent jets.
    u = poly([[0, 0, "2/3"], [2, 0, "-3/5"], [1, 1, 2], [3, 1, 1], [4, 2, -1]])
    v = poly([[0, 1, "1/7"], [0, 2, 1], [1, 0, -1], [3, 0, "3/2"]])
    d, l = u-v, Q(2, 5)
    R = deriv(v, t, 2)-v*v*deriv(v, x, 2)
    Uerr = deriv(u, t, 2)-u*u*deriv(u, x, 2)

    def jet(p, i):
        return scale(deriv(p, x, i), l**i/factorial(i))

    fs = []
    for k in range(13):
        w = jet(d, k)
        F = -jet(R, k)
        for i in range(2, k+1):
            for a in range(i+1):
                c = (k-i+1)*(k-i+2)/l**2
                F += scale(jet(u, a)*jet(u, i-a)*jet(d, k-i+2), c)
        for a in range(k+1):
            for b in range(k+1-a):
                j = k-a-b
                F += scale(jet(u+v, a)*jet(d, b)*jet(v, j+2), (j+1)*(j+2)/l**2)
        fs.append(F)
        eq = deriv(w, t, 2)-u*u*deriv(w, x, 2)-2*k*u*deriv(u, x)*deriv(w, x)
        check(eq == F+jet(Uerr, k), "differentiated residual")
    for i in range(12):
        val = scale(deriv(fs[i], x), l/(i+1))
        extra = 2*i*deriv(u*deriv(u, x), x)*jet(d, i+1)
        check(val+extra == fs[i+1], "one derivative on the zero graph")
    print("OK  weighted PDE and source derivatives through order 12")
    r = sp.symbols("r")
    check((3+r/(1-r)).subs(r, Q(1, 2)) == 4, "sum b")
    check((2/(1-r)**3).subs(r, Q(1, 2)) == 16, "shifted sum")
    for m in range(1, 129):
        P = 16*(m+1)
        check(64*m*m+192 < P*P, "forcing bound")
        check(11+2*(2*m+1) <= P, "regular phase")
        check(4*P-4 > 3*P, "outgoing barrier")
        check(3*P+64*P**2 < 128*P**2, "transition factor")
        for k in range(m+1):
            check(k <= m and Q(1, 2**m) <= Q(1, 2**max(k-2, 0)), "bootstrap")
    drift_tests(check)
    for n in (1, 2, 3, 5, 12, 37, 128):
        windows = profile(n, DEFAULT_POLY)
        check(len(windows) == n and 0 < windows[0][0] < windows[-1][1] < 1, "endpoints")
        check(all(a < b and (b-a)*2**n <= 1 for a, b in windows), "profile widths")
        check(all(a[1] < b[0] for a, b in zip(windows, windows[1:])), "profile gaps")
    reject(lambda: profile(0, DEFAULT_POLY), "profile count")
    reject(lambda: profile(3, [0, 0, 0, "1/4"]), "perturbation derivative 2")
    print("OK  profile brackets, derivative bounds and rejection")
    show_profile(3, DEFAULT_POLY)
    p = poly([[2, 0, 2], [1, 2, "1/3"], [0, 3, "-3/7"]])
    for i in range(-6, 7):
        for j in range(8):
            X, T = (Q(i-1, 5), Q(i+2, 5)), (Q(j, 9), Q(j+1, 9))
            a, b = bounds(terms(p), X, T)
            for xx in X+(sum(X)/2,):
                for tt in T+(sum(T)/2,):
                    v0 = 2*xx**2+xx*tt**2/3-3*tt**3/7
                    check(a <= v0 <= b, "box enclosure")
    data = example()
    print(verify(data))
    check(node(data)[-1] == Q(1, 64), "accepted nonzero residual")
    reject(lambda: node(dict(data, eta="1/1099511627776")), "residual")
    reject(lambda: node(dict(data, delta="1/1024")), "base difference")
    reject(lambda: node(dict(data, walls=[[0,"-3/4","3/4"],["1/16","-23/32","23/32"]])),
           "left speed")
    reject(lambda: node(dict(data, mode="bracket", windows=[["1/64","1/32"]])),
           "crossing velocity")
    # These test only the sign-window and nesting subroutines, not a PDE certificate.
    line = poly([[0, 0, 1], [0, 1, -2]])
    verify_windows(line, [(Q(2, 5), Q(3, 5))], ONE, "bracket", 8, Q(1, 64), 16)
    prev = (1, p, Q(1, 16), [(Q(1, 8), Q(1, 4))], ONE, "bracket", 2)
    curr = (2, p, Q(1, 64), [(Q(1, 7), Q(1, 5)), (Q(2, 5), Q(3, 5))], ONE, "bracket", 2)
    nested(prev, curr)
    reject(lambda: nested(prev, (2, p, Q(1, 8))+curr[3:]), "non-nested data")
    reject(lambda: nested(prev, curr[:3]+(prev[3]+[curr[3][1]],)+curr[4:]), "non-nested windows")
    # A difference small through order 2 on [-2,2], too large in order 3.
    gap = poly([[9, 0, "1/250000"]])
    check(9*8*2**7*Q(1, 250000) < prev[2]-curr[2] < 9*8*7*2**6*Q(1, 250000), "last order matters")
    reject(lambda: nested(prev, (2, p+gap)+curr[2:]), "non-nested data")
    print("OK  rational boxes, acceptance, rejection, sign windows and nesting")
    print("PASS  %d exact checks (SymPy %s)" % (count, sp.__version__))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--file", type=Path, help="single JSON node or finite prefix")
    group.add_argument("--example", action="store_true", help="print the page 26 example as JSON")
    group.add_argument("--profile", type=int, metavar="N", help="Theorem E for N zeros")
    parser.add_argument("--perturb", help="JSON coefficients in ascending order for --profile")
    args = parser.parse_args()
    if args.perturb is not None and args.profile is None:
        parser.error("--perturb requires --profile")
    if args.example:
        print(json.dumps(example(), indent=2))
    elif args.profile is not None:
        try:
            c = DEFAULT_POLY if args.perturb is None else json.loads(args.perturb)
            show_profile(args.profile, c)
        except (NotCertified, ValueError, TypeError, ZeroDivisionError) as exc:
            parser.exit(1, "Not certified: %s\n" % exc)
    elif args.file:
        try:
            print(verify(json.loads(args.file.read_text(encoding="utf-8"))))
        except (NotCertified, ValueError, TypeError, ZeroDivisionError) as exc:
            parser.exit(1, "Not certified: %s\n" % exc)
    else:
        tests()


if __name__ == "__main__":
    main()
