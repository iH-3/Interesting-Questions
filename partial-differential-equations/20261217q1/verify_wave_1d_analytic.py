#!/usr/bin/env python3
"""20261217q1, manuscript 39. Python 3.9+, SymPy for the self-tests.

To check ONE node (m=1, b=(2,), n=6, B=2, B_0=2, B_1=1):
    python3 verify_wave_1d_analytic.py --node 1 6 2 2 2,1

The b coefficients and B_k bounds are comma-separated. All signs are
computed by integer arithmetic. No finite node certifies a singularity.
The O(n^2)-order jets require large amounts of work at large n.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb, factorial, lcm


def require(value, label):
    if not value:
        raise AssertionError(label)


def derivative_bounds(b, m):
    d = len(b) - 1
    row = list(b)
    scale = Q(1)
    for k in range(m+1):
        yield scale * max(map(abs, row), default=Q(0))
        row = [v-u for u, v in zip(row, row[1:])]
        scale *= Q(max(0, d-k), 2)


def bernstein_power(b):
    """Ordinary coefficients of P in x, with y=(1+x)/2."""
    d = len(b) - 1
    row, p = list(b), [Q(0)]*(d+1)
    for k in range(d+1):
        c = Q(comb(d, k), 2**k) * row[0]
        for j in range(k+1):
            p[j] += c * comb(k, j)
        row = [v-u for u, v in zip(row, row[1:])]
    return p


def initial_jet(b, K):
    """D times derivatives of exp(-x^2/(1-x^2)) P at zero."""
    p = bernstein_power(b)
    D = lcm(*(c.denominator for c in p))
    # E' = -(2 x + 4 x^3 + 6 x^5 + ...) E
    ef = [1]
    for j in range(1, K+1):
        ef.append(-sum(comb(j-1, r-1)*factorial(r)*ef[j-r]
                       for r in range(2, j+1, 2)))
    pd = [int(D*c)*factorial(j) for j, c in enumerate(p)]
    return D, [sum(comb(j, i)*pd[i]*ef[j-i]
                   for i in range(min(j, len(pd)-1)+1)) for j in range(K+1)]


def time_jet(dx, D=1):
    """Return a_0,a_2,... at x=0. U[i][j]=D^(2i+1) d_t^(2i)d_x^j U."""
    K = len(dx)-1
    binom = [[comb(j, l) for l in range(j+1)] for j in range(K+1)]
    U, square = [dx], []
    for i in range(K//2):
        width = K-2*i-1
        # B[i][j] is the corresponding jet of U^2, scaled by D^(2i+2).
        for a, b, off, dst in ((U, U, 0, square), (square, U, 2, U)):
            out = [0]*width
            for k in range(i+1):
                factor = binom[2*i][2*k]
                left, right = a[k], b[i-k]
                for j in range(width):
                    out[j] += factor*sum(c*left[l]*right[j-l+off]
                                         for l, c in enumerate(binom[j]))
            dst.append(out)
    return [Q(row[0], factorial(2*i)*D**(2*i+1)) for i, row in enumerate(U)]


def composed(a, n, H=Q(1)):
    """Coefficients of the even-time Taylor series after t=H p_n(z)."""
    K = n*n
    require(len(a) >= K//2+1, "jet length")
    L = lcm(*range(1, n+1))
    c = [L//k for k in range(1, n+1)]
    base = sum(c)
    # Truncated integer powers of base*p_n, updated one power at a time.
    out, power = [Q(0)]*(K+1), [1]
    for k in range(K+1):
        if k % 2 == 0:
            factor = a[k//2]*(Q(H)/base)**k
            for i in range(k, len(power)):
                out[i] += power[i]*factor
        if k == K:
            break
        nxt = [0]*min(K+1, len(power)+n)
        for i in range(k, len(power)):
            if power[i]:
                for j in range(1, min(n, K-i)+1):
                    nxt[i+j] += power[i]*c[j-1]
        power = nxt
    return out


def sample_signs(a, n, H=Q(1)):
    coeff = composed(a, n, H)
    K = len(coeff)-1
    L = lcm(*(c.denominator for c in coeff))
    threshold = L * n**(K-1)
    weighted = [int(c*L)*n**(K-i) for i, c in enumerate(coeff)]
    signs = []
    for i in range(n):
        total = 0
        for term in reversed(weighted):
            total = total*i + term
        signs.append((total > threshold) - (total < -threshold))
    return signs


def changes(signs):
    s = [v for v in signs if v]
    return sum(a != b for a, b in zip(s, s[1:]))


def degree_threshold(d):
    # Smallest k with k^3 >= (d+1)^2.
    lo, hi = 0, d+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**3 < (d+1)**2:
            lo = mid
        else:
            hi = mid
    return 2**hi


def node(m, n, B, b, bounds, report=True):
    require(m >= 1 and n >= 2 and B > 0 and b and min(b) > 0, "node domain")
    require(len(bounds) == m+1 and min(bounds) > 0, "need B_0 through B_m")
    d = len(b)-1
    p0 = bernstein_power(b)[0]
    norms = list(derivative_bounds(b, m))
    D, jet = initial_jet(b, n*n)
    signs = sample_signs(time_jet(jet, D), n)
    test = dict(center=p0 >= Q(1, B), derivatives=all(a <= c for a, c in zip(norms, bounds)),
                size=n >= max(m, degree_threshold(d)), count=changes(signs) >= m)
    if report:
        print("Node d=%d m=%d n=%d P(0)=%s" % (d, m, n, p0))
        print("D_k:", ", ".join(map(str, norms)))
        print("Signs:", signs, "C_n =", changes(signs))
        print("Conditions:", test)
        print("Accepted finite node:", all(test.values()))
    return all(test.values())


def scalar_coefficients(K):
    """Independent scalar recurrence for Y''=-Y^3, Y(0)=1, Y'(0)=0."""
    a = [Q(1)]
    for i in range(K//2):
        a.append(-sum(a[j]*a[k]*a[i-j-k] for j in range(i+1)
                      for k in range(i-j+1)) / ((2*i+2)*(2*i+1)))
    return a


def profile_jet(K):
    """Ordinary spatial derivatives for Q Q''=-1, Q(0)=1, Q'(0)=0."""
    a = [1, 0]
    for j in range(K-1):
        a.append(-int(j == 0)-sum(comb(j, k)*a[k]*a[j-k+2] for k in range(1, j+1)))
    return a


def tests():
    import sympy as S
    total = 0

    def check(ok, label):
        nonlocal total
        require(ok, label)
        total += 1

    u, ut, w, W, T, X, G = S.symbols("u ut w W T X G", nonzero=True)
    n = S.symbols("n", positive=True, integer=True)
    for sign in (1, -1):
        L = 2*n*u*w*W + G + sign*(ut-sign*u*w)*W
        R = (ut/u+sign*(2*n-1)*w)*sign*u*W + G
        check(S.cancel(L-R) == 0, "transport at order n")
    U = S.symbols("u0:18")
    for j in range(2, 16):
        r = sum(comb(j, i)*sum(comb(i, k)*U[k]*U[i-k] for k in range(i+1))*U[j-i+2]
                for i in range(2, j+1))
        a = 2*sum(comb(j, i)*U[i]*U[0]*U[j+2-i] for i in range(2, j+1))
        b = sum(comb(j, i)*comb(j-i, k)*U[i]*U[k]*U[j+2-i-k]
                for i in range(1, j) for k in range(1, j+1-i))
        check(S.expand(r-a-b) == 0, ("cubic identity", j))
        check(sum(Q(1, (i+1)**3*(j-i+1)) for i in range(j+1)) <= Q(3, j+1),
              ("convolution", j))
    M, Z, P = S.symbols("M Z P")
    check(S.expand(u*(P+Z)**2 - u*(2*P+Z)*Z-u*P**2) == 0, "second derivative difference")
    for m in range(14):
        for p in range(m+1):
            for k in range(m+1):
                sub = sum(comb(p, i)*comb(m-p, k-i)
                          for i in range(max(0, k+p-m), min(k, p)+1))
                check(sub == comb(m, k), "mixed derivative grouping")
    print("OK  transport, cubic forcing, convolution, mixed derivative grouping")
    x = S.symbols("x")
    for d in range(8):
        b = [Q(i*i+2, i+1) for i in range(d+1)]
        exact = sum(S.Rational(t)*comb(d, i)*(1+x)**i*(1-x)**(d-i)/2**d
                    for i, t in enumerate(b))
        check(S.expand(exact-sum(S.Rational(v)*x**i for i, v in enumerate(bernstein_power(b)))) == 0,
              "Bernstein conversion")
        row = list(b)
        for k, bound in enumerate(derivative_bounds(b, d)):
            a = [t*Q(factorial(d), 2**k*factorial(d-k)) for t in row]
            derived = sum(S.Rational(t)*comb(d-k, i)*(1+x)**i*(1-x)**(d-k-i)/2**(d-k)
                          for i, t in enumerate(a))
            check(S.expand(exact.diff(x, k)-derived) == 0 and max(map(abs, a)) == bound,
                  "Bernstein differences")
            row = [v-u for u, v in zip(row, row[1:])]
        check((degree_threshold(d).bit_length()-2)**3 < (d+1)**2 <=
              (degree_threshold(d).bit_length()-1)**3, "integer size threshold")
    b = [Q(1, 3), Q(5, 4), Q(2, 9), Q(1, 2)]
    D, jet = initial_jet(b, 12)
    poly = sum(S.Rational(v)*x**i for i, v in enumerate(bernstein_power(b)))
    f = S.exp(-x**2/(1-x**2)).series(x, 0, 13).removeO()*poly
    for i, c in enumerate(jet):
        check(S.expand(f).coeff(x, i)*D*factorial(i) == c, "cutoff jet")
    exact = [f.expand()]
    for k in range(4):
        v = sum(exact[i]*exact[j]*exact[k-i-j].diff(x, 2)
                for i in range(k+1) for j in range(k-i+1))
        exact.append(S.Poly(v.expand(), x).slice(0, 11-2*k).as_expr()/((2*k+1)*(2*k+2)))
    for fr, a in zip(time_jet(jet, D), exact):
        check(S.Rational(fr) == a.subs(x, 0), "nonsymmetric rational jet")
    print("OK  Bernstein conversion, differences, scaled integer jets, nonsymmetric data")
    profile = time_jet(profile_jet(64))
    check(profile[:5] == [1, -Q(1, 2), Q(1, 8), -Q(3, 80), Q(7, 640)], "first terms")
    check(profile == scalar_coefficients(64), "separable solution through order 64")
    for n in range(2, 6):
        c = composed(profile, n, Q(2))
        p = sum(S.Rational(1, k)*x**k for k in range(1, n+1))
        p = S.Poly(2*p/p.subs(x, 1), x)
        g = S.Poly(0, x)
        for fr in reversed(profile[:n*n//2+1]):
            g = (g*p*p + S.Rational(fr)).slice(0, n*n+1)
        check(all(S.Rational(v) == g.nth(i) for i, v in enumerate(c)), "composition")
        for i, sign in enumerate(sample_signs(profile, n, 2)):
            val = g.eval(S.Rational(i, n))
            check(sign == (0 if abs(val) <= S.Rational(1, n) else S.sign(val)), "grid threshold")
    for H, true_count, expected in ((1, 0, [0,0,0]), (2, 1, [0,0,0]),
                                    (3, 1, [0,0,1]), (7, 2, [0,0,3])):
        result = [(n, changes(sample_signs(profile, n, H))) for n in (4, 6, 8)]
        print("Separable solution H=%d: true %d, finite (n, C_n) %s" % (H, true_count, result))
        check([v for n, v in result] == expected, "finite counts including miscounts")
    check(node(1, 6, 2, [Q(2)], [2, 1]), "accepted small node")
    check(not node(1, 4, 2, [Q(1)], [2, 1], False), "rejected small node")
    D, dx = initial_jet([Q(3)], 144)
    a = time_jet(dx, D)
    counts = [changes(sample_signs(a, n)) for n in (7, 8, 12)]
    check(counts == [2, 1, 0], "nonmonotone compact-data counts")
    print("Compact data 3E, H=1, n=7,8,12: finite counts %s" % counts)
    print("PASS  %d exact checks (SymPy %s)" % (total, S.__version__))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--node", nargs=5, metavar=("m", "n", "B", "b", "bounds"))
    args = parser.parse_args()
    if args.node is None:
        tests()
    else:
        m, n, B, b, bounds = args.node
        node(int(m), int(n), int(B), [Q(s) for s in b.split(",")],
             [int(s) for s in bounds.split(",")])
