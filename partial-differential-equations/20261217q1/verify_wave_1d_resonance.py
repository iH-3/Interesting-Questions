#!/usr/bin/env python3
"""20261217q1, manuscript 38. Python 3.9+, SymPy, mpmath.

Exact identities first. The independent Taylor integration at the end is
only a numerical cross-check. Neither section tests global regularity.
"""
import sympy as S
from mpmath import mp

Q = S.Rational
count = 0


def check(test, label):
    global count
    if not test:
        raise AssertionError(label)
    count += 1


def zero(expr, label):
    check(S.cancel(expr) == 0, label)


z, t = S.symbols("z t")
q = S.exp(-z**2 / 2)
p = S.Function("p")(z)


def dx(f):
    return f.diff(z) / q


def L(f):
    return f.diff(z, 2) - z * f.diff(z) - f


zero(dx(q * p) - p.diff(z) + z * p, "physical first derivative")
zero(q * dx(dx(q * p)) - L(p), "physical second derivative")
for m in range(85):
    hm = S.hermite_prob(m, z)
    zero(L(hm) + (m + 1) * hm, ("Hermite", m))
h = S.hermite_prob(14, z)
h = h / h.subs(z, 0)
zero(h.diff(z, 2).subs(z, 0) + 14, "curvature")
zero(dx(dx(q * h)).subs(z, 0) + 15, "speed curvature")
print("OK  optical coordinate, Hermite modes 0 through 84, physical curvatures")

Y, lam = S.symbols("Y lam")
xi = 1 - Y**4
energy = (1 - Y**4) / 2
zero(xi.diff(Y)**2 * energy - 8 * Y**2 * xi * (1 - xi), "xi prime")
zero(xi.diff(Y, 2) * energy - xi.diff(Y) * Y**3 - Y**2 * (4 - 10 * xi),
     "xi double prime")
u = (1 + S.sqrt(1 + 8 * lam)) / 8
w = (1 - S.sqrt(1 + 8 * lam)) / 8
zero(u + w - Q(1, 4), "hypergeometric sum")
zero(u * w + lam / 8, "hypergeometric product")
for e in (0, Q(1, 2)):
    zero((Q(1, 2) + 2 * e) - (u + e) - (w + e) - Q(1, 4),
         "exponent at one")

# Products after the Gamma reflection and shift identities.
X = S.symbols("X", real=True)
Z = S.pi / 4 - X
ad = S.sqrt(2) * S.cos(X) * S.cos(Z)
bc = S.sqrt(2) * S.sin(X) * S.sin(Z)
zero(S.trigsimp(ad - bc) - 1, "determinant")
zero(S.trigsimp(ad + bc - S.sqrt(2) * S.cos(X - Z)), "half trace")
A, B, C = S.symbols("A B C", nonzero=True)
D = (1 + B * C) / A
F = S.Matrix([[A, B], [C, D]])
J = S.diag(1, -1)
M = J * F.inv() * J * F
d = A * D + B * C
for value in M - S.Matrix([[d, 2 * B * D], [2 * A * C, d]]):
    zero(value, "monodromy")
for value in M**2 - 2 * d * M + S.eye(2):
    zero(value, "characteristic polynomial")
for value in F * M[:, 0] - S.Matrix([A * (2 * d - 1), C * (2 * d + 1)]):
    zero(value, "second crossing")
check(Q(35, 3)**2 < 137 < 12**2, "angle for mode 14")
check(S.sqrt(2) * S.cos(S.pi/12) > Q(5, 4), "rho exceeds 2")
check(2 * S.sqrt(2) > 1 + S.sqrt(2), "weighted spectral gap")
print("OK  hypergeometric reduction, half trace, reflection, two crossing vectors")

# Xr stands for rho**j. Advancing a crossing sends Xr to rho*Xr.
r, Xr = S.symbols("r Xr", positive=True)
d = -(r + 1/r) / 2
sj = (Xr - r/Xr) / (r - 1)
rj = (Xr + r/Xr) / (r + 1)


def advance(f):
    return f.subs(Xr, r * Xr)


for seq, initial in ((sj, 1 - 2*d), (rj, -1 - 2*d)):
    zero(seq.subs(Xr, r) - 1, "first crossing")
    zero(seq.subs(Xr, r**2) - initial, "second crossing sign")
    zero(advance(advance(seq)) + 2*d*advance(seq) + seq, "recurrence")
zero(advance(sj) - sj - Xr - 1/Xr, "gap deficit")
zero(advance(rj) - rj - (r-1)/(r+1)*(Xr-1/Xr), "speed increment")
zero(advance(sj) - r*sj - (r+1)/Xr, "curvature growth")
zero(S.limit(sj/Xr, Xr, S.oo) - 1/(r-1), "limiting shift")
zero(S.limit(rj/Xr, Xr, S.oo) - 1/(r+1), "limiting speed")
zero((1 - 1/r)/(r-1) - 1/r, "limiting gap deficit")
b, c = S.symbols("b c", positive=True)
zero((b/c)*(b*c**2)**Q(5, 4)/(b**3*c**2)**Q(3, 4) - 1, "invariant")
zero(S.sqrt(2)*(1/S.sqrt(2))**Q(1, 2) - 2**Q(1, 4), "leading factor")
print("OK  closed formulas, gap and speed increments, limits, scaling invariant")

# The ordered triples have exactly three terms involving the top index.
for k in range(2, 49):
    triples = [(i, j, k-i-j) for i in range(k+1) for j in range(k+1-i)]
    lower = [(i, j, l) for i, j, l in triples if max(i, j, l) < k]
    check(len(triples) - len(lower) == 3, ("linear terms", k))
    check(sum(min(ijk) == 0 for ijk in lower) == 3*(k-1), ("two terms", k))
    check(len(lower) == 3*(k-1) + (k-1)*(k-2)//2, ("majorant", k))
    check(all(14*i + 14*j + 14*l == 14*k and (1+l)**2 <= k**2
              for i, j, l in lower), ("degree, loss", k))
    check(all((2*i-1) + 2*j + 2*l == 2*k-1
              for i, j, l in lower if i), ("difference rate", k))
    check(all(sum(ii == i for ii, j, l in lower) == k-i+1
              for i in range(1, k)), ("difference kernel", k))
    check((14*k)*(14*k-1) <= 196*k*k, ("coefficient norm", k))
V, tz, tr, s = S.symbols("V tz tr s")
den = 1 - V**2 * tz**2
zero(V**2*(s - tz/tr)**2 * tr**2/den - 1/den -
     (V**2*tr**2/den*s**2 - 2*V**2*tz*tr/den*s - 1),
     "flattened principal symbol")
print("OK  cubic index sets through order 48, shifted weights, flattened equation")
print("PASS  %d exact checks (SymPy %s)" % (count, S.__version__))


def integrate_half_period(P, nsteps=48, order=40):
    """Taylor steps for Y''=-Y^3 and two columns of y''=-17Y^2 y."""
    step = P / (2 * nsteps)
    state = [(mp.mpf(1), mp.mpf(0)), (mp.mpf(1), mp.mpf(0)),
             (mp.mpf(0), mp.mpf(1))]
    for _ in range(nsteps):
        polys = [list(pair) for pair in state]
        ysquared = []
        for k in range(order-1):
            ysquared.append(mp.fsum(polys[0][j]*polys[0][k-j] for j in range(k+1)))
            for poly, factor in zip(polys, (1, 17, 17)):
                term = mp.fsum(ysquared[j]*poly[k-j] for j in range(k+1))
                poly.append(-factor*term / ((k+1)*(k+2)))
        state = [mp.polyval(poly[::-1], step, derivative=True) for poly in polys]
    return state


def numerical_check():
    mp.dps = 60
    P = mp.beta(mp.mpf(1)/4, mp.mpf(1)/2) / mp.sqrt(2)
    (Y0, Yp), (A0, C0), (B0, D0) = integrate_half_period(P)
    u, w = (1 + mp.sqrt(137))/8, (1 - mp.sqrt(137))/8
    g = mp.gamma
    A1 = g(.5)*g(.25)/(g(.5-u)*g(.5-w))
    B1 = g(1.5)*g(.25)/(mp.sqrt(2)*g(1-u)*g(1-w))
    C1 = -g(.5)*g(-.25)/(mp.sqrt(2)*g(u)*g(w))
    D1 = -g(1.5)*g(-.25)/(2*g(u+.5)*g(w+.5))
    d0 = A0*D0 + B0*C0
    d1 = mp.sqrt(2)*mp.cos(mp.pi*mp.sqrt(137)/4)
    rho = -d0 + mp.sqrt(d0*d0-1)
    err = max(map(abs, (Y0, Yp+1/mp.sqrt(2), A0-A1, B0-B1, C0-C1, D0-D1,
                        d0-d1, A0*D0-B0*C0-1)))
    if err >= mp.mpf("1e-38") or not (A0 > 0 and C0 > 0 and rho > 2):
        raise AssertionError(("numerical comparison", err))
    print("NUMERIC ONLY  60 digits, 48 Taylor steps of order 40, discrepancies < 1e-38")
    for label, val in zip(("P", "A", "C", "d", "rho"), (P, A0, C0, d0, rho)):
        print("  %s = %s" % (label, mp.nstr(val, 16)))


if __name__ == "__main__":
    numerical_check()
