#!/usr/bin/env python3
"""20261217q1, manuscript 44. Python 3.9+, SymPy.

All tests use exact arithmetic. These tests cover formulas and powers.
Existence, passage to the limit and local realization are proved in the paper.
"""
from fractions import Fraction as Q
import sympy as S

count = 0


def check(condition, label):
    global count
    if not condition:
        raise AssertionError(label)
    count += 1


def zero(expr, label):
    check(S.simplify(expr) == 0, label)


def transform():
    B, x, L = S.symbols("B x L", positive=True)
    t, s, r = S.symbols("t s r", real=True)
    Y = S.Function("Y")(s, t)
    eps = B**-2
    U = B*x*Y
    W = B*Y+Y.diff(s)/B

    def dx(g):
        return g.diff(x)+g.diff(s)/(B**2*x)

    zero(dx(U)-W, "physical slope")
    zero(dx(W)*B*x-Y.diff(s)-eps*Y.diff(s, 2), "logarithmic slope")
    zero((U.diff(t, 2)-U**2*dx(dx(U)))/(B*x)
         - (Y.diff(t, 2)-Y**2*(Y.diff(s)+eps*Y.diff(s, 2))), "equation (2)")
    R = S.Function("r")(t)
    X = S.exp(B*R)
    zero(X.diff(t)/(B*X)-R.diff(t), "path speed")
    zero((r+L/2).subs(r, L/2)/B-L/B, "right edge")
    zero((r+L/2).subs(r, -L/2)/B, "left edge")
    zero((Y.diff(t)/Y**2).diff(t)+2*Y.diff(t)**2/Y**3
         - Y.diff(t, 2)/Y**2, "curvature split")
    P = S.Function("P")(t)
    zero((P*R).diff(t)-P.diff(t)*R-P*R.diff(t), "time primitive")
    u = S.Function("u")(x, t)
    p, w = u.diff(t)/u, u.diff(x)
    for sig in (1, -1):
        A, C = p+sig*w, p-sig*w
        expr = A.diff(t)-sig*u*A.diff(x)+C*(A+C)/2
        zero(expr.subs(u.diff(t, 2), u**2*u.diff(x, 2)), "transport (24)")


def energy():
    e, nu = S.symbols("eps nu", positive=True)
    s, t = S.symbols("s t")
    Y = S.Function("Y")(s, t)
    a, Z, W = Y**2+nu, Y.diff(s), Y.diff(s, 2)
    V = Z+e*W
    zero((a*V).diff(s)-a*V.diff(s)-2*Y*Z*V, "first source")
    zero((a*V).diff(s, 2)-a*V.diff(s, 2)
         -4*Y*Z*V.diff(s)-2*(Z**2+Y*W)*V, "second source")
    y, g, gtt, h_tt = S.symbols("y g gtt h_tt")
    A0 = nu+y**2
    g1 = (2*y*g**2-gtt)/A0
    z0, w0 = g+e*g1, -g1
    zero(e*w0+z0-g, "initial correction")
    zero((gtt+e*h_tt-2*y*z0*(e*w0+z0)-A0*w0)/(e*A0)
         -(h_tt-2*y*g1*g)/A0, "third derivative at s=0")
    rho = S.Function("rho")(t)
    f = S.Function("f")(s, t)
    ft, fs = f.diff(t), f.diff(s)
    E = rho**2*(ft**2+e*a*fs**2)/2
    R = a*(e*fs.diff(s)+fs)-ft.diff(t)
    # Preserve the t-divergence before using the endpoint conditions.
    zero(E.diff(s)+rho**2*a*fs**2-rho**2*R*fs
         -e*rho**2*a.diff(s)*fs**2/2+2*rho*rho.diff(t)*ft*fs
         -(rho**2*ft*fs).diff(t), "weighted energy (16)")
    for k in range(1, 16):
        for j in range(1, k+1):
            for l in range(j+1):
                high = [l, j-l, k-j+2]
                if k >= 3:
                    check(min(l, j-l) <= k-2, "one factor vanishes to first order")
                    if j >= 2:
                        check(max(high) <= k and high.count(k) <= 1,
                              "no quadratic top order")


def powers():
    # Numbers denote the exponent in an upper bound by a constant times h^power.
    g0, g1, g2 = Q(-3, 2), Q(-7, 2), Q(-11, 2)
    scale, eps = Q(5, 2), 5
    check(min(2*(g0-1)+1, eps+2*g1+1) == -4, "initial E1")
    check(min(2*(g1-1)+1, eps+2*g2+1) == -8, "initial E2")
    z2 = min(g0+Q(1, 2), scale/2-2)
    w2 = min(g1+Q(1, 2), scale/2-4)
    zi, wi = (z2-2)/2, (w2-4)/2
    check((z2, w2, zi, wi) == (-1, -3, g0, g1), "(13),(14)")
    r1 = zi+min(eps+w2, z2)
    r2 = min(zi+w2, zi+Q(eps, 2)-4, 2*zi+z2,
             2*zi+eps+w2, wi+z2, wi+eps+w2)
    check((r1, r2) == (Q(-5, 2), Q(-9, 2)), "source powers (15)")
    for k, cost in ((1, r1), (2, r2)):
        check(scale+2*cost+4*k == Q(3, 2), "integrated sources")
        check(scale-Q(3, 2) == 1, "integrated coefficient")
    check(scale+zi == 1 and scale-2 == Q(1, 2), "moving path error (18)")
    check(-scale*Q(-1, 5) == Q(1, 2), "D and M exponent")
    check(2-scale == Q(-1, 2) == scale-3, "exponential weight balance")
    n = S.symbols("n", nonnegative=True)
    margin = (3*128*(n+1)/8-2*(4*n+1)-3*(4*n+2)).expand()
    zero(margin-28*n-40, "causal margin (22)")


def moment():
    # Compactly supported polynomial on [1/4,1/2], only for moment checks.
    x = S.symbols("x")
    a, b, m = S.Rational(1, 4), S.Rational(1, 2), S.Rational(3, 8)
    psi = ((x-a)*(b-x))**4
    for k in range(4):
        for endpoint in (a, b):
            zero(psi.diff(x, k).subs(x, endpoint), "zero endpoint derivatives")
    dp = psi.diff(x)
    I = S.integrate(dp**2, (x, a, b))
    # Independent beta-integral calculation with z=(x-a)/(b-a).
    beta = lambda j, k: S.factorial(j-1)*S.factorial(k-1)/S.factorial(j+k-1)
    zero(I-16*(b-a)**15*(beta(7, 7)-4*beta(8, 7)+4*beta(9, 7)), "square moment")
    J = S.integrate(dp, (x, a, m))-S.integrate(dp, (x, m, b))
    zero(J-2*psi.subs(x, m), "absolute first moment")
    K = 1/S.sqrt(2*I)
    zero(-1+2*K**2*I, "cancellation (5)")
    zero(2*K**2*I-1, "concentrated mass (25)")
    check(K*J > 0, "positive normalized primitive (6)")
    z = S.symbols("z", real=True)
    for sign in (1, -1):
        y = 1+sign*z
        zero((y.diff(z)/y**2).diff(z)+2/y**3, "regular part (25)")
    zero(-2+2*(2*K**2*I), "atomic part (25)")
    t = S.symbols("t")
    F = S.Function("F")
    antiperiodic = lambda j: (-1)**j*F(t)
    for j in range(4):
        zero(antiperiodic(j)+antiperiodic(j+1), "paired rounds (21)")
    print("polynomial probe: I =", I, "J =", J, "k* J =", S.simplify(K*J))


if __name__ == "__main__":
    for part in (transform, energy, powers, moment):
        old = count
        part()
        print(f"PASS: {part.__name__}, {count-old} exact checks")
    print(f"PASS: {count} checks in total")
