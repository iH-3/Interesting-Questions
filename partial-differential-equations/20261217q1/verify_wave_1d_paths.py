#!/usr/bin/env python3
"""20261217q1, manuscript 43. Python 3.9+ and SymPy.

Exact identities, constants, finite concatenation and scaling checks only.
See the paper for the estimates, compactness and infinite-path arguments.
"""
from fractions import Fraction as Q
from itertools import product
import sympy as S

checks = 0


def check(test, name):
    global checks
    if not test:
        raise AssertionError(name)
    checks += 1


def zero(expr, name):
    check(S.simplify(expr) == 0, name)


def wave_identities():
    x, t = S.symbols("x t")
    u, e, phi = [S.Function(k)(x, t) for k in ("u", "e", "phi")]
    p, w = u.diff(t), u.diff(x)
    P, Q1 = S.symbols("P Q", positive=True)

    def D(f, sign):
        return f.diff(t) + sign*u*f.diff(x)

    for s in (-1, 1):
        for f in (u, e):
            expr = D(D(f, s), -s) - s*D(u, -s)*f.diff(x)
            zero(expr.subs(f.diff(t, 2), u**2*f.diff(x, 2)), "transport (8),(19)")
    # Verify the mixed coordinate derivatives using both integrability equations.
    xm, tm = S.symbols("xm tm")
    # Differentiate x_xi=-u t_xi in eta, x_eta=u t_eta in xi.
    sol = S.solve([xm+P*Q1*D(u, 1)/u**2+u*tm,
                   xm-P*Q1*D(u, -1)/u**2-u*tm], (xm, tm))
    zero(sol[xm]+P*Q1*w/u, "x mixed")
    zero(sol[tm]+P*Q1*p/u**3, "t mixed")
    zero((-P)*(Q1/u)-Q1*(P/u)+2*P*Q1/u, "area")
    for g in (S.Integer(1), phi):
        f = u**2*g
        mixed = (P*Q1*(-f.diff(x, 2)+f.diff(t, 2)/u**2)
                 + f.diff(x)*sol[xm]+f.diff(t)*sol[tm])
        target = (g.diff(t, 2)-u**2*g.diff(x, 2)+3*p*g.diff(t)/u
                  - 5*u*w*g.diff(x)-4*w**2*g)
        zero(mixed.subs(u.diff(t, 2), u**2*u.diff(x, 2))/(P*Q1)-target,
             "mixed test (11)")

    A, h = S.symbols("A h", positive=True)
    zero(h**2/A-(u/A)**2*(A*h)**2/A/u**2, "equation scale (22)")
    zero(A*h/A-h, "slope scale (22)")
    zero(h/(A*h)*A-1, "integrated slope")
    a, b, r = S.symbols("a b r", positive=True)
    F = a*t+b*t**2/2
    zero(4*F.subs(t, r/2)-F.subs(t, r)-a*r, "primitive (25)")
    zero(2*(a+b*r/2)-(a+b*r)-a, "affine extrapolation (30)")
    # Extrapolation by a broken line. Jump and endpoint masses.
    left = -(b-r)/(b-a)
    right = (r-a)/(b-a)
    zero(right-left-1, "kernel slope jump")
    zero(left*(r-a)-right*(r-b), "kernel continuity")
    zero(-left+1+right-2, "kernel total variation")
    zero(S.Rational(1, 1)/(1-S.Rational(8, 16))-2, "absorption (20)")


def comparison():
    s, u, v = S.symbols("s u v", real=True)
    tangent = 1+s*(u-v)/2
    zero(tangent**2-(1+s*u)*(1-s*v)-s**2*(u+v)**2/4, "gap (27)")
    # u=1/l, v=1/r, one equals 1. Check both ranges with rational arithmetic.
    check(Q(6, 5)**4 > Q(3, 2), "amplitude bound (26)")
    check(8*(1+Q(1, 4)) == 10, "gap denominator (27)")
    for j, k in product(range(-16, 17), range(33)):
        z, b = Q(j, 32), Q(k, 32)
        for p, q in ((1, b), (b, 1)):
            A = 1+z*(p-q)/2
            check(A-z*z/10 > 0 and (A-z*z/10)**2 >= (1+z*p)*(1-z*q),
                  "rational envelope (27)")
    check(1-4*Q(1, 32) > Q(5, 8), "oscillation (25)")
    check(Q(6, 5)**3*10*Q(33, 32)/512 < Q(1, 2), "s margin (29)")
    check(Q(1, 2)**2-4*Q(1, 64) > Q(1, 4)**2, "lower y margin")
    check(8**2+4*Q(1, 64) < 10**2, "upper y margin")
    eps = Q(1, 32)
    check(1-eps > Q(1, 2), "no lower exit")
    check(Q(2, 8)+eps < 1, "slope not unit time derivative")
    check(1+(8-1-eps)/2-eps > 4, "midpoint (30)")
    check(Q(4, 16)+Q(2, 64)+4*eps < 1, "upper exit impossible")
    check(1+32-eps > 8 and Q(32, 8) > 1, "length choice")
    check(Q(6, 5)*Q(1, 4) == Q(3, 10), "central displacement")
    check(2-2*Q(1, 4)*Q(1, 1000)-Q(1, 2) > Q(6, 5), "amplitude exit")
    check(Q(1, 1000)/4 < Q(1, 8)**2/10 == Q(1, 640), "gap contradiction")
    for n in range(1, 4096):
        k = (n+1).bit_length()-2
        check(2**(k+1)-1 <= n and 4*2**k >= n, "completed dyadic group (5)")


def model_and_profiles():
    z, t, r = S.symbols("z t r", real=True)
    q = S.exp(-z**2/2)
    dxq = q.diff(z)/q
    zero(dxq+z, "separated slope")
    zero(q*(dxq.diff(z)/q)+1, "separated equation")
    Y = S.Function("Y")(t)
    zero((2*Y.diff(t)**2+Y**4).diff(t).subs(Y.diff(t, 2), -Y**3), "oscillator energy")
    H = S.sqrt(2)*S.integrate(1/S.sqrt(1-r**2), (r, 0, 1))
    zero(H-S.pi/S.sqrt(2), "phase length after r=Y^2")
    inc = S.integrate(t, (t, 0, H/2))+S.integrate(H-t, (t, H/2, H))
    zero(inc-S.pi**2/8, "separated optimum")
    zero(2*inc-S.pi**2/4, "separated spread")
    for directions in product((-1, 1), repeat=4):
        steps = S.symbols("a:4")
        log_j = [eps*x for eps, x in zip(directions, steps)]
        zero(sum(eps*x for eps, x in zip(directions, log_j))-sum(steps), "signed (36)")
    v, J, C, n, l = S.symbols("v J C n l", positive=True)
    beta = v/J
    lam = l**2*n
    amp = C*S.sqrt(J)*(lam/beta)**S.Rational(1, 4)
    zero(amp-C*J**S.Rational(3, 4)*(lam/v)**S.Rational(1, 4), "final value")
    zero(amp*S.sqrt(lam*beta)-C*(J*v)**S.Rational(1, 4)*lam**S.Rational(3, 4),
         "final time derivative")
    zero(-lam*v*(t/S.sqrt(n))**2/(2*J)+(l*S.sqrt(beta)*t)**2/2, "profile phase")
    zero(lam*amp/(J*n**S.Rational(5, 4))-C*(J*v)**(-S.Rational(1, 4))*l**S.Rational(5, 2),
         "profile slope (40)")
    M = S.Matrix([[S.sqrt(i)*i**k for i in (1, 2, 3)] for k in range(3)])
    c = S.Matrix([1, -S.sqrt(2), 1/S.sqrt(3)])
    zero(M[:2, :2].det()-S.sqrt(2), "two corrections")
    check(M*c == S.Matrix([0, 0, 2]), "profile constraints")
    check([M[2, i]*c[i] for i in range(3)] == [1, -8, 9], "nonzero interval (42)")
    alpha = S.symbols("alpha", positive=True)
    p = 2/(1-4*alpha)
    zero(p*(S.Rational(1, 4)-alpha)-S.Rational(1, 2), "strong endpoint (39)")
    zero(1/p-(S.Rational(1, 2)-2*alpha), "weak endpoint (43)")
    for k in range(3):
        zero((lam**(S.Rational(1, 4)+S.Rational(k, 2))/n)
             / n**(-S.Rational(3, 4)+S.Rational(k, 2))-l**k*S.sqrt(l),
             "orders (41)")
    for i in range(1, 32):
        a = Q(i, 128)
        qstar = 2/(1-4*a)
        for dq in (Q(-1, 4), Q(0), Q(1, 4)):
            power = (Q(1, 4)-a)*(qstar+dq)-Q(1, 2)
            check((power > 0)-(power < 0) == (dq > 0)-(dq < 0), "threshold signs")


def main():
    wave_identities()
    print(f"PASS: {checks} differential, scaling and interpolation identities")
    saved = checks
    comparison()
    print(f"PASS: {checks-saved} rational comparisons and dyadic group checks")
    saved = checks
    model_and_profiles()
    print(f"PASS: {checks-saved} separated model, profile and endpoint checks")
    print(f"PASS: {checks} checks in total")


if __name__ == "__main__":
    main()
