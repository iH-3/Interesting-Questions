"""Exact algebra checks for note 51. Run with Python 3.9+ and SymPy.
The geometric, compactness, integration and continuation arguments are in the note.
Each failed identity aborts with the group and the residual, even under python -O.
"""
from collections import Counter
from itertools import product
import sympy as s

counts = Counter()


def check(group, claim):
    if not bool(claim):
        raise ArithmeticError((group, claim))
    counts[group] += 1


def zero(group, expression):
    residual = s.factor(expression)
    if residual != 0:
        raise ArithmeticError((group, residual))
    counts[group] += 1


def deriv(expr, rules):
    return sum(s.diff(expr, key) * value for key, value in rules.items())


def transport():
    u, a, w, b, c, j = s.symbols("u a w b c j", positive=True)
    for sign, direction in product((-1, 1), repeat=2):
        R, S = a + sign*u*w, a - sign*u*w
        # a=u_t, w=u_x, b=u_xx, c=u_xt. The PDE eliminates u_tt.
        rules = {u: R, w: c + sign*u*b, a: u**2*b + sign*u*c,
                 j: sign*w*j}
        zero("transport", deriv(S, rules) + sign*w*R)
        zero("transport", deriv(j*S, rules) + 2*j*u*w**2)
        k = direction*j*S
        zero("transport", direction*deriv(k, rules)/u + 2*j*w**2)
        zero("transport", direction*deriv(u**2/j**4, rules)/u - 2*k/j**5)
        zero("transport", direction*deriv(s.log(j), rules)/u - direction*sign*w/u)


def chart():
    u, a, w, b, c, P, Q = s.symbols("u a w b c P Q")
    dp = {u: P*(a/u-w), a: P*(u*b-c), w: P*(c/u-b), Q: -P*Q*w/u}
    dq = {u: Q*(a/u+w), a: Q*(u*b+c), w: Q*(c/u+b), P: P*Q*w/u}
    zero("chart", (-P)*(Q/u) - Q*(P/u) + 2*P*Q/u)
    zero("chart", deriv(-P, dq) - deriv(Q, dp))
    zero("chart", deriv(P/u, dq) + P*Q*a/u**3)
    zero("chart", deriv(Q/u, dp) + P*Q*a/u**3)
    zero("chart", deriv(deriv(u**2, dp), dq) + 4*P*Q*w**2)
    zero("chart", deriv(deriv(u**2, dq), dp) + 4*P*Q*w**2)
    # H = log(4 P Q). Only cross derivatives of P and Q are used.
    Hpq = deriv(deriv(s.log(P), dq), dp) + deriv(deriv(s.log(Q), dp), dq)
    zero("chart", Hpq + 2*P*Q*b/u)
    zero("chart", Hpq*u**2 + u**2*b*2*P*Q/u)
    zero("chart", Q/P + P/Q - 2 - (P-Q)**2/(P*Q))
    R, M = s.symbols("R M")
    zero("chart", 2*R**2/2 - 4*R*M - R*(R-4*M))


def scales():
    h, A, u, a, w, b, z, l, r = s.symbols("h A u a w b z l r", positive=True)
    zero("scales", h*a/A**2/(u/A)**2 + h*w/A/(u/A) - h*(a/u**2+w/u))
    zero("scales", (u/A)**2*h**2*b/A - (h/A)**2*u**2*b/A)
    check("scales", s.Rational(128, 128-33) < 2)
    check("scales", 32 > 4*2)
    tangent = 1 + (z/l-z/r)/2
    zero("scales", tangent**2-(1+z/l)*(1-z/r)-(z/l+z/r)**2/4)
    t, k = s.symbols("t k")
    zero("scales", (1+k*t)**2 - 1 - 2*k*(t+k*t**2/2))
    for ell, rr in [(1, 1), (1, 3), (7, 1), (1, 100)]:
        for i in range(-6, 7):
            v = s.Rational(i, 12)
            # Square the upper affine obstacle minus its quadratic gap.
            top = 1 + (v/ell-v/rr)/2 - v**2/10
            check("scales", top >= 0 and top**2 >= (1+v/ell)*(1-v/rr))


def averages():
    n = s.symbols("n", integer=True, nonnegative=True)
    C2 = s.summation(2**(-n)*(4*n+6)**2, (n, 0, s.oo))
    zero("averages", C2 - 264)
    m0 = 1/(16*C2)
    gap = m0/16
    check("averages", m0 - 2*gap - m0/8 >= 3*m0/4)
    check("averages", 3*m0/8 - gap >= m0/4)
    alpha = s.symbols("alpha", positive=True)
    zero("averages", 1/(1+alpha) + 1/(1+1/alpha) - 1)
    # Compact exponent sets with lower endpoints approaching -1.
    for i in [1, 2, 5, 10, 100, 1000]:
        low = -1+s.Rational(1, i)
        beta = (1-low)/2
        lam = (1-beta)/4
        p = 1 + lam
        check("averages", p > 1 and beta*(1+lam)*p < 1)
        check("averages", 5/lam > 0 and p/(p-1) > 1)
    a, b, t = s.symbols("a b t", positive=True)
    zero("averages", s.integrate(s.log(b/t), (t, a, b)) - b + a + a*s.log(b/a))


def local_solution():
    x, t, z, m = s.symbols("x t z m", positive=True)
    lam, d = 1+m, m*(1-m)/(2-m)
    F = s.Function("F")
    # Differentiate the ansatz in physical coordinates before evaluating x.
    U = t**m*F(x/t**lam)
    raw = (s.diff(U, t, 2)-U**2*s.diff(U, x, 2)).subs(x, z*t**lam)
    raw = s.simplify(raw.doit()/t**(m-2))
    ode = ((lam*z)**2-F(z)**2)*s.diff(F(z), z, 2)
    ode += lam*(2-m)*z*s.diff(F(z), z)+m*(m-1)*F(z)
    zero("local", raw-ode)
    zero("local", lam*(2-m)*d + m*(m-1)*lam)
    zero("local", s.diff(t**lam, t) - t**m*lam)
    zero("local", t**m*d/t**lam - d/t)
    r, v, w = s.symbols("r v w")
    alpha = (2-m)/(2*(lam-d))
    denom = (lam-d-v)*(lam*(2+r)+r*(d+v))
    num = lam*(2-m)*(1+r)*(d+w)+m*(m-1)*(lam+r*(d+v))
    G = alpha*w-num/denom
    zero("local", (lam*(1+r))**2-(lam+r*(d+v))**2-r*denom)
    for expr in [G, s.diff(G, v), s.diff(G, w)]:
        zero("local", expr.subs({r: 0, v: 0, w: 0}))
    zero("local", G.subs({m: 0, v: 0, w: 0}))

    # Independently build Taylor jets directly from (16).
    for mm in [s.Rational(1, 16), s.Rational(1, 100)]:
        a, b = lam.subs(m, mm), d.subs(m, mm)
        f = a + b*r
        def residual(y):
            return s.Poly(((a*(1+r))**2-y**2)*s.diff(y, r, 2)
                          +a*(2-mm)*(1+r)*s.diff(y, r)+mm*(mm-1)*y, r)
        for i in range(2, 11):
            coefficient = 2*a*(a-b)*i*(i-1)+a*(2-mm)*i
            check("jets", coefficient > 0)
            f -= residual(f).nth(i-1)/coefficient*r**i
        for i in range(10):
            zero("jets", residual(f).nth(i))


if __name__ == "__main__":
    for group in [transport, chart, scales, averages, local_solution]:
        group()
    for group, total in counts.items():
        print(f"{group}: {total} exact checks")
    print(f"PASS: {sum(counts.values())} exact checks. Analytic arguments are in note 51.")

