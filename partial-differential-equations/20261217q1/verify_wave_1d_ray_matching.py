#!/usr/bin/env python3
"""Symbolic checks for 20261217q1, note 63. Python 3.9+, SymPy.

This checks the algebra. It does not prove that the incident ray
reaches a zero or that the local solution is a Cauchy counterexample.
"""
import sympy as sp


def check(name, expr):
    value = sp.simplify(expr)
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def positions():
    D, t, u, mu, eps, E, J, X = sp.symbols("D t u mu eps E J X", positive=True)
    T = 12**sp.Rational(1, 4)
    a = 1/sp.sqrt(2)
    c, h = 6*D, sp.sqrt(eps/mu)
    B = D*t**3/6+c/t
    b = B.subs(t, T)
    R2 = 1-(t/T)**4
    g0 = -sp.diff(B, t)
    check("time scale", sp.sqrt(eps)/h-sp.sqrt(mu))
    check("position scale", eps**sp.Rational(3, 2)/mu**2/h**3-1/sp.sqrt(mu))
    check("transformed ray speed", h**2/eps-1/mu)
    check("shift and spatial derivative", mu**2/(sp.diff(b+mu**2*(X+J), X))-1)
    check("g0", g0-c*R2/t**2)
    check("launch coefficient squared", (2*a*u)**2*g0.subs(t, u)
          -4*a**2*c*R2.subs(t, u))
    check("slope ratio squared", a**2*c/g0-a**2*t**2/R2)
    anti = a*T**2/2*sp.asin((t/T)**2)
    check("integrated slope derivative", sp.diff(anti, t)-a*t/sp.sqrt(R2))
    check("integral endpoint", anti.subs(t, T)-sp.pi*a*T**2/4)
    check("maximum launch parameter", c/b-3*T/4)
    check("exponent deficit", anti.subs(t, T)-a*(c/b)**2/2
          -a*T**2*(8*sp.pi-9)/32)
    check("two-coordinate spatial increment", sp.sqrt(mu)*mu**2-mu**sp.Rational(5, 2))


def intersections():
    F, Ft, Fx, speed, J, c, d, mu, E, ell = sp.symbols(
        "F Ft Fx speed J c d mu E ell", positive=True)
    th = sp.solve(sp.Eq(J-F*speed, F*speed), speed)[0]
    check("time derivative", th-J/(2*F))
    check("position derivative", F*th-J/2)
    check("squared amplitude derivative", 2*F*(Ft+F*Fx)*th-(Ft+F*Fx)*J)
    check("space to d", sp.diff(c/d, d)*th/sp.sqrt(mu)
          + c*J/(2*d**2*sp.sqrt(mu)*F))
    a, y = sp.symbols("a y", positive=True)
    tau_d = -ell*sp.exp(a*d**2/2)/d**2
    comp = -2*d**2*sp.sqrt(mu)*mu**2*E*tau_d/c
    check("log compression coefficient", comp*sp.exp(-a*d**2/2)
          -2*mu**sp.Rational(5, 2)*E*ell/c)
    val = sp.sqrt(y/F)
    check("contact position coefficient", F*val**2/2-y/2)
    check("contact amplitude coefficient", (F*val)**2-F*y)
    check("release displacement", c*mu**3/(2*mu**sp.Rational(5, 2))-c*sp.sqrt(mu)/2)


def direction():
    U, x, t, xx, xt = sp.symbols("U Ux Ut Uxx Uxt", positive=True)
    R = sp.sqrt(U)
    P = R*(x+t/U)
    Q = R*(x-t/U)
    along = lambda f: (sp.diff(f, U)*(t+U*x) + sp.diff(f, x)*(xt+U*xx)
                       + sp.diff(f, t)*(U**2*xx+U*xt))
    check("amplitude transport", along(R)-P/2)
    check("opposite component transport", along(Q)-P**2/(2*R))
    H, P0, L, l, y = sp.symbols("H P0 L ell y", positive=True)
    ratio = H**2/(H+P0)**2
    old = H*(l-ratio*(l-y/(H+P0)))
    check("preceding coordinate expansion", sp.limit(old, H, sp.oo)-2*l*P0-y)
    check("one-lobe shift", (2*l*P0/L)*L-2*l*P0)


if __name__ == "__main__":
    positions()
    intersections()
    direction()

