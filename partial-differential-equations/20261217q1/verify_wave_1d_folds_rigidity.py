#!/usr/bin/env python3
"""Study 84 of 20261217q1. Run with Python 3.9+ and SymPy.
Check local identities and finite counting inequalities only.
Limit arguments, signs from geometry and uniform bounds are proved in the text.
"""
from itertools import product
from sympy import symbols, diff, factor, cancel, sqrt, Matrix

count = 0


def check(name, *expressions):
    global count
    for expression in expressions:
        if cancel(expression) != 0:
            raise AssertionError((name, factor(expression)))
    count += len(expressions)
    print(name, len(expressions), "PASS")


def derivative(f, field):
    return sum(diff(f, a)*b for a, b in field.items())


u, s, J, rho, L, beta = symbols("u s J rho L beta", positive=True)
w, p, X, Z, B, x = symbols("w p X Z B x", real=True)
# p = -u_t, X = u_xx, Z = u_xt. Test the full product rule on a generic jet.
dx = {u: w, p: -Z, w: X, x: 1}
dt = {u: -p, p: -u**2*X, w: Z, x: 0}
k = p*w/(u*beta*L**2)
C, C1, P, P1 = symbols("C C1 P P1")
for field in (dx, dt):
    field.update({C: C1*field[u], P: P1*derivative(k, field)})
check("level derivative and cutoff flux",
      derivative(p*w, dx) + w/p*derivative(p*w, dt) - (p**2-u**2*w**2)*X/p,
      derivative(C*P*p/u, dx)+derivative(C*P*w/u, dt)
      - C*P1*((p/u)**2-w**2)*X/(beta*L**2))
Q = u-x*w
jac = Matrix([[derivative(f, field) for field in (dx, dt)] for f in (w, Q)])
check("zero graph and oriented tangent map",
      1-(w/p)*p/(w-B)+B/(w-B), jac.det()+p*X,
      -p*derivative(p, dt)/u**2-p*X)

# Along a characteristic, use the jet of u_s, u_x instead of a free jet of P.
a = symbols("a", real=True)
for sig in (-1, 1):
    W = sig*w
    ray = {u: a+W*u, J: W*J, a: u**2*X+sig*u*Z,
           w: Z+sig*u*X, s: 1}
    P = a-W*u
    r = P/u
    m = J*P
    F2 = J**2*(P**2+rho**2*u**2)
    check("ray and labels %d" % sig,
          derivative(P, ray)+W*P+2*W**2*u,
          derivative(r, ray)+(r+W)*(r+2*W),
          derivative(m, ray)+2*J*W**2*u,
          derivative(F2, ray)/(2*F2)-(rho**2*r+3*rho**2*W-2*W**2*r)/(r**2+rho**2),
          derivative(J*u, ray)-m-3*W*J*u,
          derivative(J*u, ray)-m-3*sig*u*w*J,
          J**3*derivative(u/J**2, ray)-m)
    h = sqrt(u)
    hp = derivative(h, ray)
    D = h/s+P/(4*h)
    check("concavity and decay %d" % sig,
          derivative(P/h, ray)+2*hp**2/h,
          derivative(D, ray)+h/(2*s**2)+(hp-h/s)**2/(2*h))
    z = s*r
    k = s*ray[u]/u
    G = s*u/J
    check("inward flow %d" % sig,
          s*derivative(z, ray)-z+k*(k+z)/2,
          s*derivative(G, ray)/G-1-(z+k)/2,
          s*derivative(G/(z+4), ray)*(z+4)/G-((k+z+2)**2+4)/(2*(z+4)))
    R = a+W*u
    C = sig*R**2/(4*u**2*h)
    sx = {u: w, a: Z, w: X}
    ss = {u: a, a: u**2*X, w: Z}
    check("strip and Stokes %d" % sig,
          derivative(1/h, ss)+sig*derivative(h, sx)+P/(2*u*h),
          2*sig*u*C+derivative(P/h, ray),
          derivative(R, ss)-sig*u*derivative(R, sx)-W*P,
          derivative(C, ss)-sig*derivative(u*C, sx)
          -R*w*P/(2*u**2*h)+5*sig*R**2*P/(8*u**3*h)+w*R**2/(4*u**2*h))

g, gt, gtt = symbols("g gt gtt")
logjet = {s: 1, g: gt/s, gt: gtt/s}
A, A1, A2 = symbols("A A1 A2", positive=True)
G1 = derivative(A**3, {A: A1})
G2 = derivative(G1, {A: A1, A1: A2})
check("log time and averaged cube",
      s**3*derivative(derivative(g/s, logjet), logjet) - gtt+3*gt-2*g,
      G2-2*G1**2/(3*A**3)-3*A**2*A2)

d, e, dx1, ex1 = symbols("d e dx1 ex1")
ds_energy = {d: w*e+u*ex1, e: u*dx1+a*e/u}
check("expanding cone energy",
      derivative(d**2+e**2, ds_energy)
      -derivative(2*u*d*e, {u: w, d: dx1, e: ex1})-2*a*e**2/u)

# F = Y - s, u = Y, a = Y_s, w = Y_x
E = (a-1)**2+u**2*w**2
j = 2*u**2*(a-1)*w
F = u-s
Ftime = u**2*X
source = 2*u*a*w**2-4*u*w**2*(a-1)
chi, chix = symbols("chi chix")
sx = {u: w, w: X, a: Z, chi: chix}
ss = {s: 1, u: a, w: Z, a: Ftime}
check("degenerate slice energy, Hardy and multiplier",
      derivative(E, ss)-derivative(j, sx)-source,
      derivative(E/s**2, ss)-derivative(j/s**2, sx)
      -source/s**2+2*E/s**3,
      derivative(F**2/(4*s**4), ss)-F*(a-1)/(2*s**4)+F**2/s**5,
      derivative(chi*F*(a-1)/s**3, ss)-derivative(chi*u**2*F*w/s**3, sx)
      -chi*((a-1)**2/s**3-3*F*(a-1)/s**4-u**2*w**2/s**3)
      +(chix*u**2+2*chi*u*w)*F*w/s**3)

# A flagged frequency removes at most two indices. At least half the durations
# are no larger than twice their average, including equality cases.
for bits in product((0, 1), repeat=12):
    blocked = sum(a or b for a, b in zip(bits, bits[1:]+(0,)))
    if blocked > 2*sum(bits):
        raise AssertionError(bits)
for lengths in product((1, 2, 3, 9), repeat=6):
    if sum(len(lengths)*v <= 2*sum(lengths) for v in lengths)*2 < len(lengths):
        raise AssertionError(lengths)
print("4096 adjacent-layer patterns and 4096 duration lists PASS")
print(count, "symbolic identities PASS")
