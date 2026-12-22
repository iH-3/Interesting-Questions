#!/usr/bin/env python3
"""Exact algebra for note 101. Analytic estimates are proved in the text."""
from sympy import Function, Rational, diff, exp, log, simplify, sqrt, symbols

checks = 0


def same(lhs, rhs):
    global checks
    err = simplify(lhs - rhs)
    if err != 0:
        raise AssertionError((lhs, rhs, err))
    checks += 1


x, t, y, s, v, c, n = symbols("x t y s v c n", positive=True)
V = Function("V")
u = x * V(log(x), t)
same(diff(u, x, 2).subs(x, exp(y))*exp(y), diff(V(y, t), y, 2) + diff(V(y, t), y))
P = Function("P")
Q = Function("Q")
W = P(y+c*t)*Q(y)
same(diff(W, t, 2), c**2*diff((P(s)*Q(y)), s, 2).subs(s, y+c*t))
same(diff(W, y, 2), (diff((P(s)*Q(y)), s, 2)+2*diff((P(s)*Q(y)), s, y)
                     +diff((P(s)*Q(y)), y, 2)).subs(s, y+c*t))
F = 1-v + c/2*log((c+v)*(c-1)/((c-v)*(c+1)))
same(F.subs(v, 1), 0)
same(diff(F, v), v**2/(c**2-v**2))
same((c**2-v**2)*diff(F, v)*F, v**2*F)
speed = sqrt(1+1/n)
same(diff(F, v).subs({v: 1, c: speed}), n)
k = n+1
half = Rational(1, 2)
same(k**2*speed**2-(k+half)**2-half**2, half+1/n)
for sign in [-1, 1]:
    r, q = n+1+sign*n*speed, n+1-sign*n*speed
    same((sign*n*speed-n)*r, (r-q)/2)
    same((sign*n*speed+n)*q, (r-q)/2)
    same((r+q)/2, n+1)
print("Logarithmic coordinates, profile, both initial modes and weight gap PASS")

sigma = Function("sigma")(y, v)
p, h = diff(sigma, v), v*(diff(sigma, y)-1)


def along_s(g):
    return diff(g, v)/p


def along_sum(g):
    return diff(g, y)+(1-diff(sigma, y))*along_s(g)


same(diff(h, v), h/v+v*diff(p, y))
same(along_sum(v), -h/(v*p))
same(-p**3*(c**2*along_s(along_s(v))-v**2*(along_sum(along_sum(v))+along_sum(v))),
     (c**2-h**2)*diff(p, v)-v*(p**2*diff(h, y)-2*h*p*diff(p, y)+p**2*h))
same((c**2-h**2)/p**2 * (v*p**2/(c**2-h**2)), v)
print("Inverse equation, constraint and symmetrizer PASS")

u, J, r, q, rx, qx = symbols("u J r q rx qx", positive=True)
w, z = (r+q)/2, (r-q)/2
wy, zy = (rx+qx)/2, (rx-qx)/2
wt, zt = u*zy+w*z, u*wy-z*z
same(wt+zt-u*rx, q*z)
same(wt-zt+u*qx, r*z)
same(w*rx+diff(q*z, r)*rx+diff(q*z, q)*qx, (w+q/2)*rx+(r/2-q)*qx)
same(-w*qx+diff(r*z, r)*rx+diff(r*z, q)*qx, (r-q/2)*rx-(w+r/2)*qx)


def inward(g):
    return -w*J*diff(g, J)-q*u*diff(g, u)+q*z*diff(g, r)


same(inward(log(J/u)), -z)
same(inward(log(r*sqrt(u))), -q**2/(2*r))
same(inward(r*sqrt(u)), -sqrt(u)*q**2/2)
same(-u-J*(-2*u/J), u)
same(r*z/(-2*u/J), -J*r*z/(2*u))
same(diff(2*exp(c*t/2)/c, t), exp(c*t/2))
print("Both characteristic families, first derivatives and compression PASS")
print(checks, "exact identities verified")
