#!/usr/bin/env python3
"""Exact identities for 20261217q1, note 62. Python 3.9+, SymPy.

These checks do not prove existence, the energy bounds, the allowable
range of the exponent, or the location of a zero on the incident ray.
"""
import sympy as sp


def check(name, value):
    value = sp.simplify(value)
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def coordinates():
    a, c, x, t, r, Z = sp.symbols("a c xi theta r Z", positive=True)
    d = c/x
    rr = a*d**2/2
    zz = a*d*(t-d)
    beta = 1/(2*r)
    speed = beta*Z-1
    check("r_xi", sp.diff(rr, x)+a*d**3/c)
    check("Z_xi", sp.diff(zz, x)-sp.diff(rr, x)*speed.subs({r: rr, Z: zz}))
    check("Z_theta", sp.diff(zz, t)-a*d)
    check("moving affine profile", c*zz/d**2-a*(t*x-c))

    def D(y):
        return sp.diff(y, r)+speed*sp.diff(y, Z)
    U = sp.Function("U")(r, Z)
    y = c*a*U/(2*r)
    lam = sp.sqrt(2*r/a)
    dX = lambda f: -a*lam**3/c*D(f)
    op = lambda f: D(D(f))-beta*D(f)+2*beta**2*f
    check("F_xi", dX(y)+a*lam*(D(U)-U/r))
    check("F_xixi", dX(dX(y))-a**2*lam**4/c*op(U))
    check("F_thetatheta", (a*lam)**2*sp.diff(y, Z, 2)
          - a**2*c*sp.diff(U, Z, 2))
    check("exact cancellation", op(Z))
    check("first commutator", sp.diff(D(U), Z)-D(sp.diff(U, Z))
          - beta*sp.diff(U, Z))


def graph():
    p, q, b, beta, h, W, pz, qz = sp.symbols("P Q b beta H W Pz Qz")
    o, C = 1+p, b+q
    hz, hr = -p/o, (b*p-q)/o
    pr = o*qz-C*pz-beta*p
    qr = o*pz/W-C*qz+beta*q+2*beta**2*h
    check("inverse graph", hr+C*hz+q)
    check("graph compatibility", sp.diff(hz, p)*pr
          - sp.diff(hr, b)*beta*(1+hz)
          - sp.diff(hr, p)*pz-sp.diff(hr, q)*qz)
    A = sp.Matrix([[C, -o], [-o/W, C]])
    det = o**2-C**2*W
    S = sp.Matrix([[o, C*W], [C*W, W*o]])/det
    check("symmetric determinant", S.det()-W/det)
    F = S*A+sp.Matrix([[0, 1], [1, 0]])
    for i in range(2):
        for j in range(2):
            check("flux matrix "+str(i)+str(j), F[i, j])
    f, g = pr+beta*p, qr-beta*q-2*beta**2*h
    check("weighted P derivative", W*(C*f+o*g)/det-pz)
    check("unweighted Q derivative", (o*f+C*W*g)/det-qz)
    w, wr, wz = sp.symbols("w wr wz")
    v, u = C-o/w, C+o/w
    check("slow speed", u-b-(1+p+w*q)/w)
    check("fast speed", v-b+(1+p-w*q)/w)
    for sign, speed in [(1, v), (-1, u)]:
        transported = pr+speed*pz+sign*(wr+speed*wz)*q+sign*w*(qr+speed*qz)
        source = (sign*(wr+speed*wz)*q
                  - beta*(p-sign*w*q)+2*sign*w*beta**2*h)
        check("side transport "+str(sign),
              (transported-source).subs(W, w**2))
    check("boundary squares", ((p+w*q)**2-(p-w*q)**2)/(2*w)-2*p*q)


def density():
    u, v, ur, vr, uz, vz = sp.symbols("u v ur vr uz vz")
    den = 1/(u-v)
    dr = lambda a: sp.diff(a, u)*ur+sp.diff(a, v)*vr
    dz = lambda a: sp.diff(a, u)*uz+sp.diff(a, v)*vz
    k = (ur+v*uz-vr-u*vz)*den
    check("slow density", dr(den)+dz(den*u)+k*den)
    check("fast density", dr(den)+dz(den*v)+k*den)
    check("fixed-z time", -v*den+u*den-1)
    check("fixed-z space", -v*den*u+u*den*v)
    for s in (-1, 1):
        check("edge sign "+str(s),
              k.subs({u: 0, v: -2, ur: 0, vr: 0, uz: -s, vz: s})-s)
    a, b, m, t, y, x = sp.symbols("a b m t y x", positive=True)
    check("Hardy derivative", sp.diff(t**(1-2*m)*a**(2*m), t)
          - (1-2*m)*(a/t)**(2*m))
    check("pure derivative xi", sp.diff(a*(x*(1+t/b**2)+y*t), x, 2))
    check("pure derivative theta", sp.diff(a*(x*(1+t/b**2)+y*t), t, 2))


def ray():
    a, c, d, t, p, q, E, M, N, mu, Z, H, Q = sp.symbols(
        "a c d t p q E M N mu Z H Q", positive=True)
    r = a*d**2/2
    check("physical slope", (-a*d*((Z/(2*r)-1)+Q-(Z-H)/r))
          - (a*(d+Z/(a*d))-a*d*(Q+H/r)))
    X = c/t+c/(a*t**3)+3*c/(a**2*t**5)
    check("captured ray", sp.diff(X, t)+a*(t*X-c)+15*c/(a**2*t**6))
    check("label derivative", sp.diff(c/d, d)+c/d**2)
    check("spacing exponent", sp.integrate(a*t, (t, d, Z))-a*(Z**2-d**2)/2)
    check("endpoint equivalent", sp.diff(sp.exp(a*d**2/2)/(a*d**3), d)
          / (sp.exp(a*d**2/2)/d**2) - (1-3/(a*d**2)))
    Ex, Et = sp.symbols("E_X E_tau")
    check("time reversal", (Et+E*Ex)/(2*sp.sqrt(E))
          - sp.sqrt(E)*(Ex+Et/E)/2)
    Ev, qv = -E*p*N, (q-p)*p*N/2
    check("weighted slope transport", Ev*q/(2*sp.sqrt(E))
          + sp.sqrt(E)*qv+sp.sqrt(E)*p**2*N/2)
    check("small multiplier error", (mu**(-sp.Rational(3, 2))
          * (mu**(-2))**(-sp.Rational(9, 10)))-mu**sp.Rational(3, 10))
    D, L = sp.symbols("D L", positive=True)
    check("intersection time Jacobian", -D/(2*L*sp.sqrt(mu))
          - (-1/sp.sqrt(mu))*(D/(L-(-L))))


if __name__ == "__main__":
    coordinates()
    graph()
    density()
    ray()

