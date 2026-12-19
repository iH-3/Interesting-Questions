#!/usr/bin/env python3
"""Exact identities for study 68. The estimates and geometric arguments are in the paper."""
import sympy as s

count = 0


def check(name, expr):
    global count
    err = s.simplify(expr)
    if err != 0:
        raise AssertionError((name, err))
    count += 1
    print(name, "PASS")


def transport():
    x, t = s.symbols("x t")
    w = s.Function("w", positive=True)(x, t)
    pde = {w.diff(t, 2): w**2*w.diff(x, 2)}
    for sign in (1, -1):
        def tangent(f):
            return f.diff(t) + sign*w*f.diff(x)
        transverse = w.diff(t) - sign*w*w.diff(x)
        d = tangent(transverse/s.sqrt(w)).subs(pde)
        check(f"transport {sign}", d+tangent(w)**2/(2*w**s.Rational(3, 2)))
        check(f"fourth root {sign}", d+8*tangent(w**s.Rational(1, 4))**2)
    m, n = s.symbols("m n", positive=True)
    # t_p=m, t_q=-n, x_p=-wm, x_q=-wn
    wp = m*(w.diff(t)-w*w.diff(x))
    wq = -n*(w.diff(t)+w*w.diff(x))
    mq = m*n*w.diff(t)/w
    check("compatibility", -wq*m-w*mq+wp*n-w*mq)
    f_p = 2*w*wp
    f_pq = -n*(f_p.diff(t)+w*f_p.diff(x)) + mq*f_p.diff(m)
    check("mixed square derivative", f_pq.subs(pde)-4*w**2*w.diff(x)**2*m*n)


def profiles():
    w, b, M, R, S, P, Q = s.symbols("w b M R S P Q", positive=True)
    y = s.symbols("y", positive=True)
    kernel = s.sqrt(w)/(2*y**s.Rational(3, 2))
    check("mass", s.integrate(kernel, (y, w, b))-1+s.sqrt(w/b))
    check("positive profile", -M*s.sqrt(w)+s.integrate(kernel*(1+y), (y, w, 1))
          -(1-w-M*s.sqrt(w)))
    check("reflected profile", (1+b)*s.sqrt(w/b)
          +s.integrate(kernel*(1-y), (y, w, b))-(1+w))
    Pt, wt = -P*Q*(R-S)/(2*w**2), -Q*R/w
    check("logarithmic spacing", Pt/(P*wt)-(R-S)/(2*w*R))
    for sign in [1, -1]:
        check(f"regular term {sign}", ((1+sign*w)-(1-sign*w))/(2*w*(1+sign*w))
              -s.log(1+sign*w).diff(w))
    check("singular term", s.atan(s.sqrt(w)).diff(w)-1/(2*s.sqrt(w)*(1+w)))
    check("end exponent", s.atan(1)-s.pi/4)
    check("fixed position", P/w+(-Q/w)*(-P/Q)-2*P/w)
    z = s.symbols("z", positive=True)
    check("spatial profile", s.integrate(y, (y, 0, z/M**2))*M**4-z**2/2)
    check("tangential zero", (1-s.sqrt(z)).subs(z, 1))
    check("time zero", (1-s.sqrt(z)/2).subs(z, 4))
    a, k = s.symbols("a k", positive=True)
    check("interval exponent", (2/k)/(2*a)-1/(a*k))


def rescaling():
    a, c, g, mu, D, eps, L, lam, A, H, nu = s.symbols(
        "a c g mu D eps L lam A H nu", positive=True)
    C = a*s.sqrt(c/mu)
    check("incident coefficient", 2*s.sqrt(D*mu)/(eps*C)
          -2*s.sqrt(D)*mu/(a*s.sqrt(c)*eps))
    check("local speed scale", g**s.Rational(3, 2)/C-g*s.sqrt(g)/C)
    check("zero graph label", g**s.Rational(3, 2)*C*s.sqrt(g)/C-g**2)
    check("incoming units", s.sqrt(mu**2*g)/(s.sqrt(mu*g)/C)-a*s.sqrt(c))
    delta = eps**s.Rational(3, 2)*L
    check("physical units", lam*delta/H-lam*s.sqrt(eps)/A*A*eps*L/H)
    cut = delta**nu/eps
    check("cutoff", cut-eps**(3*nu/2-1)*L**nu)
    check("squared cutoff", cut**2/L**2-eps**(3*nu-2)*L**(2*nu-2))
    check("absorption scale", 1/(s.sqrt(eps)*s.sqrt(cut)*s.sqrt(delta**(-nu)))-1)
    check("variation scale", (1/s.sqrt(eps))**4/(L**2*delta**(-2*nu))
          -eps**(3*nu-2)*L**(2*nu-2))
    assert s.simplify(3*2/(s.sqrt(10)-1)-2).is_positive


def constants():
    La, Lb, W, a, c, E, L, r = s.symbols("La Lb W a c E L r", positive=True)
    check("reciprocal lengths", 4*(1/La+1/Lb)-16/(La+Lb)
          -4*(La-Lb)**2/(La*Lb*(La+Lb)))
    wmax = a**2*c*Lb**2/(64*W)
    check("loss threshold", a*s.sqrt(c)/s.sqrt(wmax)-8*s.sqrt(W)/Lb)
    check("variation coefficient", (E*wmax/L)**2
          -(a**2*c*E/64)**2*Lb**4/(L**2*W**2))
    check("fourth power loss", 2*W**2*(W**2-r**2)-(W**4-r**4)-(W**2-r**2)**2)


if __name__ == "__main__":
    transport()
    profiles()
    rescaling()
    constants()
    print(f"{count} symbolic checks and a positive exponent verified.")

