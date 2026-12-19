#!/usr/bin/env python3
"""Exact identities for study 67. No numerical solution is used in the proof."""
import sympy as s


def check(name, expr):
    value = s.simplify(expr)
    if value != 0:
        raise AssertionError((name, value))
    print(name, "PASS")


def inverse_equation():
    # t = phi(x,y), y = u(x,t). Physical differentiation at fixed t.
    x, y = s.symbols("x y", real=True)
    phi = s.Function("phi")(x, y)
    p, q = phi.diff(y), phi.diff(x)
    ux = -q/p
    uxx = ux.diff(x) - q/p * ux.diff(y)
    utt = (1/p).diff(y)/p
    rhs = p**2*q.diff(x)-2*q*p*p.diff(x)
    check("inverse physical PDE", -p**3*(utt-y**2*uxx)
          - ((1-y**2*q**2)*p.diff(y)-y**2*rhs))
    check("compatibility", p.diff(x)-q.diff(y))


def energy():
    p, q, y = s.symbols("p q y", nonzero=True)
    H, D = y**2*p**2/(1-y**2*q**2), 2*q/p
    A = s.Matrix([[0, 1], [1/H, D]])
    S = s.Matrix([[1+H*D**2, -H*D], [-H*D, H]])
    flux = s.Matrix([[-D, 1], [1, 0]])
    check("symmetrizer determinant", S.det()-H)
    for i in range(2):
        for j in range(2):
            check(f"flux matrix {i},{j}", (S*A-flux)[i, j])
    for sign in [-1, 1]:
        speed = (sign/y-q)/p
        check(f"characteristic {sign}", (A+speed*s.eye(2)).det())
    a, b, g = s.symbols("a b g")
    v = s.Matrix([a, b])
    check("positive square", (v.T*S*v)[0]-(a**2+H*(b-D*a)**2))
    check("source weight", (v.T*S*s.Matrix([0,g]))[0]-g*H*(b-D*a))
    check("commutator coefficient", H**-1-1/(p*y)**2+q**2/p**2)
    x = s.Symbol("x")
    h, d, P, Q = [s.Function(i)(x, y) for i in ("h", "d", "P", "Q")]
    e = P**2+h*(Q-d*P)**2
    J = 2*P*Q-d*P**2
    lhs = (e.diff(x)-J.diff(y)).subs(
        {P.diff(x): Q.diff(y), Q.diff(x): P.diff(y)/h+d*Q.diff(y)+g})
    rhs = (h.diff(x)*(Q-d*P)**2-2*h*(Q-d*P)*P*d.diff(x)
           +d.diff(y)*P**2 + 2*h*(Q-d*P)*g)
    check("energy divergence", lhs-rhs)


def scale_and_tail():
    a, b, T, f, u, X, t = s.symbols("a b T f u X t", positive=True)
    k = s.Symbol("k", integer=True, positive=True)
    check("PDE scaling", b**2*b/a - (b/a)**3*a**2)
    check("time and kth derivative", (T/b)**k*(b*f/a)**(k-1)
          *b*a**(k-1)*u - T**k*f**(k-1)*u)
    z = s.Symbol("z", real=True)
    h = s.Function("h")(z)
    Q = s.exp(-z**2/2)
    F = (Q*(1+h)).diff(z)/Q
    check("first derivative", F-(-z*(1+h)+h.diff(z)))
    check("second derivative", F.diff(z)*1/Q-
          (-1-h-z*h.diff(z)+h.diff(z, 2))/Q)
    w = s.Symbol("w")
    check("node displacement", Q.subs(z,z+w/z)/Q-s.exp(-w-w**2/(2*z**2)))
    # One step of the divided difference recursion. The shared factors cancel.
    x0, xn = s.symbols("x0 xn")
    check("rational divided difference", (-1/(1-xn)+1/(1-x0))/(xn-x0)
          +1/((1-x0)*(1-xn)))
    check("optical exponent", (s.pi/s.sqrt(2))**2/2-s.pi**2/4)
    check("higher derivative exponent", s.exp(z**2/2)
          *(s.exp(-z**2/2)/z)**(2-k) - z**(k-2)*s.exp((k-1)*z**2/2))


def physical_units():
    eps, L, lam, A, H, nu = s.symbols("eps L lam A H nu", positive=True)
    delta = eps**s.Rational(3,2)*L
    Lx = lam*delta/H
    Lt = lam*s.sqrt(eps)/A
    Lu = A*eps*L/H
    check("space = time x speed", Lx-Lt*Lu)
    check("graph measure", Lx*Lu/Lt-Lu**2)
    vel = A**2*s.sqrt(eps*L)/(lam*H)
    check("root velocity scale", Lu/(Lt*s.sqrt(L))-vel)
    check("outer measure exponent", Lu**2*delta**(-2*nu)
          /((lam/H)*vel)*eps**(3*nu-s.Rational(3,2))*L**(2*nu-s.Rational(3,2))-1)
    r, t = s.symbols("r t")
    u = s.Function("u")(r,t)
    density = (u**2*u.diff(r)).diff(r)-u.diff(t,2)
    check("Stokes density", density.subs(u.diff(t,2),u**2*u.diff(r,2))
          -2*u*u.diff(r)**2)
    v, tau = s.symbols("v tau", positive=True)
    check("corner leading term", (v*tau)**2-2*v*(v*tau**2/2))
    # Write l = z^2 and use the actual time at the two outward corners.
    z, w = s.symbols("z w")
    t_out = {}
    for sign in [-1, 1]:
        disp = v*tau**2/2+sign*w*v*tau**3/6
        t_out[sign] = s.sqrt(2/v)*z-sign*w*z**2/(3*v)
        check(f"corner inversion {sign}",
              s.series(disp.subs(tau, t_out[sign]), z, 0, 4).removeO()-z**2)
    check("two-arc time midpoint", (t_out[1]-t_out[-1])/2+w*z**2/(3*v))
    h, M, E, j = s.symbols("h M E j")
    check("moving endpoint", h**3/h-h**2)
    flux = s.solve(M+j-h**2/2-2*E, j)[0]
    check("vertical flux sign", h**2+3*flux-(5*h**2/2+6*E-3*M))
    g, G = s.symbols("g G")
    check("two-sided cancellation", 3*flux-3*flux.subs({E:G,h:g})+h**2-g**2
          -5*(h**2-g**2)/2-6*(E-G))


if __name__ == "__main__":
    inverse_equation()
    energy()
    scale_and_tail()
    physical_units()
