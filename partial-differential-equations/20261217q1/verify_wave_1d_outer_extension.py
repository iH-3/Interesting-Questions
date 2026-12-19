#!/usr/bin/env python3
"""Exact algebra for study 66. The estimates and the PDE construction are analytic."""
import sympy as s


def check(name, expr):
    result = s.simplify(expr)
    if result != 0:
        raise AssertionError((name, result))
    print(name, "PASS")


def scales():
    eps, mu, L, h, C, e, v = s.symbols("eps mu Lambda h C e v", positive=True)
    V = eps**2*L
    dx = eps**s.Rational(3, 2)*L
    dt = s.sqrt(eps)
    check("common PDE", eps**2/dt**2-V**2/dx**2)
    check("common speed", dt*V/dx/eps-1)
    dX = h**3*mu**2
    dT = h*mu
    h0 = s.sqrt(eps/mu)
    check("turning speed", (dT*eps/dX).subs(h, h0)-1)
    check("turning x", (dX/dx).subs({h: h0, L: mu**-2})-mu**s.Rational(5, 2))
    check("turning theta", (dT/dt).subs(h, h0)-s.sqrt(mu))
    # x' and W_theta on the zero graph in the units of study 64
    shift = mu**s.Rational(5, 2)*e**s.Rational(3, 2)/(C*v)
    slope = mu**s.Rational(3, 2)*C*s.sqrt(e)*v
    check("zero measure", shift*slope-mu**4*e**2)
    Vy, Vs, w = s.symbols("Vy Vs w", positive=True)
    q = Vy-eps*Vs/w
    q_turn = dX*Vy/eps**2-dT*Vs/w
    check("turning q", (s.sqrt(w/eps**2)*q_turn).subs(h, h0)
          - s.sqrt(w/eps)*q*s.sqrt(mu)/eps)


def incoming():
    a, v, vp, c, L, eps, D = s.symbols("a v vp c L eps D", positive=True)
    check("corrected slope", D*v*v+c*eps**2*L*((-v**3)*v-vp**2)/v**2
          -(D*v*v-c*eps**2*L*(v*v+(vp/v)**2)))
    V, Vy, Vs, Vyy, Vys = s.symbols("V Vy Vs Vyy Vys", positive=True)
    p, q = Vy+eps*Vs/V, Vy-eps*Vs/V

    def derivative(expr, dy, ds):
        return (s.diff(expr, V)*(Vy*dy+Vs*ds)
                + s.diff(expr, Vy)*(Vyy*dy+Vys*ds)
                + s.diff(expr, Vs)*(Vys*dy+V**2*Vyy*ds/eps**2))

    check("transverse p", derivative(p, 1, -eps/V)-(q-p)*q/(2*V))
    check("long transport", derivative(s.sqrt(V/eps)*q, V/eps, 1)
          -s.sqrt(V/eps)*p**2/(2*eps))
    check("flow slope", (p+q)/2-Vy)
    z, w, Yz, Yw = s.symbols("z w Yz Yw", positive=True)
    sz, sw = -eps*Yz/V, eps*Yw/V
    check("spacing at fixed time", Yz-Yw*sz/sw-2*Yz)
    rho = L**(-s.Rational(2, 3))
    check("moving endpoint", eps*L**s.Rational(1, 3)*(a*z*rho)**2*L/(2*a*eps)
          -a*z**2/2)
    check("slope loss ratio", L**(-4)/rho**2-L**(-s.Rational(8, 3)))
    check("incoming amplitude vs end distance", L**(-s.Rational(1, 2)) /
          (rho**2*L) - L**(-s.Rational(1, 6)))
    check("log derivative vs squared log distance",
          (L/eps)/(rho**2*L/eps)**2-eps*L**s.Rational(5, 3))


def modulus():
    l, r, t = s.symbols("l r t", positive=True)
    check("Dini primitive", s.diff(1/(1-s.log(l)), l)-1/(l*(1-s.log(l))**2))
    check("Dini integral", s.integrate((1+t)**(-2), (t, 0, s.oo))-1)
    check("scale product", (1+l)*(1+r)-(1+l+r)-l*r)
    b, k = s.Rational(1, 5), s.Rational(1, 4)
    check("source exponent", 1+k-3*b-s.Rational(13, 20))
    nu = 2/(s.sqrt(10)-1)
    if not (k-2*s.Rational(1, 200) > b and k+1+k-3*b < 1 and 3*nu/2 > 1):
        raise AssertionError("strict power comparisons")
    print("strict power comparisons PASS")


def exterior():
    U, X, T, XX, XT = s.symbols("W Wx Wt Wxx Wxt", positive=True)
    J, v = s.symbols("J v", positive=True)
    # d Omega: differentiate on the original equation, Wtt=W^2 Wxx
    check("Stokes density", 2*U*X**2+U**2*XX-U**2*XX-2*U*X**2)
    for sign in (-1, 1):
        check("arc "+str(sign), T*sign*U+U**2*X-sign*U*(T+sign*U*X))
    F0, Fb, b = s.symbols("F0 Fb b", positive=True)
    check("oriented boundary", -F0/2+(Fb-F0)/2+Fb/2+b-(Fb-F0+b))
    xb, dt = -J/v, -J/(2*v*U)
    check("crossing time", xb-U*dt-U*dt)
    check("crossing position", U*dt+J/(2*v))
    R = T+U*X
    dR = U**2*XX-U*XT+(T-U*X)*X+U*(XT-U*XX)
    check("R transport", dR-X*(T-U*X))
    check("RJ transport", dR*J-R*X*J+2*U*X**2*J)
    check("dF/db", 2*U*(T+U*X)*dt+R*J/v)
    check("logarithmic variation", s.diff(s.log(s.sqrt(Fb)), Fb)-1/(2*Fb))


if __name__ == "__main__":
    scales()
    incoming()
    modulus()
    exterior()
