#!/usr/bin/env python3
"""20261217q1, note 60. Python 3.9+ and SymPy.

Exact checks of coefficients, changes of variables, transport identities
and scale factors. The PDE estimates and continuation are not automated.
"""
import sympy as sp


def check(name, expr):
    value = sp.simplify(expr)
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def main():
    t, h, eps, D, S, v, vp, Lam = sp.symbols(
        "t h eps D S v vp Lambda", positive=True)
    a = 1/sp.sqrt(2)
    c = 6*D
    B = D*t**3/6+c/t
    g = D*v**2+c*h**4*(-v**3/v-vp**2/v**2)
    g0 = D*v**2-c*h**4*(v**2+(vp/v)**2)
    check("derivative of Gamma (2)", g-g0)
    # v(s)=a*s-a^3*s^5/20+O(s^9)
    s = sp.symbols("s", positive=True)
    vv = a*s-a**3*s**5/20
    gg = D*sp.integrate(vv**2, (s, 0, h*t))
    ratio = (sp.diff(vv, s)/vv).subs(s, h*t)
    check("turning profile", sp.limit((gg+c*h**4*ratio)/h**3, h, 0)-B)
    gp = sp.diff(B, t)
    check("turning speed", gp-D*a**2*(t**2-12/t**2))
    T = 12**sp.Rational(1, 4)
    check("critical time", gp.subs(t, T))
    check("positive second derivative", sp.diff(gp, t).subs(t, T)-2*D*T)
    check("matching c at the small-time edge", B*t-D*t**4/6-12*D/2)

    # On scaled windows W=V/(D0*y*S), mu=eps/S^2. The nonlinear
    # remainder is second order in the perturbation amplitude S^3.
    mu = eps/S**2
    check("middle interval residual", mu**2*S**6-eps**2*S**2)
    # Freeze the time coefficients near a zero. Put phi'=-C*v^2,
    # v''=-v^3 and compute the linearized spatial approximation.
    C, m, f, phi = sp.symbols("C m f phi")
    correction = v*m*phi+f*vp
    def ds(expr):
        return sp.diff(expr, v)*vp-sp.diff(expr, vp)*v**3-sp.diff(expr, phi)*C*v**2
    # The terms containing beta without m or f are omitted on both sides.
    space = eps**2*(2*m*v*phi-4*C*m*vp)
    check("linear cancellation, page 5",
          space-eps**2*(3*correction+ds(ds(correction))/v**2))

    # The two error fields in (7) use V0=v(s)*(y-Gamma(s)).
    F, Fy, Fs, Fys, Fss, W, Wy, Ws, Wys, Rss = sp.symbols(
        "V Vy Vs Vys Vss w wy ws wys V0ss")
    speed = eps/F
    dy = {F:Fy, Fy:speed**2*Fss, Fs:Fys,
          W:Wy, Wy:speed**2*Fss, Ws:Wys}
    dt = {F:Fs, Fy:Fys, Fs:Fss, W:Ws, Wy:Wys, Ws:Fss-Rss}
    def deriv(expr, pairs):
        return sum(sp.diff(expr, k)*val for k, val in pairs.items())
    p, q = Fy+speed*Fs, Fy-speed*Fs
    A, B1 = F*Wy-eps*Ws, F*Wy+eps*Ws
    check("first error equation (7)", deriv(A, dy)+speed*deriv(A, dt)
          - p*(A+B1)/(2*F)-eps**2*Rss/F)
    check("second error equation (7)", deriv(B1, dy)-speed*deriv(B1, dt)
          - q*(A+B1)/(2*F)-eps**2*Rss/F)
    check("energy flux for a shifted reference",
          deriv(A*A+B1*B1, dy)+deriv(speed*(A*A-B1*B1), dt)
          - (Fy*(A+B1)**2+2*eps**2*Rss*(A+B1))/F)
    l, n = sp.symbols("l n", nonzero=True)
    check("horizontal versus characteristic derivative",
          l-n*(-speed*l)/(speed*n)-2*l)
    kp, gstar, r = sp.symbols("kp gstar r")
    check("shifted ray position", (v*r+W)/eps-gstar-eps*kp
          - (v*(r-eps*gstar/v)/eps+W/eps-eps*kp))
    check("long-ray p recovery", vp*r-v*gstar+Ws
          - F/eps*(v*(F-eps*gstar)/F+eps*vp*r/F+B1/F-v-Wy))
    check("dyadic cost", S/eps*(eps/sp.sqrt(S))**2-eps)
    check("compression logarithm (16)", sp.limit(
        sp.log(1/(sp.exp(-Lam/2)*Lam**sp.Rational(1, 4)))/Lam,
        Lam, sp.oo)-sp.Rational(1, 2))
    check("turning PDE factor", (eps**2/h**4).subs(
        h, sp.sqrt(eps)*Lam**sp.Rational(1, 4))-1/Lam)
    print("Algebra only. No assertion at or below the turning time.")


if __name__ == "__main__":
    main()
