#!/usr/bin/env python3
"""20261217q1, note 59. Symbolic checks with SymPy and an independent
quadrature for the limiting characteristics with mpmath. Python 3.9+.

Neither part verifies the nonlinear estimates, convergence or existence
of a Cauchy counterexample.
"""
import sympy as sp
import mpmath as mp


def check(name, expr):
    value = sp.cancel(sp.expand(expr))
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def algebra():
    eps, Lam, F, Ftt, Fxx = sp.symbols("eps Lambda F Ftt Fxx", positive=True)
    yscale = eps**sp.Rational(3, 2)*Lam
    vscale = eps**2*Lam
    res = eps**2*vscale*Ftt/eps - vscale**3*F**2*Fxx/yscale**2
    check("physical equation at crossing scale", res/(eps*vscale)-(Ftt-F**2*Fxx))

    z, r, T, Z, C, beta, ell, x = sp.symbols("z r T0 Z C beta ell x", positive=True)
    def dz(expr):
        return sp.diff(expr, z)+(1+z*r)*sp.diff(expr, r)+r*sp.diff(expr, T)

    def op(expr):
        return eps**2*(dz(dz(expr))-z*dz(expr))

    phase = 2*C*beta*((Z**2+1)*T-z*r)/sp.sqrt(eps)
    m = beta*z*r
    d0 = C*eps**sp.Rational(3, 2)
    check("M acting on m", op(m)-2*eps**2*(beta+m))
    check("M acting on the phase", op(phase)-d0*(beta*(2*Z**2-2)-4*m))
    # z=eps^(-1)+eps*u. First two orders of T0/r suffice in (5).
    u = sp.symbols("u")
    scaled = ((Z**2+1)*(1+z**(-2))-z**2).subs({z:1/eps+eps*u, Z:1/eps})
    check("leading factor of the phase (5)", sp.limit(scaled, eps, 0)-(2-2*u))
    limit_f = sp.limit(8*C*ell*(1-3*Lam/2+sp.log(Lam))/(Lam*x), Lam, sp.oo)
    check("phase constant at fixed xi", limit_f+12*C*ell/x)

    b, W, Wu, Wuu, Wue, Wee, p, q, o, E = sp.symbols(
        "b W Wu Wuu Wue Wee p q omega E")
    hu, huu, hue, hee, fu, fuu = sp.symbols("hu huu hue hee fu fuu")
    H = o**2-E*q**2
    first = Wu-p*(hu-fu)
    second = Wuu-p*(huu-fuu)-2*q*(Wue-p*hue)+q**2*(Wee-p*hee)
    eq = o**2*(Wee-p*hee)-E*(second-b*first-eps**2*W)
    rem = H*Wee+2*E*q*Wue-E*(Wuu-b*Wu+p*(fuu-b*fu))+eps**2*E*W
    check("time graph equation (7)", eq-rem-p*(E*(huu-b*hu-2*q*hue)-H*hee))

    ph, php, Phi, M, d = sp.symbols("phi phip Phi m d0")
    def de(expr):
        return (php*sp.diff(expr, ph)-eps**2*ph**3*sp.diff(expr, php)
                -d*ph**2*sp.diff(expr, Phi))

    n = M*Phi
    profile = ph*(1+n)
    check("factor at a zero", de(de(profile))+eps**2*ph**3*(1+n)+4*d*M*ph**2*php)
    reduced = (de(de(profile))-profile**2*(2*eps**2*ph*n-4*d*M*de(profile))
               +eps**2*profile**3)/ph**2
    check("quadratic remainder (10)", reduced+eps**2*ph*n**2*(1+n)
          - 4*d*M*((1+n)**2*de(profile)-php))

    A, Au, qu, qe, v, vt = sp.symbols("A Au qu qe wu we")
    G = v-2*q*vt
    energy_u = Au*G**2/2+A*G*(huu-2*qu*vt-2*q*hue)+vt*hue
    flux_eta = (hue-qe*vt-q*hee)*vt+(v-q*vt)*hee
    source = A*(huu-2*q*hue)-hee
    check("energy identity (12)", energy_u-flux_eta
          - ((source-2*A*qu*vt)*G+Au*G**2/2+qe*vt**2))
    D = sp.symbols("dstar", positive=True)
    mat = sp.Matrix([[-2*q, q**2-D**2], [-1, 0]])
    sym = sp.Matrix([[1, -q], [-q, q**2+D**2]])
    check("symmetry off the root", (sym*mat-(sym*mat).T)[0, 1])
    check("positive symmetrizer determinant", sym.det()-D**2)

    t, t0, a, c = sp.symbols("t t0 a c", positive=True)
    J, jp, jm = sp.symbols("J jp jm")
    def differentiate(expr, weight):
        return sp.diff(expr, t)+weight*sp.diff(expr, J)
    signed = sp.exp(a*t**2/2)*(jp-a*c*J)
    direct = sp.exp(-a*t**2/2)*(jm+a*c*J)
    check("signed characteristic (16)", sp.simplify(
        differentiate(signed, sp.exp(-a*t**2/2))-a*(t*signed-c)))
    check("absolute-speed characteristic after crossing (18)", sp.simplify(
        differentiate(direct, sp.exp(a*t**2/2))-a*(c-t*direct)))
    check("positive-end derivative", sp.simplify(
        sp.diff(c*sp.exp(-a*t0**2/2)/t0, t0)+a*c*sp.exp(-a*t0**2/2)
        +c*sp.exp(-a*t0**2/2)/t0**2))
    integral = 2*sp.integrate(sp.exp(-a*t**2/2), (t, 0, sp.oo))
    check("constant shift in (3)", sp.simplify(a*c*integral-c*sp.sqrt(2*sp.pi*a)))


def quadrature():
    # Work in units c=1. Integrate the two halves separately.
    mp.mp.dps = 50
    a = 1/mp.sqrt(2)
    t0 = mp.mpf(1)
    def gauss(t):
        return mp.exp(-a*t*t/2)
    kp = gauss(t0)/t0-a*mp.quad(gauss, [t0, mp.inf])
    km = gauss(t0)/t0+a*mp.quad(gauss, [-mp.inf, t0])
    if not (kp > 0 and abs(km-kp-mp.sqrt(2*mp.pi*a)) < mp.mpf("1e-38")):
        raise ArithmeticError("quadrature for signed trajectories")

    def edge(t):
        return -a*mp.quad(gauss, [-mp.inf, t])/gauss(t)

    def outgoing(t):
        return gauss(t)*(1/(t0*gauss(t0))+a*mp.quad(lambda r: 1/gauss(r), [t0, t]))
    cross = mp.findroot(outgoing, (-2, 0))
    meet = mp.findroot(lambda t: outgoing(t)-edge(t), (-3, -1))
    if not (meet < cross < 0 < t0 and abs(outgoing(meet)-edge(meet)) < mp.mpf("1e-35")):
        raise ArithmeticError("intersection order")
    print("Limiting profile only, t0=1")
    for name, value in [("K+/c", kp), ("K-/c", km), ("xi=0 time", cross),
                        ("contact with X_c", meet)]:
        print(name, mp.nstr(value, 13))


if __name__ == "__main__":
    algebra()
    quadrature()
