#!/usr/bin/env python3
"""Exact algebra checks for wave_1d_transfer.tex (Python 3.9+, SymPy).

Run with python3 verify_wave_1d_transfer.py.
Only finite algebra is tested. Analytic estimates, geometry and continuity
arguments are proved in the accompanying manuscript.
"""
import sympy as s

R = s.Rational
num_checks = 0


def equal(left, right, what):
    global num_checks
    defect = s.simplify(left - right)
    if defect != 0:
        raise AssertionError(f"{what}: nonzero residual {defect}")
    num_checks += 1


def nonlinear():
    u, P, Q = s.symbols("u P Q", positive=True)
    p, w, xx, xt, va, vb = s.symbols("p w u_xx u_xt Va Vb", real=True)

    def along(f, sign):
        # d/dt on X'=sign*u.  Substitute u_tt = u^2*u_XX.
        return (s.diff(f, u) * (p + sign*u*w)
                + s.diff(f, p) * (u**2*xx + sign*u*xt)
                + s.diff(f, w) * (xt + sign*u*xx))

    rp, rm = p+u*w, p-u*w
    h, F = s.sqrt(u), u**2
    ta, tb = -P/u, Q/u
    equal(P*tb - Q*ta, 2*P*Q/u, "Jacobian")
    equal(along(rp, -1), w*rm, "R+ transport")
    equal(along(rm, +1), -w*rp, "R- transport")
    A, B = 2*Q*rp, 2*P*rm
    equal(tb*along(F, +1), A, "F_b")
    equal(-ta*along(F, -1), B, "-F_a")
    pb, qa = P*w*tb, -Q*w*ta
    equal(pb, qa, "X_ab = X_ba")
    equal(-pb/u + P*tb*rp/u**2, qa/u - Q*ta*rm/u**2, "t_ab = t_ba")
    D = 4*P*Q*w**2
    equal(2*(qa*rp + Q*ta*along(rp, -1)), D, "A_a")
    equal(-2*(pb*rm + P*tb*along(rm, +1)), D, "-B_b")
    equal(2*u*w**2*(P*tb - Q*ta), D, "area density")
    ep, em = (rp-vb)/h, (rm-va)/h
    equal(ep-em + (vb-va)/h, 2*h*w, "H")
    equal(tb*along(em, 1), -A*(ep+(vb-va)/h)/(4*F), "E- transport")
    equal(-ta*along(ep, -1), -B*(em+(va-vb)/h)/(4*F), "E+ transport")
    print("OK  nonlinear transports, mixed derivatives and area formula")


def linear():
    t = s.Symbol("tau", positive=True)
    p, w, xx, xt, va, vb = s.symbols("p w zz zt Va Vb")

    def along(f, sign):
        # Now p=Psi_tau, w=Psi_z and Psi_tautau=tau^2*Psi_zz.
        return (s.diff(f, t) + s.diff(f, p)*(t**2*xx+sign*t*xt)
                + s.diff(f, w)*(xt+sign*t*xx))/(2*t)

    ep, em = (p+t*w-vb)/s.sqrt(t), (p-t*w-va)/s.sqrt(t)
    equal(along(em, 1), -(ep+(vb-va)/s.sqrt(t))/(4*t**2), "L- transport")
    equal(along(ep, -1), -(em+(va-vb)/s.sqrt(t))/(4*t**2), "L+ transport")
    z, q = s.symbols("z q")
    for m in (0, 1):
        nu = R(2*m+1, 4)
        beta = (q*(1-q))**(nu-1)
        equal(s.diff(q*(1-q)*beta, q)/beta, -nu*(2*q-1), "beta kernel")
        for degree in range(11):
            # A Beta(nu,nu) variable has k-th moment (nu)_k/(2*nu)_k.
            poly = s.Poly((z+(q-R(1, 2))*t**2)**degree, q)
            psi = t**m * sum(c*s.rf(nu, k)/s.rf(2*nu, k)
                              for (k,), c in poly.terms())
            equal(s.diff(psi, t, 2), t**2*s.diff(psi, z, 2), "linear PDE")
            equal(psi.subs(t, 0), (1-m)*z**degree, "initial value")
            equal(s.diff(psi, t).subs(t, 0), m*z**degree, "initial velocity")
    for sign in (-1, 1):
        angles = [sign*s.pi*alpha/2 for alpha in (R(3, 4), R(1, 4))]
        matrix = s.Matrix([[s.exp(s.I*x) for x in angles],
                           [-s.exp(-s.I*x) for x in angles]])
        det = s.expand_complex(matrix.det())
        equal(det*s.conjugate(det), 2, "squared phase determinant")
    print("OK  linear transports, beta moments of degrees 0..10 and both phases")


def explicit_solution():
    # U=t*(1+x), m=x+x^2/2.  Square of time at the meeting of a and b.
    a, b, r = s.symbols("a b r", positive=True)
    A0, B0 = 1+2*a, 1+2*b
    t2 = s.log(B0/A0)/2
    y = (A0*B0)**R(1, 4)
    equal(s.sqrt(A0)*s.exp(t2/2), y, "left ray")
    equal(s.sqrt(B0)*s.exp(-t2/2), y, "right ray")
    F = y**2*t2
    equal(s.diff(F, a, b), 4*s.diff(y, a)*s.diff(y, b)*t2, "F_ab in example")
    equal(F.subs(b, a), 0, "F at the diagonal")
    equal(s.diff(F, b).subs(b, a), 1, "F_b at the diagonal")
    equal(s.diff(F, a).subs(b, a), -1, "F_a at the diagonal")
    series = s.series(F.subs(b, a+r), r, 0, 4).removeO()
    equal(series, r-r**3/(6*A0**2), "deficit through order three")
    print("OK  explicit nonlinear example U=t*(1+x)")


def scales():
    ell, d, v, n, k, E = s.symbols("ell d v n k E", positive=True)
    equal(R(1, 16) + R(1, 16) + R(7, 8), 1, "line Holder exponents")
    equal(R(1, 16) + R(1, 16) + R(1, 8) + R(3, 4), 1, "area Holder exponents")
    z = s.Symbol("z", positive=True)
    equal(s.integrate(s.sqrt(z)/(4*z), (z, 0, ell)), s.sqrt(ell)/2,
          "contraction coefficient")
    equal((v*ell**3)/(v*(ell*d)**3), d**-3, "sixth power")
    equal((v*ell**3)/(v*ell**2*(ell*d)), d**-1, "vertical average")
    equal(n*(d/n)**-3, n**4/d**3, "equal gaps in convexity bound")
    equal((E/(n**4*(1+k)**4))**R(1, 4) * (n**4/E)**R(1, 4),
          1/(1+k), "weighted harmonic series")
    print("OK  integral powers, contraction and multi-step scaling")


if __name__ == "__main__":
    nonlinear()
    linear()
    explicit_solution()
    scales()
    print(f"PASS  {num_checks} exact checks (SymPy {s.__version__})")
