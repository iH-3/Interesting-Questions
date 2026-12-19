#!/usr/bin/env python3
"""20261217q1, note 57. Exact symbolic identities, Python 3.9+ and SymPy.

These tests do not establish local existence, uniform estimates, the
regularization limit, uniqueness or a global solution.
"""
import sympy as sp


def check(name, expr):
    value = sp.cancel(sp.expand(expr))
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def main():
    # Absolute scales of U, t and x. The sign of U cancels.
    A, lam, H, Z, F, Fss, Fyy, nu, B0 = sp.symbols("A lam H Z F Fss Fyy nu B0")
    amp, dt, dx = A*Z/H, lam/A, -lam/H
    physical = amp*Fss/dt**2-amp**3*(F**2+nu*B0)*Fyy/dx**2
    check("physical scaling (1)", physical*dx**2/amp**3
          - (Fss/Z**2-(F**2+nu*B0)*Fyy))
    y, w, ell, D, phi, G, Y = sp.symbols("y w ell D Phi G Y")
    check("affine limit (3)", (w*Y*(1+2*ell*phi/w)).subs({w:y-D, phi:(D-G)/(2*ell)})
          - (y-G)*Y)
    Yp, C = sp.symbols("Yp C")
    Gp, Gpp = 2*ell*C*Y**2, 4*ell*C*Y*Yp
    second = -(y-G)*Y**3-2*Gp*Yp-Gpp*Y
    check("root factor (5)", second-Y**2*(-(y-G)*Y-8*ell*C*Yp))

    # The second derivatives of W-pS are placeholders for W_ik-p S_ik.
    eps, q, o, E, J = sp.symbols("eps q omega E J")
    yy, ye, ee, Nyy, Nye, Nee = sp.symbols("hyy hye hee Nyy Nye Nee")
    T, M, X = J*ee+Nee, J*ye+Nye, J*yy+Nyy
    graph = eps**2*o**2*T-E*(X-2*q*M+q**2*T)
    H0 = eps**2*o**2-E*q**2
    source = H0*Nee+2*E*q*Nye-E*Nyy
    check("time graph (6)", graph-source+J*(E*(yy-2*q*ye)-H0*ee))
    # Differentiate the scaled energy, using rho_y=0.
    a, ay, qy, qe, u, t, rho = sp.symbols("a ay qy qe wy we rho")
    mult = u-2*q*t
    energy_y = ay*mult**2/2+a*mult*(yy-2*qy*t-2*q*ye)+t*ye+rho*w*u/eps**2
    flux_eta = (ye-qe*t-q*ee)*t+(u-q*t)*ee
    result = ((a*(yy-2*q*ye)-ee-2*a*qy*t)*mult
              + ay*mult**2/2+qe*t**2+rho*w*u/eps**2)
    check("energy and flux (7)", energy_y-flux_eta-result)
    # Balance the two interpolation terms with r=eps^(1/2).
    e = sp.symbols("e", positive=True)
    r = sp.sqrt(e)
    bound = e*(e/r**sp.Rational(3, 2) + sp.sqrt(r))
    check("interpolation exponent (10)", sp.simplify(bound-2*e**sp.Rational(5, 4)))
    check("trace at the reference endpoint", ((y-G)*Y).subs(y, 0)+G*Y)
    check("trace beyond the reference endpoint", ((y-G)*Y).subs(y, G/2)+G*Y/2)
    P = sp.symbols("P")
    check("overlap of adjacent phases", (y-2*ell*P)-(G-2*ell*P)-(y-G))
    print("Symbolic checks only. No uniform bound as the clearance goes to zero.")


if __name__ == "__main__":
    main()
