#!/usr/bin/env python3
"""20261217q1, note 58. Python 3.9+ and SymPy.

Checks algebra for both characteristic families, including signs, fluxes,
the characteristic coordinate constraints and the limiting slope. It does
not verify the PDE estimates or continuation at a zero.
"""
import sympy as sp


def check(name, expr):
    value = sp.cancel(sp.expand(expr))
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def main():
    U, eps = sp.symbols("V eps", positive=True)
    Uy, Ut, Uyt, Utt = sp.symbols("Vy Vs Vys Vss")
    vy, vt, vyt, vtt = sp.symbols("V0y V0s V0ys V0ss")
    c = eps/U
    # V_yy=c^2 V_ss and (V0)_yy=0.
    dy = {U:Uy, Uy:c*c*Utt, Ut:Uyt, vy:0, vt:vyt}
    dt = {U:Ut, Uy:Uyt, Ut:Utt, vy:vyt, vt:vtt}

    def deriv(expr, pairs):
        return sum(sp.diff(expr, key)*val for key, val in pairs.items())

    def D(expr, sign):
        return deriv(expr, dy)+sign*c*deriv(expr, dt)

    p, q = Uy+c*Ut, Uy-c*Ut
    A, B = U*(Uy-vy)-eps*(Ut-vt), U*(Uy-vy)+eps*(Ut-vt)
    check("D_minus p (3)", D(p, -1)-q*(q-p)/(2*U))
    check("D_plus q (3)", D(q, 1)-p*(p-q)/(2*U))
    check("square root transport (3)", D(sp.sqrt(U)*q, 1)-p*p/(2*sp.sqrt(U)))
    check("D_plus A (4)", D(A, 1)-p*(A+B)/(2*U)-eps**2/U*vtt)
    check("D_minus B (4)", D(B, -1)-q*(A+B)/(2*U)-eps**2/U*vtt)
    energy, flux = A*A+B*B, c*(A*A-B*B)
    check("divergence (5)", deriv(energy, dy)+deriv(flux, dt)
          - Uy/U*(A+B)**2-2*eps**2/U*vtt*(A+B))
    check("incoming boundary flux", energy-flux/c-2*B**2)
    check("opposite boundary flux", energy+flux/c-2*A**2)

    # Characteristic variables l=y_alpha, n=y_beta.
    p, q, l, n, mp = sp.symbols("p q l n mprime")
    cross = (p+q)*l*n/(2*U)
    da = {U:q*l, n:cross, p:q*(q-p)*l/(2*U)}
    db = {U:p*n, l:cross, q:p*(p-q)*n/(2*U)}
    check("s compatibility (10)", deriv(c*n, da)-deriv(-c*l, db))
    check("V compatibility (10)", deriv(p*n, da)-deriv(q*l, db))
    check("time on diagonal (10)", c*(mp+1/c)/2-c*(mp-1/c)/2-1)
    jac = sp.det(sp.Matrix([[l, n], [-c*l, c*n]]))
    check("chart Jacobian", jac-2*c*l*n)

    v, vp, g, w, ws, wy, r = sp.symbols("v vp g w ws wy r")
    k = g/v
    u = r-eps*k
    V = v*r+w
    check("stable position equation", V/eps-g-(v*u+w)/eps)
    check("reconstruction of p", v+wy+eps/V*(vp*r-v*g+ws)
          - (v*(V-eps*g)/V+eps*vp*r/V+(V*wy+eps*ws)/V))
    alpha, s, coef = sp.symbols("v_alpha v_s coef", positive=True)
    check("limit of half q (17)", sp.simplify(
        alpha*sp.sqrt(coef*alpha**2/(coef*s**2))-alpha**2/s))
    print("Algebraic identities only. The time interval stays inside one lobe.")


if __name__ == "__main__":
    main()
