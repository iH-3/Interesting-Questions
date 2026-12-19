#!/usr/bin/env python3
"""20261217q1, note 56. Symbolic checks, Python 3.9+ and SymPy.

These are identities. They do not test existence, compactness, gluing or
the global Cauchy problem. The integrations by parts in the note use the
periodicity of the indicated primitives, checked here by differentiation.
"""
import sympy as sp


def check(name, expr):
    value = sp.cancel(sp.expand(expr))
    if value != 0:
        raise ArithmeticError((name, value))
    print(name, "PASS")


def deriv(expr, pairs):
    return sum(sp.diff(expr, var)*rhs for var, rhs in pairs)


def main():
    z, b, bp, c, cp, r, d, e, E, ell = sp.symbols("z b bp c cp r d e E l")
    v, vz, vs, vzz, vzs, vss = sp.symbols("v vz vs vzz vzs vss")
    # U_t=A^2 Q/lambda times adv. Differentiate again at fixed x.
    drift = b*r
    adv = vs+c*v+drift*(vz-z*v)
    Ds = [(b, bp), (c, cp), (v, vs), (vs, vss), (vz, vzs)]
    Dz = [(z, 1), (r, 1+z*r), (v, vz), (vs, vzs), (vz, vzz)]
    lhs = (deriv(adv, Ds)+(2*c+b)*adv+drift*(deriv(adv, Dz)-z*adv)
           - v**2*(vzz-z*vz-v))
    eq = (vss+2*d*vzs+(b+3*c-2*d*z)*vs+e*(vz-z*v)+ell*v
          - E*(vzz-z*vz-v))
    sub = {d:drift, e:(bp+(2*b+3*c)*b)*r, ell:cp+b*c+2*c*c, E:v*v-drift**2}
    check("physical coordinates (2)", lhs-eq.subs(sub))

    y, yp, B, Bp, a, beta, C, phi, T = sp.symbols("Y Yp B Bp alpha beta C Phi T0")
    G, Gz, Gzz, Gs, Gzs, Gss = sp.symbols("G Gz Gzz Gs Gzs Gss")
    target = z*r*(2*B*yp+Bp*y)-(1+3*a)*B*yp-a*Bp*y
    linear = Gss+3*y*y*G-y*y*(Gzz-z*Gz)-target
    lin_sub = {b:beta*B, bp:beta*Bp, c:a*beta*B, cp:a*beta*Bp,
               v:y+beta*G, vz:beta*Gz, vs:yp+beta*Gs, vzz:beta*Gzz,
               vzs:beta*Gzs, vss:-y**3+beta*Gss}
    check("frozen linear equation (3)", sp.diff(lhs.subs(lin_sub), beta).subs(beta, 0)-linear)
    F = y*phi-2*C*yp
    K, Kp = sp.symbols("K Kp")
    rhsK = 2*y*y*F+5*C*(1+a)*y*y*yp-(1+3*a)*B*yp-a*Bp*y
    dt = [(y, yp), (yp, -y**3), (phi, B-C*y*y), (B, Bp), (K, Kp), (Kp, rhsK-3*y*y*K)]
    dx = [(z, 1), (r, 1+z*r), (T, r)]
    Dt = lambda f: deriv(f, dt)
    Dx = lambda f: deriv(f, dx)
    op = lambda f: Dx(Dx(f))-z*Dx(f)
    check("temporal particular solution", Dt(Dt(F))+y*y*F-2*B*yp-Bp*y)
    check("spatial first identity", op(z*r)-2-2*z*r)
    check("spatial second identity", op(T)-1)
    g = z*r*F+5*C*(1+a)*T*yp+K
    check("complete first variation (4)", Dt(Dt(g))+3*y*y*g-y*y*op(g)-target)
    # Differential form of the Fredholm orthogonality calculation.
    on_shell = lambda f: sp.expand(f).subs(yp**2, (1-y**4)/2)
    check("periodic derivative for Y^6", Dt(y**3*yp)-3*y*y*yp**2+y**6)
    check("periodic derivative for B", on_shell(3*B*yp**2+Bp*y*yp-Dt(B*y*yp)-B))
    check("periodic derivative for F", 2*y*y*F*yp-Dt(y**4*phi/2)
          +B*y**4/2-C*y**6/2+4*C*y*y*yp**2)
    P, J, I4 = sp.symbols("P J I4")
    dot = (-I4/2-5*P/10)+(5*(1+a)*P/5)-(P-I4)/2-a*P
    check("orthogonality after 5 C J = P", dot)

    Z2 = sp.symbols("Z2")
    f1 = C*beta*(5*(1+(2*Z2-3)/5)*T-2*z*r)
    check("edge cancellation (5)", Dx(f1)-2*C*beta*((Z2-z*z)*r-z))
    check("central second derivative", Dx(Dx(f1)).subs({z:0, r:0})-2*C*beta*(Z2-1))

    J, p, q, o, W, Nz, Nzz, Nze, Nee = sp.symbols("J p q omega W Nz Nzz Nze Nee")
    hz, zz, ze, ee = sp.symbols("hz hzz hze hee")
    H = o**2-2*d*o*q-E*q*q
    t2, xt, x2 = J*ee+Nee, J*ze+Nze, J*zz+Nzz
    graph = eq.subs({vss:o**2*t2, vzs:o*(xt-q*t2), vzz:x2-2*q*xt+q*q*t2,
                     vs:p, vz:J*hz+Nz, v:W})
    rhs = (H*Nee+2*(E*q+d*o)*Nze-E*(Nzz-z*Nz)
           +(b+3*c-2*d*z)*p+e*(J*hz+Nz)+(E+ell-e*z)*W)
    check("moving graph (8)", graph-rhs+J*(E*(zz-z*hz)-2*(E*q+d*o)*ze-H*ee))

    A, Az, R, Rz, Re, w, u, t, rho = sp.symbols("A Az R Rz Re w wz we rho")
    mult = u-2*R*t
    energy_z = Az*mult**2/2+A*mult*(zz-2*Rz*t-2*R*ze)+t*ze+rho*w*u
    flux_eta = (ze-Re*t-R*ee)*t+(u-R*t)*ee
    source = A*(zz-2*R*ze-z*u)-ee
    check("energy and flux (11)", energy_z-flux_eta
          - ((z*A*u+source-2*A*Rz*t)*mult+Az*mult**2/2+Re*t*t+rho*w*u))
    x = sp.symbols("x", positive=True)
    area = sp.sqrt(2)*sp.integrate(1/sp.sqrt(1-x**2), (x, 0, 1))
    check("ray count coefficient (1)", sp.simplify(sp.sqrt(2)/area-2/sp.pi))
    width, Y0, flow, shift, ell0 = sp.symbols("y Ystar Dstar Gstar ell0")
    w0 = width-flow
    check("edge affine profile", w0*Y0*(1+2*ell0/w0*(flow-shift)/(2*ell0))
          - (width-shift)*Y0)
    radius, z0 = sp.symbols("radius Zj", positive=True)
    check("travel time near a root (15)",
          z0*sp.integrate(x/sp.sqrt(2), (x, 0, radius/sp.sqrt(z0)))
          - radius**2/(2*sp.sqrt(2)))
    print("Symbolic checks only. No global Cauchy conclusion.")


if __name__ == "__main__":
    main()
