"""20261217q1, study 93. Exact algebra in the two open sign regions.
The geometric, compactness, limit and uniform lower bounds are proved in the text.
"""
import sympy as S


def zero(expr):
    value = S.cancel(expr)
    if value != 0:
        raise ArithmeticError(value)


def check_transport():
    u, z, w, xx, tx, J = S.symbols("u u_t u_x u_xx u_tx J")
    source = -2*u*z*w**2
    D = z**2 - 3*u**2*w**2

    def dt(f):
        return z*f.diff(u) + u**2*xx*f.diff(z) + tx*f.diff(w)

    def dx(f):
        return w*f.diff(u) + tx*f.diff(z) + xx*f.diff(w)

    for sign in (-1, 1):
        # Ray speed sign*u, transported component v, along-value derivative y.
        v, y = z-sign*u*w, z+sign*u*w

        def ray(f):
            return dt(f) + sign*u*dx(f) + sign*w*J*f.diff(J)

        zero(ray(u)-y)
        zero(ray(v)+sign*w*y)
        zero(ray(J*v)+2*J*u*w**2)
        zero(z*ray(J*v)-J*source)
        zero(ray(J*u*v)-J*D)
        zero(ray(J*v**2)-J*(source-sign*w*D))
        for density, rhs in ((v**2, source-sign*w*D), (u*v, D)):
            flux = sign*u*density
            zero(dt(density)+dx(flux)-rhs)
            zero(density.subs(u, 0) - (z**2 if density == v**2 else 0))
            for side in (-1, 1):
                # Outward normal side, boundary speed -side*u.
                edge = side*flux + u*density
                Ydot = z-side*u*w
                expected = 2*u*Ydot**2 if density == v**2 else 2*u**2*Ydot
                zero(edge-(expected if side == sign else 0))
        zero((dt(u**3)+sign*u*dx(u**3))*S.Rational(2, 3) - 2*u**2*y)
    zero(dt(u*z)-dx(u**3*w)-D)
    print("Both characteristic laws (20), (24), graph and edge terms (25)-(27) PASS")


def check_corners():
    # Mixed difference on the four past cones, evaluated off their sides.
    for i in (0, 1):
        for j in (0, 1):
            zero(i*j-i-j+1-(1-i)*(1-j))
    left, right, source, Dterm = S.symbols("F_L F_R S_int wD_int")
    du = source-left-right
    for sign in (-1, 1):
        edge = left if sign == -1 else right
        zero((du+2*edge-source+sign*Dterm).subs(Dterm, left-right))
    J, r, b, H, v = S.symbols("J r b H v")
    zero((H/b-J*v**2).subs({H: r*v**2, b: r/J}))
    # Along fixed positive ray, b' = -2u/B in (16).
    B, u, p = S.symbols("B u p")
    zero(-S.Rational(1, 2)*B*p**2*(-2*u/B)-u*p**2)
    print("Corner inclusion, scale c=H/b for b=r/J, cut (16) and layer signs PASS")


def check_tail():
    a, b, x, y, I = S.symbols("Y_L Y_R Y_Ldot Y_Rdot I")
    m, n = 2*a**3/3, 2*b**3/3
    dm, dn = m.diff(a)*x, n.diff(b)*y
    int_B = I + (a**3+b**3)/3
    dA = 2*I-(a**3+b**3)
    zero(S.Rational(4, 5)*(int_B-dA/2)-m-n)
    common = (dm+dn)**2/(6*(m+n))
    excess = (dm*n-dn*m)**2/(6*m*n*(m+n))
    zero(dm**2/(6*m)-a*x**2)
    zero(dn**2/(6*n)-b*y**2)
    zero(common+excess-a*x**2-b*y**2)
    zero(excess-a*b*(a*y-b*x)**2/(a**3+b**3))
    zero(common.subs(a, 0)-b*y**2)
    zero(common.subs(b, 0)-a*x**2)
    print("Horizontal reconstruction (30), flux sum (31) and density in (32) PASS")


if __name__ == "__main__":
    check_transport()
    check_corners()
    check_tail()
