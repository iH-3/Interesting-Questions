"""20261217q1, study 94. Exact local algebra; see the text for the estimates."""
import sympy as S


def zero(expr):
    result = S.cancel(expr)
    if result != 0:
        raise ArithmeticError(result)


def normalization():
    s, y, w, n, f, q = S.symbols("s Y W N F Ydot_t")
    # Dot is d/dtau = s d/dt. X=sY/W; q is dY/dt.
    x = s*y/w

    def dot(g, k=2):
        return s*(-g.diff(s)+q*g.diff(y)-y*g.diff(w)
                  -y**k*g.diff(n)-y*q**2*g.diff(f))

    for k in (2, 3):
        a = s**(k-1)*n/w**k
        zero(dot(a, k)-((k*x-(k-1))*a-x**k))
    z = dot(x)+(1-x)*x
    zero(z-s**2*q/w)
    e = s**4*f/w**3
    zero(dot(e)-((3*x-4)*e-x*z**2))
    a, b, v = S.symbols("delta v H")
    r = a**2*b
    zero((r**3-a**4*v).subs(v, a**2*b**3))
    zero((r**12*v**(-3)-a**16*v).subs(v, a**2*b**3))
    print("Moment laws (8), speed conversion, weights (19) and energy law (29) PASS")


def branches():
    x, y, a, b = S.symbols("x y a b")
    gap = 12*(b-a**2)-(x-y)**2
    zero(gap-4*(3*b-x*x-x*y-y*y)+3*(2*a-x-y)*(2*a+x+y))
    m, d, v, e = S.symbols("m d d_dot e")
    x, y = m+d, m-d
    dm = (2*x-1)*m-x**2
    zero(dm-(m**2-m-d**2))
    zero(dm-((2*y-1)*m-y**2))
    zx = dm+v+(1-x)*x
    zy = dm-v+(1-y)*y
    B = v+(1-2*m)*d
    zero((zx+zy)/2+2*d**2)
    zero((zx-zy)/2-B)
    rhs = (3*x-4)*e-x*zx**2-((3*y-4)*e-y*zy**2)
    zero(rhs/(2*d)-(3*e-4*d**4-B**2+4*m*d*B))
    print("Variance separation (10) and nonzero-branch identity (30) PASS")


def transport():
    u, w, t, b, h = S.symbols("u u_x u_t u_xx u_tx")
    source, D = -2*u*t*w**2, t**2-3*u**2*w**2

    def dt(g):
        return t*g.diff(u)+u**2*b*g.diff(t)+h*g.diff(w)

    def dx(g):
        return w*g.diff(u)+h*g.diff(t)+b*g.diff(w)

    for sign in (-1, 1):
        p, q = t-sign*u*w, t+sign*u*w
        zero(dt(p)+sign*u*dx(p)+sign*w*q)
        zero(-sign*w*q*u-p*q/2+q**2/2)
        zero(dt(p**2)+dx(sign*u*p**2)-source+sign*w*D)
    zero(((t+u*w)**2-(t-u*w)**2)/2-2*u*t*w)
    a, b, c, d = S.symbols("f g fprime gprime")
    l, r, v, z = 2*a**3/3, 2*b**3/3, 2*a*a*c, 2*b*b*d
    zero(a*c*c+b*d*d-(v+z)**2/(6*(l+r))-a*b*(a*d-b*c)**2/(a**3+b**3))
    zero((b-a)/(b+a)+(a/b-1)/(a/b+1))
    print("Flux deficit (1), transport (24), both balances (26) and width ratio (31) PASS")


if __name__ == "__main__":
    normalization()
    branches()
    transport()
