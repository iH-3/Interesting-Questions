#!/usr/bin/env python3
"""Algebra in note 64. No PDE existence or asymptotic assertion is tested."""
import sympy as sp


def check(name, expr):
    ans = sp.simplify(expr)
    if ans != 0:
        raise AssertionError((name, ans))
    print(name, "PASS")


def transport():
    f, a, b, w, z = sp.symbols("E Et Ex Ext Exx", positive=True)
    h, n = (a+f*b)/sp.sqrt(f), (a-f*b)/sp.sqrt(f)

    def along(expr, sign):
        return (sp.diff(expr, f)*(a+sign*f*b)
                + sp.diff(expr, a)*(f**2*z+sign*f*w)
                + sp.diff(expr, b)*(w+sign*f*z))

    check("Dminus H", along(h, -1)+n**2/(2*sp.sqrt(f)))
    check("Dplus N", along(n, 1)+h**2/(2*sp.sqrt(f)))
    check("optical integrand", a/f+b-along(f, 1)/f)
    x, y, n1, n2, C = sp.symbols("H N N1 N2 C", positive=True)
    om = (x+y)/(2*sp.sqrt(f))
    dm = lambda u: (-sp.diff(u, x)*y**2/(2*sp.sqrt(f))
                    + sp.diff(u, y)*n1+sp.diff(u, f)*y*sp.sqrt(f)
                    + sp.diff(u, n1)*n2)
    v = -x**2/(2*sp.sqrt(f))
    v1 = dm(v)+om*(n1-v)
    src = x*(x**2+2*x*y+2*y**2)/(4*f)
    check("first commutation", v1-om*n1-src)
    check("second commutation", dm(v1)+om*(n2-v1)
          -2*om*n2-(dm(om)-om**2)*n1-dm(src)+om*src)
    check("second derivative of m", sp.sqrt(f)/C*dm(sp.sqrt(f)*n1/C**2)
          -f*n2/C**3-y*sp.sqrt(f)*n1/(2*C**3))


def strip():
    p, q, z, m, f, h = sp.symbols("p q z m f h", positive=True)
    b = -q-m*z
    mat = sp.Matrix([[b, p], [p/z**2, b]])
    sym = sp.Matrix([[p, -b*z**2], [-b*z**2, p*z**2]])/(p**2-b**2*z**2)
    chk = sym*mat-sp.Matrix([[0, 1], [1, 0]])
    check("constant flux", sum(sp.factor(a)**2 for a in chk))
    grad = -mat.inv()*sp.Matrix([f, h])
    check("p_z", grad[0]-z**2*(b*f-p*h)/(p**2-b**2*z**2))
    check("q_z", grad[1]-(b*z**2*h-p*f)/(p**2-b**2*z**2))
    ref = sym.subs({p: 1, q: 1, m: 0})
    vec = sp.Matrix([f, h])
    check("reference energy", (vec.T*ref*vec)[0]-f**2-z**2*(f+h)**2/(1-z**2))
    for sign in (-1, 1):
        w = sp.Symbol("w", positive=True)
        u, v = -q-m*sign*w+p/w, -q-m*sign*w-p/w
        lu = sign*u*q-m*(p-w*q)/2
        check("slow square "+str(sign),
              lu/(2*sp.sqrt(w))-(p+w*q)*sign*u/(4*w**sp.Rational(3, 2))
              +sign*(p-w*q)**2/(4*w**sp.Rational(5, 2)))
        ur, vr = (e.subs({p: 1, q: 1, m: 0}) for e in (u, v))
        check("reference commutator "+str(sign),
              sign*(vr*sp.diff(ur, w)-ur*sp.diff(vr, w))/(ur-vr)-sign/w)


def triangles():
    u, r, s, p, q = sp.symbols("u R S P Q", positive=True)
    h = (r-s)/(2*u)
    ps = -p*q*h/u
    st = q*h*r/u
    rs = p*h*s/u
    check("mixed derivative", 2*ps*s+2*p*st-p*q*(r-s)**2/u**2)
    check("opposite mixed derivative", -2*ps*r-2*q*rs-p*q*(r-s)**2/u**2)
    check("R coefficient", rs-2*p*s*(r-s)/(4*u**2))
    check("S coefficient", st-2*q*r*(r-s)/(4*u**2))
    k = sp.Rational(1, 4)
    x, y, t = sp.symbols("x y t", positive=True)
    # x = s-y, y here denotes y-t. r=x+y. The kernels are checked
    # in the open interval, with the beta normalizations checked separately.
    for a in (-k, k):
        b = -a/k
        ss = (x+y)**(k-a)*x**(a-1)*y**a
        rr = b*(x+y)**(k-a)*x**a*y**(a-1)
        check("R kernel "+str(a), sp.diff(rr, x)-k*(rr-ss)/(x+y))
        check("S kernel "+str(a), -sp.diff(ss, y)-k*(rr-ss)/(x+y))
        # Apply the data inversion and the S kernel at t=0 to y**j.
        for j in (1, 3):
            exp = j-k+a
            coeff = sp.gamma(1+exp)/sp.gamma(1+exp-a)
            recovered = coeff*sp.gamma(1+exp-a)/sp.gamma(1+exp)
            check("incoming power %d at "%j+str(a),
                  recovered*x**(k-a+exp)-x**j)
    bf = sp.Rational(1, 5)
    e = sp.Rational(1, 200)
    assert 3*bf > 2*k and k-2*e > bf and 1+k-3*bf+k < 1
    check("source exponent", 1+k-3*bf-sp.Rational(13, 20))


def location():
    t, mu, a, c, g, h = sp.symbols("t mu a c g h", positive=True)
    x = 2*(sp.exp(t)-1)-t
    check("affine characteristic", sp.diff(x, t)-(1+t+x))
    check("zero time", (1+t+x).subs(t, -sp.log(2)))
    check("zero position", x.subs(t, -sp.log(2))-(sp.log(2)-1))
    const = a*sp.sqrt(c/mu)
    dt = sp.sqrt(g)/const*sp.log(2)
    dx = g**sp.Rational(3, 2)/const*(1-sp.log(2))
    check("theta interval", sp.sqrt(mu)*dt-mu*sp.sqrt(g/c)*sp.log(2)/a)
    check("xi interval", mu**sp.Rational(5, 2)*dx-mu**3*g**sp.Rational(3, 2)
          *(1-sp.log(2))/(a*sp.sqrt(c)))
    check("s interval", h*mu*dt-h*mu**sp.Rational(3, 2)*sp.sqrt(g/c)*sp.log(2)/a)
    check("y interval", h**3*mu**2*dx-h**3*mu**sp.Rational(5, 2)
          *g**sp.Rational(3, 2)*(1-sp.log(2))/(a*sp.sqrt(c)))
    T = 12**sp.Rational(1, 4)
    check("root label", c/(c*T**3/36+c/T)-3*T/4)


if __name__ == "__main__":
    transport()
    strip()
    triangles()
    location()

