#!/usr/bin/env python3
"""20261217q1, note 61. Exact identities, Python 3.9+ and SymPy.

No discretization of the PDE. The extension, uniform estimates,
limits of solutions and domain of dependence are not checked here.
"""
import sympy as sp


def check(name, expr):
    v = sp.simplify(expr)
    if v != 0:
        raise ArithmeticError((name, v))
    print(name, "PASS")


def scales():
    D, eps, mu, t, X, tau, a0 = sp.symbols(
        "D eps mu t X tau a0", positive=True)
    T = 12**sp.Rational(1, 4)
    a, c = 1/sp.sqrt(2), 6*D
    lam, k, A0 = a*T, D*T, 2*D/a
    h = sp.sqrt(eps/mu)
    B = D*t**3/6+c/t
    b = B.subs(t, T)
    check("wave scaling", eps**2/(h*mu)**2 - eps**4/(h**3*mu**2)**2)
    check("stationary time", sp.diff(B, t).subs(t, T))
    check("quadratic coefficient", sp.diff(B, t, 2).subs(t, T)/2-k)
    check("phase coefficient", 4*D*a-A0)
    check("leading log", 3*A0/2-a*c)
    J = A0/lam*(-sp.log(mu)/2+sp.log(a0)-1)
    check("constant shift", a*t*J+A0*(1+sp.log(mu)/2-sp.log(a0))
          - a*(t-T)*J)
    E0 = a*t*(X-(B-b)/mu**2)
    check("outer to inner expansion", a*(h*t*h**3*(b+mu**2*X)
          - D*(h*t)**4/6)/eps**2-a*c/mu**2-E0)
    Lj = E0+a*(t-T)*J+A0*sp.log(X)
    check("time residual", mu**2*sp.diff(Lj, t, 2)+A0*(a*t)**2)
    check("space residual", sp.diff(Lj, X, 2)+A0/X**2)
    check("inner limit", sp.limit(E0.subs(t, T+mu*tau), mu, 0)
          - lam*(X-k*tau**2))
    check("upper slope conversion", sp.sqrt(eps)*h-eps/sp.sqrt(mu))
    check("lower slope conversion", mu**sp.Rational(5, 2)/mu**2
          - sp.sqrt(mu))


def transport():
    E, w, z, p, q, M, N = sp.symbols("E w z p q M N", positive=True)
    # w=E_X, z=E_r. Second order jets, with E_rr eliminated by the PDE.
    xx, xr = sp.symbols("xx xr")
    Dx = lambda f: sp.diff(f, E)*w+sp.diff(f, w)*xx+sp.diff(f, z)*xr
    Dr = lambda f: sp.diff(f, E)*z+sp.diff(f, w)*xr+sp.diff(f, z)*E**2*xx
    pp, qq = w+z/E, w-z/E
    check("transport p", (Dr(pp)-E*Dx(pp))-(pp-qq)*qq/2)
    check("transport q", (-Dr(qq)-E*Dx(qq))-(qq-pp)*pp/2)
    pu, qv = (p-q)*q*M/2, (q-p)*p*N/2
    Nu, Mv = (q-p)*M*N/2, (p-q)*M*N/2
    Eu, Ev = -E*q*M, -E*p*N
    check("time form", Mv+Nu)
    check("space form", -Ev*M-E*Mv+Eu*N+E*Nu)
    check("logarithmic derivative u then v", -qv*M-q*Mv-(p-q)**2*M*N/2)
    check("logarithmic derivative v then u", -pu*N-p*Nu-(p-q)**2*M*N/2)
    check("transport sqrt(E)*p", pu+p*Eu/(2*E)+q**2*M/2)
    check("transport sqrt(E)*q", qv+q*Ev/(2*E)+p**2*N/2)
    check("label Jacobian", E*M*N+E*N*M-2*E*M*N)
    check("transverse comparison", Eu*N+E*Nu+(p+q)/2*E*M*N)
    m = sp.Symbol("slope")
    mi, ni = (1-m/E)/2, (1+m/E)/2
    check("curve time tangent", mi+ni-1)
    check("curve space tangent", -E*mi+E*ni-m)
    check("fixed time spacing", -2*E*mi+(E-m))


def flux():
    E, ex, et, wx, wt, wxx, wxt, f = sp.symbols(
        "E ex et wx wt wxx wxt f")
    wtt = E**2*wxx-f
    U, V = E*wx-wt, E*wx+wt
    def dx(g):
        return sp.diff(g, E)*ex+sp.diff(g, wx)*wxx+sp.diff(g, wt)*wxt
    def dt(g):
        return sp.diff(g, E)*et+sp.diff(g, wx)*wxt+sp.diff(g, wt)*wtt
    for sign in [-1, 1]:
        G = E*wx+sign*wt
        check("error transport "+str(sign), dx(G)-sign*dt(G)/E
              - (ex-sign*et/E)*(U+V)/(2*E)-f/E)
    check("square flux", dx(U**2+V**2)+dt((U**2-V**2)/E)
          - ex*(U+V)**2/E-2*f*(U+V)/E)
    X, A, C = sp.symbols("X A C", positive=True)
    check("far source", -C*A**2/E+C*E/X**2
          - C*(E-A*X)*(E+A*X)/(E*X**2))
    g, l, ap, dA, err = sp.symbols("g l ap dA err")
    R = l+g/A
    check("trace equation", (A*R+err)-g-dA-(A*l+err-dA))
    check("trace slope", (A+wx+(ap*R-A*g+wt)/E)
          - (A*(E-g)/E+ap*R/E+V/E))


def rates():
    D, mu, t, th, H, r, lam, k, E = sp.symbols(
        "D mu t th H r lam k E", positive=True)
    a, c, T = 1/sp.sqrt(2), 6*D, 12**sp.Rational(1, 4)
    g = D*(T**4-t**4)/(2*mu*t**2)
    check("lower wing speed squared", a**2*c/(mu*g)-a**2*t**2/(1-(t/T)**4))
    primitive = a*T**2/2*sp.asin((t/T)**2)
    check("lower compression primitive", sp.diff(primitive, t)
          - a*t/sp.sqrt(1-(t/T)**4))
    check("lower compression rate", primitive.subs(t, T)-primitive.subs(t, 0)
          - sp.pi*a*T**2/4)
    x = c/th+c/(a*th**3)+3*c/(a**2*th**5)
    check("moving ray expansion", sp.diff(x, th)+a*(th*x-c)+15*c/(a**2*th**6))
    check("limiting spacing exponent", sp.integrate(lam*sp.sqrt(H/r),
          (r, 0, H))-2*lam*H)
    check("slope coefficient", 2*lam*sp.sqrt(2*k*H/E)/sp.sqrt(2*lam*H)
          - 2*sp.sqrt(lam*k/E))


if __name__ == "__main__":
    scales()
    transport()
    flux()
    rates()

