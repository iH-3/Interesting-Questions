#!/usr/bin/env python3
"""Exact algebra for study 65. Does not test PDE existence or passage to a limit."""
import sympy as s


def check(name, expr):
    ans = s.simplify(expr)
    if ans != 0:
        raise AssertionError((name, ans))
    print(name, "PASS")


def coordinates():
    eps, lam, mu = s.symbols("epsilon Lambda mu", positive=True)
    delta = eps**s.Rational(3, 2)*lam
    V = eps**2*lam
    check("common characteristic speed", V*s.sqrt(eps)/(eps*delta)-1)
    check("common PDE scaling", eps**2/eps-V**2/delta**2)
    h = s.sqrt(eps/mu)
    check("inner x scaling", (h**3/delta).subs(lam, mu**-2)-s.sqrt(mu))
    check("inner time scaling", h*mu/s.sqrt(eps)-s.sqrt(mu))
    check("inner speed scaling", mu**s.Rational(5, 2)/s.sqrt(mu)-mu**2)
    E, Ex, Et = s.symbols("E Ex Et", positive=True)
    W = E*mu**2
    p = mu**2*Ex/mu**s.Rational(5, 2)+Et/(E*s.sqrt(mu))
    check("D0 weighted p", s.sqrt(W)*p-s.sqrt(mu*E)*(Ex+Et/E))

    r = s.symbols("r", real=True)
    w = 1-s.exp(-r)
    check("reflected affine arc", s.diff(r-w, r)-w)
    check("reflected endpoint", (r-w).subs(r, -s.log(s.Rational(3, 4)))
          + s.log(s.Rational(3, 4))+s.Rational(1, 4))
    g, C = s.symbols("g C", positive=True)
    z, m, p0, q0 = s.symbols("z m p0 q0", real=True)
    Xsig = -g**s.Rational(3, 2)/C
    tausig = Xsig/(z*g)
    dz = (C*s.sqrt(g)*p0*tausig+C*q0*Xsig/s.sqrt(g))/g-m*z
    check("negative return branch", dz+q0+m*z+p0/z)


def gaussians():
    a, c, t, x = s.symbols("a c t x", positive=True)
    k = c*s.sqrt(2*s.pi*a)
    e = s.exp(a*t*t/2)
    J = k*(1+s.erf(s.sqrt(a/2)*t))/2
    K = x/e+J
    X = e*(k-J)
    Y = e*(J.subs(t, 1)-J)
    check("constant along return arc", s.diff(K, t)+a*(t*x-c)*s.diff(K, x))
    check("upper limit arc", s.diff(X, t)-a*(t*X-c))
    check("test arc through (0,1)", s.diff(Y, t)-a*(t*Y-c))
    check("test arc initial value", Y.subs(t, 1))
    check("full Gaussian mass", s.limit(J, t, s.oo)-k)
    w = a*(c-t*x)
    q = s.diff(w, x)-s.diff(w, t)/w
    check("test arc f", -q/2-(a*t-x/(c-t*x))/2)


def characteristics():
    w, M, N = s.symbols("W M N", positive=True)
    a, b, h, k = s.symbols("Wt Wx Wxt Wxx", real=True)
    p = b+a/w
    q = b-a/w

    def deriv(expr, dt, dx):
        return (s.diff(expr, w)*(a*dt+b*dx)
                + s.diff(expr, a)*(w*w*k*dt+h*dx)
                + s.diff(expr, b)*(h*dt+k*dx))

    pu = deriv(p, M, -w*M)
    qv = deriv(q, -N, -w*N)
    Mv, Nu = (p-q)*M*N/2, (q-p)*M*N/2
    check("p propagation", pu-(p-q)*q*M/2)
    check("q propagation", qv-(q-p)*p*N/2)
    check("time compatibility", Mv+Nu)
    check("position compatibility", -w*(-p*N*M+Mv)+w*(-q*M*N+Nu))
    check("Jacobian", M*(-w*N)-(-w*M)*(-N)+2*w*M*N)
    mixed = -qv*M-q*Mv
    check("mixed log W", mixed-(p-q)**2*M*N/2)
    check("mixed W squared", w*w*(2*mixed+4*p*q*M*N)-w*w*(p+q)**2*M*N)
    rootp = deriv(s.sqrt(w)*p, M, -w*M)
    check("weighted p", rootp+s.sqrt(w)*q*q*M/2)
    check("derivative along Z", -rootp/2-4*deriv(w**s.Rational(1, 4), M, -w*M)**2/M)
    check("log slope on physical ray", deriv(s.log(w), -1, -w)+p)


def propagation():
    f, M, w = s.symbols("f M W", positive=True)
    g, z = s.symbols("g z", real=True)
    p, q = -2*g, -2*f
    df = -(q-p)*p/4
    dM, dw = (p-q)*M/2, -p*w

    def dot(expr):
        return s.diff(expr, f)*df+s.diff(expr, M)*dM+s.diff(expr, w)*dw

    H = 2*f*M*w
    A = M*s.sqrt(w)
    check("lower f", df+f**2/4-(g-f/2)**2)
    check("log H", dot(H)/H-f-g**2/f)
    check("weighted M", dot(A)-f*M*s.sqrt(w))
    check("increasing fM", dot(f*M)-M*(g-f)**2)
    gamma = 2+2*s.sqrt(2)
    rho = (s.sqrt(10)-1)/2
    nu = 1/rho
    time = (dot(H)/H+gamma*df/f).subs(g, f*z)
    space = (rho*dot(H)/H+df/f-dw/w).subs(g, f*z)
    check("time square", time-f*(1+gamma)*(z-gamma/(2*(1+gamma)))**2)
    check("space square", space-f*(1+rho)*(z-3/(2*(1+rho)))**2)
    check("time exponent", 4+gamma/2-(5+s.sqrt(2)))
    check("distance exponent", nu-2*(s.sqrt(10)+1)/9)
    # The initial factor in the distance inequality at M=1.
    check("initial distance multiplier",
          s.expand_power_base((2*f*w)**rho*f/w, force=True)
          -2**rho*f**(1+rho)*w**(rho-1))
    if not (rho > 1 and nu > s.Rational(2, 3) and 4+gamma/2 > 3):
        raise AssertionError("asymptotic powers")
    print("strict inequalities of exponents PASS")


if __name__ == "__main__":
    coordinates()
    gaussians()
    characteristics()
    propagation()
