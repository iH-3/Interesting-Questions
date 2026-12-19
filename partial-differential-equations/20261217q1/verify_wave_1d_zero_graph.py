#!/usr/bin/env python3
"""Exact algebra for study 70. Continuation, domain and estimates are analytical."""
import sympy as sy

count = 0


def check(name, expr):
    global count
    value = sy.simplify(expr)
    if value != 0:
        raise AssertionError((name, value))
    count += 1
    print(name, "PASS")


def physical():
    x, t = sy.symbols("xi t")
    W = sy.Function("W", positive=True)(x, t)
    PDE = {W.diff(t, 2): W**2*W.diff(x, 2)}
    A = sy.sqrt(W)*(W.diff(x)+W.diff(t)/W)
    B = sy.sqrt(W)*(W.diff(x)-W.diff(t)/W)

    def L(f):
        return sy.sqrt(W)*(W*f.diff(x)+f.diff(t))

    def K(f):
        return sy.sqrt(W)*(W*f.diff(x)-f.diff(t))

    check("L log W", L(sy.log(W))-A)
    check("K log W", K(sy.log(W))-B)
    check("L B", L(B).subs(PDE)-A**2/2)
    check("K A", K(A).subs(PDE)-B**2/2)
    for key, f in (("xi", x), ("time", t)):
        result = K(L(f))-L(K(f))-(B-A/2)*L(f)-(B/2-A)*K(f)
        check("commutator "+key, result)
    H = L(A)
    result = K(H)-(B-A/2)*H-B*A**2/2-(B/2-A)*B**2/2
    result = result.subs(W.diff(x, t, t), (W**2*W.diff(x, 2)).diff(x))
    result = result.subs(W.diff(t, 3), (W**2*W.diff(x, 2)).diff(t))
    check("transport of L A", result.subs(PDE))


def labels():
    w, l, k = sy.symbols("W L K", positive=True)
    a, b = sy.symbols("A B", real=True)
    wp, wq = w*l*a, w*k*b
    bp, aq = l*a**2/2, k*b**2/2
    kp, lq = k*l*(b/2-a), l*k*(a/2-b)
    m, n = l*sy.sqrt(w), k*sy.sqrt(w)

    def dq(f):
        return f.diff(w)*wq+f.diff(a)*aq+f.diff(l)*lq

    def dp(f):
        return f.diff(w)*wp+f.diff(b)*bp+f.diff(k)*kp

    check("t compatibility", dq(m)+dp(n))
    check("xi compatibility", dq(w*m)-dp(w*n))
    check("m along q", dq(m)-m*n*(a-b)/(2*sy.sqrt(w)))
    check("n along p", dp(n)-m*n*(b-a)/(2*sy.sqrt(w)))
    check("log W pq", dq(l*a)-l*k*(a-b)**2/2)
    check("log W qp", dp(k*b)-l*k*(a-b)**2/2)
    check("W squared pq", dq(2*w**2*l*a)-w**2*l*k*(a+b)**2)
    check("W squared qp", dp(2*w**2*k*b)-w**2*l*k*(a+b)**2)
    check("signed square along q", dq(l*a**2)-l*k*a*((b-a/2)**2+a**2/4))
    check("signed square along p", dp(k*b**2)-l*k*b*((a-b/2)**2+b**2/4))
    check("weighted time", dq(w*l)-w*l*k*a/2)
    check("flux and weighted time", 2*w*wp-2*w*(w*l)*a)
    check("original ray", (w*n)/(-n)+w)


def scales():
    mu, g, E, c0, v, e, Lam = sy.symbols("mu g E c0 v eps Lambda", positive=True)
    C = c0/sy.sqrt(mu)
    W = mu**2*E
    dt = sy.sqrt(mu)*sy.sqrt(E)/C
    check("terminal parameter", dt/sy.sqrt(W)-1/c0)
    dt_l = sy.sqrt(mu*g)/C
    dx_local = mu**sy.Rational(5, 2)*g**sy.Rational(3, 2)/C
    velocity = mu**2*g*v/dt_l
    check("local wave speed", dx_local/dt_l-mu**2*g)
    check("crossing velocity", velocity-mu**sy.Rational(3, 2)*C*sy.sqrt(g)*v)
    check("zero label", velocity*dx_local/v-mu**4*g**2)
    check("time scale", dt_l/v-sy.sqrt(mu**4*g**2)/velocity)
    check("space scale", dx_local/v-mu**4*g**2/velocity)
    delta = e**sy.Rational(3, 2)*Lam
    check("incoming space factor", delta/(e**2*Lam)-1/sy.sqrt(e))
    check("incoming time factor", sy.sqrt(e)-e/sy.sqrt(e))
    check("W squared scale", (mu**2*g)**2-mu**4*g**2)


def local():
    R, S, P, Q, u, M = sy.symbols("R S P Q u M", positive=True)
    F = u**2
    Fs, Ft = 2*P*S, -2*Q*R
    Pt = -P*Q*(R-S)/(2*F)
    St, Rs = -Ft*(R-S)/(4*F), Fs*(R-S)/(4*F)
    check("local mixed s then t", 2*(Pt*S+P*St)-P*Q*(R-S)**2/F)
    check("local mixed t then s", -2*(Pt*R+Q*Rs)-P*Q*(R-S)**2/F)
    check("log P in u", (Pt/P)/(Ft/(2*u))-(R-S)/(2*u*R))
    check("positive terminal slope", (R-S-M*sy.sqrt(u))/(2*u*R)
          -(R-S)/(2*u*R)+M/(2*sy.sqrt(u)*R))
    z = sy.Symbol("z", positive=True)
    check("integral after w=z^2", 2*z/(2*sy.sqrt(z**2)*(1+z**2))
          -sy.atan(z).diff(z))
    check("limiting integral", sy.atan(1)-sy.pi/4)
    alpha, beta = sy.Rational(19, 100), sy.Rational(1, 4)
    check("kernel margin", 1-beta-(1+beta-3*alpha)-sy.Rational(7, 100))


def time_direction():
    r, R, S, v, z = sy.symbols("r R S v z", positive=True)
    k = sy.Rational(1, 4)
    ds_R = dt_S = k*(R-S)/r
    dt_left = dt_S/sy.sqrt(r)+S/(2*r**sy.Rational(3, 2))
    ds_right = ds_R/sy.sqrt(r)-R/(2*r**sy.Rational(3, 2))
    check("odd closed form", dt_left+ds_right)
    check("odd time kernel", dt_left-(R+S)/(4*r**sy.Rational(3, 2)))
    # Test the full homogeneous kernel on mathcal W(y) = y.
    s, t, h = sy.symbols("s t h", positive=True)
    C = sy.gamma(1+k)/sy.gamma(1+2*k)
    Sh = C*sy.sqrt(s-t)*(t+(1+k)/(1+2*k)*(s-t))
    Rh = -C*sy.sqrt(s-t)*(t+k/(1+2*k)*(s-t))
    check("odd integral on linear profile", sy.integrate(
        sy.cancel(Sh/sy.sqrt(s-t)).subs(t, 1), (s, 1, 1+h))
        - sy.integrate(sy.cancel(Rh/sy.sqrt(s-t)).subs(s, 1+h), (t, 1, 1+h))
        - 2*C*sy.integrate(z, (z, 1, 1+h)))
    check("odd power at the diagonal", 2*k-sy.Rational(1, 2))
    check("first time variation", sy.diff((1/(v+z*S)-1/(v-z*S))/4, z).subs(z, 0)
          +S/(2*v**2))
    check("quadratic remainder power", 2*sy.Rational(1, 5)+sy.Rational(1, 2)
          -sy.Rational(9, 10))
    check("source margin", sy.Rational(3, 10)-k-sy.Rational(1, 20))
    h, g, c0, Lam, b, D = sy.symbols("h g c0 Lambda b D", positive=True)
    check("new interval integral", sy.integrate(z**(-k), (z, 0, h))-h**(1-k)/(1-k))
    check("label normalization", sy.sqrt(D)*D**k*(h/D)**(1-k)-h**(1-k))
    mu = 1/sy.sqrt(Lam)
    check("time displacement units", mu*sy.sqrt(g)/c0*sy.sqrt(Lam)
          *(b/(mu**4*g**2))**(1-k)-Lam**sy.Rational(3, 2)*b**(1-k)/(g*c0))



if __name__ == "__main__":
    physical()
    labels()
    scales()
    local()
    time_direction()
    print(count, "exact identities passed")
