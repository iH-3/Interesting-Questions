#!/usr/bin/env python3
"""Study 69. Exact algebra only. Domain coverage and estimates are proved in the text."""
import sympy as s

count = 0


def check(label, error):
    global count
    value = s.simplify(error)
    if value != 0:
        raise AssertionError((label, value))
    count += 1
    print(label, "PASS")


def physical():
    t, x = s.symbols("t xi")
    w = s.Function("W", positive=True)(t, x)
    a, b = w.diff(x)+w.diff(t)/w, w.diff(x)-w.diff(t)/w
    residual = w.diff(t, 2)-w**2*w.diff(x, 2)

    def dp(f):
        return f.diff(t)+w*f.diff(x)

    def dm(f):
        return -f.diff(t)+w*f.diff(x)

    check("D+ log W", dp(s.log(w))-a)
    check("D- log W", dm(s.log(w))-b)
    check("D+ b with PDE residual", dp(b)-(a-b)*a/2+residual/w)
    check("D- a with PDE residual", dm(a)-(b-a)*b/2+residual/w)
    check("X_z", w/w.diff(x)-2*w/(a+b))
    check("X_t at fixed z", -w.diff(t)/w.diff(x)-w*(b-a)/(a+b))
    z = s.Symbol("z")
    a, b = [s.Function(i)(t, z) for i in ("a", "b")]
    xt, xz = s.exp(z)*(b-a)/(a+b), 2*s.exp(z)/(a+b)
    dz = {a.diff(z): (b-a)/2+a.diff(t)/b, b.diff(z): (a-b)/2-b.diff(t)/a}
    check("X_tz = X_zt", xt.diff(z).subs(dz)-xz.diff(t))


def labels():
    w, m, n, a, b, h, k = s.symbols("W m n a b phi_p psi_q", nonzero=True)
    wp, wq = w*a*m, w*b*n
    aq, bp = n*(b-a)*b/2, m*(a-b)*a/2
    mq, np = m*n*(a-b)/2, m*n*(b-a)/2
    plus, minus = 2*w**2*a+h/m, 2*w**2*b+k/n
    zp, zq = m*plus, n*minus
    xz, xt = 2*w/(plus+minus), w*(minus-plus)/(plus+minus)
    check("t_pq = t_qp", mq+np)
    check("xi_pq = xi_qp", wq*m+w*mq-wp*n-w*np)
    check("xi_p via inverse", xt*m+xz*zp-w*m)
    check("xi_q via inverse", -xt*n+xz*zq-w*n)
    check("Gamma velocity", (xz-xt/minus)/(-1/minus)+w)
    check("Jacobian(t,Z)", m*zq+n*zp-m*n*(plus+minus))
    for key, term in (("pq", aq*m+a*mq), ("qp", bp*n+b*np)):
        check("log W "+key, term-(a-b)**2*m*n/2)
    check("Z_pq", zp.diff(w)*wq+zp.diff(a)*aq+zp.diff(m)*mq-w**2*(a+b)**2*m*n)
    check("Z_qp", zq.diff(w)*wp+zq.diff(b)*bp+zq.diff(n)*np-w**2*(a+b)**2*m*n)
    check("sqrt W times a", aq+a*wq/(2*w)-n*b**2/2)
    check("sqrt W times b", bp+b*wp/(2*w)-m*a**2/2)


def strip():
    y, t, e = s.symbols("y s eps", positive=True)
    V = s.Function("V", positive=True)(y, t)
    v, G = [s.Function(i)(t) for i in ("v", "Ghat")]
    g = G.diff(t)
    r = y-G
    w = V-v*r
    L = 2*v.diff(t)*g/v+g.diff(t)
    pde = {V.diff(t, 2): V**2*V.diff(y, 2)/e**2}
    check("profile source", (v*r).diff(t, 2)-v.diff(t, 2)*r+v*L)
    for sign in (1, -1):
        H = V*w.diff(y)+sign*e*w.diff(t)-e**2*L
        J = V.diff(y)-sign*e*V.diff(t)/V
        left = H.diff(y)-sign*e*H.diff(t)/V
        right = J*(V*w.diff(y)-e**2*L)/V + e**2/V*(
            (J-v)*L+v.diff(t, 2)*r+sign*e*L.diff(t))
        check(f"corrected flux {sign}", (left-right).subs(pde))

    def ray(f):
        return f.diff(t)+V*f.diff(y)/e

    P, Q = V.diff(y)+e*V.diff(t)/V, V.diff(y)-e*V.diff(t)/V
    U = V*w.diff(y)+e*w.diff(t)
    D = V-e*g
    check("velocity of log V", e*ray(s.log(V))-P)
    check("flow derivative", V.diff(y)/e-ray(s.log(V))/2-Q/(2*e))
    check("weighted Q", (ray(s.sqrt(V/e)*Q)-s.sqrt(V/e)*P**2/(2*e)).subs(pde))
    check("decomposition of VP", V*P-v*D-e*v.diff(t)*r-U)
    check("D2 along incoming ray", ray(D)-v*D/e-v.diff(t)*r-U/e+e*g.diff(t))
    check("opposite ray", (P.diff(y)-e*P.diff(t)/V).subs(pde)-(Q-P)*Q/(2*V))


def crossing():
    u, R, S, M, P, Q = s.symbols("u R S M P Q", positive=True)
    F = u**2
    Fs, Ft = 2*P*S, -2*Q*R
    Pt = -P*Q*(R-S)/(2*F)
    St, Rs = -Ft*(R-S)/(4*F), Fs*(R-S)/(4*F)
    check("F_st via Fs", 2*Pt*S+2*P*St-P*Q*(R-S)**2/F)
    check("F_ts via Ft", -2*Pt*R-2*Q*Rs-P*Q*(R-S)**2/F)
    check("outer log P", (Pt/P)/(Ft/(2*u))-(R-S)/(2*u*R))
    check("outer split", (R-S+M*s.sqrt(u))/(2*u*R)-(R-S)/(2*u*R)-M/(2*s.sqrt(u)*R))
    mu, E, C, v = s.symbols("mu E C v", positive=True)
    space = mu**s.Rational(5, 2)*E**s.Rational(3, 2)/(C*v)
    speed = mu**s.Rational(3, 2)*C*s.sqrt(E)*v
    check("zero graph units", space*speed-mu**4*E**2)
    k, alpha = s.Rational(1, 4), s.Rational(19, 100)
    index = 1+k-3*alpha
    check("translated input exponent", index-s.Rational(68, 100))
    check("kernel integrability margin", 1-k-index-s.Rational(7, 100))
    nu = 2/(s.sqrt(10)-1)
    check("power of eps in coordinate change", 2*(3*nu/2-1)-(3*nu-2))
    if not (3*nu > 2 and 3*s.Rational(1, 5) > s.Rational(1, 2)):
        raise AssertionError("power margins")
    print("positive power margins PASS")


if __name__ == "__main__":
    physical()
    labels()
    strip()
    crossing()
    print(count, "exact identities passed")
