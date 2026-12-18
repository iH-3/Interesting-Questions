#!/usr/bin/env python3
"""20261217q1, note 47. Python 3.9+ with SymPy.
Check identities and constants exactly. The analytic arguments, existence of the
local solutions, limiting operations and extension statements are in the note.
"""
from fractions import Fraction as Q
import sympy as S

checks = 0


def test(value, name):
    global checks
    if not value:
        raise AssertionError(name)
    checks += 1


def zero(x, name):
    test(S.simplify(x) == 0, name)


def transport():
    t, x = S.symbols('t x')
    u = S.Function('u')(x, t)
    p, w = u.diff(t), u.diff(x)
    for sign in (-1, 1):
        def adv(g):
            return g.diff(t)-sign*u*g.diff(x)
        q = p/u+sign*w
        s = p/u-sign*w
        eq = {u.diff(t, 2): u**2*u.diff(x, 2)}
        zero(adv(S.log(u))-s, 'logarithm')
        zero(adv(q).subs(eq)+s*(q+s)/2, 'q')
        zero(adv(S.sqrt(u)*q).subs(eq)+S.sqrt(u)*s**2/2, 'monotonicity')
        zero((s-q)/2+sign*w, 'flow')
    H, D, J, q, s, k = S.symbols('H D J q s k', positive=True)
    A = S.symbols('A', real=True)
    # H is the value of u along the curve, D=H^A times a primitive.
    primitive = S.symbols('primitive')
    zero((H**A*primitive).diff(H)*s*H+H**A*H**(-A)
         -(1+A*s*H**A*primitive), 'clock')
    F = S.Function('F')
    Y, V = D*q, D*s
    vals = (J, D, q)
    derivatives = (J*(s-q)/2, 1+A*s*D, -s*(s+q)/2)

    def along(f):
        return sum(f.diff(v)*d for v, d in zip(vals, derivatives))

    zero(D*along(Y)-Y-(A-S.Rational(1, 2))*Y*V+V**2/2, 'Y evolution')
    zero(along(J*D*F(Y))/J-(1-Y/2+(A+S.Rational(1, 2))*V)*F(Y)
         -along(Y)*D*F(Y).diff(q)/D, 'multiplier')


def powers():
    a, v, y, m, k = S.symbols('a v y m k', real=True)
    b = 1+a*m
    c = m-1-b*b
    direct = 1-y/2+(1+a)*v+(m-1)*(1+a*v-v*v/(2*y))
    square = m-c*y/(2*(m-1))-(m-1)*(v-b*y/(m-1))**2/(2*y)
    zero(direct-square, 'completed square (7)')
    ck = c.subs(a, k-S.Rational(1, 2))
    zero(S.discriminant(ck, m)-4*(S.Rational(1, 2)-k**2), 'discriminant')
    for sg in (-1, 1):
        root = (1-k+sg*S.sqrt(S.Rational(1, 2)-k**2))/(k-S.Rational(1, 2))**2
        zero(ck.subs(m, root), 'root')
    critical = 4+2*S.sqrt(2)
    zero(ck.subs({k: 0, m: critical}), 'ordinary endpoint')
    zero((1-critical/2)/(critical-1)-(1-S.sqrt(2)), 'exceptional ratio')
    zero(ck.subs(k, S.Rational(1, 2))-m+2, 'square root')
    zero(ck.subs(m, 2)-1+4*k**2, 'coincidence condition')
    tab = [(2, -S.Rational(1, 2), S.Rational(1, 2)),
           (5, -S.Rational(1, 10), S.Rational(7, 10)),
           (critical, 0, 1/S.sqrt(2)),
           (10, S.Rational(1, 10), S.Rational(7, 10)),
           (26, S.Rational(7, 26), S.Rational(17, 26))]
    for power, lo, hi in tab:
        for edge in (lo, hi):
            zero(ck.subs({k: edge, m: power}), 'table edge')
    # Test the sign on both sides of the admissible interval, including
    # thresholds, with exact rational evaluations of the quadratic.
    for K in (Q(-3, 4), Q(-2, 3), Q(-1, 2), Q(0), Q(1, 2), Q(2, 3), Q(3, 4)):
        for M in (Q(5, 4), Q(2), Q(3), Q(17, 4), Q(6), Q(7), Q(10), Q(30)):
            C = M-1-(1+(K-Q(1, 2))*M)**2
            test(C <= 0 or 2*K*K < 1, 'range')
            for V in (Q(-2), Q(-1), Q(0), Q(2, 5), Q(2)):
                B = 1+(K-Q(1, 2))*M
                # Residual for slope ratio V, after dividing by Y^m.
                lhs = Q(1, 2)-B*V+(M-1)*V**2/2
                rhs = C/(2*(M-1))+(M-1)*(V-B/(M-1))**2/2
                test(lhs == rhs and (C <= 0 or lhs > 0), 'quadratic sign')


def exponential():
    v, y, k = S.symbols('v y k', positive=True)
    direct = 1-y/2+v+k*(y-v*v/2)
    upper = 1-y/2+k*y+1/(2*k)
    zero(direct-upper+k*(v-1/k)**2/2, 'square (16)')
    zero(upper.subs(k, 1/y)-2, 'linear branch')
    f = S.exp(y/2)/(y-4)**2
    zero(upper.subs(k, f.diff(y)/f)+4*(y-12)/((y-4)*(y-8)), 'critical branch')
    zero(upper.subs(k, Q(1, 4))-3+y/4, 'tail branch')
    zero(f.subs(y, 12)-S.exp(6)/64, 'continuity')
    test(Q(24, 8) == 3, 'last threshold')
    n = S.symbols('n', integer=True, positive=True)
    def moment(r):
        return 2**r*S.factorial(r)*(r-1)
    zero(moment(n)/moment(n-1)-2*n*(n-1)/(n-2), 'moment product')
    zero(S.diff(-2*(y+2)*S.exp(-y/2), y)-y*S.exp(-y/2), 'tail primitive')


def coordinates():
    m, n, u, q, s = S.symbols('m n u q s')
    z = (q+s)/2
    w = (q-s)/2
    mb, na, sb, qa = -z*m*n, -z*m*n, -z*q*n, -z*s*m
    ua, ub = s*u*m, q*u*n
    zero(mb-na, 't')
    zero(sb*m+s*mb+2*z**2*m*n, 'log u, ab')
    zero(qa*n+q*na+2*z**2*m*n, 'log u, ba')
    zero(-ub*m-u*mb+u*w*m*n, 'X, ab')
    zero(ua*n+u*na+u*w*m*n, 'X, ba')
    zero(2*(2*u*ub*s*m+u**2*sb*m+u**2*s*mb)+4*u**2*w**2*m*n, 'square field')
    zero(u*n*m+u*m*n-2*u*m*n, 'Jacobian')


def extremals():
    b, a, l, M = S.symbols('b a l M', real=True)
    c = b*(1+b)/2
    q, u, dt = S.exp(-c*l), S.exp(b*l), S.exp(c*l)
    s = b*q
    J = S.exp((b-1)*l/2)
    lam, h = (1-2*b-b**2)/2, a*b-b**2/2
    zero(u.diff(l)/(dt*u)-s, 'profile')
    zero(q.diff(l)/dt+(q+s)*s/2, 'compatibility')
    zero(J.diff(l)/dt-J*(s-q)/2, 'stretch')
    zero(J*dt-S.exp(-lam*l), 'weighted area')
    zero(q*u**(a+S.Rational(1, 2))-S.exp(h*l), 'clock prefactor')
    zero(dt*u**(-a-S.Rational(1, 2))-S.exp(-h*l), 'clock integrand')
    # At the critical endpoint b=(1+a*M)/(M-1), (M-1)*b^2=1.
    b0 = (1+a*M)/(M-1)
    poly = (1+a*M)**2-(M-1)
    zero((lam-M*h).subs(b, b0)+poly/(2*(M-1)), 'beta*h')
    zero(h.subs(b, b0)-(2*a*(1+a*M)-1)/(2*(M-1))
         +poly/(2*(M-1)**2), 'h sign')
    for sg in (-1, 1):
        B = -1+sg*S.sqrt(2)
        zero(lam.subs(b, B), 'degenerate tail measure')
        zero(h.subs({b:B, a:sg/S.sqrt(2)-S.Rational(1, 2)}), 'boundary growth')
    t, r = S.symbols('t r', positive=True)
    s, q = 1/t, 1/t+1/S.sqrt(t)
    J, D = S.exp(1-S.sqrt(t)), 2*(t-S.sqrt(t))
    zero(q.diff(t)+(q+s)*s/2, 'critical example')
    zero(J.diff(t)-J*(s-q)/2, 'critical measure')
    zero(D.diff(t)-1-D*s/2, 'critical clock')
    zero((D*q).subs(t, r*r)-2*r+2/r, 'critical tail')


def geometry():
    p = 4+2*S.sqrt(2)
    zero(2/p+1/S.sqrt(2)-1, 'Holder')
    zero(p/(2*S.sqrt(2))-1-S.sqrt(2), 'series exponent')
    zero((S.sqrt(2)-1)*(1+S.sqrt(2))-1, 'block exponent')
    zero((1-2/p)/2-1/(2*S.sqrt(2)), 'area exponent')
    zero((1-S.sqrt(2))*(-1-S.sqrt(2))-1, 'area scaling')
    test(Q(7, 8) > Q(4, 5), 'height comparison')
    test(Q(3, 2)/4 < Q(1, 2), 'exponential parameter')
    t, h, L = S.symbols('t h L', positive=True)
    zero(2*S.integrate(2*h*t, (t, 0, L/2))-h*L**2/2, 'diamond area')
    for j in (1, 2, 3, 7, 19, 64):
        # Exact variation-of-constants for a linear zero y=t.
        k = S.Rational(j-1, j)
        D = t/(1-k)
        zero(D.diff(t)-1-k*D/t, 'zero entrance limit')


if __name__ == '__main__':
    for group in (transport, powers, exponential, coordinates, extremals, geometry):
        before = checks
        group()
        print(f'PASS: {group.__name__}, {checks-before} exact checks')
    print(f'PASS: {checks} checks in total')
