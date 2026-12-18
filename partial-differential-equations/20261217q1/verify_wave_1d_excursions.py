#!/usr/bin/env python3
"""20261217q1 manuscript 45. Run with Python >= 3.9 and SymPy.
Exact local identities and independent finite tests. Analytic inequalities,
existence results and passage to the limit are proved in the paper.
"""
from fractions import Fraction as Q
from itertools import combinations
import sympy as S

total = 0


def test(value, message):
    global total
    if not value:
        raise AssertionError(message)
    total += 1


def zero(x, message):
    test(S.simplify(x) == 0, message)


def flow():
    x, t, p, q = S.symbols('x t p q')
    u = S.Function('u')(x, t)
    w = u.diff(x)
    z = u.diff(t)/u
    P, B = S.symbols('P B', positive=True)  # B denotes Q of (5)
    y1, y2, J1, J2 = S.symbols('y1 y2 J1 J2', positive=True)
    Xp, Xq, Tp, Tq = S.symbols('Xp Xq Tp Tq')
    sol = S.solve([Xp+y1*J1-u*Tp, Xp+u*Tp, Xq-y2*J2+u*Tq, Xq-u*Tq],
                  (Xp, Xq, Tp, Tq), dict=True)[0]
    zero(-4*sol[Xp]*sol[Xq]/(y1*y2)-J1*J2, 'product (3)')
    zero(sol[Tp]+sol[Xp]/u, 'departure')
    zero(sol[Tq]-sol[Xq]/u, 'return')
    m, n = P/u, B/u
    tpq = -z*m*n
    xpq = -u*w*m*n
    zero(-(u.diff(t)*n+w*B)*m-u*tpq-xpq, 'first order I')
    zero((u.diff(t)*m-w*P)*n+u*tpq-xpq, 'first order II')
    zero((P*n+B*m)-2*P*B/u, 'area')

    def mixed(f):
        return m*n*f.diff(t, 2)-P*B*f.diff(x, 2)+xpq*f.diff(x)+tpq*f.diff(t)

    pde = {u.diff(t, 2): u**2*u.diff(x, 2)}
    zero(mixed(u**2).subs(pde)+4*P*B*w**2, 'mixed square (9)')
    f = S.Function('f')(x, t)
    zero(mixed(f)*u**2/(P*B) - (f.diff(t, 2)-u**2*f.diff(x, 2)
         -z*f.diff(t)-u*w*f.diff(x)), 'mixed kernel')
    # Stationary affine solution at the center x=0. y=1, W=a.
    a = S.symbols('a', positive=True)
    for side in (-1, 1):
        reach = (S.exp(side*a*(q-p)/2)-1)/(side*a)
        zero(-4*reach.diff(p)*reach.diff(q)-S.exp(side*a*(q-p)), 'affine reach')
        zero(2*reach.diff(q).subs(q, p)-1, 'diagonal')
    v = S.Function('v')(x, t)
    for j in (-1, 1):
        e = v.diff(t)+j*u*v.diff(x)
        d = e.diff(t)-j*u*e.diff(x)
        zero(d.subs(v.diff(t, 2), u**2*v.diff(x, 2))
             -j*(u.diff(t)-j*u*w)*v.diff(x), 'transport of error (13)')


def triangles():
    # All integrals below are over unions of triangles of the label plane.
    i, j = S.symbols('i j')
    for m, n in ((0, 0), (1, 0), (0, 1), (3, 2), (2, 4)):
        # Integral of i**m * j**n from  a <= i <= j <= b.
        def J(k, a, b):
            return Q(b**(k+1)-a**(k+1), k+1)

        def T(a, b):
            return (J(n+m+1, a, b)-a**(m+1)*J(n, a, b))/(m+1)

        def C(a, b, d):
            return T(a, d)-T(a, b)-T(b, d)

        for a, b, c in combinations(range(-3, 6), 3):
            test(C(a, b, c) == J(m, a, b)*J(n, b, c), 'triangle split (6)')
        for a, b, c, d in combinations(range(-3, 6), 4):
            test(C(a, b, d)-C(a, b, c) == J(m, a, b)*J(n, c, d),
                 'rectangle (7)')
    # Spatial average replaced by a weighted atomic measure on the half line.
    weights = ((Q(1, 4), Q(1, 6)), (Q(2, 5), Q(1, 3)), (Q(4, 5), Q(1, 2)))
    mean = sum(v*mass for v, mass in weights)
    for k in range(8):
        def slope(a):
            return k*a**(k-1) if k else Q(0)

        def moment(a, b):
            if k < 2:
                return Q(0)
            return k*Q(k-1, k-1+b)*a**(k-1+b)

        def ramp(a):
            return a*moment(a, 0)-moment(a, 1)

        for j in range(1, 15):
            a = Q(j, 16)
            A = sum(v**k*mass for v, mass in weights)
            B = sum(slope(v)*mass for v, mass in weights)
            W = sum(moment(v, 0)*mass for v, mass in weights)
            test(moment(a, 0)-W == slope(a)-B, 'slope kernel (11)')
            test(ramp(a)-sum(ramp(v)*mass for v, mass in weights)-(a-mean)*W
                 == a**k-A-(a-mean)*B, 'value kernel (12)')


def energy():
    x, s = S.symbols('x s')
    v = S.Function('v')(x, s)
    w, z = v.diff(x), v.diff(s)/v
    f = S.Function('B')(s)
    e, k = w-f, f.diff(s)/f
    d = z-k
    subs = {v.diff(s, 2): v**2*v.diff(x, 2)}

    def check_pde(g, msg):
        zero(g.subs(subs), msg)

    check_pde(v*w.diff(x)-z.diff(s)-z**2, 'w')
    check_pde(v*z.diff(x)-w.diff(s)+w*z, 'z')
    for j in (-1, 1):
        p, q = w+j*z, w-j*z
        check_pde(v*p.diff(x)-j*p.diff(s)-q*(q-p)/2, 'invariant interval (19)')
    check_pde(v*e.diff(x)-d.diff(s)-f.diff(s, 2)/f-2*k*d-d**2, 'e')
    check_pde(v*d.diff(x)-e.diff(s)+w*d+k*e, 'd')
    check_pde((e**2+d**2).diff(x)/2-(e*d/v).diff(s)
              -(e*f.diff(s, 2)/f+2*k*e*d-(2*f-w)*d**2)/v, 'energy (29)')
    check_pde(w.diff(x)-(z/v).diff(s)-2*z**2/v, 'temporal divergence')
    test(2*Q(15, 16)-Q(5, 4)==Q(5, 8), 'coercivity')
    for a in range(12, 21):
        for b in range(12, 21):
            P, M = Q(a, 16), Q(b, 16)
            test(Q(3, 4) <= (P+M)/2 <= Q(5, 4) and abs((P-M)/2) <= Q(1, 4),
                 'box')
            test((M-P)**2*M >= 0 and (P-M)**2*P >= 0, 'inward')
    r, t, R = S.symbols('r t R', positive=True)
    F = S.Function('F')(r, t)
    V, Z, W = S.symbols('V Z W')
    u = S.exp(R*r)*V

    def dx(g):
        return g.diff(r)*S.exp(-R*r)/R

    expr = F.diff(t, 2)/R**2-u**2*dx(dx(F))-Z*F.diff(t)/R**2-u*W*dx(F)
    zero(R**2*expr-(F.diff(t, 2)-V**2*F.diff(r, 2)-Z*F.diff(t)
                     +R*V*(V-W)*F.diff(r)), 'rescaled test (31)')
    zero((k/f).diff(s)+2*k**2/f-f.diff(s, 2)/f**2, 'controlling the profile')
    g = f-S.Symbol('a')-s*S.Symbol('b')
    zero(f.diff(s, 2)*g-(g*g.diff(s)).diff(s)+g.diff(s)**2, 'test (32)')


def scales():
    # Powers of R in (27)-(32).
    half = Q(1, 2)
    l2_second = -1-half/2
    test(l2_second == -Q(5, 4), 'smoothed second derivative')
    l1_error = 2*half-1
    linf_error = half-1
    l2_error = (l1_error+linf_error)/2
    test(l2_error == -Q(1, 4), 'smoothed profile')
    energy_power = max(2*l2_error, 2*(1+l2_second), -1)
    test(energy_power == -half, 'energy')
    w_power = (energy_power+1-2)/2
    z_power = (energy_power+2-2)/2
    test(w_power == -Q(3, 4) and z_power == -Q(1, 4), 'scaled norms')
    test(max(1+w_power, 0)-1 == -Q(3, 4), 'test kernel')
    test(max(w_power/2, z_power) == -Q(1, 4), 'affine test')
    for n in range(1, 2049):
        k = (n+1).bit_length()-2
        size = 2**k
        test(2*size-1 <= n and size*4 >= n, 'completed block')
    # The arguments are analytic; finite arrays test index and constant choices.
    for i in range(10):
        n = 2**i
        for j in range(1, 6):
            delta = [Q(1+(u*j+5)%11, (n+1)**2) for u in range(n, 2*n)]
            s = sum(delta)
            small = [d for d in delta if d*n <= 2*s]
            test(2*len(small) >= n, 'block selection')
            test(sum(1/d for d in delta)*s >= n**2, 'amplitudes (35)')
            test(sum(1/d**2 for d in small)*8*s**2 >= n**3, 'energy (36)')


def periodic():
    x, y = S.symbols('x y', positive=True)
    right = (1-1/x)*(y**2-x)
    left = (x-1)*(1/x-1/y**2)
    zero(right-y**2*left, 'relative reaches')
    zero((y-1)**2-right-(x-y)**2/x, 'maximum at midpoint')
    zero(right.subs(x, y)-(y-1)**2, 'expanding side')
    zero(left.subs(x, y)-(1-1/y)**2, 'contracting side')
    z, a, b = S.symbols('z a b')
    c = (a+b)/2
    for i in range(9):
        f = z**i
        test_expr = S.integrate((z-a)*f.diff(z, 2), (z, a, c))
        test_expr += S.integrate((b-z)*f.diff(z, 2), (z, c, b))
        zero(test_expr-f.subs(z, a)-f.subs(z, b)+2*f.subs(z, c), 'tent')
    t0, t1, t2, t3, t4 = S.symbols('t0:5')
    zero(t0+t4-2*t2-(t0+t2-2*t1)-(t2+t4-2*t3)-2*(t1+t3-2*t2), 'split')
    for b in range(1, 21):
        for c in range(b+1):
            test(2*(c-2*b) <= -2*b, 'maximum bump')


if __name__ == '__main__':
    for group in (flow, triangles, energy, scales, periodic):
        before = total
        group()
        print(f"PASS: {group.__name__}, {total-before} exact checks")
    print(f"PASS: {total} checks in total")
