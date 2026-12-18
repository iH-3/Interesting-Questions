#!/usr/bin/env python3
"""20261217q1, manuscript 46, Python 3.9+ and SymPy.
Exact identities, constants and finite examples only. Analytic arguments
including regularity, compactness and the extension criterion are in the text.
"""
from fractions import Fraction as Q
import sympy as s

checks = 0


def test(claim, name):
    global checks
    if not claim:
        raise AssertionError(name)
    checks += 1


def zero(expr, name):
    test(s.simplify(expr) == 0, name)


def one_form():
    x, t, v = s.symbols('x t v')
    u = s.Function('u')(x, t)
    g = s.Function('g')(u)
    w, p = u.diff(x), u.diff(t)
    z = p/u
    pde = {u.diff(t, 2): u**2*u.diff(x, 2)}
    curl = (g*u*w).diff(x)-(g*z).diff(t)
    zero(curl.subs(pde)-g*(w**2+z**2)-u*g.diff(u)*(w**2-z**2), '(4)')
    zero((g*p).diff(x)-(g*w).diff(t), 'exact branch')
    zero((u*w+v*z)**2-(p+v*w)**2-(w**2-z**2)*(u**2-v**2), '(5)')
    a, U = s.symbols('a U', positive=True)
    F, dF, W, Z = s.symbols('F dF W Z')
    G = F/U
    dG = G.diff(U)+G.diff(F)*dF/U
    zero(U*(G*(W+Z)+U*dG*(W-Z))-2*F*Z-dF*(W-Z), '(7)')
    zero(s.integrate(2*s.log(U/a)/U, (U, a, a*s.exp(1)))-1, 'log height')
    L = s.symbols('L', positive=True)
    zero(2*s.integrate(v, (v, 0, L))-L**2, 'clipped logarithm')
    zero((s.log(a)+s.log(U/a))-s.log(U), 'zero removal')
    zero(2*(Z**2+W**2)-(Z+W)**2-(Z-W)**2, '(3)')
    # Exact endpoint, equality and interior cases of the two affine branches.
    for P in range(-3, 4):
        for B in range(-3, 4):
            phi = Q(abs(P+B)+abs(P-B), 2)
            psi_u = Q(abs(P+B)-abs(P-B), 2)
            test(phi == max(abs(P), abs(B)), 'Phi')
            for k in (Q(-1), Q(-3, 8), Q(0), Q(2, 3), Q(1)):
                gap = phi+psi_u*k-abs(P+B*k)
                test(gap >= 0 and ((gap == 0) == (abs(k) == 1 or abs(P) >= abs(B))),
                     'speed test')


def labels():
    x, t, m, n, h, H = s.symbols('x t m n h H', positive=True)
    u = s.Function('u')(x, t)
    z, w = u.diff(t)/u, u.diff(x)
    A, B = -u*m, u*n
    tab, xab = s.symbols('tab xab')
    sol = s.solve((xab+(u.diff(t)*n+w*B)*m+u*tab,
                   xab-(u.diff(t)*m+w*A)*n-u*tab), (tab, xab), dict=True)[0]
    zero(sol[tab]+z*m*n, 'tab')
    zero(sol[xab]+u*w*m*n, 'Xab')
    zero(B*m-A*n-2*u*m*n, 'area')
    zero(sol[xab]**2/(-A*B)-w**2*m*n, '(17)')

    def mixed(f):
        val = m*n*f.diff(t, 2)+A*B*f.diff(x, 2)+(A*n+B*m)*f.diff(x, t)
        val += sol[tab]*f.diff(t)+sol[xab]*f.diff(x)
        return val.subs(u.diff(t, 2), u**2*u.diff(x, 2))

    r = s.log(u/H)
    F = (h+r)**2/h**2  # smooth part above the cutoff
    D = 2*m*n*(w**2-(1-2*(h+r))*z**2)/h**2
    zero(mixed(u**2)+4*u**2*w**2*m*n, 'square')
    zero(mixed(r)+2*z**2*m*n, 'logarithm')
    zero(mixed(F)+D, '(14)')
    zero(mixed(x**2)-2*x*sol[xab]+2*u**2*m*n, 'quadratic moment')
    nu = s.symbols('nu')
    zero(mixed(x*(F-nu))+x*D-(F-nu+4*(h+r)/h**2)*sol[xab], '(19)')
    zero((n*r.diff(t)+B*r.diff(x))/2+sol[tab]/m+(z-w)*n/2, '(29) a')
    zero((m*r.diff(t)+A*r.diff(x))/2+sol[tab]/n+(z+w)*m/2, '(29) b')


def constants():
    e = Q(1, 10000)
    # At d=h=lambda/8 the margin is lambda*(1-lambda)/4.
    l = s.symbols('l')
    zero((1-l/4)*(1+l)-1-l/2-l*(1-l)/4, 'fast branch')
    test((1-2*e)/2 >= Q(49, 100), 'large side')
    test(Q(1, 4)-2*e > 0, 'positive strip')
    test(Q(1, 4)+3*e <= Q(26, 100), 'left end')
    test(Q(49, 100)-2*e >= Q(48, 100), 'right end')
    test(Q(3, 2)*e/64 < Q(1, 2), 'i<1')
    test(3*e < Q(2, 100)**2, 'length')
    test(75*e < (Q(9, 100)-2*e)**2, 'moment upper')
    test(Q(22, 100)*Q(98, 100) > Q(9, 100), 'moment lower')
    # Exact tests of all three speed ranges, including their boundaries.
    for l in (Q(1), Q(2, 3), Q(1, 32), Q(1, 10000)):
        for h in (l/8, l/15):
            for d in (Q(0), h/3, h):
                for q in (Q(0), Q(1, 2), Q(1), 1+l/2, 1+l, 1+2*l, Q(4)):
                    expr = 1-(1-2*d)*q
                    upper = 1 if q < 1 else (2*h if q <= 1+l else -l/2)
                    test(expr <= upper, 'three speeds')


def peak():
    a, b, k, R, y = s.symbols('a b k R y', positive=True)
    th = s.symbols('theta', real=True)
    zero(s.integrate(R**3, (R, 0, s.sqrt(2)))-1, 'radial')
    for sign in (-1, 1):
        poly = (a*s.cos(th)+sign*b*s.sin(th))**2
        zero(s.integrate(poly, (th, 0, s.pi/2))/(a*b)
             -s.pi*(a*a+b*b)/(4*a*b)-sign, '(21)')
    total = 4*s.integrate(s.cos(th)**2, (th, 0, s.atan(k)))
    zero(total-2*s.atan(k)-2*k/(1+k**2), '(22)')
    zero(total.subs(k, 1)-1-s.pi/2, 'equal axes')
    m = s.symbols('m', real=True)
    Qx = s.exp(-m**2/2)
    dx = Qx
    zero(Qx.diff(m)/dx+m, 'Q prime')
    zero((Qx.diff(m)/dx).diff(m)/dx+1/Qx, 'Q curvature')
    zero(Qx*(-y**3)-(Qx*y)**2*(-1/Qx)*y, 'separation')
    # Differentiate the primitive on the open interval and take its two
    # continuous endpoint values. Avoid conditional special-function output.
    primitive = s.asin(y**2)/s.sqrt(2)
    zero(primitive.diff(y)-s.sqrt(2)*y/s.sqrt(1-y**4), 'optical primitive')
    zero(primitive.subs(y, 1)-primitive.subs(y, 0)-s.pi/(2*s.sqrt(2)), 'optical length')


def layers():
    rho, r, k, N, v = s.symbols('rho r k N v', positive=True)
    zero(1+2*s.integrate(r**(-3), (r, rho, 1))-rho**(-2), '(26)')
    zero(2*s.integrate(k*N*r**2/2/r**3, (r, rho, 1))+k*N*s.log(rho), 'block')
    zero(-s.log((v/N)**s.Rational(1, 3))-s.log(N/v)/3, '(27)')
    zero(v*(v/8)**2-v**3/64, '(25)')
    # Discrete measures with atoms at cutoff, in the interior and at 1.
    for rho in (Q(1, 64), Q(1, 2), Q(3, 4), Q(1)):
        pts = [(Q(0), 2), (rho, 1), (Q(1, 4), 3), (Q(5, 6), 4), (Q(1), 7)]
        direct = sum(m/max(d, rho)**2 for d, m in pts)
        levels = sorted({rho, Q(1)} | {d for d, m in pts if d >= rho})
        res = sum(m for d, m in pts)
        for a, b in zip(levels, levels[1:]):
            res += (1/a**2-1/b**2)*sum(m for d, m in pts if d <= a)
        test(direct == res, 'discrete layer sum')


def absolute_gap():
    t, L, R, T, B, H = s.symbols('t L R T B H', real=True)
    zero((L-B)+(T-R)+(R-B)+(T-L)-2*(T-B), 'four edge times')
    zero(2*s.integrate(2*H*t, (t, 0, T/2))-H*T**2/2, 'area')
    a, b = s.symbols('a b', positive=True)
    zero(2*a**2+2*b**2-(a+b)**2-(a-b)**2, 'square gap')
    zero(5+5*a/(1-a)-5/(1-a), 'negative power')
    test(Q(4, 10)+Q(1, 100) <= Q(1, 2), '(31)')
    test(Q(1, 2)-2*Q(1, 8) == Q(1, 4), '(32)')
    # Piecewise linear decreasing traces. Clip the range, allowing arbitrary
    # subcollections of segments, including segments touching the endpoints.
    for points in ((5, 2, 1, -2, -5), (4, 4, 0, -1, -4), (3, 0, 0, -4)):
        for lo, hi in ((-2, 2), (-3, 0), (0, 4), (-1, 5)):
            drops = [max(0, min(u, hi)-max(v, lo)) for u, v in zip(points, points[1:])]
            for mask in range(1 << len(drops)):
                test(sum(d for i, d in enumerate(drops) if mask & (1 << i)) <= hi-lo,
                     'monotone range bound')


if __name__ == '__main__':
    for group in (one_form, labels, constants, peak, layers, absolute_gap):
        before = checks
        group()
        print(f'PASS: {group.__name__}, {checks-before} exact checks')
    print(f'PASS: {checks} checks in total')
