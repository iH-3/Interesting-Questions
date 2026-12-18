#!/usr/bin/env python3
"""20261217q1, note 48. Python 3.9+ with SymPy.

Exact checks only. The compactness of the transverse flux, the analytic
continuation of the conditional moments, and the limit arguments are proved
in the text, not certified by this script.
"""
import sympy as S

count = 0


def zero(expr, label):
    global count
    result = S.simplify(expr)
    if result != 0:
        raise AssertionError((label, result))
    count += 1


def transport():
    x, t = S.symbols('x t')
    u = S.Function('u', positive=True)(x, t)
    y = S.Function('y')(t)
    p, w = u.diff(t), u.diff(x)
    eq = {u.diff(t, 2): u**2*u.diff(x, 2)}
    for sign in (-1, 1):
        def D(v):
            return v.diff(t)-sign*u*v.diff(x)
        r = (p+sign*u*w)/S.sqrt(u)
        s = (p-sign*u*w)/S.sqrt(u)
        zero(D(r).subs(eq)+s**2/(2*S.sqrt(u)), 'monotone variable')
        zero(D(S.log(u))-s/S.sqrt(u), 'tangential variable')
        zero(D(S.log(u))/2-r/(2*S.sqrt(u))+sign*w, 'flow')
        Z = s**2
        G = -s*r**2/S.sqrt(u)+sign*w*Z
        zero((Z.diff(t)+sign*(u*Z).diff(x)).subs(eq)-G, 'opposite flux')
        zero(sign*u*Z-(-sign*u)*Z-2*sign*u*Z, 'moving boundary')
        zero(2*u*Z/(4*u**S.Rational(3, 2))-Z/(2*S.sqrt(u)), 'weight')
        zero(r*s-p**2/u+u*w**2, 'mixed term')
        zero((r-s)**2-S.Rational(2, 3)*(u**3).diff(x, 2)+2*p.diff(t).subs(eq),
             'curvature')
        k = -sign*w
        zero(D(D(u)).subs(eq)-k*D(u)-2*u*D(k), 'ray acceleration')
        zero((D(D(u))/S.sqrt(u)-2*D(k*S.sqrt(u))).subs(eq), 'return integral')
    div = ((u-y)*p).diff(t)-((u-y)*u**2*w).diff(x)
    zero(div.subs(eq)-p**2+y.diff(t)*p+u**2*w**2+2*(u-y)*u*w**2, 'mixed flux')


def tilted_law():
    v, h, x, c = S.symbols('v h x c')
    Y = S.Function('Y', positive=True)(v)
    B = S.Function('B')(v)
    m0 = S.symbols('m0')
    m = Y.diff(v)/Y
    zero((Y**2).diff(v)/(2*Y)-Y.diff(v), 'clock chain rule')
    zero(m.diff(v)+m**2-Y.diff(v, 2)/Y, 'clock curvature')
    # K(-v) = v*m0 - log(Y/Y0) - integral B
    K = v*m0-S.log(Y)-S.Integral(B, v)
    zero(m0-K.diff(v)-B-m, 'tilt mean')
    # Raw convolution for a two-point measure. No probabilistic sampling.
    a, b, z = S.symbols('a b z')
    mass = z*S.exp(h*a)+(1-z)*S.exp(h*b)
    mean = S.diff(S.log(mass), h)
    zero(mean.diff(h)-z*(1-z)*(a-b)**2*S.exp(h*(a+b))/mass**2,
         'tilt variance')
    # Each pair of independent Gaussian marginals has additive variance.
    for j in range(7):
        plus, minus = c*j/3, c*(6-j)/3
        zero((plus+minus)*h**2/2-c*h**2, 'sum of log MGFs')
    # Equal spatially varying laws and vanishing lower jets imply the
    # first nonzero coefficient is doubled by the shifted sum.
    poly = 1+2*x-x**2
    shift = h+h**2-3*h**3
    for j in range(10):
        W = h**j*(poly.subs(x, x+shift)+poly.subs(x, x-shift))
        zero(W.expand().coeff(h, j)-2*poly, 'matching marginals')


def power_kernels():
    p, v, z, k, h = S.symbols('p v z k h')
    for j in range(2, 15):
        d2 = j*(j-1)*v**(j-2)
        # Test the two integral identities on g(v)=v**j.
        for kernel1, bounds1, kernel2, bounds2 in [
            ((p-1)*v, (v, 0, 1), p-v, (v, 1, p)),
            (v-p, (v, p, 0), -p*(1-v), (v, 0, 1))
        ]:
            zero(S.integrate(kernel1*d2, bounds1)+S.integrate(kernel2*d2, bounds2)
                 -(p**j-p), 'convexity difference')
    zero(S.integrate(1-v, (v, 0, 1))-S.Rational(1, 2), 'variance kernel')
    zero(k*(p*z)**2/2-p*k*z**2/2-k*(p**2-p)*z**2/2, 'Gaussian flow')
    for sign in (-1, 1):
        p0 = sign*h
        zero(k*(p0**2-p0)*z**2/2+p0*k*z**2/2-k*z**2*h**2/2,
             'centered critical exponent')
    lam, q = S.symbols('lam q')
    zero(h*q-h**2/(4*lam)-lam*q**2+(h-2*lam*q)**2/(4*lam),
         'square completion')


def scaling():
    t, b, r, d, x, v = S.symbols('t b r d x v', positive=True)
    for sign in (-1, 1):
        U = S.Function('U')
        W = sign*U(b*r*x, -r*t)/b
        zero(W.diff(t, 2)-sign*r**2*U(b*r*x, v).diff(v, 2).subs(v, -r*t)/b,
             'time rescaling')
        f = S.Function('f')
        g = S.Function('g')
        # Test on a product to keep the chain factors visible.
        W = sign*f(b*r*x)*g(-r*t)/b
        f0, g0 = f(b*r*x), g(-r*t)
        regular = f0*S.diff(g(v), v, 2).subs(v, -r*t)
        regular -= (f0*g0)**2*S.diff(f(v), v, 2).subs(v, b*r*x)*g0
        zero(W.diff(t, 2)-W**2*W.diff(x, 2)-sign*r**2*regular/b, 'scaled PDE')
        zero(W.diff(x)-sign*r*S.diff(f(v), v).subs(v, b*r*x)*g0, 'scaled slope')
    P = v*t*(1-t/d)
    zero(P.diff(t, 2)+2*v/d, 'curvature of one lobe')
    zero(P.subs(t, d/2)-v*d/4, 'height')
    zero(S.integrate(P, (t, 0, d/2))-v*d**2/12, 'half area')
    P = S.Rational(3, 2)*(1-t)*(t-S.Rational(1, 3))
    middle = S.Rational(2, 3)
    zero(P.subs(t, middle)-S.Rational(1, 6), 'normalized height')
    zero(P.diff(t, 2)+3, 'normalized curvature')
    for a, e in [(S.Rational(1, 3), middle), (middle, 1)]:
        area = S.integrate(P, (t, a, e))
        zero(area-S.Rational(1, 27), 'normalized half area')
        zero(3*(1-area/S.Rational(2, 27))/2-S.Rational(3, 4), 'bound')
    H, c, theta, z = S.symbols('H c theta z', positive=True)
    width = S.sqrt(2*H/c)
    angle = theta-S.sqrt(2*c)*z
    T = width*S.sin(angle)
    Y = H-c*T**2/2
    delta = H*width*(S.sin(angle)-S.sin(angle)**3/3
                     -S.sin(theta)+S.sin(theta)**3/3)
    zero(S.trigsimp(delta.diff(z)-Y*T.diff(z)), 'moving labels')
    zero(delta.diff(z).subs(z, 0)+2*H**S.Rational(3, 2)*S.cos(theta)**3,
         'inverse coordinate')
    zero(T.diff(z)+2*S.sqrt(H)*S.cos(angle), 'clock')
    zero(delta.subs(z, 0), 'origin')


if __name__ == '__main__':
    for group in (transport, tilted_law, power_kernels, scaling):
        start = count
        group()
        print(f'{group.__name__}: {count-start} exact checks')
    print(f'PASS: {count} exact checks. Analytic and limit arguments are in note 48.')
