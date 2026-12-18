#!/usr/bin/env python3
"""Finite identities in 20261217q1 manuscript 32. Python 3.9+ with SymPy.
This checks algebra and scaling, not the analytic compactness, small-error
estimates, infinite sequences of windows or smooth continuation.
"""
import sympy as s

R = s.Rational
count = 0


def check(expr, label):
    global count
    if s.simplify(expr) != 0:
        raise AssertionError((label, expr))
    count += 1


# Projection on the two spatial moments. A polynomial kernel with
# vanishing endpoint values suffices for these finite moment identities.
x, t = s.symbols("x t", real=True)
chi = 15*(1-x**2)**2/16
for i, omega in enumerate((chi, 7*x*chi)):
    for j in (0, 1):
        check(s.integrate(omega*x**j, (x, -1, 1))-int(i == j), "moment")
    for endpoint in (-1, 1):
        check(omega.subs(x, endpoint), "boundary value")
u = s.Function("u")(x)
q = s.symbols("q", real=True)
ux = s.diff(u, x)
w = ux-q
flux = chi*u**2*w
linear = (s.diff(chi, x)*u**2+2*chi*u*q)*w
check(s.diff(flux, x)-linear-2*chi*u*w**2-chi*u**2*s.diff(ux, x),
      "moment integration by parts")
f, g, cutoff = [s.Function(name)(t) for name in ("f", "g", "cutoff")]
df, dg, dc = (s.diff(v, t) for v in (f, g, cutoff))
boundary = cutoff**2*(f-g)*(df+dg)
bulk = cutoff**2*(f-g)*s.diff(df+dg, t)
cross = 2*cutoff*dc*(f-g)*(df+dg)
check(s.diff(boundary, t)-bulk-cross-cutoff**2*(df**2-dg**2),
      "adjacent derivative energies with cutoff term (9)")
check(s.diff(cutoff**4*f*df**3, t)-cutoff**4*df**4
      -4*cutoff**3*dc*f*df**3-3*cutoff**4*f*df**2*s.diff(df, t),
      "fourth power integration")
for fun in (1+t, t**2, t**3):
    extension = 3*fun.subs(t, -t)-2*fun.subs(t, -2*t)
    for order in (0, 1):
        check(s.diff(extension-fun, t, order).subs(t, 0), "reflection matching")
print("OK  spatial projection, derivative pairing, cutoff and reflection")

# Parameter derivatives of the moving center and width.
a, b = s.symbols("a b", real=True)
eps, B = s.symbols("eps B", positive=True)
S = eps**2+b**2
z = -a*b/S
width = eps**2/S**R(3, 2)
check(a+b*z-a*eps**2/S, "offset from zero")
check(s.diff(z, a)+b/S, "z_a")
check(s.diff(z, b)-a*(b**2-eps**2)/S**2, "z_b")
check(s.diff(z, a, b)-(b**2-eps**2)/S**2, "z_ab")
check(s.diff(z, a, 2), "z_aa")
check(s.diff(z, b, 2)-2*a*b*(3*eps**2-b**2)/S**3, "z_bb")
check(s.diff(width, b)+3*b*eps**2/S**R(5, 2), "width derivative")
check(s.diff(width, b, 2)-3*eps**2*(4*b**2-eps**2)/S**R(7, 2),
      "width second derivative")
scale = eps**2/B**3
check(1/s.sqrt(B*scale)-B/eps, "L2 mass")
check(1/s.sqrt(B*scale**3)-B**4/eps**3, "L2 derivative")
check(1/(B*scale)-B**2/eps**2, "L1 derivative")
check(B/eps/scale*eps**4/B**4-eps, "small coefficient in J")
check(B/eps/scale/B**3 - B/eps**3, "quadratic error in J")
check(B/eps * eps**2/B-eps, "linear term with mean")
print("OK  regularized center, width and powers in the acceleration estimate")

# Material differentiation with independent time jets. K(xi) is arbitrary.
Z, W, V0, V1, A0, A1 = s.symbols("Z W V0 V1 A0 A1", real=True)
xi = (x-Z)/W
phi = s.Function("K")(xi)/W
V = V0+V1*xi
A = A0+A1*xi


def dt(expr):
    return (s.diff(expr, Z)*V0+s.diff(expr, W)*V1
            +s.diff(expr, V0)*A0+s.diff(expr, V1)*A1)


check(dt(xi)+V*s.diff(xi, x), "fixed material coordinate")
check(dt(V)+V*s.diff(V, x)-A, "material acceleration")
check(dt(phi)+s.diff(phi*V, x), "first kernel transport")
check(dt(dt(phi))-s.diff(phi*V**2, x, 2)+s.diff(phi*A, x),
      "second kernel transport")
d0, d1, d2, J, beta, center, base = [
    s.Function(name)(t) for name in ("d0", "d1", "d2", "J", "beta", "z", "base")]
first = s.diff(center, t)*s.diff(beta, t)+s.diff(d1, t)-d2
second = s.diff(center, t, 2)*beta+d2
identity = s.diff(base+center*beta+d0, t, 2) - (J+2*first+second)
check(identity-(s.diff(base+d0, t, 2)-J+center*s.diff(beta, t, 2)
                -2*s.diff(d1, t)+d2), "moving mean cancellation (20)")
primitive = x/(2*(1+x**2)) + s.atan(x)/2
check(s.diff(primitive, x)-1/(1+x**2)**2, "affine slope passage")
check(s.limit(primitive, x, s.oo)-s.limit(primitive, x, -s.oo)-s.pi/2,
      "slope integral constant")
print("OK  kernel transport, moving mean and affine slope integral")

# Small parameters, norm powers and block sums.
h, r, M, X, delta, Zm, Qm, k = s.symbols("h r M X delta Zm Qm k", positive=True)
lam = h*M/r
check(lam**2*r**2/M**3-h**2/M, "wave scaling")
check(r/M-h/lam, "mean and standard deviation scaling")
check(lam**2*(r/M)**2/h-h, "quadratic time scaling")
check(R(1, 2)*(-R(5, 2))+4-R(11, 4), "short-interval error")
check(R(11, 8)-1-R(3, 8), "comparison at the largest radius")
check((X**R(1, 3)/delta)**R(3, 2)*delta**R(3, 2)-s.sqrt(X),
      "time parameter")
mixed = X**R(1, 4)*(Zm*Qm)**R(3, 8)
check(mixed**R(4, 3)-X**R(1, 3)*s.sqrt(Zm*Qm), "mixed threshold")
check(8*R(4, 3)-2-R(26, 3), "residual exponent")
check(R(1, 4)+2*R(3, 8)-1, "overlap weights")
for invp, exp in [(1, R(13, 8)), (R(1, 2), R(21, 16)),
                   (R(1, 3), R(29, 24)), (0, 1)]:
    loss = (1-invp)*R(1, 4)+(2-invp)*R(3, 8)
    check(2-loss-exp, "new power in the series")
    check(exp-1-5*invp*R(1, 8), "mixed norm exponent")
check(2-R(13, 8)-R(3, 8), "dyadic lower bound")
check(2*(2-R(13, 8))-R(3, 4), "angle bound")
check(R(5, 3)+R(3, 8)-2-R(1, 24), "waiting time exponent")
check(2*(2-R(5, 3))*24-16, "terminal slope power")
check(R(8, 24)-R(1, 3), "weighted integral")
print("OK  normalization, mixed-norm exponents and terminal estimates")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
