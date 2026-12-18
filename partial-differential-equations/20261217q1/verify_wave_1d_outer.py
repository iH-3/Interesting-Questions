#!/usr/bin/env python3
"""Exact identities and exponent checks for 20261217q1 manuscript 33.
Run with Python 3.9+ and SymPy. Estimates, continuation and the infinite
sums are proved in the text; these finite computations do not prove them.
"""
import sympy as s

R = s.Rational
count = 0


def check(expr, label):
    global count
    if s.simplify(expr) != 0:
        raise AssertionError((label, expr))
    count += 1


x, t = s.symbols("x t", real=True)
a, b, q, A, B0, B1 = s.symbols("a b q A B0 B1", real=True)
# Nonnegative remainder in (2) and the two spatial projections in (5).
check(2*((x-a)**2+(x-b)**2)-(a-b)**2-(2*x-a-b)**2, "overlap")
phi = 15*(1-x*x)**2/16
for i, omega in enumerate((phi, 7*x*phi)):
    check(s.integrate(omega*(a+b*x), (x, -1, 1))-(a, b)[i], "projection")
    u = s.Function("u")(x)
    w = s.diff(u, x)-q
    g = (s.diff(omega, x)*u**2+2*omega*u*q)*w
    check(s.diff(omega*u**2*w, x)-g-2*omega*u*w**2
          -omega*u**2*s.diff(u, x, 2), "split acceleration")
    for end in (-1, 1):
        check(omega.subs(x, end), "no edge contribution")
# A=u(y), B0=u(0), B1=c_j. Split the residual before squaring.
check((A-a-b*x)-((A-B0-B1*x)+(B0-a)+(B1-b)*x), "residual splitting")
check((A-b)**2-2*(A-q)**2-2*(q-b)**2+(A-2*q+b)**2, "square remainder")
eps, d, B, L, ell, v, P = s.symbols("eps d B L ell v P", positive=True)
check((eps**-2)**-2/eps-eps**3, "rho bound from (4)")
check((eps**-2)**(-R(3, 2))/eps-eps**2, "short rectangle")
check(s.sqrt(eps**3*L*eps)-eps**2*s.sqrt(L), "slope comparison (10)")
check((L*eps**2*s.sqrt(L))/eps-eps*L**R(3, 2), "residual logarithm")
print("OK  overlaps, outer moments, short rectangles and slope differences")

# Moving center and width in sections 7-10.
z = -a*b/(d**2+b**2)
width = d**2/(d**2+b**2)**R(3, 2)
S = d**2+b**2
check(a+b*z-a*d**2/S, "residual of affine function")
check(s.diff(z, a)+b/S, "intercept derivative")
check(s.diff(z, a, 2), "no squared intercept speed")
check(s.diff(z, b)-a*(b**2-d**2)/S**2, "slope derivative")
check(s.diff(z, a, b)-(b**2-d**2)/S**2, "mixed derivative")
check(s.diff(z, b, 2)-2*a*b*(3*d**2-b**2)/S**3, "second derivative")
check(s.diff(width, b)+3*d**2*b/S**R(5, 2), "width velocity")
check(s.diff(width, b, 2)-3*d**2*(4*b**2-d**2)/S**R(7, 2), "width acceleration")
W = d**2/B**3
check(1/s.sqrt(B*W)-B/d, "mass coefficient")
check(1/s.sqrt(B*W**3)-B**4/d**3, "derivative coefficient")
check(B**4/d**3*d**4/B**4-d, "J linear term")
check(B**4/d**3*eps/B**2-eps*B**2/d**3, "J quadratic term")
check(B/d*d**2/B-d, "J term with the mean")
choice = eps/s.sqrt(ell)
check(choice*s.sqrt(ell)/eps-1, "window parameter (14)")
check(eps**3/choice**3-ell**R(3, 2), "gain in (18)")
check(1/(W*B**2)-B/d**2, "integrable acceleration term")
a0, c, D0, D1, D2, J, Z = [
    s.Function(name)(t) for name in ("a0", "c", "D0", "D1", "D2", "J", "Z")]
mixed = s.diff(Z, t)*s.diff(c, t)+s.diff(D1, t)-D2
second = s.diff(Z, t, 2)*c+D2
check(s.diff(a0+c*Z+D0, t, 2)-J-2*mixed-second
      -(s.diff(a0+D0, t, 2)-J+Z*s.diff(c, t, 2)-2*s.diff(D1, t)+D2),
      "moving moment identity (19)")
print("OK  kernel derivatives, residual powers, variable window and moving mean")

# Transition of an affine slope through zero; here v>eps.
alpha = (eps**2*v)**R(1, 3)
check(alpha**R(3, 2)/s.sqrt(v)-eps, "inner passage (20)")
check(v/alpha**3-eps**-2, "squared cutoff cost")
check(s.integrate(2*v/x**4, (x, alpha, s.oo))-2/(3*eps**2), "outer passage")
r = (eps/P)**2
check(eps/s.sqrt(r)-P, "local slope mean (21)")
check(P**2*s.sqrt(r)/eps-P, "local slope oscillation (21)")
check((v*r/P).subs(P, alpha)-1, "edge of transition")
eta = s.Function("eta")(t)
F = s.diff(c, t)-v
E = eta*Z*F
rem = (1-eta)*Z*s.diff(c, t, 2)-s.diff(eta, t)*Z*F-eta*s.diff(Z, t)*F
check(s.diff(E, t)+rem-Z*s.diff(c, t, 2), "slope splitting (22)")
r = eps**R(3, 2)
check(R(3, 4)+R(1, 2)-1-R(1, 4), "convolution exponents")
check(r**R(3, 4)/eps-eps**R(1, 8), "one-sided derivative")
check(eps*r**(-R(1, 4))-eps**R(5, 8), "one-sided first error")
check(eps**2*r**(-R(5, 4))-eps**R(1, 8), "one-sided second error")
check(ell*ell**R(1, 4)/ell**R(3, 4)-s.sqrt(ell), "linear continuity term")
check(ell**R(5, 2)/ell**R(3, 2)-ell, "quadratic continuity term")
print("OK  zero passage, derivative splitting, averaging and continuity exponents")

# Return to physical scales and the dyadic series.
X, Y, Q, delta, M, h, r = s.symbols("X Y Q delta M h r", positive=True)
e0 = s.sqrt(X)/delta
lam = e0**-2+s.sqrt(Q)/delta
check(e0*lam*s.sqrt(Y)-delta*s.sqrt(Y/X)-s.sqrt(X*Y*Q)/delta**2,
      "window parameters (29)")
check((delta**6)**R(3, 2)/delta**2-delta**7, "small power (29)")
check(s.sqrt(delta**6)/delta-delta**2, "upper bound on epsilon")
check((h*M/r)**2*r**2/M**3-h**2/M, "PDE normalization")
check((h*M/r)**2*(r/M)**2/h-h, "variance scaling")
check(s.summation(2**(-x), (x, 1, s.oo))-1, "outer geometric tail")
check((1+4+5)*R(1, 20)-R(1, 2), "affine extrapolation")
check(3*R(1, 3)-1, "overlap weights")
ip = s.symbols("ip", real=True)
loss = ((1-ip)+(2-ip))/3
check(2-loss-1-2*ip/3, "symbolic mixed exponent")
for invp, power in [(1, R(5, 3)), (R(1, 2), R(4, 3)), (0, 1)]:
    check(2-loss.subs(ip, invp)-power, "mixed series")
sigma = s.symbols("sigma", positive=True)
nu = 1/(3*sigma)-1
check(2-R(5, 3)-R(1, 3), "critical power")
check(2*(2-R(5, 3)-sigma)-2*sigma*nu, "graph growth")
check(R(7, 4)-R(5, 3)-R(1, 12), "example gap")
check(nu.subs(sigma, R(1, 12))-3, "graph weight")
print("OK  physical scaling, mixed series and terminal graph estimates")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
