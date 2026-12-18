"""20261217q1, paper 25.  Run with Python 3.9+ and SymPy.

Exact finite checks only.  These do not establish bounds for solutions,
the stopping rules, integrability, or the continuation theorems.
"""
from sympy import Function, Rational as Q, diff, exp, log, simplify, sqrt, symbols


def check(left, right=0):
    residual = simplify(left - right)
    if residual != 0:
        raise AssertionError(residual)


# Incoming dyadic blocks.  W_t = P_x, P_t = u^2 W_x.
u, h, N, d, a, k, s = symbols("u h N d a k s", positive=True)
wx, px, dw, dp = symbols("wx px dw dp", real=True)
for sign in (-1, 1):
    check(u**2*wx + sign*u*px, sign*u*(px + sign*u*wx))
# At k=1/d the three geometric sums have exactly the required powers.
check((d*sqrt(a)*sqrt(k)).subs(k, 1/d), sqrt(a*d))
check((d*k**Q(1, 4)).subs(k, 1/d), d**Q(3, 4))
check((sqrt(a/k)).subs(k, 1/d), sqrt(a*d))
# d is a physical distance.  a is the ratio of shorter and original N.
lhs = (sqrt(u/N)*h*dw + h*dp/(N*sqrt(a))) / sqrt(d/(h*N))
check(lhs, h**Q(3, 2)*(sqrt(u)*dw + dp/sqrt(a*N))/sqrt(d))
print("Sec. 5-7: block identities, three dyadic powers and rescaling OK")

# Signed characteristic with X'=-sign*U. Test both signs independently.
x, t = symbols("x t", positive=True)
U = Function("U", positive=True)(x, t)
W, P = diff(U, x), diff(U, t)
pde = {diff(P, t): U**2*diff(W, x)}
for sign in (-1, 1):
    def along(expr):
        return (diff(expr, t) - sign*U*diff(expr, x)).subs(pde)

    R, S = P + sign*U*W, P - sign*U*W
    check(along(U), S)
    check(along(R), sign*W*S)
    y = t*R/U
    check(t*along(y), y*(1-y) + 3*sign*t*W*y - 2*(t*W)**2)
    check(t*along(log(U)), y - 2*sign*t*W)
    check(along(R/(2*U**Q(3, 2))),
          sign*W*S/(2*U**Q(3, 2)) - 3*R*S/(4*U**Q(5, 2)))
print("Sec. 9-12, 15: characteristic transport, ratio and coefficient OK")

v = symbols("v", positive=True)
p1, p2, w1, w2 = symbols("p1 p2 w1 w2", real=True)
for sign in (-1, 1):
    r1, r2 = p1 + sign*u*w1, p2 + sign*v*w2
    s1, s2 = p1 - sign*u*w1, p2 - sign*v*w2
    dr, ds = r1-r2, s1-s2
    dr_dt = sign*(w1*s1 - w2*s2)
    check(dr_dt, sign*((w1-w2)*s1 + w2*ds))
    check(2*sign*u*(w1-w2), dr - ds - 2*sign*w2*(u-v))
    lhs = dr_dt/sqrt(u) - dr*s1/(2*u**Q(3, 2))
    rhs = (-s1*ds/(2*u**Q(3, 2)) + sign*w2*ds/sqrt(u)
           - sign*s1*w2*(u-v)/u**Q(3, 2))
    check(lhs, rhs)
    check((r1-s1)/(2*u**Q(3, 2)), sign*w1/sqrt(u))
check((d/(s**2*sqrt(u))).subs(d, s*u), sqrt(s*u)*s**(-Q(3, 2)))
check(diff(-1/(2*s**2), s), s**-3)
print("Sec. 12-16: two-line cancellation, replacement and boundary powers OK")

theta, eps, c, j = symbols("theta eps c j", positive=True)
F = Function("F")(t)
check((theta*a)**(-Q(3, 2)), theta**(-Q(3, 2))*a**(-Q(3, 2)))
check(exp((2*log(1/theta)/eps)*(j*eps/2)), theta**(-j))
check(-diff(exp(-c*F), t), c*diff(F, t)*exp(-c*F))
check(diff(c*s**2, s)/sqrt(c*s**2), 2*sqrt(c))
print("Sec. 17-22: slab factor, exponential comparison and square substitution OK")

D, ell, tau = symbols("D ell tau", positive=True)
delta = D*exp(-tau)
earlier = tau - log(1 + ell/delta)
check(diff(D - delta, tau), delta)
check(D*exp(-earlier), delta + ell)
K = 1/(delta*(1+tau)**Q(3, 2))
check(K*delta, (1+tau)**(-Q(3, 2)))
check(delta*(1+tau)**2*K, sqrt(1+tau))
beta = symbols("beta", nonnegative=True)
alpha = (1-beta)/(2-beta)
check((2-beta)*alpha, 1-beta)
check(alpha.subs(beta, 0), Q(1, 2))
check(1-alpha.subs(beta, Q(1, 2)), Q(2, 3))
check(1-alpha, 1/(2-beta))
print("Sec. 25-30: logarithmic time, example and interpolated exponents OK")
