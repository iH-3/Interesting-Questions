"""20261217q1, paper 26. Finite identities only, Python 3.9+ and SymPy.

The estimates for solutions, localization of arcs and limiting arguments
are proved analytically.  The growth target in Sec. 12 is not assumed.
"""
from sympy import (Function, Rational as Q, diff, expand, integrate,
                   simplify, sqrt, symbols)


def check(left, right=0):
    res = simplify(left - right)
    if res != 0:
        raise AssertionError(res)


k, alpha = symbols("k alpha", positive=True)
check((1-alpha)*(1-1/k) + alpha*(1-2/k), 1-(1+alpha)/k)
check((1-(1+alpha)/k)/((1+alpha)/k), (k-1-alpha)/(1+alpha))
x, t, h, s, r = symbols("x t h s r", positive=True)
v = Function("v", positive=True)(x)
check(4*diff(sqrt(v), x)**2, diff(v, x)**2/v)
check(4*h*sqrt(16*h**2), 16*h**2)
check(4+integrate(r**(-Q(3, 4)), (r, 0, 16)), 12)
check(1+integrate(r**(-Q(5, 4)), (r, s/h**2, 16)),
      4*sqrt(h)*s**(-Q(1, 4))-1)
print("Sec. 2-7: interpolation, trace measure, width and integral weights OK")

U = Function("U")(x, t)
P, W = diff(U, t), diff(U, x)
Z, X = diff(P, x), diff(W, x)
rules = {diff(P, t): U**2*X, diff(Z, t): diff(U**2*X, x)}
for sig in (-1, 1):
    def along(expr):
        return (diff(expr, t)-sig*U*diff(expr, x)).xreplace(rules)

    R, H = P+sig*U*W, Z+sig*U*X
    check(along(R), sig*W*(P-sig*U*W))
    check(along(H), sig*R*X)
print("Sec. 9: both characteristic transport equations in both families OK")

u, p, w, z, xx = symbols("u p w z X", real=True)
lam = symbols("lam", positive=True)
energy, flux, source, zero_weight = 0, 0, 0, 0
for sig in (-1, 1):
    R, Rm = p+sig*u*w, p-sig*u*w
    H = z+sig*u*xx
    b = R**2+lam**2*u**2
    a = 1/sqrt(b)
    da = -a**3*Rm*(sig*w*R+lam**2*u)
    weighted_derivative = -p*a**3*(2*sig*w*R+lam**2*u)
    check(da-sig*w*a, weighted_derivative)
    energy += a*H**2/2
    flux += sig*u*a*H**2/2
    source += sig*xx*a*R*H + weighted_derivative*H**2/2
    # On the common-sign region, factor out sign(p).
    zero_weight += sig*xx*H - sig*p*w*H**2/R**2
    check((da-sig*w*a)*H**2/2+a*H*sig*R*xx,
          weighted_derivative*H**2/2+sig*xx*a*R*H)

p0, u0 = symbols("p0 u0", positive=True)
for sign in (-1, 1):
    check(energy.subs({u: 0, p: sign*p0}), z**2/p0)
    check(energy.subs({p: 0, z: 0, u: sign*u0}),
          u0*xx**2/sqrt(w**2+lam**2))
check(flux.subs(u, 0))
check(source.subs({w: 0, z: 0}),
      u*p*xx**2*(2*p**2+lam**2*u**2)/(p**2+lam**2*u**2)**Q(3, 2))
print("Sec. 9-10: weights, local balance, zero and initial traces OK")

check(source.subs(u, -u), -source)
check(zero_weight, 2*u*xx**2-p*w*((z+u*xx)**2/(p+u*w)**2
                                  -(z-u*xx)**2/(p-u*w)**2))
print("Sec. 11: full source oddness with frozen derivatives and local formula OK")
