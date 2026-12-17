"""20261217q1, paper 22. Exact checks for identities and scaling exponents.

Python 3.9+ and SymPy. These checks do not prove analytic estimates, the
existence of zeros, or the uniformity of the constants used in the paper.
"""
from sympy import (Function, Rational as Q, diff, expand, factor, integrate,
                   log, simplify, sqrt, symbols)


def eq(lhs, rhs):
    error = simplify(expand(lhs - rhs))
    if error != 0:
        raise AssertionError(factor(error))


# Sections 2-4. Scale invariance, half-Hölder coefficient and reciprocal.
A, V, s, z = symbols("A V s z", positive=True)
ell = A**2/V
eq(A/(A/V)**2, A**3/ell**2)
eq(sqrt(ell)/V, A/V**Q(3, 2))
eq((V**Q(3, 2)/A)**2, V**3/A**2)
u = Function("u")(s)
eq(diff(diff(u, s)/u**2, s)+2*diff(u, s)**2/u**3, diff(u, s, 2)/u**2)
print("Sections 2-4. Intrinsic rescaling, seminorm and reciprocal identity verified.")

# Sections 5-6. Ratios of inverse averages and determinant over the two halves.
F0, F1 = (Function(name)(s) for name in ("F0", "F1"))
eq(diff(1/F0, s)/(1/F0), -diff(F0, s)/F0)
eq(diff(F1/F0, s)/(F1/F0), diff(F1, s)/F1 - diff(F0, s)/F0)
b, d, t = symbols("b d t", positive=True)
eq(integrate(t-s, (t, b/2, b), (s, 0, b/2)), b**3/8)
eq(d**4/d**3, d)
print("Sections 5-6. Average ratios, determinant integral and fourth-root bound verified.")

# Sections 7-12. Adjacent points, geometric means and summation.
a, h, R, H, eps, theta = symbols("a h R H eps theta", positive=True)
eq((sqrt(H*d)/2-2*eps/sqrt(H))**2, H*d/4 - 2*eps*sqrt(d)+4*eps**2/H)
far = R*sqrt(a*h)
eq(a**(-4)*sqrt(a**2), a**(-3))
eq((a/far)**3, R**(-3)*(a/h)**Q(3, 2))
eq((a/far)**3 * a / far, (a/h)**2/R**4)
eq(a**3 * far / a**3, R*sqrt(a*h))
eq(((a/far)**3).subs(a, h*theta), theta**Q(3, 2)/R**3)
eq(far.subs(a, h*theta), R*h*sqrt(theta))
for exponent in [Q(1, 2), Q(3, 2), Q(1, 4)]:
    ratio = Q(1, 2)**exponent
    assert 0 < ratio < 1
    eq((1-ratio)/(2**exponent-1), ratio)
eq(R**(-3)*R, R**(-2))
print("Sections 7-12. Grid, far-time averaging, both dyadic sums and absorption verified.")

# Sections 13-16. Spatial clearance and future interval margins.
eq(1/(1-Q(1, 4)), Q(4, 3))
assert 1+2*4 == 9 and 2+9**2 < 256 and 256+1 < 512
assert Q(1, 16)-2*Q(1, 256) >= Q(1, 32)
assert Q(1, 256) < Q(1, 8)
eq((A+t/4)-(A+2*t)/8, 7*A/8)
print("Sections 13-16. Spatial margins, positive layers and time extension verified.")

# Sections 17-20. Integral test and inverse power estimates.
r, alpha, beta = symbols("r alpha beta", positive=True)
L = 1-log(r)
omega = r*(L*(1+log(L)))**2
eq(r*diff(omega/sqrt(r), r)/(omega/sqrt(r)), Q(1, 2)-2/L-2/(L*(1+log(L))))
eq(diff(-log(1+log(L)), r), 1/(r*L*(1+log(L))))
eq(diff(z**(1-beta/2)/(beta/2-1), z), -z**(-beta/2))
d = 2/(beta-2)
eq(d*(beta/2-1), 1)
gamma = (1+alpha)/(1-alpha)
eq(gamma*(1-2*alpha/(1+alpha)), 1)
eq(gamma*2*alpha/(1+alpha), gamma-1)
eq(gamma.subs(alpha, Q(1, 2)), 3)
print("Sections 17-20. Square-log primitive, logarithmic tail and Hölder exponents verified.")

# Sections 21-24. Characteristic square and the improved growth exponent.
w, U, Z, b, db = symbols("w U Z b db", real=True)
dU = -2*w*U+sqrt(2)*b*Z
dZ = -sqrt(2)*w**2*U/b+(w-1-db/b)*Z
eq(U*dU+Z*dZ, -(b+w**2/b)*U**2-(1+b/2+w**2/(2*b)+db/b)*Z**2
   + ((w-b)*U-(w+b)*Z/sqrt(2))**2/b)
eq((b*(gamma-b)).subs(b, gamma/2), gamma**2/4)
eq(1+d, beta/(beta-2))
eq(1+d-(2*beta+1)/(2*beta-3), 2/((beta-2)*(2*beta-3)))
eq((1+d).subs(beta, 3), 3)
T, delta, m, q = symbols("T delta m q", positive=True)
eq((delta/T)**d*(delta*m)**2/delta, delta**(1+d)*m**2/T**d)
eq(gamma.subs(alpha, 1-1/q), 2*q-1)
print("Sections 21-24. Characteristic square, gradient growth and moment conversion verified.")
