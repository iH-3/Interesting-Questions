"""20261217q1, paper 21. Exact algebra, not a PDE simulation.

Requires Python 3.9+ and SymPy. No claims about existence follow from
the script in the absence of the analytic arguments in the paper.
"""
from sympy import (Function, Rational as Q, diff, exp, expand, factor, integrate, log,
                   simplify, sqrt, symbols)


def eq(lhs, rhs):
    result = simplify(expand(lhs - rhs))
    if result != 0:
        raise AssertionError(factor(result))


# Sections 3 and 4. Test the local identities before integration.
x = symbols("x", real=True)
m = symbols("m", real=True)
u = Function("u")(x)
G = u**4/4-m*u**3/3
eq(diff(u**3/3, x, 2)-2*u*diff(u, x)**2, u**2*diff(u, x, 2))
eq(diff(G, x, 2)-u*(3*u-2*m)*diff(u, x)**2,
   (u-m)*u**2*diff(u, x, 2))
low = Q(1, 2)-Q(1, 32)
eq(low*(low-2*Q(1, 16)), Q(165, 1024))
assert low*(low-2*Q(1, 16)) > 0
print("Sections 3-4. Mean, variance flux and positive coefficient verified.")

# Sections 5-7. One shell lasts at most a/V. Optimize the
# resulting quadratic and check the ratio in the tail.
a, r, nu, V, C, B, theta = symbols("a r nu V C B theta", positive=True)
eq(nu+a/V*(nu**2/a+a**3/r**2), nu+(nu**2+(a**2/r)**2)/V)
root = C+sqrt(C**2+2*C)
eq((root*B)**2/2, C*(root*B**2+B**2))
eq(((a/2)**2/(theta*r))/(a**2/r), 1/(4*theta))
print("Sections 5-7. Shell cost, speed bound and radius comparison verified.")

# Sections 8-11. Osgood integral and Hölder exponents.
alpha = symbols("alpha", positive=True)
L = 1-log(r)
eq(diff(-log(1+log(L)), r), 1/(r*L*(1+log(L))))
gamma = alpha/(1-alpha)
kappa = 2-1/alpha
eq(1-1/gamma, kappa)
eq(kappa*gamma, gamma-1)
print("Sections 8-11. Logarithmic primitive and decay exponents verified.")

# Sections 12-13. Signed characteristic system and optimized lower bound.
U, Z, w, b, db = symbols("U Z w b db", real=True)
dU = -2*w*U+sqrt(2)*b*Z
dZ = -sqrt(2)*w**2*U/b+(w-1-db/b)*Z
rhs = (-(b+w**2/b)*U**2-(1+b/2+w**2/(2*b)+db/b)*Z**2
       + ((w-b)*U-(w+b)*Z/sqrt(2))**2/b)
eq(U*dU+Z*dZ, rhs)
Gm = symbols("Gamma", real=True)
f, g = b*(Gm-1-b/2), b*(Gm-b)
eq(diff(f, b).subs(b, Gm-1), 0)
eq(diff(g, b).subs(b, Gm/2), 0)
eq(f.subs(b, Gm-1), (Gm-1)**2/2)
eq(f.subs(b, 2), 2*(Gm-2))
eq(g.subs(b, 2), 2*(Gm-2))
eq(g.subs(b, Gm/2), Gm**2/4)
eq((Gm-1).subs(Gm, 3), 2)
eq((Gm/2).subs(Gm, 4), 2)
print("Sections 12-13. Variable-weight square, breakpoints and three extrema verified.")

# Sections 14-16. tau = log(T/delta), M = delta * m. Express
# the integrand in the original variable using dtau/dt = 1/delta.
T, delta, d, h, beta = symbols("T delta d h beta", positive=True)
eq((delta/T)**d*(delta*h)**2/delta, delta**(1+d)*h**2/T**d)
eq(diff(delta**(-d)/d, delta), -delta**(-1-d))
eq(1+1/(beta-1), beta/(beta-1))
eq((beta/(beta-1)).subs(beta, 2), 2)
print("Sections 14-16. Weighted integral and supercritical exponent verified.")

# Sections 17-19. Changing the starting time of the spatial estimate.
D = 2/(beta-1)
q = 1+D
eq(D*(beta-1), 2)
eq(1-D*(beta/2-1), D/2)
eq(q, (beta+1)/(beta-1))
eq(q.subs(beta, 2), 3)
eq(2*q-(1+D), 1+D)
print("Sections 17-19. Moving initial time, shell block and improved power verified.")

# Sections 21-24. Normalize, differentiate the reciprocal average,
# and compute the double integral in the determinant bound.
s, t, length, K, H, Lam = symbols("s t length K H Lambda", positive=True)
W, Wss, Wzz = symbols("W Wss Wzz", real=True)
eq((a*K**2*Wss - (a*W)**2*Wzz/a)/(a*K**2),
   Wss-W**2*Wzz/K**2)
F = Function("F")(s)
eq(diff(1/F, s)/(1/F), -diff(F, s)/F)
eq(integrate(t-s, (t, length/2, length), (s, 0, length/2)), length**3/8)
eq(K**(-2)*B**2*Lam/(B*K), Lam*B/K**3)
eq(Lam/(H*K*length) * (length*H**2/K**2), Lam*H/K**3)
print("Sections 21-24. Scaling, determinant and both spatial tests verified.")

# Sections 25-28. Tail exponent and block comparison for all pairs.
D = 4/(2*beta-3)
q = 1+D
eq(Q(2, 3)*Q(3, 2), 1)
eq(D*(2*beta-3), 4)
eq(3-q-D*(beta-3), D/2)
eq(3-D*(3*beta/2-3), 3*D/4)
eq(q, (2*beta+1)/(2*beta-3))
eq(q.subs(beta, 2), 5)
eq(D.subs(beta, 2), 4)
print("Sections 25-28. Two-point threshold, moving-time powers and beta=2 verified.")
