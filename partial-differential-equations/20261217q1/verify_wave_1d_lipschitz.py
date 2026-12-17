"""20261217q1, paper 19. Exact checks of finite identities.

Run with Python 3.9+ and SymPy. The analytic estimates, limits of PDE
solutions and their existence are separate arguments in the paper.
"""
from sympy import (Function, Matrix, Rational, cos, diff, exp, factor,
                   integrate, limit, log, oo, pi, simplify, sin, sqrt,
                   symbols, trigsimp)


def equal(lhs, rhs):
    if simplify(trigsimp(lhs - rhs)) != 0:
        raise AssertionError((lhs, rhs))


# Sections 5-8. A single tilted angle and splitting into the two children.
z, x, t = symbols("z x t", real=True)
b, c = sqrt(Rational(2, 3)), 1/sqrt(3)
equal(b**2+c**2, 1)
Z = Function("Z")(z)
mean = diff(Z, z)/Z
variance = diff(Z, z, 2)/Z-mean**2
equal((b**2+c**2)*variance, diff(log(Z), z, 2))
a, p, u = symbols("a p u", positive=True)
g = a*p*u*cos(x)
angle2 = integrate(g**2, (x, 0, 2*pi))/(2*pi)
equal(angle2/2, (p*a*u)**2/4)
equal(integrate(g**3, (x, 0, 2*pi)), 0)
equal(2*angle2.subs({u: 1, p: 1}), a**2)
equal(integrate((2*a*cos(x))**2, (x, 0, 2*pi))/(2*pi), 2*a**2)
print("Sections 5-8 and 28. Tilted variance, path weights and cosine moments verified.")

# Section 9. Integral comparison upper bound for the ratio of tails.
# R = m + L. The common factor c_m**4 cancels in the ratio.
R = symbols("R", positive=True)
upper4 = integrate(x**(-8), (x, R, oo))
lower2 = integrate(x**(-4), (x, R+1, oo))
ratio = upper4/lower2**2
equal(ratio, 9*(R+1)**6/(7*R**7))
equal(limit(R*ratio, R, oo), Rational(9, 7))
d, e, q, r, D0 = symbols("d e q r D0")
E, C, K = 1+d**2*e, d*q, D0+r
slow = E*(d*z)**2/2+C*(d*z)**3/6+K*(d*z)**4/24
equal(diff(slow, z, 2)-d**2, d**4*(e+q*z+K*z**2/2))
print("Sections 9-11. Tail ratio O(1/R) and fourth-order correction verified.")

# Section 12. Integrate the Duhamel kernel before computing the matrix.
s = symbols("s", real=True)
equal(3*integrate(sin(s)**2*sin(s-x), (s, x, pi)), (1+cos(x))**2)
first = [-cos(x)*(1-sin(x)), cos(x)*sin(x)]
later = [-sin(x)*(1+cos(x)), -sin(x)*cos(x), -sin(x)*(1+cos(x))**2]


def response(weights, basis, end):
    return Matrix([[integrate(w*h, (x, 0, end)) for h in basis] for w in weights])


L1 = response(first, [1, x**2/2], pi/2)
L2 = response(later, [1, x, x**2/2], pi)
dets = [factor(H.det()) for H in (L1, L2, L2[:2, :2])]
for result, expected in zip(dets, [(pi**2-12)/32, 2*pi/27, -pi/2]):
    equal(result, expected)
I1 = symbols("I1", positive=True)
i0, i2 = symbols("i0 i2")
full = L1.row_join(Matrix([0, 0])).col_join(Matrix([[i0, i2, I1]]))
equal(full.det(), I1*dets[0])
print("Sections 12-13. Three response determinants and initial phase column verified.")
print("Determinants:", *dets)

# Sections 15-21. The squared norm after composition has weights J, 1/J.
D = Rational(6, 5)
equal(angle2.subs(u, cos(t))+angle2.subs(u, sin(t)), angle2.subs(u, 1))
J, eta = symbols("J eta", positive=True)
v, w = symbols("v w", real=True)
moved = (v**2/eta+eta*(w/J)**2)*J
equal(moved, J*v**2/eta+eta*w**2/J)
for slope in [D, 1/D]:
    assert D >= slope and D >= 1/slope
equal((b*sqrt(D))**2, Rational(4, 5))
equal((b**2*sqrt(D))**2, Rational(8, 15))
assert b*sqrt(D) < 1 and b**2*sqrt(D) < 1
j = symbols("j", integer=True, positive=True)
alpha, beta = b*sqrt(D), b**2*sqrt(D)
# Normalize C_0 mu_* to 1 in the recurrence.
Mj = alpha*(alpha**(j-1)-beta**(j-1))/(alpha-beta)
equal(Mj.subs(j, 1), 0)
equal(Mj.subs(j, j+1), alpha*(Mj+beta**(j-1)))
print("Sections 15-21. Partition, Jacobian weights and contraction recurrence verified.")

# Sections 24-27. For A U(lambda x/A,lambda t), compare all factors.
A, lam = symbols("A lambda", positive=True)
equal(A*lam**2, A**3*(lam/A)**2)
equal(A*lam/A, lam)
# Section 29. Time derivatives in the oscillator parameter.
B, omega = symbols("B omega", positive=True)
y = Function("y")(z)
time_derivative = lambda h: diff(h, z)*omega/(B*y)
W = B**2*y**2
equal(time_derivative(W), 2*B*omega*diff(y, z))
equal(time_derivative(time_derivative(W)), 2*omega**2*diff(y, z, 2)/y)
U = Function("U")(x, t)
equal(diff(U**3, x, 2)/6-U**2*diff(U, x, 2)/2, U*diff(U, x)**2)
print("Sections 24-29. PDE scaling, curvature and nonlinear distribution identity verified.")

# Sections 30-31. Orientation, endpoint slopes, scaling and difference quotient.
P = Rational(3, 2)*(1-s)*(s-Rational(1, 3))
equal(P.subs(s, 1), 0)
equal(P.subs(s, Rational(1, 3)), 0)
equal(diff(P, s).subs(s, 1), -1)
equal(diff(P, s).subs(s, Rational(1, 3)), 1)
equal(diff(P, s, 2), -3)
equal(P.subs(s, Rational(2, 3)), Rational(1, 6))
equal(diff(P/s, s), (1-3*s**2)/(2*s**2))
equal((P/s).subs(s, 1/sqrt(3)), 2-sqrt(3))
speed, length = symbols("speed length", positive=True)
ampl = 1/(speed*length)
equal(ampl*length**2, ampl**3*(speed*length**2)**2)
print("Sections 30-31. Limiting parabola, endpoint quotient and PDE rescaling verified.")
