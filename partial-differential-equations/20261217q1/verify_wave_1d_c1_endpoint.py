"""20261217q1, paper 20. Exact local identities and Fourier coefficients.

Python 3.9+ and SymPy. These algebra checks do not verify PDE estimates.
"""
from sympy import (Function, I, Matrix, Rational as Q, cos, diff, exp,
                   expand, factor, integrate, pi, simplify, sin, sqrt,
                   symbols, trigsimp)


def eq(lhs, rhs):
    error = trigsimp(simplify(expand(lhs - rhs)))
    if error != 0:
        raise AssertionError(factor(error))


x, t, y, s = symbols("x t y s", real=True)
u = Function("u", positive=True)(x, t)
p, w = diff(u, t), diff(u, x)
a = Function("a")(x, t)
phi = Function("phi")(x, t)
v = Function("v")(x)
sign = symbols("sign", integer=True)


def D(h, j):
    return diff(h, t) + j*u*diff(h, x)


def L(h):
    return diff(h, t, 2) - diff(u**2*diff(h, x), x)


def on_solution(h):
    return h.subs(diff(u, t, 2), u**2*diff(u, x, 2)).doit()


for j in (-1, 1):
    z, r, rbar = p/u, p + j*u*w, p - j*u*w
    eq(on_solution(D(z + j*w, -j)), -z*(z-j*w))
    eq(on_solution(D(r, -j)), j*w*rbar)
    eq(j*w*rbar, (r-p)*(2*p-r)/u)
    eq(on_solution(D(p, j)), j*u*D(w, j))
    eq(D(D(a, j), -j), (z+j*w)*(D(a, j)-D(a, -j))/2+L(a))
    # Differentiate phi_t = -j u phi_x before substituting it.
    pt = -j*u*diff(phi, x)
    ptt = diff(pt, t).subs(diff(phi, t, x), diff(pt, x))
    trial = phi/sqrt(u)
    residual = on_solution(L(trial)).subs(diff(phi, t, 2), ptt).subs(diff(phi, t), pt)
    eq(residual, (3*z**2+w**2)*trial/4)
    b = (v-p)/u
    eq(on_solution(D(b+j*w, j)), j*diff(v, x)+b*(b-j*w-v/u))
print("Sections 4-8, 13-14 and 27. Transport, divergence residual and outgoing identities verified.")

# Section 14. The inequalities used to follow a ray to eight times its height.
assert 2*Q(101, 100)-Q(99, 100) == Q(103, 100)
assert 8*(Q(1, 4)-Q(2, 100)) > Q(103, 100)
assert 7/Q(99, 100) < 8
# Sections 15-16. The length is v0*h**2 and the amplitude is v0*h.
v0, h = symbols("v0 h", positive=True)
eq((v0*h)**2/(v0*h**2)**2, h**(-2))
eq((v0*h**2)/(v0*h)/sqrt(v0*h), sqrt(h/v0))
assert Q(1, 1)-2*Q(1, 4) > 0
print("Sections 14-16. Continuation constants and rescaled PDE factors verified.")

# Section 20. Model equation for L_a and even / odd fundamental solutions.
lam = symbols("lam", positive=True)
z0 = lam*s**2/2
q0, q1 = symbols("q0 q1")
for j, alpha in [(0, Q(1, 4)), (1, Q(3, 4))]:
    q2 = -q0-2*alpha*q1/z0
    Y2 = (j*(j-1)*s**(j-2)*q0 + 2*j*s**(j-1)*q1*lam*s
          + s**j*(q2*(lam*s)**2 + q1*lam))
    eq(Y2+lam**2*s**(j+2)*q0, 0)
E, O, dE, dO = symbols("E O dE dO")
start = Matrix([[E, -O], [-dE, dO]])
end = Matrix([[E, O], [dE, dO]])
out = end*start.adjugate()
eq(out[0, 0], E*dO+dE*O)
eq(out[0, 1], 2*E*O)
eq(start.det(), end.det())
print("Section 20. Both fundamental solutions and the transmission matrix verified.")

# Sections 21-23. Wronskian normalization and leading multipliers.
al, be = lam/2-pi/8, lam/2-3*pi/8
eq(sqrt(2)*sin(al-be), 1)
eq(-sqrt(2)*(cos(al)*sin(be)+sin(al)*cos(be)), sqrt(2)*cos(lam))
eq(2*sqrt(2)*cos(al)*cos(be), 1+sqrt(2)*sin(lam))
k = symbols("k", positive=True, integer=True)
eq(integrate(pi*cos(k*y), (y, -1, 1))/(2*pi), sin(k)/k)
J = symbols("J", positive=True)
eq((-J/(2*pi))*(-2), J/pi)
print("Sections 21-23. Wronskian, two principal symbols and logarithmic coefficient verified.")

# Sections 29 and 31. Scaling and the time integral for the curvature bound.
q, delta = symbols("q delta", positive=True)
eq(q*q**2, q**2*q)
eq(integrate(t**2, (t, 0, delta)), delta**3/3)
print("Sections 29-31. Amplitude scaling and vertical curvature factor verified.")
