"""20261217q1, paper 24. Exact checks of finite algebra and scaling.

Run with Python 3.9+ and SymPy. No tests of analytic inequalities,
existence of crossing points, or uniformity of comparison constants.
"""
from sympy import (Function, Rational as Q, diff, exp, log, simplify, sqrt,
                   symbols)


def check(lhs, rhs=0):
    residual = simplify(lhs - rhs)
    if residual != 0:
        raise AssertionError(residual)


t, x, y = symbols("t x y", real=True)
u = Function("u", positive=True)(x, t)
p, w = u.diff(t), u.diff(x)
V = Function("V")(x, t)
pde = {p.diff(t): u**2*w.diff(x)}


def D(s, f):
    return f.diff(t)+s*u*f.diff(x)


def R(s):
    return p+s*u*w


for s in (-1, 1):
    check(D(-s, R(s)).subs(pde), s*w*R(-s))
    check(D(-s, u), R(s)-2*s*u*w)
    B = (p-V)/u
    check(D(-s, w+s*B).subs(pde), (w-s*p/u)*B+V.diff(x)-s*V.diff(t)/u)
print("Sec. 6-13: characteristic equations and smoothed velocity system OK")

# Two trajectories obey z_i'=-s u_i, u_i'=R_{-s,i},
# R_{s,i}'=s w_i R_{-s,i}. All deltas are first minus second.
a, b, r, d, lam, N, L = symbols("a b r d lambda N L", positive=True)
v1, v2, w1, w2, c, dc, z1, z2 = symbols("v1 v2 w1 w2 c dc z1 z2")
for s in (-1, 1):
    rp1, rp2 = v1+s*a*w1, v2+s*b*w2
    rm1, rm2 = v1-s*a*w1, v2-s*b*w2
    da = rp1-rp2-s*c*(a-b)
    dm = rm1-rm2+s*c*(a-b)
    check(da-dm-2*s*(w2-c)*(a-b), 2*s*a*(w1-w2))
    dF = rm1-rm2-dc*(z1-z2)+s*c*(a-b)
    check(dF+dc*(z1-z2), dm)
    d_da = (s*w1*rm1-s*w2*rm2-s*c*(rm1-rm2)-s*dc*(a-b))
    lhs = d_da/sqrt(a)-da*rm1/(2*a**Q(3, 2))
    rhs = (-rm1*dm/(2*a**Q(3, 2))+s*(w2-c)*(rm1-rm2)/sqrt(a)
           -s*rm1*(w2-c)*(a-b)/a**Q(3, 2)-s*dc*(a-b)/sqrt(a))
    check(lhs, rhs)
    check((rp1-rm1)/(2*a**Q(3, 2)), s*w1/sqrt(a))
print("Sec. 14-16: moving subtraction, F derivative and four-term difference OK")

# r0 is a fixed multiple of sqrt(d). The checks retain all powers.
check(r**(-Q(3, 2))*d*sqrt(r), d/r)
check((d/r).subs(r, sqrt(d)), sqrt(d))
check(r**(-Q(5, 2))*d*sqrt(r), d/r**2)
check(sqrt(r)*d/r**2/sqrt(r), d/r**2)
check(r**(-Q(3, 2))*sqrt(r)*d/r, d/r**2)
check((d/r)/sqrt(r)/sqrt(r), d/r**2)
check(sqrt(r*d)/sqrt(r), sqrt(d))
print("Sec. 17: boundary and integral exponents in the absorption step OK")

check(sqrt(b)*a*sqrt(a*d/b), a**Q(3, 2)*sqrt(d))
check(a*b*sqrt(a*d/b), a**Q(3, 2)*sqrt(b*d))
check(sqrt(N)*lam*sqrt(d*lam/N), lam**Q(3, 2)*sqrt(d))
check(lam*N*sqrt(d*lam/N), lam**Q(3, 2)*sqrt(N*d))
check((a*sqrt(N*d/L)/(L*N*sqrt(d))).subs(N, 1/(L*a)), a**Q(3, 2)/L)
check((N/L).subs(N, 1/(L*a)), 1/(a*L**2))
print("Sec. 18-21: changing units, slope threshold and characteristic width OK")

eps, H, k, F, v, q, beta = symbols("eps H k F v q beta", positive=True)
check(eps*exp(-H)*exp(H/2), eps*exp(-H/2))
# The two possible lower endpoints of the tail integral are 1 and eps/(4F).
check(diff(-1/v, v), 1/v**2)
check((1/v).subs(v, eps/(4*F)), 4*F/eps)
ell, W = Function("ell", positive=True)(t), Function("W", positive=True)(t)
J = log(eps/ell)
check(diff(J/W, t)+J*diff(W, t)/W**2, diff(J, t)/W)
check(diff(J, t)+2/ell, (2-diff(ell, t))/ell)
print("Sec. 5, 23-25: clock, tail integral and integration by parts OK")

qp = q/(q-1)
check(1/qp+1/q, 1)
check(exp(-v*(1-1/v)), exp(1-v))
check(diff((1+v)**(1-beta)/(beta-1), v), -(1+v)**(-beta))
alpha = 1/(qp*(beta-1))
check(alpha*(beta-1), 1-1/q)
check((1+alpha).subs({q: 2, beta: 2}), Q(3, 2))
print("Sec. 26-30: dual coefficient, spatial moments and growth exponents OK")
