#!/usr/bin/env python3
"""20261217q1, note 100. Exact checks of algebra and constants, not the estimates."""
from sympy import Rational as Q, diff, simplify, sqrt, symbols

checks = 0


def same(a, b):
    global checks
    err = simplify(a-b)
    if err != 0:
        raise AssertionError((a, b, err))
    checks += 1


# In the positive layer, u_t=zu, z_t=u u_xx-z^2, w_t=u z_x+wz.
u, J, A, B = symbols("u J A B", positive=True)
w, z, X, Z = symbols("w z X Z", real=True)
r, s = z+w, w-z


def ray(f, direction):
    increments = (u*(z+direction*w), u*Z+w*z+direction*u*X,
                  u*X-z*z+direction*u*Z, direction*w*J)
    return sum(diff(f, v)*dv for v, dv in zip((u, w, z, J), increments))


# A=t_alpha and B=t_beta. Equality of the two mixed x derivatives.
cross = -z*A*B
same(ray(u, -1)*B*A+u*cross, -ray(u, 1)*A*B-u*cross)
same(ray(r, -1)*B*A+r*cross, -2*z*z*A*B)
same(ray(-s, 1)*A*B-s*cross, -2*z*z*A*B)
same(u*A*B-(-u*B)*A, 2*u*A*B)
same(ray(sqrt(u)*r, -1), -sqrt(u)*s*s/2)
same(ray(sqrt(u)*s, 1), sqrt(u)*r*r/2)
same(ray(u, -1), -u*s)
same(ray(u, 1), u*r)
# Oriented sums of log u around the three rectangles in the figure.
a, a1, p0, e, f, c, c1, b = symbols("a a1 p0 e f c c1 b")
same((p0+b-e-f)+(a+e-c-p0)+(a1+f-p0-c1), a+a1+b-p0-c-c1)
print("Ray equations, Jacobian and three rectangles PASS")

# Root scaling x -> x0+v*d^2 y, t -> t0+d*tau, u -> v*d U.
d, v, v1, g1, H, R, L, m = symbols("d v v1 g1 H R L m", positive=True)
same(v*d*d*g1/d, d*v*g1)
same(v*d*d*v1/v, d*d*v1)
same((d*v*g1)**5/(v*d*d), d**3*(v*g1)**5/v)
same((d*d*v1)**Q(5, 2)/(v*d*d), d**3*v1**Q(5, 2)/v)
same(-r/2+s/2, -z)
same(ray(sqrt(u)/J, 1), -s*sqrt(u)/(2*J))
same(ray(s*J/u, 1), 2*z*z*J/u)
same(-u*J-u*J, -2*u*J)
# For log 2 use log 2 >= 1/2. The 40 factors come from (3).
assert 4*sqrt(2)*40**2*4 < 10**5
assert Q(2, 14*10**5) < Q(1, 4*40)
print("Root scaling, flow and half-height constants PASS")

# Substitute the positive value s=b0 before differentiating noninteger powers.
k, b0 = symbols("k b0", positive=True)
K = (k*ray(s, 1)+w*s).subs(w, z+b0)
same(K, (k*r**2+(1-k)*r*s+s**2).subs(w, z+b0)/2)
exponent = 3+2*sqrt(2)
same((k-1)**2-4*k, (k-exponent)*(k-3+2*sqrt(2)))
# Integrating the ray estimate over the final half of the time window.
lam, x = symbols("lam x", positive=True)
D = 14*H*lam
same((D/2)**2/2, D**2/8)
same((R*D/2)/(2*D**2/8), 2*R/D)
same(D*L/(4*lam*H)-L/2, 3*L)
same(diff(L**2/2, L), L)
same((1+Q(1, 3))/2, Q(2, 3))
same(1/Q(2, 3), Q(3, 2))
same((D/(4*lam*H)-Q(1, 2))*L-x, 3*L-x)
same(2/(1+Q(1, 3)), Q(3, 2))
print("Trace powers, delayed part and Jensen exponents PASS")
print(checks, "exact symbolic equalities and 2 constant comparisons verified")
