"""Exact checks for 20261217q1, study 91.
The selection of paths, propagation across graphs and compactness are analytic.
"""
from fractions import Fraction as Q

import sympy as S


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def zero(expr):
    require(S.cancel(expr) == 0, expr)


s, u = S.symbols("s u", positive=True)
v, w, xx, xs = S.symbols("u_s u_x u_xx u_xs")
beta = Q(33, 50)
lam = 2 - beta
K, theta, rho = Q(1901, 1000), Q(169, 200), Q(101, 100)
c = 2 * theta - 1
G = s*u


def ds(f):
    return f.diff(s) + v*f.diff(u) + u**2*xx*f.diff(v) + xs*f.diff(w)


def dx(f):
    return w*f.diff(u) + xs*f.diff(v) + xx*f.diff(w)


for sign in (-1, 1):
    B = sign*s*w
    p = s*v/u - B
    P = v - sign*u*w
    zero(s*ds(G) + sign*G*dx(G) - (1+p+2*B)*G)
    zero(s*ds(p) + sign*G*dx(p) - p + p**2 + 3*B*p + 2*B**2)
    zero(s*ds(P) + sign*G*dx(P) + B*(v+sign*u*w))
zero(-ds(v**2+u**2*w**2) + dx(2*u**2*v*w) - 2*u*v*w**2)
zero(2*u*v*w**2-2*(s*v/u)*(s*w)**2*u**2/s**3)
for sign in (-1, 1):
    # u_t = -v, X' = -sign*u on right/left in original time.
    zero(u*(v**2+u**2*w**2) + sign*2*u**2*v*w - u*(v+sign*u*w)**2)
print("Characteristic equations (3), (15), source and both fluxes (26) PASS")

m, k, h, B = S.symbols("m k h B")
F = m*(1-m) + k*(3*m-2*k)
zero(1+m-2*k-lam+F/m+beta*F/(m*(m-1))
     - k*(1-2*k/m+beta*(3-2*k/m)/(m-1)))
require(K > 2*theta**2 and Q(1, 2) < theta < 1, "monotonicity in (5)")
require(beta*(3-2*theta)-c*(K/theta-1) == Q(1947, 845000), "(5)")
require((c/rho)**50 > (1-theta/K)**33, "(7)")
dh = h+h**2-3*B*h+2*B**2
zero(-dh/h**2 + 1 + (1-3*B)/h + 2*B**2/h**2)
zero(1-h+2*B-lam+dh/h-beta+B-2*B**2/h)
require(K < 3 and Q(1, 9)-2+1 < 0, "discriminant for B in [1/3,K]")
require(theta/(K*c) > Q(16, 25) and beta > Q(25, 128), "tail of (9)")
print("First leg (5), switch (7), second leg (8)-(9) PASS")


def safe(left, right, t):
    """All three Bernstein coefficients are nonnegative on [-K,K]."""
    for z, w0 in ((left, left**2), ((left+right)/2, left*right),
                  (right, right**2)):
        a, b, d = 2*(z-t*w0), 3*t*z-1, beta-t*(1+z)
        if a*K**2 - abs(b)*K + d < 0:
            return False
        if a > 0 and abs(b) < 2*a*K and 4*a*d < b**2:
            return False
    return True


def bound(i):
    left, right = Q(i, 100), Q(i+1, 100)
    low, high = -2000, 1000
    require(safe(left, right, Q(low, 1000)), ("start", i))
    while high - low > 1:
        mid = (low+high)//2
        if safe(left, right, Q(mid, 1000)):
            low = mid
        else:
            high = mid
    require(safe(left, right, Q(low, 1000)), ("end", i))
    return low


weights = [bound(i) for i in range(64)]
require(sum(weights) == 133, "(11)")
print("64 rational lower bounds (10)-(11), sum =", sum(weights))
for start in range(0, 64, 16):
    print(*weights[start:start+16])
print("Integral >= 133/100000 PASS")

ratio = Q(2, 25)
require(lam == Q(67, 50) and lam-2*beta == Q(1, 50), "energy power")
require((1-beta)/lam == Q(17, 67) > Q(1, 4), "Holder power")
require(ratio**67 < (rho*Q(34, 1000))**50, "radius in (23)")
require(ratio < (rho**3*Q(923, 1000))**50, "energy in (23)")
print("Trace, energy exponents and both rates (23) PASS")
