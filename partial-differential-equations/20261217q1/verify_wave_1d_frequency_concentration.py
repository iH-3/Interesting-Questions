#!/usr/bin/env python3
"""Exact checks for study 83. Python 3.9+ and SymPy.
This checks finite identities and inequalities, not estimates for PDE solutions.
"""
from itertools import product
from sympy import Rational as R, symbols, diff, factor, cancel, expand, sqrt

checks = 0


def check(name, *exprs):
    global checks
    for expr in exprs:
        assert cancel(expr) == 0, (name, factor(expr))
    print(name, len(exprs), "PASS")
    checks += len(exprs)


u, J, v, t = symbols('u J v t', positive=True)
w, z, X, Z, pi = symbols('w z X Z pi', real=True)
# pi=-u_t, X=u u_xx, Z=u_xt
for sig in (1, -1):
    P = pi+sig*u*w
    Q = pi-sig*u*w

    def along(f):
        return (-Q*diff(f, u) + (-u*X-sig*u*Z)*diff(f, pi)
                + (Z+sig*X)*diff(f, w)+sig*w*J*diff(f, J))

    check("terminal ray %s" % sig, along(P)+sig*w*Q,
          along(P*J)-2*u*w**2*J,
          along(P*J/u)-J*((pi/u)**2+w**2),
          along(P*J)/(P*J)-2*(u*w**2/pi)/(1+sig*u*w/pi))

g0, g1, x0, x1, y0, y1 = symbols('g0 g1 x0 x1 y0 y1')
check("common denominator in (16)",
      g0*(x0-y0)-g1*(x1-y1)-g0*(x0-x1)
      - (-g0*(y0-y1)+(g0-g1)*(x1-y1)))
d, r, b = symbols('d r b', positive=True)
tband, ws, zs = d*sqrt(r), b/(d*r**R(1, 4)), 1/(d*sqrt(r))
check("time, K, area and action", ws**2/zs-b**2/d, tband*ws**2-b**2/d,
      tband*zs-1, v*d**2*d/d-v*d**2, 2*(1-R(1, 8)) / 6-R(7, 24))
# Arbitrary first jets for F,G with G_z=F_w.
F, Fz, Fw, Gw = symbols('F Fz Fw Gw')
check("flux decomposition",
      z*F+Fz*(z**2-X)+Fw*Z+Fw*(-Z-z*w)+Gw*X
      -z*(F+z*Fz-w*Fw)-(Gw-Fz)*X)

# In z>0 write chi as a sum of powers k^(-j*alpha).
a = w**2/(z**2+w**2)
b = 1-a
W, A, D = 4-2*a, 2-R(3, 2)*a, 1-R(3, 2)*a
al = R(1, 100)
B = (2*W-1)*A-3*a*b
c1 = B-3*al*A**2
c0 = W*(W-1)-4*a*b-al*B+al**2*A**2
base = -w**4*z/(w**2+z**2)
for j in range(1, 5):
    # Each derivative below has the common k^(-j*alpha) divided out.
    def dw(f):
        return diff(f, w)-j*al*A*f/w

    def dz(f):
        return diff(f, z)+j*al*D*f/z

    phi, theta = (1-j)*al, (2-j)*(1-j)*al**2
    check("flux power %d" % j,
          dz(base)-w**2*a*(1-2*a-al*D+D*phi),
          -dw(dw(base))-w**2*z/(w**2+z**2)*(c0+c1*phi+A**2*theta),
          z*(base+z*dz(base)-w*dw(base))-w**4*b**2*(4-3*al+3*phi))

# Verify lower bounds on [0,1] by expansion in h=1-a.
h = symbols("h")
A, W = R(1, 2)+R(3, 2)*h, 2+2*h
B = expand((2*W-1)*A-3*h*(1-h))
check("flux coefficient expansions", B-(R(3, 2)+R(7, 2)*h+9*h**2),
      W*(W-1)-4*h*(1-h)-(2+2*h+8*h**2),
      a*(1-2*a)+2*(a-R(1, 4))**2-R(1, 8),
      a*(1-R(3, 2)*a)+R(3, 2)*(a-R(1, 3))**2-R(1, 6))
assert 2-14*al > 1 and R(3, 4)-12*al > R(1, 2)
assert R(1, 3)*R(1, 2) >= R(1, 8) and R(1, 3) >= R(1, 6)
assert 4**4/2 > 1
print("rational bounds in (F5) PASS")

Y, s, H = symbols("Y s H", positive=True)
P, W, rho, q, B = symbols("P W rho q B")
Yp, Pp = P+2*W*Y, -W*P-2*W**2*Y
check("rescaled rays", Pp-(P-Yp)*Yp/(2*Y),
      Yp-2*W*Y-P, Pp+W*P+2*W**2*Y,
      Pp/sqrt(Y)-P*Yp/(2*Y**R(3, 2))+8*(Yp/(4*Y**R(3, 4)))**2,
      2*H*B-H**2/s-2*s*B**2+H**2/(2*s)+2*s*(B-H/(2*s))**2)
P, Yp, W = -Y/q, Y*rho/q, (rho+1)/(2*q)
Pp = -W*P-2*W**2*Y
qp = -Yp/P+Y*Pp/P**2
check("growth in (T8)", qp-rho*(1-rho)/2,
      W-Yp/Y-qp/q-(1-rho)**2/(2*q))
p, w, y, Q, Z = symbols("p w y Q Z", real=True)
energy = p**2+y**2*w**2
flux = -2*y**2*p*w
et = diff(energy, p)*y**2*Q+diff(energy, y)*p+diff(energy, w)*Z
fx = diff(flux, p)*Z+diff(flux, y)*w+diff(flux, w)*Q
check("cone energy", et+fx+2*y*p*w**2,
      y*energy-flux-y*(p+y*w)**2, y*energy+flux-y*(p-y*w)**2)
for sig in (-1, 1):
    Rp, Rm = p+sig*u*w, p-sig*u*w
    check("Stokes and flux on ray %s" % sig,
          (-sig*w*Rp)/sqrt(u)-Rm*Rp/(2*u**R(3, 2))+Rp**2/(2*u**R(3, 2)),
          sig*Rp**2/(4*u**R(5, 2))*(sig*u+sig*u)-Rp**2/(2*u**R(3, 2)))

# Verify the neighbor-counting rule P_j <= C(lambda_j+lambda_{j+1}).
cases = 0
for bits in product([0, 1], repeat=12):
    bad = bits+(0,)
    assert sum(max(x, y) for x, y in zip(bad, bad[1:])) <= 2*sum(bits)
    cases += 1
print(cases, "neighbor patterns PASS")
print(checks, "symbolic identities PASS")
