#!/usr/bin/env python3
"""Checks for the review after study 70. No numerical PDE solution is used."""
import sympy as sy

nchecks = 0


def check(name, difference):
    global nchecks
    value = sy.simplify(difference)
    if value != 0:
        raise AssertionError((name, value))
    print(name, "PASS")
    nchecks += 1


# In a strip u>0, X_t=-u, u_tt=u^2 u_xx.
u, p, w, wx, wt, J = sy.symbols("u p w wx wt J", positive=True)
state = (u, p, w, J)
velocity = (p - u*w, u**2*wx - u*wt, wt - u*wx, -w*J)


def along(g):
    return sum(sy.diff(g, x)*v for x, v in zip(state, velocity))


R = p + u*w
h = u/J**2
check("physical characteristic, first derivative", J**3*along(h)-J*R)
check("physical characteristic, flux derivative", along(J*R)+2*J*u*w**2)
check("nonnegative potential", J**3*along(J*R)+2*(J**3*w)**2*h)

# Independent polynomial tests of both time weights. Arbitrary endpoint
# slopes are allowed, and no particular orientation is assumed.
s, L, c0, c1, c2, c3 = sy.symbols("s L c0 c1 c2 c3", positive=True)
f = s*(L-s)*(c0+c1*s+c2*s**2+c3*s**3)
density = -sy.diff(f, s, 2)
m0 = sy.integrate(density*(1-s/L), (s, 0, L))
m1 = sy.integrate(density*s/L, (s, 0, L))
check("lower graph weight", m0-sy.diff(f, s).subs(s, 0))
check("upper graph weight", m1+sy.diff(f, s).subs(s, L))
theta = m1/(m0+m1)
check("barycentre ratio", theta/(1-theta)-m1/m0)

# Gaussian coordinates, endpoint powers and the observed range.
z, X, A, B, V, Vs, lam = sy.symbols("z X A B V Vs lam", positive=True)
Q = sy.exp(-z**2/2)
r = X/Q
check("Gaussian derivative", sy.diff(r, z)+sy.diff(r, X)*Q-1-z*r)
check("physical ray in z", -B*lam*X+lam*Q*(B*r-V)+lam*Q*V)
check("graph mass element", A**2/lam*Q*Vs*lam*Q-A**2*sy.exp(-z**2)*Vs)
d = sy.pi/sy.sqrt(2)
ell = sy.symbols("ell", positive=True)
check("Gaussian exponent difference", (ell*d)**2-((ell-1)*d)**2-(2*ell-1)*d**2)
check("limiting first difference", 2*d**2-sy.pi**2)
check("known variation coefficient", 2*d**2*sy.sqrt(2)/d-2*sy.pi)
e, a, b, nu, N = sy.symbols("e a b nu N", positive=True)
delta = e**sy.Rational(3, 2)*a
check("outer mass power", delta**(-2*nu)/e**N*e**(N+3*nu)*a**(2*nu)-1)
check("mass units", (A*e*a/b)/(lam*sy.sqrt(e)/A)*(lam*delta/b)-(A*e*a/b)**2)

# First-order time inversion in study 56 and integration by parts along
# z=w0+sigma*I. K, T and Phi stand for the functions on the frozen cycle.
Y, Yp, K, T, Phi, aa, LL, C, alpha, beta = sy.symbols("Y Yp K T Phi aa LL C alpha beta")
phase = C*beta*(5*(1+alpha)*T-2*z*r)
dS = -phase+LL*beta*K/(aa-LL*Yp)
dW = beta*z*r*Y*Phi+aa*beta*K/(aa-LL*Yp)
check("first order in physical phase", dW-Yp*dS-(beta*z*r*Y*Phi+phase*Yp+beta*K))
for sig in (-1, 1):
    # T0'(z)=r, z'=sig Y. The remaining derivative integrates to zero.
    total = sig*(r*sig*Y**2+T*Yp)
    check("phase integral sign %d" % sig, sig*T*Yp-total+r*Y**2)
    # Chain rule in J_sigma=lambda Q(z) D_z/Q(z0).
    dlog = -B-z*(B*r+sig*V)+B*(1+z*r)+sig*Vs
    check("signed log Jacobian %d" % sig, dlog-sig*(Vs-z*V))

# A'/A=alpha b, b=2(log H)', alpha=(4 log H+lower order)/5.
y = sy.symbols("y", positive=True)
check("leading log amplitude", sy.integrate(2*4*y/5, (y, 0, s))-4*s**2/5)
check("leading log mass", 2*sy.Rational(4, 5)-sy.Rational(8, 5))
eta, Dz, q0 = sy.symbols("eta Dz q0", positive=True)
D1 = q0**3*lam**(-2)*A**(-1)*Dz**(-3)
check("signed clock", lam/A*(lam*Q*Dz/q0)**(-3)-D1*sy.exp(3*z**2/2))
check("clock drift", (A*sy.diff(D1, A)-eta*Dz*sy.diff(D1, Dz))/D1-(3*eta-1))
tau = sy.log(s/(L-s))
check("window change of variables", 1/sy.diff(tau, s)-s*(1-s/L))
# Interior incidence and the deficit over the two outer layers.
rho, Z = sy.symbols("rho Z", positive=True)
m = (Z-rho)/d
check("incoming distance", m*d+rho-Z)
check("outward Gaussian exponent", ((m+1)*d)**2-Z**2-2*(d-rho)*Z-(d-rho)**2)
check("two-layer Gaussian exponent", ((m+1)*d)**2-((m-1)*d)**2-4*m*d**2)
check("two-layer physical power", (e*a)**2*delta**(-2*nu)-e**(2-3*nu)*a**(2-2*nu))
print(nchecks, "exact checks passed")
