#!/usr/bin/env python3
"""Exact identities in note 102. The limiting and comparison arguments are analytic."""
from sympy import Rational, diff, exp, log, simplify, sqrt, symbols

count = 0


def check(a, b):
    global count
    error = simplify(a-b)
    if error != 0:
        raise AssertionError(error)
    count += 1


u, J, c, t, L = symbols("u J c t L", positive=True)
w, z, wx, zx = symbols("w z wx zx", real=True)
r, q = w+z, w-z
wt, zt = u*zx+w*z, u*wx-z**2
check(wt+zt-u*(wx+zx), q*z)
check(wt-zt+u*(wx-zx), r*z)
mu = J/u
m = mu*r


def minus(f):
    return (-q*u*diff(f, u)-w*J*diff(f, J)+q*z*diff(f, w)/2
            +q*z*diff(f, z)/2+diff(f, t))


def plus(f):
    return r*u*diff(f, u)+r*z*(diff(f, w)-diff(f, z))/2+diff(f, t)


# These operators are used only on expressions involving their transported
# variable r (minus) or q (plus), with J used only for the minus family.
check(minus(r), q*z)
check(plus(q), r*z)
check(minus(mu), -z*mu)
check(minus(m), -2*mu*z**2)
check(minus(sqrt(u)*r), -q**2*sqrt(u)/2)
check(minus(sqrt(u)/J), sqrt(u)*r/(2*J))
check(minus(log(J/sqrt(u))), -r/2)
check(minus(log(mu*r**2)), z*(2*q/r-1))
check(minus(r), -q*minus(log(mu)))
check(mu*w, m-mu*z)
check(-u+J*(2/mu), u)
check(plus(log(u))*mu/2, m/2)
check(plus(q)*mu/2, mu*r*(r-q)/4)
check(plus(q*sqrt(u)), r**2*sqrt(u)/2)
check(plus(q*sqrt(u)), 8*plus(u**Rational(1, 4))**2)
print("Transport, flow labels and both square-root identities PASS")

h = exp(c*t)*u/(c*L)
A, B = -h*r, h*q
check(minus(h), c*h-B)
check(plus(h), c*h-A)
check(minus(A), c*A+B*(B-A)/(2*h))
check(plus(B), c*B+A*(A-B)/(2*h))
check(minus(log(mu)), (A+B)/(2*h))
check(c-minus(log(h))-minus(log(mu)), (B-A)/(2*h))
print("Rescaled amplitude and signed derivatives PASS")

a, b, H, xi, beta, M = symbols("a b H xi beta M", real=True)
K = M*exp(beta-xi)*(1+H**Rational(1, 4))
Kh = diff(K, H)
check(diff(K, xi), -K)
check(K-2*H*Kh, M*exp(beta-xi)*(1+H**Rational(1, 4)/2))
out = c*b+a*(a-b)/(2*H)-Kh*(c*H-a)-diff(K, xi)*2/mu
check(out.subs(b, K), c*(K-H*Kh)+a*(a-K+2*H*Kh)/(2*H)+2*K/mu)
weight = exp(-c*t/2)/sqrt(H)
D = weight*(K-a)
change = diff(D, t)+diff(D, H)*(c*H-b)+diff(D, a)*(c*a+b*(b-a)/(2*H))
check(change, weight*(Kh*(c*H-b)-c*K+b*(K-b)/(2*H)))
print("Contact, barrier and deficit identities PASS")
print(count, "exact identities verified")
