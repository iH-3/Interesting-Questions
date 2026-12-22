#!/usr/bin/env python3
"""20261217q1, note 99. Verify algebra only. Run with Python 3 and SymPy."""
from sympy import Rational as Q, diff, simplify, sqrt, symbols

count = 0

def same(a, b):
    global count
    error = simplify(a-b)
    if error != 0:
        raise AssertionError((a, b, error))
    count += 1

# u_x=w, u_t=u*l, u_xx=X, u_xt=Y. The PDE fixes l_t.
u, w, l, X, Y, f, g, h, beta = symbols("u w l X Y f g h beta", real=True)
variables = (u, w, l, f, g)
def along(F, increments):
    return sum(diff(F, v)*a for v, a in zip(variables, increments))

def dt(F):
    return along(F, (u*l, Y, u*X-l*l, g, h))

def dx(F):
    return along(F, (w, X, (Y-l*w)/u, 0, 0))

def ray(F, sign):
    return dt(F) + sign*u*dx(F)

V, W, Z = f*u, f*w, f*l+g
c = 2*f*l*l-h
same(dt(V), u*Z)
same(dx(V)+beta*dt(V)/u, W+beta*Z)
for e in (1, -1):
    same(ray(w-e*l, e), l*(w+e*l))
    same(ray(W-e*Z, e), (w-e*l)*Z+e*c)
same(dt(W)-u*dx(Z), w*Z)
same(dt(Z)-u*dx(W)+c, l*Z)
# Tangency dZ/dxi=0 on the stationary part.
station = {g: -f*l, Y: l*w-beta*(u*f*X-c)/f}
same((dx(Z)+beta*dt(Z)/u).subs(station), 0)
same((dx(W)+beta*dt(W)/u).subs(station),
     (1-beta**2)*f*X+beta**2*c/u)
same((Y+u*X).subs(station).subs({f: 1, h: 0, l: 0}), u*(1-beta)*X)
print("Spatial curve and stationary derivatives PASS")

p = 3+2*sqrt(2)
q = symbols("q")
r = l+w
same(ray(r, -1), -r*r+3*r*w-2*w*w)
same(ray(r, -1)+r*(l-w)/2, -(l-w)**2/2)
same(3*p-1, 2*sqrt(2)*p)
same(q*ray(r, -1)-r*w, -q*r**2+(3*q-1)*r*w-2*q*w**2)
same(p*ray(r, -1)-r*w, -2*p*(w-r/sqrt(2))**2)
same((3*q-1)**2-8*q**2, (q-p)*(q-3+2*sqrt(2)))
same(dx(u**2*w)-dt(u*l), 2*u*w*w)
print("Characteristic density and cone flux PASS")

a, R, S, scale, v0 = symbols("a R S scale v0", positive=True)
same((v0*scale**2/scale)/v0, scale)  # d g' divided by v gamma'
same(v0*scale**2/v0, scale**2)        # d' divided by v'
same(1-Q(2, 5), Q(3, 5))
same(2*(1-Q(1, 5))-1, Q(3, 5))
assert Q(3, 5) > Q(1, 2) and p > 5
# R = z+w0-1/a, S = z-w0-1/a on the negative ray.
Rp = -((R+S)/2+1/a)*(S+1/a)+a**(-2)
same(sqrt(a)*Rp+R/(2*sqrt(a)),
     -3*S/(2*sqrt(a))-sqrt(a)*S*(R+S)/2)
same(diff(10*a**Q(1, 10), a), a**(Q(3, 5)-Q(3, 2)))
same(2*(1+beta)-(1-beta**2), (1+beta)**2)
same((p+4)-2, p+2)
print("Rescaling, removal of the singular term and summation powers PASS")
print(count, "exact symbolic equalities verified")
