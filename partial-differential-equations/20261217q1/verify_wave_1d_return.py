"""Exact local identities in wave_1d_return.tex. Requires SymPy.

The tests operate on formal derivatives at a point, with u > 0 and
u_tt = u**2 * u_xx. They do not check any global PDE assertion.
"""
from sympy import Rational, diff, factor, symbols

u = symbols("u", positive=True)
p, w, m, n, v, vx, h = symbols("p w m n v vx h")
# p = u_t, w = u_x, m = u_xt, n = u_xx, v = v(x), h = flow Jacobian.


def dx(expr):
    return (diff(expr, u)*w + diff(expr, p)*m
            + diff(expr, w)*n + diff(expr, v)*vx)


def dt(expr):
    return diff(expr, u)*p + diff(expr, p)*u**2*n + diff(expr, w)*m


def ray(expr, sign):
    return dt(expr) + sign*u*dx(expr) + sign*w*h*diff(expr, h)


def check(name, expr):
    remainder = factor(expr)
    if remainder != 0:
        raise AssertionError((name, remainder))


z = p/u
Y = u**Rational(1, 4)
check("balance", dt(z) - dx(u*w) + z**2 + w**2)
for s in (-1, 1):
    r, other = z + s*w, z - s*w
    check("Riccati", ray(r, -s) - r**2/8 + (other+r/2)**2/2)
    check("fourth root", ray(Y**2*r, -s) + 8*ray(Y, -s)**2)
    check("flow Jacobian", ray(h*r/u, -s) + 2*h*z**2/u)
    check("fan", ray(Y**2/h, s) - Y**2*other/(2*h))
    b = (v-p)/u
    check("barrier", ray(b+s*w, s) - b*(b-s*w-v/u) - s*vx)
print("Sections 4, 5, 20 and 26. Both characteristic directions verified.")

R, S = p + u*w, p - u*w
for k, loss in enumerate((2*u*w**2, 2*p*u*w**2, 4*u**3*w**4), 1):
    density = (R**k + S**k)/2
    flux = u*(R**k - S**k)/2
    check("balance law", dt(density) - dx(flux) + loss)
    check("left boundary", u*density + flux - u*R**k)
    check("right boundary", u*density - flux - u*S**k)
print("Sections 27 and 28. Fluxes and boundary signs verified for k = 1, 2, 3.")

# r = x-a, z = log(r), U = r H. Here hz denotes a z derivative.
r, H, Hz, Hzz = symbols("r H Hz Hzz")
Ux = diff(r*H, r) + diff(r*H, H)*Hz/r
Uxx = diff(Ux, r) + (diff(Ux, H)*Hz + diff(Ux, Hz)*Hzz)/r
check("logarithmic variable", (r*H)**2*Uxx/r - H**2*(Hzz+Hz))
hz, hzz, V, Vz, Vzz = symbols("hz hzz V Vz Vzz")
q, qz = h*Vz, hz*Vz + h*Vzz
total = h*(hzz*V + 2*hz*Vz + h*Vzz + hz*V + h*Vz)
check("factor system", total - h*qz - (hz+h)*q - h*(hzz+hz)*V)
print("Sections 30 and 31. Logarithmic change of variables and factor system verified.")
