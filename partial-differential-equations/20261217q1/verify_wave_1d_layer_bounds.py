"""20261217q1, study 76. Symbolic identities and exact finite tests (SymPy)."""
from fractions import Fraction
import sympy as s


count = 0


def check(name, expr):
    global count
    value = s.factor(s.together(s.expand_power_base(expr, force=True)))
    if value != 0:
        raise AssertionError((name, value))
    print(name, "PASS")
    count += 1


u, h, m, H, nu = s.symbols("u h m H nu", positive=True)
p, w, Z, X, Zx, Xx = s.symbols("p w Z X Z_x X_x", real=True)
z = p/u
variables = (u, p, w, Z, X, h)


def deriv(f, rates):
    return sum(f.diff(x)*v for x, v in zip(variables, rates))


def dx(f):
    return deriv(f, (w, Z, X, Zx, Xx, 0))


def dt(f):
    return deriv(f, (p, u**2*X, Z, 2*u*w*X+u**2*Xx, Zx, 0))


Y = u**s.Rational(1, 4)
g = h/u
v = u/m
g1 = h/v
for sigma in (1, -1):
    def ray(f):
        return dt(f)-sigma*u*dx(f)-sigma*w*h*f.diff(h)

    def rev(f):
        return -H*ray(f)

    r = z+sigma*w
    other = z-sigma*w
    R1 = H*r
    P1 = s.sqrt(v)*R1
    R = u*r
    S = u*other
    prefix = f"family {sigma:+d} "
    check(prefix+"Riccati", ray(r)-r**2/8+2*(z-r/4)**2)
    check(prefix+"fourth root", ray(s.sqrt(u)*r)+8*ray(Y)**2)
    check(prefix+"log density", ray(g)/g+z)
    check(prefix+"density loss", ray(g*r)+2*g*z**2)
    check(prefix+"log r", ray(r)/r-z+2*z**2/r)
    check(prefix+"backward energy", rev(P1)-8*rev(v**s.Rational(1, 4))**2)
    check(prefix+"backward weight", rev(g1)/g1+rev(v)/(2*v)-R1/2)
    check(prefix+"backward loss", rev(g1*R1)-2*g1*(H*z)**2)
    check(prefix+"spacetime change of variables", 2*g1*(H*z)**2/H-2*m*H*h*z**2/u)
    check(prefix+"velocity barrier", ray(R)-(R-S)*S/(2*u))
    check(prefix+"endpoint flux",
          (dt(u**nu)+sigma*u*dx(u**nu))/nu-u**nu*z-sigma*u**nu*w)

b, d, l = s.symbols("b d l")
check("logarithmic loss cancellation",
      (d+b)**2-b*(2*(d+b)+l)/2-d**2+b*(l/2-d))
check("weighted moving section",
      dt(z*u**(nu-1))-dx(u**nu*w)+u**(nu-1)*(nu*w**2+(2-nu)*z**2))
energy = Z**2+u**2*X**2
check("second derivative balance", dt(energy)-dx(2*u**2*Z*X)-2*u*p*X**2)
for sign in (1, -1):
    check(f"outward flux {sign:+d}", u*energy+sign*2*u**2*Z*X-u*(Z+sign*u*X)**2)

delta, speed, y = s.symbols("delta speed y", positive=True)
length = delta**2/speed
duration = delta/speed
check("PDE scaling", duration**2/delta-length**2/delta**3)
check("entrance norm squared", length/speed**2-delta**2/speed**3)
scaled = (delta**2*Z/speed**2)**2+y*(delta**3*X/speed**2)**2
check("cancellation in (24)", speed**3/delta**2*scaled/length-(Z**2+y*delta**2*X**2))
check("integrable return weight", s.integrate(1/s.sqrt(y), (y, 0, 1))-2)

# Exact arithmetic on sample sequences. The analytic induction for arbitrary
# K and input and the existence of admissible subtriangles are in the paper.
for K in (1, 2, 5, 12, 35):
    # b_j = 2^(j/2) H_j, normalized to b_j <= 1 for the K initial indices.
    values = [Fraction(1) for _ in range(K)]
    for step in range(1, 8*K+1):
        values.append(max(values[-K:])/2)
        if values[-1]**K * 2**step > 1:
            raise AssertionError(("geometric bound (18)", K, step))
    check(f"geometric recurrence K={K}", values[-1]-Fraction(1, 256))
print(count, "exact checks passed")
