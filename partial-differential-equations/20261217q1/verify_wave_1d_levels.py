#!/usr/bin/env python3
"""Finite identities in 20261217q1 manuscript 31. Python 3.9+ and SymPy.
The PDE arguments, selection of windows and limiting assertions are in
the paper. These exact calculations do not prove those assertions.
"""
import sympy as s

R = s.Rational
count = 0


def check(expr, msg):
    global count
    if s.simplify(expr) != 0:
        raise AssertionError((msg, expr))
    count += 1


def positive(expr, msg):
    global count
    if s.simplify(expr).is_positive is not True:
        raise AssertionError((msg, expr))
    count += 1


# The centered variance and nested spatial averages (pp. 3-5).
x, r = s.symbols("x r", positive=True)
u0, u1, u2, u3 = s.symbols("u0 u1 u2 u3", real=True)
U = u0 + u1*x + u2*x**2 + u3*x**3
W = s.diff(U, x)


def avg(f, radius):
    return s.integrate(f, (x, -radius, radius))/(2*radius)


b = avg(W, r)
v = avg((W-b)**2, r)
check(b-(U.subs(x, r)-U.subs(x, -r))/(2*r), "secant formula")
check(b-u1-u3*r**2, "mean slope")
check(v-4*u2**2*r**2/3-4*u3**2*r**4/5, "variance of the derivative")
check(v-avg(W**2, r)+b**2, "orthogonal subtraction")
check(2*v-(b-b.subs(r, r/2))**2-8*u2**2*r**2/3
      -R(83, 80)*u3**2*r**4, "dyadic means and Cauchy bound")
for p0, beta0 in [(1, R(1, 2)), (2, R(3, 4)), (3, R(5, 6)), (4, R(7, 8))]:
    check(1-R(1, 2*p0)-beta0, "Holder exponent")
print("OK  secants, centered variance, adjacent means and Holder exponents")

# Secant at the two amplitude levels and extrapolation to five units.
z = s.symbols("z", real=True)
line = 1-z/2
other = 1-3*z/2
check(line.subs(z, 1)-R(1, 2), "positive half level")
check(other.subs(z, 1)+R(1, 2), "negative half level")
check(line.subs(z, 5)+R(3, 2), "extrapolation")
check(other.subs(z, 5)+R(13, 2), "other extrapolation")
check(line.subs(z, 2), "terminal intercept")
check(other.subs(z, R(2, 3)), "other intercept")
check(line.subs(z, R(3, 2))-R(1, 4), "quarter level")
check(line.subs(z, R(5, 2))+R(1, 4), "other quarter level")
check((abs(line.subs(z, 5))-1)/(1+4+5)-R(1, 20), "relative error")
positive(R(3, 4)-(R(3, 2)-1), "geometric contraction margin")
check(1-R(1, 5)-R(4, 5), "discarded-level contraction")
print("OK  last and first half levels, interpolation and contraction margins")

# At comparable lengths, starts are >a/2 apart within a length 5a.
check(5/R(1, 2)+1-11, "overlap bound")
for j in range(1, 13):
    check(sum(R(1, 2)**i for i in range(j))-2*(1-R(1, 2)**j),
          "length classes")
check(2*11*2*2-88, "counting constant")
t, m, F, budget = s.symbols("t m F budget", positive=True)
check(22*(2*t/m)*F/budget*(2*budget*m)-88*t*F, "clearing denominators")
print("OK  overlap, dyadic length classes and counting constant")

# Common set of times and the interval with no center zero (pp. 10-11).
check(128*2/R(2**28)-R(1, 2**20), "center term")
positive(R(1, 2**16)-3*R(1, 2**20), "total error margin")
positive(1-R(1, 2**20)-R(1, 2), "affine maximum")
positive(R(1, 2)-R(1, 256)-R(1, 4), "slope of affine approximant")
check(2*R(1, 256)/R(1, 4)-R(1, 32), "time near its root")
check(R(1, 2**16)/R(1, 512)-R(1, 128), "Markov exception")
positive(R(1, 10)-R(1, 32)-R(1, 128)-R(1, 20), "common good times")
check(5*R(1, 20)-R(1, 4), "fraction of the first half interval")
check((R(3, 4)-R(1, 4))/5-R(1, 10), "core interval fraction")
positive(6-4-s.sqrt(2), "simultaneous radius estimate")
print("OK  annulus error, time fractions and location on a zero graph")

beta, sigma, q, j, N = s.symbols("beta sigma q j N", positive=True)
nu = sigma/(beta*(beta-sigma))
check(beta*(1/beta)-1, "index threshold")
check(2-(2-beta)-beta, "critical variance exponent")
check(1-beta + beta-1, "logarithm in graph criterion")
check((1-q)/(q-1)+1, "inverse tail power")
check(s.diff(j**(1-q)/(q-1), j)+j**(-q), "integral comparison")
check((beta-sigma)*nu*beta-sigma, "integral criterion")
check(nu.subs({beta:R(1, 2), sigma:R(1, 4)})-2, "7/4 example")
check((2-sigma)+sigma-2, "exceptional count")
for b0, crit, logpow in [(R(1, 2), R(3, 2), R(1, 2)), (1, 1, 0)]:
    check(2-b0-crit, "critical powers")
    check(1-b0-logpow, "polynomial graph growth")
    check(s.simplify(N**2/(N**crit*N**b0))-1, "block normalization")
print("OK  series powers, inversion of the tail and graph growth thresholds")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
