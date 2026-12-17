"""Exact finite algebra checks for 20261217q1, paper 18.

Python 3.9+ and SymPy. No floating-point or PDE simulation is used.
"""
from math import lcm
from sympy import (I, Matrix, Rational, conjugate, cos, diff, expand,
                   factor, integrate, isprime, pi, primitive_root, simplify,
                   sin, sqrt, symbols, trigsimp)


def zero(label, expr):
    if simplify(trigsimp(expr)) != 0:
        raise AssertionError((label, expr))


# Sections 4, 19, 20. z stands for exp(i theta), c and cb are
# independent formal variables for a coefficient and its conjugate.
z, c, cb, v, vb = symbols("z c cb v vb", nonzero=True)
d = sqrt(2)
def mode(c, cb, z):
    return -d*c/z - I*cb*z


def bar_mode(c, cb, z):
    return -d*cb*z + I*c/z


out = Matrix([[-d/z, I*z], [-I/z, -d*z]]) * Matrix([c, -cb])
zero("first family", out[0]-mode(c, cb, z))
zero("second family", out[1]+bar_mode(c, cb, z))
energy = expand(mode(c, cb, z)*bar_mode(c, cb, z))
zero("new energy mean", energy.coeff(z, 0)-3*c*cb)
zero("new energy harmonic", energy.coeff(z, 2)-I*d*cb**2)
for m in (2, 3):
    g = expand(mode(c, cb, z)**m*bar_mode(v, vb, z**m))
    zero("upper harmonic", g.coeff(z, 2*m)-(-I)**m*(-d)*cb**m*vb)
    zero("lower harmonic", g.coeff(z, -2*m)-(-d)**m*I*c**m*v)
    # Products divide out the common formal factor c**m*v.
    high = simplify(g.coeff(z, 2*m)/(cb**m*vb))
    low = simplify(g.coeff(z, -2*m)/(c**m*v))
    assert simplify(high*conjugate(high)-low*conjugate(low)) == 2-2**m != 0
print("Sections 4, 19, 20. Transfer, energy mean and highest harmonics verified.")

# Sections 20-23. Test the full 13 by 17 grid over a finite field.
# A nonzero reduced minor certifies a nonzero algebraic minor over C.
def grid_check():
    order = lcm(8, 13, 17)
    p = order+1
    while not isprime(p):
        p += order
    gen = int(primitive_root(p))
    def root(k):
        return pow(gen, (p-1)//k, p)
    ii = root(4)
    assert p == 12377
    dd = (root(8) + pow(root(8), -1, p)) % p
    assert (ii*ii+1) % p == 0 and (dd*dd-2) % p == 0
    rows = [[] for _ in range(8)]
    def pair(angles):
        a = b = 1
        for t in angles:
            ti = pow(t, -1, p)
            a, b = (-dd*a*ti-ii*b*t) % p, (-dd*b*t+ii*a*ti) % p
        return a, b
    for r in range(13):
        for s in range(17):
            angles = [pow(root(13), r, p), pow(root(17), s, p)]
            for j in range(3):
                a, b = pair(angles[:j])
                rows[j].append((a*b) % p)
                for m in (2, 3):
                    x, y = pair([pow(t, m, p) for t in angles[:j]])
                    if m == 2 and j:
                        rows[2+j].append((a*a*y-b*b*x)*pow(2*ii, -1, p) % p)
                    if m == 3:
                        rows[5+j].append((a**3*y+b**3*x)*pow(2, -1, p) % p)
    for j in range(3):
        assert (sum(rows[j])-13*17*3**j) % p == 0
    def rank(data):
        work = [r[:] for r in data]
        num = 0
        for col in range(len(work[0])):
            pivot = next((k for k in range(num, len(work)) if work[k][col]), None)
            if pivot is None:
                continue
            work[num], work[pivot] = work[pivot], work[num]
            inv = pow(work[num][col], -1, p)
            for k in range(num+1, len(work)):
                rat = work[k][col]*inv % p
                work[k] = [(a-rat*b) % p for a, b in zip(work[k], work[num])]
            num += 1
        return num
    ranks = [rank(rows[:3]), rank(rows[3:5]), rank(rows[5:])]
    assert ranks == [3, 2, 3]
    print(f"Section 20. N=3, 13 x 17 grid, prime {p}, ranks {ranks}.")


if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
grid_check()

# Section 23. Constant Laurent terms are the circular moments.
a = symbols("a", real=True)
c1, c2, c3 = symbols("c1 c2 c3")
def real_mode(n, val):
    return (val*z**n + conjugate(val)/z**n)/2


def variation(m, freq, direction):
    return expand(m*freq**(m-1)*direction).coeff(z, 0)


def two_families(m, h, k):
    first = a*real_mode(1, c1)
    second = -a*real_mode(1, conjugate(c1))
    return variation(m, first, h)+variation(m, second, k)


val = two_families(3, real_mode(2, -I*c2), real_mode(2, I*conjugate(c2)))
z2 = c1**2 * conjugate(c2)
zero("third cumulant", val+Rational(3, 2)*a**2*(z2-conjugate(z2))/(2*I))
val = two_families(4, real_mode(3, c3), -real_mode(3, conjugate(c3)))
z3 = c1**3 * conjugate(c3)
zero("fourth cumulant", val-a**3*(z3+conjugate(z3))/2)
for m, n in [(2, 2), (2, 3), (3, 3)]:
    zero("lower cumulant", variation(m, real_mode(1, c1), real_mode(n, c2)))
zero("variance derivative", two_families(2, real_mode(1, c1),
     -real_mode(1, conjugate(c1)))-2*a*c1*conjugate(c1))
print("Section 23. Three diagonal moment blocks and the vanishing blocks verified.")

# Sections 25-26. Integrate the three response kernels.
x, t = symbols("x t", real=True)
zero("cubic response", 3*integrate(sin(t)**2*sin(t-x), (t, x, pi))
     -(1+cos(x))**2)
def response(weights, powers, end):
    return Matrix([[simplify(integrate(w*k, (x, 0, end))) for k in powers]
                   for w in weights])


L1 = response([-cos(x)*(1-sin(x)), cos(x)*sin(x)], [1, x**2/2], pi/2)
L = response([-sin(x)*(1+cos(x)), -sin(x)*cos(x), -sin(x)*(1+cos(x))**2],
             [1, x, x**2/2], pi)
dets = [factor(H.det()) for H in (L1, L, L[:2, :2])]
for actual, expected in zip(dets, [(pi**2-12)/32, 2*pi/27, -pi/2]):
    zero("response determinant", actual-expected)
zero("quadratic coefficient", L.inv()[2, 2]+Rational(27, 4))
print("Sections 25-26. Response determinants (initial, later, leading minor):",
      *dets, sep="  ")

# Check exact interval timing and the action used to lift the phases.
w = symbols("w", positive=True)
Y = sin(w*t)/w
zero("duration", integrate(Y, (t, 0, pi/w))-2/w**2)
zero("action", integrate(Y**3, (t, 0, pi/w))-4/(3*w**4))
zero("speed", -2*diff(Y, t).subs(t, pi/w)-2)
tau = (1-cos(w*t))/w**2
zero("parabolic arc", Y**2-(2*tau-w**2*tau**2))
for j in range(2, 51):
    prev, now = (2-Rational(1, 3)**k for k in (j-2, j-1))
    assert now-prev == 2*Rational(1, 3)**(j-1)
print("Sections 2, 10, 34. Pulse shape, time, speed and action verified.")
