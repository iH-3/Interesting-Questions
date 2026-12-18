#!/usr/bin/env python3
"""Finite checks for 20261217q1, manuscript 34. Python 3.9+ and SymPy.
These calculations do not verify the PDE estimates or convergence arguments.
"""
from itertools import product, combinations
import sympy as s

count = 0


def exact(expr, name):
    global count
    if s.simplify(expr) != 0:
        raise AssertionError((name, expr))
    count += 1


def require(test, name):
    global count
    if not test:
        raise AssertionError(name)
    count += 1


R = s.Rational
x, t = s.symbols("x t", real=True)
u, v, cut = [s.Function(y)(t) for y in ("u", "v", "cut")]
du, dv = (s.diff(f, t) for f in (u, v))
# Pair two adjacent scales including the derivative of the cutoff.
exact(s.diff(cut**2*(u-v)*(du+dv), t) - cut**2*(du**2-dv**2)
      - 2*cut*s.diff(cut, t)*(u-v)*(du+dv)
      - cut**2*(u-v)*s.diff(du+dv, t), "adjacent scale identity")
for g in (1+t, t**2, t**3):
    ext = 3*g.subs(t, -t)-2*g.subs(t, -2*t)
    for i in (0, 1):
        exact(s.diff(g-ext, t, i).subs(t, 0), "matching at reflection")
phi = 15*(1-x**2)**2/16
for i, kernel in enumerate((phi, 7*x*phi)):
    for j in (0, 1):
        exact(s.integrate(kernel*x**j, (x, -1, 1))-int(i == j), "reproduction")
    for endpoint in (-1, 1):
        exact(kernel.subs(x, endpoint), "boundary")
m, d, r, h, L, D, B, q, Z = s.symbols("m d r h L D B q Z", positive=True)
exact((h/r)*h**2-(h/r)**3*r**2, "w normalization")
exact((d*m/r)**2*r**2/m**3-d**2/m, "local normalization")
exact((d*m/r)**2*(r/m)**2/d-d, "variance normalization")
exact((L*m)*(D/m)-L*D, "layer amplitude")
exact((d*m)**2*(D/(m*s.sqrt(d)))**2-d*D**2, "temporal rescaling")
exact(s.summation(s.Integer(2)**(-x), (x, 1, s.oo))-1, "outer tail")
print("OK  projection, reflection, pairing, amplitude and time scales")

eps = (Z/(1+q))**R(1, 4)
exact(s.sqrt(Z)/eps-(Z*(1+q))**R(1, 4), "local small parameter")
exact(q*eps**2/s.sqrt(Z*(1+q))-q/(1+q), "local slope term")
exact(B*(B**(-R(1, 2)))**2-1, "critical slab")
exact(B*(B**(-R(1, 2)))**R(3, 2)-B**R(1, 4), "slope mass")
exact(s.sqrt(B)*s.sqrt(B**(-R(1, 2)))-B**R(1, 4), "exceptional mass")
exact(s.sqrt(d)*s.sqrt(2)/(2*s.sqrt(d))-1/s.sqrt(2), "dyadic error ratio")
exact(d**R(3, 2)*s.sqrt(d)-d**2, "peak duration")
exact((Z*L**R(1, 3))**R(3, 2)-Z**R(3, 2)*s.sqrt(L), "absorption")
exact(s.integrate(x**2, (x, -1, 1))/2-R(1, 3), "affine L2")
# Kernel of the L2 projection onto time-affine functions on [0,1].
exact(s.integrate((1+3*(2*x-1)*(2*t-1))**2, (x, 0, 1))
      -1-3*(2*t-1)**2, "endpoint norm")
print("OK  small parameters, temporal slab and gap powers")


def pair_exists(indices, sides):
    return any(b-a >= 2 and sa == sb
               for (a, sa), (b, sb) in combinations(zip(indices, sides), 2))


# A gap of at least two may be replaced by 2 or 3 according to parity.
cases = 0
for gaps in product((1, 2, 3), repeat=3):
    indices = [0]
    for gap in gaps:
        indices.append(indices[-1]+gap)
    for sign0, orientation in product((-1, 1), repeat=2):
        for pivot in range(5):
            sides = [sign0*(-1)**idx*orientation*(1 if i < pivot else -1)
                     for i, idx in enumerate(indices)]
            require(pair_exists(indices, sides), "four intervals, one switch")
            cases += 1
# If a single sample is in the exceptional slab, omit just that sample.
for deleted in range(4):
    for sign0, left, right in product((-1, 1), repeat=3):
        ids = [i for i in range(4) if i != deleted]
        signs = [sign0*(-1)**i*(left if i < deleted else right) for i in ids]
        require(pair_exists(ids, signs), "one sample omitted")
        cases += 1
print(f"OK  {cases} choices of temporal parities and orientations")

# Every finite word checks records including ties, large jumps and nonmonotone peaks.
# A smaller exponent means a larger peak. Only full groups of four are used.
words = 0
for word in product((0, 1, 2, 5), repeat=7):
    records = [i for i, val in enumerate(word) if val == min(word[i:])]
    ok = all(word[j] == min(word[i+1:]) for i, j in zip(records, records[1:]))
    ok &= all(word[j]-word[i] <= word[i+1]-word[i]
              for i, j in zip(records, records[1:]))
    require(ok, "successor of a record")
    words += 1
for m0 in range(0, 80):
    q0 = m0//4
    require(max(0, m0-3) <= 4*q0 <= m0, "incomplete group")
print(f"OK  {words} finite amplitude words, ties, skipped levels and remainders")

p = s.symbols("p", real=True)
alpha = (3*p+1)/7
exact(R(7, 3)*alpha-p-R(1, 3), "counting power")
exact(1-alpha-3*(2-p)/7, "logarithmic drop")
exact(2*(1+R(1, 6))-R(7, 3), "convexity power")
exact(alpha.subs(p, R(7, 4))-R(25, 28), "example")
exact(alpha.subs(p, 2)-1, "quadratic threshold")
exact(1-alpha.subs(p, R(7, 4))-R(3, 28), "example drop")
print("OK  series and record gap exponents")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
