#!/usr/bin/env python3
"""Finite checks for 20261217q1, manuscript 36 (Python 3.9+, SymPy).

The two ordered graphs in the tests are geometric examples only. They are
not numerical solutions. The PDE estimates and all limits are in the note.
"""
from fractions import Fraction as F
from itertools import product
import sympy as S

count = 0
Q = S.Rational


def require(test, label):
    if not test:
        raise AssertionError(label)


def exact(expr, label):
    global count
    expr = S.sympify(expr)
    require(not expr.has(S.Float) and S.simplify(expr) == 0, (label, expr))
    count += 1


# On each side interpolate (previous hit, next hit) linearly in radius.
# Inspect every intersection, including endpoints and constant segments.
center = (1, 6)
choices = ((0, 1), (1, 2), (2, 5), (5, 7), (6, 7), (0, 7))
radii = (F(1, 2), F(1), F(3, 2))
times = tuple(F(k, 4) for k in range(5, 24))


def intersections(path, t, sign):
    for i, (a, b) in enumerate(zip(path, path[1:])):
        for j in range(2):
            if min(a[j], b[j]) <= t <= max(a[j], b[j]):
                slope = sign*(b[j]-a[j])  # derivative with respect to x
                r = F(i) if slope == 0 else i+sign*(t-a[j])/slope
                yield r, j, sign, slope


def endpoints(path, r):
    # Extrema of both graphs on [0,r] in radial coordinates.
    k = int(r)
    nodes = list(path[:k+1])
    nodes.append(tuple(a+(r-k)*(b-a) for a, b in zip(path[k], path[k+1])))
    return max(v[0] for v in nodes), min(v[1] for v in nodes)


profiles = ties = switches = critical = signed = 0
for word in product(choices, repeat=4):
    paths = ((center, *word[:2]), (center, *word[2:]))
    bounds = {}
    for r in radii:
        (a, b), (c, d) = (endpoints(p, r) for p in paths)
        bounds[r] = max(a, c), min(b, d)
    trace, last = [], None
    for t in times:
        hits = [v for sign, p in zip((-1, 1), paths)
                for v in intersections(p, t, sign)]
        distance = min((v[0] for v in hits), default=F(2))
        trace.append(distance)
        for r, (a, b) in bounds.items():
            require((distance > r) == (a < t < b), (word, t, r))
        nearest = [v for v in hits if v[0] == distance < 2]
        if any(v[3] == 0 for v in nearest):
            critical += 1
        if not nearest or t.denominator == 1:
            continue
        sides = {v[2] for v in nearest}
        if len(sides) > 1:
            ties += 1
        elif last is not None and sides != last:
            switches += 1
        if len(sides) == 1:
            last = sides
        for r, j, sign, slope in nearest:
            velocity = F(sign, slope)
            require((velocity > 0) == (j == 0), (word, t, j, velocity))
            signed += 1
    peak = trace.index(max(trace))
    require(trace[:peak+1] == sorted(trace[:peak+1]), (word, "rising"))
    require(trace[peak:] == sorted(trace[peak:], reverse=True), (word, "falling"))
    variation = sum(abs(a-b) for a, b in zip(trace, trace[1:]))
    require(variation <= 2*max(trace), (word, "variation"))
    profiles += 1
require(ties and switches and critical, "missed geometric cases")
print(f"OK  {profiles} piecewise-linear profiles, {len(times)} times, "
      f"{len(radii)} radii, superlevel intervals and variation")
print(f"OK  {signed} branch signs, {ties} ties, {switches} side changes, "
      f"{critical} nearest horizontal segments")

h, r, M, B, z, L, t, a = S.symbols("h r M B z L t a", positive=True)
lam = 2*B
scale = h/(lam*r)
exact(scale*h**2-lam**2*scale**3*r**2, "wave equation scaling")
exact(lam**2*(scale*r)**2*z/h-h*z, "variance rescaling")
exact(S.sqrt(h*(B**2/h))/lam-Q(1, 2), "slope norm")
exact((M*scale).subs(r, L*h*M/B)-1/(2*L), "center upper bound")
exact((M*scale/2).subs(r, 2*L*h*M/B)-1/(8*L), "center lower bound")
j = S.symbols("j", integer=True, nonnegative=True)
exact(S.summation(S.Integer(2)**(-j), (j, 0, S.oo))-2, "outer radii")
# Linear extrapolation from 0 and 1/5 to 1.
u, v = S.symbols("u v", real=True)
linear = u+5*(v-u)*t
exact(linear.subs(t, 1)-(5*v-4*u), "extrapolation")
exact(5+4-9, "error factor")
require(9*Q(1, 20) < Q(3, 2)-1, "non-affinity")
exact(linear.subs({u: 1, v: Q(1, 2), t: 1})+Q(3, 2), "half height")
exact(Q(1, 25)-4*Q(1, 200)-Q(1, 50), "subinterval")
require(Q(1, 8) > Q(2, 64)+Q(1, 32), "no root near center")
require(Q(1, 50) > (Q(1, 2)+Q(1, 32))/1024, "opposite signs")
for side in (-1, 1):
    for branch in (-1, 1):
        slope = side*branch*a
        exact(side/slope-branch/a, "inverse graph derivative")
print("OK  PDE and projection scaling, affine bounds, root location and speed")

# A length class has gaps > a/2 and enlarged windows of length <= 5a.
require(11*Q(1, 2) > 5, "overlap bound")
for m in range(1, 129):
    full = max(0, m-2)//4
    exact(m-min(2, m)-4*full-(max(0, m-2) % 4), "groups of four")
    require(m <= 4*full+5, "two end arcs and a remainder")
for j0 in range(1, 13):
    exact(sum(55*a*Q(1, 2)**i for i in range(j0))
          -110*a*(1-Q(1, 2)**j0), "length class sum")
alpha, q = S.symbols("alpha q", positive=True)
power = Q(5, 3)+alpha
exceptional = (Q(1, 3)+power)*Q(3, 7)
exact(Q(1, 2)-Q(1, 3)*Q(3, 2), "single level lower bound")
exact(2*(1+Q(1, 6))-Q(7, 3), "Cauchy and Jensen")
exact(Q(7, 3)-Q(1, 3)-2, "log loss for incoming roots")
exact(power/2-Q(5, 6)-alpha/2, "large X count")
exact(1-exceptional-(1-3*alpha)/7, "repetitions on a graph")
example = Q(7, 4)-Q(5, 3)
exact(example-Q(1, 12), "example threshold")
exact(1-exceptional.subs(alpha, example)-Q(3, 28), "example graph exponent")
exact(power+Q(1, 3)-2-alpha, "time measure")
exact(Q(5, 3)+Q(1, 3)-2, "quadratic criterion")
exact(-Q(7, 3)+Q(4, 3)+1, "dyadic harmonic endpoint")
exact((q-1)-q+1, "logarithmic criterion")
# Substitute N of order tau^(-1/alpha) log(1/tau)^(-q/alpha).
exact((-1/alpha)*(-alpha)-1, "inverse power")
exact((-q/alpha)*(-alpha)-q, "inverse logarithm")
exact(1/example-12, "log slope exponent")
exact((-Q(1, 3))*(-3)-1, "tail inversion power")
exact((-1)*(-3)-3, "tail inversion log")
exact(-Q(1, 3)-Q(2, 3)+1, "moment density")
print("OK  interval counts, harmonic endpoint, graph repetitions and tail powers")
print(f"PASS  {profiles} geometric tests and {count} exact checks (SymPy {S.__version__})")
