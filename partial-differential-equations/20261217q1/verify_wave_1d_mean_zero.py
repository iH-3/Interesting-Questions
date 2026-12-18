#!/usr/bin/env python3
"""Finite checks for 20261217q1, manuscript 37 (Python 3.9+, SymPy).

No sampling here tests smoothness. The projection lemma, the smallness
argument, the choice of constants in Lemma 3 and the limits are analytic.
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


y, s, t, x = S.symbols("y s t x", real=True)
r, h, u0, lam, eps, L = S.symbols("r h u0 lam eps L", positive=True)
f = S.Function("F")(y, s)
p, q = f.diff(s), f.diff(y)
speed = -p/q


def moving(expr):
    return expr.diff(s)+speed*expr.diff(y)


exact(moving(f), "moving zero")
exact(moving(p*q)-q*f.diff(s, 2)+(p**2/q)*f.diff(y, 2), "mixed cancellation")
exact(moving(S.atan(p*q))*(1+(p*q)**2)-moving(p*q), "angle equation")
a, b, c, d = S.symbols("a b c d", real=True)
beta = a+b*s
z = -(c+d*s)/beta
exact(S.diff(s/(a*beta), s)-1/beta**2, "reciprocal square")
exact(-z.diff(s)*beta**2-(a*d-b*c), "affine determinant")
exact((beta*z).diff(s, 2), "affine intercept")
for initial in (-7, -1, 1, 7):
    for final in (-5, -2, 2, 5):
        if initial*final > 0:
            line = initial+(final-initial)*s
            exact(line*s/(initial*line)-s/initial, "intercept, both signs")
print("OK  moving zero, product cancellation, angle and affine primitive")

# The integration by parts in (5) holds for both choices of kernel.
phi = S.Function("phi")(x)
u = S.Function("u")(x)
for w in (phi, -phi.diff(x)):
    v = u.diff(x)-b
    exact((w*u**2*v).diff(x)-w*u**2*u.diff(x, 2)
          -(w.diff(x)*u**2+2*w*u*b)*v-2*w*u*v**2, "kernel derivative")
R = h*u0/lam
exact(lam**2*(R/u0)**2/h-h, "variance scale")
exact(lam**2*R**2/u0**3-h**2/u0, "PDE scale")
D = r/lam
rho = eps/lam
exact(D**(-Q(1, 2))*rho-eps/S.sqrt(lam*r), "projection coefficient")
exact(D**Q(3, 2)*lam**2*rho/r**2-eps/S.sqrt(lam*r), "linear error")
exact(D*lam**2*rho**2/r-eps**2/lam, "quadratic error")
exact((D*lam)**2/D-D*lam**2, "short restriction")
exact(5*Q(1, 2)-4+Q(3, 2), "terminal extrapolation")
exact((1+4+5)*Q(1, 20)-Q(1, 2), "affine fit threshold")
# Averages over a subinterval and over an interval twice as long.
for n in range(1, 13):
    data = [(-1)**i*(3*i+2) for i in range(2*n)]
    inner, outer = S.Rational(sum(data[:n]), n), S.Rational(sum(data), 2*n)
    vi = sum((t-inner)**2 for t in data[:n])/n
    vo = sum((t-outer)**2 for t in data)/(2*n)
    exact(2*vo-vi-(inner-outer)**2-sum((t-outer)**2 for t in data[n:])/n,
          "nested variance identity")
print("OK  kernel identities, scaling, short windows and nested variances")

# Model the geometric counting with rational times.  Gaps are at least h_i/5.
# Test the greedy grouping independently of any PDE or smallness assumption.
def greedy(indices, step):
    out = []
    for i in indices:
        if not out or i-out[-1][0] > step:
            out.append([i])
        else:
            out[-1].append(i)
    for group in out:
        require(max(group)-min(group) <= step, "index diameter")
    if indices:
        require(len(out) <= 1+(indices[-1]-indices[0])/step, "group count")


def check_family(widths):
    starts = [F(0)]
    for i, width in enumerate(widths[:-1]):
        starts.append(starts[-1]+F(width, 5)+F(i % 3, 13))
    for top in (1, 2, 4, 8):
        indices = [i for i, width in enumerate(widths) if top < 2*width <= 2*top]
        for i, j in zip(indices, indices[1:]):
            require(starts[j]-starts[i] > F(top, 10), "gap")
        # The maximum overlap of the closed intervals is attained at a start.
        for j in indices:
            cross = [i for i in indices if starts[i] <= starts[j] <= starts[i]+widths[i]]
            require(len(cross) <= 11, "overlap")
        for cut in (F(3, 7), F(8, 5)):
            inside = [i for i in indices if starts[i]+widths[i] <= cut]
            require(not inside or top < 2*cut, "length class cutoff")
        for step in (F(1, 3), F(1), F(9, 4), F(7)):
            greedy(indices, step)


families = 0
for word in product((1, 2, 3, 5), repeat=6):
    check_family(word)
    families += 1
for n in (11, 19, 32, 64):
    check_family([3]*n)
    families += 1
require(11*F(1, 10) > 1, "twelve starts cannot fit")
for j in range(1, 25):
    exact(sum(L/2**i for i in range(j))-2*L*(1-Q(1, 2)**j), "length sum")
print(f"OK  {families} interval families, overlaps, cuts and index packing")

P, Z, N = S.symbols("P Z N", positive=True)
theta = S.symbols("theta", nonnegative=True)
mixed = h*N**(-2*theta/3)*P**Q(1, 3)*Z**Q(2, 3)
exact(mixed**Q(3, 2)-h*Z*S.sqrt(h*P)*N**(-theta), "moving aperture product")
exact(((5-a)/2)-(5-2*a)-(3*a-5)/2, "gain in Z exponent")
for ps, pz, ls, lz, aperture in (
        (Q(7, 4), Q(13, 8), 1, 1, 0),
        (Q(7, 4), Q(13, 8), 0, Q(3, 2), 0),
        (2, Q(3, 2), -1, 2, 0),
        (Q(7, 4), Q(7, 4), 1, 1, Q(1, 8)),
        (2, 2, -1, 1, Q(1, 2))):
    exact(1-2*aperture+ps+2*pz-6, "critical polynomial power")
    require(ps < 2 or ls <= -1, "S contribution")
    require(pz < 2 or lz <= 1, "Z contribution")
    require(ls+2*lz <= 3, "log term")
for r_inv in (Q(1), Q(3, 4), Q(2, 3), Q(1, 2), Q(1, 3), Q(1, 8), Q(0)):
    threshold = 2-max(1-r_inv, Q(2, 3)-r_inv/3)
    exact(threshold-(Q(4, 3)+r_inv/3 if r_inv > Q(1, 2) else 1+r_inv),
          "mixed norm breakpoint")
    if 0 < r_inv < 1:
        require(threshold > 1+2*r_inv/3, "gain in interior")
print("OK  moving aperture, polynomial and logarithmic powers, mixed norms")

# Check the two spatial integrations by parts in (21) as a flux derivative.
W = u.diff(x)
V = W-b
A = u**2
flux = phi*V*A*W.diff(x)-phi.diff(x)*A*V**2/2
exact((phi*V*(A*W.diff(x)).diff(x)+phi*A*W.diff(x)**2
       -(phi.diff(x)*A).diff(x)*V**2/2)-flux.diff(x), "variance flux")
# Test the backward primitive against monomials and weights with jumps.
v = S.symbols("v", real=True)
for j in range(5):
    source = v**j
    moment = 2*S.integrate((t-v)*source, (v, 0, t))
    for k in range(3):
        weight = t**k
        for lo, hi in ((0, 1), (Q(1, 4), Q(1, 2)), (Q(2, 3), 1)):
            left = S.integrate(weight*moment, (t, lo, hi))
            prior = 2*S.integrate((t-v)*weight, (t, lo, hi))
            active = 2*S.integrate((t-v)*weight, (t, v, hi))
            exact(left-S.integrate(source*prior, (v, 0, lo))
                  -S.integrate(source*active, (v, lo, hi)), "backward primitive")
print("OK  signed variance flux and time weights with jumps")
print(f"PASS  {families} interval families and {count} exact checks (SymPy {S.__version__})")
