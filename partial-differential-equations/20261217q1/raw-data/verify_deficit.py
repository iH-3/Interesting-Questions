"""Exact rational checks for deficit.tex. Coefficients in ascending order."""
from fractions import Fraction as Q


def add(*polys):
    out = [Q(0)] * max(map(len, polys))
    for p in polys:
        for j, a in enumerate(p):
            out[j] += a
    return out


def scale(p, c):
    return [a * c for a in p]


def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def integral(p):
    return [Q(0)] + [Q(a)/(j+1) for j, a in enumerate(p)]


def H(p):
    p2 = mul(p, p)
    return add(scale(p2, Q(1, 4)), scale(mul(p2, p), Q(-1, 48)),
               scale(mul(p2, p2), Q(-1, 64)))


d = [0, Q(1, 2), Q(-1, 16), Q(-1, 16)]
gap = add([0, Q(1, 2), Q(3, 16)], scale(d, -1),
          scale(integral(d), -1), scale(integral(integral(d)), -1))
assert gap == [0, 0, 0, 0, Q(1, 48), Q(1, 320)]
R = Q(14, 25)
assert sum(a*R**j for j, a in enumerate(d)) < Q(1, 4)
assert Q(1, 2) + R**2/4 * (Q(16, 15)-2*R/3) < R
w0 = [0, 1, Q(-1, 2)]
w1 = add(w0, integral(H(w0)))
w2 = add(w0, integral(H(w1)))
assert sum(w1) == Q(67, 126)
assert sum(w2) == Q(145875747416002513274770976579, 273238452898097251746211430400)
z = Q(5338, 10000)
assert sum(w2) > z
assert H([z])[0] - Q(1, 15) > Q(1, 10000)
print("Exact polynomial and lifespan checks passed.")
