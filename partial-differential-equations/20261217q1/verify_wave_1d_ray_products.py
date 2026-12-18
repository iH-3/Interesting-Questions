#!/usr/bin/env python3
"""20261217q1, note 50. Python 3.9+ and SymPy. No random sampling.
The analytical convergence statements are proved in the manuscript.
"""
from itertools import product, groupby
from functools import lru_cache
import sympy as S

Q, root = S.Rational, S.sqrt
a, b = root(6)/3, root(3)/3
kap = 5-2*root(6)
count = 0


def check(ok, msg):
    global count
    if not bool(ok):
        raise AssertionError(msg)
    count += 1


def zero(t, msg):
    check(S.simplify(S.expand(t)) == 0, msg)


def matrices():
    J = S.Matrix([[0, 1], [-1, 0]])
    I = S.eye(2)
    for v in (1, -1):
        for block in (-a*I, v*b*J):
            c = a if block[0, 0] else b
            for z in block*block.T-c**2*I:
                zero(z, "turn normalization")
        for z in v*b*J*(-v*b*J)-b**2*I:
            zero(z, "pair of turns")
    zero(a*a+b*b-1, "unit covariance")
    zero((1-a)/(1+a)-kap, "lower constant")
    t = S.symbols("t", positive=True)
    rho = (t+1/t)/(2*root(2))
    zero(rho.subs(t, 1/root(3))-a, "shortening")
    zero(rho.subs(t, root(3))-a, "lengthening")
    for x in (root(2)+1, root(2)-1):
        zero(rho.subs(t, x)-1, "endpoint")
    c, cp, h, norm = S.symbols("c cp h norm", positive=True)
    cross = ((cp-3*c)*norm/(2*root(2)))
    zero(2*root(2)*c*norm + 2*cross - (cp+c)*norm/root(2),
         "same-direction inner product")
    zero(((c+cp)/root(2)/(2*root(c*cp))).subs(cp, c/t**2)-rho, "correlation")
    # First tilt the start measure by exp(L1), then invert the first map.
    z, y = S.symbols("z y", real=True)
    def logmgf(r, s):
        return -r/2+(a-Q(1, 2))*s+(r*r+s*s-2*a*r*s)/2
    zero(logmgf(1-z, y) - (z*z+y*y+2*a*z*y-z-y)/2, "change of sample")
    zero(logmgf(z, z)-(z*z-z)*(1-a), "two straight steps")
    # The identity holds in an arbitrary pair of endpoint coordinates.
    h0, k0, k1, z0 = S.symbols("h0 k0 k1 z0")
    tau = h0-h
    zero(h0*z0-k0-tau*(z0+(k1-k0)/tau)-(h*z0-k1), "endpoint mass")
    w, Y, c0, P, R = S.symbols("w Y c0 P R", positive=True)
    ell = 2/w**2
    u = Y**2/(2*ell)
    zero(Y/w/ell/root(u)-1, "scaled time")
    zero(root(u)*ell*root(c0)*(P+R)/Y-root(c0)*(P+R)/w, "scaled slope")
    zero((S.pi/root(2*c))**2*2*c-S.pi**2, "complete arc energy")
    zero((S.pi/w)**2*(w**2/2)-S.pi**2/2, "single step variance")


def arithmetic():
    check(2*a/(1-a)**2 < 49, "separated blocks")
    check(kap+(1+2*a/(1+a))*(Q(1, 100)+Q(1, 1000)) < Q(13, 100),
          "mostly straight, m >= 1000")
    check(2-3*Q(11, 1000)-49*Q(1, 100) > Q(147, 100), "mostly alternating")
    # Machin formula. The alternating series bounds are rational.
    def atan_bounds(q):
        terms = [(-1)**i*Q(1, (2*i+1)*q**(2*i+1)) for i in range(6)]
        return sum(terms), sum(terms[:-1])
    lo, hi = atan_bounds(5)
    L, H = atan_bounds(239)
    check((16*lo-4*H)**2 > Q(49, 5), "lower pi squared")
    check((16*hi-4*L)**2 < 10, "upper pi squared")
    for v, c in ((Q(65, 100), 1), (Q(36, 5), Q(5, 2))):
        check((v/2-c)**2/(2*v) > Q(8, 100), "probability exponent")
    # log(100/99) < 1/99 and log(99) < 4.7.
    check(sum(Q(47, 10)**j/S.factorial(j) for j in range(13)) > 99, "log bound")
    check(Q(1, 99)+Q(47, 1000) < Q(6, 100), "count exponent")


# All remaining quantities are pairs (p,q) meaning p+q*sqrt(6).
# A common denominator 3**m is cleared for every word of length m.
def add(u, v):
    return (u[0]+v[0], u[1]+v[1])


def mul(u, v):
    return (u[0]*v[0]+6*u[1]*v[1], u[0]*v[1]+u[1]*v[0])


def scale(k, u):
    return (k*u[0], k*u[1])


def sign(u):
    p, q = u
    if p*q < 0:
        return (1 if p > 0 else -1)*(1 if p*p > 6*q*q else -1)
    return int(p+q > 0)-int(p+q < 0)


@lru_cache(None)
def same(m, r, pairs=0):
    # 3**m * (-sqrt(6)/3)**r * (1/3)**pairs.
    v = 6**(r//2)*3**(m-r-pairs)
    return (0, -v) if r % 2 else (v, 0)


@lru_cache(None)
def weight(n):
    # 3**(n-1) * w_n, and 3**(n-1) * g_n.
    W, G = (0, 0), (0, 0)
    for j in range(n):
        val = same(n-1, j)
        W = add(W, val)
        G = add(G, scale((2 if j else 1)*(n-j), val))
    return W, G


def by_runs(word):
    m = len(word)
    runs = [len(list(seq)) for _, seq in groupby(word)]
    total = (0, 0)
    for i, ni in enumerate(runs):
        W, G = weight(ni)
        total = add(total, scale(3**(m+1-ni), G))
        for j in range(i+2, len(runs), 2):
            nj = runs[j]
            other = weight(nj)[0]
            internal = sum(n-1 for n in runs[i+1:j])
            v = same(m+2-ni-nj, internal, (j-i)//2)
            total = add(total, scale(2, mul(v, mul(W, other))))
    return total


def word_test(word):
    m = len(word)
    total = (m*3**m, 0)
    for i in range(m):
        # Multiply the actual two-dimensional rotations using integer
        # quarter turns plus the numbers of straight and switching steps.
        direction = (1, 0)
        k = 0
        for j in range(i+1, m):
            old = word[j-1]
            if word[j] != old:
                direction = (old*direction[1], -old*direction[0])
                k += 1
            check(direction[0] == 1-k % 2, "projection of rotations")
            if direction[0]:
                total = add(total, scale(2, same(m, j-i-k, k//2)))
    check(total == by_runs(word), "run identity")
    check(sign(add(total, scale(-m*3**m, (5, -2)))) > 0, "uniform lower bound")
    high = m*3**m+2*sum((m-2*j)*3**(m-j) for j in range(1, (m+1)//2))
    gap = sign(add((high, 0), scale(-1, total)))
    alternating = all(x != y for x, y in zip(word, word[1:]))
    check(gap == (0 if alternating else 1), "exact maximum and equality")
    if m == 3 and alternating:
        check(total == (99, 0), "three alternating steps")


if __name__ == "__main__":
    for group in (matrices, arithmetic):
        start = count
        group()
        print("%s: %d exact checks" % (group.__name__, count-start))
    words = 0
    for m in range(1, 13):
        for word in product((-1, 1), repeat=m):
            word_test(word)
            words += 1
    print("words: %d (all sign strings of length 1 through 12)" % words)
    print("PASS: %d exact checks. Analytic arguments are in note 50." % count)
