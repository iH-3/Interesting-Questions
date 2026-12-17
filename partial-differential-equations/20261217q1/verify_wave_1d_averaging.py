"""Rational enclosures for the second limiting pulse (Theorem E).

Run with Python 3.8+. Only integer arithmetic is used in the proof.
All intervals are closed. Endpoints are rounded outwards to multiples
of 10**-32. V(x) = 2/(1+cosh(sqrt(2)*x)) + 1/(1+cos(x)).
"""
from math import factorial

SCALE = 10**32
ORDER = 8


class I:
    def __init__(self, lo, hi=None, raw=False):
        if hi is None:
            hi = lo
        assert type(lo) is int and type(hi) is int and lo <= hi
        self.lo = lo if raw else lo*SCALE
        self.hi = hi if raw else hi*SCALE

    def __add__(self, other):
        b = interval(other)
        return I(self.lo+b.lo, self.hi+b.hi, True)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo, True)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        b = interval(other)
        q = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(q)//SCALE, -((-max(q))//SCALE), True)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            assert other > 0
            return I(self.lo//other, -((-self.hi)//other), True)
        assert other.lo > 0
        z = SCALE**2
        return self * I(z//other.hi, -((-z)//other.lo), True)

    def inside(self, lo, hi, denominator=1):
        return lo*SCALE < self.lo*denominator and self.hi*denominator < hi*SCALE

    def show(self, digits=8):
        u = 10**digits
        def fmt(n):
            return str(n//u) + '.' + str(n % u).zfill(digits)
        assert self.lo > 0
        return '['+fmt(self.lo*u//SCALE)+', '+fmt(-((-self.hi*u)//SCALE))+']'


def interval(b):
    return b if isinstance(b, I) else I(b)


def potential(x):
    # f = cos(x) or cosh(sqrt(2)*x), f'' = k*f.
    assert 0 <= x.lo <= x.hi <= 3*SCALE
    powers = [I(1)]
    for _ in range(52):
        powers.append(powers[-1]*x)
    v = [I(0)]*ORDER
    for k, numerator in [(-1, 1), (2, 2)]:
        # l=0,...,26. For both f and f' the first omitted absolute
        # term is bounded by 2**27*3**(54-j)/(54-j)! (j=0,1).
        # Each later term decreases by at least a factor of two.
        f = []
        for j in (0, 1):
            assert 2*2**27*3**(54-j)*10**28 < factorial(54-j)
            terms = (k**l * powers[2*l-j] / factorial(2*l-j)
                     for l in range(j, 27))
            f.append(sum(terms) + I(-1, 1)/10**28)
        for l in range(2, ORDER):
            f.append(k*f[l-2]/(l*(l-1)))
        # Normalized derivatives of numerator/(1+f).
        denom = 1 + f[0]
        g = [I(numerator)/denom]
        for l in range(1, ORDER):
            g.append(-sum(f[j]*g[l-j] for j in range(1, l+1))/denom)
        v = [a+b for a, b in zip(v, g)]
    return v


def derivatives(v, y, p):
    # Taylor coefficients of Y and Y'. Y'' = -V*Y, V depends on x only.
    yy, pp = [y], [p]
    for i in range(ORDER):
        yy.append(pp[i]/(i+1))
        pp.append(-sum(v[j]*yy[i-j] for j in range(i+1))/(i+1))
    return yy, pp


def horner(coeffs, remainder, dx):
    value = remainder
    for c in reversed(coeffs):
        value = c + value*dx
    return value


def step(x, dx, y, p, area):
    whole = I(0, dx.hi, True)
    v = potential(x+whole)
    # Bootstrap |Y|, |Y'| < 2 through the next step by first exit.
    bound = I(-2, 2)
    assert (y+whole*bound).inside(-2, 2)
    assert (p-whole*v[0]*bound).inside(-2, 2)
    yb, pb = derivatives(v, bound, bound)
    yc, pc = derivatives(potential(x), y, p)
    def evaluate(z):
        return (horner(yc[:-1], yb[-1], z),
                horner(pc[:-1], pb[-1], z),
                horner([area]+[yc[l]/(l+1) for l in range(ORDER-1)],
                       yb[ORDER-1]/ORDER, z))
    return evaluate(dx), evaluate(whole)


def verify():
    x, y, p, area = I(0), I(0), I(1)/2, I(0)
    # 259 coarse steps to 2.59, then 634 steps of length 10^-5.
    for count, den in ((259, 100), (634, 100000)):
        dx = I(1)/den
        for _ in range(count):
            (yn, pn, an), (yw, pw, aw) = step(x, dx, y, p, area)
            if yn.hi < 0:
                assert y.lo > 0 and pw.hi < 0
                root = x + I(0, dx.hi, True)
                speed = -2*pw
                assert root.inside(25963, 25964, 10000)
                assert aw.inside(7253, 7254, 10000)
                assert speed.inside(13082, 13084, 10000)
                print("First positive root", root.show())
                print("D", aw.show())
                print("b", speed.show())
                print("All earlier steps are positive after departure.")
                return
            assert yn.lo > 0
            # A whole-step positive enclosure or monotonicity and
            # the two endpoint signs exclude an earlier zero.
            assert yw.lo > 0 or pw.lo > 0 or pw.hi < 0
            x, y, p, area = x+dx, yn, pn, an
    raise AssertionError("root not bracketed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O: assertions perform the checks.")
    verify()
