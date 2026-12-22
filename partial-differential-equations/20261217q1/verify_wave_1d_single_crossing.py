"""20261217q1, study 95. Outward-rounded integer intervals on closed cells.
Only the Python 3 standard library is needed. No floating-point tests.
"""
from fractions import Fraction as Q

UNIT = 10**12


def require(ok, obj):
    if not ok:
        raise ArithmeticError(obj)


class Box:
    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi
        require(isinstance(lo, int) and isinstance(hi, int) and lo <= hi,
                (lo, hi))

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        y = val(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-val(y))

    def __rsub__(self, y):
        return val(y) + (-self)

    def __mul__(self, y):
        y = val(y)
        t = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Box(min(t)//UNIT, -((-max(t))//UNIT))

    __rmul__ = __mul__

    def __truediv__(self, n):
        require(isinstance(n, int) and n > 0, n)
        return Box(self.lo//n, -((-self.hi)//n))


def val(x):
    if isinstance(x, Box):
        return x
    y = Q(x)*UNIT
    require(y.denominator == 1, x)
    return Box(y.numerator, y.numerator)


def hull(a, b):
    return Box(val(a).lo, val(b).hi)


def high(*args):
    return Box(max(val(x).lo for x in args), max(val(x).hi for x in args))


def low(a, b):
    return -high(-val(a), -val(b))


K = val("1.50201")
end = val("8.2")
cuts = ("1.8", "2", "5", "6.4", "8.2")


def F(p, q):
    return p-(p+q)*q/2


def barriers(i, x):
    t = x-val("1.8")
    r = x-2
    if i == 0:
        P, D = val(".8")-val(".30")*t, val(".30")
    elif i < 3:
        P = val(".74")-val(".165")*r-val(".012")*r*r
        D = val(".165")+val(".024")*r
    else:
        P, D = -val(".21832")-val(".255")*(x-val("6.4")), val(".255")
    if i < 2:
        L = val(".00625")*(1+val(".23")*t+val(".04")*t*t)
        dL = val(".00625")*(val(".23")+val(".08")*t)
    else:
        L, dL = val(".01341")+val(".0036")*(x-5), val(".0036")
    return P, D, L, dL  # D = -P'


def seed():
    a = val("1.00175")
    require((K-val("1.502")).lo > 0, "slope")
    require(F(a, a-2*K).lo > 0 and F(a, val(".8")).lo > 0, "entry")
    for p in (val(".8"), val("-1.8")):
        require((F(val(1), p)-val(".28")).lo >= 0, "speed")
    require((val(".28")*val(".00625")-a+1).lo >= 0, "width")
    for i in range(1, 4):
        x = val(cuts[i])
        for j in (0, 2):
            err = barriers(i, x)[j]-barriers(i-1, x)[j]
            require(err.lo == err.hi == 0, (i, j))
    print("Entry, initial width and continuity at three knots PASS")


def cell(i, x, y, final):
    if (x+y-2*K).lo > 0 or (x+y+2*K).hi < 0:
        return True
    P, D, L, dL = barriers(i, x)
    V = low(y, 0)
    B = high(0, -F(y, -x), -F(y, P))
    U = y+L*B
    H = high(V, P-2*K)
    if (U-H).hi < 0:
        return True
    if final:
        return False
    R = -F(-x, y)
    M = L*high(0, 1+(P+U)/2)
    N = L*high(0, (x-V)/2-1)
    if min((R-1).lo, (1-M).lo, (dL*R-N).lo) <= 0:
        return False
    gain = D*R*(1-M)
    return (F(P, H)+gain).lo > 0 and (F(P, U)+gain).lo > 0


def cover(i, final=False):
    # Boxes cover x in a closed polynomial piece and all -12 <= y <= 2.
    xx = end if final else hull(cuts[i], cuts[i+1])
    stack = [(xx, hull(-12, 2), 0)]
    leaves = depth = 0
    while stack:
        x, y, k = stack.pop()
        if cell(i, x, y, final):
            leaves += 1
            depth = max(depth, k)
            continue
        split_x = x.hi-x.lo > y.hi-y.lo
        z = x if split_x else y
        mid = (z.lo+z.hi)//2
        require(z.lo < mid < z.hi and k < 72, (x.lo, x.hi, y.lo, y.hi))
        for half in (Box(z.lo, mid), Box(mid, z.hi)):
            stack.append((half, y, k+1) if split_x else (x, half, k+1))
    print("final" if final else "piece "+str(i+1), "leaves", leaves, "depth", depth)


if __name__ == "__main__":
    seed()
    for idx in range(4):
        cover(idx)
    cover(3, True)
    print("All differential comparisons and endpoint exclusion PASS")
