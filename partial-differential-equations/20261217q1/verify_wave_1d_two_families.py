"""Study 87. Exact rational checks, no floating-point operations or packages."""
from fractions import Fraction as Q
from functools import lru_cache

K, M, H = Q('0.3'), Q('0.101'), Q(4)
cut = Q('0.6')
D = Q('0.723')
if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def rhs(z, w):
    return z - (z+w)*w/2


def f(t):
    x = t-cut
    if x <= 0:
        return Q('.39') + K*t
    return Q('.57') + Q('.27')*x/(1+Q('.85')*x)


def slope(t, second):
    if not second:
        return K
    return Q('.27')/(1+Q('.85')*(t-cut))**2


@lru_cache(None)
def lower_exp(x):
    # caller only needs nonnegative arguments
    assert x >= 0
    a = Q(1)
    for n in range(16, 0, -1):
        a = 1+x*a/n
    return a


def cells(a, b, l, r, second, depth=0):
    # h in [a,b], w in [l,r]. Discard values forbidden by the upper bounds.
    r = min(r, f(b)+2*K, M+2*K+D*b)
    if r < l:
        return 0, depth
    E = max(Q('.49')*a,
            (1-K+l)*a-D*b*b/2,
            (1-K-K*K/4)*a+(l+K*K/4)*(1-1/lower_exp(a)))
    # 0 <= w <= 1.41 < 2, so rhs increases with z, decreases with w.
    L = rhs(f(a), r) + slope(b, second)*(lower_exp(E)-1)
    if L > Q('0.0001'):
        return 1, depth
    assert depth < 36, (a,b,l,r,L)
    if b-a >= r-l:
        boxes = [(a,(a+b)/2,l,r), ((a+b)/2,b,l,r)]
    else:
        boxes = [(a,b,l,(l+r)/2), (a,b,(l+r)/2,r)]
    results = [cells(*box,second,depth+1) for box in boxes]
    return sum(i for i,j in results), max(j for i,j in results)


def opposite():
    v = Q('.4')
    dt = Q(1,1000)
    for j in range(4000):
        p = f((j+1)*dt)
        rate = rhs(v,p)
        assert rate > 0
        t = v+dt*rate
        v = Q((10**9*t.numerator)//t.denominator,10**9)
    assert v > f(H)+2*K
    return v


if __name__ == '__main__':
    assert rhs(M,M-2*K)>0 and rhs(M,Q('.4'))>0
    assert (1+3*K)**2/4-2*K*K < D
    assert f(H)<Q('.81')
    for a,b,second in [(Q(0),cut,False),(cut,H,True)]:
        print("barrier",a,b,"leaves, depth",cells(a,b,Q(0),Q('1.41'),second))
    print("opposite lower bound",opposite(),"upper bound",f(H)+2*K)
    print("PASS")
