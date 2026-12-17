"""Exact rational comparison certificate for the 4/5 bound in wave_1d_trace.tex.
Runs under Python 3 with the standard library. No floating point operations.
"""
from fractions import Fraction as F

N = 2048
SCALE = 10**10
A, B, C = F(18, 25), F(16, 25), F(64, 125)
G = C + A * B

def above(x):
    return F((SCALE * x.numerator) // x.denominator + 1, SCALE)

def majorants(l, r, m, q):
    p = A*q
    d = 1-r*(1-l)*p
    if d <= 0:
        raise ArithmeticError("nonpositive comparison denominator")
    f = (G*q*q + (max(2*(1-l),2*r-1)*p + max(0,r*m-3/r))*m)/d
    return f, r*m*q, d

def certify():
    if not A*A > C:
        raise ArithmeticError("slope")
    m, q = above(B), above(F(1))
    mind = F(1)
    attempts = 0
    for i in range(N):
        l, r = F(i, N), F(i+1, N)
        a, b = m, q
        for j in range(50):
            f, g, d = majorants(l, r, a, b)
            if N*(a-m) > f and N*(b-q) > g:
                break
            a = max(a, above(m+f/N))
            b = max(b, above(q+g/N))
        else:
            raise ArithmeticError("failed to build segment", i)
        attempts = max(attempts, j+1)
        mind = min(mind, d)
        m, q = a, b
        if (i+1) % (N//4) == 0:
            print("node", i+1, "M =", m, "Q =", q)
    print("least denominator =", mind, "maximum iterations =", attempts)
    if not (m < 27 and q < 10 and mind > F(7,10)):
        raise ArithmeticError("terminal bounds")
    print("All 2048 rational comparisons passed.")

if __name__ == "__main__":
    certify()
