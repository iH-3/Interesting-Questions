"""20261217q1, study 96. Piecewise linear comparison on 50 nested levels.
Python 3 standard library. All states are integers in units of 10**(-12).
Ratios are bounded with integer division and the indicated strict direction.
"""
from fractions import Fraction as Q


def check(test, where):
    if not test:
        raise ArithmeticError(where)


M = 10**12
A = 100867 * M // 100000
C = 30202 * M // 10000
STEP = 500
dr = M // STEP


def blocked(r, p, length):
    # x^2 + d*x + e, with e=C^2/2.  z = (t-b)/(2*t*b+d*(t+b)+2*e).
    b, t = C-p, r-C
    if t <= b:
        return False
    d = M + 3*C//2
    den = 2*t*b + d*(t+b) + C*C
    z = (t-b)*M*M//den
    y = (d*d-2*C*C)*z*z//(M**3)
    # 2*z*(1 + y/3 + y^2/5) is rounded down.
    return 2*z*(15*M*M+5*M*y+3*y*y) > length*15*M*M


def step(r, p, length):
    # Whole rectangle: r to R, l to p, length to h.
    R, l, h = r+dr, p-dr, length+dr//40
    check(l+r > 0 and p <= M and h*3 < M, (r, p, length))
    # For nonnegative w: 2R_rate >= 2r - r^2/4 (r <= 2C/3)
    # or 2r + (C-r)*(C-2r) (r >= 2C/3), minimized on the box.
    if 3*r < 2*C:
        den = 2*r*M - r*r//4
    else:
        den = 2*r*M+(C-r)*(C-2*r)
    n = max(0, -2*l*M, A*A+(A-2*M)*l)
    den1 = 2*M*M-h*max(0, 2*M+p+A)
    check(min(den, den1) > 0, "positive branch")
    speed = 2*n*M**3//(den*den1)+1

    # For negative w: numerator decreases in P on P<=1.
    b = C-l
    t = max(C-p, r-C)
    n = max(0, b*b-l*b-2*l*M)
    den = 2*r*M+t*(r+t)
    den1 = 2*M*M-h*max(0, 2*M+p)
    check(min(den, den1) > 0, "negative branch")
    speed = max(speed, 2*n*M**3//(den*den1)+1)
    # Round the fall and the growth per step upwards, strictly.
    fall = speed//STEP+1

    # Upper bound on lambda, then on L' using t >= r-C if r>=C.
    if 2*r < 4*M+C:
        num, den = M, 8*M-R
    else:
        num, den = (2*R-C-2*M)*M, 2*r*M+(r-C)*(2*r-C)
    e = 2*r-C-2*M if r >= C else 0
    rise = h*num*4*M*M//(den*(4*M*M+h*e)*STEP)+1
    check(0 < fall < dr and 0 < rise < dr//40, (r, p, fall, rise))
    return R, p-fall, length+rise


def run():
    check(M % (40*STEP) == 0 and M % 10**10 == 0, "grid")
    check(2*A*M > (2*A-C)*(A-C) and A > M and C > 3*M, "entrance")
    check(4*(16*M*M+C*C)*3 > (8*M+3*C)**2, "length for v>=0")
    total = count = 0
    stops = []
    for i in range(50, 100):
        a = i*M//100
        x = a-3*M//5
        y = max(x, 0)
        length = (555*M//100000 + 35*x//1000
                  + 3*y*y//(100*M) + 12*y**3//(100*M*M))
        # Height increment g(a)-g(a+0.01), g(a)=1-a*(a+1)/2.
        total += length*(2*i+101)
        p, r = a, M+a
        while not blocked(r, p, length):
            check(r < 18*M, ("not excluded", i, r, p, length))
            r, p, length = step(r, p, length)
            count += 1
        stops.append(Q(r, M))
    check(total > (A-M)*20000, "integrated gain")
    print("Nested levels", len(stops), "verified affine pieces", count)
    print("Smallest and largest stopping r:", min(stops), max(stops))
    print("Integrated gain >=", Q(total, 20000*M), ">", Q(A-M, M))
    print("Single-return lower bound", Q(C, 2*M), "PASS")


if __name__ == "__main__":
    run()
