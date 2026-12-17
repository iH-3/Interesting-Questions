"""Exact checks for section 5 and appendix A of wave_1d_transmission.tex.

Use Python 3.8+ and its standard library. This verifies the scalar comparison
certificate and the stated rational simplifications, not the PDE arguments.
"""
from fractions import Fraction as F
from math import comb


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def sine_upper(t):
    return t - t**3 / 6 + t**5 / 120


def cosine_lower(t):
    return 1 - t**2 / 2 + t**4 / 24 - t**6 / 720


def comparisons(s):
    t = F(57, 100) + s
    q = (6353 - 4302*s - 10273*s**2 + 9690*s**3 - 3984*s**4) / 10000
    derivative = (-4302 - 20546*s + 29070*s**2 - 15936*s**3) / 10000
    second = -derivative - q*q
    third = cosine_lower(t)*q - sine_upper(t)*(1-second)
    return q, second, third


def bernstein_coefficients(func, n):
    """Solve the Bernstein interpolation system at j/n over the rationals."""
    rows = []
    for j in range(n + 1):
        x = F(j, n)
        rows.append([comb(n, i) * x**i * (1-x)**(n-i)
                     for i in range(n + 1)] + [func(x)])
    for i in range(n + 1):
        pivot = next(k for k in range(i, n + 1) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for k in range(n + 1):
            if k != i:
                rows[k] = [a-rows[k][i]*b for a, b in zip(rows[k], rows[i])]
    coeff = [row[-1] for row in rows]
    # Reconstruct independently on a second grid.
    for j in range(n + 1):
        x = F(2*j+1, 2*n+2)
        value = sum(c * comb(n, i) * x**i * (1-x)**(n-i)
                    for i, c in enumerate(coeff))
        require(value == func(x), 'Bernstein reconstruction')
    return coeff


def check():
    left, mid, end = F(56, 100), F(57, 100), F(4, 3)
    for t, bound in [(left, 1+left), (mid, F(3, 2)), (end, F(0))]:
        require(cosine_lower(t) > bound*sine_upper(t), 'cotangent bound')
    upper = 1 + left + (mid-left)*(1 + F(8, 5)*(F(8, 5)-F(3, 2)))
    require(upper == F(15716, 10000) < F(8, 5), 'short step upper bound')
    require(upper*comparisons(F(0))[0] < 1, 'initial strict inequality')
    require(end-mid == F(229, 300), 'interval length')
    for i, (n, threshold) in enumerate([(4, F(4, 1000)), (8, F(26, 1000)),
                                         (13, F(12, 10000))]):
        minima = []
        for side in range(2):
            def func(x):
                return comparisons((end-mid)*(side+x)/2)[i]
            minima.append(min(bernstein_coefficients(func, n)))
        require(min(minima) > threshold, f'P{i+1} coefficient bound')
        print(f'P{i+1} degree {n}: both minima {minima[0]}, {minima[1]} > {threshold}')
    limit = F(19, 18) + F(4, 3)
    r = 1 - limit/8
    require(limit == F(43, 18) and r == F(101, 144), 'appendix cutoff')
    require(r**-8 < 18 and F(8, 7)*(r**-7-1) < 13, 'appendix constants')
    print('All rational checks passed.')


if __name__ == '__main__':
    check()
