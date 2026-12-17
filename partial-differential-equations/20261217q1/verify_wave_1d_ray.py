"""Exact rational checks for sections 16, 19, 22 and 26 of wave_1d_ray.pdf.

Run with Python 3.8+ and the standard library. Verifies the listed polynomial
and scalar inequalities. The PDE and asymptotic arguments are in the paper.
"""
from fractions import Fraction as F
from math import comb, factorial


def check(ok, note):
    if not ok:
        raise ArithmeticError(note)


def bernstein(fn, degree):
    """Recover Bernstein coefficients by interpolation on the rational grid."""
    n = degree
    def row(x):
        return [comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)]
    a = [row(F(k,n)) + [fn(F(k,n))] for k in range(n+1)]
    for i in range(n+1):
        pivot = next(k for k in range(i,n+1) if a[k][i])
        a[i],a[pivot] = a[pivot],a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for k in range(n+1):
            if k != i:
                a[k] = [v-a[k][i]*w for v,w in zip(a[k],a[i])]
    result = [r[-1] for r in a]
    for k in range(n+1):
        x = F(2*k+1,2*n+2)
        check(sum(b*c for b,c in zip(result,row(x))) == fn(x),
              'independent interpolation check')
    return result


def exp_bounds(x, n=40):
    terms = [x**j/factorial(j) for j in range(n+2)]
    check(0 < x < n+2,'exponential range')
    lo = sum(terms[:-1])
    return lo,lo+terms[-1]/(1-x/F(n+2))


def check_fall():
    p = [F(v,10000) for v in (7501,7529,-8632,4073,632,-1695,582)]
    def value(x):
        return sum(v*x**j for j,v in enumerate(p))
    def residual(x):
        y = value(x)
        dy = sum(j*p[j]*x**(j-1) for j in range(1,len(p)))
        return (1+x)**2*dy-F(3,4)*(1+x-x*y)*(1+x-2*x*y)
    mx = max(bernstein(value,6))
    mn = min(bernstein(residual,14))
    check(p[0]>F(3,4) and mx==F(999,1000) and mn==F(309,560000),
          'section 16')
    print('Section 16. Maximum and minimum Bernstein coefficients:',mx,mn)


def check_time():
    v0,u,w=F(1,7),F('2.332'),F('2.583')
    c1,c2=F('1.47'),F('1.89')
    check(7*c1 < exp_bounds(u)[0] and 7*c2 < exp_bounds(w)[0], 'logarithms')
    check(c2/c1 == F(9,7) < exp_bounds(F('.252'))[0], 'logarithmic ratio')
    check(exp_bounds(F(1))[1] < 7*c1 and F(2,13)*u < F('.36'),'small x')
    r0=(1+v0/2)/(1-v0/2)
    d0=(1-v0/2)**-2
    check(r0==F(15,13) and v0*d0==F(28,169)
          and 8*v0*d0/(7*r0)==F(32,195),'continuous matching')
    def line(s):
        return 1-r0*s/8
    def test(s):
        q = line(s)**7
        return F(3,4)*q-(u-s)*(F(2,13)*q+F(32,195)*(1-q))
    minima = []
    for i in range(8):
        minima.append(min(bernstein(lambda y:test(u*(i+y)/8),8)))
    check(min(minima)>F(1,4000),'section 19, intermediate x')
    print('Section 19. Minimum on eight pieces:',min(minima),'> 1/4000')
    check(line(w)>0 and r0+F(32,195)*(line(w)**-7-1)<F('5.28'),
          'gradient bound')
    check(v0*d0*line(w)**-8/c2 < F('3.65'), 'second derivative bound')
    check(F('.252')*F('5.28') < F(4,3),'second crossing, first term')
    check((c2-c1)**2*F('3.65')*c2/c1**2 < F(4,3)**2,'second crossing, second term')
    print('Section 19. All logarithm and second crossing bounds verified.')


def check_energy():
    check(exp_bounds(F(1,3))[1]<F(7,5),'energy exponential factor')
    check(F(41,100)**2>F(1,6) and F(109,100)**2>F(7,6),'energy roots')
    check(3*F(7,5)*(F(41,100)+F(8,3)*F(109,100))<14,'section 22')
    check(exp_bounds(F(8))[1]<3000,'narrow strip exponential')
    delta = F(1500,10**8)
    check(F(9,2)*delta*31<F(1,8) and 10*delta<1,'section 26')
    print('Sections 22 and 26. Energy and strip constants verified.')


if __name__ == '__main__':
    check_fall()
    check_time()
    check_energy()
    print('All rational checks passed.')
