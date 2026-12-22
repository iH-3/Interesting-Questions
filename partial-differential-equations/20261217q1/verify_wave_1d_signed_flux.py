"""20261217q1, study 92: exact algebra and a rational certificate for (8).
The flow, graph, compactness and bounded variation arguments are in the text.
"""
from fractions import Fraction as Q
import sympy as S


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def zero(value):
    check(S.cancel(value) == 0, value)


def signed_flux():
    u, a, w, b, h = S.symbols("u u_t u_x u_xx u_tx")
    def dt(f):
        return f.diff(u)*a + f.diff(a)*u**2*b + f.diff(w)*h
    def dx(f):
        return f.diff(u)*w + f.diff(a)*h + f.diff(w)*b
    for sign in (-1, 1):
        p = a-sign*u*w
        zero(dt(p)+sign*u*dx(p)+sign*w*(a+sign*u*w))
    # In each sector choose the active squares before differentiating.
    for sw in (-1, 1):
        d = sw*u*w
        for sa in (-1, 1):
            for mixed in (True, False):
                transfer = sw*w*(d-sa*a)*(3*d+sa*a)/2 if mixed else 0
                for nu in (-1, 1):
                    parts = {}
                    for sign in (-1, 1):
                        active = (-sign*sw == nu) if mixed else (sa == nu)
                        parts[sign] = (a-sign*u*w)**2 if active else S.Integer(0)
                    e = (parts[1]+parts[-1])/2
                    j = u*(parts[1]-parts[-1])/2
                    source = -2*u*a*w**2 if sa == nu else 0
                    zero(dt(e)+dx(j)-source+nu*transfer)
                    for sign in (-1, 1):
                        zero(j-sign*u*e+sign*u*parts[-sign])
    print("Signed balances (4), both moving fluxes and graph-layer signs PASS")


def angular_algebra():
    B, p, t = S.symbols("B p t")
    # Model along a fixed physical family in logarithmic time.
    F = p-p*p-3*B*p-2*B*B
    zero((1+p+2*B)*p+F-(2-B)*p+2*B**2)
    x = S.symbols("x")
    for sign in (-1, 1):
        z, v = sign*x, 1-x
        D = z*z+(3*B-1)*z*v+2*B**2*v*v
        W = z*z+v*v
        L = (2-11*B/4)*z*z + (1-2*B**2)*z*v + (1+B/4)*v*v
        y = p+1+B/4+(p/(1+p*p)+v*v*t)*F
        zero(W*y.subs(p,z/v)-L+t*W*D)
        zero(S.diff(z/v, x)*v*v-sign)
    print("Projective change of variables (7)-(8) PASS")


def constants():
    # log(25/2) = 2 atanh(23/27). All omitted terms are positive.
    a = Q(23, 27)
    check(2*sum(a**(2*i+1)/(2*i+1) for i in range(32)) > Q(2525, 1000),
          "first logarithm")
    check(Q(1, 101) > Q(99, 10000), "lower bound for log(101/100)")
    L = Q(134, 100)*Q(2525, 1000) + Q(99, 10000)
    check(L == Q(33934, 10000) and (Q(3, 4)-Q(7, 4000))*L > Q(2538, 1000),
          "strict gain in (6)")
    check(Q(923, 1000)**1000 < Q(34, 1000), "geometric convolution")
    print("Logarithms, Jacobian exponent 999/1000 and flux convolution PASS")


N, M = 8192, 100000


def nonnegative(a, b, c):
    """Require a B^2 + b B + c >= 0 on [-1901/1000,1901/1000]."""
    if a * 1901**2 - abs(b) * 1901 * 1000 + c * 1000**2 < 0:
        return False
    return a <= 0 or abs(b) * 1000 >= 2 * 1901 * a or 4*a*c >= b*b


def product(i, sign):
    # u=sign*x, v=1-x. Cell endpoints have denominator N.
    # Quadratic Bernstein coefficients of N0, D, W=u^2+v^2
    # scaled respectively by 8*N^2, 2*N^2, 2*N^2.
    # The entries of each vector are in ascending B-degree.
    A, D, W = [], [], []
    for l, r in ((i,i),(i,i+1),(i+1,i+1)):
        uu, uv, vv = 2*l*r, sign*(l*(N-r)+r*(N-l)), 2*(N-l)*(N-r)
        A.append((8*uu+4*uv+4*vv, -11*uu+vv, -8*uv))
        D.append((uu-uv, 3*uv, 2*vv))
        W.append(uu+vv)
    # Degree-four coefficients of M*N0 and W*D multiplied by
    # 8*N^4*binom(4,k). Elevate the first factor by N0*1.
    bins = [1,2,1]
    out = []
    for k in range(5):
        left, right = [0]*3, [0]*3
        for j in range(max(0,k-2),min(k,2)+1):
            z = bins[j]*bins[k-j]
            for d in range(3):
                left[d] += z * N*N * M * A[j][d]
                right[d] += 2 * z * W[k-j] * D[j][d]
        out.append((*left,*right))
    return out


def lower_step(i, sign):
    data = product(i, sign)

    def good(t):
        for c,b,a,f,e,d in data:
            if not nonnegative(a-t*d,b-t*e,c-t*f):
                return False
        return True

    l, r = (-4 if sign==1 else -20)*M, 100*M
    check(good(l), (i, sign, l))
    while r-l>1:
        k = (l+r)//2
        if good(k):
            l = k
        else:
            r = k
    check(good(l), (i, sign, l))
    return l


if __name__ == "__main__":
    signed_flux()
    angular_algebra()
    sums = [sum(lower_step(i, sign) for i in range(N)) for sign in (1,-1)]
    print("Cell count and denominator", N, M)
    print("Positive and negative sums", *sums)
    print("Integral numerator and denominator", sum(sums), N*M)
    check(sums == [-1114490850, -964014146], "sector sums")
    check(1000*sum(sums) > -2538*N*M, "jump bound")
    print("C_plus - C_minus > -2.538 PASS")
    constants()

