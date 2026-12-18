#!/usr/bin/env python3
"""20261217q1, manuscript 42. Python 3.9+, SymPy, mpmath.

mpmath only proposes locations. All signs, root counts, moment enclosures and
roundings in the printed table are checked using integers and rational numbers.
The analytic estimates in the manuscript are not inferred from a finite test.
"""
from fractions import Fraction as Q
from math import comb
from mpmath import mp
import sympy as S

checks = 0


def check(test, name):
    global checks
    if not test:
        raise AssertionError(name)
    checks += 1


def guess_nodes(p, c):
    # Descending fourth roots of the u-coordinates of the changes of sign.
    for k in range(1, (p if c == 1 else p+1)+1):
        theta = mp.pi*k/(p+1)
        if c != 1:
            theta = mp.pi*k/(p+2)
            for _ in range(16):
                phi = 2*mp.atan((1-c)/(1+c)*mp.tan(theta/2))
                d = p+1+(1-c*c)/(1+2*c*mp.cos(theta)+c*c)
                step = ((p+1)*theta+phi-k*mp.pi)/d
                theta -= step
                if abs(step) < mp.eps*10:
                    break
        yield mp.sqrt(mp.cos(theta/2))


def guess_parameter(p):
    def moment(c):
        return 1+2*mp.fsum((-1)**k*x**(4*p-3)
                           for k, x in enumerate(guess_nodes(p, c), 1))
    t = mp.mpf(7)/(8*p)
    return mp.findroot(moment, (t*mp.mpf("0.7"), t*mp.mpf("1.1")),
                       tol=mp.mpf("1e-42"), verify=False)


def poly_sign(p, c, x, den):
    # u=(x/den)^4. Multiply Chebyshev U_k(2u-1) by (den^4)^k.
    scale = den**4
    a = 4*x**4-2*scale
    prev, curr = 0, 1
    for _ in range(p):
        prev, curr = curr, a*curr-scale**2*prev
    if c == 1:
        return curr
    d, b = c.numerator, c.denominator
    return ((a*curr-scale**2*prev)*b*b + 2*d*b*curr*scale
            + d*d*prev*scale**2)


def moment_boxes(p, c):
    den = 1 << (4*p+124)
    nodes = []
    previous = den
    for k, approx in enumerate(guess_nodes(p, mp.mpf(c.numerator)/c.denominator), 1):
        center = int(mp.nint(approx*den))
        lo, hi = center-1, center+1
        check(0 < lo < hi < previous, "disjoint fourth-root brackets")
        check((-1)**k*poly_sign(p, c, lo, den) > 0, "left sign")
        check((-1)**k*poly_sign(p, c, hi, den) < 0, "right sign")
        previous = lo
        nodes.append((lo, hi))
    # Degree gives an exact count, independently of the approximations.
    check(len(nodes) == (p if c == 1 else p+1), "degree")
    out = {}
    for k in (1, 3):
        power = 4*p-k
        low = high = den**power
        for i, (x, y) in enumerate(nodes, 1):
            if i % 2:
                low -= 2*y**power
                high -= 2*x**power
            else:
                low += 2*x**power
                high += 2*y**power
        out[k] = Q(4*low, power*den**power), Q(4*high, power*den**power)
    return out


def certified_row(p):
    mp.dps = 80+2*p
    scale = 10**20
    center = int(mp.nint(guess_parameter(p)*scale))
    a, b = Q(center-1, scale), Q(center+1, scale)
    check(0 < a < b < 1, "parameter bracket")
    left = moment_boxes(p, a)
    right = moment_boxes(p, b)
    endpoint = moment_boxes(p, Q(1))
    check(left[3][0] > 0 > right[3][1], "velocity root enclosed")
    # Integral of signed w_alpha decreases with the parameter.
    low, high = -left[1][1], -right[1][0]
    l0, h0 = -endpoint[1][1], -endpoint[1][0]
    check(0 < low < high < l0 < h0, "distances enclosed")
    return [(a, b), (low, high), (l0, h0), (low/h0, high/l0),
            (4*p*low/h0, 4*p*high/l0)]


def digits(interval, precision=9):
    lo, hi = interval
    exponent = 0
    while hi < 1:
        lo, hi, exponent = lo*10, hi*10, exponent-1
    while hi >= 10:
        lo, hi, exponent = lo/10, hi/10, exponent+1
    scale = 10**(precision-1)
    rounded = round(hi*scale)
    check(round(lo*scale) == rounded, "certified rounding")
    return f"{rounded//scale}.{rounded%scale:0{precision-1}d}e{exponent:+d}"


def table():
    print("p   z_p            M_p            M_p^0          M_p/M_p^0      4p M_p/M_p^0")
    for p in [2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 64]:
        print(f"{p:2d}  "+"  ".join(digits(x) for x in certified_row(p)), flush=True)


def zero(expr, title):
    check(S.cancel(expr) == 0, title)


def transport_and_difference():
    c, q, qt, qx, yx, n, k, P, Q1, f = S.symbols(
        "c q q_t q_x y_x n k P Q f")
    # P, Q1 denote the raw pair divided by the same weight E sqrt(q).
    wx = (P-Q1)/(2*q)
    for sign, x, opposite in [(1, P, Q1), (-1, Q1, P)]:
        raw = 2*k*q*qx*wx + sign*(qt-sign*q*qx)*wx + f
        logweight = n*(c-sign*q)*yx/2+(qt-sign*q*qx)/(2*q)
        expected = (sign*k*qx-n*(c-sign*q)*yx/2)*x
        expected -= (qt/q+sign*(2*k-1)*qx)*opposite/2
        zero(raw-logweight*x-expected-f, "weighted transport (14)")
    U, D, w, Uxx, Dxx, wxx = S.symbols("U D w Uxx Dxx wxx")
    tilde = U+D
    Dtt = tilde**2*(Uxx+Dxx)-U**2*Uxx
    wtt = U**2*wxx+2*U*Uxx*w
    rhs = 2*U*Uxx*(D-w)+D**2*Uxx+(2*U*D+D**2)*wxx
    zero(Dtt-wtt-tilde**2*(Dxx-wxx)-rhs, "comparison residual (25)")
    # derivative of the correction on the crossing, using w_tt=G
    gamma_x, wt_x, G, G_x, G_t, s = S.symbols("gamma_x wt_x G G_x G_t s")
    deriv = wt_x+gamma_x*G-gamma_x*G+s*(G_x+gamma_x*G_t)
    zero(deriv-wt_x-s*(G_x+gamma_x*G_t), "trace correction (20)")
    for i in range(20):
        check(Q(2*i+1, 4)-1 == Q(i//2) - (Q(3, 4) if i % 2 == 0 else Q(1, 4)),
              "time and speed exponents")


def sideways_energy():
    d, q, a, w, p, r = S.symbols("D q A w P Q")
    qx, qt, ax, wx, wt, rx, rt = S.symbols("q_x q_t A_x w_x w_t Q_x Q_t")
    source = a*(2*q*d+d**2)
    e0 = p**2+q**2*r**2+2*w*q**2*p*r
    energy = e0+q**2*d**2+2*a*d**3/3
    flux = 2*p*r+w*(p**2+q**2*r**2)

    def deriv(expr, values):
        return sum(S.diff(expr, x)*dx for x, dx in values)

    ex = deriv(energy, [(d, r), (q, qx), (a, ax), (w, wx), (p, rt), (r, rx)])
    ft = deriv(flux, [(q, qt), (w, wt), (p, q**2*rx+source), (r, rt)])
    rem = ((2*q*qx-wt*q**2-2*w*q*qt)*r**2
           + 2*(wx*q**2+2*w*q*qx)*p*r-wt*p**2-4*a*q*d*r
           - 2*w*p*source+2*q*qx*d**2+2*q**2*d*r+2*ax*d**3/3)
    zero(ex-ft-rem, "sideways energy balance (44)")
    for s in [-1, 1]:
        zero(e0+s*q*flux-(1+s*w*q)*(p+s*q*r)**2, "endpoint flux")
    zero(S.expand(ex-ft).coeff(r, 2).subs(w, qx/qt)+wt*q**2, "singular term")


def moments_and_scaling():
    # Integrate explicit polynomial test profiles on (0,1).
    for p in range(2, 11):
        for sig in (Q(1, 4), Q(3, 4)):
            falling = Q(1)
            for k in range(p):
                falling *= k-sig
            for delta in (0, 1, 2):
                # H = u^(p+delta)(1-u)^p. Its first p traces vanish.
                lhs, rhs = Q(0), Q(0)
                for k in range(p+1):
                    power = p+delta+k
                    f = (-1)**k*comb(p, k)
                    lhs += f/(power-sig)
                    for j in range(p):
                        f *= power-j
                    rhs += f/(power-sig)
                check(lhs*falling == (-1)**p*rhs, "integration by parts (4)")
    for p in range(2, 65):
        for q in (Q(1, 4), Q(3, 4)):
            # Powers of r, 1-r and 4 after the substitution in (33).
            check(-(p-1-q)-2+(p+1) == q, "radial exponent")
            check(2*(p-1-q)+1 == 2*p-1-2*q, "endpoint exponent")
            check(1-(p-1-q)-1 == 1+q-p, "power of four")
        alpha, beta, j = Q(1, 4), Q(3, 4), p-1
        check(Q(j-1, 2)-1+2*(1+alpha-p)-Q(1, 2)-1-2-alpha
              == -Q(3*j, 2)-Q(19, 4), "strict support (37)")
        check(Q(3, 4)-(p-alpha) == -j, "Jacobian power (49)")
        check(-Q(5, 4)+(p-alpha) == j-Q(1, 2), "speed power (49)")
        check(Q(j-1, 2)-1-(p-alpha) == -Q(j, 2)-Q(9, 4), "factor of two (49)")
        check(Q(1, 4)-Q(3, 4)-(alpha-beta) == 0, "two-sided cancellation")
        check(2*(p-alpha) == 2*j+Q(3, 2), "history exponent")
        check(2*(2*(p-alpha)-1-2*j) == 1, "time exponent (51)")
        check(2*(alpha-2) == -Q(7, 2), "polynomial exponent (51)")
    # The two forms of the numerator after clearing the Blaschke denominator.
    z, c = S.symbols("z c")
    for p in range(2, 14):
        imag = z**(p+1)*(z+c)*(1+c/z)-z**(-p-1)*(1/z+c)*(1+c*z)
        sine = lambda j: z**j-z**(-j)
        zero(imag-sine(p+2)-2*c*sine(p+1)-c**2*sine(p),
             "Chebyshev numerator (31)")
    for size in range(2, 16):
        det = S.Matrix([[l**k for l in range(1, size+1)] for k in range(size)]).det()
        prod = 1
        for x in range(1, size+1):
            for y in range(x+1, size+1):
                prod *= y-x
        check(det == prod > 0, "Vandermonde part (46)")


def main():
    transport_and_difference()
    sideways_energy()
    moments_and_scaling()
    print(f"PASS: {checks} algebraic checks")
    saved = checks
    table()
    print(f"PASS: {checks-saved} interval and rounding checks")
    print(f"PASS: {checks} checks in total")


if __name__ == "__main__":
    main()
