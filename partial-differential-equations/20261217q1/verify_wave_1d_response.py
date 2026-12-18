#!/usr/bin/env python3
"""20261217q1, manuscript 41. Python 3.9+, SymPy, mpmath.

Check the algebra separately from the numerical illustration. No numerical
test below is used to justify the asymptotic or the nonlinear inverse map.
"""
import sympy as S
from mpmath import mp

Q = S.Rational
count = 0


def check(test, name):
    global count
    if not test:
        raise AssertionError(name)
    count += 1


def zero(expression, name):
    check(S.cancel(expression) == 0, name)


def coordinates():
    # Fixed-time spatial Jacobian J, pulled-back speed c and time T.
    c, ct, cx, J, ts, ty, tss, tsy = S.symbols("c c_t c_x J T_s T_y T_ss T_sy")
    w, ws, wy, wss, wsy, a = S.symbols("w ws wy wss wsy a")
    A = 1-2*c*ty/J
    H = c*ts/(J*A)
    G = (ct+c*cx)*ts**2/(J*A)
    cs, Js = (ct-c*cx)*ts, -cx*J*ts

    def ds(f):
        return sum(S.diff(f, x)*v for x, v in
                   [(c, cs), (J, Js), (ts, tss), (ty, tsy)])

    ratio = ts/(J*A)
    D = 2*cx*ts - ds(ratio)/ratio
    zero(G-ds(H)-H*D, "H_s+HD")
    zero(-D/2-(Js/J+ds(ratio)/(2*ratio)), "outer Jacobian factor")
    wx = (wy-ty*ws/ts)/J
    dm = ws/ts
    dpdm = A/ts*(wss/ts-ws*tss/ts**2) + 2*c/J*(wsy/ts-ws*tsy/ts**2)
    full = (dpdm+(ct+c*cx)*wx-a*w)*ts**2/A
    L1 = tss/ts+2*c*tsy/(J*A)+G*ty/ts
    L0 = a*ts**2/A
    zero(full-(wss+2*H*wsy+G*wy-L1*ws-L0*w), "rectangular equation")
    zero(dm+2*c*wx-(A*ws/ts+2*c*wy/J), "first characteristic")
    # Residual of U+w given the linearization at U.
    u, uxx, wxx = S.symbols("u uxx wxx")
    residual = u*u*uxx+u*u*wxx+2*u*uxx*w-(u+w)**2*(uxx+wxx)
    zero(residual+w*w*uxx+(2*u*w+w*w)*wxx, "quadratic remainder")


def scalar():
    H, lam = S.symbols("H lam", positive=True)
    Hs, D, L1, L0, R = S.symbols("Hs D L1 L0 R")
    v, vs, vy, vsy, vss = S.symbols("v vs vy vys vss")
    G, k = Hs+H*D, lam*H
    P, W = vs, vs+2*H*vy
    B = L1*P+L0*v+R
    pde = vss+2*H*vsy+G*vy-B
    zero(vss+2*H*vsy-(Hs/H+D)*(P-W)/2-B-pde, "error transport P")
    zero(vss+2*Hs*vy+2*H*vsy-(Hs/H-D)*(W-P)/2-B-pde, "error transport Q")
    zero(pde.subs({vy:vy+lam*v, vsy:vsy+lam*vs}, simultaneous=True)
         -(vss+(2*k-L1)*vs+(lam*G-L0)*v+2*H*vsy+G*vy-R), "exponential")
    ss = (L1-2*k)*vs+(L0-lam*G)*v+R
    up = S.sqrt(H)*(v+vs/(2*k))
    um = -S.sqrt(H)*vs/(2*k)

    def ds(f):
        return f.diff(H)*Hs+f.diff(v)*vs+f.diff(vs)*ss

    b = -L1*um-D*(up+um)/2+L0*(up+um)/(2*k)+S.sqrt(H)*R/(2*k)
    zero(ds(up)-Hs*um/(2*H)-b, "outer plus")
    zero(ds(um)+2*k*um-Hs*up/(2*H)+b, "outer minus")
    zero(ss+2*k*vs+(k**2+lam*Hs)*v
         -L1*(vs+k*v)-(k**2-k*(D+L1)+L0)*v-R, "inner equation")
    q, z = S.symbols("q z", positive=True)
    exponent = -q*q/2+S.sqrt(2)*z*q-z*z/2
    zero(exponent.diff(z, 2)+exponent.diff(z)**2-z*z+
         2*(Q(1, 2)+q*exponent.diff(q)), "quadratic turning point integral")
    beta, J, speed = S.symbols("beta J speed", positive=True)
    amp = S.sqrt(J)*(lam/(speed/J))**Q(1, 4)
    va = amp*S.sqrt(lam*speed/J)
    zero(amp-J**Q(3, 4)*speed**Q(-1, 4)*lam**Q(1, 4), "trace coefficient")
    zero(va-J**Q(1, 4)*speed**Q(1, 4)*lam**Q(3, 4), "time coefficient")
    zero(amp*lam/J*va-lam**2, "cancellation in slope times velocity")


def control():
    for j in range(1, 22):
        for r in range(13):
            L = 2*j+r+8
            check(j+(j+r+3+3)+2 == L, "derivative budget")
            m = 2*L+2
            check(2*L-m == -2, "cutoff remainder")
            for i in range(2*r+2):
                a = Q(2*i+1, 4)
                check(a == (i//2)+Q(1+2*(i%2), 4), "output exponent")
                check(a.q == 4 and 0 < a < m, "finite difference never zero")
                check(2*a == i+Q(1, 2), "Vandermonde exponent")
    for d in range(2, 19, 2):
        # Divide each column by the square root of its positive index.
        mat = S.Matrix(d, d, lambda i, k: (k+1)**i)
        zero(mat.det()-S.prod(S.factorial(i) for i in range(d)), "determinant")
    for m in range(1, 17):
        for k in range(m+1):
            b = sum((-1)**i*S.binomial(m, i)*(i+1)**k for i in range(m+1))
            zero(b-(0 if k < m else (-1)**m*S.factorial(m)), "difference")
    for j in range(1, 41):
        c = S.sqrt(2)**(j-1)/2
        zero(c*c*S.sqrt(2)-2**(j-1)/(2*S.sqrt(2)), "amplification")


def separated():
    z, lam = S.symbols("z lam")
    Z = S.Function("Z")(z)
    F = S.exp(z*z/4)*Z
    zero((F.diff(z, 2)-z*F.diff(z)-(3+lam**2)*F)/S.exp(z*z/4)
         -Z.diff(z, 2)+(lam**2+Q(5, 2)+z*z/4)*Z, "spatial mode")
    u = Z.diff(z)/Z-lam
    zero(u.diff(z)+2*lam*u+u**2-Z.diff(z, 2)/Z+lam**2, "Riccati term")
    a, b, c = S.symbols("a b c")
    d = (1+b*c)/a
    M = S.Matrix([[a, b], [c, d]])
    E = S.diag(1, -1)
    D = a*d+b*c
    R = M*E*M.inv()*E
    for f in R-S.Matrix([[D, 2*a*b], [2*c*d, D]]):
        zero(f, "zero to zero transfer")
    for f in R*M[:, 0]-S.Matrix([a*(2*D-1), c*(2*D+1)]):
        zero(f, "second zero")
    for f in R**2-2*D*R+S.eye(2):
        zero(f, "transfer recurrence")
    rho, p = S.symbols("rho p")
    for sign in [-1, 1]:
        q = p+(1/rho+sign)*(p-1/p)/(rho-1/rho)
        zero(q.subs(p, 1)-1, "q0")
        zero(q.subs(p, rho)-(rho+1/rho+sign), "q1")
        zero(q.subs(p, p*rho**2)-(rho+1/rho)*q.subs(p, p*rho)+q, "qn")
    zero(S.limit((S.pi*S.sqrt(8-z**2)/4-S.pi/S.sqrt(2))/z**2, z, 0)
         +S.pi/(16*S.sqrt(2)), "exponent correction")


def joint_check(precision):
    """Independent temporal Gamma ratios and spatial Riccati enclosures.

    The bounds on the spatial factor are exact formulas. Their decimal
    evaluation here is not interval arithmetic and is only illustrative.
    """
    with mp.workdps(precision):
        r2 = mp.sqrt(2)
        d1 = mp.pi/(2*r2)
        v = 1/r2
        c0 = mp.sqrt(mp.pi)/mp.gamma(mp.mpf("0.75"))
        c1 = 2*mp.sqrt(mp.pi)/mp.gamma(mp.mpf("0.25"))
        if abs(c0*c1-r2) > mp.power(10, 4-precision):
            raise AssertionError("Wronskian")
        out = []
        for j in (3, 6, 12, 24, 48, 96):
            d = (2*j-1)*d1
            lam = (d/2)**3
            u = (1+mp.j*mp.sqrt(8*lam**2-1))/8
            a = (mp.sqrt(mp.pi)*mp.gamma(mp.mpf("0.25")) /
                 abs(mp.gamma(mp.mpf("0.5")-u))**2)
            c = (-mp.sqrt(mp.pi)*mp.gamma(mp.mpf("-0.25")) /
                 (r2*abs(mp.gamma(u))**2))
            D = r2*mp.cosh(mp.pi*mp.sqrt(8*lam**2-1)/4)
            rho = D+mp.sqrt(D**2-1)
            lo = mp.mpf(5)/2
            hi = lo+d**2/4
            integral2 = lo**2*d+lo*d**3/6+d**5/80
            main = (lo*d+d**3/12)/(2*lam)
            err = (hi/(2*lam)+integral2/(4*lam**2))/(2*lam)
            # For three smaller rows check Z by a convergent positive series.
            if j <= 12:
                t = d**2/2
                par = (lam**2+3)/2
                # Z=e^(-z^2/4) [M(par,1/2,t)+lambda*z*M(par+1/2,3/2,t)].
                def kummer(x, y):
                    term = total = mp.mpf(1)
                    for n in range(1, 300000):
                        term *= (x+n-1)*t/((y+n-1)*n)
                        total += term
                        if term < total*mp.eps:
                            return total
                    raise AssertionError("series length")
                half = mp.mpf("0.5")
                Z = mp.exp(-t/2)*(kummer(par, half)+lam*d*kummer(par+half, 1+half))
                value = mp.log(Z)-lam*d
                if not main-err < value < main:
                    raise AssertionError("Riccati enclosure")
            row = []
            for sign, first, normalization in (
                    (-1, a, c0*(lam/v)**mp.mpf("0.25")/2),
                    (1, c, c1*lam**mp.mpf("0.75")*v**mp.mpf("0.25")/2)):
                qr = 1+(1/rho+sign)/(rho-1/rho)*(1-rho**(-2*(j-1)))
                log_time = (mp.log(first/normalization)-lam*d1+mp.log(qr)
                            +(j-1)*(mp.log(rho)-mp.log(r2)-2*d1*lam))
                row += [mp.exp(log_time-main), mp.exp(log_time-main+err)]
            out.append((j, row))
        return out


def main():
    coordinates()
    print("OK  coordinates, one-sided propagation and quadratic residual")
    scalar()
    print("OK  strip system, scalar equation, inner scaling and response product")
    control()
    print("OK  powers, derivative budgets, finite differences and determinants")
    separated()
    print("OK  optical mode, time matrices, recurrence and asymptotic coefficient")
    print("PASS  %d exact checks (SymPy %s)" % (count, S.__version__))
    # The decimals below are not counted among the preceding exact checks.
    first = joint_check(55)
    second = joint_check(80)
    print("Numerical comparison only, sigma=2; j, value factor [lo,hi], velocity factor [lo,hi]")
    with mp.workdps(55):
        for (j, row), (k, other) in zip(first, second):
            if k != j or max(abs(a-b) for a, b in zip(row, other)) > mp.mpf("1e-38"):
                raise AssertionError("precision comparison")
            print("%3d   " % j + "  ".join(mp.nstr(x, 12) for x in row))
        print("Limit", mp.nstr(mp.exp(-mp.mpf(1)/3), 14))
    print("OK  two precisions (55, 80 digits); positive spatial series checked for j=3,6,12")


if __name__ == "__main__":
    main()

