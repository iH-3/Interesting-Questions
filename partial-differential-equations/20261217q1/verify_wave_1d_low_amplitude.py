"""20261217q1, study 77. Exact local identities and finite-series checks.

This does not test the analytic continuation, estimates or limit passages.
"""
import sympy as s

count = 0


def check(label, expr):
    global count
    parts = list(expr) if isinstance(expr, s.MatrixBase) else [expr]
    for part in parts:
        val = s.factor(s.together(part))
        if val != 0:
            raise AssertionError((label, val))
    count += 1
    print(label, "PASS")


u, H, m, h = s.symbols("u H m h", positive=True)
p, w, Z, X, Zx, Xx = s.symbols("p w Z X Zx Xx", real=True)
z = p/u
fields = (u, p, w, Z, X, h)


def deriv(f, rates):
    return sum(f.diff(x)*v for x, v in zip(fields, rates))


def dx(f):
    return deriv(f, (w, Z, X, Zx, Xx, 0))


def dt(f):
    return deriv(f, (p, u**2*X, Z, 2*u*w*X+u**2*Xx, Zx, 0))


for a in (1, -1):
    r = z+a*w
    other = z-a*w
    Y, Yother = Z+a*u*X, Z-a*u*X
    phi = s.symbols("phi")
    sign = f"direction {a:+d} "

    def ray(f):
        return dt(f)-a*u*dx(f)-a*w*h*f.diff(h)

    def flux(f):
        return dt(f)-a*dx(u*f)

    check(sign+"curved foot derivative", 1-(-a*u)*phi-(1+a*u*phi))
    check(sign+"Riccati", ray(r)-z*r+2*z*z)
    check(sign+"fourth root identity",
          ray(s.sqrt(u)*r)+8*ray(u**s.Rational(1, 4))**2)
    check(sign+"label loss", ray(h*r/u)+2*h*z**2/u)
    g = h/(u/m)
    check(sign+"reverse log derivative", -H*(ray(g)/g+ray(u)/(2*u))-H*r/2)
    check(sign+"velocity comparison", ray(u*r)-other*(u*r-u*other)/2)
    check(sign+"squared flux", flux(Y**2)-z*Y**2+r*Y*Yother)
    check(sign+"linear flux", flux(Y)-(other*Y-r*Yother)/2)
    check(sign+"active log weight", ray(r)/r+r-3*a*w+2*w*w/r)

q, Q, lam, v, B = s.symbols("q Q lambda v B", positive=True)
check("weight mismatch",
      (z+w)*Q/q+(z-w)*q/Q-2*z-(Q-q)*((z+w)/q-(z-w)/Q))
c = (1-lam+s.sqrt(1+lam**2))/2
# At b=0 take r_max = 1. The smaller dual weight then vanishes.
A0 = s.Matrix([[s.Rational(1, 2), -s.Rational(1, 2)],
               [-s.Rational(1, 2), s.Rational(1, 2)-lam]])
check("endpoint eigenvalue", (A0-c*s.eye(2)).det())
check("slope threshold determinant",
      (z-lam*(z-w))*(z-lam*(z+w))-z*z-lam*((lam-2)*z*z-lam*w*w))
check("eigenvalue rationalization", (c-s.Rational(1, 2))*(s.sqrt(1+lam**2)+lam)-s.Rational(1, 2))
check("loss balance", v/(4*s.sqrt(v/(4*B)))+B*s.sqrt(v/(4*B))-s.sqrt(v*B))

# Inverse graph. The rz notation below refers to the scalar h=y V_x.
pi, t, y = s.symbols("pi r y", positive=True)
k, A, B = s.symbols("k A B", real=True)
j = (pi*pi-k*k)/pi
Zphys = pi*A+k*B
yX = pi*B+k*A
pr = yX/pi
kr = Zphys/pi+k/(2*t)
check("inverse x derivative of pi", Zphys-k*yX/pi-j*A)
check("inverse x derivative of h", yX-k*Zphys/pi-j*B)
check("fixed-x derivative includes 2jB",
      2*pi*pr-2*k*kr-2*j*B+k*k/t)
check("drift derivative",
      (s.diff(j, pi)*pr+s.diff(j, k)*kr)/j-(B/pi-k*A/pi**2)+k*k/(t*(pi**2-k*k)))
check("pi on the common drift", pr-k*A/pi-B)
check("h on the common drift", kr-k*B/pi-A-k/(2*t))
for a in (1, -1):
    check(f"outgoing speed {a:+d}",
          pr-a*kr+(a-k/pi)*(A-a*B)+a*k/(2*t))
    check(f"exchange {a:+d}", -a*B/(2*t)-((A-a*B)-(A+a*B))/(4*t))
    f0, shifted, moved, J = s.symbols("f f_shift f_move J")
    check(f"flow correction {a:+d}",
          (f0-moved)/(4*t)+(2*a*moved/J-2*a*shifted)/(8*a*t)
          -(f0-shifted)/(4*t)-(1/J-1)*moved/(4*t))
check("no-switch mass", s.diff(t**s.Rational(1, 4), t)-t**s.Rational(1, 4)/(4*t))
check("incoming damping", s.diff(s.sqrt(t), t)-s.sqrt(t)/(2*t))
check("outgoing speed primitive",
      s.diff(2*t**s.Rational(1, 4), t)-t**s.Rational(-3, 4)/2)
check("logarithmic curvature integrand", (s.sqrt(y)*s.sqrt(y))/y**2-1/y)

# Frobenius recurrence, through degree 10 only. Symbolic simplification of
# truncated entries avoids treating the finite expansion as a full solution.
x = s.symbols("x", real=True)
D0 = s.diag(0, s.Rational(1, 2))
D = s.diag(1, -1)
I = s.eye(2)
order = 10
for a in (1, -1):
    J0 = s.I*a*s.Matrix([[0, 1], [1, 0]])
    cols = []
    for idx in range(2):
        d = D0[idx, idx]
        coeff = I[:, idx]
        poly = coeff
        for n in range(1, order+1):
            coeff = ((n+d)*I-D0).inv()*J0*coeff
            poly = poly+coeff*x**n
        cols.append(poly)
    V = s.Matrix.hstack(*cols)
    low = lambda f: s.expand(f).series(x, 0, order+1).removeO()
    check(f"det V through degree 10, sign {a:+d}", low(V.det()-1))
    parity = V.subs(x, -x)-D*V*D
    check(f"frequency parity, sign {a:+d}", parity)
    reflected = V.adjugate()*D*V
    check(f"reflection diagonal order, sign {a:+d}",
          low(reflected[0, 0]-1).series(x, 0, 2).removeO())
    check(f"reflection off-diagonal leading term, sign {a:+d}",
          s.expand(reflected[0, 1]).coeff(x, 1)-4*s.I*a/3)
    check(f"zero mean conjugation, sign {a:+d}",
          J0*(D0-I/4)+(D0-I/4)*J0)

print(count, "exact checks passed")
