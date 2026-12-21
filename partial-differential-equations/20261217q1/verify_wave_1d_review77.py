"""20261217q1, review after study 77. Run with Python 3.9+ and SymPy.

These are exact algebraic checks. They do not decide existence,
regularity, gluing of neighborhoods or the global Cauchy problem.
"""
import sympy as s

count = 0


def check(name, *expressions):
    global count
    for f in expressions:
        if s.factor(s.together(f)) != 0:
            raise AssertionError((name, s.factor(f)))
    print(name, "PASS")
    count += 1


# (3) and the arctangent-free regularization of log Y.
Y, P, w, wp = s.symbols("Y P w wp")
Yt, Pt = P+2*w*Y, -w*P-2*w**2*Y
z0 = P/Y
F0 = (z0+w)*(z0+2*w)
check("line ODE", Pt+2*wp*Y+2*w*Yt-w*Yt-2*wp*Y,
      Pt/Y-P*Yt/Y**2+F0)
check("log norm", (Y*Yt+P*Pt)/(Y**2+P**2)-(z0+2*w-z0*F0/(1+z0**2)))

# Eliminate a,b by their defining quadratic identities for A,B.
A, B, z = s.symbols("A B z", positive=True)
a, b = (A**2-z**2-1)/z, (B**2-z**2-4)/(2*z)
g = (1-((2*A-B)/z)**2)/2
G = g+(a-b)*z/(1+z**2)
F = (z+w)*(z+2*w)
check("regular expression at zero", (2*A-B)/z-(3*z+4*a-2*b)/(2*A+B))
check("square completion", 1+w**2-(a-b)*z-(2*a-b)*w-g*F
      -(A-B+(2*A-B)*w/z)**2)
check("gain terms", (a-b)*(z+2*w-z*F/(1+z**2))+b*w+G*F
      -(a-b)*z-(2*a-b)*w-g*F)


def d(f, i):
    return f.diff(A)*z/(2*A) if i == 0 else f.diff(B)*z/B


l, h = (2-B/A)/z-z/(1+z**2), (1-2*A/B)/z+z/(1+z**2)
check("gradient", l+d(G, 0), h+d(G, 1))
check("Hessian entries", d(l, 0)-B/(2*A**3), d(l, 1)+1/(A*B),
      d(h, 0)+1/(A*B), d(h, 1)-2*A/B**3)
check("pointwise rank", d(l, 0)*d(h, 1)-d(l, 1)*d(h, 0))
H = (2*A-B)/(z*s.sqrt(A*B))
K = (B-A)/s.sqrt(A*B)
check("parametrization", (z*H+K)*(z*H+2*K)-1, (A-B)*H+(2*A-B)*K/z)
check("extremal line", (z*H+2*K)*H-l-z/(1+z**2), H*K-l-h)
check("extremal action", H**2+K**2-G-a*l-b*h)
al = s.symbols("alpha")
check("bundle gain", 2*al*l+al*h-al*(l+(l+h)))

# (9)-(11): take the spatial derivatives in the (x,y) chart.
y, p, px, wx, v, vp, p0x = s.symbols("y p px wx v vp p0x")
Delta = p**2-y**2*w**2
py = y**2*(p*wx+w*px)/Delta
wy = (p*px+y**2*w*wx)/Delta
for sig in [-1, 1]:
    R = p+sig*y*w
    S = (R-v)/y
    Ry = py+sig*(w+y*wy)
    Rx = px+sig*y*wx
    Sy = (Ry-S)/y
    Sx = (Rx-p0x)/y
    check(f"chart sign {sig:+d}", Sy-sig*y*Sx/(p-sig*y*w)
          +(p-v)/y**2-sig*p0x/(p-sig*y*w))
check("closed inverse form", -px/p**2+wy/p-w*py/p**2)
check("recover PDE", p*py-y**2*(wx+w*wy))
check("tangent and entering speeds", y/(p-y*w)-y/(p-y*w),
      y/(p-y*w)+y/(p+y*w)-2*y*p/Delta)
check("time on the moving edge", 1/p+w*y/(p*(p-y*w))-1/(p-y*w))
# Equation (13) with q=y phi_x.
P0, Q, Qx = s.symbols("P0 Q Qx")
m = s.Matrix([[-2*P0*Q, P0**2], [1-Q**2, 0]])*y/(1-Q**2)
ms = s.diag(1, P0**2/(1-Q**2))*m
check("symmetric system", ms[0, 1]-ms[1, 0])

# Taylor coefficients at the first zero, review pages 20-21.
c, q, t = s.symbols("c q t")
b4 = q**3*c/12
b7 = q**5*c**2/84
d4 = -b4/q
d7 = q**4*c**2/63
check("Taylor coefficient order four", 12*b4-q**3*c)
check("Taylor coefficient order seven", 42*b7-6*q**2*b4*c)
check("inverse clock", d7*q+b7+4*b4*d4, d4*q+b4)
y0 = q*t-q**3*t**5/20
check("reference oscillator", s.expand(y0.diff(t, 2)+y0**3).coeff(t, 3))
print(f"{count} exact checks passed")
