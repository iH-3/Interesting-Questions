"""20261217q1, study 74. Exact algebraic checks. Python 3 and SymPy."""
import sympy as s

count = 0


def check(label, residual):
    global count
    value = s.factor(s.together(residual))
    if value != 0:
        raise AssertionError((label, value))
    print(label, "PASS")
    count += 1


u, lam, r = s.symbols("u lambda r", positive=True)
v, w, z, c = s.symbols("u_t u_x u_xt u_xx", real=True)


def dx(g):
    return w*g.diff(u)+z*g.diff(v)+c*g.diff(w)


def dt(g):
    return v*g.diff(u)+u**2*c*g.diff(v)+z*g.diff(w)


H, W = v/u**2, w/u
check("vertical derivative", dt(H)-c+2*u*H**2)
a, b = H-W, H+W
fa, fb, fh = [s.atan(y/r) for y in (a, b, H)]
D, P = fa+fb-2*fh, fa-fb
N = (W*(fb-fa) + r*((b**2+3*a*b)/(r**2+a**2)+(a**2+3*a*b)/(r**2+b**2))/2
     - 4*H**2*r/(r**2+H**2))
for j in (0, 1):
    check("corrected balance %d" % j, dt(u**j*D)+dx(u**(1+j)*P)
          +u**(1+j)*(N-j*(H*D+W*P))+2*u**j*r*c/(r**2+H**2))

h, q, t = s.symbols("h q t", real=True)
check("averaged derivative", s.diff(s.atan(t/lam)/t, lam)+1/(lam**2+t**2))
L = 1+h**2
for sign in (1, -1):
    check("half interval %d" % sign, s.integrate(1+(h+sign*q*t)**2, (t, 0, 1))
          - (L+sign*h*q+q**2/3))
a, b = h-q, h+q
Q = (1+a*a)*(1+b*b)
J = ((b*b+3*a*b)/(1+a*a)+(a*a+3*a*b)/(1+b*b))/2
J0 = q*q*sum(1/(L+e*h*q+q*q/3) for e in (1, -1))
F = (h**4*(72*h**4-63*h**2*q**2+19*q**4)+h**2*(12*h**2-q**2)**2
     +72*h**4-27*h**2*q**2+8*q**4+2*q**6+6*q**2)
check("corrected Jensen remainder", J0+J-4*h*h/L
      - 2*q*q*F/(L*Q*(3*L-3*h*q+q*q)*(3*L+3*h*q+q*q)))
for b1, b2 in [(63, 19), (27, 8)]:
    if 288*b2 <= b1**2:
        raise AssertionError("indefinite form")
    check("positive square %d" % b1, 72*h**4-b1*h*h*q*q+b2*q**4
          - 72*(h*h-b1*q*q/s.Integer(144))**2-(b2-s.Rational(b1*b1, 288))*q**4)

M = s.symbols("M", positive=True)
check("spatial change of level", s.integrate(lam**2*u, (u, 0, M/lam))-M**2/2)
check("square of spatial average", (lam**2/2)**2*2/lam-lam**3/2)
check("slope primitive", dx(w**2/2)-w*c)

# v solves the wave equation, z is v minus a stationary affine function.
V, Zs, Zy, Zyy, Zsy, slope = s.symbols("V Z_s Z_y Z_yy Z_sy slope")
Vy, Vs = slope+Zy, Zs
Zss = V**2*Zyy
E_s = 2*Zs*Zss+2*V*Vs*Zy**2+2*V**2*Zy*Zsy
flux_y = 4*V*Vy*Zs*Zy+2*V**2*(Zsy*Zy+Zs*Zyy)
check("energy of affine error", E_s-flux_y-2*V*Vs*Zy**2+4*V*Vy*Zs*Zy)
R, S = Zs+V*Zy, Zs-V*Zy
for sign in (1, -1):
    check("side flux %d" % sign, V*(Zs**2+V**2*Zy**2)
          +sign*2*V**2*Zs*Zy-V*(Zs+sign*V*Zy)**2)
check("error transport R", Zss+Vs*Zy+V*Zsy-V*(Zsy+Vy*Zy+V*Zyy)-(S-slope*V)*(R-S)/(2*V))
check("error transport S", Zss-Vs*Zy-V*Zsy+V*(Zsy-Vy*Zy-V*Zyy)+(R+slope*V)*(R-S)/(2*V))

# Radius selection, implicit function theorem and paired highest derivatives.
d = s.symbols("d", positive=True)
check("radius choice", ((d**(-s.Rational(1, 8)))**2*s.sqrt(d))**s.Rational(1, 4)
      - d**s.Rational(1, 16))
check("initial parameter matrix", s.Matrix([[1, 1], [u, -u]]).det()+2*u)
P, Q, G, k, B0, P_x, Q_x = s.symbols("P Q G k B0 P_x Q_x")
f1, f2, g1, g2 = s.symbols("Fplus_a Fplus_minus_a Fminus_a Fminus_minus_a")
E1, E2, J1, J2 = f1+g1, f2+g2, u*(-f1+g1), u*(-f2+g2)
check("paired density", (f1+g2)+(f2+g1)-E1-E2)
check("paired density difference", (f1+g2)-(f2+g1)+(J1-J2)/u)
check("paired flux difference", u*(-f1+g2)-u*(-f2+g1)+u*(E1-E2))
e1, e2 = s.Function("e1"), s.Function("e2")
pair = e1(u, q/u)+e2(u, -q/u)
partial = s.diff(e1(G, q/u)+e2(G, -q/u), G).subs(G, u)
check("paired chain rule", pair.diff(u)+q*pair.diff(q)/u-partial)
P_t = u**2*Q_x+2*k*u*w*Q+B0
E_t = 2*P*P_t+2*u*v*Q**2+2*u**2*Q*P_x
J_x = -4*u*w*P*Q-2*u**2*(P_x*Q+P*Q_x)
check("quadratic energy", E_t+J_x-2*u*v*Q**2-4*(k-1)*u*w*P*Q-2*P*B0)
x = s.symbols("x")
rho = s.exp(-1/(1-x**2))
poly = s.Function("p")(x)
check("critical polynomial", (1-x*x)**2*s.diff(rho*poly, x)/rho
      - ((1-x*x)**2*poly.diff(x)-2*x*poly))
print(count, "exact checks passed")
