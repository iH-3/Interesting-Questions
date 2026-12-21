"""20261217q1, study 72. Exact identities only. Requires Python 3 and SymPy."""
import sympy as s

checked = 0


def check(name, expr):
    global checked
    remainder = s.factor(s.together(expr))
    if remainder != 0:
        raise AssertionError((name, remainder))
    checked += 1
    print(name, "PASS")


u, i, j, L, a, b = s.symbols("u J1 J2 L a b", positive=True)
v, w, z, t = s.symbols("u_t u_x u_xt u_xx", real=True)
# Total derivatives on a two-jet satisfying u_tt=u^2 u_xx.
def dx(f):
    return f.diff(u)*w + f.diff(v)*z + f.diff(w)*t


def dt(f):
    return f.diff(u)*v + f.diff(v)*u**2*t + f.diff(w)*z


def dp(f):
    return i*(dt(f)/u-dx(f)-w*j*f.diff(j)/u)/2


def dq(f):
    return j*(dt(f)/u+dx(f)+w*i*f.diff(i)/u)/2


H, W, F = v/u**2, w/u, u**2
A, B = dp(s.log(F)), dq(s.log(F))
check("area Jacobian", s.det(s.Matrix([[-i/2, j/2], [i/(2*u), j/(2*u)]])) + i*j/(2*u))
check("first log derivative", A-i*(H-W))
check("second log derivative", B-j*(H+W))
check("mixed logarithm pq", dq(A)+i*j*H**2)
check("mixed logarithm qp", dp(B)+i*j*H**2)
check("mixed square pq", dq(dp(F))+i*j*w**2)
check("mixed square qp", dp(dq(F))+i*j*w**2)
check("first Riccati remainder", dq(i*A)+j*A**2/4+i**2*j*(3*H**2+W**2)/4)
check("second Riccati remainder", dp(j*B)+i*B**2/4+i*j**2*(3*H**2+W**2)/4)
check("central derivative", (dp(F)+dq(F)).subs({i: 1, j: 1})-2*v)
check("difference of traces", dp(F)-dq(F)-F*((i-j)*H-(i+j)*W))
check("transport along minus family", dt(v+u*w)-u*dx(v+u*w)-w*(v-u*w))
check("transport normalized", (dt(H+W)-u*dx(H+W))/u-(W-H)*(W+2*H))
check("tangent gap", (1+(1/a-1/b)*t/2)**2-(1+t/a)*(1-t/b)-t**2*(1/a+1/b)**2/4)
# Positive variables represent absolute values in the distribution estimates.
p, q, g = s.symbols("p q gamma", positive=True)
P = p/u**2+q/u+b/u
check("density conversion", (q/u)**3*u/P-q**3/(p+u*q+b*u))
check("quadratic tail", (q/u)**4/P**2-(q**2/(p+u*q+b*u))**2)
check("rescaled P", P.subs({u:u/L,p:p/L}, simultaneous=True)-L*P)
check("rescaled density degree", 2+g-g-2)
check("measure after dilation", u/L**2*L**2-u)
theta = s.Rational(3, 4)
nu = g*theta/((2+g)*theta-1)
check("Holder dual exponent", nu*(1-1/((2+g)*theta))-g/(2+g))
check("subcritical gap", 1-nu-2/(2+3*g))
check("layer cake constant", 1+theta/(1-theta)-1/(1-theta))
# Time changes and numerical constants in the two secant recursions.
r, h, m, d, ell, k = s.symbols("r h m d ell k", positive=True)
expr = h*ell*d*(r/(r*d*m*h*ell))**s.Rational(1, 4)
check("time scaling", expr-(h*d*ell)**s.Rational(3,4)*m**(-s.Rational(1,4)))
check("secant overlap", s.Rational(3,8)-s.Rational(1,4)-s.Rational(1,8))
check("forward error factor", 2+4*10-42)
check("descending speed error", 2/(s.Rational(1,2))+2/(s.Rational(1,4))-12)
check("ascending speed error", 2/(s.Rational(1,2))+2-6)
assert (s.Rational(1,4)-s.Rational(1,32))/s.Rational(5,8) > s.Rational(1,4)
assert (1-s.Rational(1,32))/s.Rational(5,8) > 1
assert 2**(-s.Rational(3,2)) < s.Rational(1,2)
# Study 55/56: fixed-time spatial derivative, physical time conversion.
Z = s.symbols("Z", real=True)
V = s.Function("V")(Z)
Q = s.exp(-Z**2/2)
Ux = s.diff(a*Q*V,Z)/(L*Q)
check("cancellation of amplitude", Ux*L/a - (V.diff(Z)-Z*V))
check("Gaussian spatial variable", k/(d**2/(d*r/s.sqrt(k))**2)-r**2)
check("time substitution", s.sqrt(k)*s.diff(d*r/s.sqrt(k),r)-d)
print(checked, "exact checks passed")
