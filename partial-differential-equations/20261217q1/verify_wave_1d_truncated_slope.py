"""Algebraic checks for 20261217q1, study 97. Run in the problem directory."""
from fractions import Fraction as F
from contextlib import redirect_stdout
from io import StringIO
import sympy as s
from verify_wave_1d_nested_crossing import run as verify_previous


def check(value, where):
    if not value:
        raise ArithmeticError(where)


count = 0


def zero(expr):
    global count
    result = s.factor(s.together(expr))
    check(result == 0, (count+1, result))
    count += 1


# (2) depends on the actual maximum stopping parameter of study 96.
output = StringIO()
with redirect_stdout(output):
    verify_previous()
data = output.getvalue().splitlines()
stop = F(next(x for x in data if x.startswith("Smallest and largest")).split()[-1])
check(2*stop/9 < F(30202, 10000), "restricted strip")
print(data[0], "max r", stop, "2r/9", 2*stop/9, "PASS")

# Formal jets.  Differentiate the PDE in x for the last entry of Dt.
u, v, w, wx, vx, wxx, vxx = s.symbols("u v w wx vx wxx vxx", positive=True)
jets = (u, v, w, wx, vx)
xt = (w, vx, wx, wxx, vxx)
tt = (v, u**2*wx, vx, vxx, 2*u*w*wx+u**2*wxx)


def Dx(f):
    return sum(a*s.diff(f, j) for j, a in zip(jets, xt))


def Dt(f):
    return sum(a*s.diff(f, j) for j, a in zip(jets, tt))


def ray(f, sign):
    return Dt(f) + sign*u*Dx(f)


z = u*w
p, q, r = v-z, v+z, u**2/2
e = z**2/(v**2-z**2)
# Mixed derivative divided by t_a*t_b.
def mixed(f):
    return ray(ray(f, -1), 1)-v/u*ray(f, -1)


zero(ray(r, -1)-u*p)
zero(ray(r, 1)-u*q)
zero(ray(p, 1)-(p-q)*ray(r, 1)/(4*r))
zero(ray(q, -1)-(q-p)*ray(r, -1)/(4*r))
zero(-ray(u, 1)+v-(ray(u, -1)-v))  # X_ab = X_ba
zero(mixed(r)+2*z**2)
zero(mixed(r)+e*ray(r, -1)*ray(r, 1)/r)
V = s.sqrt(u)*w
K = (3*v**2+z**2)/(4*u**2)
zero(Dt(Dt(V)/u)-Dx(u*Dx(V))+K*V/u)
zero(mixed(V)+K*V)
zero(K-(s.Rational(3,16)+e/4)*ray(r, -1)*ray(r, 1)/r**2)
E = F(1, 99)
check((F(3, 16)+E/4)/(1-E)**2 < F(1, 4), "model potential")
print("Characteristic chart, mixed potential and upper comparison PASS")

# The translated model on any subrectangle has the same formula.
a, b, r0 = s.symbols("a b r0", positive=True)
D = r0+a+b
y = a*b/(r0*D)
zero(D**2*s.diff(y, a)*s.diff(y, b)-y*(1+y))
zero(D**2*s.diff(y, a, b)-(1+2*y))
# Substitute x=sin(theta)^2. d/dtheta(sin theta cos theta)=1-2x.
x, t = s.symbols("x t")
f = (1+t*x)**(-s.Rational(1,2))
g = (1+t*x)**(-s.Rational(3,2))
zero(t*(1+t)*s.diff(f, t, 2)+(1+2*t)*s.diff(f, t)+f/4
     -((1-2*x)*g+2*x*(1-x)*s.diff(g, x))/4)
R, Ra, Rb, Va, Vb, k = s.symbols("R Ra Rb Va Vb k")
zero(Ra*Vb-R*k*V-(Vb*Ra-V*k*R))
print("Positive model kernel and boundary identity PASS")

# (10), (18), (19).
for sig in (-1, 1):
    P = v-sig*z
    zero(ray(u, sig)-P-2*sig*z)
    zero(ray(P, sig)+sig*w*ray(u, sig))
    zero(ray(P/s.sqrt(u), sig)+ray(u, sig)**2/(2*u**s.Rational(3,2)))
zero(Dt(v)-Dx(u**2*w)+2*u*w**2)
zero(Dt(u*v)-Dx(u**3*w)-v**2+3*u**2*w**2)
A, mu = s.symbols("A mu")
zero((A-3*u*mu)-(v**2-u**2*w**2-2*u*mu)-(A-v**2-u*mu+u**2*w**2))
print("Signed rays and quadratic defect balance PASS")
print(count, "symbolic equalities verified")
