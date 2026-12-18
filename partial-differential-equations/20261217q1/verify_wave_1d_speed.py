#!/usr/bin/env python3
"""Exact calculations for 20261217q1, manuscript 35 (Python 3.9+, SymPy).
The analytic inequalities, PDE arguments and limiting steps are in the text.
"""
import sympy as S

count = 0
R = S.Rational


def exact(expr, name):
    global count
    if S.sympify(expr).has(S.Float) or S.simplify(expr) != 0:
        raise AssertionError((name, expr))
    count += 1


s, t, x = S.symbols("s t x", real=True)
d, a, b, r, h, m, z, tau = S.symbols("d a b r h m z tau", positive=True)


def slope(expr):
    return S.integrate(12*(s-R(1, 2))*expr, (s, 0, 1))


kernel = 12*(s-R(1, 2))
exact(slope(1), "constant")
exact(slope(s)-1, "linear")
exact(slope(kernel)-12, "projection L2 norm squared")
exact(2*S.integrate(kernel, (s, R(1, 2), 1))-3, "projection L1 norm")
for orientation in (-1, 1):
    trace = a+b*(t+orientation*h*s)
    exact(slope(trace)/h-orientation*b, "one-sided slope")
    exact(2*slope(trace.subs(s, s/2))-slope(trace), "affine cancellation")
# The half-window defect for a polynomial of degree j is explicit.
for j in range(2, 13):
    exact(2*slope((s/2)**j)-slope(s**j)
          -(R(1, 2)**(j-1)-1)*R(6*j, (j+1)*(j+2)), "dyadic defect")
lam = h*m/r
exact(lam**2*r**2/m**3-h**2/m, "equation scaling")
exact(lam**2*(r/m)**2*z/h-h*z, "variance scaling")
w, phi = (S.Function(name)(x) for name in ("w", "phi"))
q = S.symbols("q", real=True)
v = w.diff(x)-q
exact((phi*w**2*v).diff(x)-phi*w**2*w.diff(x, 2)
      -(phi.diff(x)*w**2+2*phi*w*q)*v-2*phi*w*v**2, "spatial projection")
print("OK  slope functional, half-windows, PDE scaling and spatial projection")

exact((a*h**2/2/a)**R(1, 4)-S.sqrt(h)/2**R(1, 4), "quarter power")
exact((r/a)**R(1, 4)*a**R(1, 4)-r**R(1, 4), "threshold weight")
exact(((h*m/a)**R(1, 4)).subs(a, m/h)-S.sqrt(h), "cutoff")
j = S.symbols("j", integer=True, positive=True)
exact(2**(j/4)*2**(-j/2)-2**(-j/4), "outer layers")
exact(r**R(1, 4)*S.sqrt(r**(s-1)/2)-r**((s-R(1, 2))/2)/S.sqrt(2),
      "exceptional-set exponent")
for n in range(1, 21):
    u = S.symbols("u")
    partial = sum(u**k for k in range(n))
    exact((1-u)*partial-1+u**n, "truncated geometric sum")
# Norm scaling under U(x,t) -> a U(b x, a b t).
exact(((r/b)**R(1, 4)*S.sqrt(a*b*z))**4-a**2*b*r*z**2, "trace units")
exact(S.sqrt(h)*S.sqrt((1+d)**(1+s))
      -S.sqrt(h)*(1+d)**((1+s)/2), "threshold exponent")
print("OK  dyadic weights, geometric sums, dimension and scale exponents")

for n in range(1, 17):
    L = R(1, 3)**n
    origin = 2-3*L
    piece = (-1)**n*(2*t-t**2/L)
    exact(origin+2*L-(2-L), "time gap")
    for endpoint in (0, 2*L):
        exact(piece.subs(t, endpoint), "cascade endpoints")
        exact(piece.diff(t).subs(t, endpoint)-2*(-1)**(n+int(endpoint != 0)),
              "cascade signed speeds")
    exact(piece.subs(t, L)-(-1)**n*L, "cascade midpoint")
    exact(piece.diff(t).subs(t, L), "cascade stationary point")
    exact(sum(2*L*R(1, 3)**k for k in range(4))-R(80, 27)*L, "four arcs")
exact((R(1, 27)-R(1, 54))/(1+R(1, 54))-R(1, 55), "relative threshold")
print("OK  sixteen cascade windows, signed slopes, midpoints and thresholds")

y, V = (S.Function(name)(s) for name in ("y", "V"))
for k in range(8):
    exact(S.integrate((s-x)*x**(2*k)/S.factorial(2*k), (x, 0, s))
          -s**(2*k+2)/S.factorial(2*k+2), "Volterra remainder")
energy = b**2*y**2+y.diff(s)**2
edot = energy.diff(s).subs(y.diff(s, 2), V*y)
exact((b+V/b)*energy-edot-(b+V/b)*(b*y-y.diff(s))**2, "energy square")
exact((b+b**2/b)/2-b, "optimized root")
exact(S.log(a/b).expand(log=True)-(1+S.log(1/b))+(1+S.log(1/a)), "adjacent logarithms")
p = S.symbols("p", real=True)
gamma = 3*(2-p)/7
exact(2*gamma-6*(2-p)/7, "curvature power")
exact(2*gamma.subs(p, R(7, 4))-R(3, 14), "curvature example")
exact(R(7, 3)-R(1, 3)-2, "record power")
exact(-R(7, 3)+R(4, 3)+1, "logarithmic endpoint")
print("OK  Volterra iterates, energy comparison, curvature and record powers")

T = S.symbols("T", positive=True)
g = S.Function("g")(t)
exact((g**2/(T-t)).diff(t)-2*g*g.diff(t)/(T-t)-g**2/(T-t)**2,
      "Hardy integration by parts")
exact((g*g.diff(t)).diff(t)-g.diff(t)**2-g*g.diff(t, 2), "energy identity")
exact(tau**3*z*(m**2/tau)/tau-tau*z*m**2, "weighted curvature density")
for reciprocal in (0, R(1, 4), R(1, 2), R(3, 4), 1):
    exact(S.Integer(4)**(1-reciprocal)*S.Integer(4)**(reciprocal-1)-1, "conjugate powers")
print("OK  Hardy identity, weighted density and conjugate exponents")
print(f"PASS  {count} exact checks (SymPy {S.__version__})")
