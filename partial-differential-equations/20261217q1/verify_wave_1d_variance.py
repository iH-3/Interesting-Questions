#!/usr/bin/env python3
"""Exact finite checks for 20261217q1, manuscript 30 (Python 3.9+, SymPy).
The analytic estimates, compact time windows and continuation argument
are proved in the manuscript. This program does not certify those steps.
"""
import sympy as s

R = s.Rational
count = 0


def check(expr, name):
    global count
    val = s.simplify(expr)
    if val != 0:
        raise AssertionError((name, val))
    count += 1


def positive(expr, name):
    global count
    if s.simplify(expr).is_positive is not True:
        raise AssertionError((name, expr))
    count += 1


# Spatial moments and the time projection (pp. 3-4).
y, x, t, u, a, b, c, d = s.symbols("y x t u a b c d", real=True)
phi = 15 * (4-y**2)**2 / 512
for i, weight in enumerate((phi, 7*y*phi/4)):
    check(weight.subs(y, 2), "moment kernel, right endpoint")
    check(weight.subs(y, -2), "moment kernel, left endpoint")
    for j in (0, 1):
        check(s.integrate(weight*y**j, (y, -2, 2))-int(i == j),
              "dual moments")
F = 1 + 3*(2*t-1)*(2*u-1)
check(s.integrate(F*(a+b*u), (u, 0, 1)) - (a+b*t), "time projection")
check(s.integrate(F**2, (t, 0, 1)) - 1 - 3*(2*u-1)**2, "kernel norm")
p = a+b*t+(c+d*t)*y
check(s.diff(p, t, 2)-p**2*s.diff(p, y, 2), "biaffine solution")
q = (p.subs(y, 2)-p.subs(y, -2))/4
check(q-c-d*t, "endpoint slope")
check(s.integrate((s.diff(p, y)-q)**2, (y, -2, 2)), "zero variance")
v = s.Function("v")(y)
q0 = s.symbols("q0")
for g in (phi, 7*y*phi/4):
    deriv = s.diff(g*v**2*(s.diff(v, y)-q0), y)
    integral_term = (s.diff(g, y)*v**2+2*g*v*s.diff(v, y))*(s.diff(v, y)-q0)
    check(deriv-integral_term-g*v**2*s.diff(v, y, 2), "moment integrand")
# In the two possible relative signs, the slack is a square or a
# product of nonnegative factors, on writing |a|=X+Y, |b|=Y.
X, Y = s.symbols("X Y", positive=True)
check(2*((X+Y)**2-Y**2)-X**2-X*(X+4*Y), "signed inverse: equal sign")
check(2*((X+Y)**2+Y**2)-(X+2*Y)**2-X**2, "signed inverse: opposite signs")
print("OK  spatial moments, time projection and exact biaffine family")

# Both ends of the moving interval, each sign of the solution (p. 6).
# orientation is +1 on the right and -1 on the left.
U, W, P, L, Ly = s.symbols("U W P L Ly", real=True)
for orientation in (-1, 1):
    for sign in (-1, 1):
        speed = -orientation*sign*U
        dF = 2*sign*U*(P+speed*W)
        flux = orientation*(U**2*W + speed*P)
        check(flux + dF/2, "G boundary cancellation")
        check(orientation*speed*U - sign*U**2/2
              + 3*sign*U**2/2, "J boundary cancellation")
check(U*W**2-L*Ly**2 - ((U-L)*Ly**2+2*U*Ly*(W-Ly)+U*(W-Ly)**2),
      "comparison of source terms")
t0, tau, z = s.symbols("t0 tau z")
for j in range(4):
    check(s.integrate(s.integrate(z**j, (z, tau, 0)), (tau, t0, 0))
          - s.integrate((z-t0)*z**j, (z, t0, 0)), "time weight in (11)")
# Stationary affine profile c+d*y, positive near y=0; both rays from zero.
cp, dp = s.symbols("cp dp", positive=True)
left = cp*(s.exp(dp*t)-1)/dp
right = cp*(s.exp(-dp*t)-1)/dp
check(s.diff(left, t) - (cp+dp*left), "exact left ray")
check(s.diff(right, t) + (cp+dp*right), "exact right ray")
J = s.integrate(cp+dp*y, (y, left, right))
S = (cp+dp*left)**2 + (cp+dp*right)**2
Q = dp**2*J
check(s.diff(S/2, t)+2*Q, "exact G balance")
check(s.diff(J, t)+S, "exact J balance")
check(J.subs(t, 0), "J at vertex")
check((S/2).subs(t, 0)-cp**2, "G at vertex")
print("OK  signed fluxes, time weight and nonconstant stationary profile")

# Scaling of the wave, the centered variance and p_I (pp. 7-8).
h, r, A, E, V, B = s.symbols("h r A E V B", positive=True)
lam = h*A/r
check(h**2/A - lam**2/A**2*(r**2/A), "scaled wave coefficient")
check(r/A-h/lam, "normalized gradient")
check(lam**2*(r/A)*V/h-lam*V, "linear term in D")
check(lam**2*(r/A)**2*(E/h)/h-E, "quadratic term in D")
check(r*B/(h*A)-B/lam, "time homogeneity of p")
check(128*2-256, "outer radius threshold")
for shift in (-1, 1):
    # 128*(1+P_r) >= 64*(1+P_R) when P_R <= P_r+1.
    P_r = s.symbols("P_r", nonnegative=True)
    P_R = P_r + shift
    check(128*(1+P_r) - 64*(1+P_R) - 64*(1+P_r-shift),
          "lower bound for the scaled wave coefficient")
check(128/R(2)-64, "inner radius threshold")
check(R(256, 64)-4, "outer amplitude bound")
positive(R(1, 8)-4*R(1, 64), "affine slope margin")
positive(1-R(1, 8)-2*R(1, 8)-R(1, 2), "center amplitude margin")
print("OK  normalization, radius selection and amplitude margins")

# Exact extrapolation across overlapping windows (pp. 9-10).
eps = R(1, 200)
positive((1-2*eps)/3-2*eps-R(1, 4), "first nonzero trace")
positive(R(3, 2)-(1+16*eps), "initial ratio")
for a0 in (-R(3, 2), R(3, 2)):
    line = 1 + (a0-1)*(t-1)
    check(line.subs(t, 1)-1, "interpolation at s")
    check(line.subs(t, 2)-a0, "interpolation at 2s")
    check(line.subs(t, R(1, 2))-(R(3, 2)-a0/2), "value at s/2")
check(R(3, 2)+R(3, 4)-R(9, 4), "maximum extrapolation")
check(R(3, 2)-R(3, 4)-R(3, 4), "minimum extrapolation")
positive(3-R(9, 4)/(1-3*eps), "bound for new window")
positive(R(3, 4)-9*eps-R(2, 3), "strict propagation")
check((R(3, 2)+R(1, 2))-2, "extrapolation operator norm")
print("OK  window overlap, extrapolation and sign propagation")

# Powers in the dyadic sums and the common exceptional set (pp. 11-15).
delta, k, eta = s.symbols("delta k eta", positive=True)
check(s.integrate((1+x)**(-R(1, 2)), (x, 0, k))-2*(s.sqrt(1+k)-1),
      "square root weight primitive")
check(s.sqrt(2*eta)*2*s.sqrt(k)*s.sqrt(eta/k)-2*s.sqrt(2)*eta,
      "dyadic product")
check(R(1, 4)/4 - R(1, 16), "weak L1 time fraction")
check(R(1, 4)*R(1, 16)-R(1, 64), "weak L1 factor")
check(delta**(-R(1, 2))*delta - s.sqrt(delta), "penalty scaling")
check(delta**(-R(1, 2))/delta-delta**(-R(3, 2)), "radius index")
check(delta**(-1)*delta-1, "sum over contiguous radii")
check(delta**(-1)/delta**(-R(3, 2))-s.sqrt(delta), "outer index margin")
check(s.sqrt(delta)/delta**R(1, 4)-delta**R(1, 4), "exceptional times")
positive(6-(4+s.sqrt(2)), "simultaneous spatial errors")
print("OK  dyadic weights, weak L1 constants and annulus powers")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
