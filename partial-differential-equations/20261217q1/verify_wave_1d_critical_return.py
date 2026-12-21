"""20261217q1, study 78. Symbolic identities and finite checks.

This verifies algebra, polynomial instances of the integral comparison,
and the exponents of the bootstrap. It does not test the geometric,
analytic, or infinite-series arguments.
"""
import sympy as s

count = 0
quarter = s.Rational(1, 4)


def check(label, *items):
    global count
    for item in items:
        if s.factor(s.together(item)) != 0:
            raise AssertionError((label, item))
    count += 1
    print(label, "PASS")


# Intersection derivatives for the two characteristic labels.
u, A, B = s.symbols("u A B", positive=True)
p, w, X, Z = s.symbols("p w X Z", real=True)
rp, rm, h = p+u*w, p-u*w, u*w
mixed = A*B*h/u**2


def directional(q, sign):
    time = p*q.diff(u)+u**2*X*q.diff(p)+Z*q.diff(w)
    space = w*q.diff(u)+Z*q.diff(p)+X*q.diff(w)
    return time+sign*u*space


def da(q):
    return -A*directional(q, -1)/u+mixed*q.diff(B)


def db(q):
    return B*directional(q, 1)/u+mixed*q.diff(A)


check("mixed partials of time", da(B/u)-db(-A/u))
check("first derivatives of F", da(u**2)+2*A*rm, db(u**2)-2*B*rp)
check("characteristic system", -da(rp)-A*rm*h/u**2, db(rm)+B*rp*h/u**2)
check("quadratic identity", da(2*B*rp)-4*A*B*h**2/u**2,
      db(2*A*rm)+4*A*B*h**2/u**2)

# The coefficient in the normalized dyadic seminorm.
rho, scale = s.symbols("rho scale", positive=True)
check("normalization", (scale/rho**2)**(-quarter)-s.sqrt(rho)*scale**(-quarter),
      (scale/rho**2)**(-3*quarter)/rho-s.sqrt(rho)*scale**(-3*quarter))
check("critical product", quarter+3*quarter-1)

# The averages in (7) are beta moments. For g(y)=y^n, the two
# transport identities become finite polynomial and Laurent identities.
y, r, z, t = s.symbols("y r z t", positive=True)
point = y+r*z/2


def average(poly, alpha):
    coeffs = s.Poly(poly, z)
    return sum(coeffs.nth(2*k)*s.rf(s.Rational(1, 2), k)
               / s.rf(s.Rational(3, 2)-alpha, k)
               for k in range(max(-1, coeffs.degree())//2+1))


for alpha in (quarter, 3*quarter):
    deg = 1 if alpha == quarter else s.Rational(1, 2)
    for sig in (1, -1):
        # eta = r t, z = sig(1-2t), Jacobian |dz/deta|=2/r.
        density = r**deg*(2*sig*(1-t))*2/r*(4*t*(1-t))**(-alpha)
        target = sig*4**(1-alpha)*r**quarter*(r*t)**(-alpha)*(1-t)**(1-alpha)
        check(f"endpoint kernel alpha={alpha} sign={sig:+d}",
              s.powsimp(density/target, force=True)-1)
    mode = "V" if alpha == quarter else "Z"
    for n in range(13):
        g = point**n
        gp = g.diff(y)
        base = average(g, alpha) if mode == "V" else 0
        m = base+r**deg*average(z*gp, alpha)
        d = r**deg*average(gp, alpha)
        check(f"linear comparison {mode}=a^{n}",
              m.diff(r)-d.diff(y)/2, d.diff(r)-m.diff(y)/2-d/(2*r),
              s.limit(m, r, 0)-(y**n if mode == "V" else 0),
              s.limit(d/s.sqrt(r), r, 0)-((y**n).diff(y) if mode == "Z" else 0))

# The cosh estimate used to sum the differences of dyadic means:
# (2n)!/(2^n n!) increases from 1 and its ratio is 2n+1.
n = s.symbols("n", integer=True, nonnegative=True)
check("cosh coefficient ratio", (2*n+2)*(2*n+1)/(2*(n+1))-(2*n+1))

delta, lam = s.Rational(1, 64), s.Rational(5, 8)
# Hölder in the variable s costs delta each time. Powers given here
# are exponents of r after integration up to r.
jac = quarter-delta-delta
slope = 2*(quarter-delta)-delta
amp = slope-delta
err = amp+quarter-delta-1
response = (err-quarter+1-delta)+quarter
contraction = 1/(4*(lam-quarter-delta))
check("nonlinear exponents", jac-14*delta, slope-29*delta, amp-28*delta,
      err+21*delta, response-42*delta)
check("cross-term coefficient", contraction-s.Rational(16, 23))
if not (jac > 0 and slope > 0 and amp > 0 and err-quarter+1 > delta
        and response > lam > quarter+delta and contraction < 3*quarter):
    raise AssertionError("bootstrap exponents")
count += 1
print("strict inequalities PASS")

# Pages 12-17: weak endpoints, waiting times and the two fluxes.
alpha, q0 = s.symbols("alpha q0")
m_inv, n_inv = 1-alpha+1/(2*q0), alpha+1/(2*q0)
check("Young exponents", m_inv+n_inv-1-1/q0)
check("weak norm scaling", 2-2*s.Rational(3, 4)-s.Rational(1, 2),
      1-2*quarter-s.Rational(1, 2))
for power in (s.Rational(3, 2), s.Rational(1, 2)):
    check(f"block powers {power}", 1+power-power*(1+1/power))
for sig in (1, -1):
    R = p+sig*u*w
    other = p-sig*u*w
    check(f"r transport {sig:+d}", directional(R/u, -sig)+p*other/u**2)
    XXX, Zx = s.symbols("XXX Zx")
    # D_{-sig} (w_t + sig u w_x)
    DF = (2*u*w*X+u**2*XXX-sig*u*Zx
          +sig*other*X+sig*u*(Zx-sig*u*XXX))
    check(f"F transport {sig:+d}", DF-sig*R*X)
    check(f"flux ratio {sig:+d}", 2*u*(directional(1/R, -sig)-sig*w/R)
          -other**2/R**2+1)
a, b, h0 = s.symbols("a b h0")
total = s.Rational(4, 3)*(a**3-b**3)*(a-b)+(h0**-2-1)*a**4+(h0**2-1)*b**4
check("critical flux square", total-(a-b)**4/3-(h0*b**2-a**2/h0)**2)
e, power = s.symbols("e power")
minimum = power*((1+e)**(power-1)-1)*e-((1+e)**(power/2)-1)**2
check("critical exponent", minimum.diff(e, 2).subs(e, 0)/2-power*(3*power-4)/4)
v0, slope = s.symbols("v0 slope")
check("upper and lower graph flux", slope*(v0*slope)**3-(v0*slope)**4/v0,
      -slope*(-v0*slope)**3-(v0*slope)**4/v0)

# Full simultaneous flux in (22). Below X denotes u u_xx and z denotes u_t/u.
z, w, X, Z = s.symbols("z w X Z")
S, delta = z*z+w*w, z*z-w*w
g = w**3*(1-2*z**4/S**2)/3
check("correction derivatives", g.diff(w)-w**2*(1-2*z**4/S**2)-8*w**4*z**4/(3*S**3),
      g.diff(z)+8*w**5*z**3/(3*S**3))
div = g.diff(w)*X+g.diff(z)*(Z-z*w)
out = 0
for i in (1, -1):
    ri, rj = z+i*w, z-i*w
    fi, fj = Z+i*X, Z-i*X
    U, V = s.symbols("U V")
    N = U**2+i*V**2*U/2+V**4/4
    check(f"numerator sign {i:+d}", N-(U+i*V**2/4)**2-3*V**4/16)
    dN = N.diff(U)*i*ri*X+N.diff(V)*fj
    raw = dN/ri-i*V*(rj+ri)*N/ri**2
    div += raw.subs({U: fi, V: w})
    out += N.subs({U: Z, V: w})
check("coefficient on returning graph", out-w**4/3-2*Z**2-w**4/6)
Q = s.cancel(div*delta**2*S**3/4)
zero = {X: 0, Z: 0}
M = s.Matrix([[Q.diff(X, 2), Q.diff(X, Z), Q.diff(X).subs(zero)],
              [Q.diff(X, Z), Q.diff(Z, 2), Q.diff(Z).subs(zero)],
              [Q.diff(X).subs(zero), Q.diff(Z).subs(zero), 2*Q.subs(zero)]])/2
vec = s.Matrix([X, Z, 1])
check("quadratic reconstruction", Q-(vec.T*M*vec)[0])
targets = [S**3*(w**4+w**2*z**2+2*z**4)/2,
           w**2*delta**2*S**6*(w**2+2*z**2)/4,
           w**8*z**4*delta**4*S**3*(27*w**8+191*w**6*z**2+485*w**4*z**4
                                      +425*w**2*z**6+168*z**8)/288]
for k, target in enumerate(targets, 1):
    check(f"leading principal minor {k}", M[:k, :k].det()-target)
print(f"{count} exact checks passed")
