"""Study 81, 20261217q1. Run with Python 3.9+ and SymPy.

Exact algebra, finite polynomial tests and finite path sums only.
These checks do not establish analytic bounds or the existence of solutions.
"""
import sympy as s

count = 0


def check(label, *residuals):
    global count
    for r in residuals:
        if s.simplify(s.expand(r)) != 0:
            raise AssertionError((label, r))
    count += 1
    print(label, "PASS")


q = s.Rational(1, 4)
F, A, B, r, u = s.symbols("F A B r u", positive=True)
P, M = s.symbols("P M", real=True)   # R_+, R_-
h = (P-M)/2
C1, C2 = 2*A*M, 2*B*P
Ab = A*B*h/F
Ba = Ab
Mb = -C2*h/(2*F)
Pa = -C1*h/(2*F)
check("mixed F derivatives",
      2*(Ab*M+A*Mb)+4*A*B*h*h/F, 2*(Ba*P+B*Pa)-4*A*B*h*h/F)
check("slope of time section", -A/u+(A/B)*(B/u), A+B*(A/B)-2*A)
check("renormalized derivative along b",
      Mb*F**(-q)-q*M*C2*F**(-1-q)+q*C2*P*F**(-1-q))
check("renormalized derivative along -a",
      -Pa*F**(-q)-q*P*C1*F**(-1-q)+q*C1*M*F**(-1-q))
check("signs of the two logarithmic derivatives",
      Ab/A-B*(P-M)/(2*F), -Ba/B-A*(M-P)/(2*F))
G = B*F**(-3*q)
check("kernel derivative", G.diff(B)*Ba-G.diff(F)*C1
      -B*F**(-7*q)*(A*h+3*C1/4))

# The two kernels in (10). The even normalized beta moments are exact.
y, z = s.symbols("y z", real=True)


def mean(poly, alpha):
    out = 0
    for (n,), coeff in s.Poly(poly, z).terms():
        if not n % 2:
            out += coeff*s.rf(2*q, n//2)/s.rf(6*q-alpha, n//2)
    return out


for n in range(9):
    g = (y+r*z/2)**n
    for alpha in (q, 3*q):
        profiles = {}
        for sigma in (-1, 1):
            val = mean((z+sigma)*g.diff(y), alpha)
            profiles[sigma] = (mean(g, alpha)+r*val if alpha == q
                               else s.sqrt(r)*val)
        for sigma, profile in profiles.items():
            L = profile.diff(r)-sigma*profile.diff(y)/2
            check(f"linear mode n={n} alpha={alpha} family={sigma}",
                  L-(profile-profiles[-sigma])/(4*r))

for sigma in (-1, 1):
    for tau in (-1, 1):
        for alpha, sign in ((q, 1), (3*q, -1)):
            phi = s.pi*alpha*sigma*tau
            check(f"endpoint inversion {sigma} {tau} {alpha}",
                  s.sqrt(2)*(s.cos(phi)-s.I*s.sin(phi))+s.I*sigma*tau-sign)

# Incoming system at lambda>0. The prime on p,l is -d/d(lambda).
lam, lam0, beta = s.symbols("lam lam0 beta", positive=True)
p = (lam/lam0)**q
k, ell = q/lam, q*p/lam
lp = -ell.diff(lam)
check("damping exponents", -p.diff(lam)+k*p, lp-3*k*ell,
      -(p*p).diff(lam)+2*k*p*p,
      -(p-p*p).diff(lam)+2*k*(p-p*p)-ell)
check("comparison margin",
      lp+beta*ell-(k*ell+(lp+beta*ell)/2)-(k+beta)*ell/2)

ga, gb, ha, hb, db = s.symbols("ga gb ha hb db")
for a in (-1, 1):
    G1, G2 = ha+ell*gb/(2*a), hb-ell*ga/(2*a)
    # ha,hb are derivatives of H. D_a g_{-a}=-2a db.
    lhs = k*(hb-ha)+ell*db+((lp+beta*ell)*gb-2*a*ell*db)/(2*a)
    check(f"corrected derivative {a}", lhs-k*(G2-G1)
          -(k*ell*(ga+gb)+(lp+beta*ell)*gb)/(2*a))

v, w, X, Z, slope = s.symbols("v w X Z slope", real=True)
energy = (v*v+u*u*w*w)/2
flux = v*w
dx_energy = energy.diff(u)*w+energy.diff(v)*Z+energy.diff(w)*X
dt_flux = flux.diff(v)*u*u*X+flux.diff(w)*Z
check("exterior derivative", dx_energy-dt_flux-u*w**3)
check("upper pullback", (flux+energy*slope).subs({u: 0, w: -v*slope})
      +v**2*slope/2)
check("incoming pullback", flux-energy*w/v-(v*v-u*u*w*w)*w/(2*v))
check("monotonicity on x'=-u", h*M/u/s.sqrt(u)-P*M/(2*u**(3*q*2))
      +M*M/(2*u**(3*q*2)))

# Fourier signs for a crossing. t is the phase of the positive translation.
t = s.Symbol("t", nonzero=True)
for tau in (-1, 1):
    H = -s.I*tau
    R = s.Matrix([[s.sqrt(2)*t, H], [-H, s.sqrt(2)/t]])
    W = s.diag(1, H)
    positive = s.Matrix([[s.sqrt(2)*t, 1], [1, s.sqrt(2)/t]])
    check(f"positive path matrix {tau}", *list(W*R*W.inv()-positive))

# Track collisions of paths at integral positions, with and without cutoffs.
for cut in (False, True):
    paths = {(0, 1): s.Integer(1)}
    orig = {(0, 1): s.Integer(1)}
    for step in range(1, 10):
        nxt, raw = {}, {}
        for (x, a), amp in paths.items():
            factor = max(0, 5-abs(x))*s.Rational(1, 5) if cut else 1
            for dest, weight in (((x+a, a), s.sqrt(2)), ((x, -a), 1)):
                sign = 1 if dest[1] == a else -a*(-s.I)
                nxt[dest] = nxt.get(dest, 0)+factor*amp*weight
                raw[dest] = raw.get(dest, 0)+factor*orig[x, a]*weight*sign
        residuals = [(1 if a == 1 else -s.I)*raw[x, a]-amp
                     for (x, a), amp in nxt.items()]
        if not cut:
            residuals.append(sum(nxt.values())-(1+s.sqrt(2))**step)
        check(f"paths cut={cut} k={step}", *residuals)
        paths, orig = nxt, raw

print(f"{count} exact checks passed")
