"""20261217q1, paper 23. Exact local identities, powers and integral formulas.

Python 3.9+ and SymPy. These tests do not check analytic comparison,
convergence, the uniformity of estimates, or the existence of a solution.
"""
from sympy import (Function, Rational as Q, diff, exp, log, simplify,
                   sqrt, symbols)


def check(lhs, rhs=0):
    residue = simplify(lhs - rhs)
    if residue != 0:
        raise AssertionError(residue)


x, t = symbols("x t", real=True)
N, lam, r, d, q = symbols("N lambda r d q", positive=True)
g = Function("g")(x, t)
# In (8) the physical time and space derivative multipliers are
# lambda and lambda/N respectively.
check(N*lam**2*g.diff(t, 2) - (N*g)**2*N*(lam/N)**2*g.diff(x, 2),
      N*lam**2*(g.diff(t, 2)-g**2*g.diff(x, 2)))
check(lam*(d*lam/N)**Q(1, 4), lam**Q(5, 4)*N**(-Q(1, 4))*d**Q(1, 4))
check(lam*N*sqrt(d*lam/N), lam**Q(3, 2)*sqrt(N*d))
print("Sec. 5, 20: PDE scaling and both physical seminorm factors OK")

u = Function("u", positive=True)(x, t)
p, w = u.diff(t), u.diff(x)
E, W, P, V = (Function(j)(x, t) for j in ("E", "W", "P", "V"))
phi = Function("phi")(x, t)
a, b, c = symbols("a b c", real=True)
F = u-a*t-b*x-c
pde = {p.diff(t): u**2*w.diff(x)}


def D(s, expr):
    return expr.diff(t)+s*u*expr.diff(x)


def L(expr):
    return expr.diff(t, 2)-(u**2*expr.diff(x)).diff(x)


def R(s):
    return p+s*u*w


check(D(-1, u), R(1)-2*u*w)
check(D(-1, R(1)).subs(pde), w*R(1)-2*u*w**2)
for s in (-1, 1):
    check(D(-s, R(s)).subs(pde), s*w*R(-s))
    check(D(-s, D(s, E))-L(E),
          (p/u+s*w)*(D(s, E)-D(-s, E))/2)
    check((D(s, P)-s*u*D(s, W)).subs({W.diff(t): P.diff(x),
                                       P.diff(t): u**2*W.diff(x)}))
print("Sec. 5, 12: signed characteristics, comparison and P transport OK")

ampl = 1/sqrt(u)
check(L(ampl).subs(pde), (3*(p/u)**2+w**2)*ampl/4)
for s in (-1, 1):
    phit = -s*u*phi.diff(x)
    rule = {phi.diff(t, 2): -s*p*phi.diff(x)-s*u*phit.diff(x),
            phi.diff(t, x): phit.diff(x), phi.diff(t): phit}
    check((phi.diff(t)**2-u**2*phi.diff(x)**2).subs(rule))
    check((ampl*L(phi)+2*(ampl.diff(t)*phi.diff(t)
                           -u**2*ampl.diff(x)*phi.diff(x))).subs(rule))
    check(D(s, log(phi.diff(x))).subs(rule), -s*w)
print("Sec. 11-12: phase, amplitude residual and label derivative OK")

b0 = (p-V)/u
for s in (-1, 1):
    check(D(-s, w+s*b0).subs(pde),
          (w-s*p/u)*b0+V.diff(x)-s*V.diff(t)/u)
    check(D(-s, D(s, F)/sqrt(u)).subs(pde),
          -(p-s*u*w)*D(-s, F)/(2*u**Q(3, 2)))
print("Sec. 15, 17: smoothed velocity system and affine subtraction OK")

check(sqrt(d)*(1/d)**Q(1, 4), d**Q(1, 4))
check((1/d)**(-Q(1, 4)), d**Q(1, 4))
check(d/q*(q**-2)**Q(1, 4), d*q**(-Q(3, 2)))
check((r**(-Q(3, 2))*d*sqrt(r)).subs(r, sqrt(d)), sqrt(d))
check(r**(-Q(1, 2))*sqrt(r*d), sqrt(d))
check(d/sqrt(sqrt(d)), d**Q(3, 4))
print("Sec. 13-17: dyadic cutoffs and outgoing error powers OK")

M = Function("M", positive=True)(t)
check(diff(t-1/M, t), (M+diff(log(M), t))/M)
ell = 1-log(r)
check(diff(log(1+log(1+q)), q),
      (r/(r*ell*(1+log(ell)))).subs(r, exp(-q)))
beta = symbols("beta", positive=True)
check(beta/(beta-1), 1+1/(beta-1))
print("Sec. 21-25: Stieltjes integrand, iterated log and rate exponent OK")

# Weighted seminorm in physical coordinates and the reverse rescaling
# used at a first time of large slope. The minimal phase is 1/(P0*lam)
# up to an absolute factor.
P0, K, a0 = symbols("P0 K a0", positive=True)
check(sqrt(N*a0)*lam*sqrt(d*lam/N)/sqrt(a0), lam**Q(3, 2)*sqrt(d))
check(P0*sqrt(N*d/lam)/(lam*sqrt(N)), P0*sqrt(d)/lam**Q(3, 2))
p_error = P0*sqrt(N*d/lam)/(lam*N*sqrt(d))
check(p_error, P0/(lam**Q(3, 2)*sqrt(N)))
check(p_error.subs(N, 1/(P0*lam)).subs(lam, K*P0**2), 1/(K*sqrt(P0)))
print("Sec. 26-29: weighted slope and first hitting time rescaling OK")
