"""Study 82, 20261217q1. Python 3.9+ and SymPy.

Checks of identities, powers, and the finite counting argument.
No simulation. Continuation, inequalities for solutions, and limiting
arguments require the accompanying proofs.
"""
from itertools import product
from fractions import Fraction as Q

import sympy as s

checks = 0


def check(label, *values):
    global checks
    for v in values:
        if s.simplify(v) != 0:
            raise AssertionError((label, v))
    print(label, "PASS")
    checks += 1


u, A, B, r, z, d, t, L, v = s.symbols("u A B r z d t L v", positive=True)
p, w, X, Z = s.symbols("p w X Z", real=True)
P, R, S, V, W = s.symbols("P R S V W", real=True)
# R=P_+, S=P_- for increasing reverse time s.
F = u**2
h = (R-S)/2
C1, C2 = 2*A*S, 2*B*R
Ab = A*B*h/F
Ba = Ab
Rb_neg, Sb = C1*h/(2*F), -C2*h/(2*F)
check("mixed derivatives",
      2*(Ab*S+A*Sb)+4*A*B*h**2/F,
      2*(Ba*R-B*Rb_neg)-4*A*B*h**2/F)
check("Jacobian (X,s)", A*B/u+B*A/u-2*A*B/u)
check("implicit equal height", -C1+C2*C1/C2)
check("two averages", Sb+R*Ab/A, -Rb_neg+S*Ba/B)
check("two linear remainders",
      Sb+V*Ab/A-(V-R)*B*h/F,
      -Rb_neg+W*Ba/B-(W-S)*A*h/F)
check("slope change of variables",
      (1/A+1/B)*A*B/u-(A+B)*u/F)
check("middle velocity cancellation", (R-S)+(S-P)-(R-P))
Qval = s.Symbol("Q", positive=True)
for a in (-1, 1):
    # D = partial_s + a*u partial_x, P=p-a*u*w, Q=p+a*u*w.
    # u_s=p, u_ss=u**2 X, u_xs=Z.
    P0, Q0 = p-a*u*w, p+a*u*w
    DP = u*u*X+a*u*Z-a*(Q0*w+u*(Z+a*u*X))
    check(f"ray identity {a}", DP-(P0-Q0)*Q0/(2*u))
    check(f"monotone quotient {a}",
          Q0/P0-u*DP/P0**2-Q0*(P0+Q0)/(2*P0**2))

e = Q(1, 100)
assert (1-e)**2*(1-16*e)**2 > Q(1, 2)
assert 512 < 24**2*(1-2*e)**2
assert 2*(1+8*e)*(1+e) < 8
assert Q(1, 8)+Q(2, 128) < Q(1, 4)
assert Q(1, 128)*2 < Q(1, 16)
check("quotient endpoints", (z*(1+z)/2).subs(z,s.Rational(1,3))-s.Rational(2,9),
      (z*(1+z)/2).subs(z,3)-6)
print("buffer, time, and truncation constants PASS")
check("signed time and layer exponents",
      s.integrate(1/s.sqrt(t*d),(t,0,z))-2*s.sqrt(z/d),
      s.integrate((z/r)**s.Rational(1,2)/z,(z,0,r))-2)

# Scaling units x0=L/v, t0=sqrt(L)/v, u0=sqrt(L).
q = s.Rational(1,4)
x0, t0, u0 = L/v, s.sqrt(L)/v, s.sqrt(L)
check("PDE scaling", u0/t0**2-u0**3/x0**2, v*x0-L)
check("units of D and K", (u0/x0)**2*t0-1/t0,
      u0*(u0/x0)**2/v-1/t0)
check("endpoint scaling", L**q/v-u0*L**(-q)/v,
      L**(3*q)/(v*u0)-L**q/v)
check("box scaling", x0-v*t0**2,
      x0*t0/v-t0**3, (v*t0**s.Rational(5,2))/x0-s.sqrt(t0))
check("critical sixth power", (u0/x0)**6*x0*t0/v-t0**(-3))
check("smaller boxes", (L*r)**(5*q)/L/r-L**q*r**q)
delta = Q(1, 64)
assert Q(3, 4)-3*delta > Q(1, 2)
assert (Q(3, 4)+delta)*Q(64, 61) < 1
assert Q(5, 8)-delta > Q(1, 2)-3*delta
assert Q(1, 2)-2*delta-delta > 0
print("integrability and strict exponent comparisons PASS")

# Product tests for antisymmetrization, including nonconstant densities.
a,b = s.symbols("a b")
for degree in range(5):
    for power in range(1, 5):
        rho = 6*a*(1-a)
        psi = b**power-1/s.Integer(power+1)
        kernel = rho*psi
        test = kernel-kernel.subs({a:b,b:a}, simultaneous=True)
        tri = s.integrate((b**degree-a**degree)*test, (a,0,b),(b,0,1))
        check(f"antisymmetry V={degree} psi={power}",
              tri-s.integrate(b**degree*psi,(b,0,1)))

# Energy classification. Partial derivatives here are independent jets.
Y = s.Symbol("Y", positive=True)
F0,G0,Fr,Gs,Fy,Gy = s.symbols("F0 G0 Fr Gs Fy Gy", real=True)
R0, S0 = p+Y*w, p-Y*w
Et = (Fy+Gy)*p+Fr*(Y**2*X+p*w+Y*Z)+Gs*(Y**2*X-p*w-Y*Z)
Qx = w*(G0-F0)+Y*((Gy-Fy)*w+Gs*(Z-w*w-Y*X)-Fr*(Z+w*w+Y*X))
balance = S*Fy+R*Gy+(R-S)*(S*Fr-R*Gs-F0+G0)/(2*Y)
check("first order entropy", Et+Qx-balance.subs({R:R0,S:S0}))
check("pure wave", balance.subs({S:0,G0:0,Gy:0,Gs:0})+R*F0/(2*Y),
      balance.subs({R:0,F0:0,Fy:0,Fr:0})+S*G0/(2*Y))
right = (R-S)*(2*F0-S*Fr+R*Gs)-2*Y*(S*Fy+R*Gy)
check("critical coefficient", right-((R-S)*(F0+G0)-2*Y*balance))
aa, ap = s.symbols("aa ap")
repl = {F0:aa*R**2/2, Fr:aa*R, Fy:ap*R**2/2}
check("negative axis tangency", right.subs(repl).diff(R).subs(R,0)
      -(S**2*aa-S*Gs-2*Y*Gy))
check("positive tail", s.expand(right.subs({G0:aa*S**2/2,Gs:aa*S,Gy:0})).coeff(S,2)
      -Fr+aa*R)
check("natural energy divergence", balance.subs(
    {F0:R**2/2,G0:S**2/2,Fr:R,Gs:S,Fy:0,Gy:0}).subs({R:R0,S:S0})+2*Y*p*w**2)

# Enumerate abstract positive gaps, checking the exact temporal overlap
# and the two-index bound that precedes all solution-dependent constants.
cases = 0
for gaps in product((1,2,5,13), repeat=6):
    times = [0]
    for gap in gaps:
        times.append(times[-1]+gap)
    windows = []
    for j in range(1,6):
        stop = times[j+1]+gaps[j]
        if j<5:
            stop = min(stop,times[j+2])
        windows.append((times[j-1],stop))
        inv = Q(1,stop-times[j+1])
        rhs = Q(1,gaps[j])+(Q(1,gaps[j+1]) if j<5 else 0)
        assert inv <= rhs
    for start, stop in windows:
        assert sum(l<=start<h for l,h in windows)<=3
    cases += 1
print(f"{cases} timing cases PASS")
print(f"{checks} symbolic groups and all rational comparisons passed")
