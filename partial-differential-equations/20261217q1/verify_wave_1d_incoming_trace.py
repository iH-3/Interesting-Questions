"""20261217q1, study 79. Run with Python 3.9+ and SymPy.

Check algebra and scaling only. The comparison of solutions, convergence
of transport kernels, integral estimates and the example are proved in
the manuscript, not inferred from computations.
"""
import sympy as s

n_checks = 0


def verify(label, *residuals):
    global n_checks
    for residual in residuals:
        if s.simplify(s.factor(residual)) != 0:
            raise AssertionError((label, residual))
    n_checks += 1
    print(label, "PASS")


def power(label, expression, variables, exponents):
    verify(label, expression - s.prod(x**e for x, e in zip(variables, exponents)))


q = s.Rational(1, 4)
t, r, r0, d, e, ell, m, mu, K = s.symbols("t r r0 d e ell m mu K", positive=True)
verify("trace window", s.integrate(1/t, (t, s.Rational(1, 2), 1))-s.log(2))

# y = V < 0.  P = V_t, h = y V_x, X = y V_xx, Z = V_xt.
P, h, X, Z = s.symbols("P h X Z")
j = P-h**2/P
A, B = (Z-h*X/P)/j, (X-h*Z/P)/j
Pr, hr = X/P, h/(2*r)+Z/P
verify("inverse jets", P*A+h*B-Z, P*B+h*A-X)
verify("inverse equations", Pr-h*A/P-B, hr-h*B/P-A-h/(2*r))
jr = j.diff(P)*Pr+j.diff(h)*hr
verify("drift derivative", jr/j-(B/P-h*A/P**2)+h**2/(r*(P**2-h**2)))
verify("fixed x integrand", (hr-h/(2*r))-(A+h*B/P))
verify("projection along fixed x", (1-h/P)*(A-B)/2+(1+h/P)*(A+B)/2-Z/P)

L, R, f, g, H, u, w, rho = s.symbols("L R f g H u w rho")
z = (L+R)/2
for a in (-1, 1):
    F, G = A-a*B, A+a*B
    verify(f"two speeds {a}", B-a*A+a*F, -a*B/(2*r)-(F-G)/(4*r))
    verify(f"transverse factor {a}", a*(a-h/P)-(1-a*h/P))
    verify(f"flux pullback {a}", (P-a*h)*F-(Z-a*X),
           j/(1+a*h/P)-(P-a*h))
    Jacobian = j*H/(1+a*h/P)
    terminal_r = (-P+a*h)/rho
    verify(f"entrance error {a}", -H*terminal_r/(2*Jacobian)-1/(2*rho))

    # Positive phase: f = Y_a, g = Y_{-a}; H is the derivative at fixed time.
    # Along x'=-a u, w' = Y_{-a}, L' = -z R and a w = (L-R)/2.
    def dot(expr):
        return (expr.diff(u)*R*u-expr.diff(H)*a*w*H
                -expr.diff(L)*z*R+expr.diff(f)*L*(f-g)/2+expr.diff(w)*g)

    J = H/s.sqrt(u)
    on_ray = {w: a*(L-R)/2}
    verify(f"flow derivative {a}", (dot(J)+L*J/2).subs(on_ray))
    verify(f"convexity {a}", (dot(-L*J/2)-J*(L**2+L*R+R**2)/4).subs(on_ray))
    verify(f"signed transport {a}", (dot(J*f)-dot(J)*dot(w)).subs(on_ray))
    verify(f"first integral variation {a}", (dot(H*L/u)+2*H*z*z/u).subs(on_ray))
    # Test (15) by direct substitution in the integration-by-parts identity.
    verify(f"integrated signed variation {a}",
           (dot(J*f+L*J*w/2)+J*w*(L**2+L*R+R**2)/4).subs(on_ray))

# A first change at residual time d gives mass d^(1/4) and density d^(-3/4).
surv = (r/r0)**q
verify("switch law", surv.diff(r)-surv/(4*r),
       s.integrate(surv/(4*r), (r, 0, r0))-1)
verify("one dyadic band", s.integrate(1/(4*r), (r, d/2, d))-s.log(2)/4)
mass = (d/r0)**q
peak = mass/d
power("quadratic interaction", peak*(e/r0)**q, (r0, d, e), (-2*q, -3*q, q))
power("quadratic summation", peak*mass, (r0, d), (-2*q, -2*q))
power("weak velocity balance", (mass+peak*ell).subs(d, ell)/2,
      (r0, ell), (-q, q))
w_peak, w_mass = peak*s.sqrt(d), mass*s.sqrt(d)/m**2
power("quartic diagonal", w_peak**3*w_mass, (m, r0), (-2, -1))
power("weak slope balance", ((w_peak*ell+w_mass)/2).subs(d, m*m*ell),
      (m, r0, ell), (-2*q, -q, 3*q))
power("vertical unswitched term", mass/s.sqrt(d), (d, r0), (-q, -q))
power("velocity measure conversion", m**(-2)*(m/r0**q)**s.Rational(4, 3),
      (m, r0), (-s.Rational(2, 3), -s.Rational(1, 3)))
# Sum over the smallest scale, then the middle two, by rescaling each
# of d2/d1, d3/d2, d4/d3. Each ratio is dyadic in (0,1].
x2, x3, x4 = s.symbols("x2 x3 x4", positive=True)
ordered = w_peak*w_peak.subs(d, d*x2)*w_peak.subs(d, d*x2*x3)
ordered *= w_mass.subs(d, d*x2*x3*x4)
power("ordered quartic exponents", ordered, (m, r0, x2, x3, x4),
      (-2, -1, q, 2*q, 3*q))
power("Lorentz matrix, d<=e", d*s.sqrt(e)/(d*e)**(3*q), (d, e), (q, -q))

# Exact calculations for the family of smooth compactly supported data.
zeta = s.symbols("zeta", real=True)
base = s.exp(-zeta**2/2)
der = base.diff(zeta)/base
verify("background derivatives", der+zeta, base*der.diff(zeta)/base+1)
a0, a1 = s.symbols("a0 a1")
energy = 2*a1**2+a0**4
verify("background oscillator", energy.diff(a0)*a1-energy.diff(a1)*a0**3)
verify("optical travel", s.sqrt(2)/2*s.integrate(1/s.sqrt(1-t*t), (t, 0, 1))
       -s.pi/(2*s.sqrt(2)))
# Keep a switch at r in [d,2d] and then stay in that direction until d/4.
prob = s.integrate(surv/(4*r)*(d/(4*r))**q, (r, d, 2*d))
verify("annular mass", prob-(d/(4*r0))**q*s.log(2)/4)
power("annular L", (mu*d**q)**2/d, (mu, d), (2, -2*q))
power("annular G", (mu*d**q)**s.Rational(4, 3)/d**s.Rational(1, 3),
      (mu,), (s.Rational(4, 3),))
power("annular H", d*(mu*d**(-q))**4, (mu,), (4,))
a = s.symbols("a", positive=True)
power("multiscale lower bound", K*(K**(-1/a)*d**q)**2/s.sqrt(d),
      (K,), (1-2/a,))
verify("endpoint logarithms", 3*q*s.Rational(4, 3)-1, 4*q-1)
print(f"{n_checks} exact checks passed")
