#!/usr/bin/env python3
"""20261217q1, note 55. Exact algebra and a separate floating-point check.

Run with Python 3.9+, SymPy, NumPy and SciPy. The saved collocation
vector is input to a diagnostic. No numerical result is used in the proof.
"""
import sympy as sp
import numpy as np
from numpy.polynomial.chebyshev import chebvander, chebder, chebval
from scipy.integrate import solve_ivp


def check_algebra():
    def check(name, residual):
        if sp.cancel(sp.expand(residual)) != 0:
            raise ArithmeticError(name)
        print(name, "PASS")

    z, b, bp, r, d, e, E, nu = sp.symbols("z b bp r d e E nu")
    v, vz, vs, vzz, vzs, vss = sp.symbols("v vz vs vzz vzs vss")
    # In scaled spatial coordinates X'(z)=Q(z), Q'/Q=-z, r'=1+zr.
    drift = b*r
    adv = vs + drift*(vz-z*v)
    Dt_adv = (sp.diff(adv, b)*bp + sp.diff(adv, v)*vs
              + sp.diff(adv, vs)*vss + sp.diff(adv, vz)*vzs
              + drift*(sp.diff(adv, r)*(1+z*r) + sp.diff(adv, z)
                       + sp.diff(adv, v)*vz + sp.diff(adv, vs)*vzs
                       + sp.diff(adv, vz)*vzz - z*adv))
    elliptic = vzz-z*vz-v
    eq = vss+2*d*(vzs-z*vs)+b*vs+e*(vz-z*v)-E*elliptic
    check("physical coordinates (4)", Dt_adv+b*adv-v**2*elliptic
          - eq.subs({d: drift, e:(bp+2*b*b)*r, E:v*v-drift**2}))

    J, p, c, o, L, M, W, X = sp.symbols("J p c omega L M W X")
    zz, zs, ss = sp.symbols("hzz hze hee")
    G = J*ss+L
    B = J*zs+M
    H = o**2-2*d*o*c-E*c**2
    rhs = (H*L+2*(E*c+d*o)*M+(b-2*d*z)*p+(e+E*z)*X+(E-e*z)*W)
    lhs = eq.subs({vss:o**2*G, vzs:o*(B-c*G), vzz:J*zz-2*c*B+c*c*G,
                   vs:p, vz:X, v:W})
    check("moving time graph (8)", lhs-rhs+J*(E*zz-2*(E*c+d*o)*zs-H*ss))

    A, Az, C, Cz, Ce, w, u, t, rho = sp.symbols("A Az C Cz Ce w wz we rho")
    g = u-2*C*t
    energy_z = Az*g*g/2+A*g*(zz-2*Cz*t-2*C*zs)+t*zs+rho*w*u
    flux_eta = (zs-Ce*t-C*ss)*t+(u-C*t)*ss
    source = A*(zz-2*C*zs)-ss
    check("energy and flux (9)", energy_z-flux_eta
          - ((source-2*A*Cz*t)*g+Az*g*g/2+Ce*t*t+rho*w*u))
    x = sp.symbols("x", positive=True)
    area = sp.sqrt(2)*sp.integrate(1/sp.sqrt(1-x**2), (x, 0, 1))  # x = Y**2
    check("one oscillation between zeros (3)", sp.simplify(area-sp.pi/sp.sqrt(2)))


# Rows are spatial nodes. First u, then v, then the logarithmic rate c.
# On 0 <= theta <= pi use sigma' = exp(-c theta), u = exp(c theta) U,
# v = exp(2c theta) V. U,V have opposite endpoint values on each row.
CANDIDATE = np.array([
    1.0535730239894303, 1.050336591640126, 0.9338020738532313, 0.8529097231956971,
    0.09493608205571949, -0.7239588925357506, -0.9263550350907267, -1.0319067172976109,
    0.950174801581721, 0.9863607138748403, 0.9490995245382698, 0.6893347694632505,
    0.4211313632393356, -0.3043468516826851, -0.8918122461799401, -0.9531646289340239,
    0.8084768317934241, 0.8575672434200755, 0.8218511667126716, 0.6434216219184278,
    0.47883203398557384, 0.3569448598265457, -0.32296948970787537, -0.7493301713176898,
    0.23105515944936375, 0.6368975737939618, 0.7817009917200579, 0.6948506276202063,
    0.41006470333595835, 0.26680169983816177, 0.21356181974164, -0.14389932056285423,
    0.02627969701480978, 0.5044274183855035, 0.8049689078494452, 0.687680420438791,
    0.46449919116450666, 0.1062403473124743, 0.18767312730681995, 0.034601747858460805,
    0.01627635859622562, -0.4991179399316215, -0.36119644679599827, -0.6939042896165483,
    -1.7991854781711276, -0.6382437623682917, -0.1528456255090088, -0.1820874402530016,
    -0.22698140728823984, -0.11887465791693953, -0.6362135925839659, -0.7078541589427505,
    -0.6521824135090504, -1.5207444280928804, -0.4373165014452907, 0.2920951692638558,
    0.5417557728795859, -0.4995598513741199, -0.5873423223584321, -0.49735146289269455,
    -0.3086977436511036, -0.8347349017936585, -1.6269953325849515, -0.9785186051252718,
    1.4832358075645042, 0.48540191519974946, -0.2960021391155511, -0.23969099256965523,
    -0.6667787341137364, 0.032758851323653776, -0.955220341841347, -1.3783417512996265,
    1.1295992702361415, 0.885914747788739, -0.18052028693436814, -0.3213099505858521,
    -0.4751196312963481, -0.26713349539011405, -0.5387359737882816, -1.0908997872035886,
    -0.2443251533267346,
])


def space(m):
    y = np.sin(np.pi*np.arange(m)/(2*m-2))
    basis = chebvander(y, 2*m-2)[:, ::2]
    coeff = np.eye(2*m-1)[:, ::2]
    def derivative(order):
        vals = chebval(y, chebder(coeff, m=order))
        return np.linalg.solve(basis.T, vals).T
    return y, basis, y[:, None]*derivative(1), derivative(2)


def extract():
    n, m = 8, 5
    nodes = -np.cos(np.pi*(np.arange(n)+0.5)/n)
    endpoints = chebvander(np.array([-1., 1.]), n)
    # Degree n with n values and one antiperiodic endpoint constraint.
    inverse = np.linalg.inv(np.vstack((chebvander(nodes, n),
                                       endpoints.sum(axis=0))))[:, :-1]
    dt = chebval(nodes, chebder(np.eye(n+1))).T@inverse*(2/np.pi)
    U, V = CANDIDATE[:-1].reshape(2, m, n)
    c = CANDIDATE[-1]
    _, basis, D, DD = space(m)
    h = U[-1]
    res_u = U@dt.T+c*U+h*(D@U)-V
    res_v = V@dt.T+2*c*V+h*(V+D@V)-U**2*(DD@U)
    u, v = (np.array([U, V])@(endpoints[0]@inverse))
    err = np.linalg.norm(np.r_[res_u.ravel(), res_v.ravel(), u[-1]])
    if err > 1.e-10 or v[-1] <= 0:
        raise ArithmeticError("wrong collocation data")
    lam = np.sqrt(v[-1])
    init = np.array([u/lam, v/lam**2])
    coeff = np.linalg.solve(basis, init.T)
    decay = sum(a*np.pi/(1-i*i) for i, a in enumerate(inverse@h) if i % 2 == 0)
    L = -np.expm1(-np.pi*c)*lam/c
    amp = np.exp(np.pi*c)
    target = [L, np.exp(-decay), -amp*init[0, 0], -amp**2*init[1, 0]]
    print("floating point only: collocation residual below 1e-10")
    print("m     L        R(L)     u(0,L)    v(0,L)")
    print("fit", *(f"{a:.5f}" for a in target))
    return coeff


def propagate(coeff, m):
    y, _, D, DD = space(m)
    start = (chebvander(y, 8)[:, ::2]@coeff).T.ravel()
    def ode(s, state):
        u, v = state[:-1].reshape(2, m)
        d = u[-1]
        return np.r_[v-d*(D@u), u**2*(DD@u)-d*(v+D@v), -d]
    def down(s, state):
        return state[m-1]
    down.terminal, down.direction = True, -1
    sol = solve_ivp(ode, (0., 10.), np.r_[start, 0.], events=down,
                    method="DOP853", rtol=1.e-10, atol=1.e-12)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ArithmeticError("missing terminal event")
    hit = sol.y[:, -1]
    values = np.array([sol.t[-1], np.exp(hit[-1]), hit[0], hit[m]])
    print(f"{m:3d}", *(f"{a:.5f}" for a in values))
    if np.max(abs(values-[4.64869, .21696, -.08183, -.14811])) > 1.e-4:
        raise ArithmeticError("independent evolution outside regression tolerance")


if __name__ == "__main__":
    check_algebra()
    initial = extract()
    for size in (16, 32, 48):
        propagate(initial, size)
    print("Numerical mismatch reproduced. No PDE existence claim from the grid.")

