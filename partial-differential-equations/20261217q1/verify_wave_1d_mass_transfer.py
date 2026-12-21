"""20261217q1, study 80. Exact algebraic and Fourier-mode checks.

Python 3.9+ and SymPy. The norm bounds, limits, propagation domains,
and bounds uniform in the number of layers require the written proofs.
"""
import sympy as s

count = 0


def check(label, *residuals):
    global count
    for r in map(s.sympify, residuals):
        expr = s.expand_complex(r) if r.has(s.I) else s.factor(r)
        if s.simplify(expr) != 0:
            raise AssertionError((label, r))
    count += 1
    print(label, "PASS")


# u=|U|, W=U_x. Use independent W-jets subject to the divergence wave.
u, A, B = s.symbols("u A B", positive=True)
p, w, X, Z, W, Wt, Wx, Wtx, Wxx = s.symbols(
    "p w X Z W Wt Wx Wtx Wxx", real=True)


def deriv(f, values):
    return sum(f.diff(x)*dx for x, dx in zip((u, p, w, W, Wt, Wx), values))


def dt(f):
    return deriv(f, (p, u**2*X, Z, Wt, u*u*Wxx+2*u*w*Wx, Wtx))


def dx(f):
    return deriv(f, (w, Z, X, Wx, Wtx, Wxx))


K = (3*(p/u)**2+w**2)/4
V = s.sqrt(u)*W
for field in (s.sqrt(u), V):
    lhs = dt(dt(field)/u)-dx(u*dx(field))
    check(f"potential for {field}", lhs+K*field/u)

beta = s.symbols("beta", real=True)
vt, vx = s.symbols("vt vx", real=True)
for a in (-1, 1):
    q = (dt(V)-a*u*dx(V))/(2*u)
    check(f"transport {a}", dt(q)+a*dx(u*q)+K*W/(2*s.sqrt(u)))
    G = p-a*u*W
    # U is positive for this jet check. Negative U changes both W and G.
    G = G.subs(W, w)
    der = lambda f: dx(f)+beta*dt(f)
    wq = q.subs({W:w, Wt:Z, Wx:X})
    correction = (G*der(u)/(4*u**s.Rational(3, 2)) +
                  a*w*der(u)/(2*s.sqrt(u)) +
                  (1-a*u*beta)*(p/u-a*w)*w/(4*s.sqrt(u)))
    check(f"primitive on a curved section {a}",
          (1-a*u*beta)*wq-der(G/(2*s.sqrt(u)))-correction)
    check(f"initial density {a}", wq.subs({p:0, Z:0})+a*dx(s.sqrt(u)*w)/2)

    for eps in (-1, 1):
        Va = A*(vx-eps*vt/u)
        Vb = B*(vx+eps*vt/u)
        # r=b-a, y=(a+b)/2 in graph labels.
        Vr, Vy = (Vb-Va)/2, Vb+Va
        flux = (A+B-a*eps*(B-A))*(vt-a*u*vx)/(2*u)
        check(f"oriented trace {a} {eps}", flux-eps*(Vr-eps*a*Vy/2))
        ray = (eps*dt(V)+a*u*dx(V))/u
        mixed = A*B*a*w*ray/u+B*A*(a*dx(ray)-eps*dt(ray)/u)
        check(f"label potential {eps}, orientation {a}",
              mixed-A*B*K*V/u**2)

    pi, h, rho = s.symbols("pi h rho", positive=True)
    # Here X=u_xx. Use Q_a for the signed derivative of pi+a h.
    j0 = (pi*pi-h*h)/pi
    Q = wq.subs({p:-pi, u:rho, w:h/rho})*(1-a*h/pi)/j0
    # Derivatives of -u_t and u u_x on t=tau(x), tau'=w/pi.
    d_pi = -Z-rho*rho*X*h/(rho*pi)
    d_h = rho*X+h*Z/pi
    check(f"entrance relation {a}", (d_pi+a*d_h)/j0+(Z-a*rho*X)/(pi+a*h),
          -2*s.sqrt(rho)*Q-h/(2*rho**2)-(d_pi+a*d_h)/j0)

F, C1, C2, Fab = s.symbols("F C1 C2 Fab", positive=True)
v = F**s.Rational(1, 4)
check("mixed derivative of the fourth root",
      (-C1*C2*v.diff(F, 2)+Fab*v.diff(F))/v-Fab/(4*F)-3*C1*C2/(16*F**2))
x, k = s.symbols("x k", positive=True)
phi, dphi = s.symbols("phi dphi", real=True)
a0 = s.Rational(1, 4)
connection = s.Matrix([[2,-4],[3*a0,-2]])
check("connection squared", *(connection*connection-s.eye(2)))
for d in (a0, 3*a0):
    sign = 1 if d == a0 else -1
    check(f"indicial exponent {d}", d*(d-1)+3/s.Integer(16))
    f = s.Matrix([1,d])
    check(f"matching {d}", *(connection*f-sign*f))
    # Frobenius coefficients in the columns normalized at zero.
    b = s.Integer(1)
    for n in range(1, 9):
        prev = b
        b = -b/(2*n*(2*n+2*d-1))
        check(f"mode {d} order {2*n}",
              ((2*n+d)*(2*n+d-1)+3/s.Integer(16))*b+prev)
    for tau in (-1, 1):
        j = s.I*tau
        check(f"rotating derivative {d} {tau}",
              -j*(dphi+j*phi)-(1-d*(d-1)/x**2)*phi+j*dphi+
              3*phi/(16*x*x))
for tau in (-1, 1):
    M = s.Matrix([[s.I*a*tau*s.exp(-s.I*a*tau*s.pi*d/2)
                   for d in (a0, 3*a0)] for a in (1,-1)])
    T = s.Matrix([[-s.I*tau,-s.sqrt(2)],[-s.sqrt(2),s.I*tau]])
    check(f"phase change {tau}", *(T*M-M*s.diag(1,-1)))
    check(f"scattering involution {tau}", *(T*T-s.eye(2)))

# The actual ray bundle in sections 19-21.
z, N, F0 = s.symbols("z N F0", positive=True)
D = s.sqrt(1-k**4)
dz = lambda f: f.diff(z)-z*F0*f.diff(F0)+z*k*f.diff(k)
speed = N**2*F0*D/s.sqrt(2)
h0 = -N**2*F0*k**2*z
J = (speed**2-h0**2)/speed
db = 1+dz(s.asin(k*k))/s.sqrt(2)
check("optical profile", dz(F0)/F0+z, dz(dz(F0)/F0)+1)
check("level-set invariance", dz(N*k*F0))
check("input Jacobian", db-1-s.sqrt(2)*z*k*k/D)
check("two density derivatives", dz(speed)+N**2*F0*z*(1+k**4)/(s.sqrt(2)*D),
      dz(h0)+N**2*F0*k*k*(1+z*z))
check("bundle compression", J*F0/db-N*N*F0**2*(D-s.sqrt(2)*z*k*k)/s.sqrt(2))
check("residual optical distance", s.diff(s.asin(k*k)/s.sqrt(2),k)-s.sqrt(2)*k/D)
check("bundle mass scale", N**3*N**(-6*a0)-N**(6*a0))
check("normalized mass scale", (N**(6*a0)*F0)**2/(N**2*F0**2)-N)
print(f"{count} exact checks passed")
