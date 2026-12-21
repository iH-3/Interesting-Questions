"""20261217q1, study 73. Algebraic identities only, Python 3 and SymPy."""
import sympy as s

count = 0


def check(label, expr):
    global count
    residue = s.factor(s.together(expr))
    if residue != 0:
        raise AssertionError((label, residue))
    print(label, "PASS")
    count += 1


u, L, m, lam, i, j = s.symbols("u L m lam A B", positive=True)
v, w, z, t = s.symbols("u_t u_x u_xt u_xx", real=True)


def dx(f):
    return w*f.diff(u) + z*f.diff(v) + t*f.diff(w)


def dt(f):
    return v*f.diff(u) + u**2*t*f.diff(v) + z*f.diff(w)


H, W = v/u**2, w/u
a, b = H-W, H+W
check("plus transport", (dt(a)+u*dx(a))/u+(b*b+3*a*b)/2)
check("minus transport", (dt(b)-u*dx(b))/u+(a*a+3*a*b)/2)
fa, fb = s.atan(a/lam), s.atan(b/lam)
K = W*(fb-fa) + lam*((b*b+3*a*b)/(lam**2+a*a)+(a*a+3*a*b)/(lam**2+b*b))/2
check("angle divergence", dt(fa+fb)+dx(u*(fa-fb))+u*K)
check("mixed logarithm", i*j*(W*a-(b*b+3*a*b)/2+2*H**2))

h, q, y = s.symbols("h q y", real=True)
a, b = h-q, h+q
M, N = 1+h*h+q*q, (1+a*a)*(1+b*b)
J = ((b*b+3*a*b)/(1+a*a)+(a*a+3*a*b)/(1+b*b))/2
check("angle denominator", N-M**2+4*h*h*q*q)
check("Jensen mean", s.integrate(1+(h+q*y)**2,(y,-1,1))/2-M+2*q*q/3)
check("rational remainder", J+2*q*q/M-4*h*h*(1+h*h)/N-8*h*h*q*q*(1+h*h)/(M*N))
check("angular gain", 2*q*q/(M-2*q*q/3)-2*q*q/M-4*q**4/(3*M*(M-2*q*q/3)))

p, ell, rho = s.symbols("p ell rho", real=True)
a, b = s.symbols("a b", real=True)
G = (1+ell**2)**(-s.Rational(1,3))
check("boundary primitive", G**3-s.diff(s.atan(ell),ell))
check("weight derivative", G.diff(ell)/G+2*ell/(3*(1+ell**2)))
check("monotone product", -(b*b+3*a*b)/2+s.Rational(3,2)*a*b+b*b/2)
# Cancel |a|^(-2/3) before expanding. psi(a)|a|^(2/3)=a on both signs.
lhs = -2*((b-a)*a/2+rho*a*b-(b*b+3*a*b)/6)
check("weighted flux", lhs-(a*a-2*rho*a*b+b*b/3))
check("coercivity", a*a-2*rho*a*b+b*b/3 - ((a-rho*b)**2+(s.Rational(1,3)-rho*rho)*b*b))
check("Holder weight", G**(-3)-1-ell**2)

# Use positive absolute values of the derivatives for the scaling identities.
V, X, r, E, length, mu, D = s.symbols("V X r E length mu D", positive=True)
R = X**2/(V+u*X)
check("intrinsic threshold scaling", R.subs({u:u/m,V:V*L/m**2,X:X*L/m}, simultaneous=True)-L*R)
check("rescaled b", (mu/(m*L))/(2*(r/L)**2)-(L/m)*mu/(2*r**2))
check("time times weak norm", (length*m/L)*(L/m)**2*(m/L)*E-length*E)
k0 = s.sqrt(E/length)
dist = length*k0**s.Rational(3,2)+3*E*k0**(-s.Rational(1,2))
check("weak L2 layer integral", dist-4*E**s.Rational(3,4)*length**s.Rational(1,4))
check("radius optimization", (p*2*(-s.Rational(1,8))+p/2)/4-p/16)
check("endpoint exponent", s.Rational(3,4)/16-s.Rational(3,64))
check("peak length", (D**(-s.Rational(4,3))*(m/r)**s.Rational(1,3))**3*D**4*r/m-1)
check("normalized window", length*D*(r/(r*D*m*length))**s.Rational(1,4)
      - (length*D)**s.Rational(3,4)*m**(-s.Rational(1,4)))
check("amplitude exponent", (s.Rational(3,4)-s.Rational(1,4))/16-s.Rational(1,32))
check("downward secants", 2/s.Rational(1,2)+2/s.Rational(1,4)-12)
check("upward secants", 2/s.Rational(1,2)+2-6)
assert s.Rational(1,3)-s.Rational(1,3)**2 > 0
assert (s.Rational(1,4)-s.Rational(1,32))/s.Rational(5,8) > s.Rational(1,4)
assert (1-s.Rational(1,32))/s.Rational(5,8) > 1
print(count, "exact checks passed")
