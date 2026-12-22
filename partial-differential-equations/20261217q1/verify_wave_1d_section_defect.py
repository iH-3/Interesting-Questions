"""20261217q1, study 98. Exact algebra only, not the compactness proofs."""
import sympy as s

count = 0


def check(expr):
    global count
    z = s.simplify(s.expand_complex(expr)) if expr.has(s.I) else s.factor(expr)
    if z != 0:
        raise ArithmeticError((count + 1, z))
    count += 1


u, v, w, h, j = s.symbols("u v w uxx utx", real=True, positive=True)


def ray(f, direction):
    return (s.diff(f, u)*(v + direction*u*w)
            + s.diff(f, v)*(u**2*h + direction*u*j)
            + s.diff(f, w)*(j + direction*u*h))


ell = v/u
a, b, k, m, z, E = s.symbols("a b k m z E", real=True)
for sig in (1, -1):
    # Identity on a smooth branch, with k=sig*u_x.
    check(ray(ell-sig*w, sig) + ell*(ell+sig*w))
    P = (v-sig*u*w)/s.sqrt(u)
    Q = (v+sig*u*w)/s.sqrt(u)
    check(ray(P, sig) + Q**2/(2*s.sqrt(u)))
    check(ray(ell-a*sig*w, sig).subs(v, a*sig*w*u)
          - (1-a)*sig*ray(w, sig) + a*(a+1)*w**2)
F = -m**2+3*m*k-2*k**2
check(F + (k-m)*(2*k-m))
check(-(F.subs(k, z*m)+E*m**2)/m**2 - (1-z*(3-2*z)-E))
check(z*(3-2*z)-1-(1-z)*(2*z-1))
check(s.Rational(3,2)/s.Rational(19,10)-s.Rational(15,19))
print("Comparison, section constraint, time budget and ray equations PASS")

# Marginal moment balance from the product law, in theta time.
A = s.symbols("A0:6", real=True)
A = (s.Integer(1),) + A[1:]
q2 = s.symbols("q2", real=True)
da = [s.Integer(0)] + [-r*q2*A[r-1]-A[r+1]+A[1]*A[r] for r in range(1,5)]


def deriv(poly):
    return sum(s.diff(poly, A[r])*da[r] for r in range(1,5))


def center(r):
    return sum(s.binomial(r, l)*(-A[1])**(r-l)*A[l] for l in range(r+1))


for r in range(1,5):
    check(deriv(center(r))-r*center(2)*center(r-1)+center(r+1))
check(deriv(center(2))+center(3))
print("Centered transport through order four PASS")

# Intersection identities on both sides, using tau directed away from the root.
p, q = s.symbols("p q", positive=True)
S, R = v-u*w, v+u*w
check(s.det(s.Matrix([[p,q],[-p/u,q/u]]))-2*p*q/u)
check(ray(S,1)*q/u - (S-R)*(2*q*R)/(4*u**2))
check(ray(R,-1)*p/u - (R-S)*(2*p*S)/(4*u**2))
check(2*(p*q*w/u*R-q*p*ray(R,-1)/u)-4*p*q*w**2)
print("Root chart and first-order system PASS")

# Linear root system, determinant and both Fourier signs.
x = s.symbols("x", positive=True)
b0, b1, d0, d1 = s.symbols("b0 b1 d0 d1", real=True)


def dx(f):
    return (s.diff(f,x)+s.diff(f,b0)*d0+s.diff(f,b1)*d1
            -x**2*(s.diff(f,d0)*b0+s.diff(f,d1)*b1))


for sig in (1, -1):
    i = s.I*sig
    M = s.Matrix([[d1,i*d0],[-i*x*b1,x*b0]])
    check(M.det()-x*(b0*d1-b1*d0))
    for col in range(2):
        check(dx(M[0,col]) + i*x*M[1,col])
        check(dx(M[1,col]) - M[1,col]/x + i*x*M[0,col])
    phase = s.exp(i*s.pi/8)
    N = s.Matrix([[1/phase,phase],[phase,-1/phase]])
    T = s.Matrix([[-i,s.sqrt(2)],[s.sqrt(2),i]])
    for mat in (N*N-s.sqrt(2)*s.eye(2), T*N-N*s.diag(1,-1), T*T-s.eye(2)):
        for item in mat:
            check(item)

c = s.symbols("c", real=True)
out1 = 2*a+b+2*s.sqrt(2)*c
out2 = a+2*b+2*s.sqrt(2)*c
check(out1-out2-a+b)
check(out1+out2-3*(a+b)-4*s.sqrt(2)*c)
check((3-2*s.sqrt(2))*(3+2*s.sqrt(2))-1)
print("Fourier columns, crossing matrix and physical variances PASS")
print(count, "exact symbolic equalities verified")
