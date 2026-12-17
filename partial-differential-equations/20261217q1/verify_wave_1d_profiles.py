"""Exact algebra checks for wave_1d_averaging.tex, using SymPy."""
from sympy import (I, Matrix, Rational, cos, cosh, diff, expand_complex,
                   log, pi, simplify, sin, sqrt, symbols, tanh, trigsimp)


def check(name, expr):
    val = simplify(trigsimp(expr))
    if val != 0:
        raise AssertionError((name, val))


# Section 7: the time derivative acts on the independent formal jets
# m, m_t, A, A_theta.  m_tt = -2 h^2 K and theta_t = m.
m, h = symbols("m h", positive=True)
p, K, A, V, J, Ax2 = symbols("p K A V J Ax2")
def dt(expr):
    return (p*diff(expr, m)-2*h**2*K*diff(expr, p)
            + m*V*diff(expr, A)+m*J*diff(expr, V))


u = m+h*A/sqrt(m)
eta = h/m**Rational(3, 2)
y = h*sqrt(m)
yp = dt(y)*sqrt(m)/h
check("slow derivative", 2*yp-p)
check("mean", dt(yp)*sqrt(m)/h + y*K)
c = u/m
B = K+3*(yp/y)**2
residual = dt(dt(u))-u**2*h*Ax2/sqrt(m)
check("moving amplitude", residual/(h*m**Rational(3, 2))
      - (J-c**2*Ax2-2*eta*K+eta**2*B*A))
print("Section 7. Mean and oscillatory wave equations verified.")

# Section 8: the sign is +1 for P and -1 for Q.
P, Q, e, de, C, Z, X = symbols("P Q e de C Z X")
for sign in (1, -1):
    w = P+Q
    v = C*(Q-P)
    # D = d_theta + sign*c*d_x.
    Dw = X+sign*C*Z
    Dv = C**2*Z + 2*e*K - e**2*B*A + sign*C*X
    Dc = e*de*A+e*(v+sign*C*w)
    L = (Dw-sign*(Dv/C-v*Dc/C**2))/(2*e)
    E = A*(e*B+de*(Q-P))/(2*C)
    rhs = -sign*K/C+(Q-P)*(Q if sign == 1 else P)+sign*E
    check("characteristic equation", L-rhs)
print("Section 8. Both translated characteristic equations verified.")

# Section 18: the even and odd solutions fix the scattering matrix.
T = Matrix([[sqrt(2), I], [-I, sqrt(2)]])
check("determinant", T.det()-1)
for j in (0, 1):
    beta = (2*j+1)*pi/8
    a = cos(beta)+I*sin(beta)
    b = cos(beta)-I*sin(beta)
    for r in T*Matrix([b, a])*(-1)**j-Matrix([a, b]):
        check("phase matching", expand_complex(r))
print("Section 18. Fourier transfer including the imaginary signs verified.")

s = symbols("s", real=True)
f, g = tanh(s), s*tanh(s)-1
check("Wronskian", f*diff(g,s)-diff(f,s)*g-1)
for expr in (f, g):
    check("two values", diff(expr,s,2)+2*expr/cosh(s)**2)
log_Z = log(cosh(s/sqrt(2))) - log(cos(s/2))
check("square wave", 2*diff(log_Z,s,2)
      - 1/cosh(s/sqrt(2))**2 - 1/(2*cos(s/2)**2))
print("Sections 28 and 35. Two-value basis and limiting potential verified.")

# Sections 43-46: divergence, scaling and both Jacobian factors.
value, ux, uxx, ut = symbols("value ux uxx ut")
def dx(expr):
    return ux*diff(expr, value) + uxx*diff(expr, ux)


check("velocity balance", dx(value**2*ux) - 2*value*ux**2 - value**2*uxx)
check("test function identity", dx(dx(value**3/3))-dx(value**2*ux))
a, length, kappa = symbols("a length kappa", positive=True)
for sign in (1, -1):
    amp = sign*a
    rate = a/length
    vtt = amp*rate**2 * value**2*uxx
    vxx = amp/length**2 * uxx
    check("scaled PDE", vtt-(amp*value)**2*vxx)
    check("integrated velocity", amp*rate*ut*length-amp*a*ut)
    cost = a*value*(amp*ux/length)**2 * length/rate
    check("space-time cost", cost-a**2*value*ux**2)
    check("common time", rate.subs(length, kappa*a)*kappa-1)
print("Sections 43-46 and 48. Flux, signed rescaling and common time verified.")
