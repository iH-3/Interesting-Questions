"""Exact identities and constants for 20261217q1, study 90.
The comparisons along switching paths and compactness are proved in the text.
"""
import sympy as S

def check(expr):
    if S.simplify(expr) != 0:
        raise ArithmeticError(expr)

s, u = S.symbols("s u", positive=True)
v, w, xx, xs = S.symbols("u_s u_x u_xx u_xs")
def Dt(expr):
    return s*(expr.diff(s) + expr.diff(u)*v + expr.diff(v)*u**2*xx
              + expr.diff(w)*xs)
def Dx(expr):
    return expr.diff(u)*w + expr.diff(v)*xs + expr.diff(w)*xx

a, b, G = s*v/u, s*w, s*u
check(Dt(a) - a + a**2 - G*Dx(b))
check(Dt(b) - (1+a)*b - G*Dx(a))
m, k, d, e = S.symbols("m k d e")
F = m - (m-k)*(m-2*k)
for sign in [-1, 1]:
    p, q = a-sign*b, a+sign*b
    along = Dt(p)+sign*G*Dx(p)
    check(along-p+q*(p+q)/2)
    check(along-F.subs({m:p,k:-sign*b}))
print("Two directions and selection (1)-(2) PASS")

h = S.Rational(3, 2)
check(F.subs(m,1-d)-k*(3-2*k)-(1-3*k)*d+d**2)
check(-F.subs({m:1-d,k:h+e})-(h+2+d)*d-(3+3*d)*e-2*e**2)
if not (3+h)**2 < 4*7:
    raise ArithmeticError("Cauchy factor in (6)")
print("Critical interval estimate (6) PASS")

K = S.symbols("K", positive=True)
D = S.sqrt(K**2+6*K+1)
lo, hi = (1+3*K-D)/2, (1+3*K+D)/2
r1 = m*(m-1)
r2 = m**2-(1+3*K)*m+2*K**2
check(F.subs(k,0)+r1)
check(F.subs(k,K)+r2)
check(r2-r1-K*(2*K-3*m))
check(r2-(m-lo)*(m-hi))
check(S.diff(S.log(m/(m-1)),m)+1/r1)
check(S.diff(S.log((hi-m)/(lo-m))/D,m)-1/r2)
print("Two branches and time integrals (14)-(15) PASS")

K0 = S.Rational(19,10)
p0 = 2*K0/3
check(p0/(p0-1)-S.Rational(19,4))
check((1+3*K0)-2*p0-S.Rational(25,6))
check(D.subs(K,K0)**2-S.Rational(1601,100))
check((S.Rational(25,6)+4)/(S.Rational(25,6)-4)-49)
if not (4**2*10000 < 160100 < 401**2 and 19**401*49**100 > 50**401):
    raise ArithmeticError("Time ratio in (17)")
print("K = 19/10, ratio < 2/25 (17) PASS")
