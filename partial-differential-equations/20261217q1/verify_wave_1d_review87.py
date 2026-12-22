"""Radial entropy identity and strict positivity for |G_x| <= 3."""
from fractions import Fraction as Fr
from math import comb
import sympy as S

f, v, Z, v_eta, Z_eta = S.symbols('f v Z v_eta Z_eta')
y = f/3
a = S.Rational(255,100)-S.Rational(15,100)*y**2
b = -2*y/3-S.Rational(18,100)*y**3
q = 2-3*y**2
l = 14*y-63*y**3
P = S.integrate(2*f*(q+2+3*a),f)
Q = S.integrate(l*f**2+2*a*f**3+2*b*f**2,f)
E = Z**2+f**2*v**2-2*a*f*Z+b*f*Z*v+P
J = -2*f**2*v*(Z-a*f)-b*f*(Z**2+f**2*v**2)/2+Q
def dt(expr):
    return expr.diff(f)*Z+expr.diff(Z)*(3*Z-2*f+f**2*(v_eta+v))+expr.diff(v)*Z_eta
def de(expr):
    return expr.diff(f)*v+expr.diff(Z)*Z_eta+expr.diff(v)*v_eta
A = 6-2*(a+f*a.diff(f))+(b+f*b.diff(f))*v/2
B = q+f*v-v**2+3*b*v/2
C = 4*a+(6*a+2*f*a.diff(f))*v**2+b*f*v**2-(3*b+f*b.diff(f))*v**3/2+l*v
assert S.expand(dt(E)+de(J)-A*Z**2-2*B*f*Z-C*f**2)==0
print("Radial entropy identity PASS")
x,z = S.symbols('x z')
def bern(poly):
    p=S.Poly(poly.subs(v,6*z-3-f).subs(f,6*x-3),x,z)
    m,n=p.degree_list()
    terms=[(i,j,Fr(int(c.p),int(c.q))) for (i,j),c in p.terms()]
    return [[sum(c*Fr(comb(u,i),comb(m,i))*Fr(comb(w,j),comb(n,j))
                 for i,j,c in terms if i<=u and j<=w)
             for w in range(n+1)] for u in range(m+1)]
def halves(mat):
    left,right=[],[]
    for row in zip(*mat):
        a,b=[],[]
        while row:
            a.append(row[0]);b.append(row[-1])
            row=[(u+w)/2 for u,w in zip(row,row[1:])]
        left.append(a);right.append(b[::-1])
    return left,right
def check(mat,d=0):
    if min(map(min,mat))>0:return 1,d
    assert d<32
    (n1,h1),(n2,h2)=(check(t,d+1) for t in halves(mat))
    return n1+n2,max(h1,h2)
if not __debug__:raise RuntimeError("assertions required")
for name,poly in [('A - 1/2',A-S.Rational(1,2)),('AC-B^2 - 1/4',A*C-B**2-S.Rational(1,4))]:
    print(name,"leaves/maxdepth",check(bern(poly)))
