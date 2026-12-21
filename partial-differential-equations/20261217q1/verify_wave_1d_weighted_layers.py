#!/usr/bin/env python3
"""20261217q1. Review after study 84 and study 85. Python 3.9+, SymPy.
Exact algebra, rational bounds and finite tests. These tests do not replace
the ODE, compactness, continuation or measure arguments in the proofs.
"""
from itertools import combinations
from sympy import symbols, diff, sqrt, cancel, expand, Rational as Q, simplify, log

count = 0


def check(label, *tests):
    global count
    for test in tests:
        if simplify(cancel(test)) != 0:
            raise AssertionError((label, test))
    count += len(tests)
    print(label, len(tests), "PASS")


def dr(fn, field):
    return sum(diff(fn, x)*v for x, v in field.items())


# M1-M10: derive the profile and its return map relations.
x, s, c, u, y, z, X, d, dd, h, ell = symbols("x s c u y z X d dd h ell", positive=True)
dt = {s: 1, u: -c*y/s, y: -c*z/s}
dx = {x: 1, u: y/x, y: z/x}
V = x*u/s
g = (3*c-u**2)/(c**2-u**2)
check("M1", s*dr(V, dx)-(u+y), s**2*dr(V, dt)/x+u+c*y,
      s**3*(dr(dr(V, dt), dt)-V**2*dr(dr(V, dx), dx))/x
      - ((c**2-u**2)*z+(3*c-u**2)*y+2*u),
      diff(-log(1-u**2/c**2), u)-2*u/(c**2-u**2))
r, phi = symbols("r phi", positive=True)
phip = X*(1-phi**2)/(2*phi)
check("M2-M4",
      ((3*c-u**2)*X/(2*u)).subs(u, c*phi)-3*phip+(c-3)*X*phi/2,
      (r+z)*(1-z)*z-(r-z)*z-z**2*(2-r-z),
      2*X+2*y*(-d-X/y)+2*d*y, 2*X+2*y*(d-X/y)-2*d*y,
      dr(X**2+y**2+d*X*y, {X:y, y:-X-d*y, d:dd*y})
      + d*(X**2+y**2+d*X*y)-dd*X*y**2)
check("M5-M10", g-1+(c-3)*(1/(c-u)+1/(c+u))/2,
      (c-h/ell)*ell-c*ell+h,
      phip/(1-phi)-X*(1+phi)/(2*phi),
      6-Q(1,2)*18*Q(2,3), 1-Q(3,18)-Q(5,6),
      dr(x*s**(-1),{s:1,x:u*x/s})-(u-1)*x/s**2)

# B7, C5, D5 in the nonzero region. W is the oriented derivative.
W, P, R, Uxx, Usx = symbols("W P R Uxx Usx", real=True)
sigma = symbols("sigma", nonzero=True)
A0, B0 = sigma*R**2/(4*u**Q(5,2)), sigma*P**2/(4*u**Q(5,2))
bb = (dr(A0,{u:P,R:W*P})-W*A0-dr(B0,{u:R,P:-W*R})-W*B0
      +sigma*W*(P**2+P*R+R**2)/(4*u**Q(5,2)))
check("B7", bb.subs(R,P+2*W*u),
      (dr(P/sqrt(u),{P:-W*R,u:R})+R**2/(2*u**Q(3,2))).subs(R,P+2*W*u))
for sign in [-1,1]:
    ds = {u:y+sign*u*W, y:u**2*Uxx+sign*u*Usx, W:Usx+sign*u*Uxx}
    B = y-sign*u*W
    check("C5 D5 sign "+str(sign), dr(u,ds)-B-2*sign*W*u,
          dr(B,ds)+sign*W*B+2*W**2*u)

# Weighted energy identity in log time and both signs in A5.
G,Z,w,H,N,p,a,b = symbols("G Z w H N p a b", real=True)
logtime = {G:Z, Z:3*Z-2*G+G**2*H, w:N}
space = {G:w, Z:N, w:H}
E = Z**2-2*a*G*Z+b*G**2+G**2*w**2
J = -2*G**2*w*(Z-a*G)
A = 6-2*a-p
q = b-2-(3-p)*a
D = A*Z**2+2*(q-w**2)*G*Z+(4*a-p*b+(6*a-p)*w**2)*G**2
check("A2 and flux",
      dr(E,logtime)+dr(J,space)-p*E-D,
      E-(Z-a*G)**2-(b-a**2)*G**2-G**2*w**2,
      A*D-(A*Z+(q-w**2)*G)**2-(A*(4*a-p*b)-q**2)*G**2
      -w**2*(A*(6*a-p)+2*q-w**2)*G**2)
for sign in [-1,1]:
    W0 = sign*w
    P0 = Z-G-W0*G

    def ray(expr):
        return dr(expr,logtime)+sign*G*dr(expr,space)

    check("A5 A7 sign "+str(sign),
          ray(G)-(1+2*W0)*G-P0,
          ray(P0)-(2-W0)*P0+2*W0**2*G,
          ray(1+P0/G)-3*Z/G+2+Z**2/G**2+W0*Z/G)
K0 = sqrt(27+6*sqrt(2))
points = [(0,-sqrt(2)),(K0,9+sqrt(2)),(-K0,9+sqrt(2))]
for W1,r1 in points:
    assert 3*r1-2-r1**2-r1*W1 < 0
    assert simplify(3*r1+3*sqrt(2)-W1**2) == 0
assert len(set(r1-W1 for W1,r1 in points)) == 3
print("A7: all three equality states and distinct projections PASS")

# A13: the whole continuous family, using z as a temporary variable.
a1 = Q(3,2)-p/12
A1 = 3-5*p/6
L = (2-p)*(4-p)/2
b1 = 2+3*a1-3*p+p**2/2+A1*z
q1 = A1*(z-p/2)
Ksq = A1*(3*A1+2*z)
check("A13", A.subs(a,a1)-A1, q.subs({a:a1,b:b1})-q1,
      A1*(4*a1-p*b1)-q1**2+A1**2*(z**2-L*(a1-p/2)/A1),
      Ksq-A1*(6*a1-p)-2*q1,
      (b1-a1**2).subs({p:2,z:0})-Q(2,9))
for k, aa, bb, kk in [(0,Q(3,2),Q(13,2)+3*sqrt(2),K0**2),
                     (2,Q(4,3),2,Q(16,3))]:
    vals = {p:k,z:sqrt((L*(a1-p/2)/A1).subs(p,k))}
    check("A13 endpoint "+str(k), a1.subs(vals)-aa,b1.subs(vals)-bb,Ksq.subs(vals)-kk)
assert Ksq.subs({p:1,z:sqrt((L*(a1-p/2)/A1).subs(p,1))}) > 16

# D6 finite checks including the floor and tied maxima.
cases = 0
for n in range(5,10):
    for seq in combinations(range(2*n+1),n):
        k = max(range(1,3*n//4+1), key=lambda i: 4*i-seq[i-1])
        assert 4*k >= n-4 and 4*(n-k) >= n
        assert all(seq[k-1]-seq[i-1] <= 4*(k-i) for i in range(1,k))
        cases += 1
print("D6:",cases,"integer configurations PASS")
check("D13",dr(P/u,{u:P+2*W*u,P:-W*P-2*W**2*u})+(P/u+W)*(P/u+2*W),
      diff(log((r+1)/(r+2)),r)-1/((r+1)*(r+2)),
      (r+2).subs(r,-Q(2,3))/(r+1).subs(r,-Q(2,3))-4,
      diff(-1/r,r)-1/r**2, -1/(-Q(2,3))-Q(3,2))
print("Total symbolic identities:",count)

# D15-D18. Explicit rational bounds.
from fractions import Fraction as F
import sympy as s

W,S,P,E,H=s.symbols("W S P E H", real=True)
R=S+E
actual=-R**2-3*W*R-2*W**2+S**2+H
assert s.expand(actual-(-(R+S+3*W)*E+H-3*S*W-2*W**2))==0
loss=H-3*S*P-2*P**2
assert s.expand(loss.subs(H,3*S+2)-(1-P)*(3*S+2+2*P))==0
assert s.expand(loss.subs(H,0)-P*(-3*S-2+2*(1-P)))==0
# W<0, W >=-E/2 implies -3SW-2W^2 >= -2E
assert 3*F(1,2)+2*F(1,2)**2 == 2

def exphi(x):
    # Positive series with rigorous geometric bound on remaining terms
    q=F(1)
    total=q
    for n in range(1,50):
        q*=x/n
        total+=q
    return total+q*x/50/(1-x/51)

rho=F(1,1000)
delta=F(1,10**20)
b=F(1,2)
assert exphi(rho)<F(4,3)
assert exphi(5*(b+rho))<20
assert exphi(3*rho)<2
assert exphi(b+rho)<3
assert 2/exphi(F(1))>F(1,2)
assert 2*exphi(F(3,4))<5
def coefficient(t):
    return 3/(F(3,2)-t)-2
assert coefficient(F(1,4))>=F(2,5)
assert coefficient(rho)>=rho
assert 3*F(4,9)*rho/2 >= rho/2
assert 20*F(1,4)+2*20/F(2,5)<=110
assert 40*110==4400
assert 110*20==2200
assert 40*110*rho**2+2*2200<=5000
assert 5*5000==25000
gap=5*(4400*delta+40*5000*delta/rho**2)
assert gap<F(1,10**7)
assert F(1,8)-5*gap-2*9*rho >= F(9,100)
assert F(9,100)*rho**2/4 > 40*25000*delta/rho**2 == F(1,100)*rho**2
print("D15-D18 algebra, exponential bounds, distortion, overlap and contradiction verified.")
