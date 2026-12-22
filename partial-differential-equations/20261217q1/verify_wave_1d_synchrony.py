"""Exact Bernstein certificate for the inverse densities in study 86."""
from math import comb
from fractions import Fraction as F
import sympy as S

x,y = S.symbols('x y')
g,c,b = S.symbols('g c b')
a,h,k,e = map(S.Rational, ('25/4','6/5','19/10','1/1000'))
r=c-(b+h)*g
q=a*g**2+r**2
dg=g+c+b*g
dp=(2-b)*(c-b*g)-2*b**2*g
n=S.expand(a*g*dg+r*(dp-h*dg)-(b+e)*q)
# Independent expansion on the first chart and homogeneity in (g,c).
assert S.Poly(n,g,c).is_homogeneous
assert S.Poly(n,g,c).total_degree()==2
assert S.expand((n+e*q).subs(g,1)-(1+c)*(a+(c-b-h)*(2*c-2*b-h))+2*(c-b-h)*c**2)==0
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def bern(poly):
    p=S.Poly(poly,x,y)
    m,l=p.degree_list()
    terms=[(i,j,F(int(v.p),int(v.q))) for (i,j),v in p.terms()]
    return [[sum(v*F(comb(u,i),comb(m,i))*F(comb(w,j),comb(l,j))
                 for i,j,v in terms if i<=u and j<=w)
             for w in range(l+1)] for u in range(m+1)]

def halves(matrix):
    left,right=[],[]
    for row in zip(*matrix):
        l,r=[],[]
        while row:
            l.append(row[0])
            r.append(row[-1])
            row=[(v+w)/2 for v,w in zip(row,row[1:])]
        left.append(l)
        right.append(r[::-1])
    return left,right  # transposed, so consecutive calls alternate axes

def check(p,m,d,depth=0):
    def pos(z):
        return min(map(min,z))>0
    if (pos(p) and (pos(m) or pos(d))) or (pos(m) and max(map(max,d))<0):
        return 1,depth
    assert depth<32
    u,v=[check(*z,depth+1) for z in zip(halves(p),halves(m),halves(d))]
    return u[0]+v[0],max(u[1],v[1])

for G,C in [(1,2*x-1),(2*x-1,1)]:
    def sub(f,sign):
        return f.subs({g:G,c:C,b:sign*k*y})
    p,m=sub(n,1),sub(n,-1)
    D=p**2*sub(q,-1)**3-m**2*sub(q,1)**3
    print("chart",G,C,"leaves and maximum depth",check(*map(bern,(p,m,D))))
print("K = 19/10, decay = 1/1000 PASS")
