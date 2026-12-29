"""Exact rational checks for restart.tex. Coefficients in ascending order."""
from fractions import Fraction as Q


def add(*polys):
    out = [Q(0)] * max(map(len, polys))
    for p in polys:
        for j, a in enumerate(p):
            out[j] += a
    return out


def scale(p, c):
    return [a * c for a in p]


def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def integral(p):
    return [Q(0)] + [Q(a)/(j+1) for j, a in enumerate(p)]


def H(p):
    return add(scale(mul(p, p), Q(1, 4)), scale(mul(mul(p, p), p), Q(23, 1500)))


def evaluate(p, x):
    return sum(c*x**j for j,c in enumerate(p))


t = Q(43, 40)
L = 1/(1-t/8)
assert 3*L**4/8 < 1
assert Q(23,500) < Q(3,64)
assert 2-2*(Q(3,10)+Q(23,500)*Q(3,5)**2) >= 1+Q(3,8)*Q(3,10)
assert Q(8,3)*(8-3-Q(1,20))**5 > 6**5
r = Q(3,5)
assert Q(1,2)+evaluate(integral(H([0,1])),r)+(t-r)*H([r])[0] < r
w = [0,1,-Q(1,2)]
J = integral(H(w))
Hp = add(scale(w,Q(1,2)),scale(mul(w,w),Q(23,500)))
assert sum(J) >= Q('0.0342')
assert sum(integral(mul(Hp,J))) >= Q('0.00254')
z = [Q(1,2),Q('0.0342'),Q('0.00254')]
assert H(z)[0] >= Q('0.0644') and H(z)[1] >= Q('0.0089')
Z = add(z,scale([0,0,Q('0.0644')-Q('0.0375'),Q('0.0089')],Q('0.064')))
p = H(Z)
assert all(c >= 0 for c in p)
assert sum(i*c for i,c in enumerate(p)) < Q('0.075')
margin = sum(p)-Q('0.075')
assert margin > Q(1,50000)
print("Exact checks passed. Lower bound at theta=1 exceeds",Q(1,50000))
