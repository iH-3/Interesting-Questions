#!/usr/bin/env python3
"""Rational checks for the two- and three-dimensional wave counterexamples.
Uses only the Python 3 standard library. No numerical PDE or ODE solver.
All comparisons are exact. Run with python verify_wave.py.
"""
from fractions import Fraction as F
from math import comb

def check(condition, label):
    if not condition:
        raise ArithmeticError(label)

# Polynomial coefficients are stored in ascending order.
def add(*polys):
    result = [F(0)] * max(map(len, polys))
    for poly in polys:
        for i, value in enumerate(poly):
            result[i] += value
    return result

def prod(*polys):
    a = [F(1)]
    for b in polys:
        c = [F(0)] * (len(a) + len(b) - 1)
        for i, v in enumerate(a):
            for j, w in enumerate(b):
                c[i+j] += v*w
        a = c
    return a

def deriv(a):
    return [i*a[i] for i in range(1, len(a))]

def bernstein(a):
    n = len(a) - 1
    return [sum(a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))
            for i in range(n+1)]

def barrier(n, d, sign):
    A, C = (1-d)*(1-2*d), n-3*d
    q = A/C
    B = q*(n-2+q)/(C-2+2*q)
    check(1 < C/(2*(1-q)) < 2, 'indicial exponent')
    def residual(h):
        return add(prod([0,2,-2],add([1],prod([-1],h)),deriv(h)),
                   [0,-A],prod([n-2,2-3*d],h),prod([1,-1],h,h))
    # In dimension 2 match the centre expansion up to p^3.
    h = [F(0)]
    if n==2:
        for i in range(1,4):
            h.append(F(0))
            h[i] = -residual(h)[i]/(2*i+n-2)
    m = len(h)
    x, y = q-sum(h), B-sum(deriv(h))
    h.extend([(m+1)*x-y,y-m*x])
    check(sum(h)==q and sum(deriv(h))==B, 'sonic endpoint')
    check(all(0 <= v < 1 for v in bernstein(h)), 'profile barrier range')
    r = residual(h)
    check(not any(r[:m]),'power at 0')
    D = []
    for c in r[m:-2]:
        D.append(c+(2*D[-1] if D else 0)-(D[-2] if len(D)>1 else 0))
    check(r==[F(0)]*m + prod(D,[1,-2,1]), 'residual factorization')
    vals=bernstein(D)
    check(all(sign*v>0 for v in vals),'residual sign')
    if n==2:
        bounds=(F('.043'),F('.078')) if sign>0 else (F('-.159'),F('-.004'))
        check(bounds[0]<min(vals)<=max(vals)<bounds[1], 'Bernstein bounds')
    else:
        expected=[F(9,121),0,0] if sign>0 else [F(-18,100),F(7,100),F(3,100)]
        check(D==expected,'dimension 3 quadratic')
    print('n =',n, 'd =', d, 'sign =',sign,'PASS')

def analytic_constants():
    # log 2 via 2*atanh(1/3), with a geometric upper bound on its tail.
    loglo=sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(6))
    loghi=loglo+2*F(1,3)**13*F(9,8)/13
    check(F('.693')<loglo<loghi<F('.694'),'log 2 bounds')
    c=F('.38')
    check(c*(1-loglo)+c*c/(1-c)*(F(5,6)-loglo)<F('.15'),'J bound')
    def exp_upper(v):
        # For 0 <= v <= 1, the tail starting with v^3/6 has ratio <= v/4.
        return 1+v+v*v/2+v**3/6/(1-v/4)
    check(exp_upper(F('.15'))/2<F('.59'), 'seam radius')
    check(F('.59')*exp_upper(F('.164')*F('.844'))/(1-F('.164')/1000)<F('.68'),
          'seam amplitude')
    check((1-F('.164')/1000)**7>F('.998'),'central data lower bound')
    check(F('.84')/(1-F('.164')/1000)<F('.85'),'log derivative at axis')
    check(F('.836')*F('.672')>F('.56'),'A lower bound')
    check(F('.84')*F('.68')/F('1.52') < F('.38'),'q star upper bound')
    check(F('.164')/F('.62') < F('.27'),'s lower bound')
    check(F('.85')*F('.999') > F('.84') and F('.85')*F('.27')<F('.28'),
          'incoming derivative')
    L0,K0=F('.998'),F('.85')
    L2=L0*L0-2*K0*L0/5
    check(L2>F('.8')**2 and (K0*L0)**2 < F('1.06')**2*L2,
          'first slab L and K')
    check(K0*L0/5 < F('.28')*L2,'first slab P,Q')
    def g(z):
        return F('.84')*z-F('.28')*z*z*(1+z)
    def dg(z):
        return F('.84')-F('.56')*z-F('.84')*z*z
    for r,b in [('.27','.26'),('.32','.31'),('.34','.33')]:
        z=F(r)/(F('.999')-F(r))
        check(dg(z)>0 and g(z)<F(b),'incoming P on seam')
    z=F('.72')
    check(max(g(z)+dg(z)*(x-z) for x in [0,1])<F('.36'),
          'global bound using tangent to concave cubic')
    print('Elementary inequalities PASS')

def upper(x):
    # Round towards +infinity to make denominators small.
    scale=10**9
    return F(-((-x*scale)//1),scale)

def continuation():
    h=F(1,1000)
    m,K,V=F('.28'),F('1.06'),F('1.2')
    v,t=F('.68'),F('.85')
    marks={270:F('.32'),320:F('.34'),340:F('.36')}
    for i in range(200,3000):
        a,b=i*h,(i+1)*h
        if i in marks:
            check(m>marks[i],'seam comparison')
        M,L=m+F('.01'),K+F('.1')
        M1=upper(m+h*(1-2*M+9*M*M)/(8*a))
        K1=upper(K+h*max(0,((M-1)*(K/b if M<=1 else L/a)
                          + M*(1+M)*(V+h*L)/(a*a))/2))
        check(m<=M1<=M and K<=K1<=L, 'step '+str(i))
        # The V polygon uses the exact increment, so its slope is L.
        V1=V+h*L
        m,K,V=M1,K1,V1
        if i>=590:
            v=upper(v+h*K)
            t=upper(t-h/v)
        if i+1 in [270,320,340,590,1000,2000,2500,3000]:
            # The decimals printed here are for reading only.
            print(f'i={i+1:4d}',*(f'{float(x):.8f}' for x in [m,K,V,v,t]))
    check(m<4 and K<12 and V<14 and t<F('-.06'),'characteristic closure')
    print('All 2800 rational comparison steps PASS')

if __name__=='__main__':
    barrier(3,F(1,11),1)
    barrier(3,F(1,5),-1)
    barrier(2,F(4,25),1)
    barrier(2,F(41,250),-1)
    analytic_constants()
    continuation()
