#!/usr/bin/env python3
"""Exact identities and exponent checks for 20261217q1, manuscript 29.
Run with Python 3.9+ and SymPy. The compactness, analytic inequalities and
continuation arguments are in the paper and are not certified by this file.
"""
import sympy as s

R = s.Rational
count = 0

def check(v, msg):
    global count
    if s.simplify(v) != 0:
        raise AssertionError((msg, v))
    count += 1

def positive(v, msg):
    global count
    if s.simplify(v).is_positive is not True:
        raise AssertionError((msg, v))
    count += 1

b = R(5,8)
a = R(2,3)*(b-R(1,2))
nu = 2*b-R(1,2)
check(a-R(1,12), "slope Holder exponent")
d, K, Pm, Wm, Um, E, N, h = s.symbols('d K Pm Wm Um E N h',positive=True)
H = h
D = H*N
check((D/N)/H-1, "integrated slope invariance")
check(N**2 * N / D**2 - N/H**2, "wave scaling")
Kn = Um/N + s.sqrt(d/D*H*Pm/N) + d/D*H*Wm
K0 = Um + s.sqrt(d*Pm) + d*Wm
check(Kn-K0/N, "three terms in K")
en = (s.sqrt(Kn)*H*Wm + H*Pm/N/s.sqrt(Kn))/(d/D)**b
ep = (s.sqrt(K0)*Wm+Pm/s.sqrt(K0))/d**b
check(en/ep-D**(1+b)/N**R(3,2), "oscillation quotient")
check(en/ep-H**(1+b)*N**(b-R(1,2)), "time-normalized quotient")
check((en/ep).subs({h:d/K,N:K})-d**(1+b)/K**R(3,2), "space-normalized quotient")
print("OK  spatial and temporal rescaling, K and oscillation quotient")

# Jet relations at two points on characteristics of the same family.
u,v,r = s.symbols('u v r', positive=True)
p,w,z,X,p2,w2,z2,X2,B,Bd,dx = s.symbols('p w z X p2 w2 z2 X2 B Bd dx')
for sig in (1,-1):
    R1 = p+sig*u*w
    Rm = p-sig*u*w
    Rm2 = p2-sig*v*w2
    vel = {u:Rm, v:Rm2, p:u*u*X-sig*u*z, p2:v*v*X2-sig*v*z2,
           w:z-sig*u*X, w2:z2-sig*v*X2, B:Bd, dx:-sig*(u-v), r:1}
    def deriv(f):
        return sum(s.diff(f,k)*a1 for k,a1 in vel.items())
    check(deriv(R1)-sig*w*Rm, 'R transport')
    check(deriv(p)+sig*u*deriv(w), 'P along a ray')
    Y = p-p2+sig*u*(w-w2)
    Ym = p-p2-sig*u*(w-w2)
    F = u-v-B*dx
    check(deriv(u-v)-Ym+sig*w2*(u-v), 'Delta U')
    check(deriv(Y)-sig*Rm*(w-w2)+sig*(u-v)*deriv(w2), 'Y transport')
    y = r*R1/u
    check(r*deriv(y)-y*(1-y)-3*sig*r*w*y+2*(r*w)**2, 'logistic')
    check(r*deriv(u)/u-y+2*sig*r*w, 'log height')
    check(deriv(Y/s.sqrt(u))+Rm*Ym/(2*u**R(3,2))
          +sig*(u-v)*deriv(w2)/s.sqrt(u), 'normalized Y')
    check(Ym-deriv(F)-Bd*dx-sig*(w2-B)*(u-v), 'shared cancellation')
    G = R1/(2*u**R(3,2))
    check(G-Rm/(2*u**R(3,2))-sig*w/s.sqrt(u), 'coefficient replacement')
    check(deriv(G)-sig*w*Rm/(2*u**R(3,2))+3*R1*Rm/(4*u**R(5,2)), 'G derivative')
    V,Vz,Vt = s.symbols('V Vz Vt')
    vel[V] = Vt-sig*u*Vz
    B0 = (p-V)/u
    check(deriv(w+sig*B0)-(w-sig*p/u)*B0-Vz+sig*Vt/u, 'outgoing comparison')
    check(deriv(p+sig*u*(w-B))-sig*(w-B)*Rm+sig*u*Bd, 'subtraction')
print("OK  both characteristic families, ratio, averaging and cancellation")

# Product ansatz with phase phi_t = -sig*u*phi_z, K(phi) denoted by k.
k,kz,kzz = s.symbols('k kz kzz')
for sig in (1,-1):
    def jet(expr, field):
        return sum(s.diff(expr,t)*val for t,val in field.items())
    fields_t = {u:p,p:u**2*X,w:z,k:-sig*u*kz,kz:-sig*(w*kz+u*kzz)}
    fields_z = {u:w,p:z,w:X,k:kz,kz:kzz}
    def dt(expr): return jet(expr, fields_t)
    def dz(expr): return jet(expr, fields_z)
    A = k/s.sqrt(u)
    check(dt(dt(A))-dz(u**2*dz(A))-(3*p**2/u**2+w**2)*A/4, 'incoming ansatz')
    check(dt(k)+sig*u*dz(k), 'transported phase')
    # Incoming comparison with an unrestricted test function.
    kt,kzt,ktt = s.symbols('kt kzt ktt')
    fields_t.update({k:kt,kz:kzt,kt:ktt})
    fields_z.update({kt:kzt})
    check(dt(dt(k)+sig*u*dz(k))-sig*u*dz(dt(k)+sig*u*dz(k))
          -dt(dt(k))+dz(u**2*dz(k))-(p/u+sig*w)*sig*u*dz(k), 'test function')
    check(u*u*X-dz(u*u*(w-B))+2*u*w*(w-B), 'average P with center subtracted')
    check((p+sig*u*w)**2-(p*p+u*u*w*w)-2*sig*u*p*w, 'moving boundary flux')
print("OK  incoming wave packets, linear energy and local averages")

# Check every strict exponent at which a geometric sum is used.
for name,value in [('low',R(3,4)-b),('high',b-R(1,4)),('small-scale',b-R(1,2)),
                   ('outgoing integral',R(3,2)-nu),('long slab',1-b),
                   ('width',a)]:
    positive(value,name)
check(nu-R(3,4),'root power')
check(b-R(1,4)-R(3,8),'slope trace')
check(b+R(1,4)-R(7,8),'speed trace')
check(1+(nu-R(3,2))/2-b,'outgoing boundary power')
check(1-(R(3,4)-b)-b-R(1,4),'small-height P')
check(R(1,2)-(R(3,4)-b)-b+R(1,4),'small-height W')
M = s.symbols('M',positive=True)
# The two boundary powers must coincide with d**beta at the cutoff sqrt(d).
check(d**b/s.sqrt(s.sqrt(d))-d**(b-R(1,4)), 'small-height W boundary')
check(d**b*s.sqrt(s.sqrt(d))-d**(b+R(1,4)), 'small-height P boundary')
check(d*s.sqrt(d)**(nu-R(3,2))-d**b, 'integrated boundary')
# Slab estimate after the change of scale: L=t*u, rho=d/L.
L = r*u
osc = E*L**b/s.sqrt(u)
target = E*d**b*(d/L)**(1-b)
check(d*osc/(r*s.sqrt(u))-target, 'G times F0')
check(d*(osc/r)/(r*s.sqrt(u))-target/r, 'G times B derivative times separation')
check((d/r)*osc/s.sqrt(u)-target, 'integrated slope boundary')
check(M**(-24)*M**(-2)-M**(-26), 'width exponent')
positive(24*(b-R(1,2))+b-2,'P variation smaller than time step')
positive(25*a-R(2,3)-1,'W variation smaller than time step')
print("OK  dyadic sums, endpoint powers and amplitude threshold")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
