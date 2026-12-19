"""20261217q1, study 71. Exact symbolic checks only, Python 3 and SymPy."""
import sympy as s

total = 0


def check(name, value):
    global total
    error = s.simplify(s.factor(value))
    if error != 0:
        raise AssertionError((name, error))
    total += 1
    print(name, "PASS")


a = 1/s.sqrt(2)
T = 12**s.Rational(1, 4)
D, A, Z, H, lam, L, mu, g, c, w = s.symbols("D A Z H lam L mu g c w", positive=True)
ep = 1/Z
delta = ep**s.Rational(3, 2)*L
h = s.sqrt(ep/mu)
Lt, Lu, Lx = lam*s.sqrt(ep)/A, A*ep*L/H, lam*delta/H
check("space unit", Lt*Lu-Lx)
check("graph mass", A**2*Z/H**2 * ep**s.Rational(3, 2)*L*delta-Lu**2)
check("turning scale", (h**3/delta).subs(L,mu**-2)-s.sqrt(mu))
check("small interval slope", (ep**2/(h*mu))*mu**(-s.Rational(3,2))-delta.subs(L,mu**-2))
u = s.symbols("u", positive=True)
shape = D*u**3/6+6*D/u
check("turning derivative", s.diff(shape, u).subs(u,T))
check("positive edge value", -s.diff(shape, u)-6*D/u**2*(1-(u/T)**4))
scale = a*s.sqrt(c/mu)
ref = c/(mu*u**2)*(1-(u/T)**4)
check("positive parameter length integrand", scale**2/ref-(a*u)**2/(1-(u/T)**4))
theta = s.symbols("theta", positive=True)
# sin(theta) = (u/T)^2 on the open first quadrant.
u_theta = T*s.sqrt(s.sin(theta))
check("parameter integral substitution",
      a*u_theta*s.diff(u_theta,theta)/s.cos(theta)-a*T**2/2)
check("length primitive", s.diff(a*T**2*s.asin((u/T)**2)/2,u)
      -a*u/s.sqrt(1-(u/T)**4))
length = s.integrate(a*T**2/2,(theta,0,s.pi/2))
check("full length", length-s.pi*s.sqrt(6)/4)
check("distance exponent", length/4-s.pi*s.sqrt(6)/16)

P,Q,m,Pw,Qw = s.symbols("P Q m Pw Qw")
base = Q-m*w
# Eq. (11) in study 64 with z=-w.
Ps = -base*Pw + P*Qw - m*P/2
Qs = P*Pw/w**2 - base*Qw + m*Q/2
for sign in [-1,1]:
    speed = base+sign*P/w
    val = Ps+speed*Pw-sign*(speed*(Q-1)+w*(Qs+speed*Qw))
    rhs = -m*(P+sign*w*Q)/2-sign*speed*(Q-1)
    check("negative side transport "+str(sign),val-rhs)

ell = s.sqrt(mu*g)/scale
W = mu**2*w*g
Wx = -scale*Q/s.sqrt(mu*g)
Wt = -mu**s.Rational(3,2)*scale*s.sqrt(g)*P
ts, xs = ell*base/P, -ell*W/w
Mp, Nq = (ts-xs/W)/2, -(ts+xs/W)/2
check("marked time", Mp-Nq-ts)
check("marked position", -W*(Mp+Nq)-xs)
L1 = Mp*(Wt/W-Wx)
L2 = -Nq*(Wt/W+Wx)
check("marked log partial",L1-(base/P+1/w)*(Q-P/w)/2)
check("marked log total",L1+L2-m)
check("limiting coefficient",L1.subs({P:1,Q:1,m:0})-(1-1/w**2)/2)
check("fixed-time spatial variation",xs-W*ts+2*W*Mp)

# W > 0, log coordinates p,q of study 65. Compute through the PDE.
U,M,N = s.symbols("U M N", positive=True)
x,t,xx,xt = s.symbols("x t xx xt")
p_jet=[M*(t-U*x),M*(xt-U*xx),M*(U**2*xx-U*xt)]
q_jet=[-N*(t+U*x),-N*(xt+U*xx),-N*(U**2*xx+U*xt)]
Mq=M*N*t/U


def dq(expr):
    return sum(s.diff(expr,v)*d for v,d in zip([U,x,t,M],q_jet+[Mq]))


check("commute space",dq(-U*M)+p_jet[0]*N-U*Mq)
check("mixed log",dq(p_jet[0]/U)-2*M*N*t**2/U**2)
check("mixed square",dq(2*U*p_jet[0])-4*U**2*M*N*x**2)
f0,H0 = (t/U-x)/2,2*U*M*(t/U-x)/2
h0 = -(t/U+x)/2
check("backward derivative",dq(f0)/N-(h0**2-f0*h0))
check("log transverse derivative",dq(H0)/N*f0-H0*(f0**2+h0**2))
check("time density",dq(M*s.sqrt(U))/N-M*s.sqrt(U)*f0)
check("lower graph flux",dq(2*U*M*(t-U*x))/N-4*M*U**2*x**2)
J = s.Symbol("J")
check("fixed time to fixed q", (J*(t-U*x)).subs(J,2*U*M)-2*U*p_jet[0])
check("inward flux derivative",
      J*x*(t-U*x)+J*(U**2*xx+U*xt-(t+U*x)*x-U*(xt+U*xx))+2*J*U*x**2)
chi = (s.sqrt(10)-1)/2
nu = 1/chi
z = s.symbols("z",real=True)
check("square identity",chi*(1+z**2)+(z**2-z)-2*z
      -(1+chi)*(z-3/(2*(1+chi)))**2)
seed = (W*L1)**chi * (Wt/W-Wx)/(2*W)
at_mark = seed.subs({c:2,P:1,Q:1,m:0,w:2,g:1/mu})
check("seed on the marked curve",mu*s.diff(at_mark,mu)/at_mark-chi+s.Rational(3,2))
check("outer mass unit", Lu**2*delta**(-2*nu)
      -(A/H)**2*Z**(3*nu-2)*L**(2-2*nu))
check("outer logarithmic power",1-(3*nu-2)-(3-3*nu))
check("pointwise compression unit",
      (mu**2*delta**(2*nu)).subs(mu,L**(-s.Rational(1,2)))-Z**(-3*nu)*L**(2*nu-1))
rho,d,n = s.symbols("rho d n",positive=True)
check("Gaussian difference",(n*d)**2-((n-1)*d)**2-(2*n-1)*d**2)
check("Gaussian power", s.limit(s.log((1-1/(2*((n-1)*d)**2))/(1-1/(2*(n*d)**2)))*n**3,n,s.oo)+1/d**2)
check("Gaussian log reversal", (2*(Z-rho)/d-1)*d**2-2*rho*Z
      -(2*(d-rho)*Z-2*d*rho-d**2))
phase = s.sin(s.sqrt(2)*rho)
check("phase slope",s.diff(phase,rho).subs(rho,0)-2*a)
check("phase equation",s.diff(phase,rho,2)+2*phase)
check("nearby increment",2*(s.pi/s.sqrt(2))**2-s.pi**2)
v = s.symbols("v",positive=True)
check("phase speed conversion", -2*(-v**3)/(-v)+2*v**2)
check("upper root speed",Wt.subs({g:1/mu,c:2,P:1})+s.sqrt(mu))
check("upper mass unit",
      (2*W*Mp*(-Wt)).subs({g:1/mu,c:2,P:1,Q:1,m:0})-mu**2*(1+w))
D0 = 1-(u/T)**4
check("last graph density", (mu*scale)**2*ref*(-s.diff(shape,u)).subs(D,c/6)**2
      -(a*c**2)**2*D0**3/u**6)
check("endpoint primitive", a*T**2*s.asin((T/T)**2)/2-length)
print(total,"exact checks passed")
