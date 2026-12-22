"""Symbolic checks for study 88 and the physical cone of review 87."""
import sympy as S
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
t, u, v, w, p, q = S.symbols("t U U_t U_x U_tx U_xx")
def Dt(a):
    return a.diff(t)+a.diff(u)*v+a.diff(v)*u**2*q+a.diff(w)*p
def Dx(a):
    return a.diff(u)*w+a.diff(v)*p+a.diff(w)*q
def check(a):
    assert S.cancel(a)==0
for s in [-1, 1]:
    P = v-s*u*w
    R = v+s*u*w
    check(Dt(P)+s*u*Dx(P)+s*w*P+2*w*w*u)
    check(Dt(R)-s*u*Dx(R)-s*w*P)
    z=P/u**S.Rational(1,2)
    check(Dt(z)+s*u*Dx(z)+R**2/(2*u**S.Rational(3,2)))
    c=s*R**2/(4*u**S.Rational(5,2))
    check(Dt(c)-s*Dx(u*c)-w*R*P/(2*u**S.Rational(5,2))
          +5*s*R**2*P/(8*u**S.Rational(7,2))+w*R**2/(4*u**S.Rational(5,2)))
print("Transport and strip identities, both signs PASS")
F=u-t
e=(v-1)**2+u**2*w**2
j=2*u**2*(v-1)*w
E=e/t+F*(v-1)/t**2+F**2/t**3
J=j/t+F*u**2*w/t**2
check(t*E-(v-1+F/(2*t))**2-u**2*w**2-3*F**2/(4*t**2))
check(Dt(E)-Dx(J)-(2*u*(v-u/t)*w**2-4*u*w*(v-1)*w)/t
      +2*F*u*w**2/t**2+3*F**2/t**4)
print("Modified energy and flux (9) PASS")
D=v**2-3*u*v+S.Rational(13,2)*u**2+u**2*w**2
J1=-2*u**2*w*(v-3*u/2)
check(Dt(D)+(3*v-2*u)*D.diff(v)+Dx(J1)
      -3*v**2+2*w**2*u*v-(6+9*w**2)*u**2)
print("Physical cone identity of review 87 PASS")
