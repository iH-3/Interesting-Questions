"""Exact algebra for study 89. The analytical estimates are in the paper."""
import sympy as S

def check(expr):
    if S.cancel(expr) != 0:
        raise ArithmeticError(expr)

s, Y, J = S.symbols("s Y J", positive=True)
P, W = S.symbols("P W")
Yp = P + 2*W*Y
def along(expr):
    return (expr.diff(s) + Yp*expr.diff(Y) - W*Yp*expr.diff(P)
            + W*J*expr.diff(J))

check(J**3*along(Y/J**2)-J*P)
check(along(J*P)+2*J*W**2*Y)
h = S.sqrt(Y)
p = P/h
check(along(p)+2*along(h)**2/h)
check(along(h/s+p/4)+h/(2*s**2)+(along(h)-h/s)**2/(2*h))
q = -Y/P
rho = -Yp/P
check(along(q)-rho*(1-rho)/2)
check(W-Yp/Y-along(q)/q-(1-rho)**2/(2*q))
z, k, G = s*P/Y, s*Yp/Y, s*Y/J
check(s*(along(G)/G-along(z)/(z+4))-((k+z+2)**2+4)/(2*(z+4)))
print("Ray, growth and flow identities (2), (4), (6) PASS")

A, B, V, v, w, tx, xx = S.symbols("A B V V_t V_x V_tx V_xx")
def Dt(expr):
    return expr.diff(V)*v + expr.diff(v)*V**2*xx + expr.diff(w)*tx
def Dx(expr):
    return expr.diff(V)*w + expr.diff(v)*tx + expr.diff(w)*xx
def da(expr):
    return -A*(Dt(expr)-V*Dx(expr))/(2*V)
def db(expr):
    return B*(Dt(expr)+V*Dx(expr))/(2*V)

P, Q = v-V*w, v+V*w
L, R = A*P, B*Q
D = A*R-B*L
Ab, Ba = A*w*B/(2*V), B*w*A/(2*V)
check(da(V**2)+L)
check(db(V**2)-R)
check(Ab-D/(4*V**2))
check(Ba-Ab)
check(Ab*P+A*db(P)+D**2/(4*V**2*A*B))
check(Ba*Q+B*da(Q)-A*B*w**2)
check(D**2/(4*V**2*A*B)-A*B*w**2)
print("Zero graph coordinates and both fluxes (U3) PASS")

r = S.symbols("r", positive=True)
a, b, g = S.symbols("dA dB g")
F = (a-b)/(4*r)+g
u1, u2 = a/S.sqrt(r), -b/S.sqrt(r)
check(u1.diff(r)+F*u1.diff(a)-(u2-u1)/(4*r)-g/S.sqrt(r))
check(u2.diff(r)-F*u2.diff(b)-(u1-u2)/(4*r)-g/S.sqrt(r))
H1, H2, t1, t2 = S.symbols("H1 H2 dT1 dT2")
check(-2*(H1*(t1-t2)+(H1-H2)*t2)+2*H1*t1-2*H2*t2)
print("Exchange terms (U7) and trace decomposition PASS")
