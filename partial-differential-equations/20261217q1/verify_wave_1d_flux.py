"""20261217q1, paper 27. Python 3.9+ and SymPy.

Check finite identities for both signs. The characteristic geometry,
inequalities for solutions and all limiting arguments are in the paper.
"""
from sympy import (Function, Rational as Q, cancel, diff, expand, factorial,
                   log, pi, simplify, sqrt, symbols)


def check(lhs, rhs=0):
    residual = cancel(lhs - rhs)
    if residual != 0 and simplify(residual) != 0:
        raise AssertionError(residual)


# Independent jets, with P_t = U^2 X and Z_t = (U^2 X)_x.
U, P, W, X, Z, Xx, Zx = symbols("U P W X Z Xx Zx", real=True)
lam, d = symbols("lam d", positive=True)
jets = (U, P, W, X, Z)
dx = (W, Z, X, Xx, Zx)
dt = (P, U**2*X, Z, Zx, 2*U*W*X + U**2*Xx)


def direction(sign, expr):
    return sum((t + sign*U*x)*diff(expr, v)
               for (v, x, t) in zip(jets, dx, dt))


def flux(sign, e):
    return direction(sign, e) + sign*W*e


phi = Function("phi")
for s in [-1, 1]:
    R, Rm = P+s*U*W, P-s*U*W
    H, Hm = Z+s*U*X, Z-s*U*X
    z, w, q, r = P/U, -s*W, R/U, Rm/U
    check(direction(-s, P), U*direction(-s, w))
    check(direction(-s, w), -s*Hm)
    check(direction(-s, U), U*r)
    check(direction(-s, q), -(q+w)*(q+2*w))
    check(-direction(-s, q), 2*(w+3*q/4)**2-q**2/8)
    check(direction(s, R), s*W*R+2*s*U*H)
    check(direction(s, Rm), -s*W*R)
    check(direction(s, Hm), -s*Rm*X)
    check(direction(s, q), 2*s*H-z*q)
    check(direction(s, r), -z*q)

    # Clear the denominator by multiplying each divergence by a^{-3}.
    for A, F, rhs in [
        (R**2+lam**2*U**2, W**2/2,
         W*(P*R+lam**2*U**2)*H-lam**2*U*P*W**2/2),
        (Rm**2+lam**2*U**2, Hm**2/2,
         -s*(Rm**2+lam**2*U**2)*Rm*Hm*X
         +P*(2*s*W*Rm-lam**2*U)*Hm**2/2),
    ]:
        check(A*flux(s, F)-direction(s, A)*F/2, rhs)
    check((R**2+lam**2*U**2)/U**2, q**2+lam**2)
    check((Rm**2+lam**2*U**2)/U**2, r**2+lam**2)
    check(R.subs(P, 0)**2+lam**2*U**2, U**2*(W**2+lam**2))
    check(Hm.subs(Z, 0)**2, U**2*X**2)

    B = q+2*r
    check(B, 3*q+4*w)
    check(B**2/16, -direction(-s, q)/2+q**2/16)
    local_rhs = (diff(phi(q), P)*U*B**2*(2*s*H-z*q)
                 +phi(q)*(4*s*H*B-z*B*(6*q+B)))
    for eta in [-1, 1]:
        # On a fixed sign component |U|=eta*U.
        check(eta*U*flux(s, phi(q)*B**2/(eta*U)), local_rhs)
        left, right = 1-s*eta, 1+s*eta
        check(left+right, 2)
        check(left*right, 0)
        if left:
            check(-s*U, eta*U)
        if right:
            check(-s*U, -eta*U)
print("PASS: characteristic equations, two divergences, local weight, side signs")

q, w, wp, v = symbols("q w wp v", real=True)
B, F, m, L = symbols("B F m L", positive=True)
# Secs. 5-8. B here stands for sqrt(q^2 + lam^2).
check(2*(L+L**2*d/16)+9*L**2*d/8, 2*L+5*L**2*d/4)
check(2*w**2/B-(2*w**2+3*q*w+q**2)/(B*(1+d*B)),
      2*d/(1+d*B)*(w-3*q/(4*d*B))**2
      -q**2/(B*(1+d*B))*(1+9/(8*d*B)))
check(Q(9, 8)-(d*B+Q(9, 8))/(1+d*B), d*B/(8*(1+d*B)))
t = symbols("t", positive=True)
check(-diff(log(1+1/(lam*d*t)), t), 1/(t*(1+lam*d*t)))
check((w/t)**2*t/sqrt((q/t)**2+lam**2), w**2/sqrt(q**2+(lam*t)**2))
print("PASS: local mass, logarithmic multiplier, constant and scaling")

# Secs. 9-10. V'/V=r-w/2 and r'=2w'-(r-w)r.
r = q+2*w
rp = 2*wp-(r-w)*r
check(rp+r**2, 2*wp+w*r)
check(rp-wp/2+(r-w/2)**2, 3*wp/2+w**2/4)
check(rp*v**2+2*r*(r-w/2)*v**2, (r**2+2*wp)*v**2)
check((F*m)**2 / (3*d*F*m/8*sqrt(F*(2*F*m+lam**2*F))),
      8*m/(3*d*sqrt(2*m+lam**2)))
check(diff(m/sqrt(2*m+lam**2), m), (m+lam**2)/(2*m+lam**2)**Q(3, 2))
c0 = 2*pi**2/3
check(8*c0/d**2/(3*d*sqrt(2*c0/d**2+lam**2)),
      8*c0/(3*d**2*sqrt(2*c0+lam**2*d**2)))
print("PASS: conjugated equation, moment identity and second-derivative constants")

# Secs. 14-16. Verify coefficients of the finite double sums and the
# factorial weighting exactly; the proof for all N is in the text.
for n in range(1, 21):
    delta = symbols("delta1:" + str(n+1))
    lengths = symbols("ell1:" + str(n+1))
    check(sum(sum(delta[k:]) for k in range(n)),
          sum((i+1)*x for i, x in enumerate(delta)))
    check(sum(sum((i+1)*delta[i] for i in range(j))/j**2
              for j in range(1, n+1)),
          sum((i+1)*x*sum(Q(1, j**2) for j in range(i+1, n+1))
              for i, x in enumerate(delta)))
    a, b = 1, 1
    for i, ell in enumerate(lengths, 1):
        a *= i*ell
        b *= ell
    check(expand(a), factorial(n)*b)
print("PASS: tail sums, exchange of sums and product weights for N=1,...,20")
