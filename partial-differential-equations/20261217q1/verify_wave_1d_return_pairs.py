"""Exact checks for 20261217q1, note 52. Python 3.9+ and SymPy.
This file checks algebra and constants. The limiting arguments are in the text.
"""
from collections import Counter
from itertools import product
import sympy as s

count = Counter()


def check(group, claim):
    if not bool(claim):
        raise ArithmeticError((group, claim))
    count[group] += 1


def equal(group, lhs, rhs):
    error = s.factor(s.trigsimp(lhs - rhs))
    if error != 0:
        raise ArithmeticError((group, error))
    count[group] += 1


def deriv(f, table):
    return sum(s.diff(f, z)*dz for z, dz in table.items())


def chart_and_kernel():
    # a = u_t, w = u_x, b = u_xt, c = u_xx. Substitute u_tt = u^2 c.
    u, a, w, b, c, P, Q, x = s.symbols("u a w b c P Q x")
    K, F = P*Q, u**2
    H, W = a/F, w/u
    xp, xq, tp, tq = -P/2, Q/2, P/(2*u), Q/(2*u)
    dp = {u: a*tp+w*xp, a: F*c*tp+b*xp, w: b*tp+c*xp, x: xp, Q: -K*W/2}
    dq = {u: a*tq+w*xq, a: F*c*tq+b*xq, w: b*tq+c*xq, x: xq, P: K*W/2}
    eq = lambda l, r: equal("chart", l, r)
    eq(-4*xp*xq, K)
    eq(xq*tp-xp*tq, K/(2*u))
    eq(deriv(xp, dq), -K*W/4)
    eq(deriv(xq, dp), deriv(xp, dq))
    eq(deriv(tp, dq), -K*a/(4*u**3))
    eq(deriv(tq, dp), deriv(tp, dq))
    A, B = deriv(s.log(F), dp), deriv(s.log(F), dq)
    eq(A, P*(H-W))
    eq(B, Q*(H+W))
    eq(deriv(deriv(F, dp), dq), -K*w**2)
    eq(deriv(A, dq), -K*H**2)
    eq(deriv(B, dp), -K*H**2)
    eq(deriv(P*A, dq)+Q*A**2/4, -P*K*(3*H**2+W**2)/4)
    eq(deriv(Q*B, dp)+P*B**2/4, -Q*K*(3*H**2+W**2)/4)
    eq(deriv(1/(P*A), dq) - Q/(4*P**2),
       Q*(3*H**2+W**2)/(4*A**2))
    Ipq = deriv(deriv(s.log(P), dq), dp)+deriv(deriv(s.log(Q), dp), dq)
    eq(Ipq, -K*c/(2*u))
    eq(-Ipq*F, K*F*c/(2*u))

    h, f, g, k = s.symbols("h f g k")  # psi, psi', psi''
    dp.update({f: g*tp, g: k*tp})
    dq.update({f: g*tq, g: k*tq})
    for side in (-1, 1):
        C = h*f-side*x
        Cp, Cq = deriv(C, dp), deriv(C, dq)
        Cpq = deriv(Cp, dq)
        equal("kernel", Cpq, h*k*tp*tq+h*g*deriv(tp, dq)-side*deriv(xp, dq))
        equal("kernel", 2*F*Cp*Cq/K, (h**2*g**2-F)/2)
        lhs = deriv(deriv(F*C**2, dp), dq)
        rhs = (-K*w**2*C**2+2*C*(deriv(F, dp)*Cq+deriv(F, dq)*Cp)
               + 2*F*(Cp*Cq+C*Cpq))
        equal("kernel", lhs, rhs)
        # On |x|=O(h), the constant term has the desired negative sign.
        y = s.Symbol("y")
        poly = s.Poly(s.expand(lhs.subs(x, h*y)/K), h)
        equal("kernel", poly.nth(0), -F/2)
        check("kernel", poly.degree() <= 2)
    equal("kernel", 2*s.integrate((h*f-x)**2, (x, 0, h*f)), 2*(h*f)**3/3)


def flux():
    u, a, w, b, c = s.symbols("u a w b c", positive=True)
    for sign in (-1, 1):
        R = (a-sign*u*w)/s.sqrt(u)
        S = (a+sign*u*w)/s.sqrt(u)
        dx = {u: w, a: b, w: c}
        dt = {u: a, a: u**2*c, w: b}
        equal("flux", deriv(R, dt)+sign*u*deriv(R, dx), -S**2/(2*s.sqrt(u)))
        equal("flux", deriv(S**2, dt)-sign*deriv(u*S**2, dx),
              -S*R**2/s.sqrt(u)-sign*w*S**2)
        equal("flux", (a+sign*u*w)/(2*u)-R/(2*s.sqrt(u)), sign*w)
        # Outward flux uses the moving edge of speed sign*u.
        equal("flux", sign*(sign*u*S**2+sign*u*S**2), 2*u*S**2)


def constants():
    d, M = s.symbols("d M", positive=True)
    equal("constants", 4*s.sqrt(d/2*M**2/(d/2)**3)/(d/2), 16*M/d**2)
    equal("constants", s.integrate(-1/d**2, d), 1/d)
    delta = s.Rational(1, 128)
    check("constants", delta < s.Rational(1, 16))
    check("constants", delta/2 < s.Rational(1, 4)-s.Rational(1, 8))
    equal("constants", 2*(2*delta)*64, 2)
    check("constants", s.Rational(1, 64)+s.Rational(1, 63) < s.Rational(1, 8))
    check("constants", s.Rational(1, 64) < s.Rational(1, 4) < s.Rational(1, 3))
    z, l, r = s.symbols("z l r")
    equal("constants", (1+(z/l-z/r)/2)**2-(1+z/l)*(1-z/r),
          (z/l+z/r)**2/4)
    for left, right in [(1, 1), (1, 4), (16, 1), (1, 300)]:
        for i in range(-8, 9):
            t = s.Rational(i, 16)
            a = 1+(t/left-t/right)/2-t**2/10
            check("obstacle", a > 0 and a**2 >= (1+t/left)*(1-t/right))
    h = s.Symbol("h", positive=True)
    equal("constants", 2*s.integrate(z, (z, 0, h/2)), h**2/4)
    # Jensen for the first half of a ray, with unequal rational weights.
    for a, b, q in product([s.Rational(1, 5), 1, 8], repeat=3):
        a, b = s.Rational(a), s.Rational(b)
        t = s.Rational(q)/(q+1)
        check("jensen", (t/a**2+(1-t)/b**2)*(t*a+(1-t)*b)**2 >= 1)


def example_and_labels():
    z, p, q, L = s.symbols("z p q L", positive=True)
    F = s.exp(-z**2/2)
    equal("example", s.diff(F, z)/F, -z)
    equal("example", s.diff(s.diff(F, z)/F, z), -1)
    for sign in [-1, 1]:
        end = sign*(q-p)/2
        J = F.subs(z, end)/F.subs(z, 0)
        equal("example", J*J, s.exp(-(p-q)**2/4))
        equal("example", J/J, 1)
    equal("example", (s.pi/s.sqrt(2))**2/16, s.pi**2/32)
    equal("example", 2*s.integrate(L/2-p, (p, 0, L/2))/L**2, s.Rational(1, 4))
    t = s.Symbol("t")
    y = s.sin(s.sqrt(2)*t)
    equal("example", s.diff(y, t)**2, 2*(1-y**2))

    a, b, j, k, eta, c = s.symbols("a b j k eta c", positive=True)
    equal("labels", a*b/((a/j)*(b/k)), j*k)
    equal("labels", (c/2-2*c/8)*eta**2, c*eta**2/4)
    for A, B in [([1, 3, 2], [1, 2, 5]), ([1, 9, 7], [9, 1, 1])]:
        # A,B are unnormalized inverse densities in bins of equal length.
        n = len(A)
        wx = [s.Rational(n*i, sum(A)) for i in A]
        wy = [s.Rational(n*i, sum(B)) for i in B]
        equal("labels", sum(x*y for x in wx for y in wy), n*n)
        for threshold in (s.Rational(1, 4), s.Rational(2, 3)):
            # Sharp deletion argument on each bin pair.
            for x, y in product(wx, wy):
                residual = threshold**2*(1-int(bool(x < threshold))-int(bool(y < threshold)))
                check("labels", x*y >= residual)


if __name__ == "__main__":
    for part in [chart_and_kernel, flux, constants, example_and_labels]:
        part()
    for name, total in count.items():
        print(f"{name}: {total} exact checks")
    print(f"PASS: {sum(count.values())} exact checks. Analytic arguments are in note 52.")

