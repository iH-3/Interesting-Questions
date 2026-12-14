"""Deterministic exact checks for §§13–14. Run with python verify.py."""

from itertools import product
import sympy as sp
from recover import recover


def require(ok, case):
    if not ok:
        raise AssertionError(case)


def defect(p, x, y):
    # Simultaneous substitution, independently of the inverse routine.
    point = [u+v for u, v in zip(x, y)]
    return sp.expand(p.subs(list(zip(x, point)), simultaneous=True)
                     - p*p.subs(list(zip(x, y)), simultaneous=True))


def check(p, x, y, exponent=1):
    P = defect(p, x, y)
    poly = sp.Poly(P, *(x+y), domain=sp.QQ_I if P.has(sp.I) else sp.QQ)
    require(poly.is_sqf, ("not squarefree", p))
    require(poly.total_degree() == 2*sp.Poly(p, *x).total_degree(), ("degree", p))
    r = recover((2-sp.I)*P**exponent, x, y)
    family = sp.Poly(p, *x).total_degree() == 1 and p.subs({u: 0 for u in x}) == 1
    if family:
        require(r.kind == "family", (p, r))
        ratio = sp.cancel((p-1)/r.expression)
        require(ratio != 0 and not ratio.free_symbols, (p, r))
        candidate = 1 + (3+sp.I)*r.expression
    else:
        require(r.kind == "unique" and sp.expand(r.expression-p) == 0, (p, r))
        candidate = r.expression
    scale = sp.cancel(defect(candidate, x, y) / P)
    require(scale != 0 and not scale.free_symbols, ("round trip", p, r))


def main():
    u, v, w, a, b, c = sp.symbols("u v w a b c")
    count = 0
    for coeffs in product((-1, 0, 1), repeat=4):
        if not any(coeffs[1:]):
            continue
        p = sum(k*u**j for j, k in enumerate(coeffs))
        check(p, (u,), (a,))
        count += 1
    for coeffs in product((-1, 0, 1), repeat=4):
        if not any(coeffs[1:]):
            continue
        p = sum(k*term for k, term in zip(coeffs, (1, u, v, u*v)))
        check(p, (u, v), (a, b))
        count += 1
    for p, x, y, exponent in [
        (1+u**2, (u,), (a,), 3),
        (u**4*(u-1)**2, (u,), (a,), 1),
        (1+sp.I*u-v/2, (u, v), (a, b), 2),
        (1+u*v, (u, v), (a, b), 2),
        (1+sp.I*u**2+u*v+v**2/3, (u, v), (a, b), 1),
        (u**2*v+w**3-u*w+1, (u, v, w), (a, b, c), 1),
        ((v+w)**2, (u, v, w), (a, b, c), 1),
    ]:
        check(p, x, y, exponent)
        count += 1
    print(f"PASS  {count} polynomial round trips, degrees and squarefreeness")

    bad = [
        (a+1, (u,), (a,)), (u+a, (u,), (a,)), (1+u*a, (u,), (a,)),
        (1+2*u*a-u**2*a**2, (u,), (a,)), (u*a*(u+a), (u,), (a,)),
        (u*b+v*a, (u, v), (a, b)), (u*a+v*b, (u, v), (a, b)),
        (u**2*a**2+u*a+u, (u,), (a,)),
        ((u**2+1)*(a**2+1), (u,), (a,)),
    ]
    for R, x, y in bad:
        require(recover(R, x, y).kind == "none", R)
    require(recover((u*a)**3, (u,), (a,)).kind == "family", "reduction")
    require(recover((u*a)**2*(u*a-2)**3, (u,), (a,)).expression == 1+u**2,
            "distinct powers")
    print(f"PASS  {len(bad)} negative cases and 2 equations with repeated factors")

    for arg in [(0, (u,), (a,)), (1, (u,), (a,)), (a*u, (u,), (u,)),
                (u*a+0.25, (u,), (a,)), (u*a+w, (u,), (a,))]:
        try:
            recover(*arg)
        except ValueError:
            continue
        raise AssertionError(("invalid input accepted", arg))
    print("PASS  5 invalid inputs rejected")

    # The gcd with the derivative detects all multiple finite slopes.
    for m in range(2, 101):
        d = sp.Poly((1+u)**m - 1 - u**m, u, domain=sp.QQ)
        expected = u**2+u+1 if m % 6 == 1 else sp.Integer(1)
        require(d.gcd(d.diff()).monic().as_expr() == expected, ("power", m))
    require(sp.expand((u+a)**7-u**7-a**7 -
                      7*u*a*(u+a)*(u*u+u*a+a*a)**2) == 0, "seventh power")
    print("PASS  99 power exponents and the seventh-power identity")


if __name__ == "__main__":
    main()
