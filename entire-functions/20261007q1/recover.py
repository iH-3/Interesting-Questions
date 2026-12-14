"""Exact implementation of the hypersurface criterion in §14 (SymPy, Q(i)).

recover(R, x, y) accepts a nonconstant polynomial expression and two disjoint
ordered tuples of variables. The result uses x for the argument of p or q.
All entire representatives are obtained by multiplying the listed polynomial
representatives by exp(L), with L an arbitrary complex linear form.
"""

from dataclasses import dataclass
from typing import Optional

from sympy import Expr, Float, Poly, QQ, QQ_I, Symbol, expand, sympify


@dataclass(frozen=True)
class Result:
    kind: str  # 'unique', 'family', 'none' for the polynomial representatives
    expression: Optional[Expr] = None  # p if unique, q in 1+t*q (t != 0) if family
    reason: str = ""


def recover(R, x, y):
    """Apply the criterion to Z(R); constants and inexact input are invalid.

    Pass a SymPy expression (not a string). All coefficients must lie in Q(i).
    An invalid input raises an exception, not a negative mathematical result.
    """
    x, y = tuple(x), tuple(y)
    variables = x + y
    n = len(x)
    if (not n or len(y) != n or not all(isinstance(v, Symbol) for v in variables)
            or len(set(variables)) != 2*n):
        raise ValueError("x and y must be disjoint lists of n distinct symbols")
    if isinstance(R, str):
        raise TypeError("pass a polynomial expression, not text")
    R = sympify(R)
    if R.has(Float) or R.free_symbols - set(variables):
        raise ValueError("use exact coefficients and only the specified variables")

    def poly(expr):
        return Poly(expr, *variables, domain=QQ_I)

    P = poly(R)
    if P.total_degree() == 0:
        raise ValueError("a nonconstant equation is required")
    # A complex scalar is irrelevant to the zero set. The multivariate
    # gcd over Q is much faster than the algebraic-extension algorithm.
    P = P.monic()
    if all(k.is_Rational for k in P.coeffs()):
        P = P.set_domain(QQ)
    P = P.sqf_part().monic().set_domain(QQ_I)
    # Group terms by x multi-index. Take the first in graded lexicographic order.
    rows = {}
    for powers, coefficient in P.terms():
        rows.setdefault(powers[:n], {})[powers[n:]] = coefficient
    alpha = max(rows, key=lambda k: (sum(k), k))
    d = sum(alpha)
    q = Poly.from_dict(rows[alpha], *x, domain=QQ_I)
    if not d or q.total_degree() != d:
        return Result("none", reason="incompatible top x-coefficient")
    q = q.as_expr()
    qy = q.xreplace(dict(zip(x, y)))
    qsum = q.xreplace({u: u + v for u, v in zip(x, y)})
    D = poly(qsum - q - qy)
    B = poly(q*qy)

    # D has total degree at most d. B has total degree exactly 2d.
    index, value = max(B.terms(), key=lambda term: sum(term[0]))
    b = P.coeff_monomial(index) / value
    if b == 0:
        return Result("none", reason="no required term of degree 2d")
    residual = P - B.mul_ground(b)
    if D.is_zero:
        if residual.is_zero:
            return Result("family", q)
        return Result("none", reason="not a multiple of q(x)q(y)")
    index, value = D.terms()[0]
    a = residual.coeff_monomial(index) / value
    if a == 0 or residual != D.mul_ground(a):
        return Result("none", reason="residual is not a nonzero multiple of D_q")
    return Result("unique", expand(1 - (b/a)*q))
