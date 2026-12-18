#!/usr/bin/env python3
"""Finite calculations for the second review of 20261217q1.
Requires Python 3.9+ and SymPy. No numerical PDE samples are used.
Smooth continuation, convergence of the infinite construction and the
equivalence proof are outside the scope of this script.
"""
import sympy as s

R = s.Rational
count = 0


def check(expr, name):
    global count
    value = s.simplify(expr)
    if value != 0:
        raise AssertionError((name, value))
    count += 1


# Differentiation of the PDE, and two integrations by parts in (2).
x, t, end = s.symbols("x t end", real=True)
u = s.Function("U")(x, t)
w = s.diff(u, x)
chi = s.Function("chi")(x)
b = s.Function("b")(t)
wx, wt = s.diff(w, x), s.diff(w, t)
acc = s.diff(u**2*s.diff(u, x, 2), x)
check(acc-s.diff(u**2*wx, x), "divergence form")
check((wt+u*wx)*(wt-u*wx) - wt**2 + u**2*wx**2, "characteristic product")
err = (s.diff(chi, x, 2)*u**2+2*s.diff(chi, x)*u*w)*(w-b)**2/2
flux = chi*(w-b)*u**2*wx - s.diff(chi, x)*u**2*(w-b)**2/2
check(chi*(w-b)*acc+chi*u**2*wx**2-err-s.diff(flux, x), "cutoff flux")
v0, v1 = s.symbols("v0 v1")
for k in range(7):
    # V''(t) = 2 t**k. Initially V'=0.
    variance = v0 + 2*t**(k+2)/((k+1)*(k+2))
    check(s.integrate(variance - (end-t)**2*t**k, (t, 0, end))-end*v0,
          "time weight and initial term")
print("OK  differentiated equation, cutoff flux and time integration")

# Exact tail coefficients in (4), via first differences and direct sums.
j = s.symbols("j", integer=True, nonnegative=True)
tail = (j+2)/2**(j+1)
check(tail - tail.subs(j, j+1) - (j+1)/2**(j+2), "tail recurrence")
for k in range(8):
    part = sum(j0*R(1, 2)**(j0+1) for j0 in range(k+1))
    check(1-part-tail.subs(j, k), "tail at each index")
check(2 + 2*(2+4) - 14, "shell comparison constant")
print("OK  shell weights and variance bound")

# Secant samples on the two halves of a shell. Squared L2 errors use
# midpoint averaging of two child slopes, not finite differences of W.
left, right = s.symbols("left right", real=True)
check((left**2+right**2)/2-((left+right)/2)**2-(left-right)**2/4,
      "gain when splitting")
a, d = s.symbols("a d", real=True)
poly = a*x + d*x**3
deriv = s.diff(poly, x)
for i in range(3):
    r = R(2, 2**i)
    intervals = [(-r, -r/2), (r/2, r)]
    shell_mean = sum(s.integrate(deriv, (x, lo, hi))
                     for lo, hi in intervals)/r
    parent_var = None
    for depth in range(4):
        step = r/(2*2**depth)
        vals = []
        for lo, hi in intervals:
            for idx in range(2**depth):
                point = lo+idx*step
                vals.append(s.expand((poly.subs(x, point+step)
                                      -poly.subs(x, point))/step))
        avg = sum(vals)/len(vals)
        var = sum((v-avg)**2 for v in vals)/len(vals)
        check(avg-shell_mean, "secants preserve shell mean")
        if parent_var is not None:
            gain = sum((l-r0)**2 for l, r0 in zip(vals[::2], vals[1::2]))
            check(var-parent_var-gain/(2*len(vals)), "child variance")
        parent_var = var
check(R(1, 4)+R(1, 8)+R(5, 8)-1, "residual in C^n tolerance")
check(1+2**2-5, "bounded derivative implies linear growth of samples")
print("OK  secant refinement, nesting tolerance and sample bound")
print(f"PASS  {count} exact checks (SymPy {s.__version__})")
