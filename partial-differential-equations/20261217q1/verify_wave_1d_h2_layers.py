"""20261217q1, study 75. Exact identities and exponents, Python 3 + SymPy."""
import sympy as s

count = 0


def check(label, residue):
    global count
    value = s.factor(s.together(residue))
    if value != 0:
        raise AssertionError((label, value))
    print(label, "PASS")
    count += 1


u, p = s.symbols("u p", positive=True)
w, Z, X, Zx, Xx = s.symbols("w Z X Z_x X_x", real=True)


def dx(f):
    return sum(d*f.diff(v) for v, d in zip((u, p, w, Z, X), (w, Z, X, Zx, Xx)))


def dt(f):
    return sum(d*f.diff(v) for v, d in zip(
        (u, p, w, Z, X), (p, u**2*X, Z, 2*u*w*X+u**2*Xx, Zx)))


def ray(f, sign):
    return dt(f)+sign*u*dx(f)


for k in (1, -1):
    rs, ro = p/u+k*w, p/u-k*w
    check("logarithmic derivative %d" % k,
          ray(rs, -k)-rs**2/8+(ro+rs/2)**2/2)
    check("fourth root %d" % k,
          ray(s.sqrt(u)*rs, -k)+8*ray(u**s.Rational(1, 4), -k)**2)
    check("transport %d" % k,
          ray(u*rs, -k)-k*w*u*ro)
    check("energy outflow %d" % k,
          u*(Z**2+u**2*X**2)+k*2*u**2*Z*X-u*ray(w, k)**2)
check("first flux", dt(p)-dx(u**2*w)+2*u*w**2)
check("second energy", dt(Z**2+u**2*X**2)-dx(2*u**2*Z*X)-2*u*p*X**2)

# Here u represents signed y. The identities below are rational.
z, r = u*w, u**2/2
J = (p*p-z*z)/p


def level(f):
    return dx(f)-w*dt(f)/p


def radial(f):
    return dt(f)/(u*p)


A = level(p)/J
B = level(z)/J
check("mixed derivative", p*A+z*B-Z)
check("spatial curvature", p*B+z*A-u*X)
check("compatibility of drift", (radial(J)-level(z/p))/J+2*w**2/(p*p-z*z))
check("p equation", radial(p)-z/p*A-B)
check("z equation", radial(z)-z/p*B-A-z/(2*r))
check("section Jacobian", p-u**2*w*w/p-J)
check("zero derivative p", s.limit(dt(p)/p, u, 0))
check("zero derivative J", s.limit(dt(J)/p, u, 0))
for k in (1, -1):
    check("speed on section %d" % k, (k-z/p)/J-k/(p+k*z))

# Symbolic high-frequency energy. The inverse derivative is 1/(i*xi).
a, b, tau, xi = s.symbols("a b tau xi", positive=True)
d, e = s.symbols("d e", real=True)
# a + i*d and b + i*e are the two complex amplitudes.
variables = (a, d, b, e)
rates = (-xi*e, xi*b, -xi*d+b/(2*tau), xi*a+e/(2*tau))


def evolution(f):
    return f.diff(tau)+sum(t*f.diff(v) for t, v in zip(rates, variables))


energy = a*a+d*d+b*b+e*e
cross = (d*b-a*e)/xi
check("uncorrected mode energy", evolution(energy)-(b*b+e*e)/tau)
check("inverse derivative pairing", evolution(cross)-(b*b+e*e-a*a-d*d)-cross/(2*tau))
corrected = energy-cross/(2*tau)
check("corrected mode energy", evolution(corrected)-corrected/(2*tau)-cross/(2*tau**2))
check("low frequency factor", evolution(b/s.sqrt(tau))+xi*d/s.sqrt(tau))
check("reflection of cross term", cross.subs({b:-b, e:-e})+cross)
check("spatial interpolation", s.sqrt(tau*tau**(-s.Rational(1, 2)))-tau**s.Rational(1, 4))
scale, speed = s.symbols("delta speed", positive=True)
space, time = scale**2/speed, scale/speed
check("wave scaling", time**2/scale-space**2/scale**3)
check("derivative norm scaling", s.sqrt(space)/speed-scale/speed**s.Rational(3, 2))
check("slope drop", (a*a-(a/2)**2)/2-3*a*a/8)
check("last layer lower bound", 3*(a/2)**2/(8*tau)-3*a*a/(32*tau))
print(count, "exact checks passed")
