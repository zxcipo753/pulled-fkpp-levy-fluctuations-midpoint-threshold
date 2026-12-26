#!/usr/bin/env python3
"""Offline checks for the weak-noise front calculations, using Python 3.8+.
Only the Python standard library is required.

The calculations run independently. A neighboring main.tex enables additional
document checks. The distribution manifest makes that source mandatory.
These checks do not implement the SPDE or verify the analytic arguments.
Numbers from quadrature and ODE integration are not rigorous enclosures.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import cmath
import math
import re


def require(value, name):
    if not value:
        raise AssertionError(name)


def close(x, y, tol, name):
    error = abs(x-y) / max(1, abs(x), abs(y))
    require(error <= tol, (name, x, y, error))
    return error


def exact():
    # Compare sparse formal polynomials for (4). The full boundary atom
    # D*u0 is supplied as input here, independently of the text of main.tex.
    one = {(): F(1)}
    def var(v):
        return {(v,): F(1)}

    def add(*args):
        out = {}
        for a in args:
            for mon, val in a.items():
                out[mon] = out.get(mon, 0) + val
        return {m: v for m, v in out.items() if v}

    def mul(*args):
        out = one
        for a in args:
            if not isinstance(a, dict):
                a = {(): F(a)}
            tmp = {}
            for (x, u), (y, v) in product(out.items(), a.items()):
                mon = tuple(sorted(x+y))
                tmp[mon] = tmp.get(mon, 0) + u*v
            out = tmp
        return {m: v for m, v in out.items() if v}

    def neg(a):
        return mul(-1, a)

    h, p, u, g, f, th, atom = map(var, "hpugftD")
    loss = add(u, neg(f))
    dh = add(atom, mul(h, p, u), neg(mul(h, loss)))
    bracket = mul(2, h, p, g)
    lhs = add(neg(mul(th, dh)), mul(F(1, 2), th, th, bracket))
    rhs = mul(th, add(neg(atom), mul(h, loss), mul(h, p, add(mul(th, g), neg(u)))))
    require(lhs == rhs, "general Ito polynomial")
    logistic = mul(u, add(one, neg(u)))
    require(add(mul(h, add(u, neg(logistic))), mul(h, p, add(logistic, neg(u))))
            == mul(h, u, u, add(one, neg(p))), "paired logistic reduction")
    z, zp, zpp, c = map(var, "zabc")
    uy = add(zp, neg(mul(c, z)))
    uyy = add(zpp, neg(mul(2, c, zp)), mul(c, c, z))
    require(add(uyy, mul(2, c, uy), z) ==
            add(zpp, z, neg(mul(c, c, z))), "linear conjugation")
    # Twice integrate a one-sided polynomial against (1-x)^m, m>=2,
    # on [0,1]. This toy check does not read or check the sign in the proof.
    def beta(j, k):
        return F(math.factorial(j)*math.factorial(k), math.factorial(j+k+1))
    for j in range(1, 9):
        for k in range(2, 9):
            integral = k*(k-1)*beta(j, k-2)
            regular = j*(j-1)*beta(j-2, k) if j >= 2 else 0
            require(integral-regular == int(j == 1), "one-sided monomial")
    # Check the sum inequality in the nonlinear gap barrier
    # F_a(v)=f(a)-f(a-v) for a finite sample of convex rear powers.
    for p in [2, 3, 4, 7]:
        for j, k, r in product(range(5), repeat=3):
            a, v, w = F(10-j, 10), F(k, 20), F(r, 20)
            def gap(x):
                return (1-a)**p-(1-a+x)**p
            require(gap(v)+gap(w) >= gap(v+w), "convex gap")
    print("PASS exact polynomial checks, monomial boundary examples and rear samples")


def margins():
    B, eta = 10000, F(1, 40)
    require(3-110 < -100 and 100+3 < 120, "mass caps")
    require(110-B < -9000 and 3+100-B < -9000, "unweighted tail")
    require(-400+125+3 < -250, "linear comparison")
    require(-1+2*eta < -F(3, 4), "integrated comparison")
    require(-F(3, 4)+F(1, 4) == -F(1, 2), "window")
    require(4-F(50, 2) < 0 and 3-12*F(3, 2) < 0, "tails and early absorption")
    require(F(2, 5)*2 < 1 and F(1, 32) < F(1, 16), "laboratory and shift")
    # Check slopes as well as values at the smallest strip parameter.
    require(F(1, 2)>F(2, 5) and 3+120+1-B//2 < -2*B//5, "bracket")
    require(F(1, 20)-F(1, 25) > F(4, B), "strip losses")
    require(F(4*10, 10**6) < F(1, 1000), "block eigenvalue")
    require(F(1, 100)+F(1, 1000) < F(2, 100) < F(1, 30) < F(1, 25),
            "nested lower estimates")
    require(F(1, 3)*2<1, "short interval exponential test")
    print("PASS selected rational exponent margins")


def kernel_checks():
    # Finite normalized CDF transfer in units pi^2=1. Residues of the
    # product differ from the infinite-series coefficients by a finite
    # factorial ratio. Verify the partial fractions with exact arithmetic.
    for m in [2, 3, 5, 8, 13, 21, 34]:
        lam = [j*j-1 for j in range(2, m+1)]
        residues = []
        for j in range(2, m+1):
            val = F(-1)
            for v in lam:
                if v != j*j-1:
                    val *= F(v, v-(j*j-1))
            ratio = F(math.factorial(m-1)*math.factorial(m+1),
                      math.factorial(m-j)*math.factorial(m+j))
            require(val == (-1)**(j+1)*j*j*ratio, "residue")
            residues.append(val)
        require(1+sum(residues) == 0, "CDF at zero")
        for s in [F(1, 17), F(1), F(31, 9), F(111)]:
            left = 1/s
            for v in lam:
                left *= v/(s+v)
            right = 1/s+sum(r/(s+v) for r, v in zip(residues, lam))
            require(left == right, ("transfer fractions", m, s))
    pi2 = math.pi**2
    def K(t, alternating=True):
        return math.fsum(((-1)**(j+1) if alternating else 1)*j*j*
                         math.exp(-(j*j-1)*pi2*t) for j in range(1, 151))
    times = [0.004*1.025**j for j in range(241)]
    vals = [K(t) for t in times]
    require(all(-2e-13 <= v <= 1+2e-13 for v in vals), "K range grid")
    require(all(x <= y+3e-13 for x, y in zip(vals, vals[1:])), "K grid")
    require(K(0.05, False) > K(0.2, False) > 1, "initial layer")
    require(K(0.05) < 1 < K(0.05, False), "opposite orientations")
    # The alternating expansion may be badly conditioned near zero.
    # Avoid integrating there by integrating its reflected image series.
    def images(t):
        # Inverse transform of sqrt(s)/sinh(sqrt(s)), times exp(pi^2 t).
        terms = []
        for k in range(15):
            a = 2*k+1
            terms.append((a*a/(2*t)-1)*math.exp(-a*a/(4*t)))
        return math.exp(pi2*t)*math.fsum(terms)/(2*pi2*math.sqrt(math.pi)*t**1.5)
    for t in [0.01, 0.025, 0.05, 0.125, 0.3, 0.5]:
        close(images(t), K(t), 2e-12, "heat images")
    for s in [10., 12., 50., 200.]:
        v = math.sqrt(s-pi2)
        target = v/(2*pi2*math.sinh(v))
        def integrand(t):
            a = (images(t) if t < 0.2 else K(t)) if t > 0 else 0
            return a*math.exp(-s*t)
        close(simpson(integrand, 0., 0.25, 2000)+simpson(integrand, 0.25, 5., 2400),
              target, 3e-11, "transmission transform")
    print("PASS exact finite transfer residues, sampled heat kernels and Laplace transforms")
    print("     K(0.05) = %.10f, J(0.05) = %.10f" % (K(0.05), K(0.05, False)))


def fractional_kernels():
    for a in (F(1, 10), F(1, 3), F(49, 100), F(1, 2), F(3, 5), F(9, 10)):
        for j in range(1, 51):
            lam = (j+1)**2-1
            mu = j*j/(a*a)-1
            atom = lam/mu
            for s in (F(2, 3), F(17)):
                require((1+s/mu)/(1+s/lam) == atom+(1-atom)*lam/(lam+s),
                        "mixture factor")
            if a <= F(1, 2):
                require(0 < atom <= 1, "mixture weight")
            elif j == 1:
                require(atom > 1, "first factor past half")
        angle = math.pi*float(a)
        coeff = [(-1)**(j+1)*j*math.sin(j*angle)/math.sin(angle)
                 for j in range(1, 121)]
        def response(t):
            return math.fsum(c*math.exp(-(j*j-1)*math.pi**2*t)
                             for j, c in enumerate(coeff, 1))
        vals = [response(0.003*1.02**j) for j in range(300)]
        if a <= F(1, 2):
            require(all(x <= y+3e-12 for x, y in zip(vals, vals[1:])),
                    "monotone response sample")
        else:
            require(max(vals) > 1.00001, "overshoot sample")
        # The independent boundary ODE gives the transform. Integrate
        # after t=e^r to resolve the short time lobe near the right wall.
        s = 12.
        def fn(r):
            t = math.exp(r)
            return t*response(t)*math.exp(-s*t)
        root = math.sqrt(s-math.pi**2)
        ode = (1/(2*math.pi*math.sin(angle)) *
               math.sinh(float(a)*root)/math.sinh(root))
        # Below t=0.00035 use heat images, avoiding spectral cancellation.
        def transformed(r):
            t = math.exp(r)
            if t >= 0.00035:
                return fn(r)
            ds = [1-float(a)+2*k for k in range(-4, 5)]
            images = math.fsum(d*math.exp(-d*d/(4*t)) for d in ds)
            return (t*math.exp(-root*root*t)*images /
                    (math.sqrt(4*math.pi*t**3)*2*math.pi*math.sin(angle)))
        close(simpson(transformed, -24., 2., 3200), ode, 1e-10,
              "fractional transfer transform")
    print("PASS exact mixture examples, fractional transfer grid and transform checks")


def outer_edge():
    # (57) uses b^3 L^eta / L^2. Here log powers are not sampled.
    require(F(1, 40) < 2, "fixed discrepancy occupation power")
    # In (59), v*(d_s + d_yy + 1)phi/phi on the Gaussian side is
    # 1-2*a + v + (4*a^2-a)*d^2/v. The drift contribution is nonpositive.
    a = F(1, 8)
    require(4*a*a-a == -F(1, 16) and 1-2*a+1 < 2, "Gaussian coefficients")
    # On the nonnegative part one has d^2/v<=32. Use e<3 so that
    # C=8*3^4 suffices. These checks do not verify the stopping argument.
    C = 8*3**4
    require(32*a == 4 and F(C, 4*3**4) >= 2, "singular-test parameter")
    for alpha in (0.51, 0.6, 0.75, 0.85, 0.95):
        def response(t):
            x = math.pi*alpha
            return math.fsum((-1)**(j+1)*j*math.sin(j*x)/math.sin(x) *
                             math.exp(-(j*j-1)*math.pi**2*t) for j in range(1, 120))
        # A narrow deterministic positive pulse. No random law is sampled.
        mid = math.fsum(response(0.15-k*1.e-5) for k in range(101))/101
        late = math.fsum(response(0.9-k*1.e-5) for k in range(101))/101
        require(mid > max(1., late)+1e-4, ("three-point excess", alpha, mid, late))
    print("PASS Gaussian coefficient arithmetic and deterministic overshoot examples")


def simpson(func, a, b, m):
    require(m % 2 == 0, "Simpson parity")
    h = (b-a)/m
    y = [func(a+j*h)*(1 if j in (0, m) else 4 if j % 2 else 2) for j in range(m+1)]
    return (h/3)*complex(math.fsum(z.real for z in y), math.fsum(z.imag for z in y))


def orbit(length, step, extra=0.):
    # f(v)=v(1-v)(1+extra*v). Start near 1 at x=0.
    # The reported slope with zero affine intercept is translation invariant.
    k = math.pi/length if length else 0.
    c = math.sqrt(1.-k*k)
    rate = math.sqrt(c*c+1+extra)-c
    eps = 1e-7
    x, g, d = 0., 1.-eps, c*(1.-eps)-rate*eps
    def deriv(x0, y0, v0):
        q = y0*math.exp(-c*x0)
        return v0, y0*(q*(1-extra+extra*q)-k*k)
    def rk(x0, y0, v0, dx):
        b1, b2 = deriv(x0, y0, v0)
        f1, f2 = deriv(x0+dx/2, y0+dx*b1/2, v0+dx*b2/2)
        j1, j2 = deriv(x0+dx/2, y0+dx*f1/2, v0+dx*f2/2)
        k1, k2 = deriv(x0+dx, y0+dx*j1, v0+dx*j2)
        return y0+dx*(b1+2*f1+2*j1+k1)/6, v0+dx*(b2+2*f2+2*j2+k2)/6
    last_q = g
    while x < 150+(length or 0):
        gn, dn = rk(x, g, d, step)
        qn = gn*math.exp(-c*(x+step))
        require(qn <= last_q+2e-12, "decreasing wave")
        if length and gn <= 0:
            lo, hi = 0., step
            for _ in range(44):
                mid = (lo+hi)/2
                if rk(x, g, d, mid)[0] > 0:
                    lo = mid
                else:
                    hi = mid
            end = x+(lo+hi)/2
            slope = rk(x, g, d, (lo+hi)/2)[1]
            require(slope < 0, "transverse zero")
            return -slope*math.exp(c*(length-end))
        x, g, d, last_q = x+step, gn, dn, qn
    require(length is None and d > 0, "critical wave")
    return d*math.exp(g/d-x)


def digamma(z):
    # Recurrence followed by the asymptotic series at large real part.
    accum = 0j
    while z.real < 32:
        accum -= 1/z
        z += 1
    u = z**-2
    return accum+cmath.log(z)-0.5/z-u*(1/12-u*(1/120-u*(1/252-u/240)))


def exp_rem(z):
    if abs(z) < 0.05:
        return sum(z**k/math.factorial(k) for k in range(2, 13))
    return cmath.exp(z)-1-z


def transforms():
    a, af = [orbit(None, 0.0025, e) for e in (0., 0.65)]
    for ref, extra in [(a, 0.), (af, 0.65)]:
        close(orbit(None, 0.005, extra), ref, 1e-6, "wave mesh")
    require(0 < a < 1 and af > 0 and abs(a-af) > 0.01, "distinct physical wave")
    seq = [orbit(t, 0.005) for t in (40, 80, 160, 320)]
    gaps = [abs(v-a) for v in seq]
    require(all(y < 0.55*x for x, y in zip(gaps, gaps[1:])), "finite-width waves")
    print("PASS numerical RK4 waves: a = %.10f, a_f = %.10f" % (a, af))
    print("     test slopes at widths 40,80,160,320 =", ", ".join("%.9f" % v for v in seq))
    pi2 = math.pi**2
    C = 2*pi2
    euler = 0.5772156649015328606
    def integration(f):
        return simpson(f, 0., 1., 4000)+simpson(f, 1., 52., 24000)
    def density(x):
        return C*math.exp(-x)/math.expm1(-x)**2
    errors = []
    for p, zeta in [(2, pi2/6), (3, 1.2020569031595942854), (4, pi2**2/90), (6, pi2**3/945)]:
        val = integration(lambda x: x**p*density(x) if x else (C if p == 2 else 0.))
        errors.append(close(val, C*math.factorial(p)*zeta, 3e-10, "cumulant"))
    for q in [0.03, 0.7, 1., 4.5, 13.]:
        def comp(x):
            if not x:
                return C*(q*q-q)/2
            r = -q*math.expm1(x)
            diff = (exp_rem(r)-q*exp_rem(x) if abs(r)<0.05 and x<0.05
                    else math.expm1(r)+q*x)
            return diff*density(x)
        errors.append(close(integration(comp), C*q*(math.log(q)+euler), 2e-9, "generator"))
    for xi in [-1.3, 0.125, 1., 2.125]:
        s = 1j*xi
        val = integration(lambda x: exp_rem(s*x)*density(x) if x else C*s*s/2)
        errors.append(close(val, -C*s*(digamma(1-s)+euler), 3e-10, "compensation"))
        # Integrate the ratio (46) in log q. Both multipliers are computed
        # numerically, without inserting a precomputed Gamma function.
        def weight(r):
            return cmath.exp((1-s)*r-math.exp(r))
        norm = simpson(weight, -48., 5., 20000)
        for phys in (a, af):
            b = math.log((a/pi2)*phys)
            def numerator(r):
                return C*weight(r)*((math.exp(r)-1)*(r-b)-1)
            ratio = simpson(numerator, -48., 5., 20000)/norm
            errors.append(close(ratio, val+C*s*(euler+b), 3e-10, "Fourier ratio"))
    print("PASS numerical cumulants, compensated generator and Fourier ratios")
    print("     max scaled discrepancy %.4g, logistic beta %.10f" %
          (max(errors), C*(euler+math.log(a*a/pi2))))


def oscillation_examples():
    # Theorem 5 uses two copies on the same grid. Subtract the anchor
    # and an arbitrary common deterministic displacement on a small grid.
    # This checks finite examples of the last inequality only.
    data = list(product(range(-2, 3), repeat=3))
    center = (0, F(2, 3), F(-1, 3))

    def osc(x):
        return max(x)-min(x)

    def centered(x):
        return tuple(t-x[0]-c for t, c in zip(x, center))

    def diff(x, y):
        return tuple(a-b for a, b in zip(x, y))

    for x, y in product(data, repeat=2):
        z, w = centered(x), centered(y)
        d = osc(diff(z, w))
        require(d == osc(diff(x, y)), "common centering and anchors")
        require(d <= osc(z)+osc(w) <= 2*(max(map(abs, z))+max(map(abs, w))),
                "two-copy oscillation bound")
    print("PASS finite mesh examples for the two-copy oscillation bound")


def document(source):
    """Check the companion's display structure and selected literal strings."""
    tex = source.read_text(encoding="utf8")
    labels = list(map(int, re.findall(r"\\begin\{equation\}\s*\\label\{eq:(\d+)\}", tex)))
    require(labels == list(range(1, 60)) and tex.count(r"\begin{equation}") == 59,
            "numbered displays")
    require(re.findall(r"\\label\{thm:(\d+)\}", tex) == list("12345"),
            "theorem labels")
    require(set(map(int, re.findall(r"\\eqn\{(\d+)\}", tex))) <= set(labels),
            "display references")
    stack = []
    # A small delimiter scanner for this document, not a general TeX parser.
    tokens = r"\\[()\[\]]|\\(?:begin|end)\{[A-Za-z*]+\}|(?<!\\)[{}]"
    pairs = {r"\(": r"\)", r"\[": r"\]", "{": "}"}
    for tok in re.findall(tokens, tex):
        if tok in pairs:
            stack.append(pairs[tok])
        elif tok.startswith(r"\begin"):
            stack.append(tok.replace(r"\begin", r"\end", 1))
        else:
            require(stack and stack.pop() == tok, ("delimiters", tok))
    require(not stack and "\x00" not in tex, "unclosed delimiters or null character")
    theorem = tex.split(r"\label{thm:5}", 1)[1].split(r"\end{theorem}", 1)[0]
    compact = "".join(theorem.split())
    target = (r"\lim_{B\to\infty}\limsup_{N\to\infty}"
              r"\mathbb{P}\{\max_{s\in\mathcal{G}_N}|Z_N(s)|>B\}\ge" "p.")
    require(target in compact, "supremum norm display")
    require(r"\max_{s\in\mesh}Z_N(s)-\min_{s\in\mesh}Z_N(s)" in compact,
            "oscillation display")
    print("PASS manuscript labels, delimiters and two marker expressions")


if __name__ == "__main__":
    exact()
    margins()
    kernel_checks()
    fractional_kernels()
    outer_edge()
    transforms()
    oscillation_examples()
    source = Path(__file__).resolve().with_name("main.tex")
    if source.is_file():
        document(source)
    else:
        require(not source.with_name("SHA256SUMS.txt").exists(),
                "incomplete distribution: missing main.tex")
        print("Standalone calculations only. No adjacent main.tex to inspect.")
    print("Diagnostic checks only. No SPDE, stopping, topology or convergence proof is certified.")
