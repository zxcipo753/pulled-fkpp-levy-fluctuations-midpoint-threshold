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
from math import exp, expm1, factorial, fsum, isclose, log, pi, sin, sinh, sqrt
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


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix))


def scale(c, x):
    return tuple(c*v for v in x)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def check_system():
    # B = Q + diag(rho), with unequal switching, growth and variances.
    rho = (F(3, 4), F(5, 4))
    eps = (F(1, 4), F(1, 2))
    qmat = ((-F(1, 4), F(1, 4)), (F(1, 2), -F(1, 2)))
    B = ((F(1, 2), F(1, 4)), (F(1, 2), F(3, 4)))
    g = (1, 3)
    l, r = (F(1, 2), F(1, 2)), (F(2, 3), F(4, 3))
    require(mv(B, r) == r and mv(transpose(B), l) == l, "Perron pair")
    require(sum(l) == dot(l, r) == 1, "normalization")
    for i, j in product(range(2), repeat=2):
        eye = int(i == j)
        require(B[i][j] == qmat[i][j]+rho[i]*eye, "rate decomposition")
        require(B[i][j] == F(1, 4)*eye+F(3, 4)*r[i]*l[j], "stable eigenvalue")
    for pscale, sign in ((F(2, 3), 1), (F(2), -1)):
        for i in range(2):
            require(sign*pscale*l[i]*(1-pscale*g[i]*l[i]) >= 0,
                  "dual scalar sub- and supersolutions")
    require(all(a > 2*b >= 0 for a, b in zip(rho, eps)), "strict scaling margin")

    def reaction(x, z):
        return add(mv(qmat, x),
                   tuple(xi*(1-xi)*(ri-ei*xi*(1-zi))
                         for xi, zi, ri, ei in zip(x, z, rho, eps)))

    for x in product((F(1, 5), F(1, 2), F(3, 4)), repeat=2):
        change = add(reaction(x, (1, 1)), scale(-1, reaction(x, (0, 0))))
        require(change == tuple(e*t*t*(1-t) for e, t in zip(eps, x))
                and min(change) > 0, "feedback at fixed local density")

    # The aggregation is not an autonomous scalar reduction.
    x, y = (F(1, 5), F(0)), (F(0), F(1, 5))
    require(dot(l, x) == dot(l, y), "same total")
    require(dot(l, reaction(x, (1, 1))) != dot(l, reaction(y, (1, 1))),
          "distinct projected drift")
    variance = tuple(gi*li**2 for gi, li in zip(g, l))
    require(dot(variance, x) != dot(variance, y), "distinct projected variance")
    # All entries of the limiting Perron projection are positive.
    require(all(ri*li > 0 for ri in r for li in l), "positive Perron projection")
    count = 0
    for v in product([F(i, 4) for i in range(5)], repeat=4):
        x, z = v[:2], v[2:]
        fx = reaction(x, z)
        loss = add(mv(B, x), scale(-1, fx))
        for i in range(2):
            require(0 <= loss[i] <= 2*sum(x)*(mv(B, x)[i]+x[i]),
                  "component loss bound")
            if x[i] == 0:
                require(fx[i] >= 0, "lower face")
            if x[i] == 1:
                require(fx[i] <= 0, "upper face")
        for theta in (F(1, 100), F(1, 2), F(99, 100)):
            fy = reaction(scale(theta, x), scale(theta, z))
            for i in range(2):
                if x[i]:
                    require(fy[i] > theta*fx[i], "strict subhomogeneity")
        count += 1
    print("PASS Perron decomposition, non-closure, dual barriers and",
          count, "rational feedback states")
    return B, l, r, g


def stencil(arr, i, advection, matrix, h):
    second = add(add(arr[i+1], arr[i-1]), scale(-2, arr[i]))
    first = add(arr[i+1], scale(-1, arr[i-1]))
    return add(add(scale(1/h**2, second), scale(advection/h, first)), mv(matrix, arr[i]))


def check_adjoint(B, l, r, g):
    # Exact summation by parts on a path with zero-extended test p.
    # Interior U has nonzero traces. The normal derivative terms are positive.
    N, c, h = 31, F(7, 8), F(1, 5)
    pts = range(N+1)
    U = [(F(1+(i*i+3*i) % 39, 42), F(1+(i**3+2*i) % 75, 77)) for i in pts]
    p = [(F(i*(N-i), N*N), F(i*(N-i)*(i+2), 2*N**3)) for i in pts]
    totals = [0, 0]
    for i in range(1, N):
        gamma = tuple(gi*pi_**2 for gi, pi_ in zip(g, p[i]))
        # Interior residual becomes the half-bracket at linear variance.
        residual = add(stencil(p, i, -c, transpose(B), h), scale(-1, gamma))
        totals[0] += h*dot(p[i], stencil(U, i, c, B, h))
        # Compute the bracket separately with h_a=2*n*p_a and G/n.
        n = 17
        G = tuple(tuple(g[j]*U[i][j] if j == k else F(0) for k in range(2))
                  for j in range(2))
        test = scale(2*n, p[i])
        bracket = dot(test, mv(G, test))/n
        require(bracket/2 == 2*n*dot(gamma, U[i]), "linear covariance cancellation")
        totals[1] += h*(dot(residual, U[i])+bracket/(4*n))
    flux = ((1/h-c)*dot(p[1], U[0])+(1/h+c)*dot(p[N-1], U[N]))
    require(flux > 0 and totals[0]-totals[1] == flux, "discrete adjoint and flux signs")
    # Check the inward-coordinate reversal and time-dependent vector factor
    # in the short backwards test without assuming the type mixture equilibrated.
    z, b = (F(7, 29), F(2, 17)), (F(2, 3), F(1, 9))
    phi, dx, dxx, C1, epsilon = F(3, 5), F(-8, 9), F(8, 11), 4, F(1, 23)
    Be = tuple(tuple((1-epsilon)*B[i][j]-epsilon*int(i == j)
                     for j in range(2)) for i in range(2))
    db = add(mv(transpose(Be), b), scale(-1, b))
    dphi = dxx+2*c*dx+phi-C1*phi**2
    discrepancy = ((dxx+2*c*dx-dphi)*dot(b, z)
                   +phi*(dot(b, mv(Be, z))-dot(db, z)))
    require(discrepancy == C1*phi**2*dot(b, z), "backwards adjoint")
    # Dual slope conventions must offset a change of normalization.
    for t in (F(11, 7), F(1, 20)):
        require(dot(scale(t, l), scale(1/t, r)) == 1, "dual normalization")
    print("PASS adjoint, linear variance cancellation, both boundary fluxes, reverse test")


def exp_negative(x, order=72):
    """Exact lower and upper bounds from the positive Taylor series of exp(x)."""
    x = F(x)
    require(0 <= x < order+2, "Taylor ratio")
    term, partial = F(1), F(1)
    for k in range(1, order+1):
        term *= x/k
        partial += term
    tail = term*(x/(order+1))/(1-x/(order+2))
    return 1/(partial+tail), 1/partial


def kernel_box(alpha, start=F(1), end=F(1)):
    """Enclose K_alpha for start <= pi^2*v <= end, including all omitted modes."""
    require(F(19, 20) <= start <= end <= 4, "kernel interval")
    # sin(j*pi*alpha)/sin(pi*alpha) for j=1,2,3, including the alpha=0 limit.
    ratios = {F(0): (1, 2, 3), F(1, 3): (1, 1, 0),
              F(1, 2): (1, 0, -1), F(2, 3): (1, -1, 0)}[alpha]
    lo, hi = F(0), F(0)
    for j, ratio in enumerate(ratios, 1):
        c = (-1)**(j+1)*j*ratio
        l = exp_negative((j*j-1)*end)[0]
        u = exp_negative((j*j-1)*start)[1]
        lo += min(c*l, c*u)
        hi += max(c*l, c*u)
    # |a_j|<=j^2. The majorant ratio from j=4 is at most (5/4)^2 exp(-9*start).
    tail = 16*exp_negative(15*start)[1]/(1-F(25, 16)*exp_negative(9*start)[1])
    require(tail >= 16*exp_negative(15*start)[0] > 0, "tail majorant includes mode four")
    return lo-tail, hi+tail


def check_response():
    for a in (F(1, 10), F(1, 3), F(1, 2), F(501, 1000), F(2, 3), F(9, 10)):
        for i in range(1, 81):
            lm = (i+1)**2-1
            mu = i*i/(a*a)-1
            mass = lm/mu
            require((mass <= 1) == (a <= F(i, i+1)), "rate ordering")
            s = F(31, 13)
            require((1+s/mu)/(1+s/lm) ==
                  mass + (1-mass)*lm/(lm+s), "Laplace mixture identity")
    boxes = [kernel_box(a) for a in (F(0), F(1, 3), F(1, 2), F(2, 3))]
    require(boxes[0][0] > F(4, 5), "positive bulk response")
    require(boxes[0][1] + F(9, 100) < boxes[1][0], "vector separation I")
    require(boxes[1][1] + F(9, 100) < boxes[2][0], "vector separation II")
    require(boxes[2][1] < 1 and boxes[3][0] > F(109, 100), "midpoint and overshoot")
    print("PASS product factors and rigorously enclosed response at pi^2 v = 1")
    for name, (low, high) in zip(("0", "1/3", "1/2", "2/3"), boxes):
        # Directed rounding with rational bounds.
        left, right = (low*10**6).__floor__(), (high*10**6).__ceil__()
        print(f"      alpha {name:>3}    [{left}/10^6, {right}/10^6]")
    # Numerically test an independent Laplace-transform formula by integrating
    # the Dirichlet sine series termwise after removing t in [0,t0].
    tau = 0.002
    for a in (0.2, 0.5, 0.7):
        for s in (11., 27., 52.):
            r = sqrt(s-pi*pi)
            exact = sinh(a*r)/(2*pi*sin(pi*a)*sinh(r))
            terms = []
            for j in range(1, 130):
                rate = (j*j-1)*pi*pi+s
                coef = (-1)**(j+1)*j*sin(j*pi*a)/sin(pi*a)
                terms.append(coef*exp(-rate*tau)/rate)
            # Small-time image density integrated by midpoint quadrature.
            m = 2000
            def image_integrand(t):
                return (exp(-(s-pi*pi)*t)/(2*pi*sin(pi*a)*sqrt(4*pi*t**3))
                        *fsum((1-a+2*i)*exp(-(1-a+2*i)**2/(4*t)) for i in range(-3, 4)))
            value = fsum(terms)+tau/m*fsum(image_integrand((i+.5)*tau/m)
                                           for i in range(m))
            require(isclose(value, exact, abs_tol=1.e-10, rel_tol=1.e-9),
                  ("Laplace comparison", a, s, value, exact))
    print("PASS independent image/series Laplace comparisons (numerical)")
    return boxes


def check_pulse():
    # Any probability-weighted superposition with ages in this interval
    # stays in the convex hull of the enclosed multiplicative responses.
    # Test a doubling pulse, initially one unit of mass, finally two.
    inner, mid, outer = (F(1, 3), F(1, 2), F(2, 3))
    ages = F(19, 20), F(21, 20)
    for a in (inner, mid, outer):
        old = kernel_box(a, F(19, 5), F(4))
        require(max(abs(v-1) for v in old) < F(1, 20000), "late trace")
    ui = 1+kernel_box(inner, *ages)[1]
    lm = 1+kernel_box(mid, *ages)[0]
    lo = 1+kernel_box(outer, *ages)[0]
    # log(a/b) >= (a-b)/a for a>=b>0. The ratio test checks height
    # separation without numerically subtracting logarithms.
    require((lm-ui)/lm > F(1, 25), "off-diagonal trace at inner depths")
    require((lo-2-F(1, 20000))/lo > F(1, 25), "persistent overshoot")
    require(lo > 2 and ui < 2, "ordering of the lifted curve")
    print("PASS nonzero-width pulse, log separation and overshoot > 1/25")


def check_edge_constants():
    # For time in [1,2] on the interval of length 2, the relative
    # error after retaining only the ground state is at most this.
    require(sum(F(2**i, factorial(i)) for i in range(7)) > 7, "exp(2) > 7")
    err = F(4, 7**3)/(1-F(9, 4*7**5))
    require(err < F(1, 2), "slab higher modes")
    c2 = F(1, 2)*F(1, 2)*F(1, 243)*F(1, 2)
    require(c2 == F(1, 1944), "slab uniform lower coefficient")
    # The stationary point of u^(3/2) exp(-u/16) is 24.
    require(F(3, 2)*16 == 24 and 36*24**3 < 720**2, "reflected density bound")
    green_small = 720**2*factorial(3)*2**4
    green_large = 4*3**2*2*16**4
    require(green_small == 720**2*96 and green_large == 72*16**4,
          "two Green integral estimates")
    for C1 in (F(1), F(10), F(10**6)):
        Cp = 3*C1*(green_small+green_large)
        require(Cp >= 3*C1*(720**2*96+72*16**4), "Green loss coefficient")
        a = c2/(2*Cp)
        require(a*c2-Cp*a*a == a*c2/2 > 0, "quadratic loss vs linear input")
    # Exponents in the deterministic-observation estimate and the last
    # localization. The moment p infers 2p by applying BDG and Minkowski.
    left, right, p, duration = -10, 6, 1, 6
    for _ in range(3):
        left, right, p, duration = left+1, right-1, 2*p, duration-1
    require((left, right, p, duration) == (-7, 3, 8, 3), "nested cylinders")
    require(F(p, 2) > 1 and left <= -1 and right >= 2 and duration >= 1,
          "spatial chaining")
    # The power inequalities below are in L. Logarithms have strict slack.
    eta, width = F(1, 40), 10000
    require(1-2*eta > F(3, 4) and eta < 2, "occupation and short-window powers")
    require(3+120-width//2 < -F(2*width, 5), "tilted noise bracket")
    require(-400+125+3 < -250 and -width//20+3 < -450, "tilt comparison")
    require(4*10*F(1, 10**6) < F(1, 1000), "nested block decay")
    # Direct numerical tests of root selection, including very slowly
    # diverging log(nq_n) and the case j much larger than log L.
    for L in (1.e4, 1.e7, 1.e10):
        c = sqrt(1-(pi/L)**2)
        for target in (log(log(L)), log(L), sqrt(L), L**0.8):
            low, high = 2/c, L
            for _ in range(100):
                mid = (low+high)/2
                if c*mid-2*log(mid) < target:
                    low = mid
                else:
                    high = mid
            j = (low+high)/2
            require(j > 2/c and isclose(c*j-2*log(j), target, rel_tol=2e-13),
                  "increasing branch e^(cj)/j^2")
    print("PASS slab coefficients, killed-heat loss, moment margins and root diagnostics")


def check_symbol():
    from cmath import exp as cexp
    # After compensation the j-th integral equals z^2/(j(j-z)).
    # Exact rational check with real z<1, numerical with imaginary z.
    for z in (F(-7, 5), F(7, 13), F(0)):
        for j in range(1, 64):
            require(F(j)/(j-z)-1-z/j == z*z/(j*(j-z)), "compensated mode")
    for xi in (0.1, 1.0, 3.1):
        z = xi*1j
        N = 30000
        # Tail: leading z^2 sum j^-2 and z^3 sum j^-3.
        series = (sum(z*z/(j*(j-z)) for j in range(1, N+1))
                  +z*z*(1/N-1/(2*N*N))+z**3/(2*N*N))
        # Independent Simpson quadrature. Near zero use the stable
        # real and imaginary parts of the compensated exponential.
        def integrand(x):
            if not x:
                return z*z/2
            a = xi*x
            numerator = complex(-2*sin(a/2)**2, sin(a)-a)
            return numerator*exp(-x)/expm1(-x)**2
        num, end = 60000, 46.
        step = end/num
        integral = step/3*(integrand(0)+integrand(end)+sum(
            (4 if j % 2 else 2)*integrand(step*j) for j in range(1, num)))
        require(abs(integral-series) < 4e-10, ("Fourier integral", xi, integral, series))
        require(integral.real < 0 and integral.imag < 0, "positive jump skew sign")
        require(abs((cexp(z)-1-z).imag-(sin(xi)-xi)) < 1e-13, "phase sign")
    n = 20000
    s2 = fsum(1/(j*j) for j in range(1, n+1))
    require(s2+1/(n+1) < pi**2/6 < s2+1/n, "second moment tail")
    require(isclose(2*pi**2*factorial(2)*pi**2/6, 2*pi**4/3), "Levy variance")
    print("PASS compensated exponent identities, Fourier quadrature and variance")


def check_stencils():
    """Nonaffine traces, three types and two different spectral gaps."""
    l = (F(6, 11), F(3, 11), F(2, 11))
    r = (F(11, 18), F(11, 9), F(11, 6))
    require(sum(l) == dot(l, r) == 1, "three-type normalization")
    count = 0
    for eps in (F(1, 4), F(1, 10**8)):
        # Conjugate a lazy cyclic transition matrix by diag(r).
        B = tuple(tuple(r[i]/r[j]*((1-eps)*int(i == j)+eps*int((i+1) % 3 == j))
                        for j in range(3)) for i in range(3))
        require(mv(B, r) == r and mv(transpose(B), l) == l, "cyclic Perron pair")
        for N, h, c in product((4, 9, 18), (F(1, 4), F(1, 13)), (F(1, 2), F(99, 100))):
            U = [tuple(F(1+(i*i*(j+2)+i+3*j) % 23, 25) for j in range(3))
                 for i in range(N+1)]
            p = [tuple(F((i**(j+2)+i)*(N-i), N**(j+3)) for j in range(3))
                 for i in range(N+1)]
            forward, backward, diffusion = F(0), F(0), F(0)
            for i in range(1, N):
                lap = scale(1/h**2, add(add(U[i-1], U[i+1]), scale(-2, U[i])))
                diffusion += h*dot(p[i], lap)
                forward += h*dot(p[i], stencil(U, i, c, B, h))
                backward += h*dot(U[i], stencil(p, i, -c, transpose(B), h))
            flux = (1/h-c)*dot(p[1], U[0]) + (1/h+c)*dot(p[-2], U[-1])
            require(forward == backward+flux and flux > 0, "cyclic two-boundary identity")
            require(forward-diffusion != backward+flux, "nonzero forward diffusion")
            count += 1
    print("PASS", count, "nonaffine three-type stencils, including slow mixing")


def check_covariance():
    # G_11=(1-x)(x+y*x^(1/4)), G_22=y(1-y), w=(1,0).
    previous = F(0)
    for k in range(1, 8):
        t = F(1, 10**k)
        x, y = t**4, t
        G = (((1-x)*(x+y*t), F(0)), (F(0), y*(1-y)))
        w = (F(1), F(0))
        ratio = dot(w, mv(G, w))/x
        require(ratio == (1-t**4)*(1+t**-2) > previous, "one-type variance ratio")
        require(max(abs(G[0][0]-x), abs(G[1][1]-y)) <= t*(x+y),
                "small total-density error")
        previous = ratio
        # A second example with a nonzero cross-covariance and both faces zero.
        x0, y0 = x*(1-x), y*(1-y)
        H = ((x0, x0*y0), (x0*y0, y0))
        require(H[0][0]*H[1][1] > H[0][1]**2 > 0, "positive covariance")
        v = (F(2, 3), F(4, 5))
        change = dot(v, mv(H, v))-x*v[0]**2-y*v[1]**2
        require(abs(change) <= (x+y)**2, "quadratic covariance error")
    print("PASS single-type observation, unequal small densities and off-diagonal covariance")


def check_strip_and_centering():
    # B_* can be arbitrarily large. Compare exponents, not rounded values of L^-B.
    for width in (10000, 30000, 10**9):
        for j in range(8):
            b = (2**j)*width
            require(-F(b, 20)+3 < -F(b, 25) < -F(b, 30), "width-dependent loss")
            require(F(b, 100)+F(b, 1000) < F(2*b, 100) < F(b, 30),
                    "sine margins after narrowing")
            require(124-F(b, 2) < -F(2*b, 5), "convolution bracket margin")
    # For width 30000 and phi=L^-451, a rounded error L^-450 could erase
    # the signal although the desired block-start lower bound is positive.
    require(450 < 451 and 451+300 < 1000 < 1200, "endpoint precision example")
    require(F(1, 2)*F(1, 40) == F(1, 80) and -1+F(1, 80) < -F(3, 4),
            "weighted exceptional probability at startup")
    # Finite truncations of a nonintegrable rear. A shared offset cancels
    # after centering, even as its magnitude increases with the truncation.
    for n in (8, 32, 128):
        deficit = sum(F(2, k+2) for k in range(1, n+1))
        x = (F(-3, 4), F(5, 2), F(7, 3))
        y = tuple(v-deficit for v in x)
        require(sum(y)/3 != sum(x)/3, "changed mean")
        require(all(u-sum(x)/3 == v-sum(y)/3 for u, v in zip(x, y)),
                "centering removes a common offset")
    print("PASS variable strip widths, startup weight and finite centering examples")


def check_near_midpoint():
    # q=cos(pi*alpha), r=exp(-pi^2 v). Bound the tail from mode four.
    small = F(1, 10**8)
    for q in (small, F(0), -small):
        for r in (F(1, 2), F(1, 100)):
            main = -4*q*r**3+3*(4*q*q-1)*r**8
            tail = 16*r**15/(1-F(25, 16)*r**9)
            if q < 0 and r == F(1, 100):
                require(main-tail > 0, "late overshoot near the midpoint")
            else:
                require(main+tail < 0, "below the final value near the midpoint")
    print("PASS signed response enclosures across the midpoint")


def document(source, boxes):
    """Check the companion's display structure and selected literal strings."""
    tex = source.read_text(encoding="utf8")
    labels = list(map(int, re.findall(r"\\begin\{equation\}\s*\\label\{eq:(\d+)\}", tex)))
    require(labels == list(range(1, 95)) and tex.count(r"\begin{equation}") == 94,
            "numbered displays")
    require(re.findall(r"\\label\{thm:(\d+)\}", tex) == list("12345678"),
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
    compact = "".join(tex.split())
    for key in (r"z(2m,y)\gec_1\phi(y)-L^{-\mathsfB_*/25}",
                r"C_H(1+L+T)L^{-\mathsfB_*/20}\leL^{-\mathsfB_*/25}",
                r"\le\exp(-c_2e^{-ca})+\mathbbP(\mathcalC^c)",
                r"\left|Z_{N,M}(s)-Z_{N,P_{1/2}}(s)\right|\xrightarrow{\mathbbP}0",
                r"\log^+(nq_n)=o(L)", r"a\le1/2", r"\label{cor:depth}"):
        require(key in compact, ("missing display or condition", key))
    transfer = tex.split(r"\label{sub:24.4}", 1)[1].split(r"\label{sec:25}", 1)[0]
    require(all(r"\eqn{%d}" % j in transfer for j in (33, 49, 52, 55, 58))
            and r"\subsect{rear}" in transfer and r"\thm{2}" in transfer,
            "scalar transfer references")
    table = tex.split(r"\label{tab:response}", 1)[1].split(r"\end{table}", 1)[0]
    for key, (lo, hi) in zip(("0", "1/3", "1/2", "2/3"), boxes):
        left = (10**6*lo).__floor__()
        right = (10**6*hi).__ceil__()
        def decimal6(v):
            return "%d.%06d" % divmod(v, 10**6)
        row = r"\(%s\)&\([%s,%s]\)" % (key, decimal6(left), decimal6(right))
        require(row in "".join(table.split()), ("kernel table", row))
    print("PASS 94 displays, eight theorem labels, delimiters, selected formulas and kernel table")


if __name__ == "__main__":
    exact()
    margins()
    kernel_checks()
    fractional_kernels()
    outer_edge()
    transforms()
    oscillation_examples()
    check_adjoint(*check_system())
    check_stencils()
    check_covariance()
    check_strip_and_centering()
    boxes = check_response()
    check_near_midpoint()
    check_pulse()
    check_edge_constants()
    check_symbol()
    source = Path(__file__).resolve().with_name("main.tex")
    if source.is_file():
        document(source, boxes)
    else:
        require(not source.with_name("SHA256SUMS.txt").exists(),
                "incomplete distribution: missing main.tex")
        print("Standalone calculations only. No adjacent main.tex to inspect.")
    print("All finite checks passed. The stochastic estimates and path limits are analytic.")
