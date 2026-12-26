# Lévy fluctuations and depth thresholds for pulled Fisher–KPP fronts with nonlocal feedback

**[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)** · December 26, 2026

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff) · [Verification program](verify.py)

## What does a front marker see?

Track the mass of an advancing population and the last crossings of two density levels, $n^{-1/3}$ and $n^{-2/3}$. After centering, all three observers see the same limiting displacement at any fixed list of observation times. The outer observer also sees short overshoots. Even the mass and the inner level can disagree during a jump. Figure 1 illustrates the two effects.

The paper treats a scalar stochastic Fisher–KPP equation and a cooperative system with finitely many types, common diffusivity and a fixed irreducible growth matrix. In the system, nonlinear regulation may depend on probability convolutions with no moment condition. Equations (60)–(62) specify the loss and noise assumptions. The sampling rates may differ, and the initial seed may occupy just one type. A projection onto the Perron mode need not have a closed drift or variance. Componentwise exponential tests recover the common amplitude. For the broader scalar class the centered comparison in Section 24.4 also covers a degenerate rear.

## Observations and results

Use the normalization of the relevant model. Write $\ell=\log n$, $T=\ell^3$, $L=\ell+3\log\ell$ and $c=\sqrt{1-\pi^2/L^2}$. For each position $P$ and common deterministic anchor $h$, let

$$
\Delta P(s)=P(h+Ts)-P(h),\qquad Z_P(s)=\Delta P(s)-\mathbb E\Delta P(s),\qquad 0\le s\le S.
$$

For a scalar density or a fixed convex combination of type densities $u^w$, the right-front mass is $ct+\int_{ct}^{\infty}u^w(t,x)\,dx$. Inverses take the last crossing on $x\ge ct$ of a density level or a prescribed amount of mass to the right, with fallback $ct$. The support endpoint uses strict positivity. See Theorem 1 and Section 12 for scalar rear and whole-line hypotheses.

Mass alone allows $0\le h\le C_*T$. For inverse and support observations take $b_*L^2\le h\le C_*T$ with $b_*>0$. Use the raw measurements at deterministic times and linear interpolation for paths on a deterministic partition of $[0,S]$ containing both endpoints, with scaled gaps at most $1/T$.

For a vanishing threshold set $a=\limsup(-\log q_n)/\log n$. When that ratio converges, denote its limit by $\alpha$. Mass, fixed admissible thresholds and thresholds vanishing at subpower rates have depth zero.

| Observation | Conclusion for centered displacement | Reference |
|---|---|---|
| Mass and other markers of depth zero | Scalar and strong vector $M_1$ convergence, with uniformly negligible differences at a common anchor | Theorems 1, 2 and 6 |
| Either inverse at any positive $q_n\to0$ | Scalar tightness in $M_1$ or $M_2$ exactly for $a\le1/2$. Supremum norms and oscillations are tight exactly for $a<1$ | Corollary 1 |
| A finite list of limiting depths below one | The product of scalar $M_1$ spaces allows different depths through $1/2$. Strong vector $M_1$ and $M_2$ require equal depths at most $1/2$ | Theorems 3, 4, 6 and 8 |
| All upper limiting depths below one | Joint convergence in distribution in $L^p([0,S])$ for $1\le p<\infty$, including oscillating depths | Theorem 8 and Corollary 1 |
| $\log^+(nq_n)=o(L)$ or the support endpoint | Neither the supremum norm nor the oscillation is tight under any deterministic centering | Theorems 5 and 7 |

Oscillation is the maximum minus the minimum on the mesh. The microscopic result concerns the supremum of absolute values and the oscillation. The one-time microscopic law and $L^p$ behavior at or beyond depth one, including support, remain open. The system results assume local diffusion and a fixed spectral gap. They do not cover nonlocal dispersal or unequal diffusivities.

## The common process and its jumps

The centered Lévy process has no Gaussian part, variance $2\pi^4/3$ per unit of scaled time and characteristic exponent

$$
\psi_0(\xi)=2\pi^2\int_0^\infty(e^{i\xi x}-1-i\xi x)\frac{e^x}{(e^x-1)^2}\,dx .
$$

At every limiting jump of size $x>0$ the coordinate at depth $\alpha<1$ traces the increment $\log(1+(e^x-1)K_\alpha(v))$ with a common parameter $0\le v\le\infty$. The response in (76) can overshoot one, and distinct depths have distinct responses. Section 25 proves convergence of the ordered curves and gives the joint extrema law.

The [guide on page 8](main.pdf#page=8) links to the proofs. Sections 1–14 give the scalar estimates. Sections 15–21 derive the cooperative analogue. Sections 22–25 treat both models, including the comparison between an observation at a prescribed time and one selected by a stopping rule.

## Reproduction

Run the following commands in the distribution directory before rebuilding the paper.

~~~sh
export OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS.txt
python3 -I -S -B -W error verify.py
~~~

The checker needs only Python 3.8 or later and the standard library. With the source present it checks selected formulas and document structure. A copy of the program alone runs the arithmetic and numerical checks. A distribution with the manifest but without the manuscript source is rejected.

| Method | What is checked |
|---|---|
| Exact arithmetic | Scalar conjugation and exponential-test polynomials, sample rear inequalities, finite transfer and two-copy identities, 625 rational feedback states, two- and three-type adjoint stencils, boundary fluxes and selected strip exponents |
| Rational enclosures | Exponential series and a bound for all omitted modes in the four responses of Table 3, examples close to the midpoint, and a finite-width doubling pulse |
| Numerical diagnostics | Image and sine kernels, Laplace and Fourier integrals, scalar wave integration, cumulants and the increasing root used at the edge |
| Source checks | Numbered displays, theorem labels, selected references and literal expressions, balanced delimiters and agreement with Table 3 |

The program uses the heat and Green kernel estimates as inputs. It checks selected constants and examples. The stochastic bounds, stopping arguments, wave identification and functional convergence are analytic. The numerical quadratures and the plotted curves carry no certified error estimate.

To rebuild with a populated Tectonic cache while preserving the distributed PDF and its checksum, use a separate output directory.

~~~sh
mkdir -p ../build
OMP_NUM_THREADS=1 tectonic --only-cached --outdir ../build main.tex
~~~

The [MIT License](LICENSE) covers the manuscript and accompanying files.
