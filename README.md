# Lévy fluctuations of weakly noisy pulled fronts and the midpoint threshold for tightness

**[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)** · December 26, 2026

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff) · [Diagnostic calculations](verify.py)

## Which positions track the front?

Consider a one-dimensional stochastic Fisher–KPP equation with diffusion generator $\partial_{xx}$ and local white-noise variance $g(u)/n$, where $g(u)/u\to1$ as $u\downarrow0$. The reaction and variance hypotheses are given in the introduction. The right-front result allows any fixed measurable initial profile in $[0,1]$ with positive, possibly infinite integral and a right tail bounded by $Ce^{-\gamma x}$ for some $\gamma>1$. Spatial observations use the jointly continuous positive-time version of the field.

Write $n=N/\gamma_0$, $T=(\log n)^3$, $L=\log n+3\log\log n$ and $c=\sqrt{1-\pi^2/L^2}$. For a position $P$ let

$$
\Delta P(s)=P(h_N+Ts)-P(h_N),\qquad
Z_N(s)=\Delta P(s)-\mathbb E\Delta P(s),\qquad 0\le s\le S .
$$

The limiting process is centered and spectrally positive. Its characteristic exponent is

$$
\psi_0(\xi)=2\pi^2\int_0^\infty
(e^{i\xi x}-1-i\xi x)\frac{e^x}{(e^x-1)^2}\,dx .
$$

The compensation covers all jump sizes. The variance per unit of scaled time is $2\pi^4/3$. The moment conclusions in Section 12 include the step and apply at fixed orders.

| Observable | Conclusion | Location |
|---|---|---|
| Right-front mass, or the whole-line mass relative to a step under the stated rear hypotheses | Scalar $M_1$ convergence with any deterministic anchor from zero through $C_*T$ | Theorems 1–2 |
| Fixed density level, fixed inverse right-tail mass, or a threshold tending to zero with $-\log q_N=o(L)$ | Centered displacements are uniformly equivalent to centered mass in probability | Theorem 1 |
| Either inverse at $n^{-\alpha+o(1)}$ with $0<\alpha\le 1/2$ | Scalar $M_1$ convergence, jointly in the product topology | Theorem 3 |
| Either inverse at $n^{-\alpha+o(1)}$ with $1/2<\alpha<1$ | The same finite-dimensional limit, with failure of scalar $M_1$ tightness | Theorems 3–4 |
| Either inverse at $q/n$ for fixed $q>0$, or the right support endpoint | Both the supremum norm and the oscillation of $Z_N$ fail to be tight on the mesh | Theorem 5 |

For inverses and the support endpoint, $b_*L^2\le h_N\le C_*T$ with $b_*>0$. The deterministic scaled mesh $\mathcal G_N$ includes both endpoints and has spacing at most $1/T$. Path statements for inverses use linear interpolation. Last crossings are taken on $x\ge ct$ with fallback $ct$ when the set is empty. The right-front mass is $ct+\int_{ct}^\infty u(t,x)\,dx$. The whole-line mass requires additional hypotheses at the rear, which are listed in Theorem 1(ii).

For each of the three microscopic markers in Theorem 5, some $p>0$ satisfies

$$
\lim_{B\to\infty}\limsup_{N\to\infty}
\mathbb{P}\{\max_{s\in\mathcal{G}_N}|Z_N(s)|>B\}\ge p.
$$

The same bound holds for $\max_{s\in\mathcal G_N} Z_N(s)-\min_{s\in\mathcal G_N} Z_N(s)$. The proof uses the oscillation of the difference of two independent copies. It makes no claim about the one-sided maximum alone.

The time interval is bounded in scaled units. The paper leaves open the fixed-time microscopic law, the full transition for thresholds with $-\log q_N/\log n\to1$, and a corresponding higher-order long-time speed formula at fixed noise.

## Reading the proof

- Sections 1–6 construct the exponential tests, compare them to the first sine projection, and bound rapid falls of that projection.
- Sections 7–10 transfer the boundary input to the visible wave, identify the Lévy exponent, justify expectation centering and extend the mass limit to time zero.
- Sections 11–14 identify the midpoint through the heat kernel. The stopping times in Section 13 concentrate a macroscopic rise in a time short compared with $L^2$. Section 14 uses a separate argument for the microscopic edge.
- The appendix explains why initial saturation, the mass convention and zero variance at saturation matter.

## Reproduction

Run the following in the directory containing the files. Check the distributed hashes before rebuilding the PDF, since another build can change the PDF metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
tectonic main.tex
~~~

The calculations run with a standalone copy of the script on Python 3.8 or later using only the standard library. They need no network, simulation data or random input. When the adjacent manuscript source is present, the script also checks its structure. A missing source is an error in a directory containing the distribution manifest. Tectonic may download TeX packages on first use.

| Check | Scope |
|---|---|
| Exact arithmetic | Formal polynomials in (2) and (4), one-sided monomial examples, samples of the convex rear sum inequality, selected exponent margins, finite transfer residues and mixture factors, and two-copy inequalities on small grids |
| Floating point | Sampled sine and image kernels, Laplace transforms, deterministic pulses, wave slopes from Runge–Kutta integration, and quadrature for selected cumulants, generator values and Fourier ratios |
| Manuscript structure | Consecutive labels for 59 displays and five theorems, a limited delimiter scan, and the two expressions in Theorem 5 |

The boundary atom and bracket in (4) are inputs to the algebraic checks. The numerical results are diagnostics without rigorous error enclosures. The program does not verify the SPDE, the stopping arguments, path tightness, or convergence. Those proofs are analytic.

## License

The [MIT License](LICENSE) applies to the manuscript and accompanying files.
