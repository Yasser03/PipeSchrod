# Solving the Schrödinger Equation with Matrix Methods

Five matrix methods — the matrix method, matrix Numerov, a five-point stencil, the Fourier grid Hamiltonian and the relativistic spinless Salpeter equation — implemented in the pipe-chained **PipeSchrod** package, validated against exact spectra and against the published quarkonium tables they come from.

**Dr. Yasser Mustafa (A. M. Yasser)** · Theoretical Nuclear & Particle Physics · ⏱ 16 min read · PipeSchrod v1.2.0

## Contents

1. [Introduction](#1-introduction)
2. [The Radial Schrödinger Equation](#2-the-radial-schrödinger-equation)
3. [Introducing PipeSchrod](#3-introducing-pipeschrod)
4. [Method 1 — The Matrix Method](#4-method-1--the-matrix-method)
5. [Method 2 — Matrix Numerov](#5-method-2--matrix-numerov)
6. [Method 3 — The Five-Point Stencil](#6-method-3--the-five-point-stencil)
7. [Method 4 — The Fourier Grid Hamiltonian](#7-method-4--the-fourier-grid-hamiltonian)
8. [Method 5 — The Spinless Salpeter Equation](#8-method-5--the-spinless-salpeter-equation)
9. [How Accurate Are They?](#9-how-accurate-are-they)
10. [Charmonium Results](#10-charmonium-results)
11. [Spin-Dependent Forces](#11-spin-dependent-forces)
12. [The PipeSchrod API in Full](#12-the-pipeschrod-api-in-full)
13. [What Changed in Version 1.2](#13-what-changed-in-version-12)
14. [Conclusion](#14-conclusion)

## 1. Introduction

> The Schrödinger equation encodes every observable of a non-relativistic quantum system, yet for the potentials physicists care about most — the Cornell funnel that confines quarks, the Woods–Saxon well of the nuclear shell model — it has no closed-form solution. Matrix methods turn it into a linear-algebra problem that a laptop solves in milliseconds.

This article walks through five matrix methods for the radial Schrödinger equation, as implemented in **PipeSchrod**, a Python package built around the `>>` pipe operator. Every number and figure below was produced by the package itself (v1.2.0), and the package's test suite checks them, together with the published tables they reproduce.

```python
from pipeschrod import PipeSchrod
from pipeschrod.steps import Cornell, Grid, Solve, Compare, Plot, Export

(PipeSchrod(m1=1.4495, m2=1.4495)
 >> Cornell(alpha=0.5317, b=0.1497)
 >> Grid(N=200, rmax=20.0)
 >> Solve("all")
 >> Compare()
 >> Plot("dashboard")
 >> Export("csv", path="charmonium.csv"))
```

The benchmark throughout is **charmonium**, the cc̄ family discovered with the J/ψ in the "November Revolution" of 1974. The spin-independent parameters are potential V1 of Ali & Yasser (2015): α = 0.5317, b = 0.1497 GeV², m<sub>c</sub> = 1.4495 GeV.

## 2. The Radial Schrödinger Equation

For two particles in a central potential V(r), writing ψ = [u(r)/r] Y<sub>LM</sub> separates the angles and leaves a one-dimensional problem for the reduced radial function u(r):

$$
-\frac{1}{2\mu}\frac{d^2u}{dr^2} + \left[\frac{L(L+1)}{2\mu r^2} + V(r)\right]u(r) = \varepsilon\,u(r),
\qquad \mu = \frac{m_1 m_2}{m_1+m_2}
$$

in natural units (ħ = c = 1, energies in GeV, distances in GeV⁻¹; 1 GeV⁻¹ = 0.1973 fm). PipeSchrod reports total masses, E = m₁ + m₂ + ε. Bound states obey u(0) = 0 and u(∞) = 0.

### The Cornell potential

One-gluon exchange gives a colour-Coulomb attraction at short distance; the colour flux tube gives linear confinement at long distance:

$$
V(r) = -\frac{4\alpha}{3r} + b\,r + C
$$

where 4/3 is the SU(3) colour factor of a quark–antiquark singlet.

![Figure 1. The Cornell potential with the first four S-wave levels.](docs/article/fig1_potential.png)

*Figure 1. The Cornell potential (α = 0.5317, b = 0.1497 GeV²) with the first four S-wave levels, drawn at E − (m₁+m₂) on the same energy scale as V(r). Each level meets the potential at its classical turning point.*

### The grid

All five methods use the grid of Ali & Yasser (2015). The interval [0, r<sub>max</sub>] is divided into N steps of size d = r<sub>max</sub>/N, and u is sampled at the N−1 interior points:

$$
r_i = i\,d, \qquad i = 1, \dots, N-1, \qquad u(0) = u(r_\text{max}) = 0
$$

The boundary conditions are therefore built in exactly at r = 0 and r = r<sub>max</sub>, and the potential is never evaluated at the singular point r = 0. The Hamiltonian becomes an (N−1)×(N−1) matrix whose eigenvalues are the spectrum and whose eigenvectors are u(r<sub>i</sub>). The methods differ only in how they represent the kinetic operator −d²/dr².

## 3. Introducing PipeSchrod

PipeSchrod belongs to the Pipe family (PipeFrame, PipePlotly, PipeScrape). Every step of a calculation — the system, the potential, the grid, the solvers, plots and exports — is a `>>` step on a `PipeSchrod` object.

![Figure 2. The PipeSchrod pipe chain.](docs/article/fig2_pipeline.png)

*Figure 2. The `>>` chain. Each step returns a new object, so a base pipe can be branched without recomputation.*

The pipe is immutable, so a base calculation can be defined once and branched freely:

```python
base = (PipeSchrod(m1=1.4495, m2=1.4495)
        >> Cornell(alpha=0.5317, b=0.1497)
        >> Grid(N=200, rmax=20.0))

matrix_pipe   = base >> Solve("Matrix")     # base is unchanged
salpeter_pipe = base >> Solve("Salpeter")   # independent branch
all_pipe      = base >> Solve("all")        # all five solvers
```

Published parameter sets are one call away; each carries its reference and reproduces the table it comes from:

```python
chi_c0 = (PipeSchrod.from_preset("Yasser2020_V3", L=1, S=1, J=0)
          >> Grid(N=200, rmax=20.0) >> Solve("Matrix"))
chi_c0.result.bound_energies[0]   # 3.4409 GeV
```

## 4. Method 1 — The Matrix Method

The most direct approach replaces the second derivative by the three-point central difference:

$$
\frac{d^2u}{dr^2}\bigg|_{r_i} \approx \frac{u_{i+1} - 2u_i + u_{i-1}}{d^2} + O(d^2)
$$

The Hamiltonian is tridiagonal:

$$
H_{ii} = m_1 + m_2 + \frac{1}{\mu d^2} + V(r_i) + \frac{L(L+1)}{2\mu r_i^2},
\qquad H_{i,i\pm1} = -\frac{1}{2\mu d^2}
$$

```python
pipe = base >> Solve("Matrix")
```

**Pros:** simple, sparse, and — as Section 9 shows — the most accurate of the grid methods for Coulombic potentials such as Cornell, with an error of 0.15 MeV for the charmonium 1S at N = 200. **Cons:** its O(d²) convergence is slow for smooth potentials.

## 5. Method 2 — Matrix Numerov

Numerov's method integrates u″ = f(r)u with a local error of O(d⁶) per step, using the three-point relation

$$
\frac{u_{i+1} - 2u_i + u_{i-1}}{d^2} = \frac{u''_{i+1} + 10\,u''_i + u''_{i-1}}{12} + O(d^4)
$$

Writing A = tridiag(1, −2, 1)/d² and B = tridiag(1, 10, 1)/12 gives A u = B u″, i.e. u″ ≈ B⁻¹A u. The matrix Numerov Hamiltonian (Pillai, Goglio & Walker 2012; Yasser & Nahool 2018) is

$$
H = (m_1 + m_2) - \frac{1}{2\mu}\,B^{-1}A + \operatorname{diag}\!\left[V(r_i) + \frac{L(L+1)}{2\mu r_i^2}\right]
$$

A and B commute, so B⁻¹A is symmetric; it is dense but decays rapidly away from the diagonal (Figure 3).

```python
pipe = base >> Solve("Numerov")
```

**Pros:** eigenvalues converge as O(d⁴) when (V − E)u vanishes at r = 0, as for the harmonic oscillator. **Cons:** truncating B drops the term u″(0)/12. That term is non-zero for a 1/r potential, where u″(0) = −2μκ u′(0), and for L ≥ 1. Numerov then converges as O(d²) (Coulomb, Cornell) or O(d³) (L ≥ 1).

## 6. Method 3 — The Five-Point Stencil

The five-point central difference

$$
u''_i \approx \frac{-u_{i+2} + 16u_{i+1} - 30u_i + 16u_{i-1} - u_{i-2}}{12\,d^2} + O(d^4)
$$

gives a pentadiagonal Hamiltonian. Near the walls the stencil reaches one point beyond the grid. Setting that ghost value to zero, as a plain truncation does, injects an error that makes S-wave eigenvalues converge only as O(d). The correct ghost value follows from the parity of the regular solution, $u \propto r^{L+1} f(r^2)$, which gives $u_{-1} = (-1)^{L+1} u_1$. PipeSchrod applies this correction:

```python
pipe = base >> Solve("FD5")
```

With it, the stencil converges as O(d⁴) for smooth potentials, and as O(d²) for Coulombic ones (Section 9).

## 7. Method 4 — The Fourier Grid Hamiltonian

The Fourier grid Hamiltonian (Marston & Balint-Kurti 1989) evaluates the kinetic energy in momentum space, where it is diagonal, and transforms back. For a radial problem the natural basis is the set of box eigenfunctions sin(kπr/r<sub>max</sub>), which vanish at both walls. The resulting kinetic matrix (Colbert & Miller 1992) is dense and known in closed form:

$$
\left(p^2\right)_{ij} = \frac{\pi^2}{2r_\text{max}^2}\,(-1)^{i-j}
\left[\frac{1}{\sin^2\!\frac{\pi(i-j)}{2N}} - \frac{1}{\sin^2\!\frac{\pi(i+j)}{2N}}\right],
\qquad
\left(p^2\right)_{ii} = \frac{\pi^2}{2r_\text{max}^2}\left[\frac{2N^2+1}{3} - \frac{1}{\sin^2\!\frac{\pi i}{N}}\right]
$$

with H = (m₁+m₂) + p²/2μ + diag(V<sub>eff</sub>). Its eigenvalues are exactly (kπ/r<sub>max</sub>)², k = 1 … N−1: the free particle in a box is solved without error.

```python
pipe = base >> Solve("FGH")
```

![Figure 3. One row of the kinetic matrix for each method.](docs/article/fig3_kinetic.png)

*Figure 3. One row of the kinetic matrix p² for each method (symlog scale). The matrix method couples nearest neighbours only, and the five-point stencil next-nearest. Numerov's B⁻¹A is dense but decays geometrically. The FGH row decays only as 1/(i−j)², which is what makes it spectrally accurate for smooth functions.*

**Pros:** spectral (exponential) convergence for smooth potentials: the 3D oscillator is exact to 10⁻¹³ GeV with only N = 50. **Cons:** a dense matrix (O(N²) memory, O(N³) time), and no advantage over the matrix method for a 1/r potential (Section 9).

## 8. Method 5 — The Spinless Salpeter Equation

For fast-moving quarks the kinetic energy p²/2μ should be replaced by its relativistic form:

$$
H = \sqrt{m_1^2 + p^2} + \sqrt{m_2^2 + p^2} + V(r),
\qquad p^2 = -\frac{d^2}{dr^2} + \frac{L(L+1)}{r^2}
$$

The square root of a differential operator is non-local. PipeSchrod builds p² in the FGH sine basis, *including* the centrifugal term, diagonalises it, p² = U diag(k²) Uᵀ, and forms the kinetic matrix U diag(√(m₁²+k²) + √(m₂²+k²)) Uᵀ, to which V(r) is added.

```python
pipe = base >> Solve("Salpeter")
```

Two properties are worth knowing. First, √(m² + p²) ≤ m + p²/2m, so Salpeter levels always lie below the Schrödinger levels for the same potential. Second, with a Coulomb term the Hamiltonian is bounded below only for 4α/3 ≤ 4/π (Herbst 1977), i.e. α ≤ 3/π ≈ 0.95 for Cornell, and its S-wave functions are mildly singular at r = 0. PipeSchrod warns above that bound, and does not report |R(0)|² for Salpeter states.

## 9. How Accurate Are They?

Figure 4 shows how the error of the lowest level falls with N for a smooth potential (the 3D harmonic oscillator, μ = ω = 1, exact E = 1.5) and for charmonium. The charmonium reference, E<sub>1S</sub> = 3.042330 GeV, comes from the matrix method at N ≈ 16 000 with two Richardson steps.

![Figure 4. Convergence of the lowest eigenvalue.](docs/article/fig4_convergence.png)

*Figure 4. Error of the lowest eigenvalue vs N. Left: for a smooth potential, Numerov and FD5 converge as N⁻⁴ and FGH is exact to rounding. Right: for the Cornell potential every grid method converges as N⁻²; the matrix method has the smallest error, and Richardson extrapolation of two matrix runs (N and 2N) gains three orders of magnitude. Its last point is limited by the six-decimal precision of the reference.*

| Charmonium 1S error (MeV) | N = 50 | 100 | 200 | 400 | 800 |
|---|---|---|---|---|---|
| Matrix | 2.508 | 0.617 | 0.153 | 0.038 | 0.009 |
| Numerov | 9.856 | 2.758 | 0.729 | 0.187 | 0.047 |
| FD5 | 9.555 | 2.714 | 0.723 | 0.186 | 0.047 |
| FGH | 10.101 | 2.793 | 0.734 | 0.188 | 0.047 |
| Matrix + Richardson (N, 2N) | 0.014 | 0.0012 | ≤ 0.0005 | | |

| Oscillator error (GeV) | N = 50 | 100 | 200 |
|---|---|---|---|
| Matrix | 6.3 × 10⁻³ | 1.6 × 10⁻³ | 3.9 × 10⁻⁴ |
| Numerov | 4.4 × 10⁻⁵ | 2.7 × 10⁻⁶ | 1.7 × 10⁻⁷ |
| FD5 | 1.1 × 10⁻⁴ | 7.3 × 10⁻⁶ | 4.6 × 10⁻⁷ |
| FGH | 2 × 10⁻¹⁴ | 4 × 10⁻¹⁴ | 2 × 10⁻¹³ |

**Why do the higher-order methods lose their advantage for Cornell?** Near the origin the regular solution of a 1/r potential is u = r − μκr² + …, with κ = 4α/3. Every grid method implicitly continues u through r = 0 as an odd function, and that continuation has a jump in u″ (from +2μκ to −2μκ). A kink in the second derivative caps any uniform-grid scheme at second order, however high its formal order. The practical remedy is cheap: compute E at N and 2N with the matrix method and combine them, $(4E_{2N} - E_N)/3$.

## 10. Charmonium Results

All five methods applied to the V1 charmonium model on the grid N = 200, r<sub>max</sub> = 20 GeV⁻¹:

| State | Spin-averaged PDG | Matrix | Numerov | FD5 | FGH | Converged | Salpeter |
|---|---|---|---|---|---|---|---|
| 1S | 3.0687 | 3.0425 | 3.0431 | 3.0431 | 3.0431 | 3.0423 | 2.9643 |
| 2S | 3.6740 | 3.6470 | 3.6476 | 3.6476 | 3.6476 | 3.6472 | 3.5587 |
| 3S | 4.039 (ψ(4040)) | 4.0618 | 4.0627 | 4.0627 | 4.0627 | 4.0623 | 3.9521 |

Masses in GeV. "Converged" is the N → ∞ Schrödinger value; the Salpeter column is at N = 1600, where it has converged to about 0.5 MeV (at N = 200 the 1S is 2.9692). V1 has no spin-dependent terms, so its S-wave levels are compared with the spin-averaged masses (3·M[³S₁] + M[¹S₀])/4.

**1. Precision.** At N = 200 every Schrödinger method is within 0.8 MeV of the converged value, and the matrix method within 0.15 MeV. The common intuition that higher-order stencils must win does not hold for a Coulombic potential (Section 9).

**2. The model.** The converged 1S and 2S lie 26–27 MeV below the spin-averaged experimental masses — reasonable for a two-parameter potential fitted across the whole spectrum.

**3. Relativistic shift.** The spinless Salpeter equation lowers the levels by 78 MeV (1S), 89 MeV (2S) and 110 MeV (3S). The shift is sizeable for charm quarks, whose ⟨v²⟩ ≈ 0.2–0.3, and it grows with excitation. A relativistic fit therefore needs its own parameters; it is not a correction to be added to a non-relativistic fit.

![Figure 5. Charmonium wave functions.](docs/article/fig5_wavefunctions.png)

*Figure 5. Left: the first four S-wave functions u(r) (matrix method); the n-th state has n−1 nodes. Right: the 1S from all five solvers. The four Schrödinger methods are indistinguishable, and the Salpeter state is more compact, because relativistic kinematics binds more strongly.*

Observables of the 1S state (matrix method, N = 200): ⟨r⟩ = 1.838 GeV⁻¹ (0.363 fm), r<sub>rms</sub> = 2.061 GeV⁻¹ (0.407 fm), momentum width β = √(3/2)/r<sub>rms</sub> = 0.594 GeV, and |R(0)|² = 2μ⟨dV/dr⟩ = 1.298 GeV³.

## 11. Spin-Dependent Forces

To split the multiplets, the potential needs the spin-dependent terms of one-gluon exchange plus scalar confinement (Barnes, Godfrey & Swanson 2005). PipeSchrod's `pot_type=2` adds the Gaussian-smeared contact hyperfine term to the zeroth-order Hamiltonian:

$$
V_{SS}(r) = \frac{32\pi\alpha}{9m_1m_2}\left(\frac{\sigma}{\sqrt\pi}\right)^3 e^{-\sigma^2r^2}\,\langle\mathbf S_1\cdot\mathbf S_2\rangle,
\qquad \langle\mathbf S_1\cdot\mathbf S_2\rangle = \tfrac12S(S+1) - \tfrac34
$$

`pot_type=3` also adds the spin-orbit and tensor terms,

$$
V_1(r) = \frac{1}{m_1m_2}\left[\left(\frac{2\alpha}{r^3} - \frac{b}{2r}\right)\langle\mathbf L\cdot\mathbf S\rangle + \frac{4\alpha}{r^3}\langle T\rangle\right],
$$

with ⟨L·S⟩ = ½[J(J+1) − L(L+1) − S(S+1)], and the tensor operator non-zero only for spin triplets with L > 0:

$$
\langle T\rangle = -\frac{L}{6(2L+3)}\ (J=L+1),\qquad \frac16\ (J=L),\qquad -\frac{L+1}{6(2L-1)}\ (J=L-1)
$$

These 1/r³ terms come from a 1/m² expansion and are attractive in some channels. Put into the Hamiltonian, they overwhelm the centrifugal barrier and drive the energy to −∞ (a ³P₀ "state" at −59 GeV on a 200-point grid). They are therefore added, as in the papers, as **first-order mass shifts** ΔE = ⟨u|V₁|u⟩ on top of the zeroth-order (type 2) solution.

![Figure 6. Charmonium and bottomonium multiplets vs PDG.](docs/article/fig6_multiplets.png)

*Figure 6. S- and P-wave multiplets from the published parameter sets Yasser2020_V3 (charmonium) and Hapareer2023_VIII (bottomonium), matrix method, N = 200, against PDG masses.*

| Charmonium (Yasser2020_V3) | η<sub>c</sub> | J/ψ | χ<sub>c0</sub> | χ<sub>c1</sub> | h<sub>c</sub> | χ<sub>c2</sub> |
|---|---|---|---|---|---|---|
| PipeSchrod (GeV) | 3.0171 | 3.1129 | 3.4409 | 3.5099 | 3.5175 | 3.5508 |
| PDG (GeV) | 2.9841 | 3.0969 | 3.4147 | 3.5107 | 3.5254 | 3.5562 |
| Difference (MeV) | +33 | +16 | +26 | −1 | −8 | −5 |

The first-order shifts are −84.0 MeV (χ<sub>c0</sub>), −15.0 MeV (χ<sub>c1</sub>) and +25.8 MeV (χ<sub>c2</sub>), and the physical ordering χ<sub>c0</sub> < χ<sub>c1</sub> < h<sub>c</sub> < χ<sub>c2</sub> comes out naturally. The model predicts the 2P multiplet at χ<sub>c0</sub> = 3.864, χ<sub>c1</sub> = 3.927, h<sub>c</sub> = 3.934 and χ<sub>c2</sub> = 3.967 GeV. Its 1S hyperfine splitting is 95.8 MeV, against 112.8 MeV measured.

| Bottomonium (Hapareer2023_VIII) | η<sub>b</sub> | Υ(1S) | χ<sub>b0</sub> | χ<sub>b1</sub> | h<sub>b</sub> | χ<sub>b2</sub> |
|---|---|---|---|---|---|---|
| PipeSchrod (GeV) | 9.3906 | 9.4514 | 9.8780 | 9.9104 | 9.9170 | 9.9337 |
| PDG (GeV) | 9.3987 | 9.4604 | 9.8594 | 9.8928 | 9.8993 | 9.9122 |
| Difference (MeV) | −8 | −9 | +19 | +18 | +18 | +21 |

## 12. The PipeSchrod API in Full

### 1. System

```python
PipeSchrod(m1=1.4495, m2=1.4495, L=0, S=1, J=1)       # quantum numbers are validated
PipeSchrod.from_preset("Yasser2020_V3", L=1, S=1, J=2) # masses + published potential
```

### 2. Potentials

```python
>> Cornell(alpha=0.5317, b=0.1497, C=0.0, pot_type=1, sigma=1.1412)
>> Harmonic(omega=1.0)                  # mass defaults to the reduced mass
>> Coulomb(Z=1.0, alpha_em=1/137.036)
>> WoodsSaxon(V0=0.05, R=5.0, a=0.6)    # GeV, GeV^-1
>> Morse(De=0.3, re=2.0, a=0.5)
```

### 3. Grid

```python
>> Grid(N=200, rmax=20.0)   # d = rmax/N, N-1 interior points, u = 0 at 0 and rmax
```

### 4. Solvers

```python
>> Solve("Matrix")                       # default
>> Solve("Numerov", "FD5", "FGH")        # several at once
>> Solve("all", leak_tol=1e-3)           # all five; box-convergence tolerance
```

A state counts as bound if it lies below the continuum (every state, for a confining potential) and less than `leak_tol` of its probability lies in the outer 10 % of the box.

### 5. Outputs

```python
>> Summary(n_states=6)          # eigenvalue table of one result
>> Compare()                    # side-by-side table of all solved methods
>> Plot("dashboard", "potential", "compare_wf", save="./figures")
>> Export("json", path="out.json")

r = pipe.result                 # or pipe["Matrix"]
r.bound_energies, r.bound_shifts, r.rms_radius(0), r.beta(0), r.psi_at_origin(0)
```

## 13. What Changed in Version 1.2

An earlier version of this article accompanied PipeSchrod 1.1. A theory review of the package against exact benchmarks and against the published papers led to these corrections, which are reflected throughout the text above:

- **Grid.** Version 1.1 placed the inner wall at r₀ − d with a fixed r₀ = 0.1 GeV⁻¹. That was correct only for N = 200, r<sub>max</sub> = 20; other grids were off by up to 1.7 GeV (N = 50), with errors that grew as N increased past 200. Version 1.2 uses the papers' grid, with walls exactly at 0 and r<sub>max</sub>.
- **Methods.** The solver called "FGH" in version 1.1 was a truncated five-point stencil, which converged only as O(d) for S-waves. It is now `FD5` with the correct ghost points, and `FGH` is a genuine sine-basis Fourier grid Hamiltonian. The O(d⁶) claim was withdrawn: no uniform-grid method beats O(d²) for a 1/r potential.
- **Results.** The earlier results table (1S ≈ 3.10 GeV for all methods) could not be reproduced by the code; the tables above are generated and tested. The relativistic shift is about 78 MeV for the 1S, not 15 MeV.
- **Spin-dependent terms.** These are now first-order shifts with the corrected tensor operator (1/m₁m₂ factor, sign for J = L−1, zero for singlets). In the Salpeter equation the centrifugal term moved inside the square root.

Details, with reproducible scripts, are in the repository's `docs/THEORY_REVIEW.md`, `docs/PAPERS_CROSSCHECK.md` and `CHANGELOG.md`.

## 14. Conclusion

Solving the Schrödinger equation numerically no longer requires Fortran monoliths. Recast as a matrix, the problem gives a whole quarkonium spectrum in milliseconds, and — just as important — it can be *checked*. Exact benchmarks reveal what each discretisation really delivers. For a 1/r potential the humble three-point matrix method, with one Richardson step, beats its higher-order rivals. For smooth potentials the Fourier grid Hamiltonian is exact to machine precision.

**PipeSchrod** gathers these methods behind an immutable, readable `>>` pipeline. Its published parameter sets reproduce the original tables, and a test suite keeps them honest. Whether you are teaching quantum mechanics or fitting quarkonium spectra, the pipeline handles the matrix algebra and leaves you free to think about the physics.

## References

1. M. S. Ali, A. M. Yasser, G. S. Hassan, Ch. C. Moustakidis, *Quantum Phys. Lett.* **5**, 7 (2016), doi:10.18576/qpl/050102; arXiv:1502.06569.
2. A. M. Yasser, G. S. Hassan, S. K. Elshamndy, M. S. Ali, arXiv:2010.07436 (2020).
3. T. A. Nahool, A. M. Yasser, M. Anwar, G. A. Yahya, *East Eur. J. Phys.* **3**, 31 (2020), doi:10.26565/2312-4334-2020-3-04.
4. A. M. Yasser, T. A. Nahool, *Open Access J. Phys.* **2**(3), 1 (2018), doi:10.22259/2637-5826.0203001.
5. A. M. Yasser, G. S. Hassan, T. A. Nahool, *J. Mod. Phys.* **5**, 1938 (2014), doi:10.4236/jmp.2014.517188.
6. M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, *East Eur. J. Phys.* **2**, 348 (2023), doi:10.26565/2312-4334-2023-2-41.
7. M. Pillai, J. Goglio, T. G. Walker, *Am. J. Phys.* **80**, 1017 (2012), doi:10.1119/1.4748813.
8. C. C. Marston, G. G. Balint-Kurti, *J. Chem. Phys.* **91**, 3571 (1989), doi:10.1063/1.456888.
9. D. T. Colbert, W. H. Miller, *J. Chem. Phys.* **96**, 1982 (1992), doi:10.1063/1.462100.
10. T. Barnes, S. Godfrey, E. S. Swanson, *Phys. Rev. D* **72**, 054026 (2005), doi:10.1103/PhysRevD.72.054026.
11. I. W. Herbst, *Commun. Math. Phys.* **53**, 285 (1977).

---

**PipeSchrod repository:** [github.com/Yasser03/PipeSchrod](https://github.com/Yasser03/PipeSchrod) · **PyPI:** `pip install pipeschrod` · **Author:** [Dr. Yasser Mustafa (A. M. Yasser)](https://www.linkedin.com/in/yasser-mustafa-ai/)
