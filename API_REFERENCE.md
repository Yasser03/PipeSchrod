# API Reference 📚

Welcome to the API Reference for `PipeSchrod`, the pipeline-based Python library for solving the radial Schrödinger and spinless Salpeter equations.

> [!TIP]
> **No installation required?** Explore the **PipeSchrod Lab** directly in your browser: [Launch Online](https://pipeschrod.streamlit.app/)

All quantities are in natural units (ħ = c = 1): masses and energies in GeV, distances in GeV⁻¹ (1 GeV⁻¹ = 0.1973 fm). Eigenvalues are total masses, E = m₁ + m₂ + ε.

## Core Module: Base Initialization

### `PipeSchrod`
Initializes the physical system and establishes the pipeline context.
```python
PipeSchrod(m1=1.4495, m2=1.4495, L=0, S=1, J=1)
```
- **`m1`, `m2`** *(float)*: Constituent masses m₁, m₂ [GeV]. The reduced mass is μ = m₁m₂/(m₁+m₂).
- **`L`** *(int)*: Orbital angular momentum (centrifugal term L(L+1)/(2μr²)).
- **`S`** *(int)*: Total spin, S ∈ {0, 1}.
- **`J`** *(int)*: Total angular momentum, |L−S| ≤ J ≤ L+S.

Invalid quantum numbers or masses raise `ValueError`.

### `PipeSchrod.from_preset`
```python
PipeSchrod.from_preset(name, L=0, S=1, J=1)
```
Starts a pipe with the masses and Cornell potential of a published parameter set (see [Presets](#presets)).

---

## Grid Configuration

### `Grid`
Defines the radial discretisation (as in Ali & Yasser, arXiv:1502.06569):

$$d = \frac{r_{\max} - r_0}{N}, \qquad r_i = r_0 + i\,d \quad (i = 1, \dots, N-1), \qquad u(r_0) = u(r_{\max}) = 0 .$$
```python
Grid(N=200, rmax=20.0, r0=0.0)
```
- **`N`** *(int)*: Number of grid intervals N; the Hamiltonian has N−1 interior points.
- **`rmax`** *(float)*: Outer wall rₘₐₓ [GeV⁻¹].
- **`r0`** *(float)*: Inner wall r₀ [GeV⁻¹]. Keep the default r₀ = 0 (the origin) unless you want a genuine hard core; the potential is never evaluated at r = 0.

---

## Potential Models

These verbs inject a specific V(r) into the pipeline.

### `Cornell`
Creates a Cornell potential, widely used in quarkonium models:

$$V(r) = -\frac{4\alpha}{3r} + b\,r + C$$

```python
Cornell(alpha=0.5317, b=0.1497, C=0.0, pot_type=1, sigma=1.1412, perturbative=True)
Cornell.from_preset("Yasser2020_V3")
```
- **`alpha`** *(float)*: Strong coupling constant α.
- **`b`** *(float)*: String tension b [GeV²].
- **`C`** *(float)*: Constant shift [GeV].
- **`pot_type`** *(int)*:
  - `1`: Coulomb + linear.
  - `2`: Type 1 + the Gaussian-smeared hyperfine term V<sub>SS</sub>, in the Hamiltonian.
  - `3`: Type 2 + the spin-orbit and tensor terms V₁, added as first-order mass shifts ΔE = ⟨u|V₁|u⟩.
- **`sigma`** *(float)*: Gaussian smearing σ of the hyperfine term [GeV].
- **`perturbative`** *(bool)*: Keep `True`. `False` puts the 1/r³ terms into the Hamiltonian, which is then unbounded below (the ³P₀ and ³P₁ states collapse); a `RuntimeWarning` is raised.

The spin-dependent terms of types 2 and 3 are

$$V_{SS}(r) = \frac{32\pi\alpha}{9m_1m_2}\left(\frac{\sigma}{\sqrt\pi}\right)^3 e^{-\sigma^2r^2}\,\langle\mathbf S_1\cdot\mathbf S_2\rangle ,$$

$$V_1(r) = \frac{1}{m_1m_2}\left[\left(\frac{2\alpha}{r^3} - \frac{b}{2r}\right)\langle\mathbf L\cdot\mathbf S\rangle + \frac{4\alpha}{r^3}\langle T\rangle\right] .$$

The spin operators are available as functions:

| Function | Value |
|---|---|
| `spin_spin_operator(S)` | ⟨𝐒₁·𝐒₂⟩ = ½ S(S+1) − ¾ |
| `spin_orbit_operator(L, S, J)` | ⟨𝐋·𝐒⟩ = ½[J(J+1) − L(L+1) − S(S+1)] |
| `tensor_operator(L, S, J)` | −L/(6(2L+3)) for J=L+1; ⅙ for J=L; −(L+1)/(6(2L−1)) for J=L−1; zero for S=0 or L=0 |

The spin-orbit and tensor forms are the equal-mass (quarkonium) ones.

### `Harmonic`
Applies a Harmonic Oscillator potential:

$$V(r) = \tfrac12\,\mu\,\omega^2 r^2$$

```python
Harmonic(omega=1.0, mass=None)
```
- **`omega`** *(float)*: Angular frequency ω [GeV].
- **`mass`** *(float, optional)*: Defaults to the reduced mass μ, giving E−(m₁+m₂) = ω(2n+L+3/2).

### `Coulomb`
Applies a Coulomb potential (hydrogen-like):

$$V(r) = -\frac{Z\alpha_{\rm em}}{r}$$

```python
Coulomb(Z=1.0, alpha_em=1/137.036)
```
- **`Z`**, **`alpha_em`** *(float)*: The coupling is Zαₑₘ. The Bohr radius a₀ = 1/(μZαₑₘ) must fit well inside `rmax`.

### `WoodsSaxon`
A standard phenomenological model for nucleons:

$$V(r) = -\frac{V_0}{1 + e^{(r - R)/a}}$$

```python
WoodsSaxon(V0=0.05, R=5.0, a=0.6)
```
- **`V0`** *(float)*: Well depth V₀ [GeV].
- **`R`** *(float)*: Nuclear radius R [GeV⁻¹].
- **`a`** *(float)*: Surface thickness a [GeV⁻¹].

### `Morse`
A model for diatomic molecular vibrations:

$$V(r) = D_e\left(1 - e^{-a(r-r_e)}\right)^2 - D_e$$

```python
Morse(De=0.3, re=2.0, a=0.5)
```
- **`De`** *(float)*: Well depth Dₑ (dissociation energy) [GeV].
- **`re`** *(float)*: Equilibrium distance rₑ [GeV⁻¹].
- **`a`** *(float)*: Width parameter a [GeV].

### Presets
Published, self-consistent Cornell parameter sets (`pipeschrod.PRESETS`), each with its reference:

| Name | System | m (GeV) | α | b (GeV²) | σ (GeV) | `pot_type` | Source |
|---|---|---|---|---|---|---|---|
| `AliYasser2015_V1` | cc̄ | 1.4495 | 0.5317 | 0.1497 | — | 1 | arXiv:1502.06569 |
| `AliYasser2015_V2` | cc̄ | 1.4399 | 0.4827 | 0.1488 | 1.2819 | 2 | arXiv:1502.06569; arXiv:2010.07436 |
| `Yasser2020_V3` | cc̄ | 1.4619 | 0.4942 | 0.1446 | 1.1412 | 3 | arXiv:2010.07436; East Eur. J. Phys. 3, 31 (2020) |
| `Yasser2014_bottomonium` | bb̄ | 4.8097 | 0.4036 | 0.1624 | 2.4948 | 3 | J. Mod. Phys. 5, 1938 (2014) |
| `Hapareer2023_VI` | bb̄ | 4.7836 | 0.3811 | 0.1625 | — | 1 | East Eur. J. Phys. 2, 348 (2023) |
| `Hapareer2023_VII` | bb̄ | 4.7916 | 0.3981 | 0.1671 | 2.8241 | 2 | East Eur. J. Phys. 2, 348 (2023) |
| `Hapareer2023_VIII` | bb̄ | 4.8087 | 0.4040 | 0.1620 | 2.2927 | 3 | East Eur. J. Phys. 2, 348 (2023) |

---

## Numerical Solvers

### `Solve`
Constructs and diagonalises the Hamiltonian on the grid.
```python
Solve(*methods, leak_tol=1e-3)
```
- **`*methods`** *(str)*: One or more of:
  - `"Matrix"`: 3-point finite difference, 𝒪(h²). The default, and the most accurate for Coulomb/Cornell potentials.
  - `"Numerov"`: Matrix Numerov, H = (m₁+m₂) − (1/2μ)B⁻¹A + V<sub>eff</sub> with A = tridiag(1,−2,1)/h² and B = tridiag(1,10,1)/12. 𝒪(h⁴) for potentials regular at r = 0; 𝒪(h³) for L ≥ 1.
  - `"FD5"`: 5-point finite difference with ghost-point boundary correction, 𝒪(h⁴) for regular potentials.
  - `"FGH"`: Fourier grid Hamiltonian in the sine basis (Colbert & Miller 1992). Spectral for smooth potentials.
  - `"Salpeter"`: Spinless Salpeter, √(m₁²+p²) + √(m₂²+p²) + V(r) with p² = −d²/dr² + L(L+1)/r². Requires α ≤ 3/π for Cornell.
  - `"all"`: Every method above.
- **`leak_tol`** *(float)*: A state counts as bound only if less than this fraction of its probability lies in the outer 10 % of the grid.

For potentials with a 1/r term every grid method converges as 𝒪(h²). The solver classes (`MatrixSolver`, `NumerovSolver`, `FD5Solver`, `FGHSolver`, `SalpeterSolver`) can be used directly: `MatrixSolver(N, rmax, r0, m1, m2, L, S, J).solve(V_fn)`.

---

## Results

`pipe.result` (the last solved method) and `pipe["Matrix"]` return a `SchrodResult`:

- **`bound_energies`**, **`binding_energies_mev`** (ε = E − m₁ − m₂, in MeV), **`bound_psi`**, **`n_bound`**
- **`bound_shifts`**: First-order spin-orbit + tensor shifts ΔE (type 3), or `None`.
- **`continuum_threshold`**: m₁ + m₂ + V(∞), or ∞ for confining potentials.
- **`mean_radius(n)`** ⟨r⟩, **`rms_radius(n)`** rᵣₘₛ = √⟨r²⟩ [GeV⁻¹], **`node_count(n)`**
- **`beta(n)`**: Momentum-width coefficient β = √(2(n−1)+L+3/2) / rᵣₘₛ [GeV].
- **`psi_at_origin(n)`**: |R(0)|² = 2μ⟨dV/dr⟩ [GeV³] (S-waves); note |ψ(0)|² = |R(0)|²/4π. Returns NaN for Salpeter results.
- **`summary_dict()`**: Everything above as a dictionary.

---

## Output and Diagnostics

### `Compare`
Prints a side-by-side comparison of eigenvalues from multiple solvers.
```python
Compare(n_states=6)
```

### `Summary`
Prints a summary panel and eigenvalue table for one result (default: last solved).
```python
Summary(n_states=8, method=None)
```

---

## Visualizations

### `Plot`
Triggers integrated `matplotlib` visualizations directly inline with your code.
```python
Plot(*targets, n_states=4, save=None, show=True, method=None)
```
- **`*targets`** *(str)*: Which plot components to generate:
  - `"dashboard"`: A 4-panel breakdown.
  - `"wavefunctions"`: Normalised radial wavefunctions u(r).
  - `"densities"`: Probability densities |u(r)|².
  - `"potential"`: V<sub>eff</sub>(r) with the levels E − (m₁+m₂) on the same energy scale.
  - `"spectrum"`: Mass spectrum bar chart.
  - `"compare_wf"`: 1S wavefunction from every solved method.
  - `"compare_E"`: Grouped bar chart of the spectra.
  - `"convergence"`: Ground-state energy vs N.
  - `"sensitivity"`: Potential and E₁ vs α or b.
  - `"all"`: Every plot above.
- **`save`** *(str, optional)*: Output folder for the PNGs.

---

## Data Operations

### `Export`
Writes results to CSV or JSON.
```python
Export(fmt="csv", path=None, method=None)
```
- **`fmt`** *(str)*: Output format. Available options:
  - `"csv"`: Eigenvalue table of one result.
  - `"json"`: `summary_dict()` of one result.
  - `"csv_compare"`: Multi-method comparison table.
- **`path`** *(str)*: Target filename.

---

**Created by**: [Dr. Yasser Mustafa (A. M. Yasser)](https://www.linkedin.com/in/yasser-mustafa-ai/)
