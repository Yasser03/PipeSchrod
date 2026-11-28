# API Reference 📚

Welcome to the API Reference for `PipeSchrod`, the pipeline-based Python library for solving the radial Schrödinger and spinless Salpeter equations.

> [!TIP]
> **No installation required?** Explore the **PipeSchrod Lab** directly in your browser: [Launch Online](https://pipeschrod.streamlit.app/)

All quantities are in natural units ($`\hbar = c = 1`$): masses and energies in GeV, distances in $`\text{GeV}^{-1}`$ ($`1\ \text{GeV}^{-1} = 0.1973\ \text{fm}`$). Eigenvalues are total masses, $`E = m_1 + m_2 + \varepsilon`$.

## Core Module: Base Initialization

### `PipeSchrod`
Initializes the physical system and establishes the pipeline context.
```python
PipeSchrod(m1=1.4495, m2=1.4495, L=0, S=1, J=1)
```
- **`m1`, `m2`** *(float)*: Constituent masses $`m_1, m_2`$ [GeV]. The reduced mass is $`\mu = m_1m_2/(m_1+m_2)`$.
- **`L`** *(int)*: Orbital angular momentum (centrifugal term $`L(L+1)/2\mu r^2`$).
- **`S`** *(int)*: Total spin, $`S \in \{0, 1\}`$.
- **`J`** *(int)*: Total angular momentum, $`\lvert L-S\rvert \le J \le L+S`$.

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

```math
d = \frac{r_{\max} - r_0}{N}, \qquad r_i = r_0 + i\,d \quad (i = 1, \dots, N-1), \qquad u(r_0) = u(r_{\max}) = 0 .
```
```python
Grid(N=200, rmax=20.0, r0=0.0)
```
- **`N`** *(int)*: Number of grid intervals $`N`$; the Hamiltonian has $`N-1`$ interior points.
- **`rmax`** *(float)*: Outer wall $`r_{\max}`$ [$`\text{GeV}^{-1}`$].
- **`r0`** *(float)*: Inner wall $`r_0`$ [$`\text{GeV}^{-1}`$]. Keep the default $`r_0 = 0`$ (the origin) unless you want a genuine hard core; the potential is never evaluated at $`r = 0`$.

---

## Potential Models

These verbs inject a specific $`V(r)`$ into the pipeline.

### `Cornell`
Creates a Cornell potential, widely used in quarkonium models:

```math
V(r) = -\frac{4\alpha}{3r} + b\,r + C
```

```python
Cornell(alpha=0.5317, b=0.1497, C=0.0, pot_type=1, sigma=1.1412, perturbative=True)
Cornell.from_preset("Yasser2020_V3")
```
- **`alpha`** *(float)*: Strong coupling constant $`\alpha`$.
- **`b`** *(float)*: String tension $`b`$ [$`\text{GeV}^2`$].
- **`C`** *(float)*: Constant shift [GeV].
- **`pot_type`** *(int)*:
  - `1`: Coulomb + linear.
  - `2`: Type 1 + the Gaussian-smeared hyperfine term, in the Hamiltonian:
    ```math
    V_{SS}(r) = \frac{32\pi\alpha}{9m_1m_2}\left(\frac{\sigma}{\sqrt\pi}\right)^3 e^{-\sigma^2r^2}\,\langle\mathbf S_1\cdot\mathbf S_2\rangle .
    ```
  - `3`: Type 2 + the spin-orbit and tensor terms, added as first-order mass shifts $`\Delta E = \langle u\vert V_1\vert u\rangle`$:
    ```math
    V_1(r) = \frac{1}{m_1m_2}\left[\left(\frac{2\alpha}{r^3} - \frac{b}{2r}\right)\langle\mathbf L\cdot\mathbf S\rangle + \frac{4\alpha}{r^3}\langle T\rangle\right] .
    ```
- **`sigma`** *(float)*: Gaussian smearing $`\sigma`$ of the hyperfine term [GeV].
- **`perturbative`** *(bool)*: Keep `True`. `False` puts the $`1/r^3`$ terms into the Hamiltonian, which is then unbounded below (the $`{}^3P_0`$ and $`{}^3P_1`$ states collapse); a `RuntimeWarning` is raised.

The spin operators are available as functions:

| Function | Value |
|---|---|
| `spin_spin_operator(S)` | $`\langle\mathbf S_1\cdot\mathbf S_2\rangle = \tfrac12 S(S+1) - \tfrac34`$ |
| `spin_orbit_operator(L, S, J)` | $`\langle\mathbf L\cdot\mathbf S\rangle = \tfrac12\left[J(J+1) - L(L+1) - S(S+1)\right]`$ |
| `tensor_operator(L, S, J)` | $`-\frac{L}{6(2L+3)}`$ for $`J=L+1`$; $`\frac16`$ for $`J=L`$; $`-\frac{L+1}{6(2L-1)}`$ for $`J=L-1`$; zero for $`S=0`$ or $`L=0`$ |

The spin-orbit and tensor forms are the equal-mass (quarkonium) ones.

### `Harmonic`
Applies a Harmonic Oscillator potential:

```math
V(r) = \tfrac12\,\mu\,\omega^2 r^2
```

```python
Harmonic(omega=1.0, mass=None)
```
- **`omega`** *(float)*: Angular frequency $`\omega`$ [GeV].
- **`mass`** *(float, optional)*: Defaults to the reduced mass $`\mu`$, giving $`E-(m_1+m_2) = \omega\left(2n+L+\tfrac32\right)`$.

### `Coulomb`
Applies a Coulomb potential (hydrogen-like):

```math
V(r) = -\frac{Z\alpha_{\rm em}}{r}
```

```python
Coulomb(Z=1.0, alpha_em=1/137.036)
```
- **`Z`**, **`alpha_em`** *(float)*: The coupling is $`Z\alpha_{\rm em}`$. The Bohr radius $`a_0 = 1/(\mu Z\alpha_{\rm em})`$ must fit well inside `rmax`.

### `WoodsSaxon`
A standard phenomenological model for nucleons:

```math
V(r) = -\frac{V_0}{1 + e^{(r - R)/a}}
```

```python
WoodsSaxon(V0=0.05, R=5.0, a=0.6)
```
- **`V0`** *(float)*: Well depth $`V_0`$ [GeV].
- **`R`** *(float)*: Nuclear radius $`R`$ [$`\text{GeV}^{-1}`$].
- **`a`** *(float)*: Surface thickness $`a`$ [$`\text{GeV}^{-1}`$].

### `Morse`
A model for diatomic molecular vibrations:

```math
V(r) = D_e\left(1 - e^{-a(r-r_e)}\right)^2 - D_e
```

```python
Morse(De=0.3, re=2.0, a=0.5)
```
- **`De`** *(float)*: Well depth $`D_e`$ (dissociation energy) [GeV].
- **`re`** *(float)*: Equilibrium distance $`r_e`$ [$`\text{GeV}^{-1}`$].
- **`a`** *(float)*: Width parameter $`a`$ [GeV].

### Presets
Published, self-consistent Cornell parameter sets (`pipeschrod.PRESETS`), each with its reference:

| Name | System | $`m`$ (GeV) | $`\alpha`$ | $`b`$ ($`\text{GeV}^2`$) | $`\sigma`$ (GeV) | `pot_type` | Source |
|---|---|---|---|---|---|---|---|
| `AliYasser2015_V1` | $`c\bar c`$ | 1.4495 | 0.5317 | 0.1497 | — | 1 | arXiv:1502.06569 |
| `AliYasser2015_V2` | $`c\bar c`$ | 1.4399 | 0.4827 | 0.1488 | 1.2819 | 2 | arXiv:1502.06569; arXiv:2010.07436 |
| `Yasser2020_V3` | $`c\bar c`$ | 1.4619 | 0.4942 | 0.1446 | 1.1412 | 3 | arXiv:2010.07436; East Eur. J. Phys. 3, 31 (2020) |
| `Yasser2014_bottomonium` | $`b\bar b`$ | 4.8097 | 0.4036 | 0.1624 | 2.4948 | 3 | J. Mod. Phys. 5, 1938 (2014) |
| `Hapareer2023_VI` | $`b\bar b`$ | 4.7836 | 0.3811 | 0.1625 | — | 1 | East Eur. J. Phys. 2, 348 (2023) |
| `Hapareer2023_VII` | $`b\bar b`$ | 4.7916 | 0.3981 | 0.1671 | 2.8241 | 2 | East Eur. J. Phys. 2, 348 (2023) |
| `Hapareer2023_VIII` | $`b\bar b`$ | 4.8087 | 0.4040 | 0.1620 | 2.2927 | 3 | East Eur. J. Phys. 2, 348 (2023) |

---

## Numerical Solvers

### `Solve`
Constructs and diagonalises the Hamiltonian on the grid.
```python
Solve(*methods, leak_tol=1e-3)
```
- **`*methods`** *(str)*: One or more of:
  - `"Matrix"`: 3-point finite difference, $`\mathcal{O}(h^2)`$. The default, and the most accurate for Coulomb/Cornell potentials.
  - `"Numerov"`: Matrix Numerov, $`H = (m_1+m_2) - \frac{1}{2\mu}B^{-1}A + V_{\rm eff}`$ with $`A = \mathrm{tridiag}(1,-2,1)/h^2`$ and $`B = \mathrm{tridiag}(1,10,1)/12`$. $`\mathcal{O}(h^4)`$ for potentials regular at $`r = 0`$; $`\mathcal{O}(h^3)`$ for $`L \ge 1`$.
  - `"FD5"`: 5-point finite difference with ghost-point boundary correction, $`\mathcal{O}(h^4)`$ for regular potentials.
  - `"FGH"`: Fourier grid Hamiltonian in the sine basis (Colbert & Miller 1992). Spectral for smooth potentials.
  - `"Salpeter"`: Spinless Salpeter, $`\sqrt{m_1^2+p^2} + \sqrt{m_2^2+p^2} + V(r)`$ with $`p^2 = -\frac{d^2}{dr^2} + \frac{L(L+1)}{r^2}`$. Requires $`\alpha \le 3/\pi`$ for Cornell.
  - `"all"`: Every method above.
- **`leak_tol`** *(float)*: A state counts as bound only if less than this fraction of its probability lies in the outer 10 % of the grid.

For potentials with a $`1/r`$ term every grid method converges as $`\mathcal{O}(h^2)`$. The solver classes (`MatrixSolver`, `NumerovSolver`, `FD5Solver`, `FGHSolver`, `SalpeterSolver`) can be used directly: `MatrixSolver(N, rmax, r0, m1, m2, L, S, J).solve(V_fn)`.

---

## Results

`pipe.result` (the last solved method) and `pipe["Matrix"]` return a `SchrodResult`:

- **`bound_energies`**, **`binding_energies_mev`** ($`\varepsilon = E - m_1 - m_2`$, in MeV), **`bound_psi`**, **`n_bound`**
- **`bound_shifts`**: First-order spin-orbit + tensor shifts $`\Delta E`$ (type 3), or `None`.
- **`continuum_threshold`**: $`m_1 + m_2 + V(\infty)`$, or $`\infty`$ for confining potentials.
- **`mean_radius(n)`** $`\langle r\rangle`$, **`rms_radius(n)`** $`r_{\rm rms} = \sqrt{\langle r^2\rangle}`$ [$`\text{GeV}^{-1}`$], **`node_count(n)`**
- **`beta(n)`**: Momentum-width coefficient $`\beta = \sqrt{2(n-1)+L+\tfrac32}\,/\,r_{\rm rms}`$ [GeV].
- **`psi_at_origin(n)`**: $`\lvert R(0)\rvert^2 = 2\mu\langle dV/dr\rangle`$ [$`\text{GeV}^3`$] (S-waves); note $`\lvert\psi(0)\rvert^2 = \lvert R(0)\rvert^2/4\pi`$. Returns NaN for Salpeter results.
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
  - `"wavefunctions"`: Normalised radial wavefunctions $`u(r)`$.
  - `"densities"`: Probability densities $`\lvert u(r)\rvert^2`$.
  - `"potential"`: $`V_{\rm eff}(r)`$ with the levels $`E - (m_1+m_2)`$ on the same energy scale.
  - `"spectrum"`: Mass spectrum bar chart.
  - `"compare_wf"`: 1S wavefunction from every solved method.
  - `"compare_E"`: Grouped bar chart of the spectra.
  - `"convergence"`: Ground-state energy vs $`N`$.
  - `"sensitivity"`: Potential and $`E_1`$ vs $`\alpha`$ or $`b`$.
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
