# PipeSchrod ⚛️

**Pipe Your Quantum Mechanics Naturally**

[![PyPI version](https://img.shields.io/badge/pypi-v1.2.0-blue?logo=pypi&logoColor=white)](https://pypi.org/project/pipeschrod/)
[![Python version](https://img.shields.io/badge/python-3.8+-blue?logo=python&logoColor=white)](https://pypi.org/project/pipeschrod/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow?logo=opensourceinitiative&logoColor=white)](https://opensource.org/licenses/MIT)
[![Status](https://img.shields.io/badge/status-active-green?logo=github&logoColor=white)](https://github.com/Yasser03/pipeschrod)

An intuitive, readable, and modern Python library for defining, solving, and visualizing two-body bound states with the **radial Schrödinger** and **spinless Salpeter** equations. Designed for nuclear physicists, particle physicists, and quantum mechanics students, PipeSchrod implements a clear pipeline syntax (`>>`) inspired by standard data workflows but applied to rigorous physical systems.

```python
from pipeschrod import PipeSchrod
from pipeschrod.steps import Cornell, Grid, Solve, Plot, Export

# Your quantum pipeline reads like a recipe
result = (PipeSchrod(m1=1.4495, m2=1.4495)
    >> Cornell(alpha=0.5317, b=0.1497)
    >> Grid(N=200, rmax=20.0)
    >> Solve("Matrix")
    >> Plot("dashboard")
    >> Export("csv", path="charmonium.csv")
)
```

> **💡 How to read `>>`:** Read the `>>` operator as **"pipe to"** or **"then"**. For example, the code above reads as: *"Initialize the PipeSchrod system, **then** apply a Cornell Potential, **then** attach a Grid, **then** Solve it with the matrix method..."*

---

## 🌟 Why PipeSchrod?

### **Readability First**
```python
# ❌ Traditional Logic: Nested definitions across dozens of lines
import numpy as np
# ... build matrices ...
# ... implement custom potential ...
# ... build boundary conditions ...
# ... retrieve eigensystems ...

# ✅ PipeSchrod: Clear, reproducible, and intuitive execution
PipeSchrod.from_preset("Hapareer2023_VIII") >> Grid(N=200, rmax=20) >> Solve("Matrix", "Salpeter")
```

### **Key Features**
- 🔗 **Pipe Operator `>>`** - Streamline quantum definitions and model solvers intuitively.
- 🌌 **Broad Potential Support** - Ready-to-go `Cornell`, `Harmonic`, `Coulomb`, `WoodsSaxon`, and `Morse` potentials.
- 🧮 **Five Matrix Solvers** - The matrix method (𝒪(h²)), matrix Numerov and a five-point stencil (𝒪(h⁴) for regular potentials), a Fourier grid Hamiltonian (spectral for smooth potentials) and the relativistic spinless Salpeter equation.
- 📚 **Published Parameter Sets** - `PipeSchrod.from_preset(...)` reproduces the charmonium and bottomonium tables of the papers the package is built on.
- 📊 **Rich Visualization** - Native, automated matplotlib plotting targets inside the pipeline (spectra, wavefunctions, and densities).
- 💾 **Data Interoperability** - Export results to `.json` or `.csv`.
- ✅ **Tested Physics** - `pytest` checks exact spectra, convergence orders and the published tables.

---

## 🚀 Quick Start

### Installation
```bash
# Recommended: Install directly from PyPI
pip install pipeschrod

# Or using uv for lightning fast setup
uv pip install pipeschrod
```

### Native CLI
Once installed, you can launch the **PipeSchrod Lab** dashboard from anywhere using the built-in command:
```bash
pipeschrod-lab
```

### Hello Quantum World!
A three-dimensional harmonic oscillator with reduced mass μ = 1 (so m₁ = m₂ = 2) and ω = 1. Its radial levels are known exactly, E−(m₁+m₂) = ω(2n+L+3/2):

```python
from pipeschrod import PipeSchrod
from pipeschrod.steps import Harmonic, Grid, Solve, Plot

oscillator = (
    PipeSchrod(m1=2.0, m2=2.0)
    >> Harmonic(omega=1.0)        # the oscillator mass defaults to the reduced mass
    >> Grid(N=200, rmax=10.0)
    >> Solve("FGH", "Matrix")     # run two solvers
    >> Plot("wavefunctions")      # graph the resulting states
)

res = oscillator["FGH"]
print(res.bound_energies[:3] - res.threshold)
# [1.5 3.5 5.5]
```

---

## 📚 Core Concepts

### The Physics
Writing the wavefunction as ψ(𝐫) = (u(r)/r) Y<sub>LM</sub>(𝐫̂) reduces a two-body problem with reduced mass μ = m₁m₂/(m₁+m₂) to the radial equation

$$
-\frac{1}{2\mu}\frac{d^2u}{dr^2} + \left[\frac{L(L+1)}{2\mu r^2} + V(r)\right]u(r) = \varepsilon\,u(r),
\qquad u(0) = u(\infty) = 0 .
$$

PipeSchrod reports total masses, E = m₁ + m₂ + ε, in natural units (ħ = c = 1; energies in GeV, distances in GeV⁻¹, with 1 GeV⁻¹ = 0.1973 fm). The `Salpeter` solver replaces the kinetic energy by its relativistic form:

$$
H = \sqrt{m_1^2 + p^2} + \sqrt{m_2^2 + p^2} + V(r),
\qquad p^2 = -\frac{d^2}{dr^2} + \frac{L(L+1)}{r^2} .
$$

### The Pipe Operator `>>`
The Pipe allows you to define configurations on the fly without modifying base templates, generating unique executions quickly and repeatedly:

```python
# Define baseline environment
environment = PipeSchrod(m1=1.4495, m2=1.4495) >> Grid(N=200, rmax=20.0)

# Branch multiple specific scenarios without rewriting initial components
result_harmonic = environment >> Harmonic(omega=0.5) >> Solve("FGH")
result_cornell  = environment >> Cornell(alpha=0.5317, b=0.1497) >> Solve("Matrix")
```

### The Radial Grid
`Grid(N, rmax, r0=0)` follows the construction of Ali & Yasser ([arXiv:1502.06569](https://arxiv.org/abs/1502.06569)):

$$d = \frac{r_{\max} - r_0}{N}, \qquad r_i = r_0 + i\,d \quad (i = 1, \dots, N-1), \qquad u(r_0) = u(r_{\max}) = 0 .$$

The Hamiltonian is an (N−1)×(N−1) matrix. Keep r₀ = 0 (the origin) unless you want a genuine hard core; the potential is never evaluated at r = 0.

### Bound States
A state counts as bound when two conditions hold. First, it lies below the continuum, E < m₁ + m₂ + V(∞); every state qualifies for a confining potential. Second, it is converged in the box: less than `leak_tol` = 10⁻³ of its probability lies in the outer 10 % of the grid. If no state qualifies, `Solve` warns you to increase `rmax`.

### Core Verbs

| Verb | Purpose | Example |
|------|---------|---------|
| `PipeSchrod()` | Origin Initialization | `PipeSchrod(m1=1.44, m2=1.44)` |
| `PipeSchrod.from_preset()` | Published Parameter Set | `PipeSchrod.from_preset("Yasser2020_V3", L=1, S=1, J=2)` |
| `Cornell()` | Set Potential | `>> Cornell(alpha=0.5, b=0.1)` |
| `Grid()` | Configure Grid | `>> Grid(N=200, rmax=20.0)` |
| `Solve()` | Apply Solvers | `>> Solve("Matrix", "Salpeter")` |
| `Summary()` | Print Output | `>> Summary(n_states=5)` |
| `Plot()` | Visual Dashboard | `>> Plot("dashboard", "spectrum")` |
| `Compare()` | Solver Differences | `>> Compare()` |
| `Export()` | Save results | `>> Export("json", path="data.json")` |

> *For a full overview of verb arguments and potential functions, see the [API Reference](API_REFERENCE.md)*

---

## 🪐 Potential Models

PipeSchrod comes with several built-in physical potentials, each implemented as an independent pipe step. Here is how to configure and use them:

### `Cornell`
Creates a Cornell potential, widely used in quarkonium models:

$$V(r) = -\frac{4\alpha}{3r} + b\,r + C$$

```python
# chi_c2(1P): the quantum numbers L, S, J are set on the PipeSchrod object
(PipeSchrod(m1=1.44, m2=1.44, L=1, S=1, J=2)
 >> Cornell(alpha=0.5317, b=0.1497, pot_type=3)
 >> Solve("Matrix"))
```
- **`alpha`** *(float)*: Strong coupling constant α.
- **`b`** *(float)*: String tension b [GeV²].
- **`C`** *(float)*: Constant shift [GeV].
- **`pot_type`** *(int)*: Defines variants of the potential interactions:
  - `1`: Coulomb + linear (default).
  - `2`: Type 1 + the Gaussian-smeared hyperfine term V<sub>SS</sub>, kept in the Hamiltonian.
  - `3`: Type 2 + the spin-orbit and tensor terms V₁, added as **first-order mass shifts** ΔE = ⟨u|V₁|u⟩.
- **`sigma`** *(float)*: Gaussian smearing σ of the hyperfine term [GeV] (default 1.1412).
- Quantum numbers are validated: S ∈ {0, 1} and |L−S| ≤ J ≤ L+S.

The spin-dependent terms of types 2 and 3 are

$$V_{SS}(r) = \frac{32\pi\alpha}{9m_1m_2}\left(\frac{\sigma}{\sqrt\pi}\right)^3 e^{-\sigma^2r^2}\,\langle\mathbf S_1\cdot\mathbf S_2\rangle, \qquad \langle\mathbf S_1\cdot\mathbf S_2\rangle = \tfrac12 S(S+1) - \tfrac34 ,$$

$$V_1(r) = \frac{1}{m_1m_2}\left[\left(\frac{2\alpha}{r^3} - \frac{b}{2r}\right)\langle\mathbf L\cdot\mathbf S\rangle + \frac{4\alpha}{r^3}\langle T\rangle\right],$$

with ⟨𝐋·𝐒⟩ = ½[J(J+1) − L(L+1) − S(S+1)]. The tensor operator is non-zero only for spin triplets with L > 0: ⟨T⟩ = −L/(6(2L+3)) for J = L+1, ⅙ for J = L, and −(L+1)/(6(2L−1)) for J = L−1. Putting the attractive 1/r³ terms into the Hamiltonian would make it unbounded below.

#### Published parameter sets
```python
from pipeschrod import PipeSchrod, PRESETS
from pipeschrod.steps import Grid, Solve

chi_c0 = (PipeSchrod.from_preset("Yasser2020_V3", L=1, S=1, J=0)
          >> Grid(N=200, rmax=20.0) >> Solve("Matrix"))
print(chi_c0.result.bound_energies[0])   # 3.4409 GeV
print(list(PRESETS))
```

| Preset | System | m (GeV) | α | b (GeV²) | σ (GeV) | `pot_type` |
|---|---|---|---|---|---|---|
| `AliYasser2015_V1` | cc̄ | 1.4495 | 0.5317 | 0.1497 | — | 1 |
| `AliYasser2015_V2` | cc̄ | 1.4399 | 0.4827 | 0.1488 | 1.2819 | 2 |
| `Yasser2020_V3` | cc̄ | 1.4619 | 0.4942 | 0.1446 | 1.1412 | 3 |
| `Yasser2014_bottomonium` | bb̄ | 4.8097 | 0.4036 | 0.1624 | 2.4948 | 3 |
| `Hapareer2023_VI` | bb̄ | 4.7836 | 0.3811 | 0.1625 | — | 1 |
| `Hapareer2023_VII` | bb̄ | 4.7916 | 0.3981 | 0.1671 | 2.8241 | 2 |
| `Hapareer2023_VIII` | bb̄ | 4.8087 | 0.4040 | 0.1620 | 2.2927 | 3 |

Each preset carries its reference (`PRESETS[name]["reference"]`) and reproduces the published table it comes from (see [How to Cite](#-how-to-cite)).

### `Harmonic`
Applies a three-dimensional harmonic oscillator potential:

$$V(r) = \tfrac12\,\mu\,\omega^2 r^2$$

```python
PipeSchrod(m1=2.0, m2=2.0) >> Harmonic(omega=1.0)
```
- **`omega`** *(float)*: Angular frequency ω [GeV].
- **`mass`** *(float, optional)*: Defaults to the reduced mass μ, so that E−(m₁+m₂) = ω(2n+L+3/2).

### `Coulomb`
Applies a Coulomb (hydrogen-like) potential:

$$V(r) = -\frac{Z\alpha_{\rm em}}{r}$$

```python
# Coupling Z*alpha_em = 0.5 with mu = 1 GeV: Bohr radius 2 GeV^-1
PipeSchrod(m1=2.0, m2=2.0) >> Coulomb(Z=0.5, alpha_em=1.0) >> Grid(N=800, rmax=40.0)
```
- **`Z`**, **`alpha_em`** *(float)*: The coupling is Zαₑₘ. The Bohr radius a₀ = 1/(μZαₑₘ) must fit well inside `rmax`; the levels are εₙ = −μ(Zαₑₘ)²/(2n²).

### `WoodsSaxon`
A standard phenomenological model for nucleons:

$$V(r) = -\frac{V_0}{1 + e^{(r - R)/a}}$$

```python
# A nucleon (0.939 GeV) on a heavy core: V0 = 50 MeV, R = 3 fm, a = 0.65 fm, in GeV and GeV^-1
PipeSchrod(m1=0.939, m2=10.0) >> WoodsSaxon(V0=0.05, R=15.2, a=3.3) >> Grid(N=400, rmax=60.0)
```
- **`V0`** *(float)*: Well depth V₀ [GeV].
- **`R`** *(float)*: Nuclear radius R [GeV⁻¹].
- **`a`** *(float)*: Surface thickness a [GeV⁻¹].

### `Morse`
A model for diatomic molecular vibrations:

$$V(r) = D_e\left(1 - e^{-a(r-r_e)}\right)^2 - D_e$$

```python
PipeSchrod(m1=1.0, m2=1.0) >> Morse(De=1.0, re=1.0, a=1.0)
```
- **`De`** *(float)*: Well depth Dₑ (dissociation energy) [GeV].
- **`re`** *(float)*: Equilibrium distance rₑ [GeV⁻¹].
- **`a`** *(float)*: Width parameter a [GeV].

---

## 🔥 Advanced Features

### Multi-Solver Comparison
```python
# Solve the same system with all five numerical methods
system = (PipeSchrod(m1=1.4495, m2=1.4495)
    >> Cornell(alpha=0.5317, b=0.1497)
    >> Grid(N=200, rmax=20.0)
    >> Solve("all")
    >> Compare()   # side-by-side table of the spectra
)
```

### Automated Dashboards
```python
# Launch complex matplotlib graphs seamlessly inline
(system
    >> Plot("wavefunctions") # individual plot
    >> Plot("spectrum")      # individual plot
    >> Plot("dashboard")     # 4-panel comprehensive view
)
```

### Observables
```python
r = system["Matrix"]
r.bound_energies        # masses E [GeV]
r.rms_radius(0)         # r_rms [GeV^-1]
r.beta(0)               # momentum width [GeV]
r.psi_at_origin(0)      # |R(0)|^2 [GeV^3]
```
The momentum width is β = √(2(n−1)+L+3/2) / rᵣₘₛ. The wavefunction at the origin uses |R(0)|² = 2μ⟨dV/dr⟩ (S-waves), and |ψ(0)|² = |R(0)|²/4π.

### Result Persistence
```python
# Write the spectra of every solved method to CSV
system >> Export("csv_compare", path="all_solvers.csv")
```

---

## 🎯 Real-World Examples

### Charmonium Mass Spectrum
```python
from pipeschrod import PipeSchrod
from pipeschrod.steps import Cornell, Grid, Solve, Plot

charmonium = (
    PipeSchrod(m1=1.4495, m2=1.4495)
    >> Cornell(alpha=0.5317, b=0.1497, pot_type=1)
    >> Grid(N=200, rmax=20.0)
    >> Solve("Matrix", "Salpeter")
    >> Plot("spectrum", "compare_wf", save="./figures")
)
```

### Charmonium P-wave Multiplet
```python
for S, J, name in [(1, 0, "chi_c0"), (1, 1, "chi_c1"), (0, 1, "h_c"), (1, 2, "chi_c2")]:
    pipe = PipeSchrod.from_preset("Yasser2020_V3", L=1, S=S, J=J) >> Grid(N=200) >> Solve("Matrix")
    print(name, round(pipe.result.bound_energies[0], 4))
# chi_c0 3.4409, chi_c1 3.5099, h_c 3.5175, chi_c2 3.5508
```

### Bottomonium Parameter Sweep
```python
base = PipeSchrod(m1=4.8087, m2=4.8087) >> Grid(N=200, rmax=20.0)

# Quickly iterate the strong coupling
results = {a: base >> Cornell(alpha=a, b=0.1620) >> Solve("Matrix") for a in (0.38, 0.40, 0.42)}
```

---

## 📊 Solvers and Accuracy

PipeSchrod adds minimal overhead to the underlying linear algebra while dramatically improving code readability. The eigenvalue error depends on the grid step h as follows:

| Method | Construction | Smooth potential (e.g. harmonic, L=0) | Coulomb / Cornell |
|---|---|---|---|
| `Matrix` | 3-point finite difference | 𝒪(h²) | 𝒪(h²), smallest error (0.15 MeV for the charmonium 1S at N=200) |
| `Numerov` | −(1/2μ)B⁻¹A (matrix Numerov) | 𝒪(h⁴); 𝒪(h³) for L≥1 | 𝒪(h²) |
| `FD5` | 5-point stencil with ghost points | 𝒪(h⁴) | 𝒪(h²) |
| `FGH` | sine-basis Fourier grid Hamiltonian | spectral | 𝒪(h²) |
| `Salpeter` | √(m²+p²) in the FGH basis | relativistic kinematics | algebraic |

For a 1/r potential the regular solution u = r − μκr² + … (with κ = 4α/3) has a kink in u″ when continued through r = 0. That caps every uniform-grid method at 𝒪(h²). Combining two matrix-method runs, (4E<sub>2N</sub> − E<sub>N</sub>)/3 (Richardson extrapolation), recovers 𝒪(h⁴). See [docs/THEORY_REVIEW.md](docs/THEORY_REVIEW.md) and the [article](pipeschrod_medium_article.md) for the full analysis.

**Why the syntax overhead is worth it:**
- 🧠 Reduced cognitive load when comparing results
- 🐛 Fewer bugs from isolated variable scoping
- ⚡ Faster solver switching & prototyping
- 📚 Better script reusability

---

## 🎓 Learning Resources
- **[Tutorial Notebook](tutorial.ipynb)** - A complete, hands-on walkthrough exposing every verb.
- **[API Reference](API_REFERENCE.md)** - Detailed documentation for all verbs, potentials, solvers and results.
- **[Article: Solving the Schrödinger Equation with Matrix Methods](pipeschrod_medium_article.md)** ([HTML version](pipeschrod_medium_article.html)) - The theory of the five methods, their accuracy, and the charmonium and bottomonium results.
- **[Theory & Maths Review](docs/THEORY_REVIEW.md)** and **[Cross-check with the published papers](docs/PAPERS_CROSSCHECK.md)** - Validation of every method against exact spectra and the published tables.
- **[Changelog](CHANGELOG.md)** - What changed in the physics and the API.
- **[Examples](examples/)** - More advanced usage templates.

## ⚛️ Interactive Lab

The **PipeSchrod Interactive Lab** allows you to investigate quantum systems visually and see real-time spectroscopic results.

### 🌐 Cloud Access (No Setup Required)
For researchers and students who prefer not to install Python locally, the lab is hosted on the Streamlit Cloud:
👉 **[Launch PipeSchrod Lab Online](https://pipeschrod.streamlit.app/)**

### 💻 Local Execution
If you have the package installed, you can launch the lab from any terminal:
```bash
pipeschrod-lab
```
For more details, see the [Interactive Lab Instructions](pipeschrod/dashboard/How_to_Use_Streamlit_App_for_PipeSchrod.md).

---

## 🤝 Contributing
Contributions are extremely welcome! Please feel free to submit a Pull Request.

1. Fork the repository
2. Create your feature branch (`git checkout -b feature/advanced-potential`)
3. Install the development version and run the tests (`pip install -e ".[test]"`, then `pytest`)
4. Commit your changes (`git commit -m 'Add amazing feature'`)
5. Push to the branch (`git push origin feature/advanced-potential`)
6. Open a Pull Request

The physics validation script `python validation/validate_physics.py` reproduces every number in the review documents.

---

## 📜 License
MIT License - see the [LICENSE](LICENSE) file for details.

---

## 📖 Related Projects

PipeSchrod is part of the **Pipe** ecosystem emphasizing readable, pipeline-centric processing:
- [PipeFrame](https://github.com/Yasser03/pipeframe) - DataFrame manipulation using python pipes.
- [PipePlotly](https://github.com/Yasser03/pipeplotly) - Grammar-of-graphics charting using python pipes.
- [PipeScrape](https://github.com/Yasser03/pipescraper) - Structural web scraping using python pipes.

---

## 📝 How to Cite

If you use PipeSchrod in your research or educational materials, please cite the software (GitHub's **"Cite this repository"** button reads [`CITATION.cff`](CITATION.cff)):

```bibtex
@software{pipeschrod,
  author  = {Yasser, A. M.},
  title   = {PipeSchrod: Pipe-chained matrix solvers for the radial Schr{\"o}dinger and spinless Salpeter equations},
  version = {1.2.0},
  year    = {2026},
  url     = {https://github.com/Yasser03/PipeSchrod}
}
```

Please also cite the papers behind the methods and parameter sets you use:

| Feature | Reference |
|---|---|
| Matrix method; presets `AliYasser2015_V1`, `AliYasser2015_V2` | M. S. Ali, A. M. Yasser, G. S. Hassan, Ch. C. Moustakidis, *Quantum Phys. Lett.* **5**, 7 (2016), [doi:10.18576/qpl/050102](https://doi.org/10.18576/qpl/050102); [arXiv:1502.06569](https://arxiv.org/abs/1502.06569) |
| Matrix vs matrix Numerov; preset `Yasser2020_V3` | A. M. Yasser, G. S. Hassan, S. K. Elshamndy, M. S. Ali, [arXiv:2010.07436](https://arxiv.org/abs/2010.07436) (2020); T. A. Nahool, A. M. Yasser, M. Anwar, G. A. Yahya, *East Eur. J. Phys.* **3**, 31 (2020), [doi:10.26565/2312-4334-2020-3-04](https://doi.org/10.26565/2312-4334-2020-3-04) |
| Matrix Numerov method | A. M. Yasser, T. A. Nahool, *Open Access J. Phys.* **2**(3), 1 (2018), [doi:10.22259/2637-5826.0203001](https://doi.org/10.22259/2637-5826.0203001); M. S. Ali *et al.*, *J. Radiat. Res. Appl. Sci.* **13**, 226 (2020), [doi:10.1080/16878507.2020.1723949](https://doi.org/10.1080/16878507.2020.1723949); M. Pillai, J. Goglio, T. G. Walker, *Am. J. Phys.* **80**, 1017 (2012), [doi:10.1119/1.4748813](https://doi.org/10.1119/1.4748813) |
| Bottomonium, rᵣₘₛ and β; preset `Yasser2014_bottomonium` | A. M. Yasser, G. S. Hassan, T. A. Nahool, *J. Mod. Phys.* **5**, 1938 (2014), [doi:10.4236/jmp.2014.517188](https://doi.org/10.4236/jmp.2014.517188); [arXiv:1410.5005](https://arxiv.org/abs/1410.5005) |
| Presets `Hapareer2023_VI/VII/VIII` | M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, *East Eur. J. Phys.* **2**, 348 (2023), [doi:10.26565/2312-4334-2023-2-41](https://doi.org/10.26565/2312-4334-2023-2-41) |
| FGH and Salpeter kinetic matrix | D. T. Colbert, W. H. Miller, *J. Chem. Phys.* **96**, 1982 (1992), [doi:10.1063/1.462100](https://doi.org/10.1063/1.462100); C. C. Marston, G. G. Balint-Kurti, *J. Chem. Phys.* **91**, 3571 (1989), [doi:10.1063/1.456888](https://doi.org/10.1063/1.456888) |
| Spin-orbit and tensor operators (`pot_type=3`) | T. Barnes, S. Godfrey, E. S. Swanson, *Phys. Rev. D* **72**, 054026 (2005), [doi:10.1103/PhysRevD.72.054026](https://doi.org/10.1103/PhysRevD.72.054026) |

---

## 🌟 Star History
If PipeSchrod helps your research or calculations, please consider giving it a star! ⭐

---

## 📈 Roadmap

### Current (v1.2.0) — physics corrections ([CHANGELOG](CHANGELOG.md))
- ✅ Grid with walls at r = 0 and rₘₐₓ, as in the published papers
- ✅ Spin-orbit and tensor terms as first-order mass shifts, with the corrected tensor operator
- ✅ Five solvers: Matrix, Numerov, FD5, a genuine sine-basis FGH, and spinless Salpeter
- ✅ Physical bound-state criterion and published parameter presets
- ✅ Test suite reproducing the published tables; citation metadata (`CITATION.cff`)

### Previously (v1.1.x)
- ✅ Interactive Streamlit lab (`pipeschrod-lab`), PyPI packaging, matplotlib dashboards, 5 potential models

### Upcoming
- [ ] Richardson extrapolation option for 𝒪(h⁴) accuracy on Coulombic potentials.
- [ ] ³P₀ (quark-pair-creation) strong-decay module and leptonic widths.
- [ ] Unequal-mass spin-dependent terms (heavy-light mesons, B<sub>c</sub>).
- [ ] Direct Plotly integration for interactive charts.
- [ ] Expanded potential library (Hulthén, Yukawa).

---

## 👨‍💻 Author
**Dr. Yasser Mustafa** (publishes as **A. M. Yasser**)

*AI & Data Science Specialist | Theoretical Physics PhD*

- 🎓 PhD in Theoretical Nuclear Physics
- 💼 10+ years in production AI/ML systems
- 🔬 48+ research publications
- 🏢 Experience: Government (Abu Dhabi), Media (Track24), Recruitment (Reed), Energy (ADNOC)
- 📍 Based in Newcastle Upon Tyne, UK
- ✉️ yasser.mustafan@gmail.com
- 🔗 [LinkedIn](https://www.linkedin.com/in/yasser-mustafa-ai/) | [GitHub](https://github.com/Yasser03)

**PipeSchrod** was born from the need for a more intuitive, pipe-based approach to defining and solving quantum mechanical bound-state systems, combining the analytical rigor of numerical solvers with the elegance of modern functional programming interfaces.

---

## 💬 Community
- **Issues**: Report bugs or request features
- **Discussions**: Ask questions, share use cases

**Built with ❤️ for physicists and educators who value readability**

*Pipeline your quantum states naturally with PipeSchrod ⚛️*
