# PipeSchrod: Theoretical and Mathematical Review

**Scope:** `pipeschrod/` v1.1.5 (solvers, potentials, result/observables, plotting helpers), plus the claims made in `README.md`, `API_REFERENCE.md`, `tutorial.ipynb` and `pipeschrod_medium_article.md`.

**Method:** every claim was tested numerically against
1. exact spectra (3D harmonic oscillator, hydrogen-like Coulomb),
2. a converged reference for the flagship Cornell charmonium model (3-point FD at N = 4000/8001/16003 plus two Richardson steps, stable to < 10⁻⁹ GeV and independent of `rmax` = 20 or 30), and
3. the published spin-dependent potential formulas (Barnes, Godfrey & Swanson, *PRD* 72, 054026 (2005), hereafter **BGS**).

**Reproduce:** `MPLBACKEND=Agg python validation/validate_physics.py`. It takes about 10 s, prints PASS/FAIL for every item below and exits with the number of failures. Sections 1–9 cover this review; section 10 covers the papers cross-check.

> **Status (core physics fixes applied; see [`CHANGELOG.md`](../CHANGELOG.md)).** The findings below describe v1.1.5. Before the fixes the script reported 14 passed, 42 failed; it now reports **55 passed, 5 failed**, and `pytest` (46 tests) passes.
> - **Fixed:**
>   - A1: the papers' grid, with walls at r0 = 0 and rmax.
>   - A2: "FGH" is now a genuine sine-basis FGH, and the 5-point stencil is `FD5` with ghost points.
>   - A3/A4: the documented orders now match measurements.
>   - B1/B2: perturbative spin-orbit and tensor terms, with the corrected tensor.
>   - B3: quantum-number validation.
>   - B4: Salpeter centrifugal term inside the square root.
>   - B5: Herbst-bound warning; `psi_at_origin` returns NaN for Salpeter.
>   - C1–C6: except the convergence plot, which still shows E vs N rather than a log-log error.
>   - D: README, API reference and tutorial.
> - **Still open:**
>   - The 5 failing checks: the results table and relativistic-shift claim in `pipeschrod_medium_article.md`.
>   - Unequal-mass spin-dependent terms (B3).
>   - Richardson extrapolation, banded solvers and the other P1–P3 items.

> **Update:** see [`PAPERS_CROSSCHECK.md`](PAPERS_CROSSCHECK.md) for a cross-check of the repo against the author's published papers (arXiv:1410.5005, 1502.06569, 2010.07436; J. Mod. Phys. 2014; Open Access J. Phys. 2018; East Eur. J. Phys. 2020 and 2023). The papers confirm A1, B1 and B2: their grid puts the walls at 0 and R_max, they treat spin-orbit and tensor terms perturbatively, and they include 1/m² and the minus sign in the tensor term. That document's §6 supersedes the priority list in §F below.

Converged reference, Cornell type 1 (α = 0.5317, b = 0.1497 GeV², m_c = 1.4495 GeV, L = 0):

| State | Converged model mass (GeV) | Spin-averaged PDG (GeV) |
|---|---|---|
| 1S | **3.042330** | 3.0687 = (3·J/ψ + η_c)/4 |
| 2S | **3.647218** | 3.6740 |
| 3S | **4.062335** | — |
| 4S | **4.409777** | — |

---

## Executive summary

The pipeline design is clean, and several pieces are correct: the 3-point Matrix solver, the Gaussian-smeared hyperfine term (it reproduces J/ψ − η_c = 112.4 MeV against 113.0 MeV experimental), the u = rR normalisation and the radial moments. However, several core numerical and physics claims do not hold.

| # | Severity | Finding | Evidence |
|---|---|---|---|
| A1 | 🔴 Critical | The Dirichlet wall sits at r = r₀ − h, not at r = 0. It is only correct for the single combination N = 200, rmax = 20, r₀ = 0.1. | Cornell 1S error: −1725 MeV (N=50), −132 MeV (N=100), **+0.15 MeV (N=200)**, +37 MeV (N=400), +53 MeV (N=800). Error *grows* with N. |
| A2 | 🔴 Critical | "FGH (O(h⁶))" is neither FGH nor O(h⁶). It is a 5-point finite-difference stencil, truncated so that it converges at **O(h¹)** for S-waves. | Observed order 1.00 on HO, Coulomb and Cornell. It is the *least* accurate solver at N=200 (6.8 MeV off; Matrix is 0.15 MeV off). |
| A3 | 🟠 High | Numerov is O(h⁴) only for potentials that are regular at r = 0 with L = 0. It is O(h²) for Coulomb/Cornell and O(h³) for L ≥ 1. | Observed: HO L=0 → 4.0, HO L=1 → 3.0, Coulomb → 1.9, Cornell → 2.0 (with 4.8× the Matrix error). |
| A4 | 🟠 High | No uniform-grid scheme can beat O(h²) for 1/r potentials (Cornell, Coulomb) without special treatment. The advertised orders are unreachable for the flagship problem. | A sinc-DVR (a real FGH) and a corrected 5-point stencil both give order 1.9 on Cornell. Richardson extrapolation gives 0.013 MeV at N = 50. |
| B1 | 🔴 Critical | `pot_type=3` puts attractive 1/r³ spin-orbit/tensor terms into H non-perturbatively, so the Hamiltonian is unbounded below. | ³P₀ = **−59 GeV** at the default N=200; −15 099 GeV at N=800. |
| B2 | 🔴 Critical | Tensor term: wrong sign for J = L−1, missing 1/(m₁m₂) (dimensionally inconsistent), non-zero for spin singlets. | ⟨T⟩(³P₀) = +1/3 (BGS: −1/3); ¹P₁ gets +0.35 GeV at r = 1 GeV⁻¹ (should be 0). |
| B3 | 🟠 High | Salpeter adds the *non-relativistic* centrifugal term L(L+1)/(2μr²) outside the square root. | P-wave masses +25 to +41 MeV too high; D-wave +32 to +57 MeV. |
| C1 | 🟠 High | The bound-state rule E < m₁+m₂+min(3, 2.5/μ) is ad hoc. | Default Coulomb and Woods-Saxon report 13 "bound" states (true number: 0); Morse reports 13 (true: 1); the README oscillator is cut to 1 state. |
| D | 🟠 High | The article's results table and several README/API/tutorial examples cannot be reproduced. | Article 1S values 3.1024/3.0975/3.0974/3.0821 vs code 3.0425/3.0431/3.0491/2.9692. The README oscillator prints `[4.4651]`, not `[0.5, 1.5, 2.5]`. |

---

## Part A: Numerical methods

### A1. Grid and boundary condition (all solvers) 🔴

`solvers._grid` builds `r = linspace(r0, rmax, N)` and every Hamiltonian is truncated at both ends. A truncated finite-difference matrix imposes u = 0 at the **virtual** points r₀ − h and rmax + h. So the hard wall that should sit at r = 0 is actually at

$$r_\text{wall} = r_0 - h = 0.1 - \frac{rmax - 0.1}{N-1}.$$

| N (rmax = 20) | h | wall position | Cornell 1S error |
|---|---|---|---|
| 50 | 0.406 | −0.306 | −1725 MeV |
| 100 | 0.201 | −0.101 | −132 MeV |
| **200** | **0.100** | **0.000** | **+0.15 MeV** |
| 400 | 0.050 | +0.050 | +37 MeV |
| 800 | 0.025 | +0.075 | +53 MeV |

The defaults work only by coincidence. As N → ∞ the solution converges to a *different* problem, one with a hard wall at r = 0.1 GeV⁻¹ (for the 3D HO the error grows to 7%). Consequences:
* `Plot("convergence")` is meaningless. It varies N with r₀ fixed, so it mixes this wall drift with the discretisation error.
* `API_REFERENCE.md` documents `Grid(r0=1e-5)`. With that value the first grid point sees V ≈ −7×10⁴ GeV, and the spectrum gains a spurious state at **−70 720 GeV** that is reported as the "1S".
* The meaning of `r0` ("avoid the singularity") is a misconception. A Dirichlet grid never evaluates V at r = 0 in the first place.

**Fix** (one line, used by every solver):
```python
def _grid(N, rmax):
    h = rmax / (N + 1)                 # walls exactly at r = 0 and r = rmax
    return h * np.arange(1, N + 1), h
```
Then deprecate `r0`, or reinterpret it explicitly as the wall position for a hard-core potential.

### A2. "FGH" is a truncated 5-point stencil: O(h), not O(h⁶) 🔴

`FGHSolver` uses diagonal 5/2, off-diagonals −4/3 and +1/12 (in units of 1/(2μh²)). That is the standard **5-point central difference** for d²/dr²:
* Its truncation error is **O(h⁴)**, not O(h⁶).
* It is a finite-difference method, not the Fourier Grid Hamiltonian. The FGH of Marston & Balint-Kurti (*JCP* 91, 3571, 1989) is a **dense** sinc/Fourier kinetic matrix, which is in fact what the article describes. The code doesn't implement that.
* Truncating a 5-point stencil also sets the ghost value u₋₁ = 0. The regular solution u ∝ r^{L+1}f(r²) actually continues as u₋₁ = (−1)^{L+1}u₁. The resulting rank-1 error in row 1 is ≈ u₁²/(24μh) ≈ u'(0)²h/(24μ) for S-waves, i.e. **O(h)**, and O(h^{2L+1}) in general.

Observed orders (consistent grid r_i = i·h, so A1 is excluded):

| Problem | Matrix | Numerov | "FGH" |
|---|---|---|---|
| 3D HO, L=0 | 2.00 | 4.00 | **1.00** |
| 3D HO, L=1 | 2.00 | 3.01 | 3.04 |
| Coulomb 1S | 2.00 | 1.94 | **0.98** |
| Cornell 1S | 2.00 | 1.98 | **0.99** |

The README/docstring claim of "sub-MeV accuracy at N ≈ 75" is in reality **−266 MeV** with the default grid, and +17.7 MeV even on a corrected grid.

**Fix:**
1. Rename it to `"FD5"` and add the ghost-point correction `H[0,0] += (-1)**(L+1) * fac/12`. This restores O(h⁴) for smooth potentials (HO error 2.8×10⁻⁸ at N = 400).
2. If a real FGH is wanted, implement the Colbert–Miller radial sinc-DVR (*JCP* 96, 1982, 1992), which builds in u(0) = 0 exactly:

   $$T_{ii}=\frac{1}{2\mu h^2}\Big(\frac{\pi^2}{3}-\frac{1}{2i^2}\Big),\qquad T_{i\neq j}=\frac{(-1)^{i-j}}{2\mu h^2}\Big(\frac{2}{(i-j)^2}-\frac{2}{(i+j)^2}\Big)$$

   It reaches machine precision (10⁻¹⁴) on the HO at N = 50, but see A4 for Coulombic potentials.

### A3. Numerov order 🟠

The Pillai–Goglio–Walker form H = −(1/2μ)B⁻¹A + V is implemented correctly, and B⁻¹A is symmetric because A and B commute. However, truncating B drops the boundary term u''₀/12. That term vanishes only when (V − E)u → 0 at r = 0:
* For Coulomb/Cornell S-waves, u''(0) = −2μκ·u'(0) ≠ 0 (κ = 4α/3), so the error is **O(h²)**.
* For any L ≥ 1, (L(L+1)/r²)·u ~ r^{L−1}, which is ≠ 0 for L = 1, so the error is **O(h³)**.

On the charmonium benchmark, Numerov is therefore *less* accurate than the plain Matrix method at every N (0.73 vs 0.15 MeV at N = 200) and about 2.5× slower (16 vs 6 ms at N = 200), because it forms a dense inverse.

### A4. The Coulomb singularity caps every uniform grid at O(h²) 🟠

For V ≈ −κ/r the regular solution is u = r − μκr² + O(r³). Continued through r = 0 (which is what Dirichlet discretisations implicitly assume), u'' **jumps** from +2μκ to −2μκ. So any higher-order uniform-grid scheme is limited to second order:

| Cornell 1S, error in GeV | N=50 | 100 | 200 | 400 | order |
|---|---|---|---|---|---|
| FD3 (Matrix) | 2.4e-3 | 6.0e-4 | 1.5e-4 | 3.8e-5 | 2.0 |
| FD5 + ghost-point BC | 9.2e-3 | 2.7e-3 | 7.2e-4 | 1.9e-4 | 1.9 |
| Colbert–Miller sinc-DVR (real FGH) | 9.7e-3 | 2.7e-3 | 7.3e-4 | 1.9e-4 | 1.9 |
| **FD3 + Richardson (N, 2N+1)** | **1.3e-5** | **1.1e-6** | ≤4e-7 | ≤4e-7 | ≥3.5 |

(For Coulomb, FD3 + Richardson shows a clean order 4.0.)

**Recommendation:** add `Solve(..., extrapolate=True)` (or a `Richardson` step). It solves at h and h/2, using tridiagonal `scipy.linalg.eigh_tridiagonal` so it costs O(N²), and returns (4E_{h/2} − E_h)/3. That is the cheapest large accuracy gain available. Alternatives with exponential convergence for Coulombic problems are Lagrange–Laguerre meshes or the r = x² mapping.

---

## Part B: Physics model

### B1. Spin-orbit and tensor terms must not go into H non-perturbatively 🔴

`cornell(pot_type=3)` adds (1/m₁m₂)(2α/r³ − b/2r)⟨L·S⟩ + (4α/r³)⟨T⟩ directly to the Hamiltonian. An attractive −g/r³ term overwhelms the centrifugal L(L+1)/r² barrier at small r, so the operator is **unbounded from below** (fall to the centre). Its lowest eigenvalue is set purely by the grid cutoff:

| N | 200 | 400 | 800 | 1600 |
|---|---|---|---|---|
| ³P₀ (GeV) | −59.2 | −1 377 | −15 099 | −137 838 |
| ³P₁ (GeV) | 3.50 | −235 | −5 492 | −60 358 |

These terms come from a 1/m² expansion and are only meaningful in **first-order perturbation theory**, which is how BGS and essentially all potential-model papers treat them (only the Gaussian-smeared contact term is kept in H₀). **Fix:** solve with type 2, then add

$$\Delta E_{nLSJ} = \int_0^\infty u_{nL}^2(r)\,\big[V_{LS}(r)\langle\mathbf L\cdot\mathbf S\rangle + V_T(r)\langle T\rangle\big]\,dr,$$

which is finite for L ≥ 1 because u² ~ r^{2L+2}. Alternatively, use smeared (Godfrey–Isgur-style) operators if a non-perturbative treatment is really wanted.

### B2. Tensor term errors 🔴

Compared with BGS (⟨T⟩ = ⟨S₁₂⟩/12; V_T = 4α_s⟨T⟩/(m_c² r³)):

| Issue | Code | Correct |
|---|---|---|
| ⟨T⟩ for J = L−1 | +(L+1)/(6(2L−1)) → ³P₀: **+1/3** | **−**(L+1)/(6(2L−1)) → ³P₀: −1/3 |
| Mass factor | 4α⟨T⟩/r³ (dimension GeV³) | 4α⟨T⟩/(m₁m₂r³) (GeV); for charmonium the code is off by m₁m₂ = 2.10 |
| Spin singlets | ⟨T⟩ = 1/6 for any J = L, including S = 0 | ⟨T⟩ = 0 for S = 0. The code currently adds +0.35 GeV at r = 1 to the ¹P₁ potential |

The ⟨L·S⟩ = ½[J(J+1) − L(L+1) − S(S+1)] and ⟨S₁·S₂⟩ = ½S(S+1) − ¾ factors are correct.

### B3. Further model limitations 🟡
* **Unequal masses.** The single (1/m₁m₂)·L·S form is valid only for m₁ = m₂. Heavy–light or B_c systems need separate L·S₁ and L·S₂ terms (with 1/m₁², 1/m₂², 1/m₁m₂ pieces) and ¹P₁–³P₁ mixing.
* **Quantum numbers aren't validated.** `L=0, S=1, J=0` runs silently. Check |L−S| ≤ J ≤ L+S, S ∈ {0, 1}, and for equal-mass quarkonia (−1)^{L+S+1} = C, etc.
* **Spin defaults.** `cornell()` takes `S, J` from the pipe, so the default `S=1, J=1` silently picks the triplet when `pot_type ≥ 2`. Say so in the docs.

### B4. Salpeter: centrifugal term in the wrong place 🟠

The relativistic kinetic energy is √(m² + p²) with p² = p_r² + L(L+1)/r². `SalpeterSolver` diagonalises p_r² only, takes the square root, and then adds the NR term L(L+1)/(2μr²) outside it. That mixes relativistic and non-relativistic kinematics:

| L | Library (GeV) | Consistent √(m² + p_r² + L(L+1)/r²) (GeV) | Δ |
|---|---|---|---|
| 1 | 3.4899 | 3.4653 | +24.6 MeV (+36, +41 MeV for 2P, 3P) |
| 2 | 3.7784 | 3.7468 | +31.6 MeV (+47, +57 MeV for 2D, 3D) |

**Fix:** form `P2 = sym(-B⁻¹A) + diag(L(L+1)/r²)` (still symmetric), eigendecompose it, set T = U·diag(√(m₁²+k²) + √(m₂²+k²))·Uᵀ, and add only diag(V) with no `_cen`.

### B5. Salpeter: other points 🟡
* **ψ(0) is not defined.** For the spinless Salpeter with a Coulomb term, the S-wave behaves as R ~ r^{β−1} with β < 1 (the kinetic and Coulomb terms both scale as 1/r at short distance), so |R(0)|² diverges. Numerically, (u(r₁)/r₁)² = 4.55 → 7.35 → 11.49 for N = 200 → 800, while the Schrödinger value converges to 1.30. `psi_at_origin` (and any Γ(e⁺e⁻) built on it) must not be used on Salpeter results.
* **Stability bound.** 2√(p²+m²) − κ/r is bounded below only for κ ≤ 4/π (Herbst, *CMP* 53, 285, 1977, critical coupling 2/π per particle). For Cornell that means α_s ≤ 3/π ≈ 0.955. Validate this input.
* **Docs vs code.** The article attributes the method to Lucha–Schöberl with an explicit sine-transform momentum grid. The code uses the eigenbasis of the Numerov p² operator, whose dispersion saturates at 6/h² instead of (π/h)², and converges at about O(h^1.3) (≈ 5 MeV error at N = 200). Both approaches are legitimate, but the docs should describe the code. A DST-based construction (p_k = kπ/((N+1)h), exact sine eigenvectors) would be faster and match the article.
* **Size of the shift.** The relativistic shift of the 1S is −80 MeV in the code. The docstring says ~70 MeV; the article says ~15 MeV.
* **Mixed orders.** The spin-dependent terms (types 2/3) are derived in the NR 1/m expansion. Combining them with relativistic kinetic energy is a modelling choice and should be stated.

---

## Part C: Observables, classification and plots

### C1. Bound-state criterion 🟠
`open_threshold = m₁+m₂ + min(3.0, 2.5/μ)` has no physical basis (for charmonium it puts the cutoff at 5.9 GeV; the real DD̄ threshold is 3.73 GeV).

| Potential (defaults) | Reported `n_bound` | States with E < m₁+m₂ | Exact |
|---|---|---|---|
| Coulomb | 13 | 0 | 0 (Bohr radius 1/(μα_em) = 189 GeV⁻¹ ≫ rmax = 20; E₁ = −19 keV is unresolvable) |
| Woods-Saxon | 13 | 0 | 0 (box levels go to 0⁺ like 1/rmax²; checked up to rmax = 400) |
| Morse | 13 | 1 | 1 (λ = √(2μD_e)/a = 1.32) |
| README HO | 1 | — | the full ladder (it's confining) |

**Fix:**
1. Bound means E < m₁+m₂+V(∞) for potentials with a finite asymptote. Every eigenstate counts for confining potentials. Let each potential declare `V_inf` / `confining`.
2. In both cases flag box-contaminated states, e.g. ∫_{0.9 rmax}^{rmax} u² dr > 10⁻⁶. This catches the Coulomb default and warns the user to enlarge `rmax`.
3. Rename `open_threshold` (it is a numerical cutoff, not the physical open-flavour threshold).

### C2. `psi_at_origin` 🟡
* It returns |R(0)|², not |ψ(0)|² = |R(0)|²/4π, so the name is misleading. The difference matters for Van Royen–Weisskopf.
* The estimator (u(r₁)/r₁)² is O(h): it is 10% low for Cornell at N = 200 (1.17 vs 1.30) and 7% low for Coulomb at h = 0.0375.
* Use the S-wave identity |R(0)|² = 2μ⟨dV/dr⟩. It is 2–3× more accurate at the same N (1.238 at N = 200). Combine it with Richardson extrapolation and return NaN or raise for L > 0 and for Salpeter (B5).

### C3. Eigenvector sign convention 🟡
`eigh` returns an arbitrary sign. At default settings, u_1S is positive for Matrix and negative for Numerov, FGH and Salpeter, so `Plot("compare_wf")` overlays mirror images. **Fix:** in `_pack`, flip each vector so its first significant lobe (|u| > 10⁻³·max) is positive. That is the standard convention, u'(0) > 0.

### C4. `potential_and_levels` / dashboard energy offset 🟡
V(r) is plotted *without* the rest mass, but the levels are drawn at E (with m₁+m₂). For charmonium every level sits ≈ 2.9 GeV too high relative to the well, so the classical turning points shown are meaningless. **Fix:** draw E − (m₁+m₂) against V_eff(r) (include the centrifugal term for L > 0), or shift V by m₁+m₂.

### C5. `Harmonic` mass parameter 🟡
`Harmonic(omega, mass=1.0)` doesn't use the system's reduced mass, so the actual frequency is ω√(mass/μ). In the README example (`m1=1.0`, `m2` defaulting to 1.4495, μ = 0.592), that gives ω_eff = 1.30. The Streamlit app passes μ explicitly. The library should default `mass` to μ from the pipe state.

### C6. Analysis helpers 🟡
* `parameter_sensitivity`: `values = values or A if param=="alpha" else B` parses as `(values or A) if … else B`. User values are therefore ignored for `param="b"`, and passing a NumPy array raises `ValueError` (ambiguous truth value). The helper also ignores the pipe's actual α, b and potential type, always using the Cornell defaults.
* `convergence` should plot |E(N) − E_ref| on log-log axes, with E_ref from Richardson extrapolation, so the order can be read off. Today it plots E(N) on the wall-drifting grid (A1).

---

## Part D: Documentation that disagrees with the code or with physics

| Where | Claim | Reality |
|---|---|---|
| README "Hello Quantum World" | prints `[0.5, 1.5, 2.5]` | prints `[4.4651]`. (i) E includes m₁+m₂; (ii) radial 3D HO (u(0) = 0) gives ħω(2n + 3/2) = 1.5, 3.5, 5.5 (0.5, 1.5, 2.5 is the 1D oscillator); (iii) mass mismatch (C5); (iv) the bound-state cutoff keeps 1 state (C1) |
| README, API | Coulomb V = −Z/r | code: −Zα_em/r |
| README, API | Morse V = D_e(1 − e^{−a(r−r_e)})² | code subtracts D_e |
| README | `Cornell(..., pot_type=3, S=1, J=1)`; `sigma` is a Cornell option | `TypeError`. S and J come from `PipeSchrod`, and `sigma` isn't exposed by the step |
| README | `PipeSchrod(m1=938.0) >> WoodsSaxon(V0=50.0, R=1.2, a=0.65)` | MeV/fm numbers fed into a GeV/GeV⁻¹ code (V₀ = 50 GeV, R = 0.24 fm), and m₂ defaults to the charm mass, so μ ≈ 1.45 |
| README, docstrings | FGH O(h⁶), "3-point or 5-point spectral"; Numerov O(h⁴) | A2–A4 |
| README | "Highly cached properties" | properties are recomputed on every access (e.g. `bound_indices`) |
| core.py docstring | "Lazy: Solve() triggers computation" | every step runs eagerly at `>>` |
| API_REFERENCE | `PipeSchrod(m1, m2=None, L=0, n=0, name=...)`; "m1 is the reduced mass if m2 omitted"; `Grid(r0=1e-5)` | actual signature `(m1, m2=1.4495, L, S, J)`; r0 = 1e-5 is harmful (A1) |
| Tutorial | S, J default to 0; "Matrix = Matrix Numerov", "Numerov = Shooting Numerov" | defaults are S = J = 1; Matrix = 3-point FD, Numerov = matrix Numerov |
| Article §08 table | 1S: 3.1024 / 3.0975 / 3.0974 / 3.0821 | code: 3.0425 / 3.0431 / 3.0491 / 2.9692; converged 3.04233 |
| Article §08 text | "Matrix overshoots ~5 MeV; Numerov and FGH nail it" | the reverse: Matrix is best (0.15 MeV), FGH worst (6.8 MeV) |
| Article §08 text | compares type 1 with J/ψ = 3.096 | type 1 is spin-independent, so compare with the spin-averaged 1S̄ = 3.0687 (model −26 MeV) |
| Article §06/§07 | dense sinc FGH; Lucha–Schöberl sine transform | not what the code implements (A2, B5) |
| Article §09 | `.data["levels"]`, `HarmonicOscillator`, `Print()`, `rmin`, Plotly | none of these exist |
| Reporter | "B.E." = E − (m₁+m₂) | positive (+150 MeV for 1S). In a Cornell model with C = 0 this isn't a binding energy; call it ε = E − (m₁+m₂) |
| Versions | badge v1.1.4; roadmap "Current (v1.1.1)" | package 1.1.5 |

---

## Part E: What is correct ✅
* Radial reduction ψ = (u/r)Y_LM, the centrifugal term L(L+1)/(2μr²), reduced mass and the E = m₁+m₂+ε convention (Schrödinger solvers).
* The 3-point Matrix solver: clean O(h²) on every test once the grid is fixed.
* The Numerov B⁻¹A construction (symmetric, correct for regular potentials).
* The Salpeter S-wave construction √(m² + p_r²) with the odd extension (correct for L = 0).
* The hyperfine term 32πα/(9m₁m₂)·(σ/√π)³e^{−σ²r²}·⟨S₁·S₂⟩, with ⟨S₁·S₂⟩ = ½S(S+1) − ¾: J/ψ − η_c = 112.4 MeV vs PDG 113.0 MeV.
* The ⟨L·S⟩ formula; normalisation ∫u² dr = 1; ⟨r⟩ and ⟨r²⟩; node counting (checked up to 3S and 9 Cornell states).
* The immutable `>>` design (`deepcopy` per step).

---

## Part F: Suggested improvements (prioritised)

### P0: Correctness (change results; do first)
1. Fix the grid: r_i = i·h, h = rmax/(N+1) (A1). Remove or redefine `r0`.
2. `pot_type=3`: treat spin-orbit and tensor terms in first-order perturbation theory; fix the ⟨T⟩ sign for J = L−1, add 1/(m₁m₂), and zero the tensor term for S = 0 (B1, B2).
3. Salpeter: move L(L+1)/r² inside the square root (B4).
4. Rename "FGH" to "FD5" and add the ghost-point correction; either implement a genuine FGH/sinc-DVR or stop using the name (A2).
5. Replace the bound-state heuristic with a physical criterion plus a box-leak diagnostic (C1).
6. Fix the level offset in the plots, the eigenvector sign convention, `parameter_sensitivity` precedence, and the `Harmonic` mass default (C3–C6).
7. Validate quantum numbers and the Salpeter coupling bound (B3, B5).

### P1: Numerical quality
* Add Richardson extrapolation as an option (A4). Make the convergence plot log-log against an extrapolated reference.
* Use `scipy.linalg.eigh_tridiagonal` (Matrix) and `eig_banded` (FD5) with `select="i"` to compute only the lowest k states. That is O(N·k) instead of O(N³), which allows N ~ 10⁵.
* Numerov: avoid `np.linalg.inv(B)`. A and B share the analytic sine eigenbasis, so −B⁻¹A = Sᵀ·diag(12(1−cos θ_k)/(h²(5+cos θ_k)))·S, built with `scipy.fft.dst`. The Salpeter matrix can be built the same way.
* Store only the bound eigenvectors (today `psi` is N×N and is deep-copied at every `>>`).
* Better ψ(0): 2μ⟨dV/dr⟩ plus extrapolation (C2).
* Optional: Lagrange–Laguerre mesh or r = x² mapping for exponential convergence on Coulombic potentials.

### P2: Physics features worth adding
* Spectroscopic labels n^{2S+1}L_J and a quarkonium-spectrum helper that loops over (L, S, J).
* Van Royen–Weisskopf leptonic widths (with the 1 − 16α_s/3π correction), E1/M1 radiative widths from ⟨r⟩ and overlaps.
* Fitting α, b, m_c, σ to PDG masses (`scipy.optimize.least_squares`).
* Unequal-mass spin-dependent potentials (B_c, D, B mesons).
* An explicit unit system: either a `units=` switch (GeV/GeV⁻¹ vs MeV/fm with ħc = 197.327 MeV·fm) or documentation that everything is natural units in GeV.

### P3: Engineering
* **Tests and CI.** There is no test suite. Turn `validation/validate_physics.py` into pytest cases: exact HO/Coulomb spectra, convergence-order assertions, regression against the converged Cornell values above. Run them on GitHub Actions for Python 3.9–3.13. The root `verify_trapz.py` asserts nothing; move it into `tests/`.
* **Dependencies.** `streamlit` and `pandas` are hard dependencies of a numerical library. Move them to an optional extra (`pip install pipeschrod[lab]`).
* **Side effects on import.** `import pipeschrod` modifies global matplotlib `rcParams`, and `Plot(show=False)` calls `matplotlib.use("Agg")` globally. Use `plt.style.context` / `rc_context` instead.
* **Input validation** (N ≥ 5, rmax > 0, m > 0) and clear errors when `rmax` is too small for the system's natural length scale (1/(μκ) for Coulomb, (2μb)^{−1/3} for linear).
* **Documentation.** Regenerate the README/API/tutorial examples from executed code (e.g. doctests or `nbval` on the tutorial) so documented outputs can't drift. Re-run the article's table after the P0 fixes.
* **`.gitignore`.** It ignores every `*.json`, `*.csv` and `*.png`, which will also hide test fixtures and documentation images. Scope it to `pipeschrod_output/`.
* **Version.** Keep a single version source (e.g. `importlib.metadata` or `setuptools-scm`).
