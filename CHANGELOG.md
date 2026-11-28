# Changelog

## 1.2.0 — 2026-11-28 — physics corrections

These changes bring the code in line with the published papers it implements and with exact benchmarks. See [docs/THEORY_REVIEW.md](docs/THEORY_REVIEW.md) and [docs/PAPERS_CROSSCHECK.md](docs/PAPERS_CROSSCHECK.md). Some of them change results; those are marked **⚠ behaviour change**.

### Grid
- **⚠ behaviour change.** `Grid(N, rmax, r0)` now uses the construction of the papers: step d = (rmax − r0)/N, interior points r_i = r0 + i·d (i = 1 … N−1), and u = 0 exactly at r0 and rmax. `N` is the number of intervals.
- **⚠ behaviour change.** `r0` is now the inner wall position, default **0**. Previously the fixed `r0 = 0.1` put the effective wall at r0 − h, which was correct only for N = 200, rmax = 20. Other N gave errors from −1.7 GeV to +53 MeV that grew with N.
- With the papers' grid the code reproduces Ali & Yasser (2015) Table 2 at every grid size.

### Solvers
- **⚠ behaviour change.** `"FGH"` is now a genuine Fourier grid Hamiltonian: the sine-basis kinetic matrix of Colbert & Miller (1992), which is exact for the box eigenfunctions and spectral for smooth potentials. The previous `"FGH"` was a truncated 5-point stencil that converged only as 𝒪(h) for S-waves.
- New `"FD5"`: the 5-point stencil with the correct ghost-point boundary condition (𝒪(h⁴) for regular potentials).
- **⚠ behaviour change.** `Solve()` with no argument now runs `"Matrix"`, the most accurate method for Coulomb/Cornell potentials. `"all"` now includes `"FD5"`.
- **⚠ behaviour change.** `"Salpeter"`: the centrifugal term is now inside the square root, √(m² + p_r² + L(L+1)/r²). Before, it was added non-relativistically outside, putting P/D-wave masses 25–57 MeV too high. p² is now built in the FGH sine basis, with exact free dispersion. It warns when α > 3/π (Herbst bound).
- Numerov uses a linear solve instead of an explicit inverse.
- Documented convergence orders are now the measured ones: no uniform-grid method beats 𝒪(h²) for 1/r potentials.

### Cornell potential
- **⚠ behaviour change.** For `pot_type=3`, the spin-orbit and tensor terms are added as **first-order mass shifts**, as arXiv:2010.07436 and East Eur. J. Phys. 3, 31 (2020) describe. Putting them into the Hamiltonian made it unbounded below: ³P₀ came out at −59 GeV at N = 200. The old behaviour is available with `perturbative=False`, which raises a warning.
- **⚠ behaviour change.** The tensor term now carries 1/(m₁m₂), uses ⟨T⟩(J = L−1) = −(L+1)/(6(2L−1)) (the sign was wrong), and vanishes for spin singlets.
- `Cornell(sigma=...)` exposes the hyperfine smearing. The functions `spin_spin_operator`, `spin_orbit_operator` and `tensor_operator` are public.
- New `pipeschrod.presets` (`PRESETS`, `PipeSchrod.from_preset`, `Cornell.from_preset`) with the published charmonium and bottomonium parameter sets and their references.

### Results and observables
- **⚠ behaviour change.** Bound states are now the states below the continuum (m₁ + m₂ + V(∞), or every state for confining potentials) whose probability in the outer 10 % of the box is below `leak_tol = 1e-3` (`Solve(..., leak_tol=...)`). This replaces the ad hoc cutoff m₁ + m₂ + min(3, 2.5/μ). The default Coulomb and Woods-Saxon examples now correctly report no bound states, and `Solve` warns when none are resolved.
- Eigenvectors have a fixed sign (u′(r0) > 0), so wavefunction comparisons between methods no longer show mirror images.
- `psi_at_origin` now uses |R(0)|² = 2μ⟨dV/dr⟩ (0.4 % accurate at N = 200 for charmonium, against 10 % before). It returns NaN for Salpeter results, where |R(0)|² is not defined.
- New: `beta(n)` (momentum-width coefficient), `bound_shifts`, `continuum_threshold`, `edge_probability`, `spectroscopic_label(n)`.
- Energies are ordered by their zeroth-order value, so each level keeps the label of its unperturbed state.

### API
- **⚠ behaviour change.** `PipeSchrod(L, S, J)` validates quantum numbers (S ∈ {0, 1}, |L − S| ≤ J ≤ L + S) and masses.
- **⚠ behaviour change.** `Harmonic(mass=None)` now defaults to the reduced mass μ, so that E − (m₁+m₂) = ω(2n + L + 3/2).
- Potential callables carry `confining`, `V_inf`, `dVdr` and `perturbation` attributes.

### Plots
- The potential plots draw the levels at E − (m₁+m₂) on V_eff(r). Before, they were drawn about 2.9 GeV too high for charmonium.
- `parameter_sensitivity` honours user-supplied `values` for `param="b"` and accepts NumPy arrays. The `sensitivity` plot uses the pipe's own α and b.
- `Plot(..., save=dir)` writes each figure once, as `<figure>.png`. Previously most figures were also written a second time under another name (e.g. `potential_levels.png` next to `potential.png`).

### Citation
- New `CITATION.cff` (author A. M. Yasser, alias Yasser Mustafa) with the method papers as references; README BibTeX and a per-feature reference table; package author metadata updated.

### Tests and docs
- New `tests/test_physics.py` (pytest): exact spectra, convergence orders, spin operators, bound states, and reproduction of the published tables.
- `validation/validate_physics.py` now passes all 61 checks, including the numbers quoted in the article.
- README, API reference and tutorial updated (the tutorial was re-executed).
- `pipeschrod_medium_article.md` / `.html` replaced by a new article describing the corrected methods; every number and figure is generated by v1.2.0 (`docs/article/make_figures.py`, `docs/article/build_html.py`) and checked by the validation script.
- README, API reference, Streamlit guide, tutorial, the review documents (`docs/THEORY_REVIEW.md`, `docs/PAPERS_CROSSCHECK.md`) and the article write mathematics in mathematical symbols, with no LaTeX anywhere, so it reads the same on GitHub (web and mobile app), PyPI and any Markdown viewer: Unicode expressions such as 𝒪(h²), μ = m₁m₂/(m₁+m₂), ⟨𝐋·𝐒⟩ and √(m²+p²), `<sub>`/`<sup>` where Unicode has no glyph (χ<sub>c0</sub>), and displayed equations as centred lines. The article HTML no longer needs KaTeX. README examples use the presets and all five solvers, and the cross-check marks the recommendations implemented in 1.2.0.

### Housekeeping
- Removed `verify_trapz.py` (it asserted nothing; superseded by `tests/test_physics.py`).
- `examples/charmonium_demo.py` uses the published presets, shows the spin multiplet and the new observables.
- `uv.lock` regenerated for 1.2.0, including the `test` extra.
- Lint fixes: unused imports, placeholder-less f-strings, and type-only imports in `core.py`.
