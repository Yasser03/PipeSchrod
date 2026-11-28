# PipeSchrod vs. the Author's Published Work

> **Status:** the Tier 1 recommendations of §6 have been applied (see [`CHANGELOG.md`](../CHANGELOG.md)), together with items 7 (partly), 11, 12 and 16 (partly). The repo now reproduces [P2] Table 2 at every grid size and the [P3] Table 14 Matrix column. Through the presets it reproduces the S-waves of [P4], [P6] and [P8]; it gives the corrected [P4] P-wave multiplet of §3, and matches [P8]'s P-waves to within 6 MeV. `tests/test_physics.py` checks all of these. Sections 2–4 below describe the repo as it was (v1.1.5).

This document checks PipeSchrod against the published papers it is built on, and checks those papers against the findings in [`THEORY_REVIEW.md`](THEORY_REVIEW.md). Every number marked ✓ or ✗ below was recomputed. Section 10 of `validation/validate_physics.py` turns the reproductions into regression checks.

---

## 1. Sources

The ResearchGate profile itself refuses automated access (HTTP 403), so the papers were located through INSPIRE-HEP, Crossref, arXiv and journal sites. Most are published under **A. M. Yasser**; Crossref also has "Yasser A.M", "Yasser Moustafa" and "Yasser Mustafa", while the repo used "Yasser Mustafa" (see §6, item 11).

| Tag | Paper | Access | Content |
|---|---|---|---|
| **[P1]** | A. M. Yasser, G. S. Hassan, T. A. Nahool, *Theoretical calculations for predicted states of heavy quarkonium via non-relativistic frame work*, J. Phys. Sci. (2014); [arXiv:1410.5005](https://arxiv.org/abs/1410.5005) | full text | Matrix Numerov; bottomonium F/G states; r<sub>rms</sub> and the momentum-width coefficient β |
| **[P2]** | M. S. Ali, A. M. Yasser, *Spectra of quark-antiquark bound states via two derived QCD potential*, [arXiv:1502.06569](https://arxiv.org/abs/1502.06569) (2015); Quant. Phys. Lett. 5, 7 (2016) | full text | Matrix method; V1 (Cornell) and V2 (+ Gaussian hyperfine); charmonium |
| **[P3]** | A. M. Yasser, G. S. Hassan, S. K. Elshamndy, M. S. Ali, *Comparison between two numerical schemes to study the spectra of charmed quarkonium*, [arXiv:2010.07436](https://arxiv.org/abs/2010.07436) (2020) | full text | Matrix method vs matrix Numerov; V2 and V3 (with spin-orbit and tensor terms); convergence study |
| **[P4]** | T. A. Nahool, A. M. Yasser, M. Anwar, G. A. Yahya, *Charmonium properties*, East Eur. J. Phys. 3, 31 (2020), [doi:10.26565/2312-4334-2020-3-04](https://doi.org/10.26565/2312-4334-2020-3-04) | full text | Matrix method; V3; S/P spectra; β coefficients |
| **[P6]** | A. M. Yasser, G. S. Hassan, T. A. Nahool, *A study of some properties of bottomonium*, J. Mod. Phys. 5, 1938 (2014), [doi:10.4236/jmp.2014.517188](https://doi.org/10.4236/jmp.2014.517188) | full text | Matrix Numerov; bottomonium S/P/D masses, r<sub>rms</sub>, β |
| **[P7]** | A. M. Yasser, T. A. Nahool, *A new gate to Numerov's method*, Open Access J. Phys. 2(3), 1 (2018), [doi:10.22259/2637-5826.0203001](https://doi.org/10.22259/2637-5826.0203001) | full text | Derivation of the matrix Numerov form; bottomonium |
| **[P8]** | M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, *Bottomonia under effect three inspired QCD potentials…*, East Eur. J. Phys. 2, 348 (2023), [doi:10.26565/2312-4334-2023-2-41](https://doi.org/10.26565/2312-4334-2023-2-41) | full text | Matrix method; V<sub>I</sub>, V<sub>II</sub>, V<sub>III</sub> with spin-orbit and tensor terms; bottomonium S/P/D |
| [P5] | M. S. Ali, G. S. Hassan, A. M. Abdelmonem, S. K. Elshamndy, F. Elmasry, A. M. Yasser, *The spectrum of charmed quarkonium in non-relativistic quark model using matrix Numerov's method*, J. Radiat. Res. Appl. Sci. 13, 226 (2020), [doi:10.1080/16878507.2020.1723949](https://doi.org/10.1080/16878507.2020.1723949) | blocked (HTTP 403) | — |
| — | Allosh *et al.*, Fourier grid Hamiltonian for charmonium, Egypt. J. Phys. (2021) | server down (HTTP 503); authorship not verified | — |

**Other publications found under A. M. Yasser (not read):**
- J. Segovia, A. M. Yasser, D. R. Entem, F. Fernández, PRD 78, 114033 (2008) and PRD 80, 054017 (2009).
- Light-strange meson decays in the quark model (World Scientific, 2013).
- Light-meson masses by Numerov's discretisation (Quant. Phys. Lett. 6, 2017).
- Higher-charmonium decays above the DD̄ threshold (Egypt. J. Phys. 2020).
- Υ(4S) and Υ(5S) as sources of B mesons (Int. J. Appl. Phys. 2020).
- Heavy–light meson spectra (Few-Body Syst. 2021).
- Υ(11020) strong decay (Eur. Phys. J. Plus 138, 615, 2023).
- η<sub>b</sub>(5S) strong decays (Assiut Univ. J. 2024).
- Machine-learning prediction of meson spectra (IJMP E 29, 2050092, 2020; IJMP A 37, 2250219, 2022; IJMP A 38, 2350088, 2023).
- Tensor polarization of the deuteron (Turk. J. Phys. 30, 41, 2006).

The decay papers use the quark-pair-creation (³P₀) model.

---

## 2. Which part of the repo comes from which paper

| Repo component | Published source | Agreement |
|---|---|---|
| `MatrixSolver` (3-point FD, tridiagonal) | "Matrix method" in [P2] Eq. 11, [P3] §3.1, [P4] §2 | ✅ Same scheme. |
| `NumerovSolver`: −(1/2μ)B⁻¹A + V | [P1] Eq. 3, [P3] Eq. 3.2.3 (after Pillai *et al.* 2012) | ✅ Same scheme. |
| Grid `linspace(r0=0.1, rmax, N)` | All papers: d = (R<sub>max</sub> − R<sub>min</sub>)/N, rᵢ = R<sub>min</sub> + i d, i = 1,…,N−1, matrix size (N−1)×(N−1), R<sub>min</sub> = 0 | ❌ **Departs from the papers.** The papers' grid puts the walls exactly at 0 and R<sub>max</sub>. The repo's grid equals it only for N = 200, R<sub>max</sub> = 20: the hard-coded r₀ = 0.1 is the papers' d for that one case. |
| Cornell defaults α = 0.5317, b = 0.1497, m<sub>c</sub> = 1.4495 | [P2] Table 1, potential **V1** | ✅ Type 1 reproduces [P2]. |
| σ = 1.1412 GeV | [P3]/[P4] potential **V3** (with α = 0.4942, b = 0.1446, m<sub>c</sub> = 1.4619) | ⚠️ The default `Cornell(pot_type=2/3)` combines V1's α, b, m with V3's σ, a parameter set that appears in no paper. The `Cornell` step also can't set σ, so [P2]/[P3]'s V2 (σ = 1.2819) can't be built through the pipe API. |
| Hyperfine (32παₛ/9m²) δ̃<sub>σ</sub>(r) ⟨𝐒₁·𝐒₂⟩ | [P1] Eq. 5, [P2] Eq. 7, [P3], [P4] | ✅ |
| Spin-orbit + tensor (`pot_type=3`) | [P1] Eq. 8; [P3] Eq. 2.1 and §2 text; [P4] §1.1 text | ❌ See §4 (B1/B2). |
| "FGH" (5-point stencil) | None. [P2]/[P3] only *cite* the FGH of Marston & Balint-Kurti (a dense Fourier kinetic matrix) | ❌ Not a published method of the group, and not FGH. |
| `SalpeterSolver` | None among the papers read | ➕ An extension beyond the published work. Fine, but it should be labelled as such. |
| `rms_radius` | [P1] Eq. 10, [P4] | ✅ |
| Coefficient β = √(2(n−1)+L+3/2) / r<sub>rms</sub> | [P1] Eq. 11, [P4] Eq. 11 | ➖ Missing from the repo, although it is a headline result of both papers. |
| Bound-state cutoff m₁+m₂+min(3, 2.5/μ) | None | ❌ Repo-only heuristic. |

---

## 3. Reproduction of the published tables

| Published result | Recomputed | Verdict |
|---|---|---|
| [P2] Table 2, V1, grids 30, 50 and 100 (1S/2S/3S, e.g. 3.0429/3.6462/4.0603 at grid 100) | Papers' grid: all nine values identical to 4 decimals. Converged value of V1: 1S = **3.04233** | ✅ [P2] agrees with the code and with the converged reference in `THEORY_REVIEW.md`. |
| Same, through the pipe API `Grid(N=100, rmax=20)` | 2.9104 (N=100), 1.3168 (N=50) | ❌ Grid bug A1. |
| [P3] Table 14, Matrix, V2 (J/ψ 3.0955, η<sub>c</sub> 2.9881, ψ(2S) 3.6652, η<sub>c</sub>(2S) 3.6171, χ<sub>c</sub>(1P) 3.5054, 1D 3.7809) | identical to 4 decimals | ✅ |
| [P3] Table 14, Matrix, V3 (J/ψ 3.1129, η<sub>c</sub> 3.0171, h<sub>c</sub>(1P) 3.5175) | identical | ✅ (h<sub>c</sub> = the perturbative value). |
| [P3]/[P2] box size "20 Fermi" | R<sub>max</sub> = 20 GeV⁻¹ reproduces the tables; 20 fm (= 101.4 GeV⁻¹) does not | ✅ The label should read GeV⁻¹. |
| [P3] Table 14, **Numerov**, V2 S-waves (J/ψ 3.0959, η<sub>c</sub> 2.9890, η<sub>c</sub>(2S) 3.6179) | identical | ✅ |
| [P3] Table 14, **Numerov**, V2 P/D-waves (1P 3.9926, 1D 3.8952, 2D 4.2450) | A correct Numerov gives 3.5055 / 3.7810 / 4.1489 (within 0.1 MeV of the Matrix column). With the centrifugal term written **l(l+1)/r²** (missing 1/(2μ), exactly as printed in [P1] Eqs. 3–4) it gives 3.5866 (1P), 3.9926 (2P), 3.8952 (1D), 4.2450 (2D). | ❌ An implementation slip in the paper's Numerov code. Table 14's 1P entry (3.9926) is also the 2P value, one row off. |
| [P3] Table 14, Numerov ψ(2S) 3.6694 | 3.6658 (N=200), 3.6662 (N=124) | ⚠️ 3.6 MeV unexplained (minor). |
| [P3] Table 14, Matrix, V3 ³P<sub>J</sub> (3.3996 / 3.5077 / 3.5452) | First-order BGS shifts: 3.4409 / 3.5099 / 3.5508 | ⚠️ Not reproduced exactly; the exact prescription can't be recovered from the text. The ordering does fix the tensor sign (see B2). |
| [P4] Tables 1–2: all **20** S- and P-wave masses (e.g. h<sub>c</sub> 3.545, χ<sub>c1</sub> 3.524, χ<sub>c2</sub> 3.543) | The repo's `pot_type=3` reproduces **all 20 exactly**; ³P₀ comes out at −30.03 GeV | ❌ The published P-wave table was produced with spin-orbit and tensor terms inside H (the text says perturbative), with no 1/m² on the tensor term and a tensor term for the singlet. That fits ³P₀ being **absent** from the table and h<sub>c</sub> coming out heavier than χ<sub>c2</sub>. |
| [P1] Table 2: r<sub>rms</sub>(1 ³F₄) = 3.468 "fm", β = 0.6118 | β = √4.5/3.468 = 0.6118 only if r<sub>rms</sub> is in GeV⁻¹ | ❌ Unit label: 3.468 GeV⁻¹ = 0.684 fm. |
| [P6] Table 1, matrix Numerov, bottomonium (η<sub>b</sub> 9.393/9.996/10.33/10.596; Υ 9.458/10.017/10.345/10.607; h<sub>b</sub> 9.92/10.258; r<sub>rms</sub> 1.01356, 1.0998, 2.04638) | All reproduced exactly with [P6]'s parameters (m<sub>b</sub> = 4.8097, αₛ = 0.4036, b = 0.1624, σ = 2.4948) and the papers' grid | ✅ The r<sub>rms</sub> column (labelled fm) is in GeV⁻¹. |
| [P6] ³P<sub>J</sub> and h<sub>b</sub>(1P) (9.884 / 9.904 / 9.936 / 9.92) | First-order BGS: 9.881 / 9.914 / 9.937 / 9.920. Repo `pot_type=3`: 10.042 / 9.997 / 9.910 / 10.003 | ✅ [P6] is close to the correct perturbative physics (within 10 MeV). The repo's `pot_type=3` inverts the multiplet. |
| [P7] Table 1 | Identical to [P6] Table 1, but [P7] prints different parameters (αₛ = 0.3996, b = 0.1607, σ = 1.7494, m<sub>b</sub> = 4.8038), which give values 5–18 MeV off | ⚠️ [P7] re-used the [P6] results with a different parameter set printed. Its Eq. 6 writes the centrifugal term as l(l+1)/r², but that typo is not in the code: the h<sub>b</sub> values require the correct 1/(2μ). |
| [P8] Table 2, V<sub>III</sub>, S-waves (Υ 9.4510/10.0110/10.3380/10.6000; η<sub>b</sub> 9.3910/9.9930) | 9.4514/10.0114/10.3384/10.6004; 9.3906/9.9925 | ✅ (within 0.5 MeV). |
| [P8] V<sub>III</sub> ³P<sub>J</sub> and h<sub>b</sub>(1P) (9.8760 / 9.9090 / 9.9320 / 9.9230) | First-order BGS: 9.8780 / 9.9104 / 9.9337 / 9.9170. Repo `pot_type=3`: 10.039 / 9.994 / 9.907 / 9.999 | ✅ [P8] matches perturbative BGS to within 6 MeV. ❌ The repo's `pot_type=3` is 160 MeV off for χ<sub>b0</sub> and inverts the multiplet. |

**Corrected 1P multiplet** for the [P3]/[P4] V3 model (first-order spin-orbit and tensor, BGS tensor with 1/m², ⟨T⟩ = 0 for S = 0; N = 200, R<sub>max</sub> = 20 GeV⁻¹):

| State | Published [P4] | Corrected | PDG | Corrected − PDG | [P4] − PDG |
|---|---|---|---|---|---|
| χ<sub>c0</sub>(1P) | — (collapses) | 3.4409 | 3.4147 | +26.2 MeV | — |
| χ<sub>c1</sub>(1P) | 3.524 | 3.5099 | 3.5107 | **−0.8 MeV** | +13.3 MeV |
| h<sub>c</sub>(1P) | 3.545 | 3.5175 | 3.5254 | −7.8 MeV | +19.6 MeV |
| χ<sub>c2</sub>(1P) | 3.543 | 3.5508 | 3.5562 | −5.4 MeV | −13.2 MeV |

With the physics corrected, **the same model fits experiment better**, and it restores the physical ordering χ<sub>c0</sub> < χ<sub>c1</sub> < h<sub>c</sub> < χ<sub>c2</sub>. For 2P–4P the corrected values (χ<sub>c0</sub>, χ<sub>c1</sub>, χ<sub>c2</sub>, h<sub>c</sub>) are: 2P 3.8643, 3.9273, 3.9670, 3.9341; 3P 4.2134, 4.2740, 4.3133, 4.2807; 4P 4.5220, 4.5811, 4.6205, 4.5881. The converged values (N = 4000) differ by at most 0.7 MeV.

---

## 4. How the papers bear on each finding in `THEORY_REVIEW.md`

| Finding | What the papers say | Verdict |
|---|---|---|
| **A1** Grid wall at r₀ − h | All papers use d = R<sub>max</sub>/N, rᵢ = i d, i = 1,…,N−1, which puts the walls at 0 and R<sub>max</sub> | **Confirmed.** The fix is simply to restore the papers' own grid (it then reproduces [P2] at every N). |
| **A2** "FGH" = truncated 5-point stencil, 𝒪(h) | No paper uses a 5-point stencil. [P2]/[P3] cite the genuine FGH (Marston & Balint-Kurti 1989) | **Confirmed.** Rename it, or implement a true FGH/sinc-DVR (Bhaghyesh, [arXiv:2103.06445](https://arxiv.org/abs/2103.06445), uses DVR for charmonium). |
| **A3/A4** Numerov order; 𝒪(h²) cap for 1/r | [P3] §3.2 claims a "6-order local truncation error" (true locally, giving 𝒪(h⁴) globally for smooth potentials) and concludes the matrix method is favoured (χ² = 0.0001 vs 0.0042) | **Refined.** That preference comes from the centrifugal slip in the paper's Numerov code: a correct Numerov agrees with the Matrix method to < 1 MeV at N = 200. For Coulombic potentials both are 𝒪(h²), and Richardson extrapolation is the real accuracy upgrade. |
| **B1** LS/tensor non-perturbative → collapse | The bottomonium tables [P6] and [P8] agree with first-order BGS to within 10 MeV, and the repo's `pot_type=3` reproduces neither; the only table it reproduces is the [P4] charmonium one. [P3] §2 and [P4] §1.1 state explicitly that spin-orbit and tensor terms are "mass shifts" in leading-order perturbation theory, with only the Gaussian hyperfine term in the zeroth-order potential. [P1] put them into V<sub>N</sub> for bottomonium F/G states | **Confirmed.** The repo departs from the method the 2020 papers describe. (For b-quark F/G states the attractive 1/r³ term only overtakes the centrifugal barrier below r ≈ 0.06 GeV⁻¹, inside the first grid cell, so [P1] was probably unaffected in practice. For charmonium P-waves the crossover is near 1 GeV⁻¹, hence the collapse.) |
| **B2** ⟨T⟩ sign for J = L−1 | [P3] prints (−l+1)/(6(2l−1)), a missing bracket around −(l+1) (Barnes–Godfrey–Swanson, cited by [P3]). [P3]'s own ³P<sub>J</sub> ordering requires a negative ⟨T⟩(³P₀): with the repo's +1/3 it would need a tensor strength of −1.34 GeV | **Confirmed.** The repo's + sign matches neither reading. |
| **B2** 1/m² on the tensor term | [P1] Eq. 8 and [P6] Eq. 1 include it, (1/m<sub>b</sub>²)[(2α/r³ − b/(2r))𝐋·𝐒 + (4α/r³)T]. [P8] Eqs. 11–12 use the general forms (1/2m²r)(3V<sub>V</sub>′ − V<sub>S</sub>′) and (1/12m²)(V<sub>V</sub>′/r − V<sub>V</sub>″)T, which reduce to the same thing with T normalised as S₁₂. [P3] Eq. 2.1 omits it (dimensionally inconsistent) | **Confirmed.** The repo copied [P3] Eq. 2.1's typo; with m<sub>b</sub>² ≈ 23 GeV² the tensor term is 23 times too large for bottomonium. |
| **B2** Tensor for spin singlets | [P3]: T is non-vanishing "only for l > 0 … spin-triplet states" | **Confirmed.** It's a repo bug, and it explains h<sub>c</sub> > χ<sub>c2</sub> in [P4]. |
| **B4/B5** Salpeter | Not covered by the papers | Repo-only. Keep the fixes and label the solver as an extension. |
| **C1** Bound-state heuristic | Papers speak of states "below the DD̄ threshold" | **Confirmed.** Use a physical threshold or a box-leak test. |
| **D** Article table not reproducible | [P2]/[P3] tables are reproduced by the code | **Confirmed.** Replace the Medium-article table with [P2]/[P3] numbers. |
| *New* Units | "20 Fermi" ([P2], [P3]) and r<sub>rms</sub> in "fm" ([P1]) are actually GeV⁻¹; [P4] lists b = 0.1446 in §1.1 and 0.1497 in §3 (0.1446 reproduces its tables) | **New.** An explicit unit system in the repo would prevent these slips. |
| *New* χ² definition | [P2]–[P4] set Δᵢ = 1 GeV ("Intuitively, Δ should be one") | **New.** χ² is then a mean-square deviation in GeV². A fit module should use per-state theory uncertainties (about 10–30 MeV) and report the RMS deviation in MeV. |

---

## 5. Points in the papers that may warrant errata or clarification

**[P3] arXiv:2010.07436**
1. The Numerov P- and D-wave results (Tables 5–8, 14) correspond to a centrifugal term without the 1/(2μ) factor. The Matrix-vs-Numerov conclusion should be revisited, since the two methods agree to < 1 MeV once this is corrected.
2. Table 14, Numerov 1P: 3.9926 is the 2P value. In Tables 7–8, the Numerov D entries duplicate P values, and ψ<sub>c3</sub>(2D) = 3.1480 lies below 1D (Table 14 has 4.1488).
3. Eq. 2.1: the tensor term needs 1/(m<sub>Q</sub> m<sub>Q̄</sub>). In the T operator for J = l−1, the numerator should read −(l+1).
4. "20 Fermi" should be 20 GeV⁻¹. Also: the kinetic energy P̂²/μ should be P̂²/(2μ); the reduced mass is printed inverted; and the J/ψ experimental mass is printed 3.9687 (it is 3.0969; this typo also appears in [P2]).

**[P4] East Eur. J. Phys. 2020**
5. The P-wave table matches the non-perturbative inclusion of spin-orbit and tensor terms (tensor without 1/m², non-zero for the singlet), not the perturbative treatment the text describes. χ<sub>c0</sub> is missing; the corrected multiplet is in §3 above.
6. b is given as 0.1446 GeV² in §1.1 and 0.1497 GeV² in §3.

**[P1] J. Phys. Sci. 2014**
7. The r<sub>rms</sub> column is in GeV⁻¹, not fm. Eqs. 3–4 drop the 1/(2μ) on the centrifugal term (Eq. 5 has it), and Eq. 5 is missing the 1/r in −4αₛ/3.

**[P2] arXiv:1502.06569:** consistent with the code. Only the shared J/ψ typo and the "Fermi" label apply.

**[P6] J. Mod. Phys. 2014**
8. The r<sub>rms</sub> column is in GeV⁻¹, not fm (e.g. η<sub>b</sub>(1S): 1.01 GeV⁻¹ = 0.20 fm).

**[P7] Open Access J. Phys. 2018**
9. Table 1 is the [P6] table, but the parameters printed in the text (αₛ = 0.3996, b = 0.1607, σ = 1.7494, m<sub>b</sub> = 4.8038) aren't the ones that produce it ([P6]'s 0.4036, 0.1624, 2.4948, 4.8097 are).
10. Eq. 6 shows the centrifugal term as l(l+1)/r² and the kinetic prefactor as 1/(2m) instead of 1/(2μ). These are typos only; the published h<sub>b</sub> values need the correct form.

**[P8] East Eur. J. Phys. 2023**
11. Eq. 12 pairs 1/(12m²) with T as defined in Eq. 14 (= S₁₂/12). Read literally, that is 12 times weaker than the standard tensor term. The table matches the standard strength, so presumably S₁₂ matrix elements were used; worth stating explicitly.

---

## 6. Final recommendations for the repository

These supersede the priority list in `THEORY_REVIEW.md` §F. Items marked ✅ were implemented in v1.2.0.

### Tier 1: Make the code match the published physics
1. ✅ **Grid.** Restore the papers' construction exactly: `d = rmax / N; r = d * np.arange(1, N)`. It fixes A1 and reproduces [P2] at every N. Drop `r0`, or keep it only as an explicit hard-core radius.
2. ✅ **Spin-dependent terms, as [P3]/[P4] describe them.** Keep the Gaussian hyperfine term in H₀. Add spin-orbit and tensor terms as first-order mass shifts ΔE = ⟨u|V<sub>LS</sub>⟨𝐋·𝐒⟩ + V<sub>T</sub>⟨T⟩|u⟩, with V<sub>T</sub> = 4αₛ/(m₁m₂r³), ⟨T⟩(J = L−1) = −(L+1)/(6(2L−1)), and ⟨T⟩ = 0 for S = 0. Remove the non-perturbative path, or keep it behind an explicit `nonperturbative=True` with a warning. This fixes the ³P₀ collapse and improves the χ<sub>c1</sub>, χ<sub>c2</sub> and h<sub>c</sub> agreement with PDG from 13–20 MeV to 1–8 MeV.
3. ✅ **Named, cited parameter presets.** For example `Cornell.preset("AliYasser2015_V1")`, `"AliYasser2015_V2"` (σ = 1.2819) and `"Yasser2020_V3"`, each carrying m<sub>c</sub> and a citation. Expose `sigma` on the `Cornell` step. Never mix sets silently: today's default type-2/3 model matches no paper.
4. ✅ **Name methods after what they are.** Keep "Matrix" and "Numerov" (the published methods). Rename "FGH" to "FD5" with the ghost-point fix, and add a genuine FGH/DVR as a separate method if wanted. Label "Salpeter" as an extension, and move the centrifugal term inside the square root.
5. ✅ **Physical bound-state criterion** (a threshold or V(∞) plus a box-leak test) instead of min(3, 2.5/μ).

### Tier 2: Reproducibility for the research behind the package
6. **A `pipeschrod.papers` module plus tests** that regenerate the published tables: [P2] Table 2, [P3] Table 14 (Matrix columns), [P4] Table 1, and the corrected P-wave multiplets. Section 10 of `validation/validate_physics.py` is a starting point. This makes PipeSchrod the reference implementation for the papers and catches regressions such as the grid change. *(The tables are now covered by `tests/test_physics.py`; a public `papers` module is still open.)*
7. **Add the observables the papers report:** the momentum width β ([P1]/[P4] Eq. 11), r<sub>rms</sub> (in both GeV⁻¹ and fm), |R(0)|² via 2μ⟨dV/dr⟩, and Van Royen–Weisskopf leptonic widths. *(✅ β and |R(0)|² done; widths still open.)*
8. **A χ² fit step** (e.g. `>> Fit(states=..., params=("alpha","b","m","sigma"))`) with per-state uncertainties and an RMS report, replacing Δᵢ = 1 GeV.
9. **Convergence done properly:** log-log error plots against a Richardson-extrapolated reference, replacing the "stability N" tables, plus an optional `extrapolate=True` on `Solve`.
10. **Explicit units.** Work in GeV and GeV⁻¹ internally, add helpers such as `to_fm()`, and label units in plots and exports.
11. ✅ **Citation metadata under the publication name.** The README BibTeX (`author = {Mustafa, Yasser}`), `pyproject.toml` and `__author__` used "Yasser Mustafa", while the papers are indexed (INSPIRE, Crossref) as **A. M. Yasser**, so citations of the software weren't linked to the publication record. Add a `CITATION.cff` with `family-names: Yasser`, `given-names: A. M.`, the other name forms as `alias`, and an ORCID if available. Use "Yasser, A. M." in the BibTeX. Add a *References* section to the README listing [P1]–[P8] with DOIs, so users of each feature cite the paper it comes from (e.g. the matrix Numerov form → [P7], [P1]; the V1/V2 presets → [P2]; V3 → [P3]/[P4]; the bottomonium presets → [P6]/[P8]).
12. ✅ **Bottomonium presets.** [P6]'s and [P8]'s parameter sets reproduce their S-wave tables, so they can be shipped as presets alongside the charmonium ones (item 3).

### Tier 3: Extensions that follow the group's later papers
13. **A ³P₀ / QPC strong-decay module** using the numerical wavefunctions (or their β), to match the 2020–2024 decay papers (higher charmonium above DD̄, Υ(11020), η<sub>b</sub>(5S)). The bound-state threshold logic (Tier 1, item 5) feeds directly into it.
14. **Unequal-mass spin-dependent terms** (separate 𝐋·𝐒₁ and 𝐋·𝐒₂ terms, ¹P₁–³P₁ mixing) for heavy–light mesons (Allosh *et al.* 2021) and B<sub>c</sub>.
15. **Training-data generator for the machine-learning papers** (IJMP E 2020; IJMP A 2022, 2023): a batch `Sweep` step that exports (parameters, quantum numbers) → masses as a clean dataset. Generate it only after the Tier 1 fixes; otherwise models would learn the grid and tensor artefacts, e.g. the [P4] P-wave values.
16. **Engineering** (unchanged from the review): pytest and CI, optional `[lab]` dependencies, no global matplotlib side effects, banded/tridiagonal eigensolvers for large N, and documentation generated from executed code. Correct the Medium article and README using the reproduced [P2]/[P3] numbers. *(✅ pytest suite, corrected README and rewritten article done; CI, optional dependencies, matplotlib side effects and banded solvers still open.)*
