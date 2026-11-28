"""
validate_physics.py  —  Reproducible theory/maths validation of PipeSchrod.

Every number quoted in docs/THEORY_REVIEW.md is produced by this script;
section 10 checks the code against the author's published tables
(docs/PAPERS_CROSSCHECK.md).
Each check compares the library against the *theoretically correct*
expectation (exact spectra, converged references, textbook formulas) and
prints PASS / FAIL.  After fixes are applied it doubles as a regression
harness: the exit code is the number of failed checks.

Run from the repository root:

    MPLBACKEND=Agg python validation/validate_physics.py

Runtime: ~1-2 minutes (dense N=800 Numerov/Salpeter builds dominate).
"""

from __future__ import annotations

import os
import sys
import warnings

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
os.environ.setdefault("MPLBACKEND", "Agg")
warnings.filterwarnings("ignore")

from pipeschrod import PipeSchrod                                   # noqa: E402
from pipeschrod.potentials import (cornell, harmonic, coulomb,      # noqa: E402
                                   tensor_operator)
from pipeschrod.solvers import (MatrixSolver, NumerovSolver,        # noqa: E402
                                FD5Solver, FGHSolver, SalpeterSolver)
from pipeschrod.steps import (Cornell, Harmonic, Coulomb,           # noqa: E402
                              WoodsSaxon, Morse, Grid, Solve)

M_C, ALPHA, B = 1.4495, 0.5317, 0.1497          # charmonium benchmark
MU_C = M_C / 2
V_CORNELL = cornell(ALPHA, B, m1=M_C, m2=M_C)

_results: list[tuple[bool, str]] = []


def check(ok: bool, title: str, detail: str) -> None:
    tag = "PASS" if ok else "FAIL"
    _results.append((ok, title))
    print(f"  [{tag}] {title}\n         {detail}")


def section(name: str) -> None:
    print(f"\n{'=' * 78}\n{name}\n{'=' * 78}")


# ── helpers ──────────────────────────────────────────────────────────────────

def lowest(cls, V, N, rmax, m, L=0, k=0):
    """k-th eigenvalue minus rest mass (library grid: walls at 0 and rmax)."""
    res = cls(N=N, rmax=rmax, m1=m, m2=m, L=L).solve(V)
    return res.energies[k] - 2 * m


def observed_orders(errs, Ns):
    errs, Ns = np.asarray(errs), np.asarray(Ns, float)
    return np.diff(np.log(errs)) / np.diff(np.log(1.0 / Ns))


def cornell_reference(k=4, rmax=20.0):
    """Converged Cornell(type 1) charmonium levels: FD3 + 2x Richardson."""
    def fd3(N):
        h = rmax / (N + 1)
        r = h * np.arange(1, N + 1)
        d = 1 / (MU_C * h * h) + V_CORNELL(r)
        e = np.full(N - 1, -0.5 / (MU_C * h * h))
        return eigh_tridiagonal(d, e, select="i", select_range=(0, k - 1),
                                eigvals_only=True) + 2 * M_C
    E1, E2, E3 = fd3(4000), fd3(8001), fd3(16003)          # h halves exactly
    R1, R2 = (4 * E2 - E1) / 3, (4 * E3 - E2) / 3
    return (16 * R2 - R1) / 15


# ═════════════════════════════════════════════════════════════════════════════

def main() -> int:
    ref = cornell_reference()
    print(f"Converged Cornell type-1 charmonium reference (GeV): {np.round(ref, 6)}")

    # ── 1. Grid / boundary condition ────────────────────────────────────────
    section("1. Grid: Dirichlet wall placement (library default grid)")
    for N in (100, 200, 400, 800):
        res = MatrixSolver(N=N, rmax=20.0, m1=M_C, m2=M_C).solve(V_CORNELL)
        err = (res.energies[0] - ref[0]) * 1e3
        check(abs(err) < 1.0,
              f"Cornell 1S with default grid, N={N}",
              f"error = {err:+.3f} MeV ; wall u=0 at r = r_1 - h = {res.r[0] - res.h:+.4f}")

    p = (PipeSchrod(m1=M_C, m2=M_C) >> Cornell()
         >> Grid(N=200, rmax=20.0, r0=1e-5) >> Solve("FGH"))
    E1 = p.result.bound_energies[0]
    check(E1 > 2.5,
          "Grid(r0=1e-5) as documented in API_REFERENCE.md",
          f"lowest 'bound state' = {E1:.1f} GeV (spurious state on first grid point)")

    # ── 2. Convergence orders ───────────────────────────────────────────────
    # Documented orders (solvers.py docstring, README).  The original claims
    # (Numerov O(h^4) for every potential, "FGH" O(h^6)) were withdrawn: no
    # uniform-grid method beats O(h^2) for 1/r potentials (THEORY_REVIEW A4).
    section("2. Convergence orders vs documented orders")
    Ns = [100, 200, 400, 800]
    cases = [
        ("3D HO L=0 (mu=1, w=1)", harmonic(1.0, 1.0), 1.5, 10.0, 2.0, 0,
         {"MatrixSolver": 2, "NumerovSolver": 4, "FD5Solver": 4, "FGHSolver": "spectral"}),
        ("3D HO L=1",             harmonic(1.0, 1.0), 2.5, 10.0, 2.0, 1,
         {"MatrixSolver": 2, "NumerovSolver": 3, "FD5Solver": 4, "FGHSolver": 3}),
        ("Coulomb 1S (mu=1,k=1)", coulomb(1.0, 1.0), -0.5, 30.0, 2.0, 0,
         {"MatrixSolver": 2, "NumerovSolver": 2, "FD5Solver": 2, "FGHSolver": 2}),
        ("Cornell 1S charmonium", V_CORNELL, ref[0] - 2 * M_C, 20.0, M_C, 0,
         {"MatrixSolver": 2, "NumerovSolver": 2, "FD5Solver": 2, "FGHSolver": 2}),
    ]
    for name, V, exact, rmax, m, L, claims in cases:
        for cls in (MatrixSolver, NumerovSolver, FD5Solver, FGHSolver):
            errs = [abs(lowest(cls, V, N, rmax, m, L) - exact) for N in Ns]
            claim = claims[cls.__name__]
            if claim == "spectral":
                check(max(errs) < 1e-9,
                      f"{name:24s} {cls.__name__:14s} documented: spectral",
                      f"max error over N={Ns}: {max(errs):.1e} GeV")
                continue
            p_obs = observed_orders(errs, Ns)[-1]
            check(abs(p_obs - claim) < 0.35,
                  f"{name:24s} {cls.__name__:14s} documented O(h^{claim})",
                  f"observed order {p_obs:.2f} ; error at N=200: {errs[1]:.2e} GeV")

    # ── 3. Published numbers ────────────────────────────────────────────────
    section("3. Article results table (pipeschrod_medium_article.md, §10, N=200)")
    article = {"Matrix": [3.0425, 3.6470, 4.0618], "Numerov": [3.0431, 3.6476, 4.0627],
               "FD5": [3.0431, 3.6476, 4.0627], "FGH": [3.0431, 3.6476, 4.0627]}
    p = (PipeSchrod(m1=M_C, m2=M_C) >> Cornell(alpha=ALPHA, b=B)
         >> Grid(N=200, rmax=20.0) >> Solve("all"))
    for meth, claimed in article.items():
        got = p[meth].bound_energies[:3]
        check(np.allclose(got, claimed, atol=6e-5),
              f"1S/2S/3S {meth:8s} article {claimed}",
              f"code gives {np.round(got, 4)} (converged model values {np.round(ref[:3], 5)})")
    sal = SalpeterSolver(N=1600, rmax=20.0, m1=M_C, m2=M_C).solve(V_CORNELL).energies[:3]
    check(np.allclose(sal, [2.9643, 3.5587, 3.9521], atol=6e-5)
          and abs(p["Salpeter"].bound_energies[0] - 2.9692) < 6e-5,
          "Article Salpeter column (N=1600) and 1S at N=200 (2.9692)",
          f"code gives {np.round(sal, 4)} and {p['Salpeter'].bound_energies[0]:.4f}")
    shift = (sal[0] - ref[0]) * 1e3
    check(abs(shift + 78) < 1,
          "Article: Salpeter lowers 1S by ~78 MeV",
          f"code gives {shift:.1f} MeV (Salpeter N=1600 vs converged Schrödinger)")

    # ── 4. Cornell type 3 (spin-orbit + tensor) ─────────────────────────────
    section("4. Cornell pot_type=3: spin-dependent terms")
    for (L, S, J, lab) in [(1, 1, 0, "3P0"), (1, 1, 1, "3P1")]:
        V3 = cornell(ALPHA, B, m1=M_C, m2=M_C, L=L, S=S, J=J, pot_type=3)
        Es = [MatrixSolver(N=N, rmax=20, m1=M_C, m2=M_C,
                           L=L, S=S, J=J).solve(V3).energies[0]
              for N in (200, 400, 800)]
        check(min(Es) > 3.0,
              f"{lab} bounded below and grid-stable (pot_type=3)",
              f"E(N=200,400,800) = {', '.join(f'{e:.1f}' for e in Es)} GeV")

    def code_T(L, J):                       # the library's tensor operator
        return tensor_operator(L, 1, J)

    def bgs_T(L, J):                        # Barnes-Godfrey-Swanson PRD 72 054026
        if J == L + 1: return -L / (6 * (2 * L + 3))
        if J == L:     return 1.0 / 6
        return -(L + 1) / (6 * (2 * L - 1))

    for L, J in [(1, 0), (2, 1)]:
        check(np.isclose(code_T(L, J), bgs_T(L, J)),
              f"<T> for 3{'SPDF'[L]}{J} (J = L-1)",
              f"code {code_T(L, J):+.4f} vs BGS {bgs_T(L, J):+.4f}")
    # spin-orbit + tensor operator of type 3 (first-order perturbation V1)
    # must equal the BGS form
    r = np.array([0.5, 1.0, 2.0])
    for (L, S, J, lab) in [(1, 1, 2, "3P2"), (1, 0, 1, "1P1")]:
        kw = dict(m1=M_C, m2=M_C, L=L, S=S, J=J)
        V3 = cornell(ALPHA, B, pot_type=3, **kw)
        dV = (V3.perturbation(r) if V3.perturbation is not None else np.zeros_like(r)) \
            + V3(r) - cornell(ALPHA, B, pot_type=2, **kw)(r)
        LS = 0.5 * (J * (J + 1) - L * (L + 1) - S * (S + 1))
        T = bgs_T(L, J) if S == 1 else 0.0
        expect = ((2 * ALPHA / r**3 - B / (2 * r)) * LS + 4 * ALPHA * T / r**3) / M_C**2
        check(np.allclose(dV, expect),
              f"{lab}: V_LS + V_T matches BGS (1/m^2 on tensor, T=0 for S=0)",
              f"at r=1: code {dV[1]:+.4f} GeV vs BGS {expect[1]:+.4f} GeV")

    # ── 5. Salpeter ─────────────────────────────────────────────────────────
    section("5. Spinless Salpeter")

    def salpeter_consistent(N, rmax, L):     # independent Numerov-basis construction
        h = rmax / N
        r = h * np.arange(1, N)
        N = N - 1
        e1, e0 = np.ones(N - 1), np.ones(N)
        A = (np.diag(e1, -1) - 2 * np.diag(e0) + np.diag(e1, 1)) / h**2
        Bm = (np.diag(e1, -1) + 10 * np.diag(e0) + np.diag(e1, 1)) / 12
        P2 = -np.linalg.solve(Bm, A)
        P2 = 0.5 * (P2 + P2.T) + np.diag(L * (L + 1) / r**2)   # p^2 incl. L
        k2, U = eigh(P2)
        T = U @ np.diag(2 * np.sqrt(M_C**2 + np.clip(k2, 0, None))) @ U.T
        return np.sort(eigh(T + np.diag(V_CORNELL(r)), eigvals_only=True))[0]

    for L in (1, 2):
        lib = SalpeterSolver(N=400, rmax=20, m1=M_C, m2=M_C, L=L).solve(V_CORNELL).energies[0]
        con = salpeter_consistent(400, 20, L)
        check(abs(lib - con) < 1e-3,
              f"L={L}: centrifugal term inside sqrt(m^2 + p_r^2 + L(L+1)/r^2)",
              f"library {lib:.4f} vs consistent {con:.4f} GeV ({(lib - con) * 1e3:+.1f} MeV)")

    R0 = []
    for N in (200, 400, 800):
        res = SalpeterSolver(N=N, rmax=20, m1=M_C, m2=M_C).solve(V_CORNELL)
        R0.append((res.psi[0][0] / res.r[0]) ** 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        refused = np.isnan(res.psi_at_origin(0))
    check(refused,
          "psi_at_origin refuses Salpeter results (|R(0)|^2 undefined)",
          f"(u(r1)/r1)^2 at N=200,400,800 = {', '.join(f'{x:.2f}' for x in R0)} "
          "(diverges: Salpeter+Coulomb wf is singular at r=0)")

    # ── 6. Bound-state classification ───────────────────────────────────────
    section("6. Bound-state detection (continuum threshold + box-leak test)")
    for name, step, n_true in [("Coulomb default", Coulomb(), 0),
                               ("WoodsSaxon default", WoodsSaxon(), 0),
                               ("Morse default", Morse(), 1)]:
        res = (PipeSchrod(m1=M_C, m2=M_C) >> step >> Grid() >> Solve("Matrix")).result
        n_neg = int(np.sum(res.energies < res.threshold))
        check(res.n_bound == n_true,
              f"{name}: number of bound states",
              f"reported {res.n_bound}, states with E < m1+m2: {n_neg}, exact: {n_true}")

    # ── 7. README / docs examples ───────────────────────────────────────────
    section("7. Documented examples")
    osc = (PipeSchrod(m1=2.0, m2=2.0) >> Harmonic(omega=1.0) >> Grid(N=200, rmax=10.0)
           >> Solve("FGH"))
    got = osc.result.bound_energies[:3] - osc.result.threshold
    check(len(got) == 3 and np.allclose(got, [1.5, 3.5, 5.5], atol=1e-6),
          "README 'Hello Quantum World' prints [1.5, 3.5, 5.5]",
          f"code prints {np.round(got, 6)} (3D radial HO: w(2n + 3/2))")
    try:
        (PipeSchrod(m1=1.44, m2=1.44, L=1, S=1, J=2)
         >> Cornell(alpha=ALPHA, b=B, pot_type=3) >> Solve("Matrix"))
        ok = True
    except (TypeError, ValueError):
        ok = False
    check(ok, "README PipeSchrod(..., L=1, S=1, J=2) >> Cornell(pot_type=3) runs",
          "raises an exception")

    # ── 8. Plot / observable helpers ────────────────────────────────────────
    section("8. Observables and plotting helpers")
    signs = {k: int(np.sign(r.bound_psi[0][5])) for k, r in p.results.items()}
    check(len(set(signs.values())) == 1,
          "Consistent eigenvector sign across methods (compare_wf overlay)",
          f"sign of u_1S near origin: {signs}")
    from pipeschrod.plotter import SchrodPlotter
    import matplotlib.pyplot as plt
    r_fgh = p["FGH"]
    _, ax = SchrodPlotter(r_fgh).potential_and_levels(n_levels=1)
    drawn = float(ax.get_lines()[1].get_ydata()[0])        # first level line
    plt.close("all")
    check(abs(drawn - (r_fgh.bound_energies[0] - r_fgh.threshold)) < 1e-9,
          "potential_and_levels: levels on the same energy scale as V(r)",
          f"V(r) excludes m1+m2 but E_1S is drawn at {drawn:.3f} GeV "
          f"(should be E - (m1+m2) = {r_fgh.bound_energies[0] - r_fgh.threshold:.3f})")
    _, (_, ax2) = SchrodPlotter({}).parameter_sensitivity(param="b", values=[0.1, 0.2])
    used = ax2.get_lines()[0].get_xdata()
    plt.close("all")
    check(len(used) == 2,
          "parameter_sensitivity(param='b', values=[0.1, 0.2]) honours values",
          f"actually uses {np.round(used, 3)}")
    try:
        PipeSchrod(m1=M_C, m2=M_C, L=0, S=1, J=0) >> Cornell(pot_type=2) >> Solve("FGH")
        rejected = False
    except ValueError:
        rejected = True
    check(rejected, "Invalid quantum numbers rejected (L=0, S=1, J=0)",
          "accepted silently (|L-S| <= J <= L+S is not checked)")

    # positive control: things that ARE right
    section("9. Positive controls (should PASS)")

    def e1(S, J):
        return (PipeSchrod(m1=M_C, m2=M_C, L=0, S=S, J=J) >> Cornell(pot_type=2)
                >> Grid(N=200, rmax=20) >> Solve("Matrix")).result.bound_energies[0]
    hf = (e1(1, 1) - e1(0, 0)) * 1e3
    check(abs(hf - 113.0) < 5, "Type-2 hyperfine J/psi - eta_c splitting",
          f"{hf:.1f} MeV (PDG 113.0 MeV)")
    err = abs(lowest(MatrixSolver, harmonic(1, 1), 400, 10.0, 2.0) - 1.5)
    check(err < 2e-4, "Matrix (FD3) on 3D HO with consistent grid",
          f"|E - 1.5| = {err:.1e}")

    # ── 10. Fidelity to the author's published tables ──────────────────────
    # See docs/PAPERS_CROSSCHECK.md.  Grid convention used in all of the
    # papers: d = (Rmax - Rmin)/N, r_i = Rmin + i*d, i = 1..N-1, Rmin = 0,
    # Rmax = 20 GeV^-1 (labelled "20 Fermi" in the papers).
    section("10. Reproduction of the author's published tables")

    # Ali & Yasser, arXiv:1502.06569, Table 2, potential V1 = repo defaults
    for N, paper in [(50, [3.0448, 3.6433]), (100, [3.0429, 3.6462])]:
        res = (PipeSchrod(m1=M_C, m2=M_C) >> Cornell(alpha=ALPHA, b=B)
               >> Grid(N=N, rmax=20.0) >> Solve("Matrix")).result
        got = res.bound_energies[:2]
        check(np.allclose(got, paper, atol=3e-4),
              f"Ali & Yasser 2015 Table 2 (V1, grid {N}x{N}) via the pipe API",
              f"paper 1S/2S {paper} ; repo {np.round(got, 4)}")

    # Yasser et al., arXiv:2010.07436, Table 14, potential V2, N = 200
    mV2, aV2, bV2, sV2 = 1.4399, 0.4827, 0.1488, 1.2819
    for (L, S, J, k, lab, paper) in [(0, 1, 1, 0, "J/psi", 3.0955), (0, 0, 0, 0, "eta_c", 2.9881),
                                     (1, 1, 2, 0, "chi_c(1P)", 3.5054), (2, 1, 3, 0, "1D", 3.7809)]:
        V = cornell(aV2, bV2, m1=mV2, m2=mV2, L=L, S=S, J=J, pot_type=2, sigma=sV2)
        mat = np.sort(MatrixSolver(N=200, rmax=20, m1=mV2, m2=mV2, L=L, S=S, J=J)
                      .solve(V).energies)[k]
        num = np.sort(NumerovSolver(N=200, rmax=20, m1=mV2, m2=mV2, L=L, S=S, J=J)
                      .solve(V).energies)[k]
        check(abs(mat - paper) < 1e-4,
              f"2020 Table 14 V2 {lab}: Matrix column",
              f"paper {paper:.4f} ; repo Matrix {mat:.4f} ; repo Numerov {num:.4f}")
    print("  [INFO] Table 14's Numerov P/D entries (3.9926, 3.8952) are reproduced only\n"
          "         with centrifugal l(l+1)/r^2 (missing 1/2mu); a correct Numerov agrees\n"
          "         with the Matrix column to < 1 MeV, as the lines above show.")

    # EEJP 2020 / 2010.07436 potential V3: spin-orbit + tensor as first-order
    # mass shifts (as both papers state), BGS tensor with 1/m^2, T=0 for S=0.
    mV3, aV3, bV3, sV3 = 1.4619, 0.4942, 0.1446, 1.1412
    kw = dict(N=200, rmax=20, m1=mV3, m2=mV3, L=1)
    trip = MatrixSolver(S=1, J=2, **kw).solve(
        cornell(aV3, bV3, m1=mV3, m2=mV3, L=1, S=1, J=2, pot_type=2, sigma=sV3))
    sing = MatrixSolver(S=0, J=1, **kw).solve(
        cornell(aV3, bV3, m1=mV3, m2=mV3, L=1, S=0, J=1, pot_type=2, sigma=sV3))
    i0 = np.argsort(trip.energies)[0]
    u, rr, hh = trip.psi[i0], trip.r, trip.h
    A_ls = np.sum(u * u * (2 * aV3 / rr**3 - bV3 / (2 * rr))) * hh / mV3**2
    T_t = np.sum(u * u * 4 * aV3 / rr**3) * hh / mV3**2
    E0 = trip.energies[i0]
    expect = {"3P0": E0 - 2 * A_ls - T_t / 3, "3P1": E0 - A_ls + T_t / 6,
              "3P2": E0 + A_ls - T_t / 30, "1P1": np.sort(sing.energies)[0]}
    for (S, J, lab) in [(1, 0, "3P0"), (1, 1, "3P1"), (1, 2, "3P2"), (0, 1, "1P1")]:
        p3 = (PipeSchrod(m1=mV3, m2=mV3, L=1, S=S, J=J)
              >> Cornell(alpha=aV3, b=bV3, pot_type=3) >> Grid(N=200, rmax=20) >> Solve("Matrix"))
        got = p3.result.bound_energies[0]
        check(abs(got - expect[lab]) < 1e-3,
              f"V3 {lab}: pot_type=3 equals first-order (perturbative) BGS",
              f"repo {got:.4f} ; perturbative {expect[lab]:.4f} GeV "
              f"(EEJP 2020 Table 2 printed the old non-perturbative values)")

    # Yasser, Hassan, Nahool, J. Mod. Phys. 5, 1938 (2014): matrix Numerov,
    # bottomonium; the same table reappears in Open Access J. Phys. 2(3) (2018).
    mB, aB, bB, sB = 4.8097, 0.4036, 0.1624, 2.4948
    for (S, J, lab, Ep, rp) in [(1, 1, "Upsilon(1S)", 9.458, 1.0998),
                                (0, 0, "eta_b(1S)", 9.393, 1.01356)]:
        res = NumerovSolver(N=200, rmax=20, m1=mB, m2=mB, L=0, S=S, J=J).solve(
            cornell(aB, bB, m1=mB, m2=mB, L=0, S=S, J=J, pot_type=2, sigma=sB))
        i0 = np.argsort(res.energies)[0]
        rms = float(np.sqrt(np.sum(res.r**2 * res.psi[i0]**2) * res.h))
        check(abs(res.energies[i0] - Ep) < 6e-4 and abs(rms - rp) < 2e-3,
              f"J. Mod. Phys. 2014 Table 1 {lab}: mass and r_rms",
              f"paper {Ep} GeV, r_rms {rp} ('fm' in paper, GeV^-1 in fact) ; "
              f"repo {res.energies[i0]:.4f} GeV, r_rms {rms:.4f} GeV^-1")

    # Hapareer, Allosh, Hassan, Yasser, East Eur. J. Phys. 2, 348 (2023), V_III
    mC, aC, bC, sC = 4.8087, 0.4040, 0.1620, 2.2927
    for (S, J, lab, Ep) in [(1, 0, "chi_b0(1P)", 9.8760), (1, 2, "chi_b2(1P)", 9.9320)]:
        p3 = (PipeSchrod(m1=mC, m2=mC, L=1, S=S, J=J)
              >> Cornell(alpha=aC, b=bC, sigma=sC, pot_type=3) >> Grid(N=200, rmax=20)
              >> Solve("Matrix"))
        got = p3.result.bound_energies[0]
        check(abs(got - Ep) < 5e-3,
              f"East Eur. J. Phys. 2023 V_III {lab} via pot_type=3",
              f"paper {Ep:.4f} ; repo {got:.4f} GeV (first-order BGS gives "
              f"{'9.8780' if J == 0 else '9.9337'})")

    # ── summary ─────────────────────────────────────────────────────────────
    n_fail = sum(not ok for ok, _ in _results)
    print(f"\n{'=' * 78}\n{len(_results) - n_fail} passed, {n_fail} failed\n{'=' * 78}")
    return n_fail


if __name__ == "__main__":
    sys.exit(min(main(), 255))
