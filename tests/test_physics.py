"""
Physics regression tests for PipeSchrod.

Exact benchmarks, convergence orders, spin operators, bound-state logic,
and reproduction of the published tables the package is built on
(see docs/PAPERS_CROSSCHECK.md).

Run:  pytest -q
"""

import warnings

import numpy as np
import pytest

from pipeschrod import PipeSchrod, PRESETS
from pipeschrod.potentials import (cornell, harmonic, coulomb, spin_orbit_operator,
                                   tensor_operator, spin_spin_operator)
from pipeschrod.solvers import (MatrixSolver, NumerovSolver, FD5Solver, FGHSolver,
                                SalpeterSolver, _grid, _sine_dvr_p2)
from pipeschrod.steps import Cornell, Harmonic, Coulomb, WoodsSaxon, Morse, Grid, Solve

M_C = 1.4495
CORNELL_V1 = cornell(0.5317, 0.1497, m1=M_C, m2=M_C)
CORNELL_REF_1S = 3.042330          # converged (FD3 + Richardson, see THEORY_REVIEW.md)


def lowest(cls, V, N, rmax, m, L=0):
    return cls(N=N, rmax=rmax, m1=m, m2=m, L=L).solve(V).energies[0] - 2 * m


def order(cls, V, exact, rmax, m, L=0, Ns=(100, 200, 400)):
    e = [abs(lowest(cls, V, N, rmax, m, L) - exact) for N in Ns]
    return np.log2(e[-2] / e[-1]), e


# ── Grid ──────────────────────────────────────────────────────────────────────

def test_grid_walls_at_origin_and_rmax():
    r, h = _grid(200, 20.0)
    assert len(r) == 199
    assert np.isclose(h, 0.1) and np.isclose(r[0], 0.1) and np.isclose(r[-1], 19.9)


def test_convergence_is_monotone_in_N():
    errs = [abs((PipeSchrod() >> Cornell() >> Grid(N=N) >> Solve("Matrix"))
                .result.bound_energies[0] - CORNELL_REF_1S) for N in (50, 100, 200, 400, 800)]
    assert all(a > b for a, b in zip(errs, errs[1:]))
    assert errs[2] < 2e-4


# ── Exact benchmarks and orders ───────────────────────────────────────────────

def test_fgh_kinetic_is_exact_for_particle_in_box():
    w = np.linalg.eigvalsh(_sine_dvr_p2(50, 10.0, 0.0))
    assert np.allclose(w, (np.pi * np.arange(1, 50) / 10.0) ** 2, rtol=1e-12)


def test_fgh_is_spectral_for_harmonic_oscillator():
    res = FGHSolver(N=40, rmax=10.0, m1=2.0, m2=2.0).solve(harmonic(1.0, 1.0))
    assert np.allclose(res.bound_energies[:3] - 4.0, [1.5, 3.5, 5.5], atol=1e-10)


@pytest.mark.parametrize("cls,L,expected", [
    (MatrixSolver, 0, 2), (NumerovSolver, 0, 4), (FD5Solver, 0, 4),
    (MatrixSolver, 1, 2), (NumerovSolver, 1, 3), (FD5Solver, 1, 4), (FGHSolver, 1, 3),
])
def test_orders_harmonic(cls, L, expected):
    p, _ = order(cls, harmonic(1.0, 1.0), 1.5 + L, 10.0, 2.0, L)
    assert abs(p - expected) < 0.25


@pytest.mark.parametrize("cls", [MatrixSolver, NumerovSolver, FD5Solver, FGHSolver])
def test_coulombic_potentials_converge_as_h2(cls):
    p, e = order(cls, coulomb(1.0, 1.0), -0.5, 30.0, 2.0)
    assert 1.7 < p < 2.3 and e[-1] < 3e-3


def test_cornell_reference_all_methods():
    for cls, tol in [(MatrixSolver, 2e-4), (NumerovSolver, 1e-3), (FD5Solver, 1e-3),
                     (FGHSolver, 1e-3)]:
        E = cls(N=200, rmax=20.0).solve(CORNELL_V1).energies[0]
        assert abs(E - CORNELL_REF_1S) < tol, cls.__name__


# ── Published tables ──────────────────────────────────────────────────────────

@pytest.mark.parametrize("N,paper", [(30, [3.0496, 3.6366, 4.0391]),
                                     (50, [3.0448, 3.6433, 4.0540]),
                                     (100, [3.0429, 3.6462, 4.0603])])
def test_ali_yasser_2015_table2_V1(N, paper):
    res = (PipeSchrod.from_preset("AliYasser2015_V1") >> Grid(N=N, rmax=20.0)
           >> Solve("Matrix")).result
    assert np.allclose(res.bound_energies[:3], paper, atol=6e-5)


@pytest.mark.parametrize("L,S,J,k,paper", [(0, 1, 1, 0, 3.0955), (0, 0, 0, 0, 2.9881),
                                           (0, 1, 1, 1, 3.6652), (0, 0, 0, 1, 3.6171),
                                           (1, 1, 2, 0, 3.5054), (2, 1, 3, 0, 3.7809)])
def test_yasser_2020_table14_V2_matrix(L, S, J, k, paper):
    res = (PipeSchrod.from_preset("AliYasser2015_V2", L=L, S=S, J=J) >> Grid(N=200, rmax=20.0)
           >> Solve("Matrix")).result
    assert abs(res.bound_energies[k] - paper) < 6e-5


def test_matrix_and_numerov_agree_for_p_and_d_waves():
    # arXiv:2010.07436 Table 14 lists Numerov 1P = 3.9926 vs Matrix 3.5054;
    # a correct Numerov agrees with the Matrix method to < 1 MeV.
    for L, J in [(1, 2), (2, 3)]:
        p = (PipeSchrod.from_preset("AliYasser2015_V2", L=L, S=1, J=J) >> Grid(N=200)
             >> Solve("Matrix", "Numerov"))
        assert abs(p["Matrix"].bound_energies[0] - p["Numerov"].bound_energies[0]) < 1e-3


def test_eejp2020_s_waves_and_corrected_p_waves():
    s = {(0, 0): [3.017, 3.637, 4.047, 4.388], (1, 1): [3.113, 3.678, 4.076, 4.411]}
    for (S, J), paper in s.items():
        res = (PipeSchrod.from_preset("Yasser2020_V3", L=0, S=S, J=J) >> Grid(N=200)
               >> Solve("Matrix")).result
        assert np.allclose(res.bound_energies[:4], paper, atol=6e-4)
    # first-order spin-orbit + tensor (BGS), see PAPERS_CROSSCHECK.md §3
    expected = {(1, 0): 3.4409, (1, 1): 3.5099, (1, 2): 3.5508, (0, 1): 3.5175}
    for (S, J), E in expected.items():
        res = (PipeSchrod.from_preset("Yasser2020_V3", L=1, S=S, J=J) >> Grid(N=200)
               >> Solve("Matrix")).result
        assert abs(res.bound_energies[0] - E) < 2e-4, (S, J)


def test_jmp2014_bottomonium_numerov_masses_and_rms():
    rows = [(1, 1, 9.458, 1.0998), (0, 0, 9.393, 1.01356)]
    for S, J, E, rms in rows:
        res = (PipeSchrod.from_preset("Yasser2014_bottomonium", L=0, S=S, J=J) >> Grid(N=200)
               >> Solve("Numerov")).result
        assert abs(res.bound_energies[0] - E) < 6e-4
        assert abs(res.rms_radius(0) - rms) < 2e-3          # GeV⁻¹ (labelled fm in paper)
        assert abs(res.beta(0) - np.sqrt(1.5) / rms) < 2e-3


def test_eejp2023_V3_s_and_p_waves():
    res = (PipeSchrod.from_preset("Hapareer2023_VIII", L=0, S=1, J=1) >> Grid(N=200)
           >> Solve("Matrix")).result
    assert np.allclose(res.bound_energies[:4], [9.4510, 10.0110, 10.3380, 10.6000], atol=1e-3)
    paper = {(1, 0): 9.8760, (1, 1): 9.9090, (1, 2): 9.9320, (0, 1): 9.9230}
    for (S, J), E in paper.items():
        r = (PipeSchrod.from_preset("Hapareer2023_VIII", L=1, S=S, J=J) >> Grid(N=200)
             >> Solve("Matrix")).result
        assert abs(r.bound_energies[0] - E) < 7e-3, (S, J)


def test_all_presets_build_and_solve():
    for name in PRESETS:
        res = (PipeSchrod.from_preset(name) >> Grid(N=200) >> Solve("Matrix")).result
        assert res.n_bound >= 3


# ── Spin-dependent terms ──────────────────────────────────────────────────────

def test_spin_operators():
    assert spin_spin_operator(1) == 0.25 and spin_spin_operator(0) == -0.75
    assert spin_orbit_operator(1, 1, 0) == -2 and spin_orbit_operator(1, 1, 2) == 1
    assert np.isclose(tensor_operator(1, 1, 0), -1 / 3)
    assert np.isclose(tensor_operator(1, 1, 1), 1 / 6)
    assert np.isclose(tensor_operator(1, 1, 2), -1 / 30)
    assert np.isclose(tensor_operator(2, 1, 1), -1 / 6)
    assert tensor_operator(1, 0, 1) == 0.0 and tensor_operator(0, 1, 1) == 0.0


def test_type3_perturbation_has_mass_factor_and_no_singlet_tensor():
    r = np.array([0.5, 1.0, 2.0])
    V = cornell(0.5317, 0.1497, m1=M_C, m2=M_C, L=1, S=1, J=2, pot_type=3)
    expect = ((2 * 0.5317 / r**3 - 0.1497 / (2 * r)) * 1
              + 4 * 0.5317 * (-1 / 30) / r**3) / M_C**2
    assert np.allclose(V.perturbation(r), expect)
    assert cornell(0.5317, 0.1497, L=1, S=0, J=1, pot_type=3).perturbation is None
    # zeroth-order potential of type 3 == type 2
    V2 = cornell(0.5317, 0.1497, m1=M_C, m2=M_C, L=1, S=1, J=2, pot_type=2)
    assert np.allclose(V(r), V2(r))


def test_type3_is_bounded_and_grid_stable():
    Es = [(PipeSchrod(L=1, S=1, J=0) >> Cornell(pot_type=3) >> Grid(N=N) >> Solve("Matrix"))
          .result.bound_energies[0] for N in (200, 400, 800)]
    assert min(Es) > 3.3 and np.ptp(Es) < 2e-3


def test_nonperturbative_type3_warns():
    with pytest.warns(RuntimeWarning):
        cornell(L=1, S=1, J=0, pot_type=3, perturbative=False)


# ── Salpeter ──────────────────────────────────────────────────────────────────

def test_salpeter_centrifugal_inside_square_root():
    N, rmax, L = 300, 20.0, 1
    r, _ = _grid(N, rmax)
    P2 = _sine_dvr_p2(N, rmax, 0.0) + np.diag(L * (L + 1) / r**2)
    k2, U = np.linalg.eigh(P2)
    T = (U * (2 * np.sqrt(M_C**2 + np.clip(k2, 0, None)))) @ U.T
    ref = np.linalg.eigvalsh(T + np.diag(CORNELL_V1(r)))[0]
    E = SalpeterSolver(N=N, rmax=rmax, L=L).solve(CORNELL_V1).energies[0]
    assert abs(E - ref) < 1e-9
    assert E < MatrixSolver(N=N, rmax=rmax, L=L).solve(CORNELL_V1).energies[0]


def test_salpeter_psi_at_origin_is_undefined():
    res = SalpeterSolver(N=200).solve(CORNELL_V1)
    with pytest.warns(RuntimeWarning):
        assert np.isnan(res.psi_at_origin(0))


def test_salpeter_warns_above_herbst_bound():
    with pytest.warns(RuntimeWarning):
        SalpeterSolver(N=50).solve(cornell(alpha=1.0, b=0.15))


# ── Observables, bound states, API ────────────────────────────────────────────

def test_psi_at_origin_coulomb_and_cornell():
    res = MatrixSolver(N=800, rmax=30.0, m1=2.0, m2=2.0).solve(coulomb(1.0, 1.0))
    assert abs(res.psi_at_origin(0) - 4.0) < 0.05                 # |R_1S(0)|² = 4
    fine = MatrixSolver(N=3200).solve(CORNELL_V1).psi_at_origin(0)
    assert abs(MatrixSolver(N=200).solve(CORNELL_V1).psi_at_origin(0) - fine) < 0.01 * fine


@pytest.mark.parametrize("step,n_true", [(Coulomb(), 0), (WoodsSaxon(), 0), (Morse(), 1)])
def test_bound_state_counts(step, n_true):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = (PipeSchrod() >> step >> Grid() >> Solve("Matrix")).result
    assert res.n_bound == n_true


def test_box_converged_states_only():
    res = (PipeSchrod() >> Cornell() >> Grid(N=200, rmax=20.0) >> Solve("Matrix")).result
    big = (PipeSchrod() >> Cornell() >> Grid(N=300, rmax=30.0) >> Solve("Matrix")).result
    n = res.n_bound
    assert np.allclose(res.bound_energies, big.energies[:n], atol=1e-4)


def test_quantum_number_validation():
    for L, S, J in [(0, 1, 0), (1, 2, 1), (0, 0, 1), (-1, 0, 0)]:
        with pytest.raises(ValueError):
            PipeSchrod(L=L, S=S, J=J)


def test_sign_convention_consistent_across_methods():
    p = PipeSchrod() >> Cornell() >> Grid() >> Solve("all")
    for res in p.results.values():
        assert res.bound_psi[0][5] > 0


def test_harmonic_mass_defaults_to_reduced_mass():
    res = (PipeSchrod(m1=1.0) >> Harmonic(omega=1.0) >> Grid(N=200, rmax=10.0)
           >> Solve("FGH")).result
    assert np.allclose(res.bound_energies[:3] - res.threshold, [1.5, 3.5, 5.5], atol=1e-8)


def test_plot_levels_in_potential_frame():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pipeschrod.plotter import SchrodPlotter
    res = (PipeSchrod() >> Cornell() >> Grid() >> Solve("Matrix")).result
    _, ax = SchrodPlotter(res).potential_and_levels(n_levels=1)
    assert np.isclose(ax.get_lines()[1].get_ydata()[0], res.bound_energies[0] - res.threshold)
    _, (_, ax2) = SchrodPlotter(res).parameter_sensitivity(param="b", values=np.array([0.1, 0.2]))
    assert len(ax2.get_lines()[0].get_xdata()) == 2
    plt.close("all")
