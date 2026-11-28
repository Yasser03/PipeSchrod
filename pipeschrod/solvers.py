"""
solvers.py  —  Matrix-based radial Schrödinger / spinless-Salpeter solvers.

Convention: eigenvalue E = total meson mass (rest masses + kinetic + V).
E − (m1+m2) is the non-relativistic eigenvalue ε.

Grid (as in Ali & Yasser, arXiv:1502.06569; Yasser et al., arXiv:2010.07436)
------------------------------------------------------------------------------
    d   = (rmax − r0) / N                 N = number of grid intervals
    r_i = r0 + i·d ,   i = 1 … N−1        (N−1 interior points)

u(r) = 0 is imposed exactly at the walls r0 (default 0) and rmax.

Methods and observed accuracy of eigenvalues
--------------------------------------------
Matrix   — 3-point finite difference (tridiagonal).            O(h²)
Numerov  — matrix Numerov, H = −(1/2μ)B⁻¹A + V                 O(h⁴) for potentials
           (Pillai, Goglio & Walker 2012; Yasser et al.)        regular at r=0 with L=0,
                                                                O(h³) for L ≥ 1
FD5      — 5-point finite difference with ghost-point           O(h⁴) for regular
           boundary correction (pentadiagonal)                  potentials
FGH      — Fourier grid Hamiltonian in the sine (box) basis     spectral for smooth,
           (Colbert & Miller, JCP 96, 1982 (1992), Eq. A6)       regular potentials
Salpeter — spinless Salpeter, T = √(m1²+p²) + √(m2²+p²) with    algebraic
           p² = p_r² + L(L+1)/r² in the FGH (sine) basis

For potentials with a 1/r term (Coulomb, Cornell) the regular solution
u = r − μκr² + … has a kink in u'' when continued through r = 0, so every
uniform-grid method above converges as O(h²).  Richardson extrapolation
(E(h/2)·4 − E(h))/3 restores O(h⁴) for those.

Spin-dependent terms supplied by a potential as ``V_fn.perturbation`` are
added in first-order perturbation theory, ΔEₙ = ⟨uₙ|V₁|uₙ⟩.
"""

from __future__ import annotations

import time
import warnings
from typing import Callable

import numpy as np
from scipy.linalg import eigh

from .result import SchrodResult


# ── Shared utilities ──────────────────────────────────────────────────────────

def _grid(N: int, rmax: float, r0: float = 0.0):
    """Interior points of N intervals on [r0, rmax] (walls at r0 and rmax)."""
    d = (rmax - r0) / N
    return r0 + d * np.arange(1, N), d


def _cen(r: np.ndarray, L: int, mu: float) -> np.ndarray:
    return L * (L + 1) / (2.0 * mu * r**2)


def _second_difference(n: int, h: float) -> np.ndarray:
    """A = tridiag(1, −2, 1) / h²  (Dirichlet walls)."""
    return (np.diag(np.full(n - 1, 1.0), -1) - 2.0 * np.eye(n)
            + np.diag(np.full(n - 1, 1.0), 1)) / h**2


def _numerov_p2(n: int, h: float) -> np.ndarray:
    """p² = −B⁻¹A with B = tridiag(1, 10, 1)/12 (A and B commute → symmetric)."""
    A = _second_difference(n, h)
    B = (np.diag(np.full(n - 1, 1.0), -1) + 10.0 * np.eye(n)
         + np.diag(np.full(n - 1, 1.0), 1)) / 12.0
    P2 = -np.linalg.solve(B, A)
    return 0.5 * (P2 + P2.T)


def _sine_dvr_p2(N: int, rmax: float, r0: float) -> np.ndarray:
    """
    p² = −d²/dr² in the sine (particle-in-a-box) DVR on [r0, rmax] with N
    intervals (Colbert & Miller 1992, Eq. A6).  Its eigenvalues are exactly
    (kπ/(rmax − r0))², k = 1 … N−1.
    """
    i = np.arange(1, N)
    I, J = np.meshgrid(i, i, indexing="ij")
    with np.errstate(divide="ignore", invalid="ignore"):
        off = (-1.0) ** (I - J) * (1.0 / np.sin(np.pi * (I - J) / (2 * N)) ** 2
                                   - 1.0 / np.sin(np.pi * (I + J) / (2 * N)) ** 2)
    diag = (2.0 * N**2 + 1.0) / 3.0 - 1.0 / np.sin(np.pi * i / N) ** 2
    P2 = np.where(I == J, 0.0, off)
    P2[np.diag_indices_from(P2)] = diag
    return P2 * np.pi**2 / (2.0 * (rmax - r0) ** 2)


def _pack(method, solver, r, h, E, P, V, V_fn, t0):
    """Normalise, fix signs, apply first-order shifts, build a SchrodResult."""
    P = np.array(P, dtype=float, copy=True)
    P /= np.sqrt(np.sum(P**2, axis=0) * h)              # ∫ u² dr = 1

    # sign convention: first significant lobe positive  (u'(r0) > 0)
    amax = np.max(np.abs(P), axis=0)
    first = np.argmax(np.abs(P) > 1e-3 * amax, axis=0)
    signs = np.sign(P[first, np.arange(P.shape[1])])
    signs[signs == 0] = 1.0
    P *= signs

    # first-order shifts ΔEₙ = ⟨uₙ|V₁|uₙ⟩.  States keep the order (and
    # labels) of their unperturbed energies: perturbation theory identifies
    # each level with its zeroth-order state, and is meaningless for the
    # high-lying box states, whose ⟨1/r³⟩ can be huge.
    shifts = None
    pert = getattr(V_fn, "perturbation", None)
    if callable(pert):
        shifts = h * (P**2).T @ pert(r)
        E = E + shifts

    mu = solver.m1 * solver.m2 / (solver.m1 + solver.m2)
    dVdr_fn = getattr(V_fn, "dVdr", None)
    dVdr = dVdr_fn(r) if callable(dVdr_fn) else np.gradient(V, r)

    return SchrodResult(
        method       = method,
        r            = r,
        energies     = E,
        psi          = P.T,
        potential    = V,
        V_eff        = V + _cen(r, solver.L, mu),
        L=solver.L, S=solver.S, J=solver.J,
        m1=solver.m1, m2=solver.m2,
        N=solver.N, rmax=solver.rmax, r0=solver.r0,
        pot_name     = getattr(V_fn, "__name__", "unknown"),
        params       = dict(getattr(V_fn, "params", {})),
        cpu_time     = time.perf_counter() - t0,
        confining    = bool(getattr(V_fn, "confining", False)),
        V_inf        = float(getattr(V_fn, "V_inf", V[-1])),
        energy_shifts= shifts,
        dVdr         = dVdr,
        leak_tol     = solver.leak_tol,
    )


class _RadialSolver:
    """Common set-up; subclasses provide the kinetic matrix."""

    method = "base"

    def __init__(self, N=200, rmax=20.0, r0=0.0,
                 m1=1.4495, m2=1.4495, L=0, S=1, J=1, leak_tol=1e-3):
        if int(N) != N or N < 6:
            raise ValueError(f"N (number of grid intervals) must be an integer ≥ 6, got {N!r}.")
        if not (0.0 <= r0 < rmax):
            raise ValueError(f"Need 0 ≤ r0 < rmax, got r0={r0!r}, rmax={rmax!r}.")
        if m1 <= 0 or m2 <= 0:
            raise ValueError("Masses must be positive.")
        self.N = int(N); self.rmax = float(rmax); self.r0 = float(r0)
        self.m1 = m1; self.m2 = m2; self.L = L; self.S = S; self.J = J
        self.leak_tol = leak_tol

    @property
    def mu(self) -> float:
        return self.m1 * self.m2 / (self.m1 + self.m2)

    def _kinetic(self, r: np.ndarray, h: float) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError

    def _hamiltonian(self, r, h, V):
        H = self._kinetic(r, h) + np.diag(V + _cen(r, self.L, self.mu))
        H[np.diag_indices_from(H)] += self.m1 + self.m2
        return H

    def solve(self, V_fn: Callable) -> SchrodResult:
        t0 = time.perf_counter()
        r, h = _grid(self.N, self.rmax, self.r0)
        V = np.asarray(V_fn(r), dtype=float)
        E, P = eigh(self._hamiltonian(r, h, V))
        return _pack(self.method, self, r, h, E, P, V, V_fn, t0)


# ═══════════════════════════════════════════════════════════════════════════════

class MatrixSolver(_RadialSolver):
    """
    Matrix method: 3-point finite difference (Ali & Yasser 2015, Eq. 11).

        H_ii      = (m1+m2) + 1/(μh²) + V_eff(rᵢ)
        H_{i,i±1} = −1/(2μh²)

    Eigenvalue error O(h²) for every potential.
    """
    method = "Matrix"

    def _kinetic(self, r, h):
        return -_second_difference(len(r), h) / (2.0 * self.mu)


class NumerovSolver(_RadialSolver):
    """
    Matrix Numerov method: H = (m1+m2) − (1/2μ)·B⁻¹A + diag(V_eff), with
    A = tridiag(1,−2,1)/h², B = tridiag(1,10,1)/12.

    The Numerov step has a local error O(h⁶), giving eigenvalues O(h⁴) when
    (V − E)u → 0 at r = 0.  Truncating B drops u''(0)/12, which is non-zero
    for 1/r potentials (→ O(h²)) and for L ≥ 1 (→ O(h³)).
    """
    method = "Numerov"

    def _kinetic(self, r, h):
        return _numerov_p2(len(r), h) / (2.0 * self.mu)


class FD5Solver(_RadialSolver):
    """
    5-point finite difference, (−1, 16, −30, 16, −1)/(12h²), O(h⁴) truncation.

    The stencil reaches one ghost point beyond each wall.  It is set from
    the regular solution's parity: u₋₁ = (−1)^{L+1}·u₁ at r0 = 0
    (u ∝ r^{L+1}f(r²)), and u₋₁ = −u₁ at a hard wall (r0 > 0) and at rmax.
    Without this correction (zero ghost values) the eigenvalues converge
    only as O(h) for S-waves.
    """
    method = "FD5"

    def _kinetic(self, r, h):
        n = len(r)
        f = 1.0 / (2.0 * self.mu * h * h)
        T = (np.diag(np.full(n, 30.0 / 12.0))
             + np.diag(np.full(n - 1, -16.0 / 12.0), 1)
             + np.diag(np.full(n - 1, -16.0 / 12.0), -1)
             + np.diag(np.full(n - 2, 1.0 / 12.0), 2)
             + np.diag(np.full(n - 2, 1.0 / 12.0), -2)) * f
        s_left = (-1.0) ** (self.L + 1) if self.r0 == 0.0 else -1.0
        T[0, 0] += s_left * f / 12.0
        T[-1, -1] += -1.0 * f / 12.0
        return T


class FGHSolver(_RadialSolver):
    """
    Fourier grid Hamiltonian in the sine (box) basis: the kinetic operator
    is exact for the N−1 box eigenfunctions sin(kπ(r−r0)/(rmax−r0)), which
    build in u = 0 at both walls (Colbert & Miller 1992, Eq. A6; the
    Dirichlet form of Marston & Balint-Kurti 1989).

    Dense matrix.  Converges spectrally for smooth potentials whose regular
    solution continues smoothly through r = 0 (e.g. the harmonic oscillator
    with L = 0); O(h²) for 1/r potentials.
    """
    method = "FGH"

    def _kinetic(self, r, h):
        return _sine_dvr_p2(self.N, self.rmax, self.r0) / (2.0 * self.mu)


class SalpeterSolver(_RadialSolver):
    """
    Spinless Salpeter equation (an extension beyond the published papers):

        H = √(m1² + p²) + √(m2² + p²) + V(r),   p² = p_r² + L(L+1)/r²

    p² is built in the FGH sine basis (exact free dispersion (kπ/(rmax−r0))²)
    with the centrifugal term *inside* the square root, diagonalised, and
    the relativistic kinetic energy is formed as U·diag(√(m1²+k²)+√(m2²+k²))·Uᵀ.

    The Hamiltonian is bounded below only for a Coulomb strength
    4α/3 ≤ 4/π (Herbst 1977), i.e. α ≤ 3/π for Cornell.  The S-wave
    wavefunction of a Coulombic Salpeter problem is singular at r = 0, so
    |R(0)|² is not defined for these results.
    """
    method = "Salpeter"

    def solve(self, V_fn: Callable) -> SchrodResult:
        alpha = getattr(V_fn, "params", {}).get("alpha")
        if alpha is not None and 4.0 * alpha / 3.0 > 4.0 / np.pi:
            warnings.warn(f"Spinless Salpeter with Coulomb strength 4α/3 = {4*alpha/3:.3f} "
                          f"> 4/π is unbounded below; results are grid artefacts.",
                          RuntimeWarning, stacklevel=2)
        return super().solve(V_fn)

    def _hamiltonian(self, r, h, V):
        P2 = _sine_dvr_p2(self.N, self.rmax, self.r0) + np.diag(self.L * (self.L + 1) / r**2)
        k2, U = eigh(P2)
        k2 = np.clip(k2, 0.0, None)
        Tk = np.sqrt(self.m1**2 + k2) + np.sqrt(self.m2**2 + k2)
        return (U * Tk) @ U.T + np.diag(V)
