"""
result.py  —  SchrodResult data container.

Stores every output of a solver call and exposes derived properties
(bound states, node counts, radii, |R(0)|², …).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np


@dataclass
class SchrodResult:
    """
    Container for a single PipeSchrod solver output.

    Core arrays
    -----------
    r          : interior grid points [GeV⁻¹],  shape (n,)  with n = N−1
    energies   : all eigenvalues [GeV] (total masses), ordered by the
                 zeroth-order energy (first-order spin shifts included)
    psi        : normalised u(r), one row per eigenvalue, shape (n, n);
                 sign convention u'(r0) > 0
    potential  : V(r) on the grid (zeroth-order potential)
    V_eff      : V(r) + L(L+1)/(2μr²)  (non-relativistic effective potential)

    Bound states
    ------------
    A state is bound if (i) E < m1+m2+V(∞) (always true for confining
    potentials) and (ii) its wavefunction is converged in the box: the
    probability in the outer 10 % of [r0, rmax] is below ``leak_tol``
    (default 1e-3, i.e. a box-induced energy error of order 0.1 MeV for
    charmonium).  States failing (ii) are box artefacts or need a larger rmax.
    """

    method    : str
    r         : np.ndarray
    energies  : np.ndarray
    psi       : np.ndarray
    potential : np.ndarray
    V_eff     : np.ndarray
    L         : int   = 0
    S         : int   = 1
    J         : int   = 1
    m1        : float = 1.4495
    m2        : float = 1.4495
    N         : int   = 200
    rmax      : float = 20.0
    pot_name  : str   = "unknown"
    params    : dict  = field(default_factory=dict)
    cpu_time  : float = 0.0
    r0        : float = 0.0
    confining : bool  = False
    V_inf     : float = 0.0
    leak_tol  : float = 1e-3
    energy_shifts : Optional[np.ndarray] = None
    dVdr      : Optional[np.ndarray] = None

    # ── Auto-computed fields ──────────────────────────────────────────────────

    mu        : float = field(init=False)
    threshold : float = field(init=False)
    h         : float = field(init=False)
    edge_probability : np.ndarray = field(init=False, repr=False)
    _bound    : np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self.mu        = self.m1 * self.m2 / (self.m1 + self.m2)
        self.threshold = self.m1 + self.m2
        self.h         = float(self.r[1] - self.r[0])
        outer = self.r > self.r0 + 0.9 * (self.rmax - self.r0)
        self.edge_probability = np.sum(self.psi[:, outer] ** 2, axis=1) * self.h
        self._bound = np.flatnonzero((self.energies < self.continuum_threshold)
                                     & (self.edge_probability < self.leak_tol))

    # ── Bound-state detection ─────────────────────────────────────────────────

    @property
    def continuum_threshold(self) -> float:
        """m1 + m2 + V(∞); +∞ for confining potentials."""
        return np.inf if self.confining else self.threshold + self.V_inf

    @property
    def open_threshold(self) -> float:
        """Deprecated alias of :attr:`continuum_threshold`."""
        return self.continuum_threshold

    @property
    def bound_indices(self) -> List[int]:
        return self._bound.tolist()

    @property
    def bound_energies(self) -> np.ndarray:
        return self.energies[self._bound]

    @property
    def binding_energies_mev(self) -> np.ndarray:
        """ε = E − (m1+m2) in MeV (a binding energy only if V(∞) = 0)."""
        return (self.bound_energies - self.threshold) * 1000.0

    @property
    def bound_psi(self) -> np.ndarray:
        return self.psi[self._bound]

    @property
    def bound_prob(self) -> np.ndarray:
        return self.bound_psi ** 2

    @property
    def bound_shifts(self) -> Optional[np.ndarray]:
        """First-order spin-orbit + tensor shifts of the bound states [GeV]."""
        return None if self.energy_shifts is None else self.energy_shifts[self._bound]

    @property
    def n_bound(self) -> int:
        return int(self._bound.size)

    # ── Spectroscopic helpers ─────────────────────────────────────────────────

    @property
    def L_label(self) -> str:
        return "SPDFGHIK"[self.L] if self.L < 8 else f"L{self.L}"

    def state_label(self, n: int) -> str:
        return f"{n+1}{self.L_label}"

    def spectroscopic_label(self, n: int) -> str:
        """n ²ˢ⁺¹L_J, e.g. 1³P₂ written as '1^3P_2'."""
        return f"{n+1}^{2*self.S+1}{self.L_label}_{self.J}"

    # ── Derived observables ───────────────────────────────────────────────────

    def node_count(self, n: int) -> int:
        u = self.bound_psi[n]
        u = u[np.abs(u) > 1e-8 * np.abs(u).max()]
        return int(np.sum((u[:-1] * u[1:]) < 0))

    def mean_radius(self, n: int) -> float:
        """⟨r⟩ [GeV⁻¹]."""
        u2 = self.bound_psi[n] ** 2
        return float(np.sum(self.r * u2) * self.h)

    def rms_radius(self, n: int) -> float:
        """√⟨r²⟩ [GeV⁻¹]  (multiply by 0.19733 for fm)."""
        u2 = self.bound_psi[n] ** 2
        return float(np.sqrt(np.sum(self.r**2 * u2) * self.h))

    def beta(self, n: int) -> float:
        """
        Momentum-width coefficient β = √(2(n−1) + L + 3/2) / r_rms [GeV]
        (harmonic-oscillator matching, as used for ³P₀ decay calculations;
        Yasser et al., J. Mod. Phys. 5, 1938 (2014), Eq. 11).
        """
        return float(np.sqrt(2 * n + self.L + 1.5) / self.rms_radius(n))

    def psi_at_origin(self, n: int) -> float:
        """
        |R(0)|² [GeV³] of the n-th bound S-wave state, from the identity
        |R(0)|² = 2μ⟨dV/dr⟩ (trapezoidal quadrature from r = 0).
        Note: |ψ(0)|² = |R(0)|²/4π.  Returns 0 for L > 0 and NaN for the
        spinless Salpeter, whose Coulombic S-waves are singular at r = 0.
        """
        if self.L > 0:
            return 0.0
        if self.method == "Salpeter":
            warnings.warn("|R(0)|² is not defined for spinless-Salpeter states with a "
                          "Coulomb term (the S-wave is singular at r = 0).",
                          RuntimeWarning, stacklevel=2)
            return float("nan")
        u2 = self.bound_psi[n] ** 2
        f = u2 * (self.dVdr if self.dVdr is not None else np.gradient(self.potential, self.r))
        integral = np.sum(f) * self.h
        if self.r0 == 0.0:
            integral += 0.5 * f[0] * self.h        # [0, r₁] segment, f(0) ≈ f(r₁)
        return float(2.0 * self.mu * integral)

    # ── Export helpers ────────────────────────────────────────────────────────

    def summary_dict(self) -> dict:
        rows = []
        for n in range(self.n_bound):
            row = {
                "n"          : n + 1,
                "State"      : self.state_label(n),
                "E_GeV"      : round(float(self.bound_energies[n]), 6),
                "E_MeV"      : round(float(self.bound_energies[n]) * 1000, 3),
                "BE_MeV"     : round(float(self.binding_energies_mev[n]), 3),
                "Nodes"      : self.node_count(n),
                "mean_r"     : round(self.mean_radius(n), 4),
                "rms_r"      : round(self.rms_radius(n), 4),
                "beta"       : round(self.beta(n), 4),
            }
            if self.energy_shifts is not None:
                row["dE_spin_MeV"] = round(float(self.bound_shifts[n]) * 1000, 3)
            rows.append(row)
        return {
            "method"   : self.method,
            "potential": self.pot_name,
            "params"   : {k: (v if not isinstance(v, (np.floating,)) else float(v))
                          for k, v in self.params.items()},
            "grid"     : {"N": self.N, "r0": self.r0, "rmax": self.rmax,
                          "h": round(self.h, 6)},
            "physics"  : {"m1": self.m1, "m2": self.m2, "mu": round(self.mu, 6),
                          "L": self.L, "S": self.S, "J": self.J,
                          "m1_plus_m2": round(self.threshold, 6),
                          "continuum_threshold": (None if self.confining
                                                  else round(self.continuum_threshold, 6))},
            "cpu_s"    : round(self.cpu_time, 4),
            "states"   : rows,
        }

    def __repr__(self) -> str:
        E1 = f"{self.bound_energies[0]:.5f}" if self.n_bound else "—"
        return (f"SchrodResult(method={self.method!r}, "
                f"n_bound={self.n_bound}, E1={E1} GeV, "
                f"cpu={self.cpu_time*1000:.1f}ms)")
