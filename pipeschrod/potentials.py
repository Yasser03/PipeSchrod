"""
potentials.py  —  Potential energy functions.

All potentials accept a numpy array r (GeV⁻¹) and return V(r) in GeV
(natural units, ħ = c = 1).  Each builder returns a callable compatible
with every PipeSchrod solver, carrying these attributes:

    params        dict of the parameters used
    confining     True if V(r) → ∞ as r → ∞ (every eigenstate is bound)
    V_inf         asymptotic value V(∞) for non-confining potentials
    dVdr          callable r → dV/dr (used for |R(0)|² = 2μ⟨dV/dr⟩)
    perturbation  None, or a callable r → V₁(r) that the solvers add in
                  first-order perturbation theory: ΔEₙ = ⟨uₙ|V₁|uₙ⟩
"""

from __future__ import annotations

import warnings
from typing import Callable

import numpy as np

PotFn = Callable[[np.ndarray], np.ndarray]


# ═══════════════════════════════════════════════════════════════════════════════
#  Spin operators  (diagonal in the |J, L, S⟩ basis)
# ═══════════════════════════════════════════════════════════════════════════════

def spin_spin_operator(S: int) -> float:
    """⟨S₁·S₂⟩ = ½S(S+1) − ¾  for two spin-½ constituents."""
    return 0.5 * S * (S + 1) - 0.75


def spin_orbit_operator(L: int, S: int, J: int) -> float:
    """⟨L·S⟩ = ½[J(J+1) − L(L+1) − S(S+1)]."""
    return 0.5 * (J * (J + 1) - L * (L + 1) - S * (S + 1))


def tensor_operator(L: int, S: int, J: int) -> float:
    """
    ⟨T⟩ = ⟨S₁₂⟩/12, non-zero only for spin-triplet states with L > 0
    (Barnes, Godfrey & Swanson, PRD 72, 054026 (2005); Yasser et al.,
    arXiv:2010.07436, §2):

        J = L+1 :  −L / (6(2L+3))
        J = L   :  +1/6
        J = L−1 :  −(L+1) / (6(2L−1))
    """
    if S != 1 or L == 0:
        return 0.0
    if J == L + 1:
        return -L / (6.0 * (2 * L + 3))
    if J == L:
        return 1.0 / 6.0
    if J == L - 1:
        return -(L + 1) / (6.0 * (2 * L - 1))
    raise ValueError(f"J={J} is not allowed for L={L}, S={S}.")


def _attach(fn, name, params, *, confining=False, V_inf=0.0,
            dVdr=None, perturbation=None):
    fn.__name__ = name
    fn.params = params
    fn.confining = confining
    fn.V_inf = V_inf
    fn.dVdr = dVdr
    fn.perturbation = perturbation
    return fn


# ═══════════════════════════════════════════════════════════════════════════════
#  Cornell potential
# ═══════════════════════════════════════════════════════════════════════════════

def cornell(alpha:        float = 0.5317,
            b:            float = 0.1497,
            C:            float = 0.0,
            m1:           float = 1.4495,
            m2:           float = 1.4495,
            L:            int   = 0,
            S:            int   = 1,
            J:            int   = 1,
            pot_type:     int   = 1,
            sigma:        float = 1.1412,
            perturbative: bool  = True) -> PotFn:
    """
    Cornell (funnel) potential  V(r) = −4α/3r + b·r + C.

    Types
    -----
    1 : Coulomb + linear.
    2 : type 1 + Gaussian-smeared hyperfine term, kept in the zeroth-order
        Hamiltonian:  32πα/(9m₁m₂) · (σ/√π)³ e^{−σ²r²} · ⟨S₁·S₂⟩.
    3 : type 2 + spin-orbit and tensor terms
            V₁(r) = 1/(m₁m₂) · [ (2α/r³ − b/2r)⟨L·S⟩ + (4α/r³)⟨T⟩ ],
        added as first-order mass shifts (as in arXiv:2010.07436 and
        East Eur. J. Phys. 3, 31 (2020)).  The attractive 1/r³ terms make
        H unbounded below if they are put into H itself; pass
        ``perturbative=False`` only to reproduce such calculations, and
        never trust ³P₀/³P₁ results from it.

    The spin-orbit and tensor forms are the equal-mass (quarkonium) ones.
    Default α, b (and m₁ = m₂ = 1.4495 GeV in PipeSchrod) are potential V1
    of Ali & Yasser, arXiv:1502.06569; σ = 1.1412 GeV is from potential V3
    of arXiv:2010.07436.  For a published, self-consistent parameter set
    use ``pipeschrod.presets``.
    """
    if pot_type not in (1, 2, 3):
        raise ValueError(f"pot_type must be 1, 2 or 3, got {pot_type!r}.")
    if pot_type == 3 and not np.isclose(m1, m2):
        warnings.warn("Cornell pot_type=3 uses the equal-mass spin-orbit and tensor "
                      "forms; for m1 != m2 the L·S1 / L·S2 structure is not included.",
                      UserWarning, stacklevel=2)

    ss = spin_spin_operator(S)
    hf = 32.0 * alpha * np.pi / (9.0 * m1 * m2) * ss
    LS = spin_orbit_operator(L, S, J)
    T = tensor_operator(L, S, J)
    has_sd = pot_type >= 3 and L > 0 and (LS != 0.0 or T != 0.0)

    def _gauss(r):
        return (sigma / np.sqrt(np.pi)) ** 3 * np.exp(-(sigma * r) ** 2)

    def _V1(r):
        r = np.asarray(r, dtype=float)
        return ((2.0 * alpha / r**3 - b / (2.0 * r)) * LS
                + (4.0 * alpha / r**3) * T) / (m1 * m2)

    def _V0(r):
        r = np.asarray(r, dtype=float)
        V = -4.0 * alpha / (3.0 * r) + b * r + C
        if pot_type >= 2:
            V = V + hf * _gauss(r)
        return V

    def _dV0(r):
        r = np.asarray(r, dtype=float)
        d = 4.0 * alpha / (3.0 * r**2) + b
        if pot_type >= 2:
            d = d - 2.0 * sigma**2 * r * hf * _gauss(r)
        return d

    if has_sd and not perturbative:
        warnings.warn("Cornell pot_type=3 with perturbative=False puts attractive "
                      "1/r³ terms into H: the Hamiltonian is unbounded below and "
                      "results depend on the grid (³P₀, ³P₁ collapse).",
                      RuntimeWarning, stacklevel=2)

        def _V(r):
            return _V0(r) + _V1(r)
        pert = None
    else:
        _V = _V0
        pert = _V1 if has_sd else None

    params = dict(alpha=alpha, b=b, C=C, m1=m1, m2=m2, L=L, S=S, J=J,
                  pot_type=pot_type, sigma=sigma, perturbative=perturbative)
    return _attach(_V, f"cornell_type{pot_type}", params,
                   confining=b > 0, V_inf=(np.inf if b > 0 else C),
                   dVdr=_dV0, perturbation=pert)


# ═══════════════════════════════════════════════════════════════════════════════
#  Other potentials
# ═══════════════════════════════════════════════════════════════════════════════

def harmonic(omega: float = 1.0, mass: float = 1.0) -> PotFn:
    """
    V(r) = ½·mass·ω²·r²  — exactly solvable benchmark.

    With ``mass`` equal to the reduced mass μ, the radial (3D) levels are
    E − (m₁+m₂) = ω(2n + L + 3/2).
    """
    def _V(r):
        return 0.5 * mass * omega**2 * np.asarray(r, dtype=float)**2

    def _dV(r):
        return mass * omega**2 * np.asarray(r, dtype=float)

    return _attach(_V, "harmonic", dict(omega=omega, mass=mass),
                   confining=True, V_inf=np.inf, dVdr=_dV)


def coulomb(Z: float = 1.0, alpha_em: float = 1 / 137.036) -> PotFn:
    """V(r) = −Z·α_em / r  — hydrogen-like Coulomb (Bohr radius 1/(μZα_em))."""
    k = Z * alpha_em

    def _V(r):
        return -k / np.asarray(r, dtype=float)

    def _dV(r):
        return k / np.asarray(r, dtype=float)**2

    return _attach(_V, "coulomb", dict(Z=Z, alpha_em=alpha_em),
                   confining=False, V_inf=0.0, dVdr=_dV)


def woods_saxon(V0: float = 0.05, R: float = 5.0, a: float = 0.6) -> PotFn:
    """V(r) = −V₀ / (1 + exp((r−R)/a))  — nuclear shell model."""
    def _V(r):
        return -V0 / (1.0 + np.exp((np.asarray(r, dtype=float) - R) / a))

    def _dV(r):
        e = np.exp((np.asarray(r, dtype=float) - R) / a)
        return V0 / a * e / (1.0 + e) ** 2

    return _attach(_V, "woods_saxon", dict(V0=V0, R=R, a=a),
                   confining=False, V_inf=0.0, dVdr=_dV)


def morse(De: float = 0.3, re: float = 2.0, a: float = 0.5) -> PotFn:
    """V(r) = Dₑ·(1 − exp(−a(r−rₑ)))² − Dₑ  — molecular vibrations (V(∞) = 0)."""
    def _V(r):
        x = np.asarray(r, dtype=float)
        return De * (1.0 - np.exp(-a * (x - re))) ** 2 - De

    def _dV(r):
        e = np.exp(-a * (np.asarray(r, dtype=float) - re))
        return 2.0 * De * a * (1.0 - e) * e

    return _attach(_V, "morse", dict(De=De, re=re, a=a),
                   confining=False, V_inf=0.0, dVdr=_dV)
