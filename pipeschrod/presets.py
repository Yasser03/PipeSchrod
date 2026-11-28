"""
presets.py  —  Published, self-consistent Cornell-model parameter sets.

Each preset reproduces the published table it comes from (see
docs/PAPERS_CROSSCHECK.md and tests/test_physics.py).  Masses and
parameters are in GeV / GeV².

Usage
-----
    from pipeschrod import PipeSchrod
    from pipeschrod.steps import Grid, Solve

    pipe = (PipeSchrod.from_preset("Yasser2020_V3", L=1, S=1, J=2)
            >> Grid(N=200, rmax=20.0) >> Solve("Matrix"))

    # or only the potential, on a pipe whose masses you set yourself
    from pipeschrod.steps import Cornell
    PipeSchrod(m1=1.4619, m2=1.4619) >> Cornell.from_preset("Yasser2020_V3")
"""

from __future__ import annotations

PRESETS: dict[str, dict] = {
    # ── Charmonium ────────────────────────────────────────────────────────────
    "AliYasser2015_V1": dict(
        system="charmonium", m=1.4495, alpha=0.5317, b=0.1497, sigma=None,
        pot_type=1,
        reference="M. S. Ali, A. M. Yasser, arXiv:1502.06569 (2015), "
                  "potential V1; Quant. Phys. Lett. 5, 7 (2016)"),
    "AliYasser2015_V2": dict(
        system="charmonium", m=1.4399, alpha=0.4827, b=0.1488, sigma=1.2819,
        pot_type=2,
        reference="M. S. Ali, A. M. Yasser, arXiv:1502.06569 (2015), potential V2; "
                  "A. M. Yasser et al., arXiv:2010.07436 (2020), potential V2"),
    "Yasser2020_V3": dict(
        system="charmonium", m=1.4619, alpha=0.4942, b=0.1446, sigma=1.1412,
        pot_type=3,
        reference="A. M. Yasser, G. S. Hassan, S. K. Elshamndy, M. S. Ali, "
                  "arXiv:2010.07436 (2020), potential V3; T. A. Nahool et al., "
                  "East Eur. J. Phys. 3, 31 (2020)"),
    # ── Bottomonium ───────────────────────────────────────────────────────────
    "Yasser2014_bottomonium": dict(
        system="bottomonium", m=4.8097, alpha=0.4036, b=0.1624, sigma=2.4948,
        pot_type=3,
        reference="A. M. Yasser, G. S. Hassan, T. A. Nahool, J. Mod. Phys. 5, "
                  "1938 (2014), doi:10.4236/jmp.2014.517188"),
    "Hapareer2023_VI": dict(
        system="bottomonium", m=4.7836, alpha=0.3811, b=0.1625, sigma=None,
        pot_type=1,
        reference="M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, East Eur. "
                  "J. Phys. 2, 348 (2023), potential V_I"),
    "Hapareer2023_VII": dict(
        system="bottomonium", m=4.7916, alpha=0.3981, b=0.1671, sigma=2.8241,
        pot_type=2,
        reference="M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, East Eur. "
                  "J. Phys. 2, 348 (2023), potential V_II"),
    "Hapareer2023_VIII": dict(
        system="bottomonium", m=4.8087, alpha=0.4040, b=0.1620, sigma=2.2927,
        pot_type=3,
        reference="M. I. Hapareer, M. Allosh, G. S. Hassan, A. M. Yasser, East Eur. "
                  "J. Phys. 2, 348 (2023), potential V_III"),
}


def get_preset(name: str) -> dict:
    """Return a copy of a preset, with a helpful error for unknown names."""
    try:
        return dict(PRESETS[name])
    except KeyError:
        raise KeyError(f"Unknown preset {name!r}. Available: {sorted(PRESETS)}") from None
