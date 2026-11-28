"""
PipeSchrod  —  Charmonium Spectroscopy Demo
============================================
Shows every >> chain pattern: single solver, all solvers,
comparison, figures, and data export.

Run:
    python examples/charmonium_demo.py
"""

import sys, os

if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")

from pipeschrod import PipeSchrod
from pipeschrod.steps import (Cornell, Grid, Solve,
                               Compare, Summary, Plot, Export)

OUT = "./pipeschrod_output"
os.makedirs(OUT, exist_ok=True)

print()
print("╔══════════════════════════════════════════════════════╗")
print("║            PipeSchrod  —  Charmonium Demo            ║")
print("║            A. M. Yasser  ·  pipeschrod 1.2           ║")
print("╚══════════════════════════════════════════════════════╝")
print()

# ── 1. Base pipe (reused across all demos) ────────────────────────────────────
base = (
    PipeSchrod(m1=1.4495, m2=1.4495, L=0, S=1, J=1)
    >> Cornell(alpha=0.5317, b=0.1497)
    >> Grid(N=200, rmax=20.0)
)

print("Base pipe:", base)

# ── 2. Single FGH solve + summary + dashboard ─────────────────────────────────
print("\n── Single FGH solve ──────────────────────────────────────────────────")
fgh_pipe = (
    base
    >> Solve("FGH")
    >> Summary(n_states=6)
)

# ── 3. Run all four solvers in one chain ──────────────────────────────────────
print("\n── All four solvers ──────────────────────────────────────────────────")
all_pipe = (
    base
    >> Solve("all")
    >> Compare(n_states=6)
)

# ── 4. Generate all figures ───────────────────────────────────────────────────
print("\n── Generating figures ────────────────────────────────────────────────")
(
    fgh_pipe
    >> Plot("dashboard",     save=OUT, show=False)
    >> Plot("wavefunctions", save=OUT, show=False)
    >> Plot("densities",     save=OUT, show=False)
    >> Plot("potential",     save=OUT, show=False)
    >> Plot("spectrum",      save=OUT, show=False)
)

(
    all_pipe
    >> Plot("compare_wf",  save=OUT, show=False)
    >> Plot("compare_E",   save=OUT, show=False)
    >> Plot("convergence", save=OUT, show=False)
    >> Plot("sensitivity", save=OUT, show=False)
)

# ── 5. Export data ────────────────────────────────────────────────────────────
print("\n── Exporting data ────────────────────────────────────────────────────")
(
    fgh_pipe
    >> Export("csv",  path=f"{OUT}/fgh_charmonium.csv")
    >> Export("json", path=f"{OUT}/fgh_charmonium.json")
)
(
    all_pipe
    >> Export("csv_compare", path=f"{OUT}/comparison_all_methods.csv")
)

# ── 6. Bottomonium in one chain ───────────────────────────────────────────────
print("\n── Bottomonium (Υ, bb̄) — preset Hapareer2023_VIII ───────────────────")
(
    PipeSchrod.from_preset("Hapareer2023_VIII")
    >> Grid(N=200, rmax=20.0)
    >> Solve("Matrix", "Salpeter")
    >> Compare(n_states=4)
    >> Plot("dashboard", save=OUT, show=False)
    >> Export("csv", path=f"{OUT}/bottomonium.csv")
)

# ── 7. Hyperfine splitting (Cornell type 2, preset AliYasser2015_V2) ─────────
print("\n── Charmonium hyperfine splitting (type 2) ──────────────────────────")
for S, J, name in [(1, 1, "J/psi  (1^3S_1)"), (0, 0, "eta_c  (1^1S_0)")]:
    r = (PipeSchrod.from_preset("AliYasser2015_V2", L=0, S=S, J=J)
         >> Grid(N=200, rmax=20.0) >> Solve("Matrix")).result
    print(f"  {name}: {r.bound_energies[0]:.4f} GeV")

# ── 8. P-wave multiplet (Cornell type 3, preset Yasser2020_V3) ────────────────
print("\n── Charmonium 1P multiplet: spin-orbit + tensor as first-order shifts ─")
for S, J, name in [(1, 0, "chi_c0"), (1, 1, "chi_c1"), (0, 1, "h_c   "), (1, 2, "chi_c2")]:
    r = (PipeSchrod.from_preset("Yasser2020_V3", L=1, S=S, J=J)
         >> Grid(N=200, rmax=20.0) >> Solve("Matrix")).result
    shift = 0.0 if r.bound_shifts is None else r.bound_shifts[0] * 1000
    print(f"  {name}: {r.bound_energies[0]:.4f} GeV   (spin shift {shift:+6.1f} MeV)")

# ── 9. Access results directly ───────────────────────────────────────────────
print("\n── Direct result access ─────────────────────────────────────────────")
pipe    = base >> Solve("Matrix")
result  = pipe.result                  # primary SchrodResult
print(f"  pipe.result        : {result}")
print(f"  E1 (GeV)           : {result.bound_energies[0]:.6f}")
print(f"  E - (m1+m2) (MeV)  : {result.binding_energies_mev[0]:.3f}")
print(f"  Mean radius 1S     : {result.mean_radius(0):.4f} GeV⁻¹")
print(f"  RMS  radius 1S     : {result.rms_radius(0):.4f} GeV⁻¹")
print(f"  Node count  1S     : {result.node_count(0)}")
print(f"  beta 1S            : {result.beta(0):.4f} GeV")
print(f"  |R(0)|^2 1S        : {result.psi_at_origin(0):.4f} GeV^3")

multi   = base >> Solve("Matrix", "FGH", "Salpeter")
matrix  = multi["Matrix"]              # access by name
salpeter= multi["Salpeter"]
print(f"\n  Matrix  E1 = {matrix.bound_energies[0]:.5f} GeV")
print(f"  Salpeter E1 = {salpeter.bound_energies[0]:.5f} GeV")
delta   = (matrix.bound_energies[0] - salpeter.bound_energies[0]) * 1000
print(f"  Relativistic shift = {delta:.1f} MeV")

print()
print("╔══════════════════════════════════════════════════════╗")
print(f"║  All outputs written to: {OUT:<28}║")
print("╚══════════════════════════════════════════════════════╝")
print()
