"""Generate the figures of the PipeSchrod article (docs/article/*.png).

Run from anywhere:  MPLBACKEND=Agg python docs/article/make_figures.py
"""
import os, shutil, sys, warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
warnings.filterwarnings("ignore")
from pipeschrod import PipeSchrod
from pipeschrod.steps import Cornell, Grid, Solve
from pipeschrod.plotter import SchrodPlotter, BG, GRID, AX, TEXT, PAL, MC, _dark
from pipeschrod.solvers import (MatrixSolver, NumerovSolver, FD5Solver, FGHSolver,
                                _second_difference, _numerov_p2, _sine_dvr_p2)
from pipeschrod.potentials import cornell, harmonic

OUT = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUT, exist_ok=True)
DPI = 130
LEG = dict(facecolor="#111b2b", edgecolor=GRID, labelcolor=TEXT)
m = 1.4495
V = cornell(0.5317, 0.1497, m1=m, m2=m)
REF = 3.042330

if len(sys.argv) > 1:  # fig2_pipeline.png is a static diagram kept in the repo
    shutil.copy(sys.argv[1], f"{OUT}/fig2_pipeline.png")

# ── Fig 1: potential and levels ──────────────────────────────────────────────
res = (PipeSchrod() >> Cornell() >> Grid(N=200, rmax=20.0) >> Solve("Matrix")).result
fig, ax = SchrodPlotter(res).potential_and_levels(n_levels=4, r_cut=12)
ax.set_title("Cornell potential and the first four S-wave levels (Matrix, N = 200)",
             color=TEXT, fontsize=11, fontweight="bold")
fig.savefig(f"{OUT}/fig1_potential.png", dpi=DPI, bbox_inches="tight", facecolor=BG)
plt.close("all")

# ── Fig 3: kinetic-operator rows ─────────────────────────────────────────────
N, h = 200, 0.1
n = N - 1
rows = {
    "Matrix (3-point)": -_second_difference(n, h)[100],
    "FD5 (5-point)": None,
    "Numerov (−B⁻¹A)": _numerov_p2(n, h)[100],
    "FGH (sine basis)": _sine_dvr_p2(N, 20.0, 0.0)[100],
}
fd5 = np.zeros(n); fd5[98:103] = np.array([1, -16, 30, -16, 1]) / 12.0 / h**2
rows["FD5 (5-point)"] = fd5
ks = np.arange(-6, 7)
fig, ax = plt.subplots(figsize=(10, 4.6)); fig.patch.set_facecolor(BG)
w = 0.2
for j, (lab, row) in enumerate(rows.items()):
    vals = row[100 + ks] * h**2
    ax.bar(ks + (j - 1.5) * w, vals, width=w, label=lab,
           color=[MC["Matrix"], MC["FD5"], MC["Numerov"], MC["FGH"]][j], alpha=0.9)
ax.set_yscale("symlog", linthresh=0.05)
ax.set_xticks(ks)
_dark(ax, "One row of the kinetic matrix p² (units of 1/h²)",
      "offset j − i", "p²_ij · h²  (symlog)")
ax.axhline(0, color=AX, lw=0.8)
ax.legend(fontsize=9, ncol=2, **LEG)
fig.tight_layout()
fig.savefig(f"{OUT}/fig3_kinetic.png", dpi=DPI, bbox_inches="tight", facecolor=BG)
plt.close("all")

# ── Fig 4: convergence ───────────────────────────────────────────────────────
Ns = np.array([50, 100, 200, 400, 800])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8)); fig.patch.set_facecolor(BG)
for cls in (MatrixSolver, NumerovSolver, FD5Solver, FGHSolver):
    name = cls.__name__.replace("Solver", "")
    e_ho = [abs(cls(N=k, rmax=10.0, m1=2.0, m2=2.0).solve(harmonic(1, 1)).energies[0] - 5.5)
            for k in Ns]
    e_ho = np.maximum(e_ho, 1e-15)
    e_co = [abs(cls(N=k).solve(V).energies[0] - REF) * 1e3 for k in Ns]
    a1.loglog(Ns, e_ho, "o-", color=MC[name], lw=2, ms=5, label=name)
    a2.loglog(Ns, e_co, "o-", color=MC[name], lw=2, ms=5, label=name)
rich = [abs((4 * MatrixSolver(N=2 * k).solve(V).energies[0]
             - MatrixSolver(N=k).solve(V).energies[0]) / 3 - REF) * 1e3 for k in Ns[:3]]
a2.loglog(Ns[:3], rich, "s--", color=TEXT, lw=1.6, ms=5, label="Matrix + Richardson (N, 2N)")
a2.loglog(Ns, 0.3 * 0.153 * (Ns / 200.0) ** -2, ":", color=AX, lw=1.4, label="slope h² ∝ N⁻²")
_dark(a1, "3D harmonic oscillator, L = 0 (smooth)", "grid intervals N  (rmax = 10)", "|E − E_exact|  (GeV)")
_dark(a2, "Charmonium Cornell 1S (Coulombic)", "grid intervals N  (rmax = 20 GeV⁻¹)", "|E − E_ref|  (MeV)")
for a in (a1, a2):
    a.set_xticks(Ns); a.set_xticklabels([str(k) for k in Ns]); a.minorticks_off()
a1.legend(fontsize=9, **LEG); a2.legend(fontsize=9, **LEG)
fig.tight_layout()
fig.savefig(f"{OUT}/fig4_convergence.png", dpi=DPI, bbox_inches="tight", facecolor=BG)
plt.close("all")

# ── Fig 5: wavefunctions ─────────────────────────────────────────────────────
p = PipeSchrod() >> Cornell() >> Grid(N=200, rmax=20.0) >> Solve("all")
r = p["Matrix"]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8)); fig.patch.set_facecolor(BG)
mask = r.r <= 14
for i in range(4):
    a1.plot(r.r[mask], r.bound_psi[i][mask], color=PAL[i], lw=2.1,
            label=f"{r.state_label(i)}  {r.bound_energies[i]:.4f} GeV")
a1.axhline(0, color=AX, lw=0.8, ls="--")
_dark(a1, "Charmonium S-wave functions u(r)  [Matrix]", "r  (GeV⁻¹)", "u(r)")
a1.legend(fontsize=9, **LEG)
for k, res_k in p.results.items():
    mk = res_k.r <= 10
    a2.plot(res_k.r[mk], res_k.bound_psi[0][mk], color=MC[k], lw=2.0,
            ls="--" if k == "Salpeter" else "-", label=f"{k}  {res_k.bound_energies[0]:.4f} GeV")
_dark(a2, "1S from every solver (Salpeter dashed)", "r  (GeV⁻¹)", "u(r)")
a2.legend(fontsize=9, **LEG)
fig.tight_layout()
fig.savefig(f"{OUT}/fig5_wavefunctions.png", dpi=DPI, bbox_inches="tight", facecolor=BG)
plt.close("all")

# ── Fig 6: spin multiplets vs PDG ────────────────────────────────────────────
def levels(preset, states):
    out = {}
    for lab, (L, S, J) in states.items():
        out[lab] = (PipeSchrod.from_preset(preset, L=L, S=S, J=J) >> Grid(N=200)
                    >> Solve("Matrix")).result.bound_energies[0]
    return out
cc = levels("Yasser2020_V3", {r"$\eta_c$": (0, 0, 0), r"$J/\psi$": (0, 1, 1), r"$\chi_{c0}$": (1, 1, 0),
                               r"$\chi_{c1}$": (1, 1, 1), r"$h_c$": (1, 0, 1), r"$\chi_{c2}$": (1, 1, 2)})
bb = levels("Hapareer2023_VIII", {r"$\eta_b$": (0, 0, 0), r"$\Upsilon(1S)$": (0, 1, 1), r"$\chi_{b0}$": (1, 1, 0),
                                  r"$\chi_{b1}$": (1, 1, 1), r"$h_b$": (1, 0, 1), r"$\chi_{b2}$": (1, 1, 2)})
pdg_cc = dict(zip(cc, [2.9841, 3.0969, 3.4147, 3.5107, 3.5254, 3.5562]))
pdg_bb = dict(zip(bb, [9.3987, 9.4604, 9.8594, 9.8928, 9.8993, 9.9122]))
fig, axes = plt.subplots(1, 2, figsize=(13, 5)); fig.patch.set_facecolor(BG)
for ax, model, pdg, title in [(axes[0], cc, pdg_cc, "Charmonium — preset Yasser2020_V3"),
                              (axes[1], bb, pdg_bb, "Bottomonium — preset Hapareer2023_VIII")]:
    for x, lab in enumerate(model):
        ax.hlines(model[lab], x - 0.35, x + 0.35, color=PAL[0], lw=3,
                  label="PipeSchrod (first-order spin shifts)" if x == 0 else None)
        ax.hlines(pdg[lab], x - 0.35, x + 0.35, color=PAL[3], lw=2, ls="--",
                  label="PDG" if x == 0 else None)
        ax.text(x, max(model[lab], pdg[lab]) + 0.012,
                f"{(model[lab] - pdg[lab]) * 1e3:+.0f} MeV", ha="center", color=TEXT, fontsize=8)
    ax.set_xticks(range(len(model))); ax.set_xticklabels(list(model), color=TEXT, fontsize=12)
    _dark(ax, title, "", "mass  (GeV)")
    ax.legend(fontsize=9, loc="lower right", **LEG)
fig.tight_layout()
fig.savefig(f"{OUT}/fig6_multiplets.png", dpi=DPI, bbox_inches="tight", facecolor=BG)
plt.close("all")
print("figures written:", sorted(os.listdir(OUT)))
for k in cc: print(k, round(cc[k], 4), pdg_cc[k])
for k in bb: print(k, round(bb[k], 4), pdg_bb[k])
