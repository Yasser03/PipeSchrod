"""
╔══════════════════════════════════════════════════════════════════════╗
║                    P I P E S C H R O D                              ║
║   Quantum Bound-State Solver — Pipe-Chained Matrix Methods           ║
║                                                                      ║
║   Methods : Matrix · Numerov · FD5 · FGH · Salpeter                 ║
║   Syntax  : system >> potential >> grid >> solve >> plot             ║
║   Author  : A. M. Yasser (Yasser Mustafa)                            ║
╚══════════════════════════════════════════════════════════════════════╝

Minimal usage
-------------
    from pipeschrod import PipeSchrod
    from pipeschrod.steps import Cornell, Grid, Solve, Plot, Export

    (
        PipeSchrod(m1=1.4495, m2=1.4495)
        >> Cornell(alpha=0.5317, b=0.1497)
        >> Grid(N=200, rmax=20.0)
        >> Solve("Matrix")
        >> Plot("dashboard")
        >> Export("csv", path="charmonium.csv")
    )
"""

from .core      import PipeSchrod
from .steps     import (Cornell, Harmonic, Coulomb, WoodsSaxon, Morse,
                         Grid, Solve, Compare, Plot, Export, Summary)
from .potentials import (cornell, harmonic, coulomb, woods_saxon, morse,
                         spin_spin_operator, spin_orbit_operator, tensor_operator)
from .solvers   import (MatrixSolver, NumerovSolver, FD5Solver, FGHSolver,
                         SalpeterSolver)
from .presets   import PRESETS
from .result    import SchrodResult
from .plotter   import SchrodPlotter
from .reporter  import SchrodReporter

__version__ = "1.2.0"
__author__  = "A. M. Yasser (Yasser Mustafa)"

__all__ = [
    # ── Core pipe object ──────────────────────────────────────────────
    "PipeSchrod",
    # ── Pipe steps  (used with >>) ────────────────────────────────────
    "Cornell", "Harmonic", "Coulomb", "WoodsSaxon", "Morse",
    "Grid", "Solve", "Compare", "Plot", "Export", "Summary",
    # ── Functional potential builders ─────────────────────────────────
    "cornell", "harmonic", "coulomb", "woods_saxon", "morse",
    "spin_spin_operator", "spin_orbit_operator", "tensor_operator",
    # ── Published parameter sets ───────────────────────────────────────
    "PRESETS",
    # ── Solver classes (direct / advanced use) ─────────────────────────
    "MatrixSolver", "NumerovSolver", "FD5Solver", "FGHSolver", "SalpeterSolver",
    # ── Result / output objects ────────────────────────────────────────
    "SchrodResult", "SchrodPlotter", "SchrodReporter",
]
