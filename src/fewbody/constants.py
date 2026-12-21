"""Physical constants, the paper's parameters, and the numerical grid.

Units throughout: energies in MeV, lengths in fm.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

HBARC: float = 197.3269804          # hbar * c in MeV fm (CODATA)
M_N: float = 938.918                # nucleon mass in MeV: average of proton and neutron
HBAR2_OVER_M: float = HBARC**2 / M_N  # hbar^2 / m_N in MeV fm^2  (about 41.47)


def _default_notes() -> dict[str, str]:
    """Which PaperParams values are stated in the paper, and which are inferred or our choice."""
    return {
        "M_N, HBAR2_OVER_M": "INFERRED. The paper only states '1/(2m) ~ 40 fm^-1' (footnote 6); "
                             "we use the average nucleon mass and CODATA hbar*c.",
        "Grid N, R": "OUR CHOICE. Numerical grid of the finite-difference solver, "
                     "checked by the convergence study in Section 5.",
        "a2_paper_approx_fm": "STATED, but rounded: 'a2 ~ 10 fm' (Fig. 3, p. 7).",
        "dimer_size_paper_fm": "STATED: footnote 6, p. 3 (wave function drops to 1/2).",
        "rdim_over_rint_paper": "STATED: p. 3; the paper's exact definition of r_int is not given.",
        "a22_over_a2_universal": "STATED: p. 9, quoted from Ref. [42], for 2 <~ zeta1 <~ 6.",
    }


# Technique: dataclasses — one frozen, labelled object holds every parameter taken from the
# paper, so nothing is a 'magic number' scattered through the code.
@dataclass(frozen=True)
class PaperParams:
    """Parameters taken from arXiv:2411.00386 (page / equation in the comments)."""

    B2_MeV: float = 0.5                              # dimer binding energy, eq. (A3)
    B2_paper_fm_inv: float = 0.0025                  # the same B2 in fm^-1 as printed, eq. (A3)
    lambdas_paper: tuple[float, ...] = (6.0, 8.0, 10.0)  # cutoffs of Tables I-II, fm^-2
    lambda_window: tuple[float, float] = (4.0, 10.0)  # '4 fm^-2 <~ lambda <~ 10 fm^-2', p. 3
    a2_paper_approx_fm: float = 10.0                 # 'a2 ~ 10 fm', Fig. 3, p. 7
    dimer_size_paper_fm: float = 4.4                 # footnote 6, p. 3
    rdim_over_rint_paper: float = 50.0               # 'r_dim / r_int ~ 50', p. 3
    a22_over_a2_universal: float = 0.6               # 'a22/a2 ~ 0.6', p. 9
    zeta_universal_window: tuple[float, float] = (2.0, 6.0)  # '2 B2 <~ B3 <~ 6 B2', p. 9
    notes: dict[str, str] = field(default_factory=_default_notes, compare=False)


@dataclass(frozen=True)
class Grid:
    """Uniform radial grid r_i = i*h, i = 1..N, on (0, R]; r = 0 is excluded because u(0) = 0."""

    N: int = 32000
    R: float = 80.0

    @property
    def h(self) -> float:
        """Grid spacing in fm."""
        return self.R / self.N

    @property
    def r(self) -> np.ndarray:
        """Grid points in fm (N values, from h to R)."""
        return self.h * np.arange(1, self.N + 1)


def B2_fm_inv(B2_MeV: float) -> float:
    """Convert an energy from MeV to the paper's units fm^-1 (divide by hbar*c)."""
    return B2_MeV / HBARC
