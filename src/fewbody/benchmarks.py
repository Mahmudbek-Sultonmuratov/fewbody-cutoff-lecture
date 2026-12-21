"""Finite square well, V(r) = -V0 for r < R0 and 0 outside: a problem with exact answers.

Used to test the numerical solvers in :mod:`fewbody.twobody` against analytic results.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from .constants import HBAR2_OVER_M


def square_well_potential(r: np.ndarray | float, V0: float, R0: float) -> np.ndarray | float:
    """-V0 inside r < R0, zero outside (MeV)."""
    return np.where(np.asarray(r) < R0, -V0, 0.0)


def square_well_K0R0(V0: float, R0: float) -> float:
    """Dimensionless well strength K0 R0, with K0 = sqrt(V0 / (hbar^2/m))."""
    return float(np.sqrt(V0 / HBAR2_OVER_M) * R0)


def square_well_n_bound(V0: float, R0: float) -> int:
    """Number of S-wave bound states: the number of times K0 R0 passes pi/2, 3pi/2, ..."""
    return int(np.floor(square_well_K0R0(V0, R0) / np.pi + 0.5))


def square_well_binding_energy(V0: float, R0: float) -> float:
    """Exact binding energy B > 0 (MeV) of the deepest S-wave state.

    Matching u = sin(K r) inside to exp(-kappa r) outside at r = R0 gives
    K cot(K R0) = -kappa, with K = sqrt((V0 - B)/(hbar^2/m)), kappa = sqrt(B/(hbar^2/m)).
    We solve the equivalent K cos(K R0) + kappa sin(K R0) = 0, which has no poles.
    Requires exactly one bound state (pi/2 < K0 R0 < 3 pi/2).
    """
    if square_well_n_bound(V0, R0) != 1:
        raise ValueError("Choose V0, R0 with exactly one bound state (pi/2 < K0 R0 < 3 pi/2).")

    def matching(B: float) -> float:
        """Zero when the inside and outside wave functions join smoothly at R0."""
        K = np.sqrt((V0 - B) / HBAR2_OVER_M)
        kap = np.sqrt(B / HBAR2_OVER_M)
        return K * np.cos(K * R0) + kap * np.sin(K * R0)

    return float(brentq(matching, 1e-12 * V0, V0 * (1 - 1e-12), xtol=1e-14))


def square_well_scattering_length(V0: float, R0: float) -> float:
    """Exact scattering length a = R0 - tan(K0 R0) / K0 (fm)."""
    K0 = np.sqrt(V0 / HBAR2_OVER_M)
    return float(R0 - np.tan(K0 * R0) / K0)


def square_well_on_grid(r: np.ndarray, h: float, V0: float, R0: float) -> np.ndarray:
    """Square well averaged over each grid cell [r_i - h/2, r_i + h/2] (MeV).

    Sampling a discontinuous potential at points makes finite differences converge only
    like h (the jump is effectively misplaced by up to h/2). Averaging over the cell puts the
    jump in the right place on average and restores the usual h^2 convergence.
    """
    fraction_inside = np.clip((R0 - (r - h / 2)) / h, 0.0, 1.0)
    return -V0 * fraction_inside
