"""Rayleigh-Ritz variational method in a Gaussian basis (stretch exercise).

Basis functions for the radial wave function u(r) = r psi(r):

    u_i(r) = r exp(-alpha_i r^2),   alpha_i > 0 (widths in fm^-2).

They are not orthogonal, so we solve the *generalized* eigenproblem H x = E S x.
All matrix elements follow from the Gaussian moments (s > 0):

    I0(s) = int_0^inf exp(-s r^2) dr        = sqrt(pi) / (2 s^{1/2})
    I2(s) = int_0^inf r^2 exp(-s r^2) dr    = sqrt(pi) / (4 s^{3/2})
    I4(s) = int_0^inf r^4 exp(-s r^2) dr    = 3 sqrt(pi) / (8 s^{5/2})

With s = alpha_i + alpha_j:

* Overlap:   S_ij = int u_i u_j dr = I2(s).
* Kinetic:   T_ij = (hbar^2/m) int u_i' u_j' dr  (integration by parts; u(0) = 0).
             u_i' = (1 - 2 alpha_i r^2) exp(-alpha_i r^2), so
             int u_i' u_j' dr = I0 - 2 s I2 + 4 alpha_i alpha_j I4 = 3 sqrt(pi) alpha_i alpha_j / (2 s^{5/2}).
* Potential: V_ij = c int r^2 exp(-(s + lam) r^2) dr = c I2(s + lam).

This is a small version of what the paper does for 2, 3 and 4 bodies (Appendix C), where the
widths are chosen by a genetic algorithm.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

from .constants import HBAR2_OVER_M


def _pair_sums(widths: np.ndarray) -> np.ndarray:
    """Matrix s_ij = alpha_i + alpha_j."""
    widths = np.asarray(widths, dtype=float)
    return widths[:, None] + widths[None, :]


def overlap_matrix(widths: np.ndarray) -> np.ndarray:
    """S_ij = sqrt(pi) / (4 s^{3/2}), s = alpha_i + alpha_j (fm^3... per unit normalisation)."""
    s = _pair_sums(widths)
    return np.sqrt(np.pi) / (4.0 * s**1.5)


def kinetic_matrix(widths: np.ndarray) -> np.ndarray:
    """T_ij = (hbar^2/m) * 3 sqrt(pi) alpha_i alpha_j / (2 s^{5/2})  (MeV x overlap units)."""
    widths = np.asarray(widths, dtype=float)
    s = _pair_sums(widths)
    return HBAR2_OVER_M * 3.0 * np.sqrt(np.pi) * np.outer(widths, widths) / (2.0 * s**2.5)


def potential_matrix(widths: np.ndarray, c: float, lam: float) -> np.ndarray:
    """V_ij = c sqrt(pi) / (4 (s + lam)^{3/2}) for the potential c exp(-lam r^2)."""
    s = _pair_sums(widths)
    return c * np.sqrt(np.pi) / (4.0 * (s + lam) ** 1.5)


def variational_ground_state(widths: np.ndarray, c: float, lam: float) -> float:
    """Lowest eigenvalue (MeV) of H x = E S x in the Gaussian basis.

    By the Rayleigh-Ritz principle this is an upper bound on the exact ground-state energy.
    """
    H = kinetic_matrix(widths) + potential_matrix(widths, c, lam)
    S = overlap_matrix(widths)
    # Generalized symmetric eigenproblem: the basis is not orthogonal, so S appears on the right.
    energies = eigh(H, S, eigvals_only=True, subset_by_index=[0, 0])
    return float(energies[0])


def overlap_condition_number(widths: np.ndarray) -> float:
    """Condition number of S (largest / smallest eigenvalue).

    A huge value means two basis functions are nearly identical: the basis is almost
    linearly dependent and the eigenproblem loses accuracy (round-off is amplified).
    """
    return float(np.linalg.cond(overlap_matrix(widths)))


def geometric_widths(n: int, alpha_min: float = 1e-3, alpha_max: float = 30.0) -> np.ndarray:
    """n widths spaced evenly on a log scale between alpha_min and alpha_max (fm^-2)."""
    return np.geomspace(alpha_min, alpha_max, n)
