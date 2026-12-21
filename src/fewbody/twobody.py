"""Two-body problem: bound states, renormalization, scattering length, phase shifts.

Radial S-wave equation for the relative motion of two nucleons (reduced mass m/2),
with u(r) = r * psi(r):

    -(hbar^2/m) u''(r) + V(r) u(r) = E u(r),   u(0) = 0,

and the paper's regulated contact interaction (eq. A1) V(r) = c * exp(-lam r^2).
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

from .constants import HBAR2_OVER_M, Grid

PotentialFn = Callable[[np.ndarray | float], np.ndarray | float]


# --------------------------------------------------------------------------- potential
def gaussian_potential(r: np.ndarray | float, c: float, lam: float) -> np.ndarray | float:
    """Gaussian-regulated contact potential c * exp(-lam r^2) in MeV (r in fm, lam in fm^-2)."""
    # Technique: NumPy vectorisation — evaluates V on all grid points at once, no Python loop.
    return c * np.exp(-lam * np.asarray(r) ** 2)


def fwhm(lam: float) -> float:
    """Full width at half maximum of exp(-lam r^2): the paper's 'range' (footnote 6), in fm."""
    return 2.0 * np.sqrt(np.log(2.0) / lam)


# --------------------------------------------------------------------------- bound states
def bound_states(V: np.ndarray, grid: Grid, n_states: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Lowest eigenstates of the finite-difference radial Hamiltonian.

    Second derivative: u''(r_i) ~ (u_{i+1} - 2 u_i + u_{i-1}) / h^2, with u = 0 at r = 0 and
    just beyond r = R. This gives a tridiagonal matrix:
    diagonal 2 (hbar^2/m)/h^2 + V_i, off-diagonal -(hbar^2/m)/h^2.

    Parameters
    ----------
    V : potential on the grid points ``grid.r`` (MeV).
    grid : the radial grid.
    n_states : how many of the lowest states to return.

    Returns
    -------
    energies : shape (n_states,), in MeV, ascending.
    u : shape (grid.N, n_states); column j is state j, normalised so that sum(u^2) h = 1.
    """
    t = HBAR2_OVER_M / grid.h**2
    diagonal = 2.0 * t + V
    off_diagonal = np.full(grid.N - 1, -t)
    # Technique: tridiagonal eigensolver — the FD matrix has only 3 diagonals, so we use a solver
    # made for that structure, and ask only for the lowest few eigenvalues (fast for N = 8000).
    energies, u = eigh_tridiagonal(diagonal, off_diagonal, select="i",
                                   select_range=(0, n_states - 1))
    u = u / np.sqrt(np.sum(u**2, axis=0) * grid.h)
    u = u * np.sign(u[np.argmax(np.abs(u), axis=0), np.arange(n_states)])  # make the peak positive
    return energies, u


def gaussian_bound_states(c: float, lam: float, grid: Grid,
                          n_states: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """:func:`bound_states` for the Gaussian potential c * exp(-lam r^2)."""
    return bound_states(gaussian_potential(grid.r, c, lam), grid, n_states)


def ground_state_energy(c: float, lam: float, grid: Grid) -> float:
    """Lowest energy (MeV) of the Gaussian potential on the grid."""
    energies, _ = gaussian_bound_states(c, lam, grid, n_states=1)
    return float(energies[0])


def fit_c(lam: float, B2: float, grid: Grid) -> float:
    """Renormalize: find the strength c(lam) for which the ground state has E0 = -B2.

    Uses Brent's root finder on f(c) = E0(c) + B2 inside the bracket c in [-140 lam, -90 lam]
    (one bound state throughout this bracket for lam = 4..20 fm^-2). Afterwards it checks
    that there is exactly one bound state, as the paper requires.
    """
    def mismatch(c: float) -> float:
        """Zero exactly when the ground-state energy equals -B2."""
        return ground_state_energy(c, lam, grid) + B2

    # Technique: root finding (brentq) — renormalization means 'tune c until B2 comes out right';
    # Brent's method is guaranteed to converge once the bracket contains a sign change.
    c = brentq(mismatch, -140.0 * lam, -90.0 * lam, xtol=1e-12, rtol=1e-14)
    energies, _ = gaussian_bound_states(c, lam, grid, n_states=2)
    if energies[1] <= 0.0:
        raise RuntimeError(f"lam={lam}: c={c:.3f} gives a second bound state "
                           f"(E1={energies[1]:.4f} MeV); expected exactly one.")
    return float(c)


# --------------------------------------------------------------------------- scattering
def solve_radial_ode(V: PotentialFn, E: float, r_max: float,
                     r_eval: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integrate u'' = (V(r) - E) u / (hbar^2/m) from r = 0 to r_max with u(0) = 0, u'(0) = 1.

    Returns (r, u, u') at the points ``r_eval`` (or the solver's own points if None).
    """
    def rhs(r: float, y: np.ndarray) -> list[float]:
        """First-order system: y = (u, u'), returns (u', u'')."""
        u, du = y
        return [du, (V(r) - E) * u / HBAR2_OVER_M]

    # Technique: ODE integration (solve_ivp) — scattering states are not normalisable, so instead
    # of diagonalising we integrate outwards and read the phase off the free solution outside V.
    sol = solve_ivp(rhs, (0.0, r_max), [0.0, 1.0], method="DOP853",
                    rtol=1e-11, atol=1e-13, t_eval=r_eval)
    return sol.t, sol.y[0], sol.y[1]


def scattering_length_general(V: PotentialFn, r_max: float) -> float:
    """Scattering length (fm) of a short-range potential from the zero-energy solution.

    Outside the potential the E = 0 solution is a straight line, u(r) ~ (r - a),
    so a = r_max - u(r_max) / u'(r_max). r_max must be beyond the range of V.
    """
    _, u, du = solve_radial_ode(V, 0.0, r_max)
    return float(r_max - u[-1] / du[-1])


def scattering_length(c: float, lam: float, r_max: float = 15.0) -> float:
    """Scattering length (fm) of the Gaussian potential c * exp(-lam r^2)."""
    return scattering_length_general(lambda r: gaussian_potential(r, c, lam), r_max)


def phase_shift(k: float, c: float, lam: float, r_max: float = 15.0) -> float:
    """S-wave phase shift delta(k) in radians, reduced to (-pi/2, pi/2].

    Outside the potential u(r) = A sin(k r + delta), so k u / u' = tan(k r + delta).
    Only delta modulo pi is defined this way, which is all that k cot(delta) needs.
    """
    E = HBAR2_OVER_M * k**2
    _, u, du = solve_radial_ode(lambda r: gaussian_potential(r, c, lam), E, r_max)
    delta = np.arctan2(k * u[-1], du[-1]) - k * r_max
    delta = (delta + np.pi / 2) % np.pi - np.pi / 2          # into [-pi/2, pi/2)
    return float(np.pi / 2 if np.isclose(delta, -np.pi / 2) else delta)


def effective_range_fit(c: float, lam: float,
                        k_values: np.ndarray | None = None) -> tuple[float, float]:
    """Fit k cot(delta) = -1/a + (r_e/2) k^2 by a straight line in k^2.

    Returns (a, r_e) in fm. Default momenta: 10 values from 0.005 to 0.05 fm^-1.
    """
    if k_values is None:
        k_values = np.linspace(0.005, 0.05, 10)
    kcot = np.array([k / np.tan(phase_shift(k, c, lam)) for k in k_values])
    slope, intercept = np.polyfit(k_values**2, kcot, 1)
    return float(-1.0 / intercept), float(2.0 * slope)


# --------------------------------------------------------------------------- sizes and scans
def kappa(B2: float) -> float:
    """Bound-state wave number kappa = sqrt(m B2)/hbar = sqrt(B2 / (hbar^2/m)), in fm^-1."""
    return float(np.sqrt(B2 / HBAR2_OVER_M))


def dimer_half_radius(B2: float) -> float:
    """r where the dimer's tail exp(-kappa r) drops to 1/2: ln2 / kappa (reduced mass m/2), fm."""
    return float(np.log(2.0) / kappa(B2))


def dimer_half_radius_paper_formula(B2: float) -> float:
    """Footnote-6 formula exp(-sqrt(2 m B2) r) = 1/2, i.e. ln2 / sqrt(2 B2/(hbar^2/m)), in fm."""
    return float(np.log(2.0) / np.sqrt(2.0 * B2 / HBAR2_OVER_M))


def cutoff_scan(lams: np.ndarray, B2: float, grid: Grid) -> pd.DataFrame:
    """For each cutoff: fitted c, c/lam, scattering length a2, effective range r_e and FWHM."""
    rows = []
    for lam in lams:
        c = fit_c(lam, B2, grid)
        _, r_e = effective_range_fit(c, lam)
        rows.append({"lambda_fm2": lam, "c_MeV": c, "c_over_lambda": c / lam,
                     "a2_fm": scattering_length(c, lam), "r_e_fm": r_e, "fwhm_fm": fwhm(lam)})
    return pd.DataFrame(rows)


def count_bound_states(c: float, lam: float, grid: Grid, n_check: int = 3) -> int:
    """Number of negative-energy states among the lowest ``n_check`` grid eigenstates."""
    energies, _ = gaussian_bound_states(c, lam, grid, n_states=n_check)
    return int(np.sum(energies < 0.0))


def a2_numerical_uncertainty(lam: float, B2: float, grid: Grid) -> tuple[float, float]:
    """Scattering length on ``grid`` and its numerical uncertainty (both in fm).

    The uncertainty is the largest change of a2 (after re-fitting c) when the grid is
    refined (N doubled) or the box enlarged by 50 % at the same spacing.
    """
    a2 = scattering_length(fit_c(lam, B2, grid), lam)
    refined = (Grid(N=2 * grid.N, R=grid.R), Grid(N=int(1.5 * grid.N), R=1.5 * grid.R))
    changes = [abs(scattering_length(fit_c(lam, B2, g), lam) - a2) for g in refined]
    return a2, max(changes)
