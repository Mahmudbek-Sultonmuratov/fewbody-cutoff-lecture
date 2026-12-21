"""Tests for the Gaussian variational basis (stretch exercise)."""
import numpy as np
import pytest
from scipy.integrate import quad

from fewbody.constants import HBAR2_OVER_M, Grid
from fewbody.twobody import fit_c, ground_state_energy
from fewbody.variational import (geometric_widths, kinetic_matrix, overlap_condition_number,
                                 overlap_matrix, potential_matrix, variational_ground_state)

A1, A2, C, LAM = 0.3, 1.7, -929.6, 8.0


def u(alpha, r):
    return r * np.exp(-alpha * r**2)


def du(alpha, r):
    return (1 - 2 * alpha * r**2) * np.exp(-alpha * r**2)


def test_matrix_elements_match_quadrature():
    w = np.array([A1, A2])
    S = quad(lambda r: u(A1, r) * u(A2, r), 0, np.inf, epsabs=0, epsrel=1e-13)[0]
    T = HBAR2_OVER_M * quad(lambda r: du(A1, r) * du(A2, r), 0, np.inf, epsabs=0, epsrel=1e-13)[0]
    V = quad(lambda r: u(A1, r) * C * np.exp(-LAM * r**2) * u(A2, r), 0, np.inf,
             epsabs=0, epsrel=1e-13)[0]
    assert overlap_matrix(w)[0, 1] == pytest.approx(S, rel=1e-10)
    assert kinetic_matrix(w)[0, 1] == pytest.approx(T, rel=1e-10)
    assert potential_matrix(w, C, LAM)[0, 1] == pytest.approx(V, rel=1e-10)


@pytest.mark.parametrize("n", [10, 12, 15])
def test_upper_bound_and_close(n):
    grid = Grid()
    c = fit_c(LAM, 0.5, grid)
    E_fd = ground_state_energy(c, LAM, grid)
    E_var = variational_ground_state(geometric_widths(n), c, LAM)
    assert E_var >= E_fd
    assert abs(E_var - E_fd) / abs(E_fd) < 0.01


def test_condition_number_explodes_for_close_widths():
    conds = [overlap_condition_number(np.array([1.0, 1.0 + d])) for d in (1.0, 1e-1, 1e-2, 1e-3)]
    assert all(b > 10 * a for a, b in zip(conds, conds[1:]))
