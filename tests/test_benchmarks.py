"""Check 1: the numerical solvers reproduce the analytic finite square well."""
import pytest

from fewbody.benchmarks import (square_well_binding_energy, square_well_n_bound,
                                square_well_on_grid, square_well_potential,
                                square_well_scattering_length)
from fewbody.constants import Grid
from fewbody.twobody import bound_states, scattering_length_general

V0, R0 = 30.0, 2.0   # MeV, fm: one shallow bound state


def test_exactly_one_bound_state():
    assert square_well_n_bound(V0, R0) == 1


def test_fd_binding_energy_matches_analytic():
    grid = Grid()
    energies, _ = bound_states(square_well_on_grid(grid.r, grid.h, V0, R0), grid, 1)
    exact = square_well_binding_energy(V0, R0)
    assert -energies[0] == pytest.approx(exact, rel=1e-3)


def test_ode_scattering_length_matches_analytic():
    a_num = scattering_length_general(lambda r: square_well_potential(r, V0, R0), r_max=30.0)
    assert a_num == pytest.approx(square_well_scattering_length(V0, R0), rel=1e-3)
