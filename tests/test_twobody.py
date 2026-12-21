"""Checks 2-5: renormalization, convergence, cutoff independence, consistency."""
import numpy as np
import pytest

from fewbody.constants import Grid, PaperParams
from fewbody.twobody import (effective_range_fit, fit_c, gaussian_bound_states, kappa,
                             scattering_length)

P = PaperParams()
GRID = Grid()
LAMS = [4.0, 6.0, 8.0, 10.0]


@pytest.fixture(scope="module")
def fitted():
    return {lam: fit_c(lam, P.B2_MeV, GRID) for lam in LAMS}


def test_renormalization(fitted):
    for lam, c in fitted.items():
        energies, _ = gaussian_bound_states(c, lam, GRID, n_states=2)
        assert energies[0] == pytest.approx(-P.B2_MeV, rel=1e-6)
        assert energies[1] > 0.0          # exactly one bound state


def test_convergence_grid_and_box(fitted):
    c, lam = fitted[8.0], 8.0
    E_ref = gaussian_bound_states(c, lam, GRID, 1)[0][0]
    for grid in (Grid(N=2 * GRID.N, R=GRID.R), Grid(N=int(1.5 * GRID.N), R=1.5 * GRID.R)):
        E = gaussian_bound_states(c, lam, grid, 1)[0][0]
        assert E == pytest.approx(E_ref, rel=1e-3)
    a_ref = scattering_length(c, lam)
    assert scattering_length(c, lam, r_max=22.5) == pytest.approx(a_ref, rel=1e-3)
    # the same a2 also follows from the c fitted on the finer grid
    c_fine = fit_c(lam, P.B2_MeV, Grid(N=2 * GRID.N, R=GRID.R))
    assert scattering_length(c_fine, lam) == pytest.approx(a_ref, rel=1e-3)


def test_cutoff_independence(fitted):
    a2 = np.array([scattering_length(c, lam) for lam, c in fitted.items()])
    assert (a2.max() - a2.min()) / a2.mean() < 0.02
    assert np.all((a2 > 9.2) & (a2 < 9.6))


def test_ere_and_shape_independent_relation(fitted):
    lam, c = 8.0, fitted[8.0]
    a_ode = scattering_length(c, lam)
    a_ere, r_e = effective_range_fit(c, lam)
    assert a_ere == pytest.approx(a_ode, rel=1e-3)
    k = kappa(P.B2_MeV)
    assert 1.0 / a_ode == pytest.approx(k - r_e * k**2 / 2, rel=1e-2)
