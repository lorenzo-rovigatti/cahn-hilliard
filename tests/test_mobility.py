"""
Tests for the density-dependent mobilities.
"""

import numpy as np
import pytest

from helpers import load_field, load_species, max_rel_diff, run, write_species
from test_wertheim import CASES, DX, N_PER_DIM, expected_mu, random_field

CASE = CASES["simple"]
STEPS, DT = 100, 1e-5
D = 2e4  # D * rho is of order one
M, RHO_MIN = 2.0, 5e-5
M0 = 1e6

MOBILITIES = {
    "linear": (f'{{ type = "linear", D = {D} }}', lambda rho: D * rho),
    # M0 * rho * X^valence
    "free_energy": (f'{{ type = "free_energy", M = {M0} }}', lambda rho: M0 * rho * CASE.model.X(rho[None])[0] ** 4),
    "regularised": (f'{{ type = "regularised", M = {M}, rho_min = {RHO_MIN} }}', lambda rho: M * rho / (rho + RHO_MIN)),
}


def euler_mobility(rho, mobility):
    """Independent implementation of the euler_mobility integrator, in user units."""
    for _ in range(STEPS):
        mu = expected_mu(CASE, rho[None])[0]
        mob = mobility(rho)
        drho = np.zeros_like(rho)
        for axis in range(rho.ndim):
            flux = 0.5 * (mob + np.roll(mob, -1, axis)) * (np.roll(mu, -1, axis) - mu) / DX
            drho += (flux - np.roll(flux, 1, axis)) / DX
        rho = rho + DT * drho
    return rho


@pytest.mark.parametrize("scale", [1.0, 2.0, 10.0])
@pytest.mark.parametrize("dim", [1, 2])
@pytest.mark.parametrize("name", list(MOBILITIES))
def test_against_python(tmp_path, name, dim, scale):
    """The dynamics must match the Python one for any distance_scaling_factor."""
    toml, mobility = MOBILITIES[name]
    rho = random_field(CASE, dim)
    write_species(tmp_path / "init.dat", rho)
    run(tmp_path, dim, CASE.toml(
        N=N_PER_DIM[dim], steps=STEPS, dt=DT, load_from='"init.dat"', integrator='"euler_mobility"',
        mobility=toml, distance_scaling_factor=scale,
    ))
    last = load_field(tmp_path / "last_0.dat", dim)
    assert max_rel_diff(last, rho[0]) > 0.05
    np.testing.assert_allclose(last, euler_mobility(rho[0], mobility), rtol=1e-5)


def test_free_energy_scaling_multispecies(tmp_path):
    """The free-energy mobility of generic_wertheim must not depend on distance_scaling_factor."""
    case = CASES["generic"]
    results = {}
    for scale in (1.0, 10.0):
        run(tmp_path / str(scale), 2, case.toml(
            N=N_PER_DIM[2], steps=1000, dt=1e-6, initial_density=case.rho, initial_A=0.1, integrator='"euler_mobility"',
            mobility=MOBILITIES["free_energy"][0], distance_scaling_factor=scale,
        ))
        results[scale] = load_species(tmp_path / str(scale), "last_", case.n_species, 2)
    init = load_species(tmp_path / "1.0", "init_", case.n_species, 2)
    assert max_rel_diff(results[1.0], init) > 0.01
    np.testing.assert_allclose(results[10.0], results[1.0], rtol=1e-5)


def test_linear_integrators_agree(tmp_path):
    """euler_mobility and pseudospectral_mobility discretise space differently, but agree on smooth profiles."""
    results = {}
    for integrator in ("euler_mobility", "pseudospectral_mobility"):
        run(tmp_path / integrator, 1, CASE.toml(
            N=64, steps=20000, dt=1e-5, initial_density=CASE.rho, initial_A=0.1, initial_N_peaks=1,
            integrator=f'"{integrator}"', mobility=MOBILITIES["linear"][0],
        ))
        results[integrator] = load_field(tmp_path / integrator / "last_0.dat", 1)
    init = load_field(tmp_path / "euler_mobility" / "init_0.dat", 1)
    assert max_rel_diff(results["euler_mobility"], init) > 0.02
    assert max_rel_diff(results["pseudospectral_mobility"], results["euler_mobility"]) < 5e-3


@pytest.mark.parametrize("free_energy, mobility, message", [
    ("simple_wertheim", '{ type = "linear" }', "'D' must be specified"),
    ("landau", '{ type = "linear", D = 1.0 }', "order parameter"),
])
def test_linear_invalid_input(tmp_path, free_energy, mobility, message):
    config = CASE.toml(N=64, steps=1, dt=1e-5, initial_density=CASE.rho, integrator='"euler_mobility"', mobility=mobility)
    config = config.replace('"simple_wertheim"', f'"{free_energy}"') + "\n[landau]\nepsilon = 0.9\n"
    proc = run(tmp_path, 1, config, check=False)
    assert proc.returncode == 1
    assert message in proc.stdout + proc.stderr
