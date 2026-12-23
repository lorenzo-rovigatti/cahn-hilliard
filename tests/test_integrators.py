"""
Cross-checks between integrators that must give the same results, and checks of the input validation.
"""

import numpy as np
import pytest

from helpers import DIMS, load_field, load_species, max_rel_diff, run, write_species
from test_wertheim import CASES, N_PER_DIM, random_field

LANDAU_1D = """
free_energy = "landau"
N = 64
dx = 1.0
k = 1.0
initial_density = 0.01
seed = 123456
{extra}

[landau]
epsilon = 0.9
"""


SIMPLE_WERTHEIM_1D = """
free_energy = "simple_wertheim"
N = 64
dx = 10.0
k = 1e6
initial_density = 5e-5
initial_A = 0.1
seed = 123456
{extra}

[wertheim]
valence = 4
B2 = 2190
delta = 30000.0
"""


def test_bailo_matches_euler(tmp_path):
    """The implicit finite-volume integrator converges to the same solution as a small-dt Euler run."""
    T = 0.02
    run(tmp_path / "euler", 1, SIMPLE_WERTHEIM_1D.format(extra=f'integrator = "euler"\ndt = 1e-7\nsteps = {round(T / 1e-7)}'))
    run(tmp_path / "bailo", 1, SIMPLE_WERTHEIM_1D.format(extra=f'integrator = "bailo"\ndt = 1e-5\nsteps = {round(T / 1e-5)}'))
    init = load_field(tmp_path / "euler" / "init_0.dat", 1)
    euler = load_field(tmp_path / "euler" / "last_0.dat", 1)
    bailo = load_field(tmp_path / "bailo" / "last_0.dat", 1)
    assert max_rel_diff(euler, init) > 0.05
    # the difference is dominated by the O(dt) error of bailo (~3e-5)
    assert max_rel_diff(bailo, euler) < 2e-4


@pytest.mark.parametrize("scale", [1.0, 10.0])
def test_pseudospectral_mobility_with_constant_mobility(tmp_path, scale):
    """With a constant mobility, pseudospectral_mobility must reproduce pseudospectral (per-species k, S != 0)."""
    case = CASES["generic"]
    dim = 2
    results = {}
    for integrator in ("pseudospectral", "pseudospectral_mobility"):
        run(tmp_path / integrator, dim, case.toml(
            N=N_PER_DIM[dim], steps=2000, dt=1e-6, initial_density=case.rho, integrator=f'"{integrator}"',
            distance_scaling_factor=scale, pseudospectral="{ S = 5000.0 }",
        ))
        results[integrator] = load_species(tmp_path / integrator, "last_", case.n_species, dim)
    init = load_species(tmp_path / "pseudospectral", "init_", case.n_species, dim)
    assert max_rel_diff(results["pseudospectral"], init) > 1e-2
    np.testing.assert_allclose(results["pseudospectral_mobility"], results["pseudospectral"], rtol=1e-5)


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("dim", DIMS)
def test_face_fluxes_converge_to_euler(tmp_path, dim, scale):
    """With pseudospectral.face_fluxes = true and a constant k, pseudospectral_mobility shares the spatial
    discretisation of euler_mobility: their difference must vanish linearly with dt"""
    case = CASES["simple"]
    T = 0.5
    write_species(tmp_path / "init.dat", random_field(case, dim))

    def final(integrator, dt, **extra):
        workdir = tmp_path / f"{integrator}_{dt}"
        run(workdir, dim, case.toml(
            N=N_PER_DIM[dim], steps=round(T / dt), dt=dt, load_from=f'"{tmp_path / "init.dat"}"',
            integrator=f'"{integrator}"', mobility='{ type = "linear", D = 2e4 }', distance_scaling_factor=scale,
            **extra,
        ))
        return load_species(workdir, "last_", 1, dim)[0]

    reference = final("euler_mobility", 1e-6)
    ff = "{ S = 5000.0, face_fluxes = true }"
    coarse, fine = (np.abs(final("pseudospectral_mobility", dt, pseudospectral=ff) / reference - 1).max() for dt in (5e-5, 2.5e-5))
    assert max_rel_diff(reference, random_field(case, dim)[0]) > 0.1
    assert coarse < 0.1
    assert 0.4 < fine / coarse < 0.6


def test_restart_keeps_counting_steps(tmp_path):
    """A run restarted with load_from must write the absolute step in the header of its last_ files."""
    base = 'integrator = "euler"\ndt = 1e-3\nsteps = 100'
    run(tmp_path / "first", 1, LANDAU_1D.format(extra=base))
    first = tmp_path / "first" / "last_0.dat"
    run(tmp_path / "second", 1, LANDAU_1D.format(extra=f'{base}\nload_from = "{first}"'))
    assert first.read_text().splitlines()[0].startswith("# step = 100,")
    assert (tmp_path / "second" / "last_0.dat").read_text().splitlines()[0].startswith("# step = 200,")


def test_bailo_refuses_more_than_one_dimension(tmp_path):
    proc = run(tmp_path, 2, SIMPLE_WERTHEIM_1D.format(extra='integrator = "bailo"\ndt = 1e-5\nsteps = 10'), check=False, timeout=60)
    assert proc.returncode == 1, "bailo should exit with an error (and without crashing) when dims > 1"
    assert "1D" in proc.stdout + proc.stderr


@pytest.mark.parametrize("integrator", ["euler_mobility", "pseudospectral_mobility", "bailo"])
def test_unsupported_allen_cahn(tmp_path, integrator):
    proc = run(tmp_path, 1, LANDAU_1D.format(
        extra=f'integrator = "{integrator}"\ndt = 1e-3\nsteps = 10\nspecies_evolution = "AC"'), check=False)
    assert proc.returncode == 1
    assert "Allen-Cahn" in proc.stdout + proc.stderr


def test_face_fluxes_refuse_gmres(tmp_path):
    proc = run(tmp_path, 1, SIMPLE_WERTHEIM_1D.format(
        extra='integrator = "pseudospectral_mobility"\ndt = 1e-5\nsteps = 10\npseudospectral = { face_fluxes = true, use_gmres = true }'),
        check=False)
    assert proc.returncode == 1
    assert "face_fluxes" in proc.stdout + proc.stderr
