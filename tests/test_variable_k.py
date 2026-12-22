"""
Tests for the density-dependent interfacial coefficient (interfacial.type = "wertheim").
"""

import numpy as np
import pytest

import wertheim_reference as wr
from helpers import DIMS, load_field, max_rel_diff, read_energy, run, write_species

DX = 10.0
N_PER_DIM = {1: 64, 2: 32, 3: 16}
VALENCE, B2, DELTA, BOND_LENGTH = 4, 2190.0, 30000.0, 30.0
MODEL = wr.simple_wertheim(VALENCE, B2, DELTA)

CONFIG = """
free_energy = "{free_energy}"
integrator = "{integrator}"
N = {N}
dx = 10.0
dt = 1e-5
seed = 123456
{extra}

[interfacial]
type = "wertheim"
bond_length = 30.0

[wertheim]
valence = 4
B2 = 2190
delta = 30000.0

[landau]
epsilon = 0.9
"""


def config(dim, extra, integrator="euler_mobility", free_energy="simple_wertheim", dt=1e-5):
    return CONFIG.format(N=N_PER_DIM[dim], extra=extra, integrator=integrator, free_energy=free_energy).replace("dt = 1e-5", f"dt = {dt}")


def k_of_rho(rho):
    X = MODEL.X(rho[None])[0]
    return BOND_LENGTH**2 * VALENCE**2 * DELTA / 12.0 * (X / (2.0 - X)) ** 2


def free_energy(rho):
    """Total free energy, with k interpolated on the faces."""
    f = MODEL.f(rho[None]).sum()
    k = k_of_rho(rho)
    for axis in range(rho.ndim):
        grad = (np.roll(rho, -1, axis) - rho) / DX
        f += (0.5 * (k + np.roll(k, -1, axis)) * grad**2).sum()
    return f * DX**3


def random_field(dim):
    return 5e-5 * (1.0 + 0.5 * np.random.default_rng(42).uniform(-1, 1, (N_PER_DIM[dim],) * dim))


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("dim", DIMS)
def test_free_energy_and_chemical_potential(tmp_path, dim, scale):
    """The free energy matches the Python one, and the chemical potential is its numerical derivative."""
    rho = random_field(dim)
    write_species(tmp_path / "init.dat", rho[None])
    run(tmp_path, dim, config(dim, f"""
steps = 1
print_every = 1
load_from = "init.dat"
distance_scaling_factor = {scale}
output = {{ print_chemical_potential = true, print_chemical_potential_every = 1 }}
"""))
    np.testing.assert_allclose(read_energy(tmp_path)[0][1], free_energy(rho) / rho.size, rtol=1e-7)

    mu = load_field(tmp_path / "init_chemical_potential.dat", dim)
    for flat_idx in np.random.default_rng(1).choice(rho.size, 10, replace=False):
        idx = np.unravel_index(flat_idx, rho.shape)
        h = 1e-4 * rho[idx]
        plus, minus = rho.copy(), rho.copy()
        plus[idx] += h
        minus[idx] -= h
        expected = (free_energy(plus) - free_energy(minus)) / (2.0 * h * DX**3)
        np.testing.assert_allclose(mu[idx], expected, rtol=1e-5, atol=1e-5)


@pytest.mark.parametrize("mobility", ['{ type = "constant" }', '{ type = "linear", D = 2e4 }', '{ type = "regularised", rho_min = 1e-5 }'])
def test_dynamics(tmp_path, mobility):
    """Mass is conserved and the free energy never increases, while the system phase separates."""
    run(tmp_path, 2, config(2, f"""
steps = 20000
print_every = 1000
initial_density = 5e-5
initial_A = 0.1
mobility = {mobility}
"""))
    energy = read_energy(tmp_path)
    assert np.all(np.isfinite(energy))
    np.testing.assert_allclose(energy[:, 2], energy[0, 2], rtol=1e-4)
    assert np.all(np.diff(energy[:, 1]) <= 0.0)
    assert energy[-1, 1] < energy[0, 1]
    init, last = (load_field(tmp_path / f"{name}_0.dat", 2) for name in ("init", "last"))
    np.testing.assert_allclose(last.mean(), init.mean(), rtol=1e-6)


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("dim", DIMS)
def test_semi_implicit_converges_to_euler(tmp_path, dim, scale):
    """The two integrators share the spatial discretisation: their difference must vanish linearly with dt."""
    T = 0.02
    write_species(tmp_path / "init.dat", random_field(dim)[None])

    def final(integrator, dt):
        workdir = tmp_path / f"{integrator}_{dt}"
        run(workdir, dim, config(dim, f"""
steps = {round(T / dt)}
load_from = "../init.dat"
distance_scaling_factor = {scale}
mobility = {{ type = "linear", D = 2e4 }}
pseudospectral = {{ S = 5000.0 }}
""", integrator=integrator, dt=dt))
        return load_field(workdir / "last_0.dat", dim)

    reference = final("euler_mobility", 1e-6)
    coarse, fine = (np.abs(final("pseudospectral_mobility", dt) / reference - 1).max() for dt in (1e-5, 5e-6))
    assert max_rel_diff(reference, random_field(dim)) > 0.1
    assert coarse < 1e-2
    assert 0.3 < fine / coarse < 0.65


def test_semi_implicit_large_dt(tmp_path):
    """With a dt for which the explicit integrator blows up, mass is conserved and the free energy decreases."""
    extra = """
steps = 4000
print_every = 100
initial_density = 5e-5
initial_A = 0.1
mobility = { type = "linear", D = 2865.0 }
pseudospectral = { S = 5000.0 }
"""
    run(tmp_path / "semi_implicit", 2, config(2, extra, integrator="pseudospectral_mobility", dt=5e-3))
    energy = read_energy(tmp_path / "semi_implicit")
    assert np.all(np.isfinite(energy))
    np.testing.assert_allclose(energy[:, 2], energy[0, 2], rtol=1e-4)
    assert np.all(np.diff(energy[:, 1]) <= 0.0)
    last = load_field(tmp_path / "semi_implicit" / "last_0.dat", 2)
    assert last.min() > 0.0
    assert last.max() > 5.0 * last.mean() # the system has phase separated

    proc = run(tmp_path / "explicit", 2, config(2, extra, dt=5e-3), check=False)
    assert proc.returncode != 0


@pytest.mark.parametrize("extra, kwargs, message", [
    ("", dict(integrator="euler"), "constant interfacial coefficient"),
    ("", dict(integrator="pseudospectral"), "constant interfacial coefficient"),
    ("pseudospectral = { use_gmres = true }", dict(integrator="pseudospectral_mobility"), "use_gmres"),
    ("", dict(integrator="bailo"), "constant interfacial coefficient"),
    ("", dict(free_energy="landau"), "does not support interfacial.type"),
    ("k = 1e6", {}, "'k' cannot be specified"),
])
def test_unsupported(tmp_path, extra, kwargs, message):
    proc = run(tmp_path, 1, config(1, f"steps = 1\ninitial_density = 5e-5\n{extra}", **kwargs), check=False)
    assert proc.returncode == 1
    assert message in proc.stdout + proc.stderr
