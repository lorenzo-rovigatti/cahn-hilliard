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


#
# generic_wertheim: k is a matrix, k_st(rho), and the free energy contains the cross terms k_st grad(rho_s) . grad(rho_t)
#

from test_wertheim import CASES, random_field as generic_random_field  # noqa: E402
from helpers import load_species  # noqa: E402

GENERIC = CASES["generic"]
GENERIC_BOND_LENGTH, GENERIC_BOND_LENGTH_01 = 15.0, 20.0
GENERIC_INTERFACIAL = f"""
[interfacial]
type = "wertheim"
bond_length = {GENERIC_BOND_LENGTH}
bond_lengths = [{{ interaction = "0-1", value = {GENERIC_BOND_LENGTH_01} }}]
"""


def generic_b2():
    b2 = np.full((3, 3), GENERIC_BOND_LENGTH**2)
    b2[0, 1] = b2[1, 0] = GENERIC_BOND_LENGTH_01**2
    return b2


def generic_config(dim, **extra):
    toml = GENERIC.toml(N=N_PER_DIM[dim], **extra)
    toml = "\n".join(line for line in toml.splitlines() if not line.startswith("k = "))
    return toml + GENERIC_INTERFACIAL


def generic_free_energy(rhos):
    """Total free energy of the generic model, with k_st interpolated on the faces."""
    f = GENERIC.model.f(rhos).sum()
    k = GENERIC.model.interfacial_coefficient(rhos, generic_b2())
    for axis in range(1, rhos.ndim):
        grad = (np.roll(rhos, -1, axis) - rhos) / DX
        k_face = 0.5 * (k + np.roll(k, -1, axis + 1))
        f += np.einsum("st...,s...,t...->...", k_face, grad, grad).sum()
    return f * DX**3


@pytest.mark.parametrize("rhos", [[2e-7, 3e-7, 1e-7], [2e-5, 3e-5, 1e-5], [2e-4, 3e-4, 1e-4]])
def test_generic_k_matches_structure_factor(rhos):
    """The closed form of k_st (the reference used below) is the q^2 term of (rho S)^-1, computed by summing over the
    bonded trees. At q = 0 the sum gives the Hessian of the ideal and bonding parts of the bulk free energy."""
    model, b2, h = GENERIC.model, generic_b2(), 1e-6
    k = model.interfacial_coefficient(rhos, b2)
    numerical = (model.inverse_structure_factor(rhos, 1.0 - h * b2 / 6.0) - model.inverse_structure_factor(rhos, 1.0 + h * b2 / 6.0)) / (4.0 * h)
    np.testing.assert_allclose(k, numerical, rtol=1e-7 * np.abs(k).max() / np.abs(k).min())
    np.testing.assert_allclose(k, k.T, rtol=1e-12)
    assert np.all(np.linalg.eigvalsh(k) > 0.0)

    rhos = np.asarray(rhos)
    hessian = np.empty((3, 3))
    for t in range(3):
        step = np.zeros(3)
        step[t] = 1e-6 * rhos[t]
        hessian[:, t] = (model.mu((rhos + step)[:, None]) - model.mu((rhos - step)[:, None]))[:, 0] / (2.0 * step[t])
    hessian -= 2.0 * model.B2
    np.testing.assert_allclose(model.inverse_structure_factor(rhos, np.ones((3, 3))), hessian, rtol=1e-6)


def test_generic_k_single_species():
    """With a single species the matrix reduces to equation (4) of the note."""
    model = wr.WertheimModel(patches=[[0] * VALENCE], delta={(0, 0): DELTA}, B2=[[B2]])
    rho = np.array([1e-7, 1e-5, 3e-4])
    np.testing.assert_allclose(model.interfacial_coefficient(rho[None], np.full((1, 1), BOND_LENGTH**2))[0, 0], k_of_rho(rho), rtol=1e-12)


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("dim", DIMS)
def test_generic_free_energy_and_chemical_potential(tmp_path, dim, scale):
    """The free energy matches the Python one, and the chemical potentials are its numerical derivatives."""
    rhos = generic_random_field(GENERIC, dim)
    write_species(tmp_path / "init.dat", rhos)
    run(tmp_path, dim, generic_config(
        dim, steps=1, dt=1e-6, print_every=1, load_from='"init.dat"', distance_scaling_factor=scale,
        integrator='"euler_mobility"', output="{ print_chemical_potential = true, print_chemical_potential_every = 1 }",
    ))
    np.testing.assert_allclose(read_energy(tmp_path)[0][1], generic_free_energy(rhos) / rhos[0].size, rtol=1e-7)

    mu = load_species(tmp_path, "init_", 3, dim, suffix="_chemical_potential")
    rng = np.random.default_rng(1)
    for species in range(3):
        for flat_idx in rng.choice(rhos[0].size, 5, replace=False):
            idx = (species,) + np.unravel_index(flat_idx, rhos[0].shape)
            h = 1e-4 * rhos[idx]
            plus, minus = rhos.copy(), rhos.copy()
            plus[idx] += h
            minus[idx] -= h
            expected = (generic_free_energy(plus) - generic_free_energy(minus)) / (2.0 * h * DX**3)
            np.testing.assert_allclose(mu[idx], expected, rtol=1e-5, atol=1e-5)


def run_generic(workdir, dim, integrator, dt, steps, rhos, **extra):
    workdir.mkdir(parents=True, exist_ok=True)
    write_species(workdir / "init.dat", rhos)
    config = dict(steps=steps, dt=dt, print_every=max(steps // 10, 1), load_from=f'"{workdir / "init.dat"}"',
                  integrator=f'"{integrator}"', mobility='{ type = "free_energy", M = 1e6 }', pseudospectral="{ S = 5000.0 }")
    config.update(extra)
    run(workdir, dim, generic_config(dim, **config))
    return load_species(workdir, "last_", 3, dim)


@pytest.mark.parametrize("integrator, dt", [("euler_mobility", 1e-6), ("pseudospectral_mobility", 1e-4)])
def test_generic_dynamics(tmp_path, integrator, dt):
    """Each species conserves its mass, and the free energy never increases."""
    rhos = generic_random_field(GENERIC, 2)
    last = run_generic(tmp_path, 2, integrator, dt, 2000, rhos)
    assert np.all(np.isfinite(last)) and np.all(last > 0.0)
    assert max_rel_diff(last, rhos) > 0.1
    np.testing.assert_allclose(last.sum(axis=(1, 2)), rhos.sum(axis=(1, 2)), rtol=2e-6)
    fe = read_energy(tmp_path)[:, 1]
    assert np.all(np.diff(fe) <= 1e-7 * np.abs(fe[:-1])) and fe[-1] < fe[0]


@pytest.mark.parametrize("dim", DIMS)
def test_generic_semi_implicit_converges_to_euler(tmp_path, dim):
    """The two integrators share the spatial discretisation: their difference must vanish linearly with dt."""
    T = 2e-3
    rhos = generic_random_field(GENERIC, dim)
    reference = run_generic(tmp_path / "euler", dim, "euler_mobility", 1e-7, round(T / 1e-7), rhos)
    coarse, fine = (np.abs(run_generic(tmp_path / f"psm_{dt}", dim, "pseudospectral_mobility", dt, round(T / dt), rhos) / reference - 1).max() for dt in (1e-5, 5e-6))
    assert max_rel_diff(reference, rhos) > 0.1
    assert coarse < 1e-2
    assert 0.3 < fine / coarse < 0.65


@pytest.mark.parametrize("integrator", ["euler_mobility", "pseudospectral_mobility"])
def test_generic_single_species_matches_simple(tmp_path, integrator):
    """simple_wertheim written as generic_wertheim gives the same trajectory."""
    simple = """
[[generic_wertheim.species]]
patches = [0, 0, 0, 0]
[[generic_wertheim.B2s]]
interaction = "0-0"
value = 2190
[[generic_wertheim.deltas]]
interaction = "0-0"
value = 30000.0
"""
    extra = """
steps = 2000
print_every = 1000
initial_density = 5e-5
initial_A = 0.1
mobility = { type = "linear", D = 2e4 }
pseudospectral = { S = 5000.0 }
"""
    run(tmp_path / "simple", 2, config(2, extra, integrator=integrator))
    run(tmp_path / "generic", 2, config(2, extra, integrator=integrator, free_energy="generic_wertheim") + simple)
    np.testing.assert_allclose(load_field(tmp_path / "generic" / "last_0.dat", 2), load_field(tmp_path / "simple" / "last_0.dat", 2), rtol=1e-5)
    np.testing.assert_allclose(read_energy(tmp_path / "generic"), read_energy(tmp_path / "simple"), rtol=1e-6)


CROSS_ONLY = """
free_energy = "generic_wertheim"
integrator = "euler_mobility"
N = 64
dx = 10.0
dt = 1e-6
steps = 1
initial_density = [2e-5, 2e-5]
[[generic_wertheim.species]]
patches = [0, 0, 0]
[[generic_wertheim.species]]
patches = [1, 1, 1]
[[generic_wertheim.B2s]]
interaction = "0-0"
value = 2190
[[generic_wertheim.B2s]]
interaction = "1-1"
value = 2190
[[generic_wertheim.B2s]]
interaction = "0-1"
value = 2190
[[generic_wertheim.deltas]]
interaction = "0-1"
value = 30000.0
[interfacial]
type = "wertheim"
bond_length = 15.0
"""


@pytest.mark.parametrize("extra, message", [
    ("", "not positive semi-definite"),
    ('bond_lengths = [{ interaction = "0-2", value = 10.0 }]', "no species carries"),
    ('bond_lengths = [{ interaction = "0-1", value = -1.0 }]', "should be positive"),
])
def test_generic_unsupported(tmp_path, extra, message):
    """If patches bond only to patches of another type the square-gradient expansion breaks down (k has a negative
    eigenvalue for all densities), and the bond lengths are validated."""
    proc = run(tmp_path, 1, CROSS_ONLY + extra, check=False)
    assert proc.returncode == 1
    assert message in proc.stdout + proc.stderr
