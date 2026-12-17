"""
Tests for the Wertheim free energies (CPU).

* The chemical potential and the free energy printed by the code are compared with an independent Python
  implementation (wertheim_reference.py), also with distance_scaling_factor != 1.
* The Allen-Cahn dynamics is checked against the analytical equilibrium mu(rho) = h, and the pseudospectral
  implementation against the Euler one.
* Cahn-Hilliard runs must conserve mass, decrease the free energy and not produce NaNs.
* Equivalent models (simple_wertheim and saleh written as generic_wertheim) must give the same dynamics.
* A few runs are compared with stored reference configurations, to catch unintended changes.
"""

from dataclasses import dataclass

import numpy as np
import pytest

import wertheim_reference as wr
from helpers import (DIMS, REF, forward_gradient_sq, laplacian, load_field, load_species, max_rel_diff,
                     read_energy, run, write_species)

DX = 10.0
N_PER_DIM = {1: 64, 2: 32, 3: 16}
DNA = dict(T=300, deltaH=-42200, deltaS=-119.1, salt=0.5, sticky_size=6)
DNA_2 = dict(T=300, deltaH=-42400, deltaS=-120.6, salt=0.5, sticky_size=6)


def dna_toml(params):
    return "\n".join(f"{k} = {v}" for k, v in params.items())


@dataclass
class Case:
    free_energy: str
    section: str  # TOML text with the model parameters
    model: wr.WertheimModel  # the same model, in Python
    rho: list  # average density of each species
    k: list  # interfacial coefficient of each species

    @property
    def n_species(self):
        return len(self.rho)

    def toml(self, **extra):
        """Full configuration file; extra entries are top-level keys (with values already in TOML syntax)."""
        lines = [f'free_energy = "{self.free_energy}"', f"dx = {DX}", f"k = {self.k}", "seed = 123456"]
        lines += [f"{key} = {value}" for key, value in extra.items()]
        return "\n".join(lines) + "\n" + self.section


GENERIC_B2 = {"0-0": 2190, "1-1": 1500, "2-2": 1800, "0-1": 2500, "0-2": 1000, "1-2": 3000}


def _generic_B2_matrix():
    B2 = np.zeros((3, 3))
    for key, value in GENERIC_B2.items():
        i, j = map(int, key.split("-"))
        B2[i, j] = B2[j, i] = value
    return B2


CASES = {
    "simple": Case(
        "simple_wertheim",
        """
[wertheim]
valence = 4
B2 = 2190
delta = 30000.0
""",
        wr.simple_wertheim(4, 2190, 30000.0),
        rho=[5e-5],
        k=[1e6],
    ),
    # same model, but delta is computed from the DNA hybridisation free energy
    "simple_dna": Case(
        "simple_wertheim",
        f"""
[wertheim]
valence = 4
B2 = 2190

[wertheim.delta]
{dna_toml(DNA)}
""",
        wr.simple_wertheim(4, 2190, wr.dna_delta(**DNA)),
        rho=[5e-5],
        k=[1e6],
    ),
    "saleh": Case(
        "saleh",
        """
[saleh]
valence = [4, 4, 4]
B2 = 2190
B3 = 1e7
delta_AA = 30000.0
delta_BB = 20000.0
""",
        wr.saleh([4, 4, 4], 2190, 30000.0, 20000.0, B3=1e7),
        rho=[3e-5, 3e-5, 3e-5],
        k=[1e6, 4e6, 2e6],
    ),
    # three species and three patch types, with a cross-type (0-1) interaction and different B2s
    "generic": Case(
        "generic_wertheim",
        f"""
[[generic_wertheim.species]]
patches = [0, 0, 0, 0]

[[generic_wertheim.species]]
patches = [1, 1, 1]

[[generic_wertheim.species]]
patches = [0, 1, 2, 2]

{"".join(f'''
[[generic_wertheim.B2s]]
interaction = "{key}"
value = {value}
''' for key, value in GENERIC_B2.items())}
[[generic_wertheim.deltas]]
interaction = "0-0"
value = 30000.0

[[generic_wertheim.deltas]]
interaction = "1-1"
{dna_toml(DNA_2)}

[[generic_wertheim.deltas]]
interaction = "0-1"
value = 5000.0

[[generic_wertheim.deltas]]
interaction = "2-2"
value = 10000.0
""",
        wr.WertheimModel(
            patches=[[0, 0, 0, 0], [1, 1, 1], [0, 1, 2, 2]],
            delta={(0, 0): 30000.0, (1, 1): wr.dna_delta(**DNA_2), (0, 1): 5000.0, (2, 2): 10000.0},
            B2=_generic_B2_matrix(),
        ),
        rho=[2e-5, 3e-5, 1e-5],
        k=[1e6, 4e6, 2e6],
    ),
}


def random_field(case, dim, seed=42, amplitude=0.5):
    rng = np.random.default_rng(seed)
    shape = (N_PER_DIM[dim],) * dim
    return np.array([r * (1.0 + amplitude * rng.uniform(-1, 1, shape)) for r in case.rho])


def chemical_potential_files(workdir, prefix, case, dim):
    if case.n_species == 1:
        return load_field(workdir / f"{prefix}chemical_potential.dat", dim)[None]
    return load_species(workdir, prefix, case.n_species, dim, suffix="_chemical_potential")


def expected_mu(case, rhos):
    """mu_i = f'_i - 2 k_i laplacian(rho_i), in user units."""
    mu = case.model.mu(rhos)
    for i in range(case.n_species):
        mu[i] -= 2.0 * case.k[i] * laplacian(rhos[i], DX)
    return mu


def expected_free_energy_per_bin(case, rhos):
    f = case.model.f(rhos)
    for i in range(case.n_species):
        f += case.k[i] * forward_gradient_sq(rhos[i], DX)
    return f.mean() * DX**3


#
# Thermodynamics: chemical potential and free energy vs the Python reference
#

@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("dim", DIMS)
@pytest.mark.parametrize("name", list(CASES))
def test_chemical_potential(tmp_path, name, dim, scale):
    case = CASES[name]
    rhos = random_field(case, dim)
    write_species(tmp_path / "init.dat", rhos)

    run(tmp_path, dim, case.toml(
        N=N_PER_DIM[dim], steps=1, dt=1e-6, load_from='"init.dat"', distance_scaling_factor=scale,
        print_every=1, output="{ print_chemical_potential = true, print_chemical_potential_every = 1 }",
    ))

    # the configuration is read and written back correctly (in user units)
    np.testing.assert_allclose(load_species(tmp_path, "init_", case.n_species, dim), rhos, rtol=1e-5)

    mu = chemical_potential_files(tmp_path, "init_", case, dim)
    if case.n_species == 1:
        np.testing.assert_allclose(mu, expected_mu(case, rhos), rtol=1e-5, atol=1e-5)
    else:
        # the per-species files exist only for multi-species models; *_chemical_potential.dat is their sum
        np.testing.assert_allclose(mu, expected_mu(case, rhos), rtol=1e-5, atol=1e-5)
        total = load_field(tmp_path / "init_chemical_potential.dat", dim)
        np.testing.assert_allclose(total, expected_mu(case, rhos).sum(axis=0), rtol=1e-5, atol=1e-5)

    # energy.dat: free energy per bin, mass per bin and average chemical potential at t = 0
    t, fe, mass, step, avg_mu = read_energy(tmp_path)[0]
    assert step == 0
    np.testing.assert_allclose(fe, expected_free_energy_per_bin(case, rhos), rtol=1e-7)
    np.testing.assert_allclose(mass, rhos.sum(axis=0).mean() * DX**3, rtol=1e-4)  # printed with 5 digits
    np.testing.assert_allclose(avg_mu, expected_mu(case, rhos).mean(), rtol=1e-4)  # printed with 5 digits


def test_chemical_potential_trajectory(tmp_path):
    """The chemical potential trajectory must contain the chemical potential, not the density."""
    case = CASES["generic"]
    dim = 2
    rhos = random_field(case, dim)
    write_species(tmp_path / "init.dat", rhos)
    run(tmp_path, dim, case.toml(
        N=N_PER_DIM[dim], steps=1, dt=1e-6, load_from='"init.dat"',
        output="{ print_chemical_potential = true, print_chemical_potential_every = 1 }",
    ))
    for i in range(case.n_species):
        traj = load_field(tmp_path / f"chemical_potential_{i}.dat", dim)
        expected = load_field(tmp_path / f"init_{i}_chemical_potential.dat", dim)
        np.testing.assert_allclose(traj, expected, rtol=1e-6)


#
# Allen-Cahn: relaxation towards mu = h
#

@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
@pytest.mark.parametrize("scale", [1.0, 10.0])
def test_allen_cahn_equilibrium(tmp_path, scale, integrator):
    case = CASES["simple"]
    h = -8.0  # mu(rho) = h has a single solution for this model
    expected = wr.solve_density(lambda r: case.model.mu([r])[0], h)
    # the AC relaxation rate scales as M / user_to_internal^2: rescale M to keep the same rate in all cases
    M = 1e-5 * scale**2
    run(tmp_path, 1, case.toml(
        N=16, steps=20000, dt=1.0, initial_density=1e-3, initial_A=0.0, species_evolution='"AC"',
        species_AC_chemical_potential=h, distance_scaling_factor=scale, mobility=f"{{ M = {M} }}",
        integrator=f'"{integrator}"',
    ))
    rho = load_field(tmp_path / "last_0.dat", 1)
    np.testing.assert_allclose(rho, expected, rtol=1e-5)


@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
def test_mixed_allen_cahn_cahn_hilliard(tmp_path, integrator):
    """Only the linker of the saleh model follows AC: the other two densities stay fixed."""
    case = CASES["saleh"]
    h = -12.0
    rho_A, rho_B = 3e-5, 4e-5
    expected = wr.solve_density(lambda r: case.model.mu([rho_A, rho_B, r])[2], h)
    run(tmp_path, 1, case.toml(
        N=16, steps=20000, dt=1.0, initial_density=[rho_A, rho_B, 1e-4], initial_A=0.0,
        species_evolution='["CH", "CH", "AC"]', species_AC_chemical_potential=[0.0, 0.0, h],
        mobility="{ M = 1e-6 }", integrator=f'"{integrator}"',
    ))
    rhos = load_species(tmp_path, "last_", 3, 1)
    np.testing.assert_allclose(rhos[0], rho_A, rtol=1e-6)
    np.testing.assert_allclose(rhos[1], rho_B, rtol=1e-6)
    np.testing.assert_allclose(rhos[2], expected, rtol=1e-5)


def test_allen_cahn_pseudospectral_matches_euler(tmp_path):
    """Mixed CH/AC dynamics from a smooth non-uniform state: the two integrators must follow the same trajectory."""
    case = CASES["saleh"]
    dim = 2
    results = {}
    for integrator in ("euler", "pseudospectral"):
        run(tmp_path / integrator, dim, case.toml(
            N=N_PER_DIM[dim], steps=5000, dt=1e-4, initial_density=case.rho, initial_A=0.3, initial_N_peaks=1,
            species_evolution='["CH", "AC", "AC"]', species_AC_chemical_potential=[0.0, -9.0, -11.0],
            mobility="{ M = 1e-3 }", integrator=f'"{integrator}"', distance_scaling_factor=2.0,
        ))
        results[integrator] = load_species(tmp_path / integrator, "last_", case.n_species, dim)
    init = load_species(tmp_path / "euler", "init_", case.n_species, dim)
    euler, spectral = results["euler"], results["pseudospectral"]
    # the AC species change by a factor of a few and must agree closely
    for s in (1, 2):
        assert max_rel_diff(euler[s], init[s]) > 1.0
        assert max_rel_diff(spectral[s], euler[s]) < 2e-4
    # the CH species changes much less, and the two integrators differ by the error of the finite-difference laplacian
    assert max_rel_diff(spectral[0], euler[0]) < 0.1 * max_rel_diff(euler[0], init[0])
    np.testing.assert_allclose(spectral[0].mean(), init[0].mean(), rtol=1e-6)


#
# Cahn-Hilliard dynamics
#

CH_STEPS = 2000
CH_DIM = 2

DYNAMICS = [
    ("simple", "euler", "constant"),
    ("simple", "pseudospectral", "constant"),
    ("simple", "euler_mobility", "free_energy"),
    ("simple", "pseudospectral_mobility", "free_energy"),
    ("saleh", "euler", "constant"),
    ("saleh", "pseudospectral", "constant"),
    ("generic", "euler", "constant"),
    ("generic", "pseudospectral", "constant"),
    ("generic", "euler_mobility", "free_energy"),
]


def run_dynamics(workdir, case, integrator, mobility, dim=CH_DIM, steps=CH_STEPS, **extra):
    config = dict(
        N=N_PER_DIM[dim], steps=steps, dt=1e-6, initial_density=case.rho, integrator=f'"{integrator}"',
        print_every=steps // 10, mobility=f'{{ type = "{mobility}", M = {1e6 if mobility == "free_energy" else 1.0} }}',
    )
    config.update(extra)
    run(workdir, dim, case.toml(**config))
    init = load_species(workdir, "init_", case.n_species, dim)
    last = load_species(workdir, "last_", case.n_species, dim)
    return init, last


@pytest.mark.parametrize("name,integrator,mobility", DYNAMICS)
def test_cahn_hilliard_dynamics(tmp_path, name, integrator, mobility):
    case = CASES[name]
    init, last = run_dynamics(tmp_path, case, integrator, mobility)

    assert np.all(np.isfinite(last))
    assert np.all(last > 0)
    # the configuration must have evolved, otherwise the following checks are meaningless
    assert max_rel_diff(last, init) > 1e-2
    # mass conservation, species by species (the output has 6 significant digits)
    axes = tuple(range(1, CH_DIM + 1))
    np.testing.assert_allclose(last.sum(axis=axes), init.sum(axis=axes), rtol=2e-6)
    # the free energy never increases
    fe = read_energy(tmp_path)[:, 1]
    assert np.all(np.diff(fe) <= 1e-7 * np.abs(fe[:-1])), f"The free energy increased: {fe}"


def test_zero_density_species(tmp_path):
    """A species with zero density must stay exactly zero, and must not spoil the other species."""
    case = CASES["generic"]
    rhos = random_field(case, CH_DIM, amplitude=0.1)
    rhos[1] = 0.0
    write_species(tmp_path / "init.dat", rhos)
    run(tmp_path, CH_DIM, case.toml(N=N_PER_DIM[CH_DIM], steps=CH_STEPS, dt=1e-6, load_from='"init.dat"'))
    last = load_species(tmp_path, "last_", case.n_species, CH_DIM)
    assert np.all(np.isfinite(last))
    assert np.all(last[1] == 0.0)
    assert max_rel_diff(last[0], rhos[0]) > 1e-3


EQUIVALENT_SIMPLE = Case(
    "generic_wertheim",
    """
[[generic_wertheim.species]]
patches = [0, 0, 0, 0]

[[generic_wertheim.B2s]]
interaction = "0-0"
value = 2190

[[generic_wertheim.deltas]]
interaction = "0-0"
value = 30000.0
""",
    CASES["simple"].model, rho=CASES["simple"].rho, k=CASES["simple"].k,
)

SALEH_NO_B3 = Case(
    "saleh",
    CASES["saleh"].section.replace("B3 = 1e7\n", ""),
    wr.saleh([4, 4, 4], 2190, 30000.0, 20000.0), rho=CASES["saleh"].rho, k=CASES["saleh"].k,
)

EQUIVALENT_SALEH = Case(
    "generic_wertheim",
    """
[[generic_wertheim.species]]
patches = [0, 0, 0, 0]

[[generic_wertheim.species]]
patches = [1, 1, 1, 1]

[[generic_wertheim.species]]
patches = [0, 0, 1, 1]
""" + "".join(f"""
[[generic_wertheim.B2s]]
interaction = "{key}"
value = 2190
""" for key in GENERIC_B2) + """
[[generic_wertheim.deltas]]
interaction = "0-0"
value = 30000.0

[[generic_wertheim.deltas]]
interaction = "1-1"
value = 20000.0
""",
    SALEH_NO_B3.model, rho=SALEH_NO_B3.rho, k=SALEH_NO_B3.k,
)


@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
@pytest.mark.parametrize("pair", ["simple", "saleh"])
def test_equivalent_models(tmp_path, pair, integrator):
    """simple_wertheim and saleh are special cases of generic_wertheim: the trajectories must coincide."""
    specific, generic = (CASES["simple"], EQUIVALENT_SIMPLE) if pair == "simple" else (SALEH_NO_B3, EQUIVALENT_SALEH)
    _, last_specific = run_dynamics(tmp_path / "specific", specific, integrator, "constant")
    _, last_generic = run_dynamics(tmp_path / "generic", generic, integrator, "constant")
    np.testing.assert_allclose(last_generic, last_specific, rtol=1e-5)


#
# Regression tests
#

REGRESSION = [
    ("simple", "euler_mobility", "free_energy"),
    ("saleh", "pseudospectral", "constant"),
    ("generic", "euler", "constant"),
    ("generic", "pseudospectral", "constant"),
]


def regression_file(name, integrator, mobility, species):
    return REF / f"wertheim_{name}_{integrator}_{mobility}_{CH_DIM}D_{species}.dat"


def generate_regression_references(workdir):
    """Run the regression cases and copy their final configurations to the reference directory."""
    import shutil
    for name, integrator, mobility in REGRESSION:
        case_dir = workdir / f"{name}_{integrator}_{mobility}"
        run_dynamics(case_dir, CASES[name], integrator, mobility)
        for i in range(CASES[name].n_species):
            shutil.copy(case_dir / f"last_{i}.dat", regression_file(name, integrator, mobility, i))
            yield regression_file(name, integrator, mobility, i)


@pytest.mark.parametrize("name,integrator,mobility", REGRESSION)
def test_regression(tmp_path, name, integrator, mobility):
    case = CASES[name]
    _, last = run_dynamics(tmp_path, case, integrator, mobility)
    for i in range(case.n_species):
        ref = load_field(regression_file(name, integrator, mobility, i), CH_DIM)
        np.testing.assert_allclose(last[i], ref, rtol=1e-9, atol=0)
