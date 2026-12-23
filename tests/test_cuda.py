"""
CUDA tests: every run is performed twice with the same binary, with use_CUDA = false and true, and the final
configurations are compared.

The whole module is skipped if the binaries were compiled without CUDA or no GPU is usable. The CUDA kernels compute
the chemical potential in single precision, so the two runs agree to ~1e-5 (relative) in double-field builds. Builds
compiled with -DCUDA_FIELD_FLOAT (detected from CMakeCache.txt) get a larger tolerance. Both can be overridden by
setting $CH_CUDA_RTOL.
"""

import os

import numpy as np
import pytest

from helpers import BUILD_DIR, DIMS, load_species, max_rel_diff, read_energy, run, write_species
from test_wertheim import CASES, N_PER_DIM, random_field
from test_variable_k import config as variable_k_base_config
from test_variable_k import generic_config as generic_k_config
from test_wertheim import random_field as generic_random_field


def _is_float_build():
    cache = BUILD_DIR / "CMakeCache.txt"
    return cache.exists() and "CUDA_FIELD_FLOAT" in cache.read_text()


RTOL = float(os.environ.get("CH_CUDA_RTOL", 2e-4 if _is_float_build() else 2e-5))
# a run must change the configuration by much more than RTOL for the comparison to be meaningful
MIN_EVOLUTION = 20 * RTOL


@pytest.fixture(scope="module", autouse=True)
def cuda_available(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("cuda_probe")
    proc = run(workdir, 1, LANDAU.format(N=16, steps=1, extra="use_CUDA = true"), check=False)
    if proc.returncode != 0:
        reason = [line for line in (proc.stdout + proc.stderr).splitlines() if "critical" in line or "rror" in line]
        pytest.skip(f"CUDA runs are not possible with the binaries in {BUILD_DIR}: {' | '.join(reason)[-300:]}")


LANDAU = """
free_energy = "landau"
N = {N}
steps = {steps}
dt = 0.001
dx = 1.0
k = 1.0
initial_density = 0.01
seed = 123456
{extra}

[landau]
epsilon = 0.9
"""


def run_cpu_and_gpu(tmp_path, dim, n_species, make_config):
    """make_config(use_CUDA) returns the TOML text. Returns the init, CPU and GPU final configurations."""
    results = {}
    for use_cuda in (False, True):
        workdir = tmp_path / ("gpu" if use_cuda else "cpu")
        run(workdir, dim, make_config("true" if use_cuda else "false"))
        results[use_cuda] = load_species(workdir, "last_", n_species, dim)
    init = load_species(tmp_path / "cpu", "init_", n_species, dim)
    return init, results[False], results[True]


def check_agreement(init, cpu, gpu, conserved=None, rtol=RTOL):
    """conserved lists the species whose mass must be conserved (default: all of them)"""
    assert np.all(np.isfinite(gpu)), "The GPU run produced NaNs or infinities"
    evolution = max_rel_diff(cpu, init)
    assert evolution > MIN_EVOLUTION, f"The configuration barely evolved ({evolution:.1e}), the test is meaningless"
    for species, (c, g) in enumerate(zip(cpu, gpu)):
        diff = max_rel_diff(g, c)
        assert diff < rtol, f"Species {species}: GPU and CPU differ by {diff:.1e} (relative), tolerance {rtol:.1e}"
    # mass conservation on the GPU, species by species
    conserved = list(range(len(init))) if conserved is None else conserved
    axes = tuple(range(1, init.ndim))
    np.testing.assert_allclose(gpu[conserved].sum(axis=axes), init[conserved].sum(axis=axes), rtol=1e-5)


LANDAU_N = {1: 64, 2: 64, 3: 32}


@pytest.mark.parametrize("dim", [1, 2, 3])
@pytest.mark.parametrize("integrator", ["euler", "euler_mobility", "pseudospectral", "pseudospectral_mobility"])
def test_landau(tmp_path, integrator, dim):
    def make_config(use_cuda):
        return LANDAU.format(N=LANDAU_N[dim], steps=2000, extra=f'use_CUDA = {use_cuda}\nintegrator = "{integrator}"')

    check_agreement(*run_cpu_and_gpu(tmp_path, dim, 1, make_config))


WERTHEIM = [
    # per-species k
    ("generic", "euler", "constant"),
    ("generic", "euler_mobility", "constant"),
    ("generic", "pseudospectral", "constant"),
    # B3 term
    ("saleh", "euler", "constant"),
    ("saleh", "pseudospectral", "constant"),
    ("simple", "euler", "constant"),
    ("simple", "pseudospectral", "constant"),
    # the only model with a CUDA free-energy mobility
    ("simple", "euler_mobility", "free_energy"),
]
WERTHEIM_DIM = 2
WERTHEIM_STEPS = 5000


@pytest.mark.parametrize("name,integrator,mobility", WERTHEIM)
def test_wertheim(tmp_path, name, integrator, mobility):
    case = CASES[name]
    M = 1e6 if mobility == "free_energy" else 1.0

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=1e-6, initial_density=case.rho, use_CUDA=use_cuda,
            integrator=f'"{integrator}"', mobility=f'{{ type = "{mobility}", M = {M} }}',
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config))


@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
@pytest.mark.parametrize("dt,M", [(1e-6, 1.0), (1e-4, 1e-3)])
def test_smooth_state(tmp_path, integrator, dt, M):
    """A smooth initial state (a single sinusoidal peak) evolves slowly, so any error that accumulates step after
    step is not masked by a large evolution, as it is when starting from random fields. A single-precision
    denominator in the semi-implicit update of the pseudospectral integrator once gave errors of ~1e-4 here."""
    case = CASES["saleh"]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=dt, initial_density=case.rho, initial_A=0.3,
            initial_N_peaks=1, use_CUDA=use_cuda, integrator=f'"{integrator}"',
            mobility=f'{{ type = "constant", M = {M} }}',
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config))


@pytest.mark.parametrize("name", ["generic", "saleh"])
def test_single_precision_inverse_fft(tmp_path, name):
    """The opt-in single-precision inverse transform of the CUDA pseudospectral integrator."""
    case = CASES[name]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=1e-6, initial_density=case.rho, use_CUDA=use_cuda,
            integrator='"pseudospectral"', pseudospectral="{ single_precision_inverse_fft = true }",
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config))


def test_dealiasing(tmp_path):
    """pseudospectral.use_dealias must be honoured by the CUDA integrator too."""
    # a deep quench from a strongly modulated state: the nonlinear term populates the high-k modes, so that the filter
    # has an effect
    def make_config(use_cuda, dealias="true"):
        extra = f'use_CUDA = {use_cuda}\nintegrator = "pseudospectral"\npseudospectral = {{ use_dealias = {dealias} }}'
        return LANDAU.format(N=64, steps=200, extra=extra).replace("dt = 0.001", "dt = 0.01").replace(
            "initial_density = 0.01", "initial_density = 0.0\ninitial_A = 0.5")

    init, cpu, gpu = run_cpu_and_gpu(tmp_path, 2, 1, make_config)
    check_agreement(init, cpu, gpu)
    # if the GPU ignored the filter it would differ from the CPU by as much as the filter changes the result
    run(tmp_path / "no_dealias", 2, make_config("false", dealias="false"))
    no_dealias = load_species(tmp_path / "no_dealias", "last_", 1, 2)
    assert max_rel_diff(no_dealias, cpu) > 10 * max_rel_diff(gpu, cpu)


@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
@pytest.mark.parametrize("smooth", [False, True], ids=["random", "smooth"])
def test_allen_cahn(tmp_path, integrator, smooth):
    """Mixed CH/AC dynamics. distance_scaling_factor != 1 checks that the GPU chemical potential contains the same
    constant (the log of the density conversion factor) as the CPU one, which matters for AC species only. The smooth
    initial state evolves slowly, so that errors accumulated step after step are not masked (see test_smooth_state)"""
    case = CASES["saleh"]
    initial = {"initial_A": 0.3, "initial_N_peaks": 1} if smooth else {}

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=1e-4, initial_density=case.rho,
            species_evolution='["CH", "AC", "AC"]', species_AC_chemical_potential=[0.0, -9.0, -11.0],
            mobility="{ M = 1e-3 }", distance_scaling_factor=2.0, use_CUDA=use_cuda, integrator=f'"{integrator}"',
            **initial,
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config), conserved=[0])


@pytest.mark.parametrize("integrator", ["euler", "pseudospectral"])
def test_zero_density_species(tmp_path, integrator):
    """A species with zero density must stay zero on the GPU too, without generating NaNs."""
    case = CASES["generic"]
    rhos = random_field(case, WERTHEIM_DIM, amplitude=0.1)
    rhos[1] = 0.0
    write_species(tmp_path / "init.dat", rhos)

    def make_config(use_cuda):
        return case.toml(N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=1e-6,
                         load_from=f'"{tmp_path / "init.dat"}"', use_CUDA=use_cuda, integrator=f'"{integrator}"')

    init, cpu, gpu = run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config)
    assert np.all(np.abs(gpu[1]) < 1e-30)
    check_agreement(init[[0, 2]], cpu[[0, 2]], gpu[[0, 2]])


# density-dependent mobilities and interfacial coefficient

MOBILITIES = {
    "constant": '{ type = "constant", M = 1.0 }',
    "linear": '{ type = "linear", D = 2e4 }',
    "regularised": '{ type = "regularised", M = 2.0, rho_min = 5e-5 }',
    "free_energy": '{ type = "free_energy", M = 1e6 }',
}
# the largest dt for which both integrators are stable with all the mobilities above and a constant k
MOBILITY_DT = {"euler_mobility": 1e-6, "pseudospectral_mobility": 1e-5}


@pytest.mark.parametrize("integrator", ["euler_mobility", "pseudospectral_mobility"])
@pytest.mark.parametrize("mobility", list(MOBILITIES))
def test_mobility(tmp_path, mobility, integrator):
    """Density-dependent mobilities with a constant k. distance_scaling_factor != 1 checks the scaling of the
    parameters of the mobilities"""
    case = CASES["simple"]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=MOBILITY_DT[integrator], initial_density=case.rho,
            use_CUDA=use_cuda, integrator=f'"{integrator}"', mobility=MOBILITIES[mobility], distance_scaling_factor=2.0,
            pseudospectral="{ S = 5000.0 }",
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config))


@pytest.mark.parametrize("dim", DIMS)
def test_pseudospectral_mobility_dims(tmp_path, dim):
    """The components of the fluxes of all the species are transformed together: check the layout in 1D, 2D and 3D,
    with two species"""
    case = CASES["saleh"]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[dim], steps=2000, dt=1e-5, initial_density=case.rho, use_CUDA=use_cuda,
            integrator='"pseudospectral_mobility"', mobility='{ type = "linear", D = 2e4 }',
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, dim, case.n_species, make_config))


def test_pseudospectral_mobility_dealiasing(tmp_path):
    """pseudospectral.use_dealias must be honoured by the CUDA integrator too. It acts on the variable-mobility part of
    the flux only, and it matters only if the high-k modes are populated: start from a rough configuration"""
    case = CASES["simple"]
    write_species(tmp_path / "init.dat", random_field(case, WERTHEIM_DIM, amplitude=0.9))

    def make_config(use_cuda, dealias="true"):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=100, dt=1e-5, load_from=f'"{tmp_path / "init.dat"}"', use_CUDA=use_cuda,
            integrator='"pseudospectral_mobility"', mobility='{ type = "linear", D = 2e4 }',
            pseudospectral=f"{{ S = 5000.0, use_dealias = {dealias} }}",
        )

    init, cpu, gpu = run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config)
    check_agreement(init, cpu, gpu)
    run(tmp_path / "no_dealias", WERTHEIM_DIM, make_config("false", dealias="false"))
    no_dealias = load_species(tmp_path / "no_dealias", "last_", case.n_species, WERTHEIM_DIM)
    assert max_rel_diff(no_dealias, cpu) > 1000 * max_rel_diff(gpu, cpu)


@pytest.mark.parametrize("mobility", list(MOBILITIES))
def test_face_fluxes(tmp_path, mobility):
    """pseudospectral.face_fluxes = true with a constant k"""
    case = CASES["simple"]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[WERTHEIM_DIM], steps=WERTHEIM_STEPS, dt=1e-5, initial_density=case.rho, use_CUDA=use_cuda,
            integrator='"pseudospectral_mobility"', mobility=MOBILITIES[mobility], distance_scaling_factor=2.0,
            pseudospectral="{ S = 5000.0, face_fluxes = true }",
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, WERTHEIM_DIM, case.n_species, make_config))


@pytest.mark.parametrize("dim", DIMS)
def test_face_fluxes_dims(tmp_path, dim):
    """pseudospectral.face_fluxes = true with two species, in 1D, 2D and 3D"""
    case = CASES["saleh"]

    def make_config(use_cuda):
        return case.toml(
            N=N_PER_DIM[dim], steps=2000, dt=1e-5, initial_density=case.rho, use_CUDA=use_cuda,
            integrator='"pseudospectral_mobility"', mobility='{ type = "linear", D = 2e4 }',
            pseudospectral="{ face_fluxes = true }",
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, dim, case.n_species, make_config))


def variable_k_config(dim, integrator, dt, steps, mobility, use_cuda, extra=""):
    return variable_k_base_config(dim, f"""
steps = {steps}
initial_density = 5e-5
initial_A = 0.1
use_CUDA = {use_cuda}
mobility = {mobility}
pseudospectral = {{ S = 5000.0 }}
{extra}
""", integrator=integrator, dt=dt)


@pytest.mark.parametrize("dim", DIMS)
@pytest.mark.parametrize("mobility", ["constant", "linear"])
@pytest.mark.parametrize("integrator,dt", [("euler_mobility", 1e-5), ("pseudospectral_mobility", 1e-4)])
def test_variable_k(tmp_path, integrator, dt, mobility, dim):
    """interfacial.type = "wertheim". distance_scaling_factor != 1 checks the scaling of k on the GPU"""
    def make_config(use_cuda):
        return variable_k_config(dim, integrator, dt, 4000, MOBILITIES[mobility], use_cuda, "distance_scaling_factor = 2.0")

    check_agreement(*run_cpu_and_gpu(tmp_path, dim, 1, make_config))


@pytest.mark.parametrize("dim", DIMS)
@pytest.mark.parametrize("integrator,dt", [("euler_mobility", 1e-6), ("pseudospectral_mobility", 1e-4)])
def test_generic_variable_k(tmp_path, integrator, dt, dim):
    """generic_wertheim with interfacial.type = "wertheim": k is a matrix, which couples the species"""
    rhos = generic_random_field(CASES["generic"], dim)
    write_species(tmp_path / "init.dat", rhos)

    def make_config(use_cuda):
        return generic_k_config(
            dim, steps=2000, dt=dt, load_from=f'"{tmp_path / "init.dat"}"', use_CUDA=use_cuda, integrator=f'"{integrator}"',
            mobility='{ type = "linear", D = 2e4 }', pseudospectral="{ S = 5000.0 }", distance_scaling_factor=2.0,
        )

    check_agreement(*run_cpu_and_gpu(tmp_path, dim, 3, make_config))


def test_variable_k_large_dt(tmp_path):
    """The GPU version of test_variable_k.test_semi_implicit_large_dt: with a dt 500 times larger than the one used by
    euler_mobility the system phase separates, conserving mass and never increasing the free energy, and the GPU and
    CPU trajectories agree. The two agree to the precision of the output until the spinodal instability sets in, which
    amplifies the differences due to the single-precision chemical potential: they grow to ~4e-5 as max(rho) / <rho>
    grows from 1 to 6, hence the larger tolerance"""
    def make_config(use_cuda):
        return variable_k_config(2, "pseudospectral_mobility", 5e-3, 4000, '{ type = "linear", D = 2865.0 }', use_cuda,
                                 "print_every = 100")

    init, cpu, gpu = run_cpu_and_gpu(tmp_path, 2, 1, make_config)
    check_agreement(init, cpu, gpu, rtol=max(RTOL, 1e-4))
    energy = read_energy(tmp_path / "gpu")
    assert np.all(np.isfinite(energy))
    np.testing.assert_allclose(energy[:, 2], energy[0, 2], rtol=1e-5)
    assert np.all(np.diff(energy[:, 1]) <= 0.0)
    assert gpu.min() > 0.0
    assert gpu.max() > 5.0 * gpu.mean()  # the system has phase separated


@pytest.mark.parametrize("config, message", [
    (variable_k_config(1, "euler", 1e-5, 1, MOBILITIES["constant"], "true"), "constant interfacial coefficient"),
    (variable_k_config(1, "pseudospectral", 1e-5, 1, MOBILITIES["constant"], "true"), "constant interfacial coefficient"),
    (variable_k_config(1, "pseudospectral_mobility", 1e-5, 1, MOBILITIES["linear"], "true").replace(
        "S = 5000.0", "S = 5000.0, use_gmres = true"), "use_gmres"),
    (CASES["simple"].toml(N=16, steps=1, dt=1e-5, initial_density=[5e-5], use_CUDA="true",
                          integrator='"euler_mobility"', mobility='{ type = "gel", phi_critical = 0.1, c_0 = 1.0, M_c = 1.0 }',
                          landau="{ epsilon = 0.9 }"), "not supported in CUDA"),
])
def test_unsupported(tmp_path, config, message):
    proc = run(tmp_path, 1, config, check=False)
    assert proc.returncode != 0
    assert message in proc.stdout + proc.stderr

