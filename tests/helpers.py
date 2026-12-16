"""
Utilities shared by the test modules: locating and running the binaries, reading and writing fields.

The binaries are looked for in $CH_BUILD_DIR/bin (default: <repo>/build/bin).
"""

import os
import subprocess
import textwrap
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
REF = DATA / "reference"

BUILD_DIR = Path(os.environ.get("CH_BUILD_DIR", ROOT / "build")).resolve()
DIMS = (1, 2, 3)


def binary(dim):
    return BUILD_DIR / "bin" / f"ch_{dim}D"


def require_binary(dim):
    path = binary(dim)
    if not path.exists():
        pytest.fail(f"Binary {path} not found: build the code or point CH_BUILD_DIR to a build directory")
    return path


def run(workdir, dim, config, check=True, timeout=600):
    """Write config (a TOML string) to workdir/input.toml and run the dim-dimensional binary in workdir.

    Returns the CompletedProcess. If check is True a failed run fails the test, showing the tail of the output.
    A run that lasts more than timeout seconds always fails the test.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "input.toml").write_text(textwrap.dedent(config))
    try:
        proc = subprocess.run([str(require_binary(dim)), "input.toml"], cwd=workdir, capture_output=True, text=True,
                              timeout=timeout)
    except subprocess.TimeoutExpired:
        pytest.fail(f"Simulation in {workdir} did not finish in {timeout} s")
    if check and proc.returncode != 0:
        tail = "\n".join((proc.stdout + proc.stderr).splitlines()[-20:])
        pytest.fail(f"Simulation in {workdir} failed with exit code {proc.returncode}:\n{tail}")
    return proc


def load_field(path, dim):
    """Load a field written in the native format, returned with shape (N,) * dim."""
    data = np.loadtxt(path, dtype=np.float64, comments="#")
    N = round(data.size ** (1.0 / dim))
    assert N**dim == data.size, f"{path} contains {data.size} values, which is not N^{dim}"
    return data.reshape((N,) * dim)


def load_species(workdir, prefix, n_species, dim, suffix=""):
    """Load the per-species files <prefix><i><suffix>.dat as an array of shape (n_species,) + (N,) * dim."""
    return np.array([load_field(Path(workdir) / f"{prefix}{i}{suffix}.dat", dim) for i in range(n_species)])


def write_species(path, rhos):
    """Write an array of shape (n_species,) + (N,) * dim in the format understood by load_from, at full precision."""
    with open(path, "w") as out:
        for rho in rhos:
            rows = rho.reshape(-1, rho.shape[-1]) if rho.ndim > 1 else rho.reshape(-1, 1)
            np.savetxt(out, rows, fmt="%.17g")


def laplacian(field, dx):
    """Second-order central-difference laplacian on a periodic grid (the same stencil used by the code)."""
    lap = -2.0 * field.ndim * field
    for axis in range(field.ndim):
        lap += np.roll(field, 1, axis) + np.roll(field, -1, axis)
    return lap / dx**2


def forward_gradient_sq(field, dx):
    """|grad field|^2 computed with forward differences (as done by the code when computing the free energy)."""
    return sum(((np.roll(field, -1, axis) - field) / dx) ** 2 for axis in range(field.ndim))


def read_energy(workdir):
    """Load energy.dat: columns are time, free energy per bin, mass per bin, step (and optionally pressure, mu)."""
    return np.atleast_2d(np.loadtxt(Path(workdir) / "energy.dat"))


def max_rel_diff(a, b):
    return np.abs(a - b).max() / np.abs(b).max()
