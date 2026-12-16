"""
Independent Python implementation of the Wertheim free energies, used as a reference by the tests.

Everything is in user units and in units of k_B T. All the Wertheim models of the code (simple_wertheim, saleh,
generic_wertheim) are written here as instances of a single generic model, defined by

* the list of patches of each species (a patch is identified by an integer type);
* the bonding volumes delta[(a, b)] between patch types a and b;
* the matrix of second virial coefficients B2[i][j], and an optional third virial coefficient B3 that multiplies
  rho_tot^3 / 2.

The free energy density is

    beta f = sum_i rho_i (ln rho_i - 1) + sum_ij B2_ij rho_i rho_j + B3 rho^3 / 2
             + sum_i rho_i sum_{a in i} (ln X_a - X_a / 2 + 1 / 2),

where X_a = 1 / (1 + sum_j rho_j sum_{b in j} delta_ab X_b) is the probability that a patch of type a is not bonded.
The chemical potential is mu_i = ln rho_i + 2 sum_j B2_ij rho_j + 3 B3 rho^2 / 2 + sum_{a in i} ln X_a.
"""

from dataclasses import dataclass, field

import numpy as np

K_B = 1.9872036  # cal / (mol K), as in Delta.cpp


def dna_delta(T, deltaH, deltaS, salt=1.0, sticky_size=6):
    """Bonding volume of a DNA sticky end, same formula (and units) of src/utils/Delta.cpp."""
    deltaS_salt = 0.368 * (sticky_size - 1.0) * np.log(salt)
    deltaG = deltaH - T * (deltaS + deltaS_salt)
    return 1.6606 * np.exp(-deltaG / (K_B * T))


@dataclass
class WertheimModel:
    patches: list  # patches[i] is the list of patch types of species i
    delta: dict  # delta[(a, b)], symmetric: one of (a, b) and (b, a) is enough
    B2: np.ndarray  # n_species x n_species
    B3: float = 0.0
    _delta_matrix: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self.B2 = np.asarray(self.B2, dtype=np.float64)
        n_types = max(max(p) for p in self.patches) + 1
        self._delta_matrix = np.zeros((n_types, n_types))
        for (a, b), d in self.delta.items():
            self._delta_matrix[a, b] = self._delta_matrix[b, a] = d

    @property
    def n_species(self):
        return len(self.patches)

    def X(self, rhos, tol=1e-14, max_iter=100000):
        """Fraction of unbonded patches for each patch type; rhos has shape (n_species, ...)."""
        rhos = np.asarray(rhos, dtype=np.float64)
        n_types = self._delta_matrix.shape[0]
        # number density of patches of each type
        patch_density = np.zeros((n_types,) + rhos.shape[1:])
        for i, species_patches in enumerate(self.patches):
            for a in species_patches:
                patch_density[a] += rhos[i]

        Xs = np.ones_like(patch_density)
        for _ in range(max_iter):
            new_Xs = 1.0 / (1.0 + np.einsum("ab,b...->a...", self._delta_matrix, patch_density * Xs))
            # damping guarantees convergence also for strongly bonded states
            new_Xs = 0.5 * (Xs + new_Xs)
            if np.abs(new_Xs - Xs).max() < tol:
                return new_Xs
            Xs = new_Xs
        raise RuntimeError("The Wertheim mass-action equations did not converge")

    def mu(self, rhos):
        """Bulk chemical potential of each species, shape (n_species, ...)."""
        rhos = np.asarray(rhos, dtype=np.float64)
        rho_tot = rhos.sum(axis=0)
        log_Xs = np.log(self.X(rhos))
        mu = np.empty_like(rhos)
        for i, species_patches in enumerate(self.patches):
            mu[i] = np.log(rhos[i]) + 2.0 * np.einsum("j,j...->...", self.B2[i], rhos) + 1.5 * self.B3 * rho_tot**2
            mu[i] += sum(log_Xs[a] for a in species_patches)
        return mu

    def f(self, rhos):
        """Bulk free energy density."""
        rhos = np.asarray(rhos, dtype=np.float64)
        rho_tot = rhos.sum(axis=0)
        Xs = self.X(rhos)
        f = np.einsum("i...,ij,j...->...", rhos, self.B2, rhos) + 0.5 * self.B3 * rho_tot**3
        for i, species_patches in enumerate(self.patches):
            f += rhos[i] * (np.log(rhos[i]) - 1.0)
            f += rhos[i] * sum(np.log(Xs[a]) - 0.5 * Xs[a] + 0.5 for a in species_patches)
        return f


def simple_wertheim(valence, B2, delta):
    return WertheimModel(patches=[[0] * valence], delta={(0, 0): delta}, B2=[[B2]])


def saleh(valence, B2, delta_AA, delta_BB, B3=0.0):
    half = valence[2] // 2
    return WertheimModel(
        patches=[[0] * valence[0], [1] * valence[1], [0] * half + [1] * half],
        delta={(0, 0): delta_AA, (1, 1): delta_BB},
        B2=np.full((3, 3), B2),
        B3=B3,
    )


def solve_density(mu_of_rho, target_mu, rho_min=1e-12, rho_max=1.0):
    """Find rho such that mu_of_rho(rho) = target_mu by bisection in log(rho).

    The caller must make sure that there is a single crossing in [rho_min, rho_max].
    """
    lo, hi = np.log(rho_min), np.log(rho_max)
    assert mu_of_rho(np.exp(lo)) < target_mu < mu_of_rho(np.exp(hi))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mu_of_rho(np.exp(mid)) < target_mu:
            lo = mid
        else:
            hi = mid
    return np.exp(0.5 * (lo + hi))
