/*
 * GenericWertheim.h
 *
 *  Created on: Feb 19, 2025
 *      Author: lorenzo
 * 
 *  This file implements a generic multi-species Wertheim free-energy model
 *  for associating (patchy) particles.
 *
 *  Each species is characterized by a set of bonding patches. Patches are
 *  identified by integer labels, and bonding between patches is controlled
 *  by a matrix of bonding volumes (delta).
 *
 *  The implementation supports:
 *   - multiple species
 *   - arbitrary patch valence per species
 *   - patch–patch bonding rules
 *   - species-dependent virial coefficients (B2)
 */

#ifndef SRC_MODELS_GENERICWERTHEIM_H_
#define SRC_MODELS_GENERICWERTHEIM_H_

#include "FreeEnergyModel.h"

#include <set>

namespace ch {

/**
 * @brief Representation of a unique patch type within a species.
 *
 * A species may contain multiple identical patches (same patch index).
 * This struct stores:
 *  - idx:          the global patch identifier
 *  - multiplicity: how many times this patch appears on the species
 *
 * Example:
 *   patches = [0, 0, 1]
 *   unique_patches = [{idx=0, multiplicity=2}, {idx=1, multiplicity=1}]
 */
struct UniquePatch {
	int idx;
	int multiplicity;
};

/**
 * @brief Patch-level interaction with another species.
 *
 * This structure is used when iterating over the bonding partners of a
 * given patch type.
 *
 * For a given patch A, a PatchInteraction stores:
 *  - species: index of the interacting species
 *  - patches: list of unique patches on that species that can bond to A,
 *             together with their multiplicities
 *
 * This allows efficient evaluation of the Wertheim mass-action equations.
 */
struct PatchInteraction {
	int species = -1;
	std::vector<UniquePatch> patches;
};

/**
 * @brief Description of a particle species.
 *
 * Each species is defined by:
 *  - a unique species index
 *  - a list of all patches carried by the species (including repetitions)
 *  - a compressed list of unique patches with multiplicities
 *
 * The patch indices refer to a global patch labeling shared by all species.
 */
struct Species {
	int idx;
	int N_unique_patches;

	// list of all patches on the species (may contain repetitions),
	// e.g. [0, 0, 1] for a particle with two patches of type 0 and one of type 1
	std::vector<int> patches;

	// list of unique patches with multiplicities,
	// e.g. [{0,2}, {1,1}] for the example above
	std::vector<UniquePatch> unique_patches;
};

/**
 * @brief Term in the derivative of the free energy with respect to density.
 * 
 * This struct is used to precompute contributions to the fraction of unbonded
 * patches when calculating the free energy and its derivative.
 */
struct Term { 
	int species; 
	int other_patch; 
	double coeff; 
}; 


/**
 * @brief Generic multi-species Wertheim free-energy model.
 *
 * This class implements the bulk free energy and its derivatives for a
 * system of associating particles using Wertheim's first-order thermodynamic
 * perturbation theory.
 *
 * The model supports:
 *  - multiple species with different patch compositions
 *  - arbitrary patch–patch bonding rules
 *  - species-dependent second virial coefficients
 *
 * The class also provides a mobility consistent with diffusive dynamics
 * of conserved densities.
 */
class GenericWertheim final: public FreeEnergyModel {
public:
	GenericWertheim(toml::table &config);
	virtual ~GenericWertheim();
	GenericWertheim(const GenericWertheim &other) = default;
	GenericWertheim(GenericWertheim &&other) = default;

	int N_species() override {
		return _species.size();
	}

	double bonding_free_energy(const SpeciesView<double> &);
	double bulk_free_energy(const SpeciesView<double> &) override;

	void der_bulk_free_energy(field_type *rho, float *rho_der, int vec_size) override;
	void der_bulk_free_energy(const MultiField<double> &rho, MultiField<double> &rho_der) override;

	void set_mobility(const MultiField<double> &rho, double M0, MultiField<double> &mobility) override;

	bool supports_variable_k() const override {
		return true;
	}
	void interfacial_coefficient(const MultiField<double> &rho, MultiField<double> &k, MultiField<double> &k_der) override;
	void interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size) override;

	GET_NAME("Generic Wertheim free energy")

private:
	/// List of species in the system
	std::vector<Species> _species;
	/// Global list of unique patch identifiers appearing in any species
	std::vector<int> _unique_patch_ids;
	/**
	 * For each unique patch, a list of PatchInteraction objects describing
	 * which species and which patches can bond to it.
	 *
	 * Indexed as: _unique_patch_interactions[patch_idx]
	 */
	std::vector<std::vector<PatchInteraction>> _unique_patch_interactions;
	/**
	 * Precomputed terms for calculations of the fraction of unbonded patches
	 *
	 * Indexed as: _terms_per_patch[patch_idx] = list of Term
	 */
	std::vector<std::vector<Term>> _terms_per_patch;
	/**
	 * Bonding volume matrix (delta):
	 *   delta[patch_A * N_patches + patch_B]
	 *
	 * Symmetric, zero if patches do not interact.
	 */
	std::vector<double> _delta;
	/**
	 * Second virial coefficient matrix (B2):
	 *   B2[species_A * N_species + species_B]
	 *
	 * Symmetric in species indices.
	 */
	std::vector<double> _B2;
	/// Total number of distinct patch types in the system
	int _N_patches = 0;
	/**
	 * Same content as _terms_per_patch, but indexed by the position of the patch in _unique_patch_ids
	 * (the "compact" index), with other_patch also stored as a compact index. Used by the Newton solver.
	 */
	struct CompactTerm {
		int species;
		int other;
		double coeff;
	};
	std::vector<std::vector<CompactTerm>> _compact_terms;
	/// Solutions of the mass-action equations of each cell, stored as _all_Xs[idx * _N_patches + patch]
	/// and used as initial guesses at the following step
	std::vector<double> _all_Xs;

	/// Scratch space of the mass-action solver. It carries no state between calls: each thread uses its own
	struct XSolverWorkspace {
		std::vector<double> X, J, dX, X_full;
		/// sizes the buffers for a model with n unique patches and N_patches patch ids (a no-op if already sized)
		void prepare(int n, int N_patches) {
			if((int) X.size() != n) {
				X.resize(n);
				dX.resize(n);
				J.resize(n * n);
			}
			if((int) X_full.size() != N_patches) {
				X_full.resize(N_patches);
			}
		}
	};

	/**
	 * Used only if interfacial.type = "wertheim", all indexed by compact patch indices (n = _unique_patch_ids.size()):
	 *  - _k_delta[i * n + j]: the bonding volume of patches i and j
	 *  - _k_b2[i * n + j]: the square of their bond length
	 *  - _k_n[s * n + i]: the number of patches i of species s
	 */
	std::vector<double> _k_delta, _k_b2, _k_n;
	/// solutions of the mass-action equations used by interfacial_coefficient(), with the same layout as _all_Xs
	std::vector<double> _k_Xs;

	/// Scratch space of _cell_interfacial_coefficient, which carries no state between calls: each thread uses its own
	struct KWorkspace {
		std::vector<double> c, D, G, A, At, J, U, R, dX, dG, dA, P, Q, L, LD;
		std::vector<int> piv_A, piv_At, piv_J;
		void prepare(int n, int N_s) {
			for(auto *v : {&D, &G, &A, &At, &J, &dG, &dA}) {
				v->resize(n * n);
			}
			for(auto *v : {&U, &R, &dX, &P, &Q}) {
				v->resize(N_s * n);
			}
			c.resize(n);
			L.resize(N_s * N_s);
			LD.resize(N_s);
			for(auto *v : {&piv_A, &piv_At, &piv_J}) {
				v->resize(n);
			}
		}
	};

	void _init_interfacial_coefficient(toml::table &config, const std::vector<int> &compact_idx);
	/// k_st and dk_st/drho_u of a single cell, given the solution X (compact indices) of its mass-action equations.
	/// Returns false if k is not positive semi-definite
	bool _cell_interfacial_coefficient(const double *rhos, const double *X, double *k, double *k_der, KWorkspace &ws) const;

	std::pair<int, int> _parse_interaction(std::string int_string, std::string context);
	const toml::table &_as_table(const toml::node &elem, const std::string &array_name);
	void _initial_X_guess(const SpeciesView<double> &rhos, double *Xs) const;
	bool _solve_X_newton(const SpeciesView<double> &rhos, double *Xs, XSolverWorkspace &ws) const;
	void _solve_X_fixed_point(const SpeciesView<double> &rhos, double *Xs) const;
	void _update_X(const SpeciesView<double> &rhos, double *Xs, XSolverWorkspace &ws) const;
	/// true if Xs solve the mass-action equations to round-off precision
	bool _X_solves(const SpeciesView<double> &rhos, const double *Xs) const;
};

} /* namespace ch */

#endif /* SRC_MODELS_GENERICWERTHEIM_H_ */
