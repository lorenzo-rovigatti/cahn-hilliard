/*
 * GenericWertheim.cpp
 *
 *  Created on: Feb 19, 2025
 *      Author: lorenzo
 */

#include "GenericWertheim.h"
#include "../utils/Delta.h"
#include "../utils/strings.h"

#ifndef NOCUDA
#include "../CUDA/models/GenericWertheim.cuh"
#endif

#include <algorithm>
#include <numeric>

namespace ch {

const toml::table &GenericWertheim::_as_table(const toml::node &elem, const std::string &array_name) {
	const toml::table *tbl = elem.as_table();
	if(tbl == nullptr) {
		critical("Each element of the 'generic_wertheim.{}' array should be a table (e.g. {{ interaction = \"0-1\", value = 1.0 }})", array_name);
	}
	return *tbl;
}

GenericWertheim::GenericWertheim(toml::table &config) :
				FreeEnergyModel(config) {

	if(auto arr = config["generic_wertheim"]["species"].as_array()) {
		std::set<int> unique_patches_set;
        for(const auto& elem : *arr) {
			Species new_species;
            new_species.patches = _config_array_values<int>(_as_table(elem, "species"), "patches");
			new_species.idx = _species.size();

			// here we fill the two unique_* vectors by using an auxiliary map
			std::map<int, int> counter;
			for(int val : new_species.patches) {
				counter[val]++;
			}

			for (const auto& [key, count] : counter) {
				UniquePatch up {
					.idx = key, 
					.multiplicity = count};
				new_species.unique_patches.push_back(up);
			}
			new_species.N_unique_patches = new_species.unique_patches.size();

			_species.push_back(new_species);
			unique_patches_set.insert(new_species.patches.begin(), new_species.patches.end());
        }

		_unique_patch_ids.assign(unique_patches_set.begin(), unique_patches_set.end());
		_N_patches = *std::max_element(_unique_patch_ids.begin(), _unique_patch_ids.end()) + 1;
    }
	else {
        critical("Missing 'generic_wertheim.species' array");
    }

	if(auto arr = config["generic_wertheim"]["deltas"].as_array()) {
		_delta.resize(_N_patches * _N_patches, 0.0);
        for(const auto& elem : *arr) {
			auto interaction = _config_value<std::string>(_as_table(elem, "deltas"), "interaction");
			int patch_A, patch_B;
			std::tie(patch_A, patch_B) = _parse_interaction(interaction, "delta");

			double my_delta = Delta(toml::node_view<const toml::node>{ elem }); // the horror
			info("Adding {}-{} interaction with delta = {:.2f}", patch_A, patch_B, my_delta);
			my_delta *= CUB(_user_to_internal);
			_delta[patch_A * _N_patches + patch_B] = _delta[patch_B * _N_patches + patch_A] = my_delta;
		}
    }
	else {
        critical("Missing 'generic_wertheim.deltas' array");
    }

	if(auto arr = config["generic_wertheim"]["B2s"].as_array()) {
		int N_B2 = N_species() * (N_species() + 1) / 2;
		if((int) arr->size() != N_B2) {
			auto base_msg = fmt::format("The number of B2 coefficients specified in the input ({}) is different from the one expected ({}), calculated as N * (N + 1) / 2.", arr->size(), N_B2);
			bool allow_unspecified_B2s = _config_optional_value<bool>(config, "generic_wertheim.allow_unspecified_B2s", false);
			if(allow_unspecified_B2s) {
				warning(base_msg + fmt::format(" The simulation will be run regardless, since you set 'generic_wertheim.allow_unspecified_B2s = true'"));
			}
			else {
				critical(base_msg + fmt::format(" Set 'generic_wertheim.allow_unspecified_B2s = true' to run the simulation regardless"));
			}
		}
		_B2.resize(N_species() * N_species(), 0.0);
		for(const auto& elem : *arr) {
			auto &tbl = _as_table(elem, "B2s");
			auto interaction = _config_value<std::string>(tbl, "interaction");
			int species_A, species_B;
			std::tie(species_A, species_B) = _parse_interaction(interaction, "B2");

			double my_B2 = _config_value<double>(tbl, "value");
			info("Adding {}-{} virial coefficient, B2 = {:.2f}", species_A, species_B, my_B2);
			my_B2 *= CUB(_user_to_internal);
			_B2[species_A * N_species() + species_B] = _B2[species_B * N_species() + species_A] = my_B2;
		}
	}
	else {
		critical("Missing 'generic_wertheim.B2s' array");
	}

	// build the list of patch interactions for each unique patch
	_unique_patch_interactions.resize(_N_patches);
	for(size_t i = 0; i < _unique_patch_ids.size(); i++) {
		int patch = _unique_patch_ids[i];
		std::vector<PatchInteraction> patch_interacting_species;
		for(const auto& other : _species) {
			PatchInteraction interaction;
			for(auto &other_patch : other.unique_patches) {
				if(_delta[patch * _N_patches +  other_patch.idx] > 0.0) {
					interaction.species = other.idx;
					interaction.patches.push_back(other_patch);
				}
			}
			if(interaction.species != -1) {
				patch_interacting_species.push_back(interaction);
			}
		}
		_unique_patch_interactions[patch] = patch_interacting_species;
	}

	// precompute terms for derivative calculations
	_terms_per_patch.resize(_N_patches);
	for(int patch : _unique_patch_ids) {
		auto& out = _terms_per_patch[patch];
		for(auto& interaction : _unique_patch_interactions[patch]) {
			for(auto& op : interaction.patches) {
				const double d = _delta[patch * _N_patches + op.idx];
				out.push_back({interaction.species, op.idx, double(op.multiplicity) * d});
			}
		}
	}

	// the same terms, indexed by compact patch indices
	std::vector<int> compact_idx(_N_patches, -1);
	for(size_t i = 0; i < _unique_patch_ids.size(); i++) {
		compact_idx[_unique_patch_ids[i]] = i;
	}
	_compact_terms.resize(_unique_patch_ids.size());
	for(size_t i = 0; i < _unique_patch_ids.size(); i++) {
		for(const auto &t : _terms_per_patch[_unique_patch_ids[i]]) {
			_compact_terms[i].push_back({t.species, compact_idx[t.other_patch], t.coeff});
		}
	}

	if(has_variable_k()) {
		_init_interfacial_coefficient(config, compact_idx);
	}

#ifndef NOCUDA
	if(this->_use_CUDA) {
		// convert between CPU and CUDA data structures. On the GPU patches are always referred to by their
		// compact index (their position in _unique_patch_ids)
		const int N_unique = _unique_patch_ids.size();
		if(N_unique > GW_MAX_UNIQUE_PATCHES) {
			critical("CUDA simulations support at most {} distinct patch types, found {}", GW_MAX_UNIQUE_PATCHES, N_unique);
		}
		if(N_species() > MAX_N_SPECIES) {
			critical("CUDA simulations support at most {} species, found {}", MAX_N_SPECIES, N_species());
		}

		// each ushort2 stores a unique patch (compact index) and its multiplicity (as the x and y components, respectively)
		std::vector<ushort2> species_patches(N_unique * N_species(), {0, 0});
		for(auto &species : _species) {
			for(int i = 0; i < species.N_unique_patches; i++) {
				auto &patch = species.unique_patches[i];
				ushort2 p({(ushort) compact_idx[patch.idx], (ushort) patch.multiplicity});
				species_patches[species.idx * N_unique + i] = p;
			}
		}

		// dense version of _compact_terms: the mass-action equations read X_i = 1 / (1 + sum_j W_ij X_j), with
		// W_ij = sum_s rho_s C[s][i][j]
		std::vector<double> C(N_species() * N_unique * N_unique, 0.0);
		for(int i = 0; i < N_unique; i++) {
			for(const auto &t : _compact_terms[i]) {
				C[(t.species * N_unique + i) * N_unique + t.other] += t.coeff;
			}
		}

		init_generic_wertheim_symbols(N_species(), N_unique, species_patches, C, _B2);
		if(has_variable_k()) {
			init_generic_wertheim_k_symbols(N_unique, _k_delta, _k_b2, _k_n);
		}
	}
#endif
}

GenericWertheim::~GenericWertheim() {
	
}

std::pair<int, int> GenericWertheim::_parse_interaction(std::string int_string, std::string context) {
	auto split = utils::split(int_string, "-");
	if(split.size() != 2) {
		critical("The following {} interaction specifier is malformed: {}", context, int_string);
	}
	// TODO: check that these are effectively numbers
	int part_A = std::atoi(split[0].c_str());
	int part_B = std::atoi(split[1].c_str());

	return {part_A, part_B};
}

namespace {

/// Solves the n x n system A x = b in place (b is overwritten with x) by Gaussian elimination with partial pivoting.
/// Returns false if the matrix is (numerically) singular.
bool solve_dense(int n, double *A, double *b) {
	for(int col = 0; col < n; col++) {
		int pivot = col;
		for(int row = col + 1; row < n; row++) {
			if(std::fabs(A[row * n + col]) > std::fabs(A[pivot * n + col])) {
				pivot = row;
			}
		}
		if(!(std::fabs(A[pivot * n + col]) > 1e-300)) { // also catches NaNs
			return false;
		}
		if(pivot != col) {
			for(int k = 0; k < n; k++) {
				std::swap(A[col * n + k], A[pivot * n + k]);
			}
			std::swap(b[col], b[pivot]);
		}
		for(int row = col + 1; row < n; row++) {
			double factor = A[row * n + col] / A[col * n + col];
			for(int k = col; k < n; k++) {
				A[row * n + k] -= factor * A[col * n + k];
			}
			b[row] -= factor * b[col];
		}
	}
	for(int row = n - 1; row >= 0; row--) {
		double sum = b[row];
		for(int k = row + 1; k < n; k++) {
			sum -= A[row * n + k] * b[k];
		}
		b[row] = sum / A[row * n + row];
	}
	return true;
}

/// LU factorisation with partial pivoting of the n x n matrix A, in place. Returns false if A is (numerically) singular
bool lu_factor(int n, double *A, int *piv) {
	for(int col = 0; col < n; col++) {
		int pivot = col;
		for(int row = col + 1; row < n; row++) {
			if(std::fabs(A[row * n + col]) > std::fabs(A[pivot * n + col])) {
				pivot = row;
			}
		}
		piv[col] = pivot;
		if(!(std::fabs(A[pivot * n + col]) > 1e-300)) { // also catches NaNs
			return false;
		}
		if(pivot != col) {
			for(int k = 0; k < n; k++) {
				std::swap(A[col * n + k], A[pivot * n + k]);
			}
		}
		for(int row = col + 1; row < n; row++) {
			A[row * n + col] /= A[col * n + col];
			for(int k = col + 1; k < n; k++) {
				A[row * n + k] -= A[row * n + col] * A[col * n + k];
			}
		}
	}
	return true;
}

/// solves A x = b, with A factorised by lu_factor (b is overwritten with x)
void lu_solve(int n, const double *LU, const int *piv, double *b) {
	for(int row = 0; row < n; row++) {
		std::swap(b[row], b[piv[row]]);
		for(int k = 0; k < row; k++) {
			b[row] -= LU[row * n + k] * b[k];
		}
	}
	for(int row = n - 1; row >= 0; row--) {
		for(int k = row + 1; k < n; k++) {
			b[row] -= LU[row * n + k] * b[k];
		}
		b[row] /= LU[row * n + row];
	}
}

/// true if the symmetric n x n matrix k is positive semi-definite, up to a relative tolerance (LDL^T factorisation).
/// L (n x n) and D (n) are scratch space
bool is_positive_semidefinite(int n, const double *k, double *L, double *D) {
	double scale = 0.0;
	for(int i = 0; i < n; i++) {
		scale = std::max(scale, std::fabs(k[i * n + i]));
	}
	const double tolerance = 1e-10 * scale;
	std::fill(L, L + n * n, 0.0);
	for(int j = 0; j < n; j++) {
		double d = k[j * n + j];
		for(int m = 0; m < j; m++) {
			d -= SQR(L[j * n + m]) * D[m];
		}
		if(!(d >= -tolerance)) { // also catches NaNs
			return false;
		}
		D[j] = (d > tolerance) ? d : 0.0;
		for(int i = j + 1; i < n; i++) {
			double v = k[i * n + j];
			for(int m = 0; m < j; m++) {
				v -= L[i * n + m] * L[j * n + m] * D[m];
			}
			if(D[j] == 0.0) {
				// a null direction of a semi-definite matrix cannot be coupled to the others
				if(std::fabs(v) > tolerance) {
					return false;
				}
			}
			else {
				L[i * n + j] = v / D[j];
			}
		}
	}
	return true;
}

} // namespace

void GenericWertheim::_init_interfacial_coefficient(toml::table &config, const std::vector<int> &compact_idx) {
	const int n = _unique_patch_ids.size();
	const int N_s = N_species();

	double bond_length = _config_value<double>(config, "interfacial.bond_length");
	if(bond_length <= 0.0) {
		critical("interfacial.bond_length should be positive");
	}
	std::vector<double> b(n * n, bond_length);
	if(auto arr = config["interfacial"]["bond_lengths"].as_array()) {
		for(const auto &elem : *arr) {
			auto &tbl = _as_table(elem, "bond_lengths");
			int patch_A, patch_B;
			std::tie(patch_A, patch_B) = _parse_interaction(_config_value<std::string>(tbl, "interaction"), "bond length");
			if(patch_A < 0 || patch_A >= _N_patches || patch_B < 0 || patch_B >= _N_patches || compact_idx[patch_A] < 0 || compact_idx[patch_B] < 0) {
				critical("The bond length of the {}-{} interaction refers to a patch that no species carries", patch_A, patch_B);
			}
			double value = _config_value<double>(tbl, "value");
			if(value <= 0.0) {
				critical("The bond length of the {}-{} interaction should be positive", patch_A, patch_B);
			}
			info("Using a bond length of {} for the {}-{} interaction", value, patch_A, patch_B);
			const int i = compact_idx[patch_A], j = compact_idx[patch_B];
			b[i * n + j] = b[j * n + i] = value;
		}
	}

	_k_delta.assign(n * n, 0.0);
	_k_b2.assign(n * n, 0.0);
	for(int i = 0; i < n; i++) {
		for(int j = 0; j < n; j++) {
			_k_delta[i * n + j] = _delta[_unique_patch_ids[i] * _N_patches + _unique_patch_ids[j]];
			_k_b2[i * n + j] = SQR(b[i * n + j] * _user_to_internal);
		}
	}
	_k_n.assign(N_s * n, 0.0);
	for(auto &species : _species) {
		for(auto &patch : species.unique_patches) {
			_k_n[species.idx * n + compact_idx[patch.idx]] = patch.multiplicity;
		}
	}

	// k(rho -> 0) = n (delta o b^2) n^T / 12
	std::vector<double> zeros(N_s, 0.0), ones(n, 1.0), k0(N_s * N_s), k0_der(N_s * N_s * N_s);
	KWorkspace ws;
	ws.prepare(n, N_s);
	bool positive = _cell_interfacial_coefficient(zeros.data(), ones.data(), k0.data(), k0_der.data(), ws);
	std::string k0_str;
	for(int s = 0; s < N_s; s++) {
		k0_str += fmt::format("{}[{}]", (s > 0) ? ", " : "", fmt::join(k0.begin() + s * N_s, k0.begin() + (s + 1) * N_s, ", "));
	}
	info("using a density-dependent interfacial coefficient, k(rho -> 0) = [{}] (internal units)", k0_str);
	if(!positive) {
		warning("k(rho -> 0) is not positive semi-definite: the simulation will stop as soon as k is not positive semi-definite in some cell");
	}
}

/*
 * See docs/density_dependent_k.md. With c_i = sum_s n_si rho_s the density of patches i, D_ij = X_i delta_ij X_j,
 * G = D o b^2 (element-wise product), A = 1 + D diag(c) and U = n A^{-1}:
 *
 *     k = U G U^T / 12.
 *
 * The derivatives follow from those of X, given by the implicit-function theorem applied to the mass-action
 * equations F_i = X_i (1 + sum_j delta_ij c_j X_j) - 1 = 0, and from dU = -U dA A^{-1}:
 *
 *     12 dk = U dG U^T - U dA R - (U dA R)^T, with R = A^{-1} G U^T.
 */
bool GenericWertheim::_cell_interfacial_coefficient(const double *rhos, const double *X, double *k, double *k_der, KWorkspace &ws) const {
	const int n = _unique_patch_ids.size();
	const int N_s = _species.size();

	auto &c = ws.c, &D = ws.D, &G = ws.G, &A = ws.A, &At = ws.At, &J = ws.J, &U = ws.U, &R = ws.R, &dX = ws.dX, &dD = ws.dG, &dA = ws.dA;
	auto &P = ws.P, &Q = ws.Q;
	auto &piv_A = ws.piv_A, &piv_At = ws.piv_At, &piv_J = ws.piv_J;
	std::fill(c.begin(), c.end(), 0.0);

	for(int s = 0; s < N_s; s++) {
		for(int i = 0; i < n; i++) {
			c[i] += std::max(rhos[s], 0.0) * _k_n[s * n + i];
		}
	}
	for(int i = 0; i < n; i++) {
		double sum = 0.0;
		for(int j = 0; j < n; j++) {
			D[i * n + j] = X[i] * _k_delta[i * n + j] * X[j];
			G[i * n + j] = D[i * n + j] * _k_b2[i * n + j];
			A[i * n + j] = At[j * n + i] = (i == j) + D[i * n + j] * c[j];
			J[i * n + j] = X[i] * _k_delta[i * n + j] * c[j];
			sum += _k_delta[i * n + j] * c[j] * X[j];
		}
		J[i * n + i] += 1.0 + sum;
	}
	if(!lu_factor(n, A.data(), piv_A.data()) || !lu_factor(n, At.data(), piv_At.data()) || !lu_factor(n, J.data(), piv_J.data())) {
		return false;
	}

	for(int s = 0; s < N_s; s++) {
		// row s of U: A^T u_s = n_s
		double *u = U.data() + s * n;
		std::copy(_k_n.begin() + s * n, _k_n.begin() + (s + 1) * n, u);
		lu_solve(n, At.data(), piv_At.data(), u);
		// column s of R: A r_s = G u_s
		double *r = R.data() + s * n;
		for(int i = 0; i < n; i++) {
			r[i] = 0.0;
			for(int j = 0; j < n; j++) {
				r[i] += G[i * n + j] * u[j];
			}
		}
		lu_solve(n, A.data(), piv_A.data(), r);
		// dX/drho_s = -J^{-1} dF/drho_s, with dF_i/drho_s = X_i sum_j delta_ij n_sj X_j
		double *dx = dX.data() + s * n;
		for(int i = 0; i < n; i++) {
			dx[i] = 0.0;
			for(int j = 0; j < n; j++) {
				dx[i] -= X[i] * _k_delta[i * n + j] * _k_n[s * n + j] * X[j];
			}
		}
		lu_solve(n, J.data(), piv_J.data(), dx);
	}

	auto bilinear = [n](const double *u, const double *M, const double *v) {
		double res = 0.0;
		for(int i = 0; i < n; i++) {
			for(int j = 0; j < n; j++) {
				res += u[i] * M[i * n + j] * v[j];
			}
		}
		return res;
	};

	for(int s = 0; s < N_s; s++) {
		for(int t = 0; t < N_s; t++) {
			k[s * N_s + t] = bilinear(U.data() + s * n, G.data(), U.data() + t * n) / 12.0;
		}
	}

	for(int u = 0; u < N_s; u++) {
		double *kd = k_der + u * N_s * N_s;
		// the noise can make a density (slightly) negative: k does not depend on it there, as in SimpleWertheim
		if(rhos[u] < 0.0) {
			std::fill(kd, kd + N_s * N_s, 0.0);
			continue;
		}
		const double *dx = dX.data() + u * n;
		for(int i = 0; i < n; i++) {
			for(int j = 0; j < n; j++) {
				dD[i * n + j] = _k_delta[i * n + j] * (dx[i] * X[j] + X[i] * dx[j]);
				dA[i * n + j] = dD[i * n + j] * c[j] + D[i * n + j] * _k_n[u * n + j];
				dD[i * n + j] *= _k_b2[i * n + j]; // dG
			}
		}
		// P = U dG and Q = U dA, so that 12 dk_st = P_s . U_t - Q_s . R_t - Q_t . R_s
		for(int s = 0; s < N_s; s++) {
			for(int j = 0; j < n; j++) {
				double p = 0.0, q = 0.0;
				for(int i = 0; i < n; i++) {
					p += U[s * n + i] * dD[i * n + j];
					q += U[s * n + i] * dA[i * n + j];
				}
				P[s * n + j] = p;
				Q[s * n + j] = q;
			}
		}
		for(int s = 0; s < N_s; s++) {
			for(int t = s; t < N_s; t++) {
				double value = 0.0;
				for(int j = 0; j < n; j++) {
					value += P[s * n + j] * U[t * n + j] - Q[s * n + j] * R[t * n + j] - Q[t * n + j] * R[s * n + j];
				}
				kd[s * N_s + t] = kd[t * N_s + s] = value / 12.0;
			}
		}
	}

	return is_positive_semidefinite(N_s, k, ws.L.data(), ws.LD.data());
}

void GenericWertheim::interfacial_coefficient(const MultiField<double> &rho, MultiField<double> &k, MultiField<double> &k_der) {
	const int N_bins = rho.bins();
	const int N_s = N_species();
	const int n = _unique_patch_ids.size();
	const bool cold_start = (_k_Xs.size() != (size_t) N_bins * _N_patches);
	if(cold_start) {
		_k_Xs.assign((size_t) N_bins * _N_patches, 1.0);
	}

	int bad_cell = -1;
	#pragma omp parallel
	{
		XSolverWorkspace ws;
		KWorkspace k_ws;
		k_ws.prepare(n, N_s);
		std::vector<double> rhos(N_s), X(n), cell_k(N_s * N_s), cell_k_der(N_s * N_s * N_s);

		#pragma omp for schedule(static) reduction(max:bad_cell)
		for(int idx = 0; idx < N_bins; idx++) {
			for(int s = 0; s < N_s; s++) {
				rhos[s] = std::max(rho(idx, s), 0.0);
			}
			SpeciesView<double> view(rhos.data(), 1, N_s);
			double *Xs = _k_Xs.data() + (size_t) idx * _N_patches;
			// in a time step der_bulk_free_energy has just solved the same equations (if no density is negative)
			if(_all_Xs.size() == _k_Xs.size()) {
				std::copy_n(_all_Xs.data() + (size_t) idx * _N_patches, _N_patches, Xs);
			}
			else if(cold_start) {
				_initial_X_guess(view, Xs);
			}
			if(!_X_solves(view, Xs)) {
				_update_X(view, Xs, ws);
			}
			for(int i = 0; i < n; i++) {
				X[i] = Xs[_unique_patch_ids[i]];
			}

			for(int s = 0; s < N_s; s++) {
				rhos[s] = rho(idx, s);
			}
			if(!_cell_interfacial_coefficient(rhos.data(), X.data(), cell_k.data(), cell_k_der.data(), k_ws)) {
				bad_cell = std::max(bad_cell, idx);
			}
			for(int c = 0; c < N_s * N_s; c++) {
				k(idx, c) = cell_k[c];
			}
			for(int c = 0; c < N_s * N_s * N_s; c++) {
				k_der(idx, c) = cell_k_der[c];
			}
		}
	}

	if(bad_cell >= 0) {
		std::vector<double> rhos(N_s);
		for(int s = 0; s < N_s; s++) {
			rhos[s] = rho(bad_cell, s);
		}
		critical("The density-dependent interfacial coefficient is not positive semi-definite in cell {} (densities: {}): "
			"the square-gradient expansion breaks down, as happens when patches bond mostly to patches of other types",
			bad_cell, fmt::join(rhos, ", "));
	}
}

void GenericWertheim::interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size) {
#ifndef NOCUDA
	// whether k is positive semi-definite is not checked on the GPU, but it is checked every time the free energy is
	// printed, since that is computed on the CPU
	if(!generic_wertheim_interfacial_coefficient(rho, k, k_der, grid_size)) {
		critical("On the GPU the interfacial coefficient can be computed only after the chemical potential");
	}
#endif
}

/**
 * Initial guess for the fractions of unbonded patches: each patch type is treated as if it bonded only to
 * partners having its own X, i.e. X = 1 / (1 + a X) with a = sum_t rho_t coeff_t, whose solution is
 * X = 2 / (1 + sqrt(1 + 4a)). The guess is exact for systems with a single, self-bonding patch type.
 */
void GenericWertheim::_initial_X_guess(const SpeciesView<double> &rhos, double *Xs) const {
	for(size_t i = 0; i < _unique_patch_ids.size(); i++) {
		double a = 0.0;
		for(const auto &t : _compact_terms[i]) {
			a += rhos[t.species] * t.coeff;
		}
		Xs[_unique_patch_ids[i]] = (a > 0.0) ? 2.0 / (1.0 + std::sqrt(1.0 + 4.0 * a)) : 1.0;
	}
}

/**
 * Solves the mass-action equations F_p(X) = X_p (1 + sum_t rho_t coeff_t X_t) - 1 = 0 with Newton's method,
 * starting from the values contained in Xs. Steps are shortened so that the Xs stay positive, and the Xs are
 * capped at 1. Returns false (leaving Xs untouched) if the iteration does not converge.
 */
bool GenericWertheim::_solve_X_newton(const SpeciesView<double> &rhos, double *Xs, XSolverWorkspace &ws) const {
	// relative to X. Convergence is quadratic, so once a step of relative size delta has been applied the error is
	// O(delta^2) ~ 1e-16: with warm starts most cells converge after a single step
	constexpr double tolerance = 1e-8;
	constexpr int max_iter = 50;

	const int n = _unique_patch_ids.size();
	ws.prepare(n, _N_patches);
	double *X = ws.X.data();
	double *J = ws.J.data();
	double *dX = ws.dX.data();

	for(int i = 0; i < n; i++) {
		X[i] = Xs[_unique_patch_ids[i]];
	}

	for(int iter = 0; iter < max_iter; iter++) {
		std::fill(J, J + n * n, 0.0);
		for(int i = 0; i < n; i++) {
			double sum = 0.0;
			for(const auto &t : _compact_terms[i]) {
				const double w = rhos[t.species] * t.coeff;
				sum += w * X[t.other];
				J[i * n + t.other] += X[i] * w;
			}
			J[i * n + i] += 1.0 + sum;
			dX[i] = 1.0 - X[i] * (1.0 + sum); // -F
		}

		if(!solve_dense(n, J, dX)) {
			return false;
		}

		double alpha = 1.0;
		for(int i = 0; i < n; i++) {
			if(X[i] + dX[i] <= 0.0) {
				alpha = std::min(alpha, -0.5 * X[i] / dX[i]);
			}
		}

		bool converged = (alpha == 1.0);
		for(int i = 0; i < n; i++) {
			double step = alpha * dX[i];
			if(!(std::fabs(step) <= tolerance * X[i])) { // also catches NaNs
				converged = false;
			}
			X[i] = std::min(X[i] + step, 1.0);
		}

		if(converged) {
			for(int i = 0; i < n; i++) {
				Xs[_unique_patch_ids[i]] = X[i];
			}
			return true;
		}
	}

	return false;
}

/// Fallback solver: plain fixed-point iteration of X_p = 1 / (1 + sum_t rho_t coeff_t X_t)
void GenericWertheim::_solve_X_fixed_point(const SpeciesView<double> &rhos, double *Xs) const {
	double tolerance = 1e-8;
	int max_iter = 10000;

	for(int iter = 0; iter < max_iter; iter++) {
		double max_delta = 0.0;

		for(int patch : _unique_patch_ids) {
			double sum = 0.0;
			for(const auto& t : _terms_per_patch[patch]) {
				const double rho = rhos[t.species];
				if(rho != 0.0) {
					sum += rho * Xs[t.other_patch] * t.coeff;
				}
			}

			double new_X = 1.0 / (1.0 + sum);
			max_delta = std::max(max_delta, std::fabs(new_X - Xs[patch]));
			Xs[patch] = new_X;
		}

		if(max_delta < tolerance) {
			return;
		}
	}
}

bool GenericWertheim::_X_solves(const SpeciesView<double> &rhos, const double *Xs) const {
	for(size_t i = 0; i < _unique_patch_ids.size(); i++) {
		double sum = 0.0;
		for(const auto &t : _compact_terms[i]) {
			sum += rhos[t.species] * t.coeff * Xs[_unique_patch_ids[t.other]];
		}
		const double X = Xs[_unique_patch_ids[i]];
		if(!(std::fabs(X * (1.0 + sum) - 1.0) < 1e-12)) { // also catches NaNs
			return false;
		}
	}
	return true;
}

void GenericWertheim::_update_X(const SpeciesView<double> &rhos, double *Xs, XSolverWorkspace &ws) const {
	if(!_solve_X_newton(rhos, Xs, ws)) {
		_initial_X_guess(rhos, Xs);
		_solve_X_fixed_point(rhos, Xs);
	}
}

double GenericWertheim::bonding_free_energy(const SpeciesView<double> &rhos) {
	thread_local XSolverWorkspace ws; // scratch space only, no state is carried between calls
	ws.prepare(_unique_patch_ids.size(), _N_patches);
	std::fill(ws.X_full.begin(), ws.X_full.end(), 1.0);
	double *Xs = ws.X_full.data();
	_initial_X_guess(rhos, Xs);
	_update_X(rhos, Xs, ws);

	double bonding_fe = 0;
	for(auto &species : _species) {
		double species_fe = 0;
		for(auto &patch : species.unique_patches) {
			species_fe += patch.multiplicity * (std::log(Xs[patch.idx]) - Xs[patch.idx] / 2.0 + 0.5);
		}
		bonding_fe += rhos[species.idx] * species_fe;
	}
	
	return bonding_fe;
}

double GenericWertheim::bulk_free_energy(const SpeciesView<double> &rhos) {
	double rho = std::accumulate(rhos.begin(), rhos.end(), 0.);

	double mixing_S = 0.;
	double B2_contrib = 0.;
	for(int i = 0; i < N_species(); i++) {
		double x_i = rhos[i] / rho;
		mixing_S += (x_i > 0.0) ? x_i * std::log(x_i) : 0.0;
		for(int j = 0; j < N_species(); j++) {
			B2_contrib += rhos[i] * rhos[j] * _B2[i * N_species() + j];
		}
	}
	double f_ref = rho * (std::log(rho * _density_conversion_factor) - 1.0 + mixing_S) + B2_contrib;

	return f_ref + bonding_free_energy(rhos);
}

void GenericWertheim::der_bulk_free_energy(const MultiField<double> &rho, MultiField<double> &rho_der) {
	const int N_bins = rho.bins();
	const int N_s = N_species();
	// the first time around (or if the grid changes) there is no previous solution to start from
	const bool cold_start = (_all_Xs.size() != (size_t) N_bins * _N_patches);
	if(cold_start) {
		_all_Xs.assign((size_t) N_bins * _N_patches, 1.0);
	}

	#pragma omp parallel
	{
		XSolverWorkspace ws;
		std::vector<double> log_Xs(_N_patches, 0.0);

		#pragma omp for schedule(static)
		for(int idx = 0; idx < N_bins; idx++) {
			auto rhos = rho.species_view(idx);
			double *Xs = _all_Xs.data() + (size_t) idx * _N_patches;
			if(cold_start) {
				_initial_X_guess(rhos, Xs);
			}
			_update_X(rhos, Xs, ws);
			// precompute log(Xs) for efficiency
			for(int patch : _unique_patch_ids) {
				log_Xs[patch] = std::log(Xs[patch]);
			}
			for(int species = 0; species < N_s; species++) {
				// early return if the species has zero density
				if(rhos[species] != 0.) {
					double B2_contrib = 0.;
					for(int other_species = 0; other_species < N_s; other_species++) {
						B2_contrib += 2.0 * rhos[other_species] * _B2[species * N_s + other_species];
					}
					double der_f_ref = std::log(rhos[species]) + _log_density_conversion_factor + B2_contrib;
					
					double der_f_bond = 0.0;
					for(auto &patch : _species[species].unique_patches) {
						der_f_bond += patch.multiplicity * log_Xs[patch.idx];
					}
					rho_der(idx, species) = der_f_ref + der_f_bond;
				}
				else {
					// avoid leaving stale values behind; the CUDA implementation uses the same convention
					rho_der(idx, species) = 0.;
				}
			}
		}
	}
}

void GenericWertheim::der_bulk_free_energy(field_type *rho, float *rho_der, int vec_size) {
#ifndef NOCUDA
	generic_wertheim_der_bulk_free_energy(rho, rho_der, vec_size, _log_density_conversion_factor);
#endif
}

void GenericWertheim::set_mobility(const MultiField<double> &rho, double M0, MultiField<double> &mobility) {
	const int N_bins = rho.bins();
	#pragma omp parallel for schedule(static)
	for(int idx = 0; idx < N_bins; idx++) {
		auto rhos = rho.species_view(idx);
		const double *Xs = _all_Xs.data() + (size_t) idx * _N_patches;
		for(int species = 0; species < N_species(); species++) {
			double D = M0;
			for(auto &patch : _species[species].unique_patches) {
				D *= pow(Xs[patch.idx], (double) patch.multiplicity);
			}

			double rho = rhos[species];
			mobility(idx, species) = rho * D; // See Dhont 1996, eq 9.32 (page 577), generalised (by me) to multiple species
		}
    }
}

} /* namespace ch */
