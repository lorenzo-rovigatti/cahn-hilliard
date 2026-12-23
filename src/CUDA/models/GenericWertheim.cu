#include "GenericWertheim.cuh"

#include <stdio.h>

__constant__ int c_N_species[1];
__constant__ int c_N_unique_patches[1];
/// C[s][i][j], padded to GW_MAX_UNIQUE_PATCHES x GW_MAX_UNIQUE_PATCHES for each species (see init_generic_wertheim_symbols)
__constant__ float c_C[MAX_N_SPECIES * GW_MAX_UNIQUE_PATCHES * GW_MAX_UNIQUE_PATCHES];

/**
 * Solves the NP x NP system A x = b in place (b is overwritten with x) by Gaussian elimination with partial pivoting.
 * All the loops have compile-time bounds and are unrolled, so that A and b can live in registers: the pivot row is
 * brought into place with a sequence of conditional swaps rather than by indexing with a run-time row index.
 * Returns false if the matrix is (numerically) singular.
 */
template<int NP>
__device__ bool _solve_dense(float (&A)[NP][NP], float (&b)[NP]) {
	#pragma unroll
	for(int col = 0; col < NP; col++) {
		#pragma unroll
		for(int row = col + 1; row < NP; row++) {
			if(fabsf(A[row][col]) > fabsf(A[col][col])) {
				#pragma unroll
				for(int k = 0; k < NP; k++) {
					float tmp = A[col][k];
					A[col][k] = A[row][k];
					A[row][k] = tmp;
				}
				float tmp = b[col];
				b[col] = b[row];
				b[row] = tmp;
			}
		}
		if(!(fabsf(A[col][col]) > 1e-30f)) { // also catches NaNs
			return false;
		}
		float inv_pivot = 1.f / A[col][col];
		#pragma unroll
		for(int row = col + 1; row < NP; row++) {
			float factor = A[row][col] * inv_pivot;
			#pragma unroll
			for(int k = col; k < NP; k++) {
				A[row][k] -= factor * A[col][k];
			}
			b[row] -= factor * b[col];
		}
	}
	#pragma unroll
	for(int row = NP - 1; row >= 0; row--) {
		float sum = b[row];
		#pragma unroll
		for(int k = row + 1; k < NP; k++) {
			sum -= A[row][k] * b[k];
		}
		b[row] = sum / A[row][row];
	}
	return true;
}

/**
 * Solves the mass-action equations X_i (1 + sum_j W_ij X_j) = 1 of a cell, with W_ij = sum_s rho_s C[s][i][j], using
 * Newton's method (see GenericWertheim::_solve_X_newton for the CPU version). NP >= N_unique_patches is a compile-time
 * size: the extra patches i >= N_unique_patches have W_ij = W_ji = 0 and X_i = 1, and do not affect the others.
 *
 * X is stored as X[i * grid_size + cell], with i the compact patch index. If cold_start is true the content of X is
 * ignored and the iteration starts from the solution of the single-patch problem.
 */
template<int NP>
__global__ void _generic_wertheim_newton_X(const field_type *rho, int grid_size, float *X, bool cold_start) {
	const int cell = IND;
	if(cell >= grid_size) return;

	// relative to X. Convergence is quadratic, so the error after the last step is O(tolerance^2): smaller than the
	// float round-off
	const float tolerance = 1e-5f;
	const int max_iter = 50;
	const int n = c_N_unique_patches[0];

	float W[NP][NP];
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		#pragma unroll
		for(int j = 0; j < NP; j++) {
			W[i][j] = 0.f;
		}
	}
	for(int s = 0; s < c_N_species[0]; s++) {
		const float rho_s = (float) rho[s * grid_size + cell];
		if(rho_s != 0.f) {
			#pragma unroll
			for(int i = 0; i < NP; i++) {
				#pragma unroll
				for(int j = 0; j < NP; j++) {
					W[i][j] += rho_s * c_C[(s * GW_MAX_UNIQUE_PATCHES + i) * GW_MAX_UNIQUE_PATCHES + j];
				}
			}
		}
	}

	// initial guess (also used to restart the fixed-point fallback): X = 1 / (1 + a X), with a = sum_j W_ij
	float guess[NP];
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		float a = 0.f;
		#pragma unroll
		for(int j = 0; j < NP; j++) {
			a += W[i][j];
		}
		guess[i] = (a > 0.f) ? 2.f / (1.f + sqrtf(1.f + 4.f * a)) : 1.f;
	}

	float x[NP];
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		x[i] = (i < n && !cold_start) ? X[i * grid_size + cell] : guess[i];
	}

	bool converged = false;
	for(int iter = 0; iter < max_iter && !converged; iter++) {
		float A[NP][NP], b[NP];
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			float sum = 0.f;
			#pragma unroll
			for(int j = 0; j < NP; j++) {
				sum += W[i][j] * x[j];
				A[i][j] = x[i] * W[i][j];
			}
			A[i][i] += 1.f + sum;
			b[i] = 1.f - x[i] * (1.f + sum); // -F
		}

		if(!_solve_dense<NP>(A, b)) {
			break;
		}

		// shorten the step so that X stays positive
		float alpha = 1.f;
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			if(x[i] + b[i] <= 0.f) {
				alpha = fminf(alpha, -0.5f * x[i] / b[i]);
			}
		}

		converged = (alpha == 1.f);
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			float step = alpha * b[i];
			if(!(fabsf(step) <= tolerance * x[i])) { // also catches NaNs
				converged = false;
			}
			x[i] = fminf(x[i] + step, 1.f);
		}
	}

	if(!converged) {
		// fallback: plain fixed-point iteration, starting from the initial guess
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			x[i] = guess[i];
		}
		for(int iter = 0; iter < 10000; iter++) {
			float max_delta = 0.f;
			#pragma unroll
			for(int i = 0; i < NP; i++) {
				float sum = 0.f;
				#pragma unroll
				for(int j = 0; j < NP; j++) {
					sum += W[i][j] * x[j];
				}
				float new_X = 1.f / (1.f + sum);
				max_delta = fmaxf(max_delta, fabsf(new_X - x[i]));
				x[i] = new_X;
			}
			if(max_delta < 1e-6f) {
				break;
			}
		}
	}

	#pragma unroll
	for(int i = 0; i < NP; i++) {
		if(i < n) {
			X[i * grid_size + cell] = x[i];
		}
	}
}

// the constant of d/drho of rho log(rho * density_conversion_factor): it does not affect CH dynamics, but it is part
// of the chemical potential imposed in Allen-Cahn runs
__global__ void _compute_generic_wertheim_der_bulk_free_energy(field_type *rho, float *rho_der, int vec_size, float *B2, ushort2 *species_patches, float *X, float log_density_conversion_factor) {
	if(IND >= vec_size) return;

	int grid_size = vec_size / c_N_species[0];
	int species = IND / grid_size;
    int rel_idx = IND % grid_size;

	float rho_species = (float) rho[species * grid_size + rel_idx];
	if(rho_species == 0.f) {
		// the chemical potential of a species with zero density is not defined: we set it to zero, as the CPU version does
		rho_der[IND] = 0.f;
		return;
	}
	float B2_contrib = 0.f;
	for(int other_species = 0; other_species < c_N_species[0]; other_species++) {
		float rho_other_species = (float) rho[other_species * grid_size + rel_idx];
		B2_contrib += 2.f * rho_other_species * B2[species * c_N_species[0] + other_species];
	}
	float der_f_ref = logf(rho_species) + log_density_conversion_factor + B2_contrib;

	float der_f_bond = 0.f;
	for(int p = 0; p < c_N_unique_patches[0]; p++) {
		ushort2 patch = species_patches[species * c_N_unique_patches[0] + p];
		if(patch.y > 0) {
			float patch_X = X[patch.x * grid_size + rel_idx];
			der_f_bond += patch.y * logf(patch_X);
		}
	}

	rho_der[IND] = der_f_ref + der_f_bond;
}

/// used only by the density-dependent interfacial coefficient, padded as c_C: the bonding volume and the squared bond
/// length of each pair of (compact) patches, and the number of patches of each species
__constant__ float c_k_delta[GW_MAX_UNIQUE_PATCHES * GW_MAX_UNIQUE_PATCHES];
__constant__ float c_k_b2[GW_MAX_UNIQUE_PATCHES * GW_MAX_UNIQUE_PATCHES];
__constant__ float c_k_n[MAX_N_SPECIES * GW_MAX_UNIQUE_PATCHES];

/// Gauss-Jordan inversion with partial pivoting, unrolled as _solve_dense. A is destroyed. Returns false if A is
/// (numerically) singular
template<int NP>
__device__ bool _invert(float (&A)[NP][NP], float (&inv)[NP][NP]) {
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		#pragma unroll
		for(int j = 0; j < NP; j++) {
			inv[i][j] = (i == j) ? 1.f : 0.f;
		}
	}
	#pragma unroll
	for(int col = 0; col < NP; col++) {
		#pragma unroll
		for(int row = col + 1; row < NP; row++) {
			if(fabsf(A[row][col]) > fabsf(A[col][col])) {
				#pragma unroll
				for(int k = 0; k < NP; k++) {
					float tmp = A[col][k];
					A[col][k] = A[row][k];
					A[row][k] = tmp;
					tmp = inv[col][k];
					inv[col][k] = inv[row][k];
					inv[row][k] = tmp;
				}
			}
		}
		if(!(fabsf(A[col][col]) > 1e-30f)) { // also catches NaNs
			return false;
		}
		const float inv_pivot = 1.f / A[col][col];
		#pragma unroll
		for(int k = 0; k < NP; k++) {
			A[col][k] *= inv_pivot;
			inv[col][k] *= inv_pivot;
		}
		#pragma unroll
		for(int row = 0; row < NP; row++) {
			if(row != col) {
				const float factor = A[row][col];
				#pragma unroll
				for(int k = 0; k < NP; k++) {
					A[row][k] -= factor * A[col][k];
					inv[row][k] -= factor * inv[col][k];
				}
			}
		}
	}
	return true;
}

/**
 * k_st(rho) and dk_st/drho_u of each cell, from the X computed by the last call to _generic_wertheim_newton_X. See
 * GenericWertheim::_cell_interfacial_coefficient for the algorithm and FreeEnergyModel::interfacial_coefficient for
 * the layout of k and k_der. The extra patches i >= N_unique_patches have no bonds and no effect.
 */
template<int NP>
__global__ void _generic_wertheim_interfacial_coefficient(const field_type *rho, const float *X, float *k, float *k_der, int size) {
	const int cell = IND;
	if(cell >= size) return;

	const int n = c_N_unique_patches[0];
	const int N_s = c_N_species[0];
	const int k_size = N_s * N_s;

	float x[NP], c[NP];
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		x[i] = (i < n) ? X[i * size + cell] : 1.f;
		c[i] = 0.f;
	}
	float rhos[MAX_N_SPECIES];
	for(int s = 0; s < N_s; s++) {
		rhos[s] = (float) rho[s * size + cell];
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			c[i] += fmaxf(rhos[s], 0.f) * c_k_n[s * GW_MAX_UNIQUE_PATCHES + i];
		}
	}

	float D[NP][NP], G[NP][NP], A[NP][NP], J[NP][NP];
	#pragma unroll
	for(int i = 0; i < NP; i++) {
		float sum = 0.f;
		#pragma unroll
		for(int j = 0; j < NP; j++) {
			const float delta = c_k_delta[i * GW_MAX_UNIQUE_PATCHES + j];
			D[i][j] = x[i] * delta * x[j];
			G[i][j] = D[i][j] * c_k_b2[i * GW_MAX_UNIQUE_PATCHES + j];
			A[i][j] = ((i == j) ? 1.f : 0.f) + D[i][j] * c[j];
			J[i][j] = x[i] * delta * c[j];
			sum += delta * c[j] * x[j];
		}
		J[i][i] += 1.f + sum;
	}

	float A_inv[NP][NP], J_inv[NP][NP];
	if(!_invert<NP>(A, A_inv) || !_invert<NP>(J, J_inv)) {
		// cannot happen for non-negative densities, since A and J are diagonally dominant
		for(int comp = 0; comp < k_size; comp++) {
			k[comp * size + cell] = NAN;
		}
		return;
	}

	// U = n A^-1, R = A^-1 G U^T (stored as rows) and dX/drho_s = -J^-1 dF/drho_s
	float U[MAX_N_SPECIES][NP], R[MAX_N_SPECIES][NP], dX[MAX_N_SPECIES][NP];
	for(int s = 0; s < N_s; s++) {
		float GU[NP], dF[NP];
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			U[s][i] = 0.f;
			#pragma unroll
			for(int j = 0; j < NP; j++) {
				U[s][i] += c_k_n[s * GW_MAX_UNIQUE_PATCHES + j] * A_inv[j][i];
			}
		}
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			GU[i] = 0.f;
			dF[i] = 0.f;
			#pragma unroll
			for(int j = 0; j < NP; j++) {
				GU[i] += G[i][j] * U[s][j];
				dF[i] += c_k_delta[i * GW_MAX_UNIQUE_PATCHES + j] * c_k_n[s * GW_MAX_UNIQUE_PATCHES + j] * x[j];
			}
			dF[i] *= x[i];
		}
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			R[s][i] = 0.f;
			dX[s][i] = 0.f;
			#pragma unroll
			for(int j = 0; j < NP; j++) {
				R[s][i] += A_inv[i][j] * GU[j];
				dX[s][i] -= J_inv[i][j] * dF[j];
			}
		}
	}

	for(int s = 0; s < N_s; s++) {
		for(int t = 0; t < N_s; t++) {
			float value = 0.f;
			#pragma unroll
			for(int i = 0; i < NP; i++) {
				#pragma unroll
				for(int j = 0; j < NP; j++) {
					value += U[s][i] * G[i][j] * U[t][j];
				}
			}
			k[(s * N_s + t) * size + cell] = value / 12.f;
		}
	}

	for(int u = 0; u < N_s; u++) {
		float *kd = k_der + u * k_size * size;
		// the noise can make a density (slightly) negative: k does not depend on it there, as on the CPU
		if(rhos[u] < 0.f) {
			for(int comp = 0; comp < k_size; comp++) {
				kd[comp * size + cell] = 0.f;
			}
			continue;
		}
		float dG[NP][NP], dA[NP][NP];
		#pragma unroll
		for(int i = 0; i < NP; i++) {
			#pragma unroll
			for(int j = 0; j < NP; j++) {
				const float dD = c_k_delta[i * GW_MAX_UNIQUE_PATCHES + j] * (dX[u][i] * x[j] + x[i] * dX[u][j]);
				dA[i][j] = dD * c[j] + D[i][j] * c_k_n[u * GW_MAX_UNIQUE_PATCHES + j];
				dG[i][j] = dD * c_k_b2[i * GW_MAX_UNIQUE_PATCHES + j];
			}
		}
		for(int s = 0; s < N_s; s++) {
			for(int t = s; t < N_s; t++) {
				float value = 0.f;
				#pragma unroll
				for(int i = 0; i < NP; i++) {
					#pragma unroll
					for(int j = 0; j < NP; j++) {
						value += U[s][i] * dG[i][j] * U[t][j] - U[s][i] * dA[i][j] * R[t][j] - U[t][i] * dA[i][j] * R[s][j];
					}
				}
				kd[(s * N_s + t) * size + cell] = kd[(t * N_s + s) * size + cell] = value / 12.f;
			}
		}
	}
}

namespace ch {
	float *d_B2;
	ushort2 *d_species_patches;
	float *d_X = nullptr;
	int h_N_species, h_N_unique_patches; // needed to allocate d_X and to choose the kernel

	void init_generic_wertheim_symbols(int N_species, int N_unique_patches, const std::vector<ushort2> &species_patches,
		const std::vector<double> &C, const std::vector<double> &B2) {

		h_N_species = N_species;
		h_N_unique_patches = N_unique_patches;

		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N_species, &N_species, sizeof(int)));
		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N_unique_patches, &N_unique_patches, sizeof(int)));

		// pad C to GW_MAX_UNIQUE_PATCHES x GW_MAX_UNIQUE_PATCHES per species
		std::vector<float> padded_C(MAX_N_SPECIES * GW_MAX_UNIQUE_PATCHES * GW_MAX_UNIQUE_PATCHES, 0.f);
		for(int s = 0; s < N_species; s++) {
			for(int i = 0; i < N_unique_patches; i++) {
				for(int j = 0; j < N_unique_patches; j++) {
					padded_C[(s * GW_MAX_UNIQUE_PATCHES + i) * GW_MAX_UNIQUE_PATCHES + j] = C[(s * N_unique_patches + i) * N_unique_patches + j];
				}
			}
		}
		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_C, padded_C.data(), padded_C.size() * sizeof(float)));

		std::vector<float> B2_float(B2.begin(), B2.end());
		CUDA_SAFE_CALL(cudaMalloc((void **) &d_B2, B2_float.size() * sizeof(float)));
		CUDA_SAFE_CALL(cudaMemcpy(d_B2, B2_float.data(), B2_float.size() * sizeof(float), cudaMemcpyHostToDevice));

		CUDA_SAFE_CALL(cudaMalloc((void **) &d_species_patches, species_patches.size() * sizeof(ushort2)));
		CUDA_SAFE_CALL(cudaMemcpy(d_species_patches, species_patches.data(), species_patches.size() * sizeof(ushort2), cudaMemcpyHostToDevice));
	}

	void init_generic_wertheim_k_symbols(int N_unique_patches, const std::vector<double> &delta, const std::vector<double> &b2, const std::vector<double> &n) {
		std::vector<float> padded_delta(GW_MAX_UNIQUE_PATCHES * GW_MAX_UNIQUE_PATCHES, 0.f), padded_b2(padded_delta);
		for(int i = 0; i < N_unique_patches; i++) {
			for(int j = 0; j < N_unique_patches; j++) {
				padded_delta[i * GW_MAX_UNIQUE_PATCHES + j] = delta[i * N_unique_patches + j];
				padded_b2[i * GW_MAX_UNIQUE_PATCHES + j] = b2[i * N_unique_patches + j];
			}
		}
		std::vector<float> padded_n(MAX_N_SPECIES * GW_MAX_UNIQUE_PATCHES, 0.f);
		for(int s = 0; s < h_N_species; s++) {
			for(int i = 0; i < N_unique_patches; i++) {
				padded_n[s * GW_MAX_UNIQUE_PATCHES + i] = n[s * N_unique_patches + i];
			}
		}
		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_delta, padded_delta.data(), padded_delta.size() * sizeof(float)));
		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_b2, padded_b2.data(), padded_b2.size() * sizeof(float)));
		CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_n, padded_n.data(), padded_n.size() * sizeof(float)));
	}

	template<int NP>
	void _launch_interfacial_coefficient(field_type *rho, float *k, float *k_der, int size) {
		const int blocks = size / BLOCK_SIZE + 1;
		_generic_wertheim_interfacial_coefficient<NP><<<blocks, BLOCK_SIZE>>>(rho, d_X, k, k_der, size);
	}

	bool generic_wertheim_interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size) {
		if(d_X == nullptr) {
			return false;
		}
		const int size = grid_size / h_N_species;
		switch(h_N_unique_patches) {
		case 1: _launch_interfacial_coefficient<1>(rho, k, k_der, size); break;
		case 2: _launch_interfacial_coefficient<2>(rho, k, k_der, size); break;
		case 3: _launch_interfacial_coefficient<3>(rho, k, k_der, size); break;
		case 4: _launch_interfacial_coefficient<4>(rho, k, k_der, size); break;
		case 5: case 6: _launch_interfacial_coefficient<6>(rho, k, k_der, size); break;
		case 7: case 8: _launch_interfacial_coefficient<8>(rho, k, k_der, size); break;
		default: _launch_interfacial_coefficient<GW_MAX_UNIQUE_PATCHES>(rho, k, k_der, size); break;
		}
		return true;
	}

	template<int NP>
	void _launch_newton_X(field_type *rho, int grid_size, bool cold_start) {
		const int blocks = grid_size / BLOCK_SIZE + 1;
		_generic_wertheim_newton_X<NP><<<blocks, BLOCK_SIZE>>>(rho, grid_size, d_X, cold_start);
	}

    void generic_wertheim_der_bulk_free_energy(field_type *rho, float *rho_der, int vec_size, float log_density_conversion_factor) {
		int grid_size = vec_size / h_N_species;

		bool cold_start = false;
		if(d_X == nullptr) {
			int X_size = grid_size * h_N_unique_patches;
			CUDA_SAFE_CALL(cudaMalloc((void **) &d_X, X_size * sizeof(float)));
			cold_start = true;
		}

		// the kernel is compiled for a few sizes: the smallest one that fits is used
		switch(h_N_unique_patches) {
		case 1: _launch_newton_X<1>(rho, grid_size, cold_start); break;
		case 2: _launch_newton_X<2>(rho, grid_size, cold_start); break;
		case 3: _launch_newton_X<3>(rho, grid_size, cold_start); break;
		case 4: _launch_newton_X<4>(rho, grid_size, cold_start); break;
		case 5: case 6: _launch_newton_X<6>(rho, grid_size, cold_start); break;
		case 7: case 8: _launch_newton_X<8>(rho, grid_size, cold_start); break;
		default: _launch_newton_X<GW_MAX_UNIQUE_PATCHES>(rho, grid_size, cold_start); break;
		}

		// compute the derivative of the free energy
        const int c_blocks = vec_size / BLOCK_SIZE + 1;
        _compute_generic_wertheim_der_bulk_free_energy<<<c_blocks, BLOCK_SIZE>>>(rho, rho_der, vec_size, d_B2, d_species_patches, d_X, log_density_conversion_factor);
    }

}
