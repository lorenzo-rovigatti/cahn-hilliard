#include "SimpleWertheim.cuh"

#include <stdio.h>

__device__ float _CUDA_X(float rho, float two_valence_delta) {
	float sqrt_argument = 2.f * two_valence_delta * rho;
	return (sqrt_argument < 1e-3f) ? 1.f - sqrt_argument / 2.f : (-1.f + sqrtf(1.f + 2.f * two_valence_delta * rho)) / (two_valence_delta * rho);
}

__global__ void _compute_mobility(field_type *rho, field_type *mobility, float M0, int grid_size, int valence, float two_valence_delta) {
	if(IND >= grid_size) return;

	float rho_tot = rho[IND];
	float X = _CUDA_X(rho_tot, two_valence_delta);
	float D = M0 * powf(X, (float) valence);

	mobility[IND] = rho_tot * D;
}

// the constant of d/drho of rho log(rho * density_conversion_factor): it does not affect CH dynamics, but it is part
// of the chemical potential imposed in Allen-Cahn runs
__global__ void _compute_der_bulk_free_energy(field_type *rho, float *rho_der, int grid_size, float B2, int valence, float two_valence_delta, float log_density_conversion_factor) {
	if(IND >= grid_size) return;

	float rho_ind = rho[IND];
	float der_f_ref = logf(rho_ind) + log_density_conversion_factor + 2.f * B2 * rho_ind;
	float X = _CUDA_X(rho_ind, two_valence_delta);
	float der_f_bond = valence * logf(X);

	rho_der[IND] = der_f_ref + der_f_bond;
}

// k = k0 / (1 + 4 M Delta rho), see SimpleWertheim::interfacial_coefficient. The density is converted to float only
// after the product with 4 M Delta, which is of order one in the liquid
__global__ void _compute_interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size, float k_zero_density, field_type four_valence_delta) {
	if(IND >= grid_size) return;

	field_type rho_ind = rho[IND];
	// the noise can make the density (slightly) negative: k is constant there, so that it is always finite
	bool positive = rho_ind > (field_type) 0;
	float factor = positive ? 1.f / (1.f + (float) (four_valence_delta * rho_ind)) : 1.f;
	k[IND] = k_zero_density * factor;
	k_der[IND] = positive ? -(float) four_valence_delta * k_zero_density * factor * factor : 0.f;
}

namespace ch {
	void simple_wertheim_interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size, double k_zero_density, double four_valence_delta) {
		const int blocks = grid_size / BLOCK_SIZE + 1;
		_compute_interfacial_coefficient<<<blocks, BLOCK_SIZE>>>(rho, k, k_der, grid_size, k_zero_density, four_valence_delta);
	}

	void simple_wertheim_mobility(field_type *rho, field_type *mobility, double M0, int grid_size, int valence, float two_valence_delta) {
		const int blocks = grid_size / BLOCK_SIZE + 1;
		_compute_mobility<<<blocks, BLOCK_SIZE>>>(rho, mobility, M0, grid_size, valence, two_valence_delta);
	}

    void simple_wertheim_der_bulk_free_energy(field_type *rho, float *rho_der, int grid_size, float B2, int valence, float two_valence_delta, float log_density_conversion_factor) {
        const int blocks = grid_size / BLOCK_SIZE + 1;
        _compute_der_bulk_free_energy<<<blocks, BLOCK_SIZE>>>(rho, rho_der, grid_size, B2, valence, two_valence_delta, log_density_conversion_factor);
    }

}
