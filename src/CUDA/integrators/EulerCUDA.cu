/*
 * EulerCUDA.cu
 *
 * Created on: 3/29/2024
 *     Author: Lorenzo
*/

#include "EulerCUDA.h"

#include "../grid_utils.cuh"

__constant__ int c_N[1]; // number of bins along each direction
__constant__ int c_size[1]; // size of the grid of a single species (N**d)
__constant__ int c_N_species[1];
__constant__ int c_grid_size[1]; // size of the arrays, size * N_species
__constant__ int c_bits[1];
__constant__ float c_k_laplacian[MAX_N_SPECIES]; // surface tension parameter for each species
__constant__ bool c_is_AC[MAX_N_SPECIES]; // true for the species that follow Allen-Cahn dynamics
__constant__ float c_AC_mu[MAX_N_SPECIES]; // the chemical potential imposed on the Allen-Cahn species

template<int dims> 
__global__ void _Euler_add_surface_term_kernel(field_type *rho, float *rho_der, float dx) {
    if(IND >= c_grid_size[0]) return;

	int species = IND / c_size[0];
    rho_der[IND] -= 2.f * c_k_laplacian[species] * _cell_laplacian<dims>(c_size[0], c_N[0], c_bits[0], rho, IND, dx);
}

template<int dims> 
__global__ void _Euler_integrate_kernel(field_type *rho, float *rho_der, float dx, float dt, float M) {
    if(IND >= c_grid_size[0]) return;

    int species = IND / c_size[0];
    if(!c_is_AC[species]) {
        rho[IND] += (field_type) M * (field_type) _cell_laplacian<dims>(c_size[0], c_N[0], c_bits[0], rho_der, IND, dx) * (field_type) dt;
    }
    else {
        // Allen-Cahn: relaxation towards mu = h, with rho_der = mu
        rho[IND] -= (field_type) M * (field_type) (rho_der[IND] - c_AC_mu[species]) * (field_type) dt;
    }
}

namespace ch {

template<int dims>
EulerCUDA<dims>::EulerCUDA(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
        CUDAIntegrator<dims>(sim_state, model, config) {
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N, &this->_N_per_dim, sizeof(int)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_size, &this->_N_bins, sizeof(int)));
    int N_species = model->N_species();
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N_species, &N_species, sizeof(int)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_grid_size, &this->_grid_size, sizeof(int)));
    int bits = (int) std::log2(this->_N_per_dim);
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_bits, &bits, sizeof(int)));

    std::vector<float> k_laplacian(
        this->_k_laplacian.begin(),
        this->_k_laplacian.begin() + model->N_species()
    );
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_laplacian, k_laplacian.data(), k_laplacian.size() * sizeof(float)));

    bool is_AC[MAX_N_SPECIES] = {false};
    float AC_mu[MAX_N_SPECIES] = {0.f};
    for(int s = 0; s < N_species; s++) {
        is_AC[s] = this->_is_AC(s);
        AC_mu[s] = this->_species_AC_chemical_potential[s];
    }
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_is_AC, is_AC, sizeof(is_AC)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_AC_mu, AC_mu, sizeof(AC_mu)));
}

template<int dims>
EulerCUDA<dims>::~EulerCUDA() {

}

template<int dims>
void EulerCUDA<dims>::evolve() {
    this->_model->der_bulk_free_energy(this->_d_rho, this->_d_rho_der, this->_grid_size);

    const int blocks = this->_grid_size / BLOCK_SIZE + 1;
    _Euler_add_surface_term_kernel<dims><<<blocks, BLOCK_SIZE>>>(this->_d_rho, this->_d_rho_der, this->_dx);
    double M = this->_sim_state.mobility(0, 0); // constant mobility
    _Euler_integrate_kernel<dims><<<blocks, BLOCK_SIZE>>>(this->_d_rho, this->_d_rho_der, this->_dx, this->_dt, M);

    this->_output_ready = false;
}

template class EulerCUDA<1>;
template class EulerCUDA<2>;
template class EulerCUDA<3>;

} /* namespace ch */
