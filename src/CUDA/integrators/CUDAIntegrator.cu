/*
 * CUDAIntegrator.cu
 *
 * Created on: 3/29/2024
 *     Author: Lorenzo
*/

#include "CUDAIntegrator.h"

#include "../grid_utils.cuh"

template<int dims>
__global__ void _add_interfacial_potential_kernel(const field_type *rho, const float *k, const float *k_der, float *rho_der, int size, int grid_size, int bits, float dx, int N_species) {
    if(IND >= grid_size) return;

    rho_der[IND] += _cell_interfacial_potential<dims>(size, bits, rho, k, k_der, IND, dx, N_species);
}

namespace ch {

template<int dims>
CUDAIntegrator<dims>::CUDAIntegrator(SimulationState<dims> &sim_state,FreeEnergyModel *model, toml::table &config) : 
        Integrator<dims>(sim_state, model, config) {
    _grid_size = this->_N_bins * model->N_species();

    this->_d_vec_size = this->_N_bins * model->N_species() * sizeof(field_type);
	int d_der_vec_size = this->_N_bins * model->N_species() * sizeof(float);

	this->info("Size of the CUDA direct-space vectors: {} ({} bytes)", this->_N_bins * model->N_species(), this->_d_vec_size);

	this->_h_rho = MultiField<field_type>(this->_N_bins, model->N_species());
	CUDA_SAFE_CALL(cudaMalloc((void **) &sim_state.CUDA_rho, this->_d_vec_size));
    this->_d_rho = sim_state.CUDA_rho;

	CUDA_SAFE_CALL(cudaMalloc((void **) &this->_d_rho_der, d_der_vec_size)); // always float

    this->_h_mobility = MultiField<field_type>(this->_N_bins, model->N_species());
    CUDA_SAFE_CALL(cudaMalloc((void **) &sim_state.CUDA_mobility, this->_d_vec_size));
    this->_d_mobility = sim_state.CUDA_mobility;

    if(model->has_variable_k()) {
        // k is a N_species x N_species matrix and k_der a N_species^3 tensor in each bin
        const size_t N_s = model->N_species();
        CUDA_SAFE_CALL(cudaMalloc((void **) &this->_d_k, sizeof(float) * this->_N_bins * N_s * N_s));
        CUDA_SAFE_CALL(cudaMalloc((void **) &this->_d_k_der, sizeof(float) * this->_N_bins * N_s * N_s * N_s));
    }

    _CPU_GPU();
}

template<int dims>
CUDAIntegrator<dims>::~CUDAIntegrator() {
    CUDA_SAFE_CALL(cudaFree(this->_sim_state.CUDA_rho));
    CUDA_SAFE_CALL(cudaFree(this->_d_rho_der));
    CUDA_SAFE_CALL(cudaFree(this->_sim_state.CUDA_mobility));
    if(_d_k != nullptr) {
        CUDA_SAFE_CALL(cudaFree(_d_k));
        CUDA_SAFE_CALL(cudaFree(_d_k_der));
    }
}

template<int dims>
void CUDAIntegrator<dims>::_add_variable_k_potential() {
    this->_model->interfacial_coefficient(_d_rho, _d_k, _d_k_der, _grid_size);

    const int bits = (int) std::round(std::log2(this->_N_per_dim));
    const int blocks = _grid_size / BLOCK_SIZE + 1;
    _add_interfacial_potential_kernel<dims><<<blocks, BLOCK_SIZE>>>(_d_rho, _d_k, _d_k_der, _d_rho_der, this->_N_bins, _grid_size, bits, this->_dx, this->_model->N_species());
}

template<int dims>
void CUDAIntegrator<dims>::_CPU_GPU() {
	for(unsigned int idx = 0; idx < this->_rho.bins(); idx++) {
		for(int species = 0; species < this->_model->N_species(); species++) {
			_h_rho(idx, species) = this->_rho(idx, species);
            _h_mobility(idx, species) = this->_sim_state.mobility(idx, species);
		}
	}

	CUDA_SAFE_CALL(cudaMemcpy(_d_rho, _h_rho.data(), _d_vec_size, cudaMemcpyHostToDevice));
    CUDA_SAFE_CALL(cudaMemcpy(_d_mobility, _h_mobility.data(), _d_vec_size, cudaMemcpyHostToDevice));
}

template<int dims>
void CUDAIntegrator<dims>::sync() {
    if(!_output_ready) {
        CUDA_SAFE_CALL(cudaMemcpy(_h_rho.data(), _d_rho, _d_vec_size, cudaMemcpyDeviceToHost));
        CUDA_SAFE_CALL(cudaMemcpy(_h_mobility.data(), _d_mobility, _d_vec_size, cudaMemcpyDeviceToHost));

        for(unsigned int idx = 0; idx < this->_rho.bins(); idx++) {
            for(int species = 0; species < this->_model->N_species(); species++) {
                this->_rho(idx, species) = _h_rho(idx, species);
                this->_sim_state.mobility(idx, species) = _h_mobility(idx, species);
            }
        }

        _output_ready = true;
    }
}

template class CUDAIntegrator<1>;
template class CUDAIntegrator<2>;
template class CUDAIntegrator<3>;

} /* namespace ch */
