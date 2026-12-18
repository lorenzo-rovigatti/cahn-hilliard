/*
 * PseudospectralCUDA.cu
 *
 * Created on: 3/29/2024
 *     Author: Lorenzo
*/

#include "PseudospectralCUDA.h"

#include "../../utils/WaveVectors.h"

__constant__ int c_N[1]; // number of bins along each direction
__constant__ int c_size[1]; // size of the grid of a single species (N**d)
__constant__ int c_N_species[1];
__constant__ int c_grid_size[1]; // size of the arrays, size * N_species
__constant__ int c_hat_grid_size[1]; // size of the arrays in Fourier space
__constant__ int c_bits[1];
__constant__ float c_splitting_S[1];
__constant__ float c_k_laplacian[MAX_N_SPECIES]; // surface tension parameter for each species
__constant__ bool c_is_AC[MAX_N_SPECIES]; // true for the species that follow Allen-Cahn dynamics
__constant__ double c_AC_mu[MAX_N_SPECIES]; // the chemical potential imposed on the Allen-Cahn species

__device__ cufftComplex operator*(const cufftComplex &lhs, const float &rhs) {
    return cufftComplex({lhs.x * rhs, lhs.y * rhs});
}

__device__ cufftComplex operator*(const float &lhs, const cufftComplex &rhs) {
    return rhs * lhs;
}

// when CUDA_FIELD_FLOAT is defined cufftFieldComplex is cufftComplex, and the overloads below would be redefinitions
#ifndef CUDA_FIELD_FLOAT
__device__ cufftFieldComplex operator*(const cufftFieldComplex &lhs, const float &rhs) {
    return cufftFieldComplex({lhs.x * rhs, lhs.y * rhs});
}

__device__ cufftFieldComplex operator*(const float &lhs, const cufftFieldComplex &rhs) {
    return cufftFieldComplex({rhs.x * lhs, rhs.y * lhs});
}

__device__ cufftFieldComplex operator-(const cufftFieldComplex &lhs, const cufftComplex &rhs) {
    return cufftFieldComplex({lhs.x - rhs.x, lhs.y - rhs.y});
}

__device__ cufftFieldComplex operator-(const cufftComplex &lhs, const cufftFieldComplex &rhs) {
    return cufftFieldComplex({lhs.x - rhs.x, lhs.y - rhs.y});
}
#endif /* CUDA_FIELD_FLOAT */

__device__ cufftFieldComplex operator-(const cufftFieldComplex &lhs, const cufftFieldComplex &rhs) {
    return cufftFieldComplex({lhs.x - rhs.x, lhs.y - rhs.y});
}

__device__ cufftFieldComplex operator/(const cufftFieldComplex &lhs, const float &rhs) {
    return cufftFieldComplex({lhs.x / rhs, lhs.y / rhs});
}

__device__ inline void _store(cufftFieldComplex &dst, const cufftFieldComplex &src) {
    dst = src;
}

#ifndef CUDA_FIELD_FLOAT
__device__ inline void _store(cufftComplex &dst, const cufftFieldComplex &src) {
    dst = make_cuComplex((float) src.x, (float) src.y);
}
#endif /* CUDA_FIELD_FLOAT */

__global__ void _float_to_field_kernel(const float *src, field_type *dst, int size) {
    if(IND >= size) return;
    dst[IND] = (field_type) src[IND];
}

template<typename inverse_complex>
__global__ void _integrate_fft_kernel(cufftFieldComplex *rho_hat, inverse_complex *rho_hat_for_inverse_transform, cufftComplex *f_der_hat, float *sqr_wave_vectors, float *dealiaser, float dt, float M, float k_laplacian, int hat_vector_size) {
    if(IND >= hat_vector_size) return;

    float k2 = sqr_wave_vectors[IND];
    float k4 = SQR(k2);
    cufftComplex f_der_hat_dealiased = f_der_hat[IND];
    if(dealiaser != nullptr) { // the same for all threads
        f_der_hat_dealiased = f_der_hat_dealiased * dealiaser[IND];
    }
    int species = IND / c_hat_grid_size[0];
    // The semi-implicit Cahn-Hilliard update rho' = (rho - dt M k^2 (f' - S rho)) / (1 + x), with
    // x = dt M (S k^2 + 2 k_lap k^4), is written as rho' = rho + (-dt M k^2 f' - 2 dt M k_lap k^4 rho) / (1 + x), so that
    // the single-precision coefficients only affect the (small) increment. Dividing rho by a single-precision 1 + x would
    // multiply every mode by a factor with a systematic relative error of ~1e-7 at each step (for the small-k modes x is
    // so small that 1 + x retains only a few of its digits), which accumulates linearly with the number of steps: with
    // 5000 steps of a slowly-evolving system this gave relative errors of ~1e-4, against ~1e-7 with the form below.
    // Allen-Cahn (d rho / dt = -M (mu - h)) is the same update with k^2 -> 1 in front of the chemical potential, i.e.
    // x = dt M (S + 2 k_lap k^2) and rho' = rho + (-dt M (f' - h) - 2 dt M k_lap k^2 rho) / (1 + x), where the transform
    // of the uniform field h is h * size in the k = 0 mode
    float dtM = dt * M;
    bool AC = c_is_AC[species];
    float denom = AC ? 1.f + dtM * (c_splitting_S[0] + 2.f * c_k_laplacian[species] * k2) : 1.f + dtM * (c_splitting_S[0] * k2 + 2.f * c_k_laplacian[species] * k4);
    float inv_denom = 1.f / denom;
    float f_coeff = AC ? -dtM * inv_denom : -dtM * k2 * inv_denom;
    float rho_coeff = -2.f * dtM * c_k_laplacian[species] * (AC ? k2 : k4) * inv_denom;
    cufftFieldComplex old_rho_hat = rho_hat[IND];
    cufftFieldComplex new_rho_hat;
    new_rho_hat.x = old_rho_hat.x + (f_coeff * (field_type) f_der_hat_dealiased.x + rho_coeff * old_rho_hat.x);
    new_rho_hat.y = old_rho_hat.y + (f_coeff * (field_type) f_der_hat_dealiased.y + rho_coeff * old_rho_hat.y);
    if(AC && IND % c_hat_grid_size[0] == 0) {
        new_rho_hat.x += (field_type) ((double) dtM * c_AC_mu[species] * c_size[0] / denom);
    }
    rho_hat[IND] = new_rho_hat;
    _store(rho_hat_for_inverse_transform[IND], new_rho_hat / c_size[0]);
}

// This version below does not use the operator overloads defined above and make everything explicit
// but it is not faster, at least on my hardware, while it is less readable. NOTE: it uses the old form of the update,
// whose single-precision denominator accumulates errors (see above)
// __global__ void _integrate_fft_kernel(cufftFieldComplex *rho_hat, cufftFieldComplex *rho_hat_for_inverse_transform, cufftComplex *f_der_hat, float *sqr_wave_vectors, float *dealiaser, float dt, float M, float k_laplacian, int hat_vector_size) {
//     if(IND >= hat_vector_size) return;

//     int i = IND;
//     if (i >= hat_vector_size) return;

//     // Load once
//     cufftFieldComplex rho = rho_hat[i];
//     cufftComplex fder = f_der_hat[i];

//     float k2 = sqr_wave_vectors[i];
//     float k4 = k2 * k2;

//     float S = c_splitting_S[0];
//     float coeff = dt * M * k2;

//     float denom = 1.f + dt * M * (S * k2 + 2.f * k_laplacian * k4);
//     float inv_denom = 1.f / denom;

//     // Real part
//     float rhs_x = fder.x - rho.x * S;
//     float rhs_y = fder.y - rho.y * S;

//     cufftFieldComplex new_rho;
//     new_rho.x = (rho.x - coeff * rhs_x) * inv_denom;
//     new_rho.y = (rho.y - coeff * rhs_y) * inv_denom;

//     rho_hat[i] = new_rho;

//     float inv_size = 1.f / c_size[0];
//     rho_hat_for_inverse_transform[i].x = new_rho.x * inv_size;
//     rho_hat_for_inverse_transform[i].y = new_rho.y * inv_size;
// }

namespace ch {

template<int dims>
PseudospectralCUDA<dims>::PseudospectralCUDA(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
        CUDAIntegrator<dims>(sim_state, model, config) {
	this->_h_rho = MultiField<field_type>(this->_N_bins, model->N_species());
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N, &this->_N_per_dim, sizeof(int)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_size, &this->_N_bins, sizeof(int)));
    int N_species = model->N_species();
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_N_species, &N_species, sizeof(int)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_grid_size, &this->_grid_size, sizeof(int)));
    int bits = (int) std::log2(this->_N_per_dim);
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_bits, &bits, sizeof(int)));

    float splitting_S = this->template _config_optional_value<float>(config, "pseudospectral.S", 0.0);
    splitting_S *= std::pow(sim_state.user_to_internal, 3); // proportional to m^3
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_splitting_S, &splitting_S, sizeof(float)));

#ifndef CUDA_FIELD_FLOAT
    // double-precision transforms are much slower than single-precision ones on most consumer GPUs. If requested, the
    // real-space density (used to compute the single-precision chemical potential and for output) is obtained with a
    // single-precision transform, while rho_hat, which carries the state of the simulation, stays double. The
    // round-off of the transform is relative to the largest densities, so low densities (e.g. in the gas phase of a
    // phase-separated system) lose relative accuracy in proportion to the density contrast: hence it is opt-in
    _single_precision_inverse = this->template _config_optional_value<bool>(config, "pseudospectral.single_precision_inverse_fft", false);
#endif
    _use_dealias = this->template _config_optional_value<bool>(config, "pseudospectral.use_dealias", false);
    this->info("use_dealias = {}", _use_dealias);
    this->info("The inverse transform rho_hat -> rho is computed in {} precision", (sizeof(field_type) == sizeof(float) || _single_precision_inverse) ? "single" : "double");

    // Prepare the arrays needed for the FFT-based integration
    WaveVectors<dims> wave_vectors(this->_N_per_dim, this->_dx);
    std::array<int, dims> reciprocal_n = wave_vectors.real_extents;
    int hat_grid_size = wave_vectors.hat_grid_size;
    _hat_vector_size = hat_grid_size * model->N_species();
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_hat_grid_size, &hat_grid_size, sizeof(int)));

    std::vector<float> k_laplacian(
        this->_k_laplacian.begin(),
        this->_k_laplacian.begin() + model->N_species()
    );
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_laplacian, k_laplacian.data(), k_laplacian.size() * sizeof(float)));

    bool is_AC[MAX_N_SPECIES] = {false};
    for(int s = 0; s < model->N_species(); s++) {
        is_AC[s] = this->_is_AC(s);
    }
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_is_AC, is_AC, sizeof(is_AC)));
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_AC_mu, this->_species_AC_chemical_potential.data(), model->N_species() * sizeof(double)));

    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_hat, sizeof(cufftFieldComplex) * _hat_vector_size));
    if(_single_precision_inverse) {
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_hat_copy_f, sizeof(cufftComplex) * _hat_vector_size));
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_f, sizeof(float) * this->_grid_size));
    }
    else {
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_hat_copy, sizeof(cufftFieldComplex) * _hat_vector_size));
    }
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_f_der_hat, sizeof(cufftComplex) * _hat_vector_size));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_sqr_wave_vectors, sizeof(float) * _hat_vector_size));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_dealiaser, sizeof(float) * _hat_vector_size));

    // the GPU works with single-precision wave vectors
    auto f_sqr_wave_vectors = WaveVectors<dims>::template per_species<float>(wave_vectors.k2, model->N_species());
    CUDA_SAFE_CALL(cudaMemcpy(_d_sqr_wave_vectors, f_sqr_wave_vectors.data(), sizeof(float) * f_sqr_wave_vectors.size(), cudaMemcpyHostToDevice));
    auto f_dealiaser = WaveVectors<dims>::template per_species<float>(wave_vectors.dealiaser, model->N_species());
    CUDA_SAFE_CALL(cudaMemcpy(_d_dealiaser, f_dealiaser.data(), sizeof(float) * f_dealiaser.size(), cudaMemcpyHostToDevice));

    CUFFT_CALL(cufftCreate(&_d_rho_inverse_plan));
    CUFFT_CALL(cufftCreate(&_d_f_der_plan));

#ifdef CUDA_FIELD_FLOAT
    CUFFT_CALL(cufftPlanMany(&_d_rho_inverse_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_C2R, model->N_species()));
#else
    cufftType inverse_type = _single_precision_inverse ? CUFFT_C2R : CUFFT_Z2D;
    CUFFT_CALL(cufftPlanMany(&_d_rho_inverse_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, inverse_type, model->N_species()));
#endif
    CUFFT_CALL(cufftPlanMany(&_d_f_der_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_R2C, model->N_species()));

    // Prepare the plan for the forward transform of rho and perform it once
    cufftHandle d_rho_plan;
#ifdef CUDA_FIELD_FLOAT
    CUFFT_CALL(cufftPlanMany(&d_rho_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_R2C, this->_model->N_species()));
    CUFFT_CALL(cufftExecR2C(d_rho_plan, this->_d_rho, _d_rho_hat));
#else
    CUFFT_CALL(cufftPlanMany(&d_rho_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_D2Z, this->_model->N_species()));
    CUFFT_CALL(cufftExecD2Z(d_rho_plan, this->_d_rho, _d_rho_hat));
#endif
    CUFFT_CALL(cufftDestroy(d_rho_plan));
}

template<int dims>
PseudospectralCUDA<dims>::~PseudospectralCUDA() {
    if(_d_rho_hat != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_rho_hat));
		CUFFT_CALL(cufftDestroy(_d_rho_inverse_plan));
	}
	if(_d_rho_hat_copy != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_rho_hat_copy));
	}
	if(_d_rho_hat_copy_f != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_rho_hat_copy_f));
		CUDA_SAFE_CALL(cudaFree(_d_rho_f));
	}
	if(_d_f_der_hat != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_f_der_hat));
		CUFFT_CALL(cufftDestroy(_d_f_der_plan));
	}
	if(_d_sqr_wave_vectors != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_sqr_wave_vectors));
	}
	if(_d_dealiaser != nullptr) {
		CUDA_SAFE_CALL(cudaFree(_d_dealiaser));
	}
}

template<int dims>
void PseudospectralCUDA<dims>::evolve() {
    this->_model->der_bulk_free_energy(this->_d_rho, this->_d_rho_der, this->_grid_size);

    CUFFT_CALL(cufftExecR2C(_d_f_der_plan, this->_d_rho_der, _d_f_der_hat));

    double M = this->_sim_state.mobility(0, 0); // constant mobility
    const int hat_blocks = this->_hat_vector_size / BLOCK_SIZE + 1;
    if(_single_precision_inverse) {
        _integrate_fft_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy_f, _d_f_der_hat, _d_sqr_wave_vectors, (_use_dealias ? _d_dealiaser : nullptr), this->_dt, M, this->_k_laplacian[0], this->_hat_vector_size);
        CUFFT_CALL(cufftExecC2R(_d_rho_inverse_plan, _d_rho_hat_copy_f, _d_rho_f));
        const int blocks = this->_grid_size / BLOCK_SIZE + 1;
        _float_to_field_kernel<<<blocks, BLOCK_SIZE>>>(_d_rho_f, this->_d_rho, this->_grid_size);
    }
    else {
        _integrate_fft_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy, _d_f_der_hat, _d_sqr_wave_vectors, (_use_dealias ? _d_dealiaser : nullptr), this->_dt, M, this->_k_laplacian[0], this->_hat_vector_size);
#ifdef CUDA_FIELD_FLOAT
        CUFFT_CALL(cufftExecC2R(_d_rho_inverse_plan, _d_rho_hat_copy, this->_d_rho));
#else
        CUFFT_CALL(cufftExecZ2D(_d_rho_inverse_plan, _d_rho_hat_copy, this->_d_rho));
#endif
    }

    this->_output_ready = false;
}

template class PseudospectralCUDA<1>;
template class PseudospectralCUDA<2>;
template class PseudospectralCUDA<3>;

} /* namespace ch */
