/*
 * PseudospectralCUDA.cu
 *
 * Created on: 3/29/2024
 *     Author: Lorenzo
*/

#include "PseudospectralCUDA.h"

__constant__ int c_N[1]; // number of bins along each direction
__constant__ int c_size[1]; // size of the grid of a single species (N**d)
__constant__ int c_N_species[1];
__constant__ int c_grid_size[1]; // size of the arrays, size * N_species
__constant__ int c_hat_grid_size[1]; // size of the arrays in Fourier space
__constant__ int c_bits[1];
__constant__ float c_splitting_S[1];
__constant__ float c_k_laplacian[MAX_N_SPECIES]; // surface tension parameter for each species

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
    cufftComplex f_der_hat_dealiased = f_der_hat[IND];// * dealiaser[IND];
    int species = IND / c_hat_grid_size[0];

    // The semi-implicit update rho' = (rho - dt M k^2 (f' - S rho)) / (1 + x), with x = dt M (S k^2 + 2 k_lap k^4),
    // is written as rho' = rho + (-dt M k^2 f' - 2 dt M k_lap k^4 rho) / (1 + x), so that the single-precision
    // coefficients only affect the (small) increment. Dividing rho by a single-precision 1 + x would multiply every
    // mode by a factor with a systematic relative error of ~1e-7 at each step (for the small-k modes x is so small
    // that 1 + x retains only a few of its digits), which accumulates linearly with the number of steps: with 5000
    // steps of a slowly-evolving system this gave relative errors of ~1e-4, against ~1e-7 with the form below
    float dtM = dt * M;
    float inv_denom = 1.f / (1.f + dtM * (c_splitting_S[0] * k2 + 2.f * c_k_laplacian[species] * k4));
    float f_coeff = -dtM * k2 * inv_denom;
    float rho_coeff = -2.f * dtM * c_k_laplacian[species] * k4 * inv_denom;
    cufftFieldComplex old_rho_hat = rho_hat[IND];
    cufftFieldComplex new_rho_hat;
    new_rho_hat.x = old_rho_hat.x + (f_coeff * (field_type) f_der_hat_dealiased.x + rho_coeff * old_rho_hat.x);
    new_rho_hat.y = old_rho_hat.y + (f_coeff * (field_type) f_der_hat_dealiased.y + rho_coeff * old_rho_hat.y);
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
    this->info("The inverse transform rho_hat -> rho is computed in {} precision", (sizeof(field_type) == sizeof(float) || _single_precision_inverse) ? "single" : "double");

    // Prepare the arrays needed for the FFT-based integration
    std::array<int, dims> reciprocal_n;
    reciprocal_n.fill(this->_N_per_dim);
    int hat_grid_size = reciprocal_n[dims - 1] / 2 + 1; 
    for(int i = 0; i < dims - 1; i++) {
        hat_grid_size *= reciprocal_n[i];
    }
    _hat_vector_size = hat_grid_size * model->N_species();
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_hat_grid_size, &hat_grid_size, sizeof(int)));

    std::vector<float> k_laplacian(
        this->_k_laplacian.begin(),
        this->_k_laplacian.begin() + model->N_species()
    );
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_k_laplacian, k_laplacian.data(), k_laplacian.size() * sizeof(float)));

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

    std::vector<double> sqr_wave_vectors(_hat_vector_size);
    std::vector<double> dealiaser(_hat_vector_size);

    double nyquist_mode = this->_N_per_dim * M_PI / (this->_N_per_dim * this->_dx) * 2.0 / 3.0;
    if(dims == 1) {
        int k_idx = 0;
        for(int species = 0; species < model->N_species(); species++) {
            for(unsigned int i = 0; i < hat_grid_size; i++) {
                double k = 2.0 * M_PI * i / (this->_N_per_dim * this->_dx);
                dealiaser[k_idx] = (k < nyquist_mode) ? 1.0 : 0.0;
                sqr_wave_vectors[k_idx] = SQR(k);
                k_idx++;
            }
        }
    }
    else if(dims == 2) {
        int k_idx = 0;
        for(int species = 0; species < model->N_species(); species++) {
            for(int kx_idx = 0; kx_idx < reciprocal_n[0]; kx_idx++) {
                int kx = (kx_idx < reciprocal_n[0] / 2) ? kx_idx : reciprocal_n[0] - kx_idx;
                for(int ky = 0; ky < (reciprocal_n[1] / 2 + 1); ky++) {
                    double k = 2.0 * M_PI * std::sqrt(SQR(kx) + SQR(ky)) / (this->_N_per_dim * this->_dx);
                    dealiaser[k_idx] = (k < nyquist_mode) ? 1.0 : 0.0;
                    sqr_wave_vectors[k_idx] = SQR(k);
                    k_idx++;
                }
            }
        }
    }
    else if(dims == 3) {
        int k_idx = 0;
        for(int species = 0; species < model->N_species(); species++) {
            for(int kx_idx = 0; kx_idx < reciprocal_n[0]; kx_idx++) {
                int kx_i = (kx_idx < reciprocal_n[0] / 2) ? kx_idx : (kx_idx - reciprocal_n[0]);
                double kx = 2.0 * M_PI * kx_i / (this->_N_per_dim * this->_dx);
                
                for(int ky_idx = 0; ky_idx < reciprocal_n[1]; ky_idx++) {
                    int ky_i = (ky_idx < reciprocal_n[1] / 2) ? ky_idx : (ky_idx - reciprocal_n[1]);
                    double ky = 2.0 * M_PI * ky_i / (this->_N_per_dim * this->_dx);
                    
                    for(int kz_idx = 0; kz_idx < (reciprocal_n[2] / 2 + 1); kz_idx++) {
                        double kz = 2.0 * M_PI * kz_idx / (this->_N_per_dim * this->_dx);
                        
                        double k2 = SQR(kx) + SQR(ky) + SQR(kz);
                        double k = std::sqrt(k2);
                        dealiaser[k_idx] = (k < nyquist_mode) ? 1.0 : 0.0;
                        sqr_wave_vectors[k_idx] = k2;
                        k_idx++;
                    }
                }
            }
        }
    }
    else {
        this->critical("Unsupported number of dimensions {}", dims);
    }

    // sqr_wave_vectors e deliaser are std::vector<double>, so we first have to convert them to std::vector<float>
    // and then we can copy their content to the GPU
    std::vector<float> f_sqr_wave_vectors(sqr_wave_vectors.begin(), sqr_wave_vectors.end());
    CUDA_SAFE_CALL(cudaMemcpy(_d_sqr_wave_vectors, f_sqr_wave_vectors.data(), sizeof(float) * f_sqr_wave_vectors.size(), cudaMemcpyHostToDevice));
    std::vector<float> f_dealiaser(dealiaser.begin(), dealiaser.end());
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
        _integrate_fft_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy_f, _d_f_der_hat, _d_sqr_wave_vectors, this->_d_dealiaser, this->_dt, M, this->_k_laplacian[0], this->_hat_vector_size);
        CUFFT_CALL(cufftExecC2R(_d_rho_inverse_plan, _d_rho_hat_copy_f, _d_rho_f));
        const int blocks = this->_grid_size / BLOCK_SIZE + 1;
        _float_to_field_kernel<<<blocks, BLOCK_SIZE>>>(_d_rho_f, this->_d_rho, this->_grid_size);
    }
    else {
        _integrate_fft_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy, _d_f_der_hat, _d_sqr_wave_vectors, this->_d_dealiaser, this->_dt, M, this->_k_laplacian[0], this->_hat_vector_size);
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
