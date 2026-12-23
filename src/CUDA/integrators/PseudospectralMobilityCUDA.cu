/*
 * PseudospectralMobilityCUDA.cu
 *
 * Created on: 12/23/2026
 *     Author: Lorenzo
*/

#include "PseudospectralMobilityCUDA.h"

#include "../grid_utils.cuh"
#include "../../utils/WaveVectors.h"

#include <algorithm>

__constant__ float c_psm_k_laplacian[MAX_N_SPECIES]; // constant interfacial coefficient of each species

#define MAXIMA_THREADS 256

// maxima[s] = max(0, max_i M_i) and maxima[N_species + s] = max_i sum_t |k_st,i| (M_s,i M_t,i)^1/2 over the cells i of species s. One
// row of blocks (blockIdx.y) per species. maxima must be zeroed beforehand: since all the values are non-negative,
// their order is that of their bit patterns, and atomicMax on unsigned long long can be used
__global__ void _maxima_kernel(const field_type *mobility, const float *k, double *maxima, int size, int N_species) {
    __shared__ double s_M[MAXIMA_THREADS], s_kM[MAXIMA_THREADS];

    const int species = blockIdx.y;
    const field_type *M_s = mobility + species * size;

    double M_max = 0.0, kM_max = 0.0;
    for(int i = blockIdx.x * blockDim.x + threadIdx.x; i < size; i += blockDim.x * gridDim.x) {
        double M = M_s[i];
        M_max = fmax(M_max, M);
        if(k != nullptr) {
            // the Gershgorin bound of the largest eigenvalue of M^1/2 k M^1/2 (see PseudospectralMobilityCPU.h)
            double kM = 0.0;
            for(int t = 0; t < N_species; t++) {
                kM += fabs((double) k[(species * N_species + t) * size + i]) * sqrt(fmax(M, 0.0) * fmax((double) mobility[t * size + i], 0.0));
            }
            kM_max = fmax(kM_max, kM);
        }
    }
    s_M[threadIdx.x] = M_max;
    s_kM[threadIdx.x] = kM_max;
    __syncthreads();

    for(int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
        if(threadIdx.x < stride) {
            s_M[threadIdx.x] = fmax(s_M[threadIdx.x], s_M[threadIdx.x + stride]);
            s_kM[threadIdx.x] = fmax(s_kM[threadIdx.x], s_kM[threadIdx.x + stride]);
        }
        __syncthreads();
    }

    if(threadIdx.x == 0) {
        atomicMax((unsigned long long *) &maxima[species], (unsigned long long) __double_as_longlong(s_M[0]));
        atomicMax((unsigned long long *) &maxima[N_species + species], (unsigned long long) __double_as_longlong(s_kM[0]));
    }
}

// constant k, step 1: mu_hat = f_der_hat + 2 k q^2 rho_hat, and the transforms of the dims components of its gradient,
// i q_d mu_hat (divided by size, so that the inverse transform is normalised)
__global__ void _psm_grad_mu_kernel(const cufftFieldComplex *rho_hat, const cufftComplex *f_der_hat, cufftComplex *vec_hat, const float *sqr_wave_vectors, const float *wave_vectors, const float *dealiaser, int hat_grid_size, int hat_vector_size, int dims, int size) {
    if(IND >= hat_vector_size) return;

    const int h = IND % hat_grid_size;
    const int species = IND / hat_grid_size;
    const float two_k_q2 = 2.f * c_psm_k_laplacian[species] * sqr_wave_vectors[h];
    float mu_x = f_der_hat[IND].x + two_k_q2 * (float) rho_hat[IND].x;
    float mu_y = f_der_hat[IND].y + two_k_q2 * (float) rho_hat[IND].y;
    const float factor = ((dealiaser != nullptr) ? dealiaser[h] : 1.f) / (float) size;
    mu_x *= factor;
    mu_y *= factor;

    for(int d = 0; d < dims; d++) {
        const float q_d = wave_vectors[d * hat_grid_size + h];
        // i q_d (mu_x + i mu_y)
        vec_hat[d * hat_vector_size + IND] = make_cuComplex(-q_d * mu_y, q_d * mu_x);
    }
}

// constant k, step 2: the variable-mobility part of the flux, (M - M0) grad(mu), in place
__global__ void _psm_flux_kernel(float *vec, const field_type *mobility, const double *maxima, int grid_size, int size, int vec_size) {
    if(IND >= vec_size) return;

    const int idx = IND % grid_size;
    const int species = idx / size;
    vec[IND] *= (float) ((double) mobility[idx] - maxima[species]);
}

// constant k, step 3: the semi-implicit update. With b = dt M0 q^2 and c = 2 dt M0 k q^4 the CPU update
//     rho' = (rho + dt div(J) - b (f' - S rho)) / (1 + b S + c)
// is written as rho' = rho + (dt div(J) - b f' - c rho) / (1 + b S + c), so that the single-precision coefficients only
// affect the increment (see PseudospectralCUDA.cu)
__global__ void _psm_constant_k_update_kernel(cufftFieldComplex *rho_hat, cufftFieldComplex *rho_hat_copy, const cufftComplex *f_der_hat, const cufftComplex *vec_hat, const float *sqr_wave_vectors, const float *wave_vectors, const float *dealiaser, const double *maxima, float dt, float S, int hat_grid_size, int hat_vector_size, int dims, int size) {
    if(IND >= hat_vector_size) return;

    const int h = IND % hat_grid_size;
    const int species = IND / hat_grid_size;

    float div_x = 0.f, div_y = 0.f;
    for(int d = 0; d < dims; d++) {
        const float q_d = wave_vectors[d * hat_grid_size + h];
        const cufftComplex flux = vec_hat[d * hat_vector_size + IND];
        div_x -= q_d * flux.y;
        div_y += q_d * flux.x;
    }
    if(dealiaser != nullptr) {
        div_x *= dealiaser[h];
        div_y *= dealiaser[h];
    }

    const float q2 = sqr_wave_vectors[h];
    const float dtM0 = dt * (float) maxima[species];
    const float b = dtM0 * q2;
    const float c = 2.f * dtM0 * c_psm_k_laplacian[species] * q2 * q2;
    const float inv_denom = 1.f / (1.f + b * S + c);

    cufftFieldComplex rho = rho_hat[IND];
    const cufftComplex f_der = f_der_hat[IND];
    const float rho_coeff = -c * inv_denom;
    rho.x += (dt * div_x - b * f_der.x) * inv_denom + rho_coeff * rho.x;
    rho.y += (dt * div_y - b * f_der.y) * inv_denom + rho_coeff * rho.y;

    rho_hat[IND] = rho;
    rho_hat_copy[IND].x = rho.x / size;
    rho_hat_copy[IND].y = rho.y / size;
}

// face fluxes with a constant k: adds -2 k laplacian(rho) to the bulk chemical potential. As in
// _cell_interfacial_potential, the differences of rho are computed in the precision of the field
template<int dims>
__global__ void _psm_constant_k_potential_kernel(const field_type *rho, float *rho_der, int size, int grid_size, int bits, float dx) {
    if(IND >= grid_size) return;

    const int base_idx = (IND >> (dims * bits)) * size;
    const int rel_idx = IND - base_idx;
    const int mask = (1 << bits) - 1;

    const field_type rho_idx = rho[IND];
    float lap = 0.f;
    #pragma unroll
    for(int d = 0; d < dims; d++) {
        const int idx_n = base_idx + _grid_next(rel_idx, d, bits, mask);
        const int idx_p = base_idx + _grid_prev(rel_idx, d, bits, mask);
        lap += (float) ((rho[idx_n] - rho_idx) - (rho_idx - rho[idx_p]));
    }

    rho_der[IND] -= 2.f * c_psm_k_laplacian[IND / size] * lap / (dx * dx);
}

// face fluxes (variable k, or constant k with pseudospectral.face_fluxes = true), step 1: div(M grad(mu)), with the fluxes computed on the faces (the same discretisation as euler_mobility)
template<int dims>
__global__ void _psm_face_divergence_kernel(const float *mu, const field_type *mobility, float *div, int size, int grid_size, int bits, float dx) {
    if(IND >= grid_size) return;

    const int base_idx = (IND >> (dims * bits)) * size;
    const int rel_idx = IND - base_idx;
    const int mask = (1 << bits) - 1;

    const float mu_idx = mu[IND];
    const field_type M_idx = mobility[IND];
    float res = 0.f;
    #pragma unroll
    for(int d = 0; d < dims; d++) {
        const int idx_n = base_idx + _grid_next(rel_idx, d, bits, mask);
        const int idx_p = base_idx + _grid_prev(rel_idx, d, bits, mask);
        const float M_n = (float) (0.5 * (M_idx + mobility[idx_n]));
        const float M_p = (float) (0.5 * (M_idx + mobility[idx_p]));
        res += M_n * (mu[idx_n] - mu_idx) - M_p * (mu_idx - mu[idx_p]);
    }

    div[IND] = res / (dx * dx);
}

// face fluxes, step 2: (1 + dt [M0 S q^2 + 2 max(k M) q^4]) (rho' - rho) = dt div(J), where max(k M) = k M0 if k is
// constant. The q = 0 mode of div(J) vanishes exactly, but its single-precision transform does not: it is left out, so
// that the mass is conserved
__global__ void _psm_face_fluxes_update_kernel(cufftFieldComplex *rho_hat, cufftFieldComplex *rho_hat_copy, const cufftComplex *div_hat, const float *sqr_wave_vectors, const double *maxima, bool variable_k, float dt, float S, int hat_grid_size, int hat_vector_size, int N_species, int size) {
    if(IND >= hat_vector_size) return;

    const int h = IND % hat_grid_size;
    const int species = IND / hat_grid_size;

    cufftFieldComplex rho = rho_hat[IND];
    if(h != 0) {
        const float q2 = sqr_wave_vectors[h];
        const float M0 = (float) maxima[species];
        const float kM_max = variable_k ? (float) maxima[N_species + species] : c_psm_k_laplacian[species] * M0;
        const float coeff = dt / (1.f + dt * (M0 * S * q2 + 2.f * kM_max * q2 * q2));
        const cufftComplex div = div_hat[IND];
        rho.x += coeff * div.x;
        rho.y += coeff * div.y;
        rho_hat[IND] = rho;
    }

    rho_hat_copy[IND].x = rho.x / size;
    rho_hat_copy[IND].y = rho.y / size;
}

namespace ch {

template<int dims>
PseudospectralMobilityCUDA<dims>::PseudospectralMobilityCUDA(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) :
        CUDAIntegrator<dims>(sim_state, model, config) {
    const int N_species = model->N_species();
    const bool variable_k = model->has_variable_k();

    _S = this->template _config_optional_value<double>(config, "pseudospectral.S", 0.0);
    _S *= std::pow(sim_state.user_to_internal, 3); // proportional to m^3, as in PseudospectralMobilityCPU
    _use_dealias = this->template _config_optional_value<bool>(config, "pseudospectral.use_dealias", false);

    if(this->template _config_optional_value<bool>(config, "pseudospectral.use_gmres", false)) {
        this->critical("pseudospectral.use_gmres is not supported in CUDA simulations");
    }
    if(this->template _config_optional_value<bool>(config, "pseudospectral.single_precision_inverse_fft", false)) {
        this->warning("pseudospectral.single_precision_inverse_fft is not supported by this integrator and will be ignored");
    }
    _face_fluxes = variable_k || this->template _config_optional_value<bool>(config, "pseudospectral.face_fluxes", false);
    if(variable_k) {
        this->info("The interfacial coefficient depends on the density: the fluxes are computed on the faces of the cells");
    }
    if(_face_fluxes && _use_dealias) {
        this->warning("pseudospectral.use_dealias is ignored if the fluxes are computed on the faces of the cells");
        _use_dealias = false;
    }

    WaveVectors<dims> wave_vectors(this->_N_per_dim, this->_dx);
    std::array<int, dims> reciprocal_n = wave_vectors.real_extents;
    _hat_grid_size = wave_vectors.hat_grid_size;
    _hat_vector_size = _hat_grid_size * N_species;

    this->info("Size of the reciprocal vectors: {}, S = {}, use_dealias = {}", _hat_vector_size, _S, _use_dealias);

    std::vector<float> k_laplacian(this->_k_laplacian.begin(), this->_k_laplacian.begin() + N_species);
    CUDA_SAFE_CALL(cudaMemcpyToSymbol(c_psm_k_laplacian, k_laplacian.data(), k_laplacian.size() * sizeof(float)));

    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_hat, sizeof(cufftFieldComplex) * _hat_vector_size));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_rho_hat_copy, sizeof(cufftFieldComplex) * _hat_vector_size));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_f_der_hat, sizeof(cufftComplex) * _hat_vector_size));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_maxima, sizeof(double) * 2 * N_species));
    CUDA_SAFE_CALL(cudaMalloc((void **) &_d_sqr_wave_vectors, sizeof(float) * _hat_grid_size));

    // the arrays in Fourier space are of size _hat_grid_size, and are indexed with IND % _hat_grid_size
    std::vector<float> sqr_wave_vectors(_hat_grid_size);
    if(_face_fluxes) {
        // eigenvalues of minus the finite-difference laplacian
        for(int h = 0; h < _hat_grid_size; h++) {
            double q2 = 0.0;
            for(int d = 0; d < dims; d++) {
                q2 += SQR(2.0 * std::sin(0.5 * wave_vectors.k[d][h] * this->_dx) / this->_dx);
            }
            sqr_wave_vectors[h] = q2;
        }

        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_div, sizeof(float) * this->_grid_size));
    }
    else {
        std::copy(wave_vectors.k2.begin(), wave_vectors.k2.end(), sqr_wave_vectors.begin());

        std::vector<float> components(dims * _hat_grid_size);
        for(int d = 0; d < dims; d++) {
            std::copy(wave_vectors.k[d].begin(), wave_vectors.k[d].end(), components.begin() + d * _hat_grid_size);
        }
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_wave_vectors, sizeof(float) * components.size()));
        CUDA_SAFE_CALL(cudaMemcpy(_d_wave_vectors, components.data(), sizeof(float) * components.size(), cudaMemcpyHostToDevice));

        std::vector<float> dealiaser(wave_vectors.dealiaser.begin(), wave_vectors.dealiaser.end());
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_dealiaser, sizeof(float) * _hat_grid_size));
        CUDA_SAFE_CALL(cudaMemcpy(_d_dealiaser, dealiaser.data(), sizeof(float) * _hat_grid_size, cudaMemcpyHostToDevice));

        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_vec, sizeof(float) * dims * this->_grid_size));
        CUDA_SAFE_CALL(cudaMalloc((void **) &_d_vec_hat, sizeof(cufftComplex) * dims * _hat_vector_size));

        // the dims components of a vector field of each species are transformed together
        CUFFT_CALL(cufftPlanMany(&_vec_inverse_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_C2R, dims * N_species));
        CUFFT_CALL(cufftPlanMany(&_vec_forward_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_R2C, dims * N_species));
    }
    CUDA_SAFE_CALL(cudaMemcpy(_d_sqr_wave_vectors, sqr_wave_vectors.data(), sizeof(float) * _hat_grid_size, cudaMemcpyHostToDevice));

    CUFFT_CALL(cufftPlanMany(&_f_der_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_R2C, N_species));

    cufftHandle rho_plan;
#ifdef CUDA_FIELD_FLOAT
    CUFFT_CALL(cufftPlanMany(&_rho_inverse_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_C2R, N_species));
    CUFFT_CALL(cufftPlanMany(&rho_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_R2C, N_species));
    CUFFT_CALL(cufftExecR2C(rho_plan, this->_d_rho, _d_rho_hat));
#else
    CUFFT_CALL(cufftPlanMany(&_rho_inverse_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_Z2D, N_species));
    CUFFT_CALL(cufftPlanMany(&rho_plan, dims, reciprocal_n.data(), nullptr, 1, 0, nullptr, 1, 0, CUFFT_D2Z, N_species));
    CUFFT_CALL(cufftExecD2Z(rho_plan, this->_d_rho, _d_rho_hat));
#endif
    CUFFT_CALL(cufftDestroy(rho_plan));
}

template<int dims>
PseudospectralMobilityCUDA<dims>::~PseudospectralMobilityCUDA() {
    CUFFT_CALL(cufftDestroy(_f_der_plan));
    CUFFT_CALL(cufftDestroy(_rho_inverse_plan));
    if(_d_vec != nullptr) {
        CUFFT_CALL(cufftDestroy(_vec_forward_plan));
        CUFFT_CALL(cufftDestroy(_vec_inverse_plan));
    }

    for(void *ptr : {(void *) _d_rho_hat, (void *) _d_rho_hat_copy, (void *) _d_f_der_hat, (void *) _d_vec, (void *) _d_vec_hat, (void *) _d_div, (void *) _d_sqr_wave_vectors, (void *) _d_wave_vectors, (void *) _d_dealiaser, (void *) _d_maxima}) {
        if(ptr != nullptr) {
            CUDA_SAFE_CALL(cudaFree(ptr));
        }
    }
}

template<int dims>
void PseudospectralMobilityCUDA<dims>::_compute_maxima() {
    const int N_species = this->_model->N_species();
    CUDA_SAFE_CALL(cudaMemsetAsync(_d_maxima, 0, sizeof(double) * 2 * N_species));
    const int blocks = std::min(128, (this->_N_bins + MAXIMA_THREADS - 1) / MAXIMA_THREADS);
    _maxima_kernel<<<dim3(blocks, N_species), MAXIMA_THREADS>>>(this->_d_mobility, this->_d_k, _d_maxima, this->_N_bins, N_species);
}

template<int dims>
void PseudospectralMobilityCUDA<dims>::evolve() {
    if(_face_fluxes) {
        _evolve_face_fluxes();
    }
    else {
        _evolve_constant_k();
    }

#ifdef CUDA_FIELD_FLOAT
    CUFFT_CALL(cufftExecC2R(_rho_inverse_plan, _d_rho_hat_copy, this->_d_rho));
#else
    CUFFT_CALL(cufftExecZ2D(_rho_inverse_plan, _d_rho_hat_copy, this->_d_rho));
#endif

    this->_output_ready = false;
}

template<int dims>
void PseudospectralMobilityCUDA<dims>::_evolve_constant_k() {
    _compute_maxima();

    this->_model->der_bulk_free_energy(this->_d_rho, this->_d_rho_der, this->_grid_size);
    CUFFT_CALL(cufftExecR2C(_f_der_plan, this->_d_rho_der, _d_f_der_hat));

    const float *dealiaser = _use_dealias ? _d_dealiaser : nullptr;
    const int hat_blocks = _hat_vector_size / BLOCK_SIZE + 1;
    _psm_grad_mu_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_f_der_hat, _d_vec_hat, _d_sqr_wave_vectors, _d_wave_vectors, dealiaser, _hat_grid_size, _hat_vector_size, dims, this->_N_bins);
    CUFFT_CALL(cufftExecC2R(_vec_inverse_plan, _d_vec_hat, _d_vec));

    const int vec_size = dims * this->_grid_size;
    _psm_flux_kernel<<<vec_size / BLOCK_SIZE + 1, BLOCK_SIZE>>>(_d_vec, this->_d_mobility, _d_maxima, this->_grid_size, this->_N_bins, vec_size);
    CUFFT_CALL(cufftExecR2C(_vec_forward_plan, _d_vec, _d_vec_hat));

    _psm_constant_k_update_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy, _d_f_der_hat, _d_vec_hat, _d_sqr_wave_vectors, _d_wave_vectors, dealiaser, _d_maxima, this->_dt, _S, _hat_grid_size, _hat_vector_size, dims, this->_N_bins);
}

template<int dims>
void PseudospectralMobilityCUDA<dims>::_evolve_face_fluxes() {
    const bool variable_k = this->_model->has_variable_k();
    const int bits = (int) std::round(std::log2(this->_N_per_dim));

    // the full chemical potential, which also leaves k(rho) in _d_k (if k is variable), needed by the maxima
    this->_model->der_bulk_free_energy(this->_d_rho, this->_d_rho_der, this->_grid_size);
    if(variable_k) {
        this->_add_variable_k_potential();
    }
    else {
        _psm_constant_k_potential_kernel<dims><<<this->_grid_size / BLOCK_SIZE + 1, BLOCK_SIZE>>>(this->_d_rho, this->_d_rho_der, this->_N_bins, this->_grid_size, bits, this->_dx);
    }
    _compute_maxima();

    _psm_face_divergence_kernel<dims><<<this->_grid_size / BLOCK_SIZE + 1, BLOCK_SIZE>>>(this->_d_rho_der, this->_d_mobility, _d_div, this->_N_bins, this->_grid_size, bits, this->_dx);
    CUFFT_CALL(cufftExecR2C(_f_der_plan, _d_div, _d_f_der_hat));

    const int hat_blocks = _hat_vector_size / BLOCK_SIZE + 1;
    _psm_face_fluxes_update_kernel<<<hat_blocks, BLOCK_SIZE>>>(_d_rho_hat, _d_rho_hat_copy, _d_f_der_hat, _d_sqr_wave_vectors, _d_maxima, variable_k, this->_dt, _S, _hat_grid_size, _hat_vector_size, this->_model->N_species(), this->_N_bins);
}

template class PseudospectralMobilityCUDA<1>;
template class PseudospectralMobilityCUDA<2>;
template class PseudospectralMobilityCUDA<3>;

} /* namespace ch */
