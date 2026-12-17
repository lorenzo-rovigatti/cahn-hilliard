/*
 * PseudospectralCPU.cpp
 *
 * Created on: 3/27/2024
 *     Author: Lorenzo
*/

#include "PseudospectralCPU.h"

#include "../utils/fftw_threads.h"
#include "../utils/WaveVectors.h"

namespace ch {

template<int dims>
PseudospectralCPU<dims>::PseudospectralCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
        Integrator<dims>(sim_state, model, config) {
    utils::init_fftw_threads();

    WaveVectors<dims> wave_vectors(this->_N_per_dim, this->_dx);
    _reciprocal_n = wave_vectors.real_extents;
    hat_grid_size = wave_vectors.hat_grid_size;
    hat_vector_size = hat_grid_size * model->N_species();

    _splitting_S = this->template _config_optional_value<double>(config, "pseudospectral.S", 0.0);
    _splitting_S *= std::pow(sim_state.user_to_internal, 3); // proportional to m^3
    use_dealias = this->template _config_optional_value<bool>(config, "pseudospectral.use_dealias", false);

    this->info("Size of the reciprocal vectors: {}, S = {}, use_dealias = {}", hat_vector_size, _splitting_S, use_dealias);

    rho_hat.resize(hat_vector_size);
    rho_hat_copy.resize(hat_vector_size);
    sqr_wave_vectors = WaveVectors<dims>::per_species(wave_vectors.k2, model->N_species());
    dealiaser = WaveVectors<dims>::per_species(wave_vectors.dealiaser, model->N_species());

    f_der = MultiField<double>(this->_rho.bins(), this->_model->N_species());
    f_der_hat.resize(hat_vector_size);
    
    int idist = this->_N_bins;
    int odist = hat_grid_size; // the distance between the first elements of arrays referring to nearby species in the reciprocal space
    f_der_plan = fftw_plan_many_dft_r2c(dims, _reciprocal_n.data(), this->_model->N_species(), f_der.data(), NULL, 1, idist, reinterpret_cast<fftw_complex *>(f_der_hat.data()), NULL, 1, odist, FFTW_ESTIMATE);

    // c2r transforms overwrite the input array
    rho_inverse_plan = fftw_plan_many_dft_c2r(dims, _reciprocal_n.data(), this->_model->N_species(), reinterpret_cast<fftw_complex *>(rho_hat_copy.data()), NULL, 1, odist, this->_rho.data(), NULL, 1, idist, FFTW_ESTIMATE);

    fftw_plan rho_plan = fftw_plan_many_dft_r2c(dims, _reciprocal_n.data(), this->_model->N_species(), this->_rho.data(), NULL, 1, idist, reinterpret_cast<fftw_complex *>(rho_hat.data()), NULL, 1, odist, FFTW_ESTIMATE);
    fftw_execute(rho_plan);
    rho_hat_copy = rho_hat;
    fftw_destroy_plan(rho_plan);
}

template<int dims>
PseudospectralCPU<dims>::~PseudospectralCPU() {
    fftw_destroy_plan(rho_inverse_plan);
    fftw_destroy_plan(f_der_plan);
    fftw_cleanup();
}

template<int dims>
void PseudospectralCPU<dims>::evolve() {
    const double M = this->_sim_state.mobility(0, 0); // constant mobility

    this->_model->der_bulk_free_energy(this->_rho, f_der);

    fftw_execute(f_der_plan); // transform f_der into f_der_hat

    const int hat_size = rho_hat.size();
    #pragma omp parallel for schedule(static)
    for(int k_idx = 0; k_idx < hat_size; k_idx++) {
        if(use_dealias) {
            f_der_hat[k_idx] *= dealiaser[k_idx];
        }

        double k2 = sqr_wave_vectors[k_idx];
        double k4 = SQR(k2);
        int species = k_idx / hat_grid_size;

        if(!this->_is_AC(species)) {
            // Cahn-Hilliard: d rho / dt = M laplacian(mu)
            double denom = 1.0 + this->_dt * M * (_splitting_S * k2 + 2.0 * this->_k_laplacian[species] * k4);
            rho_hat[k_idx] = (rho_hat[k_idx] - this->_dt * M * k2 * (f_der_hat[k_idx] - _splitting_S * rho_hat[k_idx])) / denom;
        }
        else {
            // Allen-Cahn: d rho / dt = -M (mu - h), i.e. the Cahn-Hilliard update with -k^2 -> 1. The transform of the
            // uniform field h is h N_bins in the k = 0 mode
            double denom = 1.0 + this->_dt * M * (_splitting_S + 2.0 * this->_k_laplacian[species] * k2);
            std::complex<double> h_hat = (k_idx % hat_grid_size == 0) ? this->_species_AC_chemical_potential[species] * this->_N_bins : 0.0;
            rho_hat[k_idx] = (rho_hat[k_idx] - this->_dt * M * (f_der_hat[k_idx] - _splitting_S * rho_hat[k_idx] - h_hat)) / denom;
        }
        rho_hat_copy[k_idx] = rho_hat[k_idx];
        rho_hat_copy[k_idx] /= this->_N_bins;
    }

    fftw_execute(rho_inverse_plan);
}

template class PseudospectralCPU<1>;
template class PseudospectralCPU<2>;
template class PseudospectralCPU<3>;

} /* namespace ch */
