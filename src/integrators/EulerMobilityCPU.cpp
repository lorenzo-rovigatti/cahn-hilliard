#include "EulerMobilityCPU.h"

#include "../utils/utility_functions.h"

namespace ch {

template<int dims>
EulerMobilityCPU<dims>::EulerMobilityCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
		EulerCPU<dims>(sim_state, model, config) {
	_mu = MultiField<double>(this->_rho.bins(), this->_N_species);
	_flux = MultiField<Gradient<dims>>(this->_rho.bins(), this->_N_species);
	_stochastic_flux = MultiField<Gradient<dims>>(this->_rho.bins(), this->_N_species);

	if(model->has_variable_k()) {
		_k = MultiField<double>(this->_rho.bins(), this->_N_species * this->_N_species);
		_k_der = MultiField<double>(this->_rho.bins(), this->_N_species * this->_N_species * this->_N_species);
	}

	_with_noise = this->template _config_optional_value<bool>(config, "mobility.with_noise", false);
	
	if(_with_noise) {
		double noise_rescale_factor = this->template _config_optional_value<double>(config, "mobility.noise_rescale_factor", 1.0);
		_noise_factor = std::sqrt(2.0 / (pow_dims<dims>(this->_dx) * this->_dt)) * noise_rescale_factor;
		this->info("Integrating the Cahn-Hilliard equation with non-constant mobility and noise (noise_factor = {})", _noise_factor);

		long long int seed = this->template _config_optional_value<long long int>(config, "seed", std::time(NULL));
		_generator.seed(seed);
	}
	else {
		this->info("Integrating the Cahn-Hilliard equation with non-constant mobility and without noise");
	}
}

template<int dims>
EulerMobilityCPU<dims>::~EulerMobilityCPU() {

}

template<int dims>
void EulerMobilityCPU<dims>::evolve() {
    MultiField<double> &mu = _mu;
    MultiField<Gradient<dims>> &flux = _flux;
    MultiField<Gradient<dims>> &stochastic_flux = _stochastic_flux;

    // 1) chemical potential mu = f'(rho) - 2*kappa*laplacian(rho), or its generalisation if kappa depends on rho
    this->_model->der_bulk_free_energy(this->_rho, mu);
    const bool variable_k = this->_model->has_variable_k();
    if(variable_k) {
        this->_model->interfacial_coefficient(this->_rho, _k, _k_der);
    }
    #pragma omp parallel for schedule(static)
    for(int idx = 0; idx < this->_N_bins; idx++) {
        for(int s = 0; s < this->_model->N_species(); s++) {
            if(variable_k) {
                mu(idx, s) += this->_grid.interfacial_potential(this->_rho, _k, _k_der, s, idx);
            }
            else {
                mu(idx, s) -= 2.0 * this->_k_laplacian[s] * this->_grid.laplacian(this->_rho, s, idx);
            }
        }
    }

    // 2) build face fluxes J_d(idx) at +d face of cell idx:
    //    J_d = M_{i+1/2} * (mu(i+e_d) - mu(i))/dx
    // the noise is drawn from a single generator: to keep runs reproducible this loop is serial when noise is on
    #pragma omp parallel for schedule(static) if(!_with_noise)
    for(int idx = 0; idx < this->_N_bins; idx++) {
        for(int s = 0; s < this->_model->N_species(); s++) {
			for(int d = 0; d < dims; d++) {
				int idx_p = this->_grid.next(idx, d);

				double M_idx = this->_sim_state.mobility(idx, s);
				double M_p   = this->_sim_state.mobility(idx_p, s);
				double M_face = 0.5 * (M_idx + M_p);

				flux(idx, s)[d] = M_face * (mu(idx_p, s) - mu(idx, s)) / this->_dx;

				if(_with_noise) {
					double noise_amp = std::sqrt(std::max(M_face, 0.0)) * _noise_factor;
					stochastic_flux(idx, s)[d] = noise_amp * _normal_dist(_generator);
				} else {
					stochastic_flux(idx, s)[d] = 0.0;
				}
			}
        }
    }

    // 3) update rho with divergence of face fluxes (and stochastic flux if enabled)
    #pragma omp parallel for schedule(static)
    for(int idx = 0; idx < this->_N_bins; idx++) {
        for(int s = 0; s < this->_model->N_species(); s++) {
            double div_det = this->_grid.divergence(flux, s, idx);
            double div_sto = _with_noise ? this->_grid.divergence(stochastic_flux, s, idx) : 0.0;
            this->_rho(idx, s) += (div_det + div_sto) * this->_dt;
        }
    }
}

template class EulerMobilityCPU<1>;
template class EulerMobilityCPU<2>;
template class EulerMobilityCPU<3>;

} /* namespace ch */
