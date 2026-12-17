#include "EulerCPU.h"

namespace ch {

template<int dims>
EulerCPU<dims>::EulerCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
		Integrator<dims>(sim_state, model, config) {
	_rho_der = MultiField<double>(this->_rho.bins(), this->_N_species);
}

template<int dims>
EulerCPU<dims>::~EulerCPU() {

}

template<int dims>
void EulerCPU<dims>::evolve() {
    MultiField<double> &rho_der = _rho_der;
    // we first evaluate the time derivative for all the fields
	this->_model->der_bulk_free_energy(this->_rho, rho_der);
    #pragma omp parallel for schedule(static)
    for(int idx = 0; idx < this->_N_bins; idx++) {
        for(int species = 0; species < this->_N_species; species++) {
            rho_der(idx, species) -= 2 * this->_k_laplacian[species] * this->_grid.laplacian(this->_rho, species, idx);
        }
    }

    // and then we integrate them
    double M = this->_sim_state.mobility(0, 0); // constant mobility
    #pragma omp parallel for schedule(static)
    for(int idx = 0; idx < this->_N_bins; idx++) {
        for(int species = 0; species < this->_N_species; species++) {
            // for CH we have a conserved dynamics, so the time derivative is the divergence of a flux, while for non-conserved dynamics it's just the derivative itself
            double total_derivative = 0.0;
            if(this->_species_evolution[species] == Integrator<dims>::EvolutionType::CH) {
                total_derivative = M * this->_grid.laplacian(rho_der, species, idx);
            } else {
                // relaxes towards mu = h, where h is the imposed chemical potential
                total_derivative = -M * (rho_der(idx, species) - this->_species_AC_chemical_potential[species]);
            }
            this->_rho(idx, species) += total_derivative * this->_dt;
        }
    }
}

template class EulerCPU<1>;
template class EulerCPU<2>;
template class EulerCPU<3>;

} /* namespace ch */
