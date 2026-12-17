/*
 * SimpleWertheim.cpp
 *
 *  Created on: Jul 22, 2023
 *      Author: lorenzo
 */

#include "SimpleWertheim.h"

#include "../utils/Delta.h"

#ifndef NOCUDA
#include "../CUDA/models/SimpleWertheim.cuh"
#endif

#include <iostream>

namespace ch {

SimpleWertheim::SimpleWertheim(toml::table &config) : FreeEnergyModel(config) {
    _valence = _config_value<int>(config, "wertheim.valence");
    _B2 = _config_value<double>(config, "wertheim.B2");
    _regularisation_delta = _config_optional_value<double>(config, "wertheim.regularisation_delta", 0.0);
    _delta = Delta(config, "wertheim.delta");

    info("valence = {}, delta = {}", _valence, _delta);

    _B2 *= CUB(_user_to_internal);
    _delta *= CUB(_user_to_internal);
    _regularisation_delta /= CUB(_user_to_internal);

    _log_delta = std::log(_regularisation_delta);
    _two_valence_delta = 2.0 * _valence * _delta;
}

SimpleWertheim::~SimpleWertheim() {

}

void SimpleWertheim::der_bulk_free_energy(const MultiField<double> &rho, MultiField<double> &rho_der) {
	const int N_bins = rho.bins();
	#pragma omp parallel for schedule(static)
	for(int idx = 0; idx < N_bins; idx++) {
        double rho_tot = rho.species_view(idx)[0];
        double der_f_ref = 2 * _B2 * rho_tot + _log_density_conversion_factor;
        if(rho_tot < _regularisation_delta) {
            der_f_ref += _log_delta  + (rho_tot - _regularisation_delta) / _regularisation_delta;
        }
        else {
            der_f_ref += std::log(rho_tot);
        }
        double der_f_bond = (rho_tot > 0.) ? _valence * std::log(_X(rho_tot)) : 0.0;
        rho_der(idx, 0) = der_f_ref + der_f_bond;
    }
}

double SimpleWertheim::der_bulk_free_energy_expansive(int species, const SpeciesView<double> &rhos) {
    double rho = rhos[0];
    double X = _X(rho);
    double der_f_bond = (rho > 0.) ? _valence * std::log(X) : 0.0;

    return der_f_bond;
}

double SimpleWertheim::der_bulk_free_energy_contractive(int species, const SpeciesView<double> &rhos) {
    double rho = rhos[0];
    double der_f_ref = (rho < _regularisation_delta) ? rho / _regularisation_delta + _log_delta - 1.0 : std::log(rho);
	der_f_ref += 2 * _B2 * rho + _log_density_conversion_factor;

    return der_f_ref;
}

double SimpleWertheim::bulk_free_energy(const SpeciesView<double> &rhos) {
    double rho = rhos[0];
    double f_ref = _B2 * SQR(rho);
    if(rho < _regularisation_delta) {
        double a = 1 / (2.0 * _regularisation_delta);
        double b = _log_delta - 1.0;
        double c = _regularisation_delta * (_log_delta - 1.0) - a * SQR(_regularisation_delta) - b * _regularisation_delta;
        f_ref += a * SQR(rho) + b * rho + c + rho * _log_density_conversion_factor;
    }
    else {
        f_ref += rho * (std::log(rho * _density_conversion_factor) - 1.0);
    }
    double f_bond = (rho > 0.) ? _valence * rho * (std::log(_X(rho)) + 0.5 * (1. - _X(rho))) : 0.0;

    return (f_ref + f_bond);
}

double SimpleWertheim::_X(double rho) {
    return (-1.0 + std::sqrt(1.0 + 2.0 * _two_valence_delta * rho)) / (_two_valence_delta * rho);
}

void SimpleWertheim::der_bulk_free_energy(field_type *rho, float *rho_der, int grid_size) {
#ifndef NOCUDA
    simple_wertheim_der_bulk_free_energy(rho, rho_der, grid_size, _B2, _valence, _two_valence_delta, _log_density_conversion_factor);
#endif
}

void SimpleWertheim::set_mobility(field_type *rho, double M0, field_type *mobility, int grid_size) {
#ifndef NOCUDA
    simple_wertheim_mobility(rho, mobility, M0, grid_size, _valence, _two_valence_delta);
#endif
}

void SimpleWertheim::set_mobility(const MultiField<double> &rho, double M0, MultiField<double> &mobility) {
    const int N_bins = rho.bins();
    #pragma omp parallel for schedule(static)
    for(int idx = 0; idx < N_bins; idx++) {
        double rho_tot = rho.species_view(idx)[0];
        double my_X = _X(rho_tot);
        double D = M0 * std::pow(my_X, (double) _valence);
        mobility(idx, 0) = rho_tot * D; // See Dhont 1996, eq 9.32 (page 577)
    }
}

} /* namespace ch */
