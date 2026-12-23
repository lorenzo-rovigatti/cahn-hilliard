/*
 * FreeEnergyModel.h
 *
 *  Created on: Jul 21, 2023
 *      Author: lorenzo
 */

#ifndef SRC_MODELS_FREEENERGYMODEL_H_
#define SRC_MODELS_FREEENERGYMODEL_H_

#include "../Object.h"
#include "../utils/MultiField.h"

#include <cmath>

namespace ch {

class FreeEnergyModel : public Object {
public:
	FreeEnergyModel(toml::table &config) {
		_use_CUDA = _config_optional_value<bool>(config, "use_CUDA", false);
		_user_to_internal = 1.0 / _config_optional_value<double>(config, "distance_scaling_factor", 1.0);
		_density_conversion_factor = CUB(_user_to_internal);
		_log_density_conversion_factor = std::log(_density_conversion_factor);

		auto interfacial_type = _config_optional_value<std::string>(config, "interfacial.type", "constant");
		if(interfacial_type != "constant" && interfacial_type != "wertheim") {
			// name() is pure virtual here, so we cannot use critical()
			spdlog::critical("Unsupported interfacial.type '{}', only 'constant' and 'wertheim' are supported", interfacial_type);
			exit(1);
		}
		_variable_k = (interfacial_type == "wertheim");
	}

	virtual ~FreeEnergyModel() {

	}

	virtual int N_species() = 0;
	virtual void der_bulk_free_energy(field_type *rho, float *rho_der, int grid_size) {
		critical("this model does not support CUDA simulations");
	}
	virtual double der_bulk_free_energy_expansive(int species, const SpeciesView<double> &) {
		critical("this model does not support expansive/contractive splitting");
		return 0.;
	}
	virtual double der_bulk_free_energy_contractive(int species, const SpeciesView<double> &) {
		critical("this model does not support expansive/contractive splitting");
		return 0.;
	}
	virtual void der_bulk_free_energy(const MultiField<double> &rho, MultiField<double> &rho_der) = 0;
	virtual double bulk_free_energy(const SpeciesView<double> &) = 0;

	virtual double pressure(int species, const SpeciesView<double> &) {
		critical("this model does not support the pressure coupling");
		return 0.;
	}

	virtual void set_mobility(field_type *rho, double M0, field_type *mobility, int grid_size) {
		critical("this model does not support CUDA simulations");
	}
	virtual void set_mobility(const MultiField<double> &rho, double M0, MultiField<double> &mobility) {
		critical("this model does not support mobility coupling");
	}

	/// true if the interfacial coefficient k depends on the density (interfacial.type = "wertheim")
	bool has_variable_k() const {
		return _variable_k;
	}

	virtual bool supports_variable_k() const {
		return false;
	}

	/// evaluate k(rho) and its derivative dk/drho (internal units) in each bin
	virtual void interfacial_coefficient(const MultiField<double> &rho, MultiField<double> &k, MultiField<double> &k_der) {
		critical("this model does not support a density-dependent interfacial coefficient");
	}

	/// the same as above, on the GPU: rho, k and k_der are device arrays of grid_size elements
	virtual void interfacial_coefficient(field_type *rho, float *k, float *k_der, int grid_size) {
		critical("this model does not support a density-dependent interfacial coefficient in CUDA simulations");
	}

protected:
	bool _variable_k = false;
	double _user_to_internal;
	double _density_conversion_factor;
	/// d/drho of rho * log(rho * _density_conversion_factor) contains this constant, which must be part of the
	/// chemical potential: it is irrelevant for Cahn-Hilliard dynamics but not for Allen-Cahn or for printed values
	double _log_density_conversion_factor;
	bool _use_CUDA;
};

} /* namespace ch */

#endif /* SRC_MODELS_FREEENERGYMODEL_H_ */
