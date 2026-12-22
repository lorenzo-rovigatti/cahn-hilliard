/*
 * CahnHilliard.h
 *
 *  Created on: Jul 14, 2023
 *      Author: lorenzo
 */

#ifndef SRC_CAHNHILLIARD_H_
#define SRC_CAHNHILLIARD_H_

#include "defs.h"
#include "SimulationState.h"
#include "utils/Gradient.h"
#include "utils/MultiField.h"
#include "models/FreeEnergyModel.h"
#include "integrators/Integrator.h"
#include "mobility/IMobility.h"

#include <vector>
#include <string>

namespace ch {

template<int dims>
class CahnHilliard : public Object {
public:
	int N = 0;
	int grid_size = 0;
	double dt = 0.0;
	std::vector<double> k_laplacian;
	double dx = 0.0;
	double V_bin;
	FreeEnergyModel *model = nullptr;
	std::unique_ptr<ch::Integrator<dims>> integrator;
	std::unique_ptr<IMobility<dims>> mobility = nullptr;

	CahnHilliard(SimulationState<dims> &sim_state, FreeEnergyModel *m, toml::table &config);
	~CahnHilliard();

	void evolve();

	double average_mass();
	double average_free_energy();
	
	MultiField<double> pressure();
	double average_pressure();

	MultiField<double> chemical_potential();
	double average_chemical_potential();

	GET_NAME(Simulation manager)

private:
	SimulationState<dims> &_sim_state;
	MultiField<double> _k, _k_der; // k(rho) and dk/drho, used only if k depends on the density
	void _update_variable_k();
	double _user_to_internal, _internal_to_user;
	bool _output_ready = false;
	int _d_vec_size;
	std::string _grid_size_str;
};

} /* namespace ch */

#endif /* SRC_CAHNHILLIARD_H_ */
