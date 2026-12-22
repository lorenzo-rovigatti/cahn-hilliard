#include "Integrator.h"

namespace ch {

template<int dims>
Integrator<dims>::Integrator(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
                _sim_state(sim_state),
                _grid(sim_state.grid),
                _rho(sim_state.rho),
                _N_species(model->N_species()),
                _model(model) {

    _mobility_type = _config_optional_value<std::string>(config, "mobility.type", "constant");
    // with a density-dependent k the coefficient is computed by the model
    _k_laplacian = model->has_variable_k() ? std::vector<double>(model->N_species(), 0.0) : _config_array_values<double>(config, "k", model->N_species());
    _species_evolution_name = _config_optional_array_values<std::string>(config, "species_evolution", "CH", model->N_species());
    _species_AC_chemical_potential = _config_optional_array_values<double>(config, "species_AC_chemical_potential", 0.0, model->N_species());
    // filled here so that the constructors of the derived classes can use it; the names are checked in validate()
    for(auto &evolution : _species_evolution_name) {
        _species_evolution.push_back((evolution == "AC") ? EvolutionType::AC : EvolutionType::CH);
    }
    _dt = _config_value<double>(config, "dt");
    _dx = _grid.dx(); // already in internal units
    for(auto &k : _k_laplacian) {
        k *= std::pow(sim_state.user_to_internal, 5); // proportional to m^5
    }

    _N_per_dim = _grid.N();
    _N_bins = _grid.size();
    
    std::stringstream k_laplacian_str;
    for(auto k : _k_laplacian) {
        k_laplacian_str << k << " ";
    }

    info("Integrator initialized with dt = {}, dx = {}, k = {}, mobility type: {}", _dt, _dx, model->has_variable_k() ? "density-dependent" : k_laplacian_str.str(), _mobility_type);
    info("Evolving each species with the following dynamics: {}, Allen-Cahn chemical potential: {}", fmt::join(_species_evolution_name, ", "), fmt::join(_species_AC_chemical_potential, ", "));
}

template<int dims>
Integrator<dims>::~Integrator() {

}

template<int dims>
void Integrator<dims>::validate() {
    if(!_supports_nonconstant_mobility() && _mobility_type != "constant") {
        this->critical("The selected integrator only supports constant mobility");
    }

    if(_model->has_variable_k() && !_supports_variable_k()) {
        this->critical("The selected integrator only supports a constant interfacial coefficient (interfacial.type = \"constant\")");
    }

    for(auto &evolution : _species_evolution_name) {
        if(evolution != "CH" && evolution != "AC") {
            this->critical("Unsupported evolution type '{}', only 'CH' and 'AC' are supported", evolution);
        }
        if(evolution == "AC" && !_supports_AllenCahn()) {
            this->critical("The selected integrator does not support Allen-Cahn evolution");
        }
    }
}

template class Integrator<1>;
template class Integrator<2>;
template class Integrator<3>;

} /* namespace ch */
