#ifndef SRC_INTEGRATORS_INTEGRATOR_H_
#define SRC_INTEGRATORS_INTEGRATOR_H_

#include "../Object.h"
#include "../SimulationState.h"
#include "../models/FreeEnergyModel.h"

namespace ch {

template<int dims>
class Integrator : public Object {
public:
    Integrator(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    virtual ~Integrator();

    virtual void validate();

    virtual void evolve() = 0;

    virtual void sync() {}

    GET_NAME(Integrator)

    enum class EvolutionType {
        CH,
        AC
    };

protected:
    SimulationState<dims> &_sim_state;
    /// the grid and its finite-difference operators, shared with the rest of the code
    const Grid<dims> &_grid;
    MultiField<double> &_rho;
    int _N_per_dim = 0;
    int _N_bins = 0;
    int _N_species = 0;
    double _dt = 0.0;
	std::vector<double> _k_laplacian;
    std::vector<std::string> _species_evolution_name;
    std::vector<EvolutionType> _species_evolution;
    // when evolving a species with Allen-Cahn dynamics, we can also fix its chemical potential to a constant value
    std::vector<double> _species_AC_chemical_potential;
	double _dx = 0.0;
    std::string _mobility_type;

    FreeEnergyModel *_model;

    virtual bool _supports_AllenCahn() const {
        return false;
    }

    bool _is_AC(int species) const {
        return _species_evolution[species] == EvolutionType::AC;
    }

    /// whether the integrator can handle a density-dependent interfacial coefficient (interfacial.type != "constant")
    virtual bool _supports_variable_k() const {
        return false;
    }

    virtual bool _supports_nonconstant_mobility() const {
        return false;
    }
};

} /* namespace ch */

#endif