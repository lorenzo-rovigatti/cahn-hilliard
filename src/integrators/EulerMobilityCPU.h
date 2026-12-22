#ifndef EULERMOBILITYCPU_H
#define EULERMOBILITYCPU_H

#include "EulerCPU.h"

#include <random>

namespace ch {

template<int dims>
class EulerMobilityCPU : public EulerCPU<dims> {
public:
    EulerMobilityCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    ~EulerMobilityCPU();

    void evolve() override;

    GET_NAME(EulerMobilityCPU)

protected:
    bool _supports_nonconstant_mobility() const override {
        return true;
    }

    bool _supports_variable_k() const override {
        return true;
    }

    // the flux-based update below does not implement Allen-Cahn dynamics (EulerCPU does)
    bool _supports_AllenCahn() const override {
        return false;
    }

private:
    bool _with_noise = false;
    double _noise_factor = 0.0;
    std::mt19937 _generator;
    std::normal_distribution<double> _normal_dist{0.0, 1.0};
    MultiField<double> _mu;
    MultiField<double> _k, _k_der; // k(rho) and dk/drho, allocated only if k depends on the density
    MultiField<Gradient<dims>> _flux, _stochastic_flux;
};

} /* namespace ch */

#endif /* EULERMOBILITYCPU_H */
