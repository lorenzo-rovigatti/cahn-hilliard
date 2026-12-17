#ifndef EULERCPU_H
#define EULERCPU_H

#include "Integrator.h"

#include "../utils/Gradient.h"

namespace ch {

template<int dims>
class EulerCPU : public Integrator<dims> {
public:
    EulerCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    ~EulerCPU();

    void evolve() override;

    GET_NAME(EulerCPU)

protected:
    MultiField<double> _rho_der;

    bool _supports_AllenCahn() const override {
        return true;
    }
};

} /* namespace ch */

#endif /* EULERCPU_H */
