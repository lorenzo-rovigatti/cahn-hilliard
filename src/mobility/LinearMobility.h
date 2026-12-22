/*
 * LinearMobility.h
 *
 * M = D * rho, i.e. the mobility of particles that diffuse with a density-independent diffusion coefficient D
*/

#ifndef LINEARMOBILITY_H
#define LINEARMOBILITY_H

#include "IMobility.h"

#include <algorithm>

namespace ch {

template<int dims>
class LinearMobility: public IMobility<dims> {
public:
    LinearMobility(SimulationState<dims>& state, double D) :
            IMobility<dims>(state),
            _D(D * SQR(state.user_to_internal)) { // proportional to m^2, so that D * rho is proportional to m^-1
    }

    ~LinearMobility() {}

    void update_mobility() override {
        const int N_bins = this->_sim_state.rho.bins();
        #pragma omp parallel for schedule(static)
        for(int idx = 0; idx < N_bins; idx++) {
            for(int species = 0; species < this->_sim_state.rho.species(); species++) {
                // the noise can make the density (slightly) negative, but the mobility cannot be
                this->_sim_state.mobility(idx, species) = _D * std::max(this->_sim_state.rho(idx, species), 0.0);
            }
        }
    }

    GET_NAME(LinearMobility)

private:
    double _D;
};

} /* namespace ch */

#endif /* LINEARMOBILITY_H */
