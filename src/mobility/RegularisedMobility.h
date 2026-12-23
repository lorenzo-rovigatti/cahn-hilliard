/*
 * RegularisedMobility.h
 *
 * Created on: 12/22/2025
 *      Author: Lorenzo
*/

#ifndef REGULARISEDMOBILITY_H
#define REGULARISEDMOBILITY_H

#include "IMobility.h"

#ifndef NOCUDA
#include "../CUDA/mobility/mobility_kernels.cuh"
#endif

namespace ch {

template<int dims>
class RegularisedMobility: public IMobility<dims> {
public:
    RegularisedMobility(SimulationState<dims>& state, double M, double rho_min) :
            IMobility<dims>(state),
            _M(M / state.user_to_internal), // proportional to m^-1
            _rho_min(rho_min / CUB(state.user_to_internal)) { // proportional to m^-3, like the density
    }

    ~RegularisedMobility() {}

    void update_mobility() override {
        if(this->_sim_state.use_CUDA) {
#ifndef NOCUDA
            regularised_mobility_CUDA(this->_sim_state.CUDA_rho, this->_sim_state.CUDA_mobility, _M, _rho_min, this->_sim_state.rho.size());
#endif
            return;
        }

        const int N_bins = this->_sim_state.rho.bins();
        #pragma omp parallel for schedule(static)
        for(int idx = 0; idx < N_bins; idx++) {
            for(int species = 0; species < this->_sim_state.rho.species(); species++) {
                double M = _M * this->_sim_state.rho(idx, species) / (this->_sim_state.rho(idx, species) + _rho_min);
                this->_sim_state.mobility(idx, species) = M;
            }
        }
    }

    GET_NAME(RegularisedMobility)

private:
    double _M;
    double _rho_min;
};

} /* namespace ch */

#endif /* REGULARISEDMOBILITY_H */
