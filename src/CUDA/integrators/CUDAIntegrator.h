/*
 * CUDAIntegrator.h
 *
 * Created on: 3/29/2024
 *      Author: Lorenzo
*/

#ifndef CUDAINTEGRATOR_H
#define CUDAINTEGRATOR_H

#include "../../defs_CUDA.h"

#include "../../integrators/Integrator.h"

namespace ch {

template<int dims>
class CUDAIntegrator : public Integrator<dims> {
public:
    CUDAIntegrator(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    ~CUDAIntegrator();

    void sync() override;

    GET_NAME(CUDAIntegrator)

protected:
    void _CPU_GPU();

    /// if k depends on the density, adds the interfacial part of the chemical potential to _d_rho_der, which must
    /// already contain the bulk part. Leaves k(rho) in _d_k
    void _add_variable_k_potential();

    int _d_vec_size;
	MultiField<field_type> _h_rho;
	field_type *_d_rho = nullptr; // points to sim_state.CUDA_rho
	float *_d_rho_der = nullptr;

    // k(rho) and dk/drho, allocated only if k depends on the density (see FreeEnergyModel::interfacial_coefficient)
    float *_d_k = nullptr;
    float *_d_k_der = nullptr;

    MultiField<field_type> _h_mobility;
	field_type *_d_mobility = nullptr; // points to sim_state.CUDA_mobility

    int _grid_size;
    bool _output_ready = false;
};

} /* namespace ch */

#endif /* CUDA_INTEGRATOR_H */
