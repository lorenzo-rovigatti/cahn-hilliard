/*
 * PseudospectralCUDA.h
 *
 * Created on: 3/29/2024
 *      Author: Lorenzo
*/

#ifndef PSEUDOSPECTRALCUDA_H
#define PSEUDOSPECTRALCUDA_H

#include "../../defs_CUDA.h"

#include "CUDAIntegrator.h"

namespace ch {

template<int dims>
class PseudospectralCUDA : public CUDAIntegrator<dims> {
public:
    PseudospectralCUDA(SimulationState<dims> &sim_state,FreeEnergyModel *model, toml::table &config);

    ~PseudospectralCUDA();

    void evolve() override;

    GET_NAME(PseudospectralCUDA)

private:
    int _hat_vector_size;
    cufftFieldComplex *_d_rho_hat = nullptr, *_d_rho_hat_copy = nullptr;
	cufftComplex *_d_f_der_hat = nullptr;
	/// if true (and the fields are stored in double precision) the inverse transform rho_hat -> rho is carried
	/// out in single precision (pseudospectral.single_precision_inverse_fft); rho_hat, which carries the state of the
	/// simulation, stays in double precision
	bool _single_precision_inverse = false;
	cufftComplex *_d_rho_hat_copy_f = nullptr;
	float *_d_rho_f = nullptr;
	float *_d_sqr_wave_vectors = nullptr; 
	float *_d_dealiaser = nullptr;
	bool _use_dealias = false;

	cufftHandle _d_rho_inverse_plan, _d_f_der_plan;

	bool _supports_AllenCahn() const override {
		return true;
	}
};

} /* namespace ch */

#endif /* PSEUDOSPECTRALCUDA_H */
