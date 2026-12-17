/*
 * PseudospectralCPU.h
 *
 * Created on: 3/27/2024
 *     Author: Lorenzo
*/

#ifndef PSEUDOSPECTRALCPU_H
#define PSEUDOSPECTRALCPU_H

#include "Integrator.h"

#include <array>
#include <complex>
#include <fftw3.h>

namespace ch {

/**
 * FFT semi-implicit Cahn–Hilliard with variable mobility via mobility splitting:
 *
 *   rho_t = div(M grad(mu)),   mu = f'(rho) - 2*k*lap(rho)
 *
 * Split mobility: M = M0 + (M - M0)
 *
 * Semi-implicit scheme (constant mobility M):
 *   (1 + dt*M*(S*k^2 + 2*kappa*k^4)) rho_hat^{n+1}
 *     = rho_hat^n - dt*M*k^2*(f'_hat(rho^n) - S*rho_hat^n)
 *
 * Config keys:
 *   pseudospectral.S             (double, default: 0.0)    // stabilising splitting constant
 *   pseudospectral.use_dealias   (bool,   default: false)  // two-thirds rule applied to f'_hat
 */
template<int dims>
class PseudospectralCPU : public Integrator<dims> {
public:
    PseudospectralCPU(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    ~PseudospectralCPU();

    void evolve() override;

    GET_NAME(PseudospectralCPU)

protected:
    std::array<int, dims> _reciprocal_n; // the dimensions of the grids to be transformed
	int hat_grid_size; // n1 x n2 x ... x (n_d / 2 + 1)
	int hat_vector_size; // hat_grid_size * N_species
	std::vector<std::complex<double>> rho_hat, rho_hat_copy, f_der_hat;
	MultiField<double> f_der;
	std::vector<double> sqr_wave_vectors, dealiaser;
	bool use_dealias = false;

	bool _supports_AllenCahn() const override {
		return true;
	}
	double _splitting_S;

	fftw_plan rho_inverse_plan, f_der_plan;
};

} /* namespace ch */

#endif /* PSEUDOSPECTRALCPU_H */
