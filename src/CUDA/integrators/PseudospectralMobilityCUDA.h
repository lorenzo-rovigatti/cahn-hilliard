/*
 * PseudospectralMobilityCUDA.h
 *
 * Created on: 12/23/2026
 *      Author: Lorenzo
*/

#ifndef PSEUDOSPECTRALMOBILITYCUDA_H
#define PSEUDOSPECTRALMOBILITYCUDA_H

#include "../../defs_CUDA.h"

#include "CUDAIntegrator.h"

namespace ch {

/*
 * The GPU version of PseudospectralMobilityCPU, without the GMRES solver. See PseudospectralMobilityCPU.h for the
 * algorithms:
 *
 *  - constant k: the variable-mobility part of the flux, (M - M0) grad(mu), is computed with spectral derivatives and
 *    the rest is treated semi-implicitly with the reference mobility M0 = max(M);
 *  - density-dependent k, or constant k with pseudospectral.face_fluxes = true: the flux M grad(mu) is computed on the
 *    faces of the cells (as in euler_mobility), and the stabilising operator 1 + dt [M0 S q^2 + 2 max(k M) q^4] is
 *    inverted in Fourier space.
 *
 * As in the other CUDA integrators, the chemical potential and the fluxes are computed in single precision, while
 * rho_hat, which carries the state of the simulation, and the real-space density are double (unless CUDA_FIELD_FLOAT is
 * defined). The maxima of M and k M are computed on the device, so that a time step does not need any
 * synchronisation with the host.
 */
template<int dims>
class PseudospectralMobilityCUDA : public CUDAIntegrator<dims> {
public:
    PseudospectralMobilityCUDA(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config);

    ~PseudospectralMobilityCUDA();

    void evolve() override;

    GET_NAME(PseudospectralMobilityCUDA)

protected:
    bool _supports_nonconstant_mobility() const override { return true; }
    bool _supports_variable_k() const override { return true; }

private:
    int _hat_grid_size = 0;
    int _hat_vector_size = 0;
    float _S = 0.f;
    bool _use_dealias = false;
    /// true if the fluxes are computed on the faces of the cells: always if k depends on the density, optional
    /// (pseudospectral.face_fluxes) otherwise
    bool _face_fluxes = false;

    cufftFieldComplex *_d_rho_hat = nullptr, *_d_rho_hat_copy = nullptr;
    /// transform of the bulk chemical potential (spectral fluxes) or of the divergence of the fluxes (face fluxes)
    cufftComplex *_d_f_der_hat = nullptr;
    /// dims vector fields (grad mu and then the fluxes) in real and Fourier space, used only with spectral fluxes
    float *_d_vec = nullptr;
    cufftComplex *_d_vec_hat = nullptr;
    /// divergence of the fluxes, used only with face fluxes
    float *_d_div = nullptr;

    /// q^2 of the spectral or (with face fluxes) of the finite-difference laplacian, of size _hat_grid_size
    float *_d_sqr_wave_vectors = nullptr;
    /// the dims components of the wave vectors, used only with spectral fluxes
    float *_d_wave_vectors = nullptr;
    float *_d_dealiaser = nullptr;
    /// max(M) and max(k M) of each species
    double *_d_maxima = nullptr;

    cufftHandle _f_der_plan, _rho_inverse_plan, _vec_forward_plan, _vec_inverse_plan;

    void _compute_maxima();
    void _evolve_constant_k();
    void _evolve_face_fluxes();
};

} /* namespace ch */

#endif /* PSEUDOSPECTRALMOBILITYCUDA_H */
