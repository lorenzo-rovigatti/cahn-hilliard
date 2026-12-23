/*
 * mobility_kernels.cuh
 *
 * GPU versions of the density-dependent mobilities that do not depend on the free-energy model. They act on the
 * device copies of rho and of the mobility (sim_state.CUDA_rho and sim_state.CUDA_mobility).
 */

#ifndef SRC_CUDA_MOBILITY_MOBILITY_KERNELS_CUH_
#define SRC_CUDA_MOBILITY_MOBILITY_KERNELS_CUH_

#include "../../defs_CUDA.h"

namespace ch {
    /// M = D * max(rho, 0)
    void linear_mobility_CUDA(const field_type *rho, field_type *mobility, double D, int grid_size);
    /// M = M0 * rho / (rho + rho_min)
    void regularised_mobility_CUDA(const field_type *rho, field_type *mobility, double M0, double rho_min, int grid_size);
}

#endif /* SRC_CUDA_MOBILITY_MOBILITY_KERNELS_CUH_ */
