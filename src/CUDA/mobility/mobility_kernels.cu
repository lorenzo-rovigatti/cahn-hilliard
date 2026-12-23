#include "mobility_kernels.cuh"

// the mobilities are computed in double precision (unless CUDA_FIELD_FLOAT is defined), as on the CPU: they are
// memory-bound kernels, and in this way the GPU mobility is the same as the CPU one

__global__ void _linear_mobility_kernel(const field_type *rho, field_type *mobility, field_type D, int grid_size) {
    if(IND >= grid_size) return;

    // the noise can make the density (slightly) negative, but the mobility cannot be
    field_type r = rho[IND];
    mobility[IND] = D * (r > (field_type) 0 ? r : (field_type) 0);
}

__global__ void _regularised_mobility_kernel(const field_type *rho, field_type *mobility, field_type M0, field_type rho_min, int grid_size) {
    if(IND >= grid_size) return;

    field_type r = rho[IND];
    mobility[IND] = M0 * r / (r + rho_min);
}

namespace ch {

void linear_mobility_CUDA(const field_type *rho, field_type *mobility, double D, int grid_size) {
    const int blocks = grid_size / BLOCK_SIZE + 1;
    _linear_mobility_kernel<<<blocks, BLOCK_SIZE>>>(rho, mobility, (field_type) D, grid_size);
}

void regularised_mobility_CUDA(const field_type *rho, field_type *mobility, double M0, double rho_min, int grid_size) {
    const int blocks = grid_size / BLOCK_SIZE + 1;
    _regularised_mobility_kernel<<<blocks, BLOCK_SIZE>>>(rho, mobility, (field_type) M0, (field_type) rho_min, grid_size);
}

} /* namespace ch */
