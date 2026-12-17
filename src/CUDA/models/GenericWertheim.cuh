/*
 * GenericWertheim.cuh
 *
 *  Created on: Apr 11, 2025
 *      Author: lorenzo
 */

#ifndef SRC_CUDA_MODELS_GENERICWERTHEIM_CUH_
#define SRC_CUDA_MODELS_GENERICWERTHEIM_CUH_


#include <vector>

#include "../../defs_CUDA.h"

/// maximum number of distinct patch types supported by the CUDA solver of the mass-action equations
#define GW_MAX_UNIQUE_PATCHES 16

namespace ch {
    /**
     * @param species_patches N_species x N_unique_patches; for each species, its unique patches (compact index, multiplicity), padded with {0, 0}
     * @param C N_species x N_unique_patches x N_unique_patches; W_ij = sum_s rho_s C[s][i][j] is the matrix of the mass-action equations
     * @param B2 N_species x N_species
     */
    void init_generic_wertheim_symbols(int N_species, int N_unique_patches, const std::vector<ushort2> &species_patches,
        const std::vector<double> &C, const std::vector<double> &B2);
    void generic_wertheim_der_bulk_free_energy(field_type *rho, float *rho_der, int grid_size, float log_density_conversion_factor);
}

#endif /* SRC_CUDA_MODELS_GENERICWERTHEIM_CUH_ */
