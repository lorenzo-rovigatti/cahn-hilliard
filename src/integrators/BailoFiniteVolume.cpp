/*
 * BailoFiniteVolume.cpp
 *
 * Created on: 4/1/2024
 *     Author: Lorenzo
*/

#include "BailoFiniteVolume.h"

#include <fsolve/fsolve.hpp>

namespace ch {

int N_species;
int N_bins;
std::vector<double> k_laplacian; // one value per species
double dx;
double dt;
FreeEnergyModel *fe_model;
MultiField<double> rho_curr;
MultiField<double> base_csi;

template<int dims> BailoFiniteVolume<dims> *bailo;

double laplacian_1D(double *rho, int species, int idx) {
	int idx_m = (idx - 1 + N_bins) & (N_bins - 1);
	int idx_p = (idx + 1) & (N_bins - 1);

	return (rho[species * N_bins + idx_m] + rho[species * N_bins + idx_p] - 2.0 * rho[species * N_bins + idx]) / SQR(dx);
}

template<int dims>
void to_solve(int n, double *rho, double *fvec) {
	static MultiField<double> csi(N_bins, N_species);
    static MultiField<double> F_half(N_bins, N_species);

    for(int idx = 0; idx < N_bins; idx++) {
		SpeciesView<double> rho_species(rho + idx, csi.bins(), N_species);
        for(int species = 0; species < N_species; species++) {
			double F_der_con = fe_model->der_bulk_free_energy_contractive(species, rho_species);
			double interf_con = 2 * k_laplacian[species] * laplacian_1D(rho, species, idx);
			csi(idx, species) = base_csi(idx, species) + F_der_con - 0.5 * interf_con;
        }
    }

	for(int idx = 0; idx < N_bins; idx++) {
		int prev_idx = (idx == 0) ? N_bins - 1 : idx - 1;
        for(int species = 0; species < N_species; species++) {
			F_half(idx, species) = -(csi(prev_idx, species) - csi(idx, species)) / dx;
		}
	}

	for(int idx = 0; idx < N_bins; idx++) {
		int next_idx = (idx == N_bins - 1) ?  0 : idx + 1;
        for(int species = 0; species < N_species; species++) {
			int matrix_idx = species * N_bins + idx;
			fvec[matrix_idx] = rho[matrix_idx] - rho_curr(idx, species) + (F_half(idx, species) - F_half(next_idx, species)) * dt / dx;
		}
	}
}

template<int dims>
BailoFiniteVolume<dims>::BailoFiniteVolume(SimulationState<dims> &sim_state, FreeEnergyModel *model, toml::table &config) : 
		Integrator<dims>(sim_state, model, config) {
    _N_per_dim_minus_one = this->_N_per_dim - 1;
	_log2_N_per_dim = (int) std::log2(this->_N_per_dim);

	if(dims != 1) {
		// the residual function (to_solve) uses a 1D laplacian and 1D fluxes
		this->critical("The bailo integrator only supports 1D simulations");
	}

	k_laplacian = this->_k_laplacian;
	N_species = model->N_species();
    N_bins = this->_N_bins;
    fe_model = model;
    bailo<dims> = this;
	dx = this->_dx;
	dt = this->_dt;
	base_csi = MultiField<double>(N_bins, fe_model->N_species());
}

template<int dims>
BailoFiniteVolume<dims>::~BailoFiniteVolume() {

}

template<int dims>
void BailoFiniteVolume<dims>::evolve() {
    rho_curr = this->_rho;

	// we compute the explicit parts (expansive contributions) at the beginning
	for(int idx = 0; idx < N_bins; idx++) {
        for(int species = 0; species < fe_model->N_species(); species++) {
    		double F_der_exp = fe_model->der_bulk_free_energy_expansive(species, rho_curr.species_view(idx));
			double interf_exp = 2 * this->_k_laplacian[species] * bailo<dims>->cell_laplacian(rho_curr, species, idx);
			base_csi(idx, species) = F_der_exp - 0.5 * interf_exp;
        }
    }

    int n = this->_rho.bins() * this->_model->N_species();
    int lwa = (n * (3 * n + 13)) / 2;
    if(_wa.size() != (size_t) lwa) {
        _wa.resize(lwa);
        _solved = MultiField<double>(this->_rho.bins(), this->_model->N_species());
    }
    int info = fsolve(to_solve<dims>, n, this->_rho.data(), _solved.data(), 1.49012e-08, _wa.data(), lwa);
}

template<int dims>
void BailoFiniteVolume<dims>::_fill_coords(int coords[dims], int idx) {
	for(int d = 0; d < dims; d++) {
		coords[d] = idx & _N_per_dim_minus_one;
		idx >>= _log2_N_per_dim; // divide by N
	}
}

template<int dims>
int BailoFiniteVolume<dims>::_cell_idx(int coords[dims]) {
	int idx = 0;
	int multiply_by = 1;
	for(int d = 0; d < dims; d++) {
		idx += coords[d] * multiply_by;
		multiply_by <<= _log2_N_per_dim; // multiply by N
	}
	return idx;
}

template<int dims>
double BailoFiniteVolume<dims>::cell_laplacian(MultiField<double> &field, int species, int idx) {
    if constexpr (dims == 1) {
        int idx_m = (idx - 1 + this->_N_per_dim) & this->_N_per_dim_minus_one;
        int idx_p = (idx + 1) & this->_N_per_dim_minus_one;

        return (field(idx_m, species)
              + field(idx_p, species)
              - 2.0 * field(idx, species)) / SQR(this->_dx);
    } 
	else {
        int coords[dims];
        int coords_n[dims];
        this->_fill_coords(coords, idx);

        double sum = 0.0;

        for(int d = 0; d < dims; d++) {
            // minus direction
            memcpy(coords_n, coords, sizeof(coords));
            coords_n[d] = (coords[d] - 1 + this->_N_per_dim) & this->_N_per_dim_minus_one;
            sum += field(this->_cell_idx(coords_n), species);

            // plus direction
            memcpy(coords_n, coords, sizeof(coords));
            coords_n[d] = (coords[d] + 1) & this->_N_per_dim_minus_one;
            sum += field(this->_cell_idx(coords_n), species);
        }

        return (sum - 2.0 * dims * field(idx, species)) / SQR(this->_dx);
    }
}

template class BailoFiniteVolume<1>;
template class BailoFiniteVolume<2>;
template class BailoFiniteVolume<3>;

} /* namespace */
