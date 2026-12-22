/*
 * Grid.h
 *
 * The periodic, cubic grid of N^dims cells on which the fields live, and the finite-difference operators defined on
 * it. This is the only CPU implementation of the stencils: integrators and the analysis code (free energy, pressure,
 * chemical potential) all use it.
 *
 * Cells are stored with the first coordinate running fastest: idx = x + N * (y + N * z). Since N is a power of two,
 * the coordinate along d is made of the bits [d * bits, (d + 1) * bits) of idx, so that the neighbours of a cell can
 * be found with a few bit operations, without converting the index to coordinates and back.
 */

#ifndef SRC_UTILS_GRID_H_
#define SRC_UTILS_GRID_H_

#include "Gradient.h"
#include "MultiField.h"

#include <stdexcept>

namespace ch {

template<int dims>
class Grid {
public:
	Grid() = default;

	/// N must be a power of two, dx is in internal units
	Grid(int N, double dx) : _N(N), _mask(N - 1), _dx(dx), _dx2(dx * dx) {
		if(N <= 0 || (N & (N - 1)) != 0) {
			throw std::invalid_argument("The number of cells per dimension must be a power of two");
		}
		while((1 << _bits) < N) _bits++;
		_size = 1;
		for(int d = 0; d < dims; d++) {
			_size *= N;
		}
	}

	int N() const { return _N; }
	int size() const { return _size; }
	double dx() const { return _dx; }

	void fill_coords(int coords[dims], int idx) const {
		for(int d = 0; d < dims; d++) {
			coords[d] = idx & _mask;
			idx >>= _bits;
		}
	}

	int cell_idx(const int coords[dims]) const {
		int idx = 0;
		for(int d = dims - 1; d >= 0; d--) {
			idx = (idx << _bits) | (coords[d] & _mask);
		}
		return idx;
	}

	/// index of the cell next to idx along d (towards larger coordinates)
	int next(int idx, int d) const {
		const int shift = d * _bits;
		const int c = (idx >> shift) & _mask;
		return idx + ((((c + 1) & _mask) - c) << shift);
	}

	/// index of the cell next to idx along d (towards smaller coordinates)
	int prev(int idx, int d) const {
		const int shift = d * _bits;
		const int c = (idx >> shift) & _mask;
		return idx + ((((c - 1) & _mask) - c) << shift);
	}

	/// second-order central Laplacian
	double laplacian(const MultiField<double> &field, int species, int idx) const {
		double sum = 0.0;
		for(int d = 0; d < dims; d++) {
			sum += field(prev(idx, d), species);
			sum += field(next(idx, d), species);
		}
		return (sum - 2.0 * dims * field(idx, species)) / _dx2;
	}

	/// forward differences: component d lives on the face between idx and next(idx, d)
	Gradient<dims> gradient(const MultiField<double> &field, int species, int idx) const {
		Gradient<dims> grad;
		const double value = field(idx, species);
		for(int d = 0; d < dims; d++) {
			grad[d] = (field(next(idx, d), species) - value) / _dx;
		}
		return grad;
	}

	/// backward differences of a face-centred vector field (the adjoint of gradient)
	double divergence(const MultiField<Gradient<dims>> &flux, int species, int idx) const {
		double res = 0.0;
		for(int d = 0; d < dims; d++) {
			res += (flux(idx, species)[d] - flux(prev(idx, d), species)[d]) / _dx;
		}
		return res;
	}

	/// interfacial free energy density, sum_d k |d_d rho|^2, for a density-dependent k (interpolated on the faces)
	double interfacial_energy(const MultiField<double> &rho, const MultiField<double> &k, int species, int idx) const {
		double res = 0.0;
		for(int d = 0; d < dims; d++) {
			const int idx_n = next(idx, d);
			const double grad = (rho(idx_n, species) - rho(idx, species)) / _dx;
			res += 0.5 * (k(idx, species) + k(idx_n, species)) * grad * grad;
		}
		return res;
	}

	/// interfacial chemical potential for a density-dependent k, -2 div(k grad(rho)) + k' |grad(rho)|^2, where k' = dk/drho.
	/// This is the exact derivative of the sum over the grid of interfacial_energy(), and for constant k is -2 k laplacian(rho)
	double interfacial_potential(const MultiField<double> &rho, const MultiField<double> &k, const MultiField<double> &k_der, int species, int idx) const {
		double res = 0.0;
		for(int d = 0; d < dims; d++) {
			const int idx_n = next(idx, d);
			const int idx_p = prev(idx, d);
			const double grad_n = (rho(idx_n, species) - rho(idx, species)) / _dx;
			const double grad_p = (rho(idx, species) - rho(idx_p, species)) / _dx;
			const double k_n = 0.5 * (k(idx, species) + k(idx_n, species));
			const double k_p = 0.5 * (k(idx, species) + k(idx_p, species));
			res -= 2.0 * (k_n * grad_n - k_p * grad_p) / _dx;
			res += 0.5 * k_der(idx, species) * (grad_n * grad_n + grad_p * grad_p);
		}
		return res;
	}

private:
	int _N = 0;
	int _mask = 0;
	int _bits = 0;
	int _size = 0;
	double _dx = 1.0;
	double _dx2 = 1.0;
};

} /* namespace ch */

#endif /* SRC_UTILS_GRID_H_ */
