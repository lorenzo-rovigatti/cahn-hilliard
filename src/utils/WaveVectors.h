/*
 * WaveVectors.h
 *
 * The wave vectors of the half-complex (r2c / c2r) transforms of an N^dims periodic grid with spacing dx, used by all
 * the pseudospectral integrators (CPU and CUDA).
 *
 * The layout is that of FFTW and cuFFT for a row-major array of extents (N, ..., N): the last index runs fastest and
 * only takes the N / 2 + 1 non-negative frequencies. Component d of the wave vector refers to the d-th index of that
 * layout, and the signed frequency of an index i along a full dimension is i for i < N / 2 and i - N otherwise.
 */

#ifndef SRC_UTILS_WAVEVECTORS_H_
#define SRC_UTILS_WAVEVECTORS_H_

#include <array>
#include <cmath>
#include <vector>

namespace ch {

template<int dims>
struct WaveVectors {
	/// number of complex values of the transform of a single species: N^(dims - 1) * (N / 2 + 1)
	int hat_grid_size = 0;
	/// the components of the wave vectors
	std::array<std::vector<double>, dims> k;
	/// their squared moduli
	std::vector<double> k2;
	/// 1 for the modes kept by the two-thirds rule (|k| < 2/3 of the Nyquist wave number), 0 otherwise
	std::vector<double> dealiaser;

	/// the extents of the real-space array, as expected by the FFTW and cuFFT planners
	std::array<int, dims> real_extents;

	WaveVectors(int N, double dx) {
		real_extents.fill(N);
		const int half = N / 2 + 1;
		hat_grid_size = half;
		for(int d = 0; d < dims - 1; d++) {
			hat_grid_size *= N;
		}

		const double k_cut = (2.0 / 3.0) * M_PI / dx;

		for(int d = 0; d < dims; d++) {
			k[d].resize(hat_grid_size);
		}
		k2.resize(hat_grid_size);
		dealiaser.resize(hat_grid_size);

		for(int h = 0; h < hat_grid_size; h++) {
			// decompose h into the indices along each dimension (the last one runs fastest)
			int freq[dims];
			int rest = h;
			freq[dims - 1] = rest % half;
			rest /= half;
			for(int d = dims - 2; d >= 0; d--) {
				const int i = rest % N;
				rest /= N;
				freq[d] = (i < N / 2) ? i : i - N;
			}

			double k2_h = 0.0;
			for(int d = 0; d < dims; d++) {
				const double k_d = 2.0 * M_PI * freq[d] / (N * dx);
				k[d][h] = k_d;
				k2_h += k_d * k_d;
			}
			k2[h] = k2_h;
			dealiaser[h] = (std::sqrt(k2_h) < k_cut) ? 1.0 : 0.0;
		}
	}

	/// a copy of v (of size hat_grid_size) repeated n_species times, converted to T, for arrays indexed as
	/// species * hat_grid_size + h
	template<typename T = double>
	static std::vector<T> per_species(const std::vector<double> &v, int n_species) {
		std::vector<T> res;
		res.reserve(v.size() * n_species);
		for(int s = 0; s < n_species; s++) {
			res.insert(res.end(), v.begin(), v.end());
		}
		return res;
	}
};

} /* namespace ch */

#endif /* SRC_UTILS_WAVEVECTORS_H_ */
