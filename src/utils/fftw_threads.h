/*
 * fftw_threads.h
 *
 * Enables multithreaded FFTW plans when the code is compiled with OpenMP and fftw3_omp is available.
 */

#ifndef SRC_UTILS_FFTW_THREADS_H_
#define SRC_UTILS_FFTW_THREADS_H_

#include <fftw3.h>

#ifdef CH_FFTW_OMP
#include <omp.h>
#endif

namespace ch {
namespace utils {

/// Must be called before creating FFTW plans: the plans created afterwards use as many threads as OpenMP does
inline void init_fftw_threads() {
#ifdef CH_FFTW_OMP
	static bool initialised = false;
	if(!initialised) {
		fftw_init_threads();
		initialised = true;
	}
	fftw_plan_with_nthreads(omp_get_max_threads());
#endif
}

} /* namespace utils */
} /* namespace ch */

#endif /* SRC_UTILS_FFTW_THREADS_H_ */
