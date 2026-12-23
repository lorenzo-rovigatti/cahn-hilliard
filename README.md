# Cahn-Hilliard

A simple code to simulate spinodal decomposition through the Cahn-Hilliard equation. 

## Compilation

Compilation requires CMake. Follow these steps to compile the code:

1. `mkdir build`
2. `cd build`
3. `cmake ..`
4. `make`

At the end of the process the executables `ch_1D`, `ch_2D`, and `ch_3D` will be placed in the `build/bin` folder.

If OpenMP is available, the CPU code (free energy models, integrators, mobilities and the averages printed to `energy.dat`) is multithreaded, and so are FFTW transforms when `fftw3_omp` is found. Use the `OMP_NUM_THREADS` environment variable to set the number of threads, or pass `-DOPENMP=OFF` to `cmake` to compile without OpenMP. Printed averages are summed in a thread-dependent order, so their last digits may change with the number of threads.

## Tests

The tests are written in Python (they need `pytest` and `numpy`) and run the compiled binaries. From the repository root, run `pytest` to test the binaries in `build/bin`, or `CH_BUILD_DIR=/path/to/build pytest` to test those of another build directory. Running `ctest` inside a build directory tests the binaries of that directory.

- `tests/test_landau.py`: mass conservation and regression tests for the Landau free energy.
- `tests/test_wertheim.py`: the chemical potential and the free energy printed by the code are compared with an independent Python implementation of the Wertheim models (`tests/wertheim_reference.py`), in 1D, 2D and 3D and with `distance_scaling_factor` different from 1. It also checks that Allen-Cahn runs relax to the analytical state with `mu = h`, that Cahn-Hilliard runs conserve the mass of each species and never increase the free energy, that `simple_wertheim` and `saleh` give the same trajectories as the equivalent `generic_wertheim` models, and compares a few runs with stored references.
- `tests/test_mobility.py`: runs with `linear`, `regularised` and `free_energy` mobilities are compared with an independent Python integrator, also with `distance_scaling_factor` different from 1.
- `tests/test_variable_k.py`: free energy, chemical potential and dynamics with `interfacial.type = "wertheim"`, for `simple_wertheim` and `generic_wertheim`, and its input validation. The closed form of the matrix `k` of `generic_wertheim` is checked against the numerical $q^2$ coefficient of the inverse structure factor of the bonded trees.
- `tests/test_integrators.py`: cross-checks between integrators (`bailo` vs `euler`, `pseudospectral_mobility` with a constant mobility vs `pseudospectral`, `pseudospectral_mobility` with `pseudospectral.face_fluxes = true` vs `euler_mobility`) and input validation.
- `tests/test_cuda.py`: each run is performed with `use_CUDA = false` and `true` and the results are compared (Landau and Wertheim models, all CUDA integrators, all the mobilities available on the GPU, and the density-dependent interfacial coefficient). These tests are skipped if the binaries were compiled without CUDA support or no GPU is available. The CUDA kernels compute the chemical potential in single precision, so the tolerance is `2e-5` (`2e-4` for builds compiled with `-DCUDA_FIELD_FLOAT`); set `CH_CUDA_RTOL` to override it.

The reference files used by the regression tests can be regenerated with `tests/generate_landau_references.py` and `tests/generate_wertheim_references.py`. Do it only when a change of the results is intended.

## Usage

The executables run simulations in the corresponding spatial dimension and take one mandatory argument: a `TOML` file containing the simulation options.

Look at the `examples` folder for some runnable input files. Most of the options should be self-explanatory. The code prints an output consisting of four columns (time, free energy per bin, mass per bin and time step) both to the standard output and to file. It also appends configurations to the trajectory files (one for each species). In addition, the code also prints standalone configuration files every time 

The sections below describe the input keys. Non-mandatory options show their default values in brackets. TOML numeric values may generally be written as integers or floating-point values; arrays must be homogeneous.

- `steps` (integer, required): number of integration steps to run. Must be >= 0. Parsed as a 64-bit integer.
- `seed` (integer, optional, default: `time(NULL)`): seed used to initialise the RNG (parsed as 64-bit integer).
- `free_energy` (string, required): selects one of `landau`, `simple_wertheim`, `saleh`, `generic_wertheim`, or `ricci` (see [Free energy models](#free-energy-models)).
- `N` (integer, required): linear size per dimension. Must be a power of two. The total number of cells is `N` (1D), `N*N` (2D) or `N*N*N` (3D) depending on the executable.
- `k` (single value or array, required): interfacial penalty coefficient(s). The code accepts either a single numeric value (applied to all species) or an array with one value per species. Values may only be specified as floating point numbers. It must not be set if `interfacial.type = "wertheim"`.
- `interfacial.type` (string, optional, default: `"constant"`): `constant` uses `k`, `wertheim` computes a density-dependent coefficient; see [Interfacial term](#interfacial-term).
- `interfacial.bond_length` (double, required if `interfacial.type = "wertheim"`): root-mean-square distance between the centres of two bonded particles, in user units.
- `interfacial.bond_lengths` (array of tables, optional, `generic_wertheim` only): per-pair overrides of `interfacial.bond_length`, e.g. `[{ interaction = "0-1", value = 20.0 }]`, where `interaction` names two patch types.
- `dt` (double, required): time step used by the integrator.
- `dx` (double, optional, default: `1.0`): physical bin size (units used by the user). The code rescales `dx` internally according to `distance_scaling_factor`.
- `distance_scaling_factor` (double, optional, default: `1.0`): rescales user lengths to the internal units. Internally the code multiplies `dx` by `user_to_internal` and rescales `k` and densities accordingly; changing this can improve numerical stability for particular models.
- `integrator` (string, optional, default: `"euler"`): integration scheme. Supported values are `euler`, `euler_mobility`, `pseudospectral`, `pseudospectral_mobility`, and `bailo`. CUDA implementations are selected automatically where available.
- `use_CUDA` (bool, optional, default: `false`): enable CUDA-enabled integrators (when built with CUDA support).
- `species_evolution` (string or array, optional, default: `"CH"`): evolution equation for each species. Accepted values are `"CH"` (conserved Cahn–Hilliard dynamics) and `"AC"` (non-conserved Allen–Cahn dynamics). A single value is replicated for all species; an array supplies one value per species. Allen–Cahn is supported by the `euler` and `pseudospectral` integrators, on both CPU and CUDA.
- `species_AC_chemical_potential` (number or array, optional, default: `0.0`): per-species constant used by Allen–Cahn evolution. For an `AC` species, the update is `∂rho/∂t = -M (mu - species_AC_chemical_potential)`, so that the species relaxes towards a state with the imposed chemical potential. The value is the dimensionless chemical potential `βμ`, including the ideal-gas term `ln(rho)` with `rho` in user units. It is ignored for `CH` species.
- `mobility.type` (string, optional, default: `"constant"`): mobility implementation. Supported values are `constant`, `free_energy`, `linear`, `regularised`, and `gel`; see [Mobility](#mobility).
- `mobility.M` (double, optional, default: `1.0`): base mobility used by `constant`, `free_energy`, and `regularised` mobility.
- `mobility.D` (double, required by `linear` mobility): diffusion coefficient, in user units.
- `print_every` (integer, optional, default: `0`): frequency (in steps) at which the main energy/mass/time output line is written to `energy.dat` and to stdout. When `0` no periodic energy output is produced.
- `output.print_pressure` (bool, optional, default: `false`): if `true`, the average pressure is appended to the energy output and pressure fields are written to trajectory output.
- `output.print_pressure_strategy` (string, optional, default: `"linear"`): controls pressure trajectory printing. Supported values:
  - `"linear"`: print pressure files every `output.print_pressure_every` steps.
  - `"log"`: print pressure files at times round(`pressure_log_n0 * pressure_log_fact^N`) where `N` is the number of pressure frames already printed.
- `output.print_pressure_every` (integer, required for linear pressure output): frequency (in steps) to compute and write the pressure.
- `output.print_chemical_potential` (bool, optional, default: `false`): if `true`, the average chemical potential is appended to the energy output and chemical-potential fields are written to trajectory output.
- `output.print_chemical_potential_strategy` (string, optional, default: `"linear"`): controls chemical potential trajectory printing. Supported values:
  - `"linear"`: print chemical-potential files every `output.print_chemical_potential_every` steps.
  - `"log"`: print chemical potential files at times round(`chemical_potential_log_n0 * chemical_potential_log_fact^N`) where `N` is the number of chemical-potential frames already printed.
- `output.print_chemical_potential_every` (integer, required for linear chemical-potential output): frequency (in steps) to compute and write the chemical potential.
- `print_trajectory_strategy` (string, optional, default: `"linear"`): controls trajectory printing. Supported values:
  - `"linear"`: print configurations at fixed intervals using `print_trajectory_every`.
  - `"log"`: print configurations at times round(`log_n0 * log_fact^N`) where `N` is the number of trajectory frames already printed.
- `print_trajectory_every` (integer, optional, default: `0`): when using the `linear` strategy, append configurations to the trajectory every this many steps. If `0` no trajectory is appended.
- `print_last_every` (integer, optional): frequency (in steps) to write the `last_*` snapshot files. Defaults to the value of `print_trajectory_every` for the `linear` strategy. When using the `log` strategy `print_last_every` is required and must be explicitly provided.
- `output.log_n0` (integer, required for logarithmic trajectory output): base step for the logarithmic spacing.
- `output.log_fact` (double, required for logarithmic trajectory output): multiplicative factor for the logarithmic spacing.
- `output.pressure_log_n0` (integer, required for logarithmic pressure output): base step for pressure output spacing.
- `output.pressure_log_fact` (double, required for logarithmic pressure output): multiplicative factor for pressure output spacing.
- `output.chemical_potential_log_n0` (integer, required for logarithmic chemical-potential output): base step for chemical-potential output spacing.
- `output.chemical_potential_log_fact` (double, required for logarithmic chemical-potential output): multiplicative factor for chemical-potential output spacing.
- `output_path` (string, optional, default: `.`): directory where `last_*`, `init_*`, `*_*.dat`, and `energy.dat` are written.
- `output.path` (string, optional, default: `.`): directory used by the `Printer` for snapshots and field output. In normal runs keep this equal to `output_path`.
- `output.print_vtk` (bool, optional, default: `false`): when `true` produce VTK files instead of the native text format for snapshots.
- `output.trajectory_path` (string, optional): directory where trajectory files are written. When `output.print_vtk = true` this key is mandatory; otherwise it defaults to `output.path`.
- `load_from` (string, optional): path to a plain-text file used to initialise the fields. If present the file is parsed and used as the starting configuration (see "Initial configuration" below). When restarting from a `load_from` file the program will append to existing outputs.
- `initial_density` (single value or array, optional if `load_from` is present): average density used to randomly generate the initial configuration when `load_from` is not given. Accepts a single numeric value (applied to all species) or an array with one value per species.
- `initial_A` (double, optional, default: `1e-2`): amplitude of an optional sinusoidal modulation applied to the initial condition.
- `initial_N_peaks` (integer, optional, default: `0`): number of peaks for the initial sinusoidal modulation. When `0` the initial condition is purely random (white-noise like) around `initial_density`.

Notes about numeric fields and arrays:
- Keys parsed as per-species arrays may be provided either as a single value or as an array. A single value is replicated to the number of species when needed.
- `k`, `initial_density`, `species_evolution`, and `species_AC_chemical_potential` therefore support either one value for all species or one value per species.


## Initial configuration

The program accepts an initial-configuration file in the native text format produced by the program itself (or a file using the same layout). Alternatively, when `load_from` is not present the initial configuration is generated randomly from the TOML options described below.

Native text format (accepted by `load_from`)
- The file is plain text and may start with a header line in the form printed by the program:

  ```
  # step = <step>, t = <time>, size = Nx[ xNy[ xNz]]
  ```

- After the header the field values follow as whitespace-separated numbers. The layout depends on dimensionality (`N`):
  - 1D: the file contains `N` non-comment lines for each species; each line is a single number (the density for that bin).
  - 2D: the file contains `N` non-comment lines for each species; each line contains `N` whitespace-separated numbers (rows of the 2D grid, left-to-right).
  - 3D: the file contains `N*N` non-comment lines for each species; each line contains `N` whitespace-separated numbers. The data are written in a flattened order so that each line holds `N` values and the set of `N*N` lines represents the full `N x N x N` grid.

- Lines beginning with `#` are treated as comments and ignored when the file is read back with `load_from`.

Notes about `load_from` parsing
- The program reads the file species-by-species: for each species it skips comment lines and reads the expected number of data lines (see dims above). The native output produced by a run of the program (the `last_*` or `traj_*.dat` native files) can be reused as a `load_from` file for a later run. For multi-species systems, an initial configuration can be created by concatenating one file for each species, *e.g.* `cat last_?.dat > initial.dat`.

Generating the initial configuration randomly from the TOML input
- If `load_from` is not given, the initial field is created using the following TOML options:
  - `initial_density`: a single numeric value (applied to all species) or an array with one value per species. The code uses `_config_array_values<double>` to read this key and will replicate a single value to all species if needed.
  - `initial_A` (double, default `1e-2`): amplitude of an optional sinusoidal modulation applied across bins.
  - `initial_N_peaks` (integer, default `0`): number of peaks of the sinusoidal modulation. When `0` the initialization is purely random (white-noise like) around `initial_density`.

- The initialization algorithm (as implemented in the code) computes a modulation wavevector

  initial_k = 2 * pi * initial_N_peaks / N

  then for each linear bin index `bin` (from 0 to `grid_size` - 1) it computes

  modulation = initial_A * cos(initial_k * bin)

  and a `random_factor`:
  - if `initial_N_peaks == 0`: `random_factor = drand48() - 0.5` (zero-mean white noise)
  - otherwise: `random_factor = 1.0 + 0.02 * (drand48() - 0.5)` (small random perturbation around 1)

  For each species `i` the initial value placed in the internal grid is

  - if `average_rho != 0`: rho = average_rho * (1.0 + 2.0 * modulation * random_factor)
  - else: rho = 2.0 * modulation * random_factor

- The values are generated in user units and are later rescaled internally according to `distance_scaling_factor` (see the `distance_scaling_factor` / `dx` discussion above). The RNG seed can be set via `seed` (defaults to `time(NULL)`).

Practical tips
- If you want to produce a reproducible starting file, set the `seed` option or run the program once to write a `last_*` snapshot (or `traj_*.dat`), then reuse the output as `load_from` for subsequent runs.
- Make sure the file you provide as `load_from` matches the dimensionality (`ch_1D` / `ch_2D` / `ch_3D`) and the declared `N` used in the TOML configuration.

## Integrators

The code implements several time integrators. Choose one with the `integrator` key. All schemes use periodic boundary conditions. The following table summarizes the current support:

| Integrator | Non-constant mobility | Allen-Cahn | CUDA |
| --- | --- | --- | --- |
| `euler` | no | yes | yes |
| `euler_mobility` | yes | no | yes |
| `pseudospectral` | no | yes | yes |
| `pseudospectral_mobility` | yes | no | yes (without GMRES) |
| `bailo` | no | no | no |

When `use_CUDA = true`, a CUDA implementation is selected where one exists. CUDA support must be enabled at build time.

- `euler` (default) — explicit finite-difference Euler stepping
  - Description: explicit finite-difference stepping. It supports both `CH` and `AC` species and computes local laplacians on the grid.
  - Use when: you want the simplest implementation or need Allen-Cahn dynamics. Explicit schemes require a sufficiently small `dt` for stability.

- `euler_mobility` — explicit Euler with variable mobility
  - Description: explicit finite-volume flux stepping with spatially varying mobility.
  - `mobility.with_noise` (bool, optional, default: `false`): add stochastic flux noise.
  - `mobility.noise_rescale_factor` (double, optional, default: `1.0`): multiply the noise amplitude by this factor.
  - Use when: mobility varies in space or stochastic fluxes are required. This integrator supports `CH` only.

- `pseudospectral` — semi-implicit pseudospectral (FFT) integrator with constant mobility
  - Description: FFT-based semi-implicit scheme. It supports both `CH` and `AC` species.
  - Use when: you need better stability or larger time steps and can use FFTW on CPU or cuFFT on CUDA.

- `pseudospectral_mobility` — pseudospectral scheme with explicit treatment of mobility corrections
  - Description: semi-implicit FFT scheme with variable mobility. The mobility remainder is treated explicitly; the optional GMRES path solves the fully implicit variable-mobility correction.
  - `pseudospectral.use_gmres` (bool, optional, default: `false`): use the fully implicit variable-mobility correction.
  - `pseudospectral.gmres_restart` (integer, optional, default: `30`): GMRES restart length.
  - `pseudospectral.gmres_max_iter` (integer, optional, default: `200`): maximum GMRES iterations.
  - `pseudospectral.gmres_tol` (double, optional, default: `1e-10`): GMRES convergence tolerance.
  - `pseudospectral.face_fluxes` (bool, optional, default: `false`): compute the fluxes on the faces of the cells, as in `euler_mobility`, also when `k` is constant (with a density-dependent `k` this is always done), and invert the stabilising operator of the [interfacial term](#interfacial-term) section, with $\max(k M) = k M_0$. With spectral fluxes and a mobility that vanishes with the density (e.g. `linear`), the ringing close to steep interfaces makes the density of the dilute phase negative, which limits `dt` to values even smaller than those of `euler_mobility`: for a phase-separated `simple_wertheim` system with `linear` mobility the largest stable `dt` is ~200 times larger with face fluxes, and ~5 times larger than with `euler_mobility`. It does not help with a constant mobility, whose `dt` is limited by the stiffness of the dilute phase. `pseudospectral.use_dealias` is ignored, and `pseudospectral.use_gmres` is not supported.
  - Use when: mobility varies and the stability benefits of a semi-implicit spectral solver are useful. This integrator supports `CH` only. The CUDA version does not support `pseudospectral.use_gmres` and ignores `pseudospectral.single_precision_inverse_fft`.

- `bailo` — implicit finite-volume integrator
  - Description: finite-volume scheme using expansive/contractive free-energy splitting and a nonlinear solve.
  - Use when: the selected free-energy model implements the required expansive and contractive derivatives. This integrator supports constant mobility, `CH` only, and 1D simulations only.

### Allen-Cahn integration

Set `species_evolution = "AC"` for a one-species model, or provide one value per species for mixtures. An `AC` species evolves according to

$$
\frac{\partial \rho}{\partial t} = -M\left(\mu - h\right),
$$

where `h` is the corresponding value in `species_AC_chemical_potential`, i.e. the (dimensionless) chemical potential imposed on that species. Other species can remain conserved in the same run by using, for example, `species_evolution = ["CH", "AC"]`. Allen-Cahn is available with the `euler` and `pseudospectral` integrators, on both CPU and CUDA.

The `pseudospectral` integrator treats an `AC` species with the same semi-implicit scheme used for `CH` species, with the factor $k^2$ that comes from the conserved dynamics replaced by $1$:

$$
\hat\rho^{n+1}(\mathbf{k}) = \frac{\hat\rho^n - \Delta t\, M \left(\widehat{f'}(\rho^n) - S \hat\rho^n - \hat h\right)}{1 + \Delta t\, M \left(S + 2 \kappa k^2\right)},
$$

where $\hat h$ is nonzero only for $\mathbf{k} = 0$. The interfacial term is integrated implicitly, so that the time step is not limited by it.

### S splitting parameter for pseudospectral integrators
- Key: `pseudospectral.S` (double, optional, default `0.0`)
- Key: `pseudospectral.use_dealias` (bool, optional, default `false`): apply the two-thirds spectral dealiasing filter.
- Key: `pseudospectral.single_precision_inverse_fft` (bool, optional, default `false`, CUDA only): compute the inverse transform that yields the real-space densities in single precision, while the Fourier-space densities, which carry the state of the simulation, stay in double precision. On consumer GPUs double-precision transforms are much slower, so this can almost halve the cost of a step. The round-off is relative to the largest densities, so in strongly phase-separated systems the relative accuracy of the low (gas-phase) densities degrades roughly as `1e-7` times the density contrast.
- Role: `S` is a linear splitting parameter used in the semi-implicit spectral update. The pseudospectral integrator advances the Fourier components using a denominator of the form

  denom = 1 + dt * M * (S * k^2 + 2 * k_laplacian * k^4)

  and subtracts an implicit linear contribution `S * rho_hat` from the explicit free-energy derivative term. In practice this moves a linearised part of the chemical-potential derivative into the implicit side, increasing numerical stability for stiff nonlinearities.

- Guidance:
  - Default `S = 0.0` leaves the method semi-implicit only for the highest-order ($k^4$) term. Increasing `S` increases implicit stabilization and typically allows larger `dt` at similar stability.
  - Choose `S` based on the scale of the (local) derivative of the free-energy: a reasonable heuristic is to set `S` approximately equal to the largest expected value of $f''(\rho)$ (the derivative of $f$ with respect to density) in user units. For example, for a Landau model with $f' = -\epsilon * \psi + \psi^3$, $f'' = -\epsilon + 3 \psi^2$, since $|\psi| \approx 1$, for small values of $\epsilon$, $S \simeq 3$ is a sensible starting point.
  - Larger `S` stabilises the scheme but may overdamp fast modes and reduce accuracy; tune `S` and `dt` together.

Example (TOML):

```
[pseudospectral]
S = 2.0
use_dealias = true
```

## Mobility

Mobility is selected with `mobility.type` and is used by the integrator to construct the mobility field.

- `constant`: spatially uniform mobility `M`, supported by every integrator.
- `free_energy`: obtains mobility from the free-energy model's mobility implementation, with `M` as the model scale: $M \rho \prod_a X_a$, where the product runs over the patches of a particle, so that `M` is a diffusion coefficient in user units. Use a model that implements mobility coupling.
- `linear`: $M = D \rho$, with the same `mobility.D` for every species. In the dilute limit it yields simple diffusion with coefficient $D$, and since $M$ cancels the $1 / \rho$ divergence of the ideal-gas term, the largest stable `dt` does not depend on how dilute the gas phase is. Not available for `landau`.
- `regularised`: regularises the mobility near zero density, $M \rho / (\rho + \rho_{\rm min})$. Requires `mobility.rho_min` (a density, in user units).
- `gel`: Landau gel mobility. Requires `mobility.phi_critical`, `mobility.c_0`, `mobility.M_c`, and `landau.epsilon`.

Non-constant mobility requires `euler_mobility` or `pseudospectral_mobility`. In CUDA simulations all mobilities but `gel` are supported (and `free_energy` only for models that implement it on the GPU, currently `simple_wertheim`).

## Interfacial term

The interfacial free energy density is $\beta f_{\rm int} = k |\nabla \rho|^2$. By default `k` is a constant. With

```
[interfacial]
type = "wertheim"
bond_length = 15.0
```

it depends on the density through the bonding equilibrium of the `simple_wertheim` model:

$$
k(\rho) = \frac{b^2 M^2 \Delta}{12} \left(\frac{X}{2 - X}\right)^2 = \frac{b^2 M^2 \Delta}{12 \left(1 + 4 M \Delta \rho\right)},
$$

where $b$ is `interfacial.bond_length` and $M$ is the valence. It is the $q^2$ coefficient of the inverse structure factor of a loop-free network of bonded particles with uncorrelated bond directions. It tends to $b^2 M / 48 \rho$ when almost all bonds are formed, and to a constant when almost none are. The excluded-volume contribution is neglected. See [this note](docs/density_dependent_k.md) for the derivation and its limitations. The chemical potential becomes

$$
\mu = f_{\rm bulk}'(\rho) - 2 \nabla \cdot \left(k \nabla \rho\right) + k'(\rho) |\nabla \rho|^2,
$$

discretised as the exact derivative of the discrete free energy. This option requires `free_energy = "simple_wertheim"` or `generic_wertheim` (see [below](#mixtures)) and the `euler_mobility` or `pseudospectral_mobility` integrators, on either CPU or CUDA. Since `k` is large in the dilute phase, the largest stable `dt` can be much smaller than with a constant `k` if the mobility does not vanish with the density: use it with the `linear` mobility.

With this option `pseudospectral_mobility` computes the fluxes with the same finite differences of `euler_mobility` (spectral derivatives would make the density of the dilute phase negative close to steep interfaces), and uses Fourier transforms only to invert the stabilising operator:

$$
\left(1 + \Delta t \left[M_0 S q^2 + 2 \max(k M) q^4\right]\right) (\hat\rho^{n+1} - \hat\rho^n) = \Delta t\, \widehat{\nabla \cdot (M \nabla \mu)},
$$

where $M_0$ is the largest mobility and $q^2$ are the eigenvalues of the finite-difference laplacian. The two integrators thus converge to the same solution as `dt` decreases, but `pseudospectral_mobility` is stable with a much larger `dt`. `pseudospectral.use_gmres` is not supported, and `pseudospectral.use_dealias` is ignored.

### Mixtures

With `generic_wertheim` the interfacial coefficient is a symmetric matrix, and the free energy density contains cross-gradient terms:

$$
\beta f_{\rm int} = \sum_{st} k_{st}(\{\rho\}) \nabla \rho_s \cdot \nabla \rho_t, \qquad k = \frac{1}{12}\, U (D \circ b^2) U^T, \qquad U = n \left(1 + D\, {\rm diag}(c)\right)^{-1},
$$

where $n_{sa}$ is the number of patches of type $a$ carried by species $s$, $c_a = \sum_s n_{sa} \rho_s$ is the density of patches of type $a$, $D_{ab} = X_a \Delta_{ab} X_b$, $b_{ab}$ is the length of an $a$-$b$ bond (`interfacial.bond_length`, or the matching entry of `interfacial.bond_lengths`) and $\circ$ is the element-wise product. With a single species this is the expression above. The chemical potential of species $u$ is

$$
\mu_u = f'_{{\rm bulk}, u} - 2 \sum_t \nabla \cdot \left(k_{ut} \nabla \rho_t\right) + \sum_{st} \frac{\partial k_{st}}{\partial \rho_u} \nabla \rho_s \cdot \nabla \rho_t,
$$

and `pseudospectral_mobility` replaces $\max(k M)$ of species $s$ by $\max \sum_t |k_{st}| \sqrt{M_s M_t}$, a bound of the largest eigenvalue of $M^{1/2} k M^{1/2}$.

$k$ is positive semi-definite if all bonds join patches of the same type, but not in general: if patches bond only to patches of another type (e.g. A-B networks), bonded neighbours have different compositions, the expansion favours composition modulations on the scale of a bond and $k$ has a negative eigenvalue. Since the dynamics would then be ill-posed, the simulation stops as soon as $k$ is not positive semi-definite in some cell. This is checked on the CPU at every step, and in CUDA runs for the initial configuration and every time the energy is printed. If there are more species than patch types, $k$ has null directions: combinations of the densities that do not change the density of any patch type cost no gradient energy. See [the note](docs/density_dependent_k.md#6-mixtures) for the derivation.

Since $k$ and its derivatives require a few small linear solves per cell, for the three-species model of the tests this option makes a time step 2 (`pseudospectral_mobility`) to 5 (`euler_mobility`) times slower than with a constant `k` on the CPU, and 1.5 to 2 times slower on the GPU.

## Free energy models

The code supports five free-energy models. Select one with the `free_energy` key: `landau`, `simple_wertheim`, `saleh`, `generic_wertheim`, or `ricci`.

### Landau free energy

Set `[landau].epsilon` or `[landau].T`; the model computes `epsilon = 1 - T` when `T` is supplied. `distance_scaling_factor` must remain `1.0` for this model.

This is the classic Ginzburg–Landau mean-field expression for the bulk free energy density:

$$
f_{\rm bulk}(\psi) = -\frac{1}{2}\epsilon \psi^2 + \frac{1}{4} \psi^4
$$

where $\epsilon = (T_c - T) / T_c$ and $\psi$ is the order parameter of the phase transition. The total free-energy density used in the code is

$$
f(\psi) = -\frac{1}{2}\epsilon \psi^2 + \frac{1}{4} \psi^4 + \kappa |\nabla \psi|^2
$$

where $\kappa$ defaults to one.

### Wertheim free energy

The model selected by `free_energy = "simple_wertheim"` requires `[wertheim].valence`, `[wertheim].B2`, and `[wertheim].delta`. `[wertheim].regularisation_delta` is optional and defaults to `0.0`.

This is the expression derived by Wertheim through his Thermodynamic Perturbation Theory to describe the thermodynamics of valence-limited fluids. The free energy density that is implemented in this code reads:

$$
\beta f_{\rm bulk} = \beta f_{\rm ref} + \beta f_{\rm bond}
$$

where $\beta f_{\rm ref} = \rho \ln(\rho) - \rho + B_2 \rho^2$, with $B_2$ second virial coefficient, is the free energy of the reference system (*i.e.* the system where no bonding is possible) and 

$$
\beta f_{\rm bond} = M \rho \left(\ln(X) + \frac{1}{2} (1 - X) \right)
$$

is the free energy that takes into account bonding. Here $M$ is the valence of each particle and $X$ is the probability that a patch is unbound. The latter can be estimated through a law of mass-action and is equal to

$$
X(\rho) = \frac{-1 + \sqrt{1 + 4 M \Delta \rho}}{2 M \Delta \rho}
$$

where $\Delta = v_b e^{-\Delta G / R T}$, $v_b = 1.6606$ nm $^3$ and $\Delta G$ is the DNA hybridisation free energy.

### Saleh free energy

Select this model with `free_energy = "saleh"`. It requires `[saleh].B2`, `[saleh].delta_AA`, and `[saleh].delta_BB`. `[saleh].B3` defaults to `0.0`; the excess (non-bonding) part of the reference free energy is the third-order virial expansion $\beta f_{\rm ex} = B_2 \rho^2 + \frac{1}{2} B_3 \rho^3$, where $\rho$ is the total density. `[saleh].valence` is a scalar or three-element array defaulting to `3`.

This is the Wertheim free energy for a ternary mixture of valence-limited particles. The three species $A$, $B$ and $C$ have the same intra- and inter-species repulsion (provided by a second virial coefficient that takes the same value for every interaction). However, $A$ can bind only to $A$ or to half of the sites on $C$, $B$ only to $B$ or to half of the sites of $C$, so that the $C$ species acts as a linker.

### Ricci Wertheim free energy

Select this model with `free_energy = "ricci"`. It requires `[ricci].B2`, `[ricci].delta_00`, and `[ricci].delta_12`.

### Generic Wertheim free energy

Select this model with `free_energy = "generic_wertheim"`. It requires:

- one `[[generic_wertheim.species]]` table per species, each with a `patches` integer array;
- `[[generic_wertheim.deltas]]` tables with an `interaction` such as `"0-1"` and parameters accepted by the `Delta` parser (`T`, `deltaH`, `deltaS`, `salt`, `sticky_size`, or a direct `value`);
- `[[generic_wertheim.B2s]]` tables with an `interaction` and numeric `value`.

The number of `B2s` entries is normally $N(N+1)/2$. Set `generic_wertheim.allow_unspecified_B2s = true` to run with an incomplete set; unspecified coefficients remain zero.
