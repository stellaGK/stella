# stella

[![Check stella](https://github.com/stellaGK/stella/actions/workflows/check_stella.yml/badge.svg)](https://github.com/stellaGK/stella/actions/workflows/check_stella.yml)

$\texttt{stella}$ solves the gyrokinetic-Poisson system of equations in the local limit using an operator-split, implicit-explicit numerical scheme. It is capable of evolving electrostatic and electromagnetic fluctuations with fully kinetic electrons and an arbitrary number of ion species in general magnetic geometry, including stellarators.

A detailed $\texttt{stella}$ manual will be released in the coming months, which will be available on the GitHub repository, as well as on arXiv.

<br><br>

## Table of contents
- [Quick start](#quick-start)
- [Dependencies](#dependencies)
- [Installation and Compilation](#installation-and-compilation)
   * [Make](#make)
   * [CMake](#cmake)
- [Running stella](#running-stella)
   * [MPI processes and OpenMP threads](#mpi-processes-and-openmp-threads)
- [Input files](#input-files)
- [Verification of stella output](#verification-of-stella-output)
   * [Set-up the automatic tests](#set-up-the-automatic-tests)
   * [Run numerical tests](#run-numerical-tests)
- [Acknowledgements](#acknowledgements)
   * [Gyrokinetic model & physics extensions](#gyrokinetic-model-and-physics-extensions)
   * [Magnetic geometries](#magnetic-geometries)
   * [Code infrastructure](#code-infrastructure)
   * [Diagnostics](#diagnostics)
   * [Small features](#small-features)
   * [Bug fixes](#bug-fixes)


<br><br>

## Quick start

On Ubuntu, the following commands download, compile and run $\texttt{stella}$:

```bash
git clone https://github.com/stellaGK/stella.git
cd stella
sudo apt install gfortran make libfftw3-dev libnetcdf-dev libnetcdff-dev netcdf-bin openmpi-bin libopenmpi-dev libblas-dev liblapack-dev liblapacke-dev cmake
export STELLA_SYSTEM=gnu_ubuntu
make -j 4
mkdir -p ../stella_runs/first_run
cp DOCUMENTATION/example_input_files/miller_linear_CBC.in ../stella_runs/first_run/
cd ../stella_runs/first_run
export OMP_NUM_THREADS=1
mpirun -n 4 ../../stella/stella miller_linear_CBC.in
```

This runs a linear simulation of the Cyclone Base Case ITG mode (Miller geometry, adiabatic electrons) at four values of $k_y$, which takes about a minute on 4 cores. The growth rates and frequencies are written to `miller_linear_CBC.omega`, and the expected values, which agree with GENE, GS2, GX and CGYRO, are listed at the top of the input file; see [Running stella](#running-stella) for the other output files. On macOS, see [Make](#make) for the Homebrew packages and paths.


<br><br>

## Dependencies

In order to compile and run $\texttt{stella}$, install the following:
- A Fortran compiler, typically $\texttt{gfortran}$ (on macOS it comes with the $\texttt{gcc}$ package of Homebrew).
- An implementation of $\texttt{MPI}$, such as OpenMPI.
- The NetCDF Fortran library, to write the diagnostics.
- FFTW3, to compute the discrete Fourier transforms.
- BLAS and LAPACK, for the linear algebra routines.
- CBLAS, LAPACKE and $\texttt{cmake}$, to compile the PLASMA library (in `EXTERNALS/plasma`), which $\texttt{stella}$ uses by default for the LU decompositions (see [Make](#make) to compile without it).
- $\texttt{make}$ or $\texttt{cmake}$, to build the code.
- Python 3, for the automatic tests and the post-processing.

LAPACK is required. NetCDF and FFTW3 can be switched off at compile time (see [CMake](#cmake)), but nonlinear simulations need FFTW3 and the diagnostics need NetCDF, so in practice both are required.

On Ubuntu:

```bash
sudo apt install gfortran make libfftw3-dev libnetcdf-dev libnetcdff-dev netcdf-bin openmpi-bin libopenmpi-dev libblas-dev liblapack-dev liblapacke-dev cmake
```

On macOS (with [Homebrew](https://brew.sh)):

```bash
brew install gcc make openmpi fftw netcdf-fortran
```

The submodules of $\texttt{stella}$ (in `EXTERNALS/`) are downloaded automatically during the first build. They can also be downloaded by hand with `git submodule update --init --recursive`.


<br><br>

## Installation and Compilation

There are two ways to build $\texttt{stella}$: using plain $\texttt{make}$ or $\texttt{CMake}$. Both create the executable `stella` in the main folder of the repository.


<br>

### Make

1. Set `STELLA_SYSTEM` to the system on which you are compiling, e.g. `gnu_ubuntu` or `macos`, which are tested automatically on GitHub. The supported systems are the files `COMPILATION/Makefiles/Makefile.<system>`.
2. Optionally, set the following environment variables to override the locations of the libraries in the `Makefile.<system>` file:
   - `FFTW_LIB_DIR`: directory containing libfftw3
   - `FFTW_INC_DIR`: directory containing fftw3.f
   - `NETCDF_LIB_DIR`: directory containing libnetcdff
   - `NETCDF_INC_DIR`: directory containing netcdf.inc
3. Run `make`, or `make -j 4` to compile on 4 cores.

By default $\texttt{stella}$ is compiled with OpenMP (`USE_OPENMP = on`) and with the PLASMA library (`USE_PLASMA = on`), which is compiled from the `EXTERNALS/plasma` submodule during the first build. Use `make USE_PLASMA=` (or `export USE_PLASMA=`) to compile without PLASMA, in which case LAPACK is used, and `make USE_OPENMP=` to compile without OpenMP.

PLASMA does its own threading: it splits a matrix into tiles and runs the tiles as OpenMP tasks, each of which calls a single-threaded BLAS or LAPACK kernel. Link $\texttt{stella}$ and PLASMA against a sequential BLAS (e.g. the reference BLAS, a sequential OpenBLAS, or the sequential layer of MKL, `-lmkl_sequential`). A multithreaded BLAS would start threads of its own inside every PLASMA task, so that the cores are oversubscribed and the LU decompositions become much slower.

On Ubuntu:

```bash
export STELLA_SYSTEM=gnu_ubuntu
make -j 4
```

On macOS with Homebrew:

```bash
export STELLA_SYSTEM=macos
export FFTW_LIB_DIR=$(brew --prefix fftw)/lib/
export FFTW_INC_DIR=$(brew --prefix)/include/
export NETCDF_LIB_DIR="$(brew --prefix)/lib -L$(brew --prefix netcdf-fortran)/lib/"
export NETCDF_INC_DIR=$(brew --prefix netcdf-fortran)/include/
export USE_PLASMA=
make -j 4
```

On macOS $\texttt{stella}$ is compiled without PLASMA, as in the automatic tests on GitHub.

Add the `export` lines to your `~/.bashrc` (or `~/.zshrc`) so that they are set in every new terminal. After changing the source code, `make` recompiles only what is needed; run `make depend` first when you add a new Fortran file or `use` statement. To clean the directory, the following commands exist:

```
make clean              # Removes compiled stella files, utils files and mini_libstell files
make clean-quick        # Only removes the compiled stella files, not the utils and mini_libstell files
make clean-submodules   # Clean + Remove git_version, neasyf and pFUnit folders
make distclean          # Clean + Remove stella executable + Invoke clean on pFUnit
```


<br>

### CMake

**Note**: If you have previously built $\texttt{stella}$ with plain `make` you _must_ run `make clean` before attempting to build with CMake, or the existing built objects will interfere with the CMake build.

Building $\texttt{stella}$ with CMake requires CMake >= 3.16. You can download the latest version from the [CMake website](https://cmake.org/download/), but it is often easier to install with `pip`:

```
pip install cmake
```

Building $\texttt{stella}$ is then a matter of first configuring the build:

```
cmake . -B COMPILATION/build_cmake
```

and then building proper:

```
cmake --build COMPILATION/build_cmake -j 4
```

The executable is written to `COMPILATION/build_cmake/stella`, with a symbolic link `stella` in the main folder. You may need to pass a few flags to the first `cmake` command to tell it where to find some dependencies:

```
cmake . -B COMPILATION/build_cmake \
  -DnetCDFFortran_ROOT=/path/to/netcdf/fortran \
  -DFFTW_ROOT=/path/to/fftw
```

There are a few build options:

- `STELLA_ENABLE_FFT`: Enable FFTs (default: on)
- `STELLA_ENABLE_NETCDF`: Enable NetCDF (default: on)
- `STELLA_ENABLE_DOUBLE`: Promotes the precision of reals and complex numbers to double (default: on)
- `STELLA_ENABLE_LOCAL_SPFUNC`: Enable local special functions (default: off)
- `STELLA_ENABLE_NAGLIB`: Use the NAG library (default: off)
- `STELLA_ENABLE_POSIX`: Enable POSIX functions for command line functionality (default: off)
- `STELLA_ENABLE_F200X`: Enable use of F2003/F2008 functionality (default: on)
- `STELLA_ENABLE_PLASMA`: Use the [PLASMA](https://github.com/icl-utk-edu/plasma) linear algebra library for the dense and band LU routines (default: on). An installed PLASMA is used if CMake finds one (through `PLASMA_DIR`, `plasma_ROOT`, `CMAKE_PREFIX_PATH` or pkg-config), otherwise it is compiled from the `EXTERNALS/plasma` submodule, which needs the CBLAS and LAPACKE libraries. With Make, use `USE_PLASMA=` to build without PLASMA (and optionally `PLASMA_DIR`). When compiled in, PLASMA is always used, except inside OpenMP parallel regions, where LAPACK is called instead.

You can turn these on or off with `-D<option name>=ON/OFF`. You can get a complete list of options by running the following in a build directory:

```
cmake -LH
```


<br><br>

## Running stella

$\texttt{stella}$ reads one input file, and is run with MPI from the folder that contains it:

```bash
export OMP_NUM_THREADS=1
mpirun -n 4 /path/to/stella/stella input.in
```

$\texttt{stella}$ is parallelised with MPI and, on top of that, with OpenMP threads. Always set `OMP_NUM_THREADS`, the number of threads of every MPI process: if it is not set, every MPI process may start one thread per core, which slows the simulation down enormously. With `OMP_NUM_THREADS=1`, $\texttt{stella}$ runs as a pure MPI code, with one MPI process per core. See [MPI processes and OpenMP threads](#mpi-processes-and-openmp-threads) for when threads help and how to start them.

If the BLAS library that $\texttt{stella}$ is linked against is multithreaded, also set `OPENBLAS_NUM_THREADS=1` (OpenBLAS) or `MKL_NUM_THREADS=1` (MKL), so that it does not start threads inside the OpenMP threads of $\texttt{stella}$ and PLASMA.

All output files start with the name of the input file:
- `input.out.nc`: all diagnostics (fields, fluxes, moments, geometry, grids) in NetCDF format.
- `input.out`: the time traces of $|\phi|^2$, $|A_\parallel|^2$ and $|B_\parallel|^2$ that are also written to the screen.
- `input.fluxes`: the particle, momentum and heat fluxes of each species versus time.
- `input.omega`: the frequency $\omega$ and growth rate $\gamma$ of every $(k_x, k_y)$ mode versus time (linear simulations).
- `input.geometry`: the geometric coefficients along the field line.
- `input.final_fields`: the electrostatic potential at the end of the simulation.
- `input.error`: warnings and errors; check this file when a simulation stops early.
- `input.input`: the input file with all variables, including the default values that were not set.

Good starting points for new simulations are the linear Cyclone Base Case example `DOCUMENTATION/example_input_files/miller_linear_CBC.in` and the default input file, which lists every input variable (see [Input files](#input-files)). The input files of the automatic tests in `AUTOMATIC_TESTS/numerical_tests/` show how to switch on other options, but they use very coarse grids and only a few time steps. Stellarator simulations need a $\texttt{VMEC}$ equilibrium (`vmec_filename`); the W7-X standard configuration and the NCSX equilibrium `wout_161s1.nc` are included in `DOCUMENTATION/VMEC_equilibria/`. The output can be plotted with the python package in `POST_PROCESSING/stellapy` (see its `README`) or read directly with `netCDF4` or `xarray` in python.


### MPI processes and OpenMP threads

$\texttt{stella}$ splits the points of the distribution function over the MPI processes: the velocity points $(v_\parallel, \mu, s)$ in some parts of a time step and the $(k_x, k_y, z)$ points in others. Every MPI process can in turn start OpenMP threads, which share the work of the loops over its own points (the streaming, mirror and drift terms, the velocity integrals of the field equations, the $E\times B$ nonlinearity and the collisions) and of the LU decomposition of the response matrix with PLASMA. The number of cores that a simulation uses is the number of MPI processes times the number of threads per process, so that, for example, the 128 cores of one socket can run $128\times1$, $64\times2$, $32\times4$ or $16\times8$ (processes $\times$ threads). The results are the same for any number of threads, to round-off.

**Why use threads.** At the same number of cores, threads mainly save memory and start-up time:
- Memory. Every MPI process keeps its own copy of the arrays that are not split over the processes, such as the fields, the geometry, the Bessel functions, the buffers of the Fourier transforms and the redistribution maps. Halving the number of processes halves the number of copies: on one socket of Pitagora the summed memory of $32\times4$ is about 5 times smaller than that of $128\times1$ for the linear runs, and 2 times smaller for the nonlinear ones. Simulations that run out of memory with one process per core, for example with the Landau (Fokker–Planck) collision operator or with a large response matrix, often fit with 4 or 8 threads per process.
- Start-up. The response matrix is LU decomposed by PLASMA with the threads of the process that builds it, so the start-up of simulations with a large response matrix, such as electromagnetic stellarator simulations, is shorter with more threads.
- Speed. With 2 to 4 threads per process a time step is usually as fast as with one process per core, or a few percent faster, since fewer processes need less communication; with the Landau collision operator it can be 30% faster. Threads also let a simulation use more cores than it has points to split over the processes.

**When to use them.** These are starting points measured on Pitagora (AMD EPYC, 128 cores per socket); time a few steps of your own simulation with two or three layouts before a long run:
- Linear simulations: 2 to 4 threads per process.
- Nonlinear simulations: 1 or 2 threads per process for the fastest time step, or 4 when memory is short. With 8 threads per process the time step is usually slower.
- Collisions with the Landau (Fokker–Planck) operator, and simulations with a large response matrix: 4 to 8 threads per process, which need much less memory and start faster.
- Small simulations on a laptop, and the automatic tests: one thread (`OMP_NUM_THREADS=1`).

**How to start them.** Give every process as many cores as it has threads, keep the threads of a process on neighbouring cores of one socket (NUMA domain), and keep the threaded linear algebra library from starting threads of its own:

```bash
export OMP_NUM_THREADS=4         # threads per MPI process
export OMP_PLACES=cores          # one thread per core
export OMP_PROC_BIND=close       # the threads of a process on neighbouring cores
export OPENBLAS_NUM_THREADS=1    # no extra threads inside OpenBLAS (also MKL_NUM_THREADS=1 with MKL)
mpirun -np 32 --map-by ppr:32:socket:PE=4 --bind-to core -x OMP_NUM_THREADS -x OMP_PLACES -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS /path/to/stella/stella input.in
```

With slurm, ask for the threads as cores per task and let `srun` bind them:

```bash
#SBATCH --ntasks-per-node=64     # MPI processes per node (two sockets of 128 cores)
#SBATCH --cpus-per-task=4        # threads per MPI process
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1
srun --cpu-bind=cores /path/to/stella/stella input.in
```

Use the same number of processes on every socket, and choose a number of threads that divides the number of cores of a socket, so that no process has threads on two sockets. The processes of every NUMA domain share one copy of the LU factors of the response matrix (see `response_matrix_sharing` in the namelist `&parallelisation`); a process whose cores lie on two sockets keeps a copy of its own. $\texttt{stella}$ prints the number of MPI processes and threads per process to the screen at the start, and the timers that it prints at the end show which parts of the simulation take longest. $\texttt{stella}$ can be compiled without OpenMP with `make USE_OPENMP=` (see [Make](#make)).


<br><br>

## Input files

Many of the namelists and variable names have been changed throughout the years to make them more intuitive. An up-to-date default $\texttt{stella}$ input file, which lists every input variable with its default value, can be found at:

```
STELLA_CODE/read_namelists_from_input_file/default_input_file.in
```

To convert input files of older $\texttt{stella}$ versions (v0.5 to v0.8) to the new format, run the following command in the folder containing the input files, where `/path/to/stella` is the folder of this repository:

```
python3 /path/to/stella/AUTOMATIC_TESTS/convert_input_files/convert_input_file.py
```

Changes to the input variables:
- `boundary_option = 'non-twisting'` (namelist `z_boundary_condition`) selects the non-twisting flux tube of Ball and Brunner (2021).
- The options of the Fokker–Planck operator, now called the Landau operator (see the next item), have been renamed (November 2026). `&collisions_landau` (`&collisions_fokker_planck` before) holds the choices a user makes: `field_part_model` (was `fieldpart`; now `'hirshman-sigmar'` by default with implicit collisions, since without the field-particle part the collisions conserve neither momentum nor energy and zonal flows decay too fast) and `include_flr_terms` (was `cfac`), and the knobs that isolate the effect of a collision channel: `include_like_species_collisions`/`include_unlike_species_collisions` (were `intraspec`/`interspec`), `scale_nu_ii`, `scale_nu_ie`, `scale_nu_ee`, `scale_nu_ei` (were `iiknob`, `ieknob`, `eeknob`, `eiknob`) and `scale_flr_terms` (was `cfac` other than 0 or 1). The options that change the operator for tests of the operator itself moved to the new namelist `&collisions_landau_developers`, under clearer names: `include_mixed_derivative_terms` (was `nuxfac`), `exact_conservation`, the single switch to conserve momentum and energy to machine precision (it replaces `exact_conservation_tp`: stella chooses the algorithm from the $\mu$ grid; it needs `include_mixed_derivative_terms = .false.` and `conservative_wgts_vpa = .true.`), `testpart` → `include_test_particle_part`, `lmax`/`jmax` → `field_particle_lmax`/`field_particle_jmax`, `deflknob` → `include_pitch_angle_scattering`, `eideflknob`/`eiediffknob` → `spitzer_scale_pitch_angle_scattering_ei`/`spitzer_scale_energy_diffusion_ei`, `vpa_operator`/`mu_operator` → `include_vpa_derivatives`/`include_mu_derivatives`, `no_j1l1`, `no_j1l2`, `no_j0l2` → `include_j1_l1_term`, `include_j1_l2_term`, `include_j0_l2_term`, `eimassr_approx` → `mass_ratio_approximation_ei`, `density_conservation` → `conservative_test_particle_density`, `density_conservation_tp` → `field_particle_density_from_test_particle`, `i1fac`/`i2fac` → `spitzer_scale_epar`/`spitzer_scale_grad_t`, and `spitzer_problem`); stella prints a warning whenever one of them is changed. The old names, and `exact_conservation`, are still read from the old namelist `&collisions_fokker_planck` (not from `&collisions_landau`), with a note naming the new option; setting both the old and the new name stops stella. The explicit Fokker–Planck algorithm, which has only the test-particle part and only like-species collisions, is now a developer option (`use_explicit_algorithm = .true.`, since December 2026 `collisions_implicit = .false.` in `&collisions_landau_developers`, see below). `nvel_local` is ignored (it set up a grid that was never used), and `advfield_coll = .false.` has been removed. The input converter writes the new names.
- The options of the hyper-dissipation (namelist `hyper_dissipation`) and of the Dougherty operator (namelist `collisions_dougherty`) have been renamed (November 2026): `d_hyper` → `d_perp`, `hyp_zed` → `include_zed_hyper_dissipation`, `hyp_vpa` → `include_vpa_hyper_dissipation`, `vpa_operator` → `include_vpa_operator` and `mu_operator` → `include_mu_operator`. The new option `include_perpendicular_hyper_dissipation = .false.` switches off the perpendicular hyper-dissipation, to use only the hyper-dissipation in $z$ or $v_\parallel$ (before, this needed `d_hyper = 0`). The old names are still read, with a note naming the new option; setting both the old and the new name stops stella. The input converter writes the new names.
- The Fokker–Planck operator is now called the Landau operator (November 2026), since the Dougherty, Lorentz and Sugama operators are Fokker–Planck operators too: it is the linearised Landau operator of [von Boetticher et al. 2024](https://doi.org/10.1088/1361-6587/ad6c7c), with an exact test-particle part and a field-particle part from the expansion of Hirshman and Sigmar, truncated at `field_particle_lmax` and `field_particle_jmax`. `collision_model = 'fokker-planck'` → `'landau'`, `&collisions_fokker_planck` → `&collisions_landau` and `&collisions_fokker_planck_developers` → `&collisions_landau_developers`, and the switch of the field-particle part is now `field_part_model = 'hirshman-sigmar'` (the default with implicit collisions) or `'none'` (the test-particle operator alone), instead of `include_field_particle_part` (`fieldpart` before). The old names are still read, with a note, and setting both the old and the new namelist or option stops stella; the input converter writes the new names. The conservation options of `&collisions_landau_developers` implement these equations of the paper: `conservative_test_particle_density` the conservative discretisation of the test-particle part on the equally spaced grids (eqs. 55–56 and 60), `field_particle_density_from_test_particle` the density-restoring term $F^*_0\psi$ on the Gauss–Laguerre $\mu$ grid (eqs. 83–84), stella always removes the density moment of the energy-exchange ($l = 0$) terms with $F^*_0$ of eq. 84 (eq. 85; `exact_field_particle_density` (`density_conservation_field` before), which removed it again with $F_0$, only changed the results by round-off and is no longer used: it is ignored with a note), and `exact_conservation` the momentum- and energy-restoring terms computed from the test-particle operator (eqs. 89 and 93 on the equally spaced $\mu$ grid, eqs. 86 and 90 on the Gauss–Laguerre grid). The paper defines conservation at $k_\perp = 0$ (eq. 94): the finite-Larmor-radius terms (the classical diffusion and the Bessel functions) change the gyrocentre density, momentum and energy physically.
- The magnetic drifts and the drive are now advanced implicitly by default in flux tubes (`drifts_implicit = .true.`, namelist `numerical_algorithms`), now that the phase-factor and centring bugs of the implicit drifts are fixed (December 2026). This removes their CFL limit, which makes linear simulations with kinetic electrons 4–7 times faster. In long runs of the benchmark cases, the implicit drifts give the same converged growth rates as the explicit drifts within 0.5% (linear CBC with adiabatic electrons, a KBM with $A_\parallel$, and the CBC with Landau collisions), and the same saturated ion heat flux within the burst-to-burst scatter (nonlinear CBC with adiabatic electrons: 2.13 ± 0.08 against 2.15 ± 0.10; with kinetic electrons: 11.3 ± 0.3 against 10.7 ± 0.4, averaged over the second half of runs to t = 1500 and 600). In full-flux-surface simulations the implicit drifts only use the first field line, so there the drifts stay explicit by default, and `drifts_implicit = .true.` is switched off with a warning. Set `drifts_implicit = .false.` to reproduce the results of earlier versions.
- `flip_flop` (namelist `numerical_algorithms`) is now `.true.` by default with adiabatic electrons and `.false.` with kinetic electrons and in full-flux-surface simulations (December 2026). It was `.false.` for both, so simulations with adiabatic electrons that do not set it change; set `flip_flop = .false.` to reproduce older results. With kinetic electrons `flip_flop = .true.` can be unstable (see the bug fixes below) and gives a warning.
- The length of a VMEC flux tube (namelist `geometry_vmec`) can now also be given as `npoloidal_turns`, the number of poloidal turns along the field line (one turn is $|q|$ toroidal turns), or `ntoroidal_turns`, the number of toroidal turns (one turn is `nfp` field periods), instead of `nfield_periods` (December 2026). All three are -1 by default, and stella stops unless exactly one of them is positive.
- `zed_equal_arc` (namelist `z_grid`) is now `.true.` by default for the VMEC and GVEC geometries, so that the parallel coordinate $z$ is the normalised arc length and $\hat{b}\cdot\nabla z$ is constant along the field line, and stays `.false.` for the other geometries, where $z = \theta$ (December 2026). VMEC and GVEC simulations that do not set it change; set `zed_equal_arc = .false.` to reproduce older results, and to restart simulations of older versions (stella stops when a restarted simulation has another geometry than the simulation it continues).
- The Landau operator is the default collision model since December 2026 (`collision_model = 'landau'`, before `'dougherty'`); an input file with collisions that did not set `collision_model` used the Dougherty operator, and the input converter adds `collision_model = 'dougherty'` to keep it.
- The collision frequency is set with one of `nu_ref`, `nu_ii` or `nu_ee` in `&dissipation_and_collisions_options` (December 2026), in units of $v_{\mathrm{th,ref}}/a$: `nu_ref` (called `vnew_ref` before, still read with a note) is the collision frequency of the reference species (`dens = temp = mass = 1`, $|z| = 1$) with itself, `nu_ii` that of the first ion species and `nu_ee` that of the electrons, and stella computes every collision frequency from it, $\nu_{ab} = \nu_\mathrm{ref}\, n_b Z_a^2 Z_b^2 / (\sqrt{m_a}\, T_a^{3/2})$. In these units $\nu_\mathrm{ref} \propto n_\mathrm{ref} \ln\Lambda\, a / T_\mathrm{ref}^2$ does not depend on the mass, so it is the same number whichever species is the reference species; with the ions as the reference species $\nu_{ii} = \nu_\mathrm{ref}$ and $\nu_{ee} = \sqrt{m_i/m_e}\, \nu_{ii}$ (about $43\,\nu_{ii}$ for hydrogen and $61\,\nu_{ii}$ for deuterium, with $n_e = n_i$, $T_e = T_i$, $Z_i = 1$). There is no default collision frequency, since even weak collisions change the results: with `include_collisions = .true.`, stella stops unless exactly one of the three is set, or none when the species are read from profiles (`species_option = 'input.profiles'` or `'euterpe'`), which give `nu_ref` (before, `input.profiles` silently overwrote a `vnew_ref` of the input file, while EUTERPE kept it). stella prints the collision frequencies at the start of the run, and writes `nu_ref`, the collision frequency of every pair of species (`collision_frequency`) and $Z_\mathrm{eff}$ (`zeff`) to the NetCDF output. The collision frequency of each species with itself is written as `nu_ss`; it is still also written as `vnew`, its name before December 2026, which will be removed later. In the code, the collision frequencies of the species are now `spec%nu` (before `spec%vnew`). With several ion species (impurities, or deuterium and tritium) `nu_ii` is ambiguous, so stella stops and asks for `nu_ref` or `nu_ee`.
- The switch of the Dougherty operator's electron–ion collisions moved to `&collisions_dougherty` (December 2026), since only this operator uses it: `ecoll_zeff` became `include_electron_ion_collisions` (the electron–ion collisions are added to the electron–electron collision frequency as $\nu_{ee}(1 + Z_\mathrm{eff})$), and `zeff` moved to `&species_options`; the old names in `&dissipation_and_collisions_options` are still read with a note, and `ecoll_zeff` is ignored with a warning for the Landau operator, which has the electron–ion collisions. With several ion species (impurities, or deuterium and tritium), `scale_nu_ii`, `scale_nu_ie` and `scale_nu_ei` of the Landau operator would act on every ion species alike, so stella stops when they are changed with several ion species (before, it only warned).
- `collisions_implicit` moved from `&dissipation_and_collisions_options` to the namelist of the collision model (December 2026), so that each operator has one switch for its algorithm: to `&collisions_dougherty`, where users choose between the implicit (default) and explicit algorithm of the Dougherty operator, and to `&collisions_landau_developers` for the Landau operator, whose explicit algorithm has only the test-particle part and only like-species collisions and is a developer option; there it replaces `use_explicit_algorithm` (`use_explicit_algorithm = .true.` is `collisions_implicit = .false.`). Before, both switches had to be set for the explicit Landau algorithm, and `use_explicit_algorithm = .true.` silently overrode `collisions_implicit = .true.`. The old options are still read with a note; `collisions_implicit = .false.` in `&dissipation_and_collisions_options` with the Landau operator still stops stella unless the developer namelist also asks for the explicit algorithm, and setting the old and the new option to different values stops stella. The input converter moves it.
- The species are checked for quasineutrality (December 2026): when the ions and electrons are kinetic species, stella stops unless $\sum_s Z_s n_s = 0$, $\sum_s Z_s n_s\, \mathrm{fprim}_s = 0$ and $\sum_s Z_s n_s\, \mathrm{d2ndr2}_s = 0$ (relative tolerance $10^{-6}$; with adiabatic electrons, only that their density $n_1/$`nine` equals $\sum_s Z_s n_s$ of the kinetic ions), since the gyrokinetic equations assume a background without net charge or charge gradient; `allow_non_quasineutral = .true.` in `&species_options` allows it (with a warning), e.g. for the TAE benchmark, whose energetic ions have a density gradient that the electrons do not balance. With `quasineutral_species = N` in `&species_options`, stella computes `dens`, `fprim` and `d2ndr2` of species N from these conditions, and prints them. stella prints $Z_\mathrm{eff} = \sum_i n_i Z_i^2 / n_e$ of the species; a `zeff` in `&species_options` is a check of the species (e.g. of the impurity density): stella stops when it differs from the species, unless `allow_inconsistent_zeff = .true.`, and without kinetic ions or electrons the given `zeff` is used. The Dougherty operator uses this $Z_\mathrm{eff}$ (before, `zeff` defaulted to 1 whatever the species).
- Five input variables that stella read but never used have been removed (December 2026): `maxwellian_inside_zed_derivative` and `stream_matrix_inversion` (`&numerical_algorithms`, unused since the implicit solve was rewritten in March 2023), `stream_iterative_implicit` (`&numerical_algorithms`) and `dkx_over_dky` (`&z_boundary_condition`), which were never used, and the debug flag `debug_test_gyro_average`. Since stella stops on unknown namelist variables, input files that still set them must remove these lines; the input converter removes them. `write_phi2_vs_time`, `write_apar2_vs_time` and `write_bpar2_vs_time` (`&diagnostics_potential`) had no effect either: `phi2`, `apar2` and `bpar2` were always written to the NetCDF file. They now switch these variables on and off, together with `write_all_time_traces = .false.` (in `&diagnostics`, `.true.` by default, which switches on every time trace, as for the other time traces); since all are `.true.` by default, the output only changes for input files that switch them off.




<br><br>

## Verification of stella output

To ensure that the $\texttt{stella}$ code is functioning correctly, a suite of numerical tests has been implemented and is automatically run on every push to GitHub. These tests cover a wide range of routines and options within $\texttt{stella}$. The numerical tests are organized into nine categories. Tests 1, 2, 4, 5 and 6 use the electrostatic flux-tube version of $\texttt{stella}$, test 3 guards the numerical reproducibility of $\texttt{stella}$, while tests 7 and 8 target the full-flux-surface and electromagnetic versions, respectively. Finally, test 9 checks whether simulations can be succesfully restarted.
- **Test 1**: Confirms that the $\texttt{stella}$ executable exists and that $\texttt{stella}$ runs correctly by checking that the executable **produces output files**.
- **Test 2**: Verifies that the **magnetic geometries** are implemented correctly. This includes geometries based on Miller parameters, $\texttt{VMEC}$ equilibria, and slab geometry.
- **Test 3**: Checks the **numerical reproducibility** of short nonlinear simulations, which switch on different numerical schemes (collisions, electromagnetic fields, adiabatic electrons, explicit algorithms, ...). The full state of the simulation (fields, moments, fluxes, frequency and distribution functions) is compared with a tight tolerance, it is verified that the results do not depend on the number of MPI processes or the data layouts, that writing diagnostics does not change the time evolution, that every term follows a change of the time step by the CFL condition, and that the time advance converges at the order of the scheme. Run these tests before and after optimising the memory usage or speed of $\texttt{stella}$.
- **Test 4**: Checks each term of the **gyrokinetic equation** independently. It confirms that the electrostatic potential remains constant when no terms (nor collisions or dissipation) are included; validates the initialization options for the distribution function, and verifies the correct evolution of the potential for each term. The $(k_x,k_y)$ grid options ("box" and "range") are also tested.
- **Test 5**: Tests the **parallel boundary conditions**: (1) standard twist-and-shift, (2) stellarator-symmetric, (3) periodic, and (4) zero boundary conditions. Additionally, multiple input flags are tested simultaneously. In the future, each input parameter would be tested individually.
- **Test 6**: Validates the **diagnostics**, including growth rates, fluxes, density and temperature, distribution function, and electrostatic potential.
- **Test 7**: Checks the electrostatic **full-flux-surface** version of $\texttt{stella}$. Geometric quantities are verified first, followed by each term of the gyrokinetic equation.
- **Test 8**: Tests the **electromagnetic** flux-tube version, verifying each term of the gyrokinetic equation. Short runs of a KBM and TAE instability check the corresponding code paths, while the full KBM and TAE benchmarks (against GS2) are slow, hence they are only run with `make numerical-tests-slow`.
- **Test 9**: Checks whether a simulation can successfully be **restarted**.


<br>

### Set-up the automatic tests
The first time you want to run these tests, you need to install the python virtual environment:
```
 make create-test-virtualenv
```
Next, activate the virtual environment:
```
source AUTOMATIC_TESTS/venv/bin/activate
```


<br>

### Run numerical tests
Run the automated python tests, which tests the numerical output of stella:
```
make numerical-tests
```
When debugging the code, the tests can be run in chunks instead:
```
make numerical-tests-1
make numerical-tests-2
make numerical-tests-3
make numerical-tests-4
make numerical-tests-5
make numerical-tests-6
make numerical-tests-7
make numerical-tests-8
make numerical-tests-9
```
The slow physics benchmarks (KBM and TAE) are skipped by default, they can be run with:
```
make numerical-tests-slow
```




<br><br>

## Acknowledgements

### Authors

$\texttt{stella}$ was written by M. Barnes and is described in the original $\texttt{stella}$ paper by M. Barnes, F. I. Parra and M. Landreman [[2019 - Barnes - Journal of Computational Physics](https://doi.org/10.1016/j.jcp.2019.01.025)]. The authors of $\texttt{stella}$ are listed in `CITATION.cff`, in the order in which they should be cited. Their main contributions are:

- **M. Barnes** wrote $\texttt{stella}$ in 2018: the operator-split, implicit-explicit numerical scheme, the electrostatic flux-tube code, the parallel nonlinearity, the semi-Lagrangian mirror term and the coupling to $\texttt{VMEC}$ geometry, and has supervised its development since.
- **F. I. Parra** is a co-author of the original $\texttt{stella}$ paper.
- **M. Landreman** is a co-author of the original $\texttt{stella}$ paper and wrote the $\texttt{VMEC}$ interface (2018).
- **G. Acton** is implementing the full-flux-surface version, added the sheared slab and GVEC geometries, parallelised the Fokker–Planck operator over its own data layout, fixed the parallel boundary conditions and the dependence of the collision operators on the number of processors, and reorganised the code with H. Thienpondt (2022–2026).
- **H. Thienpondt** set up the automatic tests, reorganised the code with G. Acton, added the distribution-function diagnostics, the adaptive CFL time step, `autostop`, the code timers and the NUMA parallelisation of the response matrix, and fixed many bugs (2022–2026).
- **M. Hardman** implemented the electromagnetic extension, with $A_\parallel$ and $B_\parallel$ (2024).
- **R. Davies** helped with the electromagnetic extension, in particular the centring of the electromagnetic terms in the parallel streaming (2022–2023).
- **D. A. St-Onge** developed the radially global version and the LU decomposition of the response matrix (2022).
- **A. von Boetticher** implemented the linearised Fokker–Planck collision operator (2021).
- **P. Hill** set up the CMake and make compilation, the pFUnit unit tests, the integrated tests and the continuous integration on GitHub Actions, the $\texttt{Ford}$ documentation, the licence and the citation file, and the NetCDF output with `neasyf` (2021–2022).
- **S. Stroteich** added hyper-dissipation in $(v_\parallel, z)$ and the strong-stability-preserving and RK6-4 explicit time integrators (2024–2026).
- **A. González-Jerez** implemented the stellarator-symmetric parallel boundary conditions of Martin et al. (2021).
- **V. Seitz** extended the CMake set-up to newer compilers (`ifx`), with OpenMP and standard-compliant Fortran 2008 (2025–2026).
- **Y. Zhang** added the turbulent stress diagnostics for studying zonal flows, and found that the upwinding in $z$ spoils electromagnetic simulations at low $k_y$ (2025–2026).
- **L. Podavini** added the z-pinch geometry with M. Barnes (2023–2024).
- **J. M. García Regaña** added the writing and reading of the response matrices (`mat_gen`, `mat_read`), the flux diagnostics as a function of $(k_x, k_y)$, the first version of `stellapy`, and makefiles and module files for several clusters (2019–2025).
- **J. F. Parisi** added the `bess_fac` species variable, the toroidal and poloidal magnetic field in the geometry output, and the `gradpar_zeta_prefac` knob for $\texttt{VMEC}$ geometry (2021–2022).
- **D. Dickinson** added the frequency `omega` to the NetCDF output and ported the tests of the input converter (2021–2022).
- **S. Buller** added exponentially spaced $k_y$ grids, the error handling of `mini_libstell`, `zed_scalefac` in the NetCDF output and the makefile for Perlmutter (2023–2024).
- **W. Dorland, M. Kotschenreuther, R. Numata, J. T. Parker, C. M. Roach and T. Tatsuno** are authors of $\texttt{GS2}$, see below.

### GS2

$\texttt{stella}$ is built on the $\texttt{GS2}$ gyrokinetic code ([gyrokinetics.gitlab.io/gs2](https://gyrokinetics.gitlab.io/gs2/)): many of its utility modules (e.g. the MPI, file, input and text-option utilities and the Miller geometry) and parts of its design were taken from $\texttt{GS2}$. We therefore credit the developers of $\texttt{GS2}$, among them W. Dorland, M. Kotschenreuther, R. Numata, J. T. Parker, C. M. Roach and T. Tatsuno, and the authors of the original utility modules (M. A. Beer, W. Dorland, P. B. Snyder, Q. P. Liu and G. W. Hammett).

The sections below list the contributions to $\texttt{stella}$ in more detail. It is the responsibility of the respective authors to list their contributions.

### Gyrokinetic model and physics extensions

- The electrostatic flux-tube version of the $\texttt{stella}$ gyrokinetic code has been developed by M. Barnes in 2018. The details of the code can be found in [[2019 - Barnes - Journal of Computational Physics](https://doi.org/10.1016/j.jcp.2019.01.025)].
- The "parallel nonlinearity" term has been added to the gyrokinetic equation by M. Barnes in 2018, as detailed in [[2018 - Barnes - Plasma Physics and Controlled Fusion](https://doi.org/10.1088/1361-6587/aaeb69)].
- A Linearised Fokker-Planck collision model has been implemented by A. von Boetticher in August 2021, as detailed in [[2024 - A. von Boetticher - Plasma Physics and Controlled Fusion](https://doi.org/10.1088/1361-6587/ad6c7c)].
- Stellarator-symmetric parallel boundary conditions have been implemented by A. González-Jerez in November 2021, based on [[2018 - Martin - Plasma Physics and Controlled Fusion](https://doi.org/10.1088/1361-6587/aad38a)].
- The radially global version of the $\texttt{stella}$ code has been developed by D. A. St-Onge in 2022, as detailed in [[2022 - D. A. St-Onge - Journal of Computational Physics](https://doi.org/10.1016/j.jcp.2022.111498)]. This paper used [stella release 0.5.1](https://github.com/stellaGK/stella/releases/tag/v0.5.1).
- A non-interpolating semi-Lagrangian scheme for the mirror term and the parallel acceleration has been tested by J. F. Parisi in November 2020, and the `bess_fac` species variable, which multiplies the argument of the Bessel functions, has been added by J. F. Parisi in March 2021.
- Hyper dissipation in (vpa, z) was added by S. Stroteich in March 2024. These options can be controlled by the `D_zed` and `D_vpa` input variables in the `hyper_dissipation` namelist.
- The electromagnetic extension of the $\texttt{stella}$ code has been implemented by M. Hardman in July 2024, with the help of G. Acton, M. Barnes and R. Davies.
- The non-twisting flux tube has been implemented by H. Thienpondt in October 2026, based on [[2021 - Ball - Plasma Physics and Controlled Fusion](https://doi.org/10.1088/1361-6587/abf8f4)].
- The full-flux-surface version of $\texttt{stella}$ is being implemented by G. Acton in 2026 (see test 7).

### Magnetic geometries

- The $\texttt{VMEC}$ interface has been written by M. Landreman and has been incorporated into $\texttt{stella}$ by M. Barnes in 2018.
- The toroidal magnetic field is saved for Miller geometry, and the toroidal and poloidal magnetic fields for $\texttt{VMEC}$ geometry, by J. F. Parisi in April 2021, who also added the `gradpar_zeta_prefac` knob for $\texttt{VMEC}$ equilibria in March 2022.
- `zed_scalefac` is written to the NetCDF file, so that the toroidal angle can be calculated from `zed` (S. Buller, May 2023).
- The z-pinch magnetic geometry has been added by L. Podavini and M. Barnes in September 2024.
- The sheared slab geometry (`geometry_option = 'slab'`, with an optional constant curvature, `curvy_slab`) has been added by G. Acton in June 2026.
- The GVEC geometry (`geometry_option = 'gvec'`) has been added by G. Acton in November 2026: it reads the geometry of a GVEC equilibrium from a NetCDF file written by `DOCUMENTATION/GVEC_equilibria/gvec_to_stella.py`, or directly from a GVEC state file when stella is linked to the GVEC library (`USE_GVEC` and `GVEC_ROOT` with make, `STELLA_ENABLE_GVEC` and `GVEC_ROOT` with CMake), so that stellarators that VMEC cannot represent can be simulated.

### Code infrastructure

- The writing and reading of the response matrices (`mat_gen` and `mat_read`) has been added by J. M. García Regaña in May 2020, together with makefiles for several clusters (Xula in 2020; the EUROfusion Gateway, Leonardo, MareNostrum and Pitagora in 2025).
- The pFUnit unit tests, the integrated tests, the continuous integration on GitHub Actions and the $\texttt{Ford}$ documentation have been set up by P. Hill in June–July 2021, with D. Dickinson, who ported the tests of the input converter from $\texttt{GS2}$.
- The CMake compilation has been set-up by P. Hill in September 2021.
- The error handling of `mini_libstell` has been rewritten by S. Buller in March 2023, so that $\texttt{stella}$ aborts through `mp_abort` instead of `stop`; S. Buller also added the makefile for Perlmutter (July 2024).
- The construction of the response matrix now uses an LU decomposition, speeding up this routine drastically, this has been implemented by D. A. St-Onge in April 2022.
- The automatic testing infrastructure has been implemented by H. Thienpondt in July 2024.
- The $\texttt{stella}$ code has been reorganized and cleaned up by H. Thienpondt and G. Acton in October 2025.
- The shared-memory domains for the response matrix can now be parallelized over NUMA domains rather than over nodes. This is particularly useful on supercomputers with multiple sockets per node, where inter-socket communication can be relatively slow. To enable this feature, set `SPLIT_BY_NUMA = on` in the makefile and ensure that `--ntasks-per-socket` is specified in the sbatch script. This has been implemented by H. Thienpondt in December 2025.
- The implicit Fokker–Planck collision operator has been parallelised over $(k_x, k_y, z, \text{tube})$ with its own data layout by G. Acton in May 2026, so that the memory of its band matrices per processor decreases with the number of processors.
- The response matrix is now LU decomposed with PLASMA (or LAPACK) by every MPI process, which replaces the local and global parallel LU decompositions (`lu_option`) and the MPI shared-memory windows of the response matrix and of the radial variation. `SPLIT_BY_NUMA` has been removed with them, as have stella's own dense LU routines: LAPACK is now required (V. Seitz, October 2026).
- The LU factors of the response matrix are again stored once per NUMA domain (socket) in an MPI shared-memory window, instead of once per MPI process: the first process of every NUMA domain builds and LU decomposes them with PLASMA (using its OpenMP threads), and the other processes of the domain only read them in the back substitution of every time step. The NUMA domain of a process is found from the cores it may run on, so this works with `mpirun` and `srun`, and the NUMA domains may have different numbers of processes; a process whose cores lie in more than one NUMA domain keeps its own copy. The input variable `response_matrix_sharing` of `&parallelisation` chooses `'numa'` (default), `'node'` or `'none'` (every process keeps its own copy). The results are the same as before to round-off; with one thread per process the linear simulations with a large response matrix are up to 32% faster (H. Thienpondt, November 2026).

### Diagnostics

- The first version of the Python diagnostics `stellapy` has been added by J. M. García Regaña in January 2019, and the fluxes as a function of $(k_x, k_y)$ have been restored by J. M. García Regaña in February 2021.
- Added turbulent stress diagnostics for studying zonal flow physics (Y. Zhang, August 2026).
- Electromagnetic flux tubes write the particle and heat flux of each species split into the contributions of $\phi$, $A_\parallel$ and $B_\parallel$ to the NetCDF file (`pflux_phi_vs_s`, `pflux_apar_vs_s`, `pflux_bpar_vs_s` and `qflux_phi_vs_s`, `qflux_apar_vs_s`, `qflux_bpar_vs_s`), which add up to `pflux_vs_s` and `qflux_vs_s` (H. Thienpondt, December 2026).
- Expanded the `gvmu` and `gvpas` diagnostics to print various diagnostics related to the distribution function, i.e. `|g|^2(t, mu, vpa, s)`; `|g|^2(t, z, vpa, s)`; `|g|^2(t, z, mu, s)`; `|g|^2(t, kx, ky, z, s)` and `|g|^2(t, z, vpa, mu, s)`, as well as their non-zonal components. Moreover, these diagnostics can be written for the perturbed distribution function $f$, the gyro-averaged distribution function $g$ and the non-adiabatic part of the distribution function $h$ (H. Thienpondt, July 2024).

### Small features

- The frequency `omega` is written to the NetCDF file (D. Dickinson, December 2021).
- Exponential spacing of the $k_y$ grid for linear simulations, as in $\texttt{GS2}$ (S. Buller, January 2023).
- Print GitHub commit number, branch and date to the NetCDF file and header (H. Thienpondt and P. Hill, January 2022).
- Add more detailed code timers to the code (H. Thienpondt, January 2022).
- Improved the writing of the diagnostics to the NetCDF file using `neasyf` (P. Hill, May 2022).
- The CFL condition is now capable of increasing the time step as well, which is controlled by `cfl_cushion_upper`, `cfl_cushion_middle` and `cfl_cushion_lower` (H. Thienpondt, March 2023).
- Automatically stop linear simulations if `(gamma, omega)` has saturated. This is controlled by the `autostop` and `navg` input variables (H. Thienpondt, September 2024).
- Extended the `CMake` setup to make sure stella builds on newer compilers, since `ifort` has been deprecated (V. Seitz, October 2025).
- With implicit drifts (`drifts_implicit = .true.`), the CFL time steps of the magnetic drifts and the drive are still printed, marked "(implicit)", and stella warns when `code_dt` is more than ten times the smallest of them: the implicit drifts are stable for any time step, but the drifts of the fastest particles are then no longer resolved in time and the growth rates can be inaccurate at large $k_y$. The warning that `drifts_implicit = .true.` with `rhostar > 0` is unstable was removed, since that instability was the phase-factor bug fixed above (H. Thienpondt, November 2026).
- Six explicit time integrators have been added to `explicit_algorithm`: the strong-stability-preserving Shu–Osher schemes SSP(3,2) (`ssp32`), SSP(4,2) (`ssp42`), SSP(5,2) (`ssp52`), SSP(4,3) (`ssp43`), SSP(9,3) (`ssp93`), and the six-stage, fourth-order RK6-4 (`rk64`) of H. Doerk and F. Jenko, “Towards optimal explicit time-stepping schemes for the gyrokinetic equations”, Computer Physics Communications 185(7) (2014) 1938–1946, [doi:10.1016/j.cpc.2014.03.024](https://doi.org/10.1016/j.cpc.2014.03.024) (S. Stroteich, 2026).
- A restarted simulation is checked against the simulation that it continues: stella stops if the z-grid, $|B|$ or $\hat{b}\cdot\nabla z$ in the netcdf file of that simulation differ from those of the restarted simulation, since the restart files only contain the distribution function, which would otherwise be continued on other $z$-points without any error (H. Thienpondt, December 2026).

### Bug fixes

- September 2024: Fixed masking of the `omega` data in the NetCDF output (H. Thienpondt).
- December 2025: Fixed an integer-overflow bug in the MPI shared-memory implementation for the response matrix. The shared-window size and associated pointers were previously defined using 32-bit integers, limiting the usable shared memory to approximately 8–9 GB and leading to segmentation faults for larger problems. These quantities are now defined using 64-bit integers, removing this artificial limitation and enabling reliable handling of response matrices of at least ~40 GB (and likely larger). The maximum supported size is now determined by the available node RAM rather than by internal stella integer limits (H. Thienpondt).
- October 2026: The matrices of the implicit collision operators are now rebuilt when the CFL condition changes the time step; before, the collision frequency was effectively multiplied by `dt_old/dt_new` (R. Nies).
- October 2026: Fixed the parallel boundary conditions: no twist-and-shift phase shift at the joins of unconnected chains; the zero-incoming boundary condition now acts in the same way with explicit as with implicit parallel streaming; the two copies of every twist-and-shift join are re-imposed during the explicit time advance; the response matrix applied the periodic end point to every segment of a periodic chain; `boundary_option = 'stellarator'` without a VMEC equilibrium now falls back to periodic boundary conditions with a warning (G. Acton).
- October 2026: Periodic modes now have the same $k_\perp^2$ at both copies of their end point $z = \pm z_\mathrm{max}$, which differed when the geometry is not up-down symmetric (e.g. stellarators). Before this fix, periodic boundary conditions did not work in stellarators: nonlinear W7-X simulations with kinetic electrons and `boundary_option = 'periodic'` always blew up, with the time step collapsing from 0.05 to $5\times10^{-5}$, while with this fix the same simulation runs normally with a constant time step (G. Acton).
- October 2026: Fixed a first-order error in time at the parallel boundaries: the end points of periodic (e.g. zonal) modes are now made consistent on every Runge–Kutta stage, and the parallel boundary conditions are imposed on the initial distribution function. Before, the explicit time advance was first order in $\Delta t$ for zero and linked boundary conditions, and in linear simulations with periodic boundary conditions; the results only change at the level of the time-stepping error (H. Thienpondt).
- October 2026: Fixed a bug in electromagnetic $\texttt{stella}$: the $B_\parallel$ contribution to the explicit $x$-component of the magnetic drift was gyro-averaged with $J_0$ instead of $J_1/a$. This affected all simulations with `include_bpar = .true.`, explicit magnetic drifts and nonzero $k_x$ (H. Thienpondt).
- November 2026: `zed_upwind = 0` is now the default when `include_apar = .true.` (0.02 otherwise), and stella prints a warning when `zed_upwind > 0` is set with $A_\parallel$. The upwinding of the parallel streaming acts as a numerical diffusion of the electrons along the field line; in a kinetic-ballooning mode the charge balance is the small remainder, of order $k_\perp^2\rho^2$, of much larger electron and ion responses, so this diffusion lowers the growth rate by an amount that depends only on the product of `zed_upwind` and $\Delta z/k_y^2$. With the old default the growth rate of the kinetic-ballooning mode fell to zero for $k_y \to 0$ in W7-X. Electromagnetic simulations that relied on the default `zed_upwind` should be checked at low $k_y$. The problem was reported in [issue #206](https://github.com/stellaGK/stella/issues/206) by [Toby Adkins](https://github.com/physycola), who found that the eigenfunctions and the electron/ion flux partition of an electromagnetic CBC disagreed with GS2, GX and CGYRO at low $k_y$ when $A_\parallel$ is included with implicit parallel streaming; [Yujia Zhang](https://github.com/Scottyujia) identified the upwinding in $z$ as the cause, showing that `zed_upwind = 0` alone makes the eigenfunctions agree with GS2 (Toby Adkins, Yujia Zhang and H. Thienpondt).
- November 2026: The $v_\parallel$ advection speed of the parallel nonlinearity (`include_parallel_nonlinearity = .true.`) now keeps its dependence on $v_\parallel$. Before, the speed at the first grid point ($v_\parallel = -v_{\parallel,\max}$) was used for every $v_\parallel$, although its magnetic-drift and curvature parts are proportional to $v_\parallel$; each point is now upwinded with the sign of its own speed, and the CFL condition uses the largest speed along $v_\parallel$ (H. Thienpondt).
- November 2026: The parallel nonlinearity now calculates $\partial\langle\phi\rangle/\partial z$ with the same centred stencil for both signs of $v_\parallel$. It used the routine of the parallel streaming term, which at the ends of every chain of connected $k_x$ upwinds with the sign of $v_\parallel$ (since October 2026 with the row $\langle\phi\rangle/\Delta z$ at the incoming end), so the parallel acceleration differed between $v_\parallel < 0$ and $v_\parallel > 0$ there. In the nonlinear CBC at $a/L_{T_i} = 3.6$ and $\rho_* = 0.05$, this part alone drove a toroidal momentum flux of $+0.22\,\Pi_{gB}$, raised the heat flux by 14% and halved the time step, while in GENE it gives no momentum flux (H. Thienpondt).
- November 2026: Implicit collisions (Fokker-Planck and Dougherty) with $A_\parallel$ lost the inductive electric field: the collision step advanced $g$ with $A_\parallel$ fixed and $A_\parallel$ was then recomputed from $g$, so the collisional change of the parallel current changed $A_\parallel$ without the $-\partial A_\parallel/\partial t$ response. The electron current was damped at $\nu_{ei}$ instead of resistively, which suppressed the microtearing mode of the MAST case of Hardman et al. 2023 (decaying at $\gamma \approx -0.01$ instead of growing at $0.059$, against $0.056$ in GS2). The change of $g$ in the collision step is now added to $\bar{g}$, and $A_\parallel$ is solved from $\bar{g}$, as in the explicit time advance. With $B_\parallel$, the field solve of the inhomogeneous solution of the collision step also overwrote $B_\parallel$ with the field of a distribution that lacks the Maxwellian part of $h$, and this $B_\parallel$ was then used to convert between $g$ and $h$; the $B_\parallel$ of the start of the step is now used (0.4% in the growth rate of the same mode). Electromagnetic simulations with implicit collisions are affected (H. Thienpondt).
- November 2026: Fixed the magnetic drift frequency of the implicit drifts (`drifts_implicit = .true.`) on linked chains. The implicit sweep along the extended $z$ grid took the drift frequency through the routine that maps the fields to the chain, which multiplies every segment by the phase factor $e^{i k_y \theta_\mathrm{shift}}$ of the twist-and-shift boundary condition, so the drift frequency, a real coefficient, became complex on the linked segments. This made the implicit drifts numerically unstable whenever `phase_shift_angle` is non-zero, which is the case for `rhostar > 0` (the phase shift is then set from `rhostar`) and for `randomize_phase_shift = .true.`; in a linear CBC box with `jtwist = 1` and `rhostar = 0.01` the growth rate was 3.8 instead of 0.064. This was the instability of [issue #110](https://github.com/stellaGK/stella/issues/110) and [issue #111](https://github.com/stellaGK/stella/issues/111), for which `drifts_implicit = .false.` was made the default in 2023. Runs without a phase shift are unchanged (H. Thienpondt).
- November 2026: The implicit drifts (`drifts_implicit = .true.`) are now cell-centred in $z$ in the same way at the old and the new time level. The old-time-level term was the cell-centred product $\omega_d g$, while the new-time-level term multiplied the cell-centred drift frequency by the cell-centred $g$, so the two halves of the time-centred scheme used different operators and the scheme was no longer unconditionally stable. The implicit drifts were then numerically unstable at large drift frequencies: in the CBC at $k_y\rho_i \ge 2$ for $\Delta t \ge 0.05$ and at $k_y\rho_i = 1$ for $\Delta t = 0.8$, and in an LHD flux tube at $k_y\rho_i \ge 1$ for every $\Delta t$ from 0.01 to 0.2. With the fix the CBC is stable up to $\Delta t = 0.2$ at $k_y\rho_i = 1$-5, the CBC growth rates at $k_y\rho_i \le 1$ are within 6% at $\Delta t = 0.8$, and the LHD growth rates are within 5% of the explicit drifts at $\Delta t = 0.05$ (H. Thienpondt).
- November 2026: The range grid (`grid_option = 'range'`) now uses the unconnected boundary condition when `boundary_option = 'linked'` or `'stellarator'` is set, and prints a warning. The range grid has no twist-and-shift connections (`jtwist = 0`), so these boundary conditions gave no chains at all for $k_y > 0$, and the parallel streaming (and the implicit drifts) was silently skipped for these modes: a linear CBC on the range grid with `'linked'` gave $\gamma \approx -0.002$ and $\omega = 0$ at every $k_y$ instead of the ITG growth rates. Every $(k_y, \theta_0)$ mode of the range grid is its own ballooning mode, whose length along the field line is set by `nperiod`; connected chains need the box grid (H. Thienpondt).
- November 2026: Fokker–Planck operator: `testpart = .false.` gave $(n_s + 1)$ times the identity instead of the identity and blew up; the $J_m$ ($m \ge 1$) terms and the classical diffusion now include `bess_fac`; an unknown `collision_model` and collisions with radial variation in the operators that ignore it now stop stella. The operator is now called the Landau operator, and its options were renamed and split into `&collisions_landau` and `&collisions_landau_developers` (see Input files), the field-particle part is on by default, `exact_conservation` chooses its algorithm from the $\mu$ grid and sets the density options it needs (with ions and electrons it now conserves momentum and energy to $10^{-12}$ on both grids; on the Gauss–Laguerre grid `exact_conservation_tp` conserved the energy only to $10^{-2}$ unless `density_conservation` and `density_conservation_tp` were also set), and stella stops on combinations that are not implemented or that would silently do something else (H. Thienpondt).
- November 2026: Linear simulations with implicit mirror and parallel streaming terms and with both magnetic drifts switched off (`include_xdrift = include_ydrift = .false.`) were flagged as fully implicit, so the explicit time advance was skipped. Since the drive term is advanced in the explicit step (unless `drifts_implicit = .true.`), switching off the drifts also silently removed the drive. The explicit step is now kept whenever the drive is included (H. Thienpondt).
- November 2026: Linear simulations in which the mirror, parallel streaming, drifts and drive are all implicit (e.g. with `drifts_implicit = .true.`) were flagged as fully implicit, so the explicit time advance was skipped, together with the terms that are only advanced there: explicit collisions, hyper-dissipation, flow shear, radial variation and the Krook sources. These terms were then silently dropped; with explicit Dougherty collisions and A_par (test 8e) the growth rate was 0.918 instead of 0.976. The explicit step is now kept whenever one of these terms is included (H. Thienpondt).
- November 2026: Fixed the toroidal angular momentum flux (`vflux`) of Miller geometry: its parallel part used $R_0 B_\mathrm{tor}/B$ with the constant major radius $R_0$ (`rmaj`) instead of $R(z) B_\mathrm{tor}/B = I/B$, which made it too small on the outboard and too large on the inboard side ($R_0/R(z)$, about 15% in the CBC). The $A_\parallel$ and $B_\parallel$ contributions to the momentum flux now also use $R^2\,\hat{b}\cdot\nabla\zeta$; before, they multiplied by `rmaj*btor/bmag`, which was wrong in the same way for Miller geometry and meaningless for VMEC geometry, where `btor` is not defined (set to $-1000$). The radial-variation fluxes use $I = R(z) B_\mathrm{tor}$ in the same way. Only the momentum flux diagnostic changes (H. Thienpondt).
- November 2026: Fixed the double Maxwellian factor of the drive term with neoclassical terms: with `include_neoclassical_terms = .true.`, `wstar` was multiplied by $F_0$ a second time (introduced in v1.0), so the gradient drive was proportional to $F_0^2$ and `dfneo_drho` picked up a spurious factor $F_0$. Neoclassical terms are currently disabled at input, so no v1.0 results are affected (H. Thienpondt).
- October 2026: The $v_\parallel$ hyper-dissipation is now applied; it was calculated but never added to the gyrokinetic equation (H. Thienpondt).
- October 2026: The explicit `rk3` time advance now uses the Shu–Osher SSPRK3 scheme. The previous scheme was only third order for linear terms; for the nonlinear term it was second order. Linear results do not change (H. Thienpondt).
- October 2026: With `flip_flop = .true.`, $(\omega, \gamma)$ are now calculated over two time steps; before, they alternated between two wrong values every time step, which also prevented `autostop` (H. Thienpondt).
- November 2026: `flip_flop = .false.` remains the default with kinetic electrons, and we have now investigated in detail why `flip_flop = .true.` should not be used with them. Alternating the order of the explicit and implicit parts of the operator splitting every time step should make the time advance second order accurate instead of first order, but with kinetic electrons `flip_flop = .true.` is unstable at time steps that `flip_flop = .false.` handles: the nearly time-centred implicit scheme flips the sign of the stiff electron components every time step, and reversing the order of the operator splitting every step makes the splitting errors add up. In nonlinear stellarator runs with kinetic electrons a grid-scale mode at the smallest $k_y$, at a maximum of $|B|$, burst the heat flux to up to 370 $Q_{gB}$ from the first time steps. The comments in `stella.f90` explain what is required to make the time advance second order (H. Thienpondt).
- November 2026: Implicit Dougherty collisions are now advanced when the mirror term, the parallel streaming and the drifts are all explicit; before, the implicit part of the time step, which contains the implicit collisions, was skipped in such runs, so the collisions had no effect (H. Thienpondt).
- November 2026: Fixed an uninitialised index in the implicit Dougherty operator with adiabatic electrons (`adiabatic_option = 'field-line-average-term'`) and without momentum conservation: the zonal response of the $\mu$ part used `dl_over_b(ia, iz)` with `ia` only set when `momentum_conservation = .true.`, which made debug builds stop and could give wrong zonal modes in such simulations (H. Thienpondt).
- May 2026: Fixed the dependence of the implicit Fokker–Planck operator on the number of MPI processes (G. Acton). October 2026: Fixed the same dependence of the implicit Dougherty operator: the response matrix is only solved on the processor that owns `is = 1` for each `(kx, ky, z, tube)` point, but the other processors kept using the fields from before the solve; the solution is now collected from all processors (H. Thienpondt).
- October 2026: The explicit Dougherty energy-conservation term now gyro-averages the whole factor $(v_\parallel^2 + v_\perp^2 - 3/2)$ with $J_0$ instead of only $v_\parallel^2$ (H. Thienpondt).
- October 2026: Fixed implicit collisions with the implicit mirror term and `flip_flop = .true.`: on every other time step the mirror term acted on an outdated velocity-space distribution function, which made the results wrong even for vanishing collision frequency (H. Thienpondt).
- October 2026: Fixed the Fokker–Planck field-particle part: the `psi` moments are zeroed before the sum over processors (NaN with implicit collisions), the field-particle part with several species now works on more than one processor, it stops with a clear message with explicit collisions (not implemented), and `cfac` now also scales its $J_1$ terms, so that `cfac = 0` gives the drift-kinetic operator (`cfac2` is removed). The perpendicular momentum moment of the implicit Dougherty operator now uses $v_\perp^2 J_1/a$ (H. Thienpondt).
- October 2026: The CFL condition of explicit Dougherty collisions now bounds the combined stiffness of the $v_\parallel$ operator, the $\mu$ operator and the classical (gyro-)diffusion; before, it took the minimum of separate limits for the $v_\parallel$ and $\mu$ operators, and with long field lines or many $\mu$ points (e.g. `nperiod = 4`, `nmu = 24`) the time step it chose made the explicit collisions blow up (H. Thienpondt).
- November 2026: The $j = 1$, $l = 1$ term of the Fokker–Planck field-particle part is now included by default (`no_j1l1 = .false.`). It was switched off by default without a documented reason; without the finite-Larmor-radius terms (`cfac = 0`) it hardly matters, but with them (`cfac = 1`) the growth rates were too low at higher collisionality compared with GS2 and CGYRO, and with it $\texttt{stella}$ agrees with both (H. Thienpondt).
- November 2026: Removed the density moment of the energy-exchange ($l = 0$, $j \ge 1$) terms of the Fokker–Planck field-particle part. For electrons colliding with ions, these terms depend on the ion speed, which lies inside the first cells of the electron velocity grid, so on the grid their density moment was as large as their energy moment: the energy exchange created electron density, and with collisions only the potential grew by a factor 6.5 by $t = 0.5$. The energy exchange itself is unchanged (H. Thienpondt).
- December 2026: Removed two density errors of the Dougherty operator, which made collisions alone unstable with kinetic electrons, since quasineutrality amplifies a change of the electron density by $1/(k_\perp\rho_i)^2$. The $v_\parallel$ operator set $h = 0$ beyond $\pm v_{\parallel,\max}$, so that $h$, including its Maxwellian part $(Z/T)\phi J_0 F_0$, flowed out of the grid (the electron density changed by $7\times10^{-6}$ per step at $\nu_{ee} = 13$, $\Delta t = 0.01$, $v_{\parallel,\max} = 3$); the operator now has no flux through $\pm v_{\parallel,\max}$. The energy-conservation terms, proportional to $J_0 F_0 (v^2 - 3/2)$, have a density on the velocity grid ($10^{-6}$ per step on the default $\mu$ grid, $4\times10^{-4}$ on the equally spaced $\mu$ grid); they now use the averages of $v_\parallel^2$ and $v_\perp^2$ over $F_0$ on the grid instead of $1/2$ and $1$, in the implicit and explicit operators, including the explicit operator with radial variation. With only collisions, ions and kinetic electrons at $k_y = 0.01$ and `vnew_ref = 0.3`, $|\phi|^2$ grew from $2.3\times10^{-5}$ to $0.78$ by $t = 0.5$, and it is now constant with `conservative_wgts_vpa = .true.`; with the default Simpson weights in $v_\parallel$, which the collision operator does not conserve, it still drifts to $10^{-3}$ by $t = 1.5$ (H. Thienpondt).
- November 2026: Removed the density error of the implicit Fokker–Planck test-particle solve on the default (non-uniform) $\mu$ grid. The solve changed the density by about $10^{-5}$ per time step, which quasineutrality amplifies by $1/(k_\perp\rho_i)^2$ with kinetic electrons, so that collisions alone were unstable ($|\phi|^2$ grew by a factor 90 by $t = 2$, and $\gamma = 0.30$ instead of 0.12 at $\nu_{ii} = 0.3$ in the CBC benchmark with kinetic electrons). The error is now removed after the solve with a Maxwellian without momentum and energy moments, keeping the density change of the classical (gyro-)diffusion; this is applied with kinetic electrons unless `density_conservation = .true.` (H. Thienpondt).
- December 2026: Fixed the sign of the Fokker–Planck field-particle part between species of opposite charge. The Bessel functions $J_m$ of a species are evaluated with its signed Larmor radius $\rho_s \propto v_\perp/\Omega_s$, $\Omega_s \propto Z_s$, and $J_m(-x) = (-1)^m J_m(x)$, so the $m$-th harmonic between species $a$ and $b$ carries $\mathrm{sign}(Z_a Z_b)^m$; stella used $|\rho_s|$ for every species, so that the odd-$m$ terms (the perpendicular momentum, $l = 1$, $m = \pm 1$) between electrons and ions had the wrong sign. Classical transport was then not ambipolar and zonal potentials were damped spuriously. Collisions between like species do not change. We thank Gabriel Plunk, who found this error in the implementation of the same operator in GX (H. Thienpondt, G. Plunk).
- October 2026: The implicit Dougherty operator with adiabatic electrons (`adiabatic_option = 'field-line-average-term'`) now applies the correction of the zonal modes due to the flux-surface-averaged potential to all components of its solution; before, it was only applied to $\phi$, so the parallel flow and temperature used by the momentum and energy conservation terms missed it, which changed the zonal modes by up to 0.7% (H. Thienpondt).
- October 2026: Fixed the Fokker–Planck field-particle part without the electrostatic potential terms (`fieldpart = .true.` with `advfield_coll = .false.`): $\phi$ remained coupled to the field-particle terms in the response matrix while its right-hand side was never set, so the results depended on uninitialised memory and the simulations blew up; $\phi$ is now decoupled from the response matrix (H. Thienpondt).
- November 2026: The Fokker–Planck and Dougherty collision modules were cleaned up without changing the results: about 330 lines of commented-out code and debug output, and arrays that were never used (`nus`, the `nvpa*nmu` identity matrix on the stack, a copy of $J_0$, a module copy of `deltajint`), were removed, the module now documents its algorithm, and the Dougherty zonal response matrices are freed at the end. stella now stops when `include_vpa_derivatives = .false.` is used with the implicit Fokker–Planck algorithm, where it had no effect, and when the electron–ion developer options or the Spitzer problem are used without the ions as species 1 and the electrons as species 2 (H. Thienpondt).
- November 2026: With collisions, stella now stops when the reference collision frequency `vnew_ref` (now `nu_ref`) is negative (its default, which is only replaced when the species are read from profiles), since the collision frequencies were then negative. It warns when collision or dissipation options are silently ignored: namelists of a collision model that is not used or of hyper-dissipation when it is off, the collisions between different species with the Dougherty operator (use `ecoll_zeff = .true.` for the electron–ion collisions), `ecoll_zeff = .true.` with the Fokker–Planck operator, `exact_conservation_algorithm` without `exact_conservation`, and `scale_flr_terms` or `scale_mixed_derivative_terms` with these terms switched off. `collision_model` is accepted in any case and with an underscore, and `exact_conservation_algorithm` in any case and with a hyphen (H. Thienpondt).
- November 2026: Writing the response matrix to a file (`mat_gen = .true.`) and reading it back (`mat_read = .true.`) did not work: the file was written as `mat/response_mat_<job>` but read from `mat/response_mat.<job>`, and for every $k_y$ with more than one chain of connected $k_x$ modes the matrices were written in a different order from the one in which they were read. The options are now called `save_response_matrix` and `load_response_matrix` (the old names are still read), and the file `mat/response_mat.<job>` holds a format tag, the sizes and the time step. A matrix is only read if it has the same format, sizes and time step, and if its LU factors solve the first and middle column of every field of every chain built for the simulation that reads it, so that a file written with another input is never used; otherwise a warning says why, and the matrix is built instead (H. Thienpondt).

