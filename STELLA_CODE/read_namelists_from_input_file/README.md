# Read namelists from input file

This module will set the default input parameters for each name list,
and it will read the stella input file per namelist.

For each namelists two (or three) routines will exist:
   - set_default_parameters_<namelist>
   - read_namelist_<namelist>
   - check_inputs_<namelist>

First we will set the default input parameters, and then we will overwrite
any default options with those specified in the input file. Optionally
we can check if any input variables are clashing with each other.

### Convert old input files to the latest stella version.

In order to convert input files from an older stella version to the newest
stella version, one can use the following command in a folder with input files:
   alias convert_stella_input_files='python3 $STELLA/AUTOMATIC_TESTS/convert_input_files/convert_inputFile.py'
   
It is recommended to check the conversion afterwards. The script can also downgrade
input files from the latest stella version to stella release 0.5.

### Namelists

An overview of all default input parameters of stella can be found in:
   STELLA_CODE/read_namelists_from_input_file/default_input_file.in

Overview of stella namelists:

GEOMETRY
  geometry_options
  geometry_vmec
  geometry_gvec
  geometry_miller
  geometry_slab
  geometry_zpinch
  geometry_from_txt

PHYSICS
  gyrokinetic_terms
  scale_gyrokinetic_terms
  adiabatic_electron_response
  adiabatic_ion_response
  electromagnetic
  flow_shear
  physics_inputs

KINETIC SPECIES
  species_options
  species_parameters_1
  species_parameters_2
  euterpe_parameters
  
GRIDS
  kxky_grid_option
  kxky_grid_range
  kxky_grid_box
  z_grid
  z_boundary_condition
  velocity_grids

DIAGNOSTICS
  diagnostics
  diagnostics_potential
  diagnostics_omega
  diagnostics_distribution
  diagnostics_fluxes
  diagnostics_moments

INITIALIZE FIELDS
  initialise_distribution
  initialise_distribution_maxwellian
  initialise_distribution_fourierblob
  initialise_distribution_noise
  initialise_distribution_kpar
  initialise_distribution_rh
  restart_options

DISSIPATION AND COLLISIONS
  dissipation_and_collisions_options
  collisions_dougherty
  collisions_landau
  collisions_landau_developers
  hyper_dissipation
  end_damping

TIME TRACE
  time_trace_options
  time_step

NUMERICS
  numerical_algorithms
  numerical_upwinding_for_derivatives
  flux_annulus

NEOCLASSICS
  neoclassical_input

RADIAL VARIATION
  multibox_parameters
  sources

PARALLELISATION
  parallelisation

VERBOSE
  debug_flags
