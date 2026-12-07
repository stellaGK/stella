!###############################################################################
!################ IMPLICIT ADVANCE OF THE GYROKINETIC EQUATION #################
!###############################################################################
! 
! This module handles the implicit advancement of parallel streaming.
! When parallel streaming is advanced implicitly, stella also has the 
! option to advance the magnetic drifts and drive term implicitly within 
! the same algorithm. This module includes support for that option as well.
! For the implcit treatment, we require the computation of the response matrix.
! This is done in response_matrix.fpp 
!
! Mathematics
! -----------
! This main purpose of this module is to evolve the parallel streaming term:
!     v_{th,s} v_parallel b . ∇z ( ∂g_{k,s} / ∂z + Z_s/T_s ∂(J_0 ϕ_k) / ∂z exp(-v*2_s))
!
! There is also an option within this module to the magnetic drifts and drive terms:
!     - i omega_{d,k,s} (g_{k,s} + Z_s/T_s J_0 ϕ_k exp(-v²) ) - i omega_{*,k,s} J_0 ϕ_k
!
! The main parallel streaming algorithm is discussed in [2019 - Barnes].
!
! Variables and routines
! ----------------------
!   advance_implicit_terms : Main routine to advance the gyrokinetic equation implicitly
!   update_pdf             : Updates the distribution function for each velocity-space point
!   get_gke_rhs            : Calculates the right-hand side of the GK equation
!   sweep_g_zext           : Sweeps over the extended zed domain to solve for the pdf
!   sweep_zed_zonal        : Special sweep for zonal (ky=0) modes
!   invert_parstream_response : Solves for fields using the response matrix
!
!###############################################################################
module gk_implicit_terms

   ! Load debug flags
   use debug_flags, only: debug => implicit_solve_debug
  
   implicit none

   ! Public routines
   public :: sweep_zed_zonal
   public :: advance_implicit_terms
   public :: get_gke_rhs
   public :: sweep_g_zext
   public :: split_implicit_increment

   private

   ! Term selectors for the diagnostic split of the implicit step
   ! (split_implicit_increment). The solver never passes them.
   integer, parameter :: part_center = 1, part_stream = 2, part_drift = 3, part_drive = 4

   ! Work arrays of get_gke_rhs, sweep_g_zext and the routines they call, which are called for every chain of the
   ! extended z-grid; allocated by get_chain_work_arrays at the length of the longest chain, so that they are
   ! not allocated and freed for every chain
   complex, dimension(:), allocatable :: work_rhs_fields, work_scratch2, work_dpdf_dz, work_field, work_gyro_field
   complex, dimension(:), allocatable :: work_wdrift_ext, work_pdf_cf
   integer, dimension(:), allocatable :: work_iz_from_izext, work_ikx_from_izext, work_iz_ext

contains

   !****************************************************************************
   !      ADVANCE THE GYROKINETIC EQUATION IMPLICITLY IN TIME                  !
   !****************************************************************************
   ! Advances the parallel streaming term (and optionally magnetic drifts and drive)
   ! using an implicit time-stepping scheme. Handles both fluxtube and full flux
   ! surface (FFS) geometries, using a response matrix approach.
   !****************************************************************************
   subroutine advance_implicit_terms(g, phi, apar, bpar)

      use mp, only: proc0
      use job_manage, only: time_message
      use timers, only: time_implicit_advance
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: iv_idx, imu_idx, is_idx
      use arrays_distribution_function, only: g1, g2
      use grids_extended_zgrid, only: map_to_extended_zgrid, map_from_extended_zgrid
      use grids_extended_zgrid, only: nzext
      use grids_species, only: has_electron_species
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx
      use parameters_physics, only: include_apar, include_bpar
      use parameters_numerical, only: use_deltaphi_for_response_matrix
      use parameters_numerical, only: tupwnd_m => time_upwind_minus
      use parameters_numerical, only: tupwnd_p => time_upwind_plus
      use parameters_numerical, only: driftkinetic_implicit
      use parameters_numerical, only: nitt
      use calculations_gyro_averages, only: gyro_average
      use field_equations, only: advance_fields
      use field_equations_fullfluxsurface, only: get_fields_source
      use field_equations, only: fields_updated
      use gk_ffs_solve, only: get_source_ffs_itteration, get_drifts_ffs_itteration
      
      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar

      complex, dimension(:, :, :, :), allocatable :: phi_old, apar_old, bpar_old
      complex, dimension(:, :, :, :), allocatable :: phi_source, apar_source, bpar_source

      ! Arrays only used for FFS - will split off 
      complex, dimension(:, :, :, :, :), allocatable :: phi_source_ffs
      complex, dimension(:, :, :, :), allocatable :: fields_source_ffs
      complex, dimension(:, :, :, :, :), allocatable :: drifts_source_ffs

      character(5) :: dist_choice
      integer :: nz_ext
      integer :: itt
      logical :: modify
      
      !-------------------------------------------------------------------------

      if (debug) write (*, *) 'implicit_solve::advance_implicit_terms'
      ! Start timer 
      if (proc0) call time_message(.false., time_implicit_advance(:, 1), ' Implicit time advance')

      ! =====================================================================
      ! Allocate arrays that act as source terms for the RHS of the equation
      allocate (phi_old(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (phi_source(naky, nakx, -nzgrid:nzgrid, ntubes))
      if (include_apar) allocate (apar_source(naky, nakx, -nzgrid:nzgrid, ntubes))
      if (include_bpar) allocate (bpar_source(naky, nakx, -nzgrid:nzgrid, ntubes))
      !-------------------------------------------------------------------------
      !                        Full Flux Surface simulation
      !-------------------------------------------------------------------------
      if(driftkinetic_implicit) then 
         if (.not. allocated(phi_source_ffs)) allocate (phi_source_ffs(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
         phi_source_ffs = 0.0
         if (.not. allocated(fields_source_ffs)) allocate (fields_source_ffs(naky, nakx, -nzgrid:nzgrid, ntubes))
         fields_source_ffs = 0.0
         if (.not. allocated(drifts_source_ffs)) allocate (drifts_source_ffs(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
         drifts_source_ffs = 0.0
      end if
      !-------------------------------------------------------------------------
      !                        Electromagnetic
      !-------------------------------------------------------------------------
      if (include_apar) allocate (apar_old(naky, nakx, -nzgrid:nzgrid, ntubes))
      if (include_bpar) allocate (bpar_old(naky, nakx, -nzgrid:nzgrid, ntubes))

      ! =====================================================================
      ! Save the incoming pdf and fields, as they will be needed later
      phi_old = phi
      if (include_apar) apar_old = apar
      if (include_bpar) bpar_old = bpar

      ! dist_choice indicates whether the non-Boltzmann part of the pdf (h) is evolved
      ! in parallel streaming or if the guiding center distribution (g = <f>) is evolved
      dist_choice = 'g'
      
      ! Store g_n from pervious time step 
      g1 = g
      g2 = g

      ! =====================================================================
      ! Advance fields and save phi as phi_old
      call advance_fields(g2, phi, apar, bpar, dist=trim(dist_choice))
      phi_old = phi

      ! ========================================================================
      ! If using delphi formulation for response matrix, then phi = phi^n replaces
      ! phi^{n+1} in the inhomogeneous GKE; else set phi_{n+1} to zero in inhomogeneous equation
      ! NB: for FFS phi_source = 0.0 for inhomogeneous step - this is always set below
      ! for fluxtube this ordering doesn't matter
      if (use_deltaphi_for_response_matrix) then
         phi_source = phi
         if (include_bpar) bpar_source = bpar
      else
         phi_source = tupwnd_m * phi
         if (include_bpar) bpar_source = tupwnd_m * bpar
      end if

      ! ========================================================================
      itt = 1
      do while (itt <= nitt)
         ! save the incoming pdf and phi, as they will be needed later
         ! this will become g^{n+1, i} -- the g from the previous iteration  
         !----------------------------------------------------------------------
         !                      Full Flux Surface simulation
         !----------------------------------------------------------------------
         if (driftkinetic_implicit .and. (itt .NE. 1)) then
            call advance_fields(g2, phi, apar, bpar, dist=trim(dist_choice))
            phi_old = phi
         end if 
         !----------------------------------------------------------------------
         !                             Electromagnetic
         !----------------------------------------------------------------------
         if (include_apar) then
            ! when solving for the 'inhomogeneous' piece of the pdf,
            ! use part of apar weighted towards previous time level
            apar_source = tupwnd_m * apar
            ! set apar=0, as in update_pdf it is used as the contribution from
            ! apar^{n+1}, which should not be part of the 'inhomogeneous' GKE eqn
            apar = 0.0
         end if

         ! =====================================================================
         ! if using delphi formulation for response matrix, then phi = phi^n replaces
         ! phi^{n+1} in the inhomogeneous GKE; else set phi_{n+1} to zero in inhomogeneous equation
         ! solve for the 'inhomogeneous' piece of the pdf
         !----------------------------------------------------------------------
         !                      Full Flux Surface simulation
         !----------------------------------------------------------------------
         if (driftkinetic_implicit) then
            ! Full flux routine:
            call get_source_ffs_itteration (phi_old, g2, phi_source_ffs)
            ! call get_drifts_ffs_itteration (phi_old, g2, drifts_source_ffs)
            ! phi_source_ffs = phi_source_ffs + drifts_source_ffs
            phi_source = 0.0
            ! set the g on the RHS to be g from the previous time step  
            ! FFS will have a RHS source term
            ! modify being passes in will make sure that this source is included
            modify = .true.
            call update_pdf(modify)
         !----------------------------------------------------------------------
         !                             Flux Tube simulation
         !----------------------------------------------------------------------
         else
            call update_pdf
         end if

         ! =====================================================================
         ! We now have g_{inh}^{n+1, i+1} stored in g
         ! calculate associated fields (phi_{inh}^{n+1, i+1})
         fields_updated = .false. 
         !----------------------------------------------------------------------
         !                      Full Flux Surface simulation
         !----------------------------------------------------------------------
         if (driftkinetic_implicit) then
            ! For FFS we want to re-solve for bar{phi}
            ! NB the 'g' here is g_inh^{n+1, i+1}
            call advance_fields(g, phi, apar, bpar, dist=trim(dist_choice), implicit_solve=.true.) 
            ! g2 = g^{n+1, i}
            ! phi_old = phi^{n+1, i} 
            call get_fields_source(g2, phi_old, fields_source_ffs) 
            phi = phi + fields_source_ffs
         !----------------------------------------------------------------------
         !                         Flux Tube simulation
         !----------------------------------------------------------------------
         else
            call advance_fields(g, phi, apar, bpar, dist=trim(dist_choice)) 
         end if

         ! =====================================================================
         ! Solve response_matrix*(phi^{n+1}-phi^{n*}) = phi_{inh}^{n+1}-phi^{n*}
         ! phi = phi_{inh}^{n+1}-phi^{n*} is input and overwritten by phi = phi^{n+1}-i^{n*}
         !----------------------------------------------------------------------
         if (use_deltaphi_for_response_matrix) phi = phi - phi_old
         if (use_deltaphi_for_response_matrix .and. include_bpar) bpar = bpar - bpar_old
         if (proc0) call time_message(.false., time_implicit_advance(:, 3), ' (back substitution)')
         ! For Drift kinetic implicit this is full phi^{n+1, i+1}
         call invert_parstream_response(phi, apar, bpar)
         if (proc0) call time_message(.false., time_implicit_advance(:, 3), ' (back substitution)')
         
         ! If using deltaphi formulation, must account for fact that phi = phi^{n+1}-phi^{n*}, but
         ! tupwnd_p should multiply phi^{n+1}
         if (use_deltaphi_for_response_matrix) phi = phi + phi_old
         if (use_deltaphi_for_response_matrix .and. include_bpar) bpar = bpar + bpar_old
         
         ! =====================================================================
         ! Get time-centered fields 
         if (driftkinetic_implicit) then
            !-------------------------------------------------------------------
            !                      Full Flux Surface simulation
            !-------------------------------------------------------------------
            phi_source = phi
         else
            !-------------------------------------------------------------------
            !                      Flux Tube simulation
            !-------------------------------------------------------------------
            phi_source = tupwnd_m * phi_old + tupwnd_p * phi

            !-------------------------------------------------------------------
            !                        Electromagnetic
            !-------------------------------------------------------------------
            if (include_apar) apar_source = tupwnd_m * apar_old + tupwnd_p * apar
            if (include_bpar) bpar_source = tupwnd_m * bpar_old + tupwnd_p * bpar
         end if

         ! =====================================================================
         ! Solve for the final, updated pdf now that we have phi^{n+1}.
         if (driftkinetic_implicit) then
            !-------------------------------------------------------------------
            !                      Full Flux Surface simulation
            !-------------------------------------------------------------------
            ! Pass in modify to include RHS source term
            ! solving for full g = g_{inh} + g_{hom} 
            modify = .true.
            call update_pdf(modify)
            g2 = g 
         else
            !-------------------------------------------------------------------
            !                      Flux Tube simulation
            !-------------------------------------------------------------------
            ! Flux tube routine:
            call update_pdf
         end if
         
         itt = itt + 1
      end do

      ! ========================================================================
      deallocate (phi_old, phi_source)
      if (include_apar) deallocate (apar_old, apar_source)
      if (include_bpar) deallocate (bpar_old, bpar_source)
      if(driftkinetic_implicit) deallocate (fields_source_ffs)
      if(driftkinetic_implicit) deallocate (phi_source_ffs, drifts_source_ffs)

      if (proc0) call time_message(.false., time_implicit_advance(:, 1), ' Stream advance')

   contains

      !*************************************************************************
      !   UPDATE THE DISTRIBUTION FUNCTION FOR EACH VELOCITY-SPACE POINT       !
      !*************************************************************************
      ! For each velocity-space grid point, the algorithm solves for the updated 
      ! distribution function by mapping to the extended zed domain, assembling the RHS,
      ! and sweeping in zed to obtain the new distribtion function.
      !*************************************************************************
      subroutine update_pdf(mod)

         use grids_extended_zgrid, only: neigen

         integer :: ie, it, iky, ivmu
         integer :: ulim, nz_ext_max
         complex, dimension(:), allocatable :: pdf1, pdf2
         complex, dimension(:), allocatable :: phiext, bparext
         complex, dimension(:), allocatable :: aparext, aparext_new, aparext_old
         complex, dimension(:), allocatable :: phiffsext

         logical, optional, intent(in) :: mod
         
         !-------------------------------------------------------------------------
          
         if (debug) write (*, *) 'implicit_solve::update_pdf'
         ! Start the timer for the pdf update
         if (proc0) call time_message(.false., time_implicit_advance(:, 2), ' (bidiagonal solve)')

         ! The scratch arrays are allocated once, at the length of the longest chain
         nz_ext_max = maxval(nzext)

         ! pdf1 and pdf2 will be scratch arrays needed to compute the pdf itself,
         ! as well as contributions to the GK equation
         allocate (pdf1(nz_ext_max), pdf2(nz_ext_max))
         ! phiext should contain the appropriate contribution to the time-centered phi;
         ! for the 'inhomogeneous' GKE, it should have time_upwind_minus * phi^{n};
         ! for the 'homogeneous' GKE, it should have time_upwind_plus * phi^{n+1};
         ! and for the full GKE, it should be the sum of these two
         allocate (phiext(nz_ext_max))
         ! bpar is treated like phi above MRH
         allocate (bparext(nz_ext_max)); bparext = 0.0
         ! If advancing apar, aparext should contain the appropriate contribution
         ! to the time-centered apar;
         ! for the 'inhomogeneous' GKE, it should have time_upwind_minus * apar^{n};
         ! for the 'homogeneous' GKE, it should have time_upwind_plus * apar^{n+1};
         ! and for the full GKE, it should be the sum of these two
         allocate (aparext(nz_ext_max)); aparext = 0.0
         ! If advancing apar, aparext_new should be zero if advancing the 'inhomogeneous'
         ! piece of g or apar^{n+1} otherwise
         allocate (aparext_new(nz_ext_max)); aparext_new = 0.0
         ! If advancing apar, aparext_old will contain the apar originally passed into
         ! the implicit time advance; needed to convert from g^{n} to gbar^{n}
         allocate (aparext_old(nz_ext_max)); aparext_old = 0.0
         if (present(mod)) allocate (phiffsext(nz_ext_max))
         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            ! Solve for the pdf, given the sources for phi and the pdf on the RHS of the GK equation
            ! we do this on set of connected zed segments at a time
            do iky = 1, naky
               do it = 1, ntubes
                  do ie = 1, neigen(iky)
                     ! nz_ext is the number of grid points in the extended zed domain
                     nz_ext = nzext(ie, iky)
                     ! Map the incoming pdf 'g1' onto the extended zed domain and call it 'pdf1'
                     call map_to_extended_zgrid(it, ie, iky, g1(iky, :, :, :, ivmu), pdf1(:nz_ext), ulim)
                     ! Map the incoming potential 'phi_source' onto the extended zed domain and call it 'phiext'
                     call map_to_extended_zgrid(it, ie, iky, phi_source(iky, :, :, :), phiext(:nz_ext), ulim)
                     ! Map incoming parallel magnetic vector potetial 'apar_sosurce' onto
                     ! extended zed domain and call 'aparext'
                     if (include_apar) then
                        call map_to_extended_zgrid(it, ie, iky, apar_source(iky, :, :, :), aparext(:nz_ext), ulim)
                        call map_to_extended_zgrid(it, ie, iky, apar(iky, :, :, :), aparext_new(:nz_ext), ulim)
                        call map_to_extended_zgrid(it, ie, iky, apar_old(iky, :, :, :), aparext_old(:nz_ext), ulim)
                     end if
                     ! map incoming bpar 'bpar_source' onto the extended zed domain and call it 'bparext'
                     if (include_bpar) call map_to_extended_zgrid(it, ie, iky, bpar_source(iky, :, :, :), bparext(:nz_ext), ulim) 
                     if (present(mod)) then
                        ! For implicit FFS - Need to map the incoming source term on the RHS
                        ! (i.e. the piece that is treated explicitly)
                        call map_to_extended_zgrid(it, ie, iky, phi_source_ffs(iky, :, :, :, ivmu), phiffsext(:nz_ext), ulim)
                        call get_gke_rhs(ivmu, iky, ie, pdf1(:nz_ext), phiext(:nz_ext), aparext(:nz_ext), aparext_new(:nz_ext), aparext_old(:nz_ext), bparext(:nz_ext), pdf2(:nz_ext), phiffsext(:nz_ext))
                     else
                        ! calculate the RHS of the GK equation (using pdf1 and phi_source as the
                        ! pdf and potential, respectively) and store it in pdf2
                        call get_gke_rhs(ivmu, iky, ie, pdf1(:nz_ext), phiext(:nz_ext), aparext(:nz_ext), aparext_new(:nz_ext), aparext_old(:nz_ext), bparext(:nz_ext), pdf2(:nz_ext))
                     end if
                     ! Given the RHS of the GK equation (pdf2), solve for the pdf at the
                     ! new time level by sweeping in zed on the extended domain;
                     ! the rhs is input as 'pdf2' and over-written with the updated solution for the pdf
                     call sweep_g_zext(iky, ie, it, ivmu, pdf2(:nz_ext))
                     ! Map the pdf 'pdf2' from the extended zed domain
                     ! to the standard zed domain; the mapped pdf is called 'g'
                     call map_from_extended_zgrid(it, ie, iky, pdf2(:nz_ext), g(iky, :, :, :, ivmu))
                  end do
               end do
            end do
         end do
         deallocate (pdf1, pdf2, phiext, aparext, aparext_new, aparext_old, bparext)
         if (present(mod)) deallocate (phiffsext)

         ! Stop the timer for the pdf update
         if (proc0) call time_message(.false., time_implicit_advance(:, 2), ' (bidiagonal solve)')

      end subroutine update_pdf

   end subroutine advance_implicit_terms

   !****************************************************************************
   !          CALCULATE THE RIGHT-HAND SIDE OF THE GK EQUATION                 !
   !****************************************************************************
   ! get_gke_rhs calculates the RHS of the GK equation.
   ! as the response matrix approach requires separate solution of the 'inhomogeneous' 
   ! GKE, the homogeneous GKE (to obtain the response matrix itself),
   ! and the full GKE, which RHS is obtained depends on the input values
   ! for 'pdf', 'phi', 'apar', 'aparnew' and 'aparold'
   !
   ! This routine assembles the right-hand side of the gyrokinetic equation for a given
   ! velocity-space point and extended zed segment, including contributions
   ! from fields and the distribution function.
   !****************************************************************************
   subroutine get_gke_rhs(ivmu, iky, ie, pdf, phi, apar, aparnew, aparold, bpar, rhs, phi_ffs)

      implicit none

      integer, intent(in) :: ivmu, iky, ie
      complex, dimension(:), intent(in) :: pdf
      complex, dimension(:), intent(in) :: phi, apar, aparnew, aparold, bpar
      complex, dimension(:), intent(out) :: rhs
      complex, dimension(:), optional, intent(in) :: phi_ffs

      integer :: nz_ext

      !-------------------------------------------------------------------------
      ! nz_ext is the number of grid points in this extended zed domain
      nz_ext = size(pdf)

      ! Allocate the work arrays if they are shorter than the chain
      call get_chain_work_arrays(nz_ext)

      ! work_rhs_fields will be the contribution to the GKE RHS from the given fields

      ! NB: rhs is used as a scratch array in get_contributions_from_fields
      ! so be careful not to move get_contributions_from_pdf before it, or rhs will be over-written
      call get_contributions_from_fields(phi, apar, aparnew, bpar, ivmu, iky, ie, rhs, work_rhs_fields(:nz_ext))

      if (present(phi_ffs)) then
         call get_contributions_from_pdf(pdf, aparold, ivmu, iky, ie, rhs, phi_ffs)
      else
         call get_contributions_from_pdf(pdf, aparold, ivmu, iky, ie, rhs) 
      end if

      ! Construct RHS of GK eqn
      rhs = rhs + work_rhs_fields(:nz_ext)

   end subroutine get_gke_rhs

   !****************************************************************************
   !                          RHS CONTRIBTUIONS FROM FIELDS
   !****************************************************************************
   ! get_contributions_from_fields takes as input the appropriately upwinded
   ! electrostatic potential phi and magnetic vector potential components apar
   ! and returns in rhs the sum of the source terms involvoing phi and apar
   ! that appear on the RHS of the GK equation
   !****************************************************************************
   subroutine get_contributions_from_fields(phi, apar, aparnew, bpar, ivmu, iky, ie, scratch, rhs)

      use parameters_physics, only: include_apar, include_bpar
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext

      implicit none

      complex, dimension(:), intent(in) :: phi, apar, aparnew, bpar
      integer, intent(in) :: ivmu, iky, ie
      complex, dimension(:), intent(out) :: scratch, rhs

      integer :: nz_ext

      !-------------------------------------------------------------------------

      ! nz_ext is the number of grid points in the extended zed domain
      nz_ext = size(phi)

      
      ! Determine the mapping from the extended domain zed index (izext) to the
      ! zed and kx domain indices (iz, ikx)
      ! Many arrays are defined locally with 'iz' and 'ikx' as separate indices,
      ! while the extended z-domain combines them into a single 'super-index'.
      ! This step allows us to map between those two representations.
      call map_to_iz_ikx_from_izext(iky, ie, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext))

      ! Calculate the contributions to the RHS of the GKE due to source terms proportional to phi
      call get_contributions_from_phi(phi, ivmu, iky, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext), scratch, rhs)
      ! If advancing apar, get its contribution to the RHS of the GKE and add to phi contribution
      if (include_apar) then
         call get_contributions_from_apar(apar, aparnew, ivmu, iky, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext), scratch, rhs)
      end if
      ! If advancing bpar, get its contribution to the RHS of the GKE and add to phi contribution
      if (include_bpar) then 
         call get_contributions_from_bpar(bpar, ivmu, iky, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext), scratch, rhs)
      end if


   end subroutine get_contributions_from_fields

   !****************************************************************************
   !                          RHS CONTRIBTUIONS FROM PHI
   !****************************************************************************
   ! get_contributions_from_phi takes as input the appropriately averaged
   ! electrostatic potential phi and returns in rhs the sum of the source terms
   ! involving phi that appear on the RHS of the GK equation when g is the pdf
   !****************************************************************************
   subroutine get_contributions_from_phi(phi, ivmu, iky, iz_from_izext, ikx_from_izext, scratch, rhs, part)

      use grids_time, only: code_dt
      use grids_species, only: spec
      use grids_z, only: nzgrid
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac, maxwell_mu_avg
      use grids_velocity, only: vpa
      use parameters_numerical, only: driftkinetic_implicit
      use parameters_numerical, only: drifts_implicit
      use parallelisation_layouts, only: vmu_lo, iv_idx, imu_idx, is_idx
      use neoclassical_terms, only: include_neoclassical_terms
      use neoclassical_terms, only: dfneo_dvpa

      implicit none

      complex, dimension(:), intent(in) :: phi
      integer, intent(in) :: ivmu, iky
      integer, dimension(:), intent(in) :: iz_from_izext, ikx_from_izext
      complex, dimension(:), intent(out) :: scratch, rhs
      ! Optional term selector (part_stream, part_drift or part_drive) for the
      ! diagnostic split; absent means all terms, as used by the solver.
      integer, intent(in), optional :: part

      real, dimension(-nzgrid:nzgrid) :: z_scratch
      integer :: ia, iz, iv, imu, is
      integer :: nz_ext
      integer :: phi_part

      !-------------------------------------------------------------------------

      phi_part = 0
      if (present(part)) phi_part = part

      ia = 1
      iv = iv_idx(vmu_lo, ivmu)
      imu = imu_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      ! nz_ext is the number of grid points in the extended zed domain
      nz_ext = size(phi)


      ! Set scratch to be phi or <phi>= J_0*phi depending on whether parallel streaming is
      ! implicit or only implicit in the kperp = 0 (drift kinetic) piece
      if (driftkinetic_implicit) then
         scratch = phi
      else
         ! get <phi> = J_0*phi
         call gyro_average_zext(iky, ivmu, ikx_from_izext, iz_from_izext, phi, scratch)
      end if

      select case (phi_part)
      case (0)
         call add_streaming_contribution_phi
         if (drifts_implicit) call add_drifts_contribution_phi
      case (part_stream)
         call add_streaming_contribution_phi
      case (part_drift, part_drive)
         rhs = 0.
         if (drifts_implicit) call add_drifts_contribution_phi
      case default
         rhs = 0.
      end select


   contains

      !*************************************************************************
      !                       RHS CONTRIBTUIONS FROM PHI STREAMING
      !*************************************************************************
      ! Need to add a RHS source from the phi component of parallel streaming. 
      ! This is:
      !         - Z/T * vth * vpa * (b . grad z) * F_0 * J_0 * phi
      ! Note that the appropriate upwinding factor is added in the main 
      ! advance_implicit_terms routine, as this subroutine is used for both the
      ! 'explicit' and 'implicit' contributions to the equation.
      !*************************************************************************
      subroutine add_streaming_contribution_phi

         use grids_extended_zgrid, only: fill_zext_ghost_zones
         use gk_parallel_streaming, only: get_zed_derivative_extended_domain
         use gk_parallel_streaming, only: center_zed
         use gk_parallel_streaming, only: b_dot_gradz_centeredinz, stream_sign
         use parameters_numerical, only: driftkinetic_implicit

         integer :: izext
         complex :: scratch_left, scratch_right

         !----------------------------------------------------------------------

         ! Fill the ghost zones beyond ends of extended zed domain for <phi>
         ! and store values in scratch_left and scratch_right
         call fill_zext_ghost_zones(iky, scratch, scratch_left, scratch_right)

         ! Obtain the zed derivative of <phi> (stored in scratch) and store in rhs
         call get_zed_derivative_extended_domain(iv, scratch, scratch_left, scratch_right, rhs)

         ! Center the Maxwellian factor in mu and store in dummy variable z_scratch
         if(driftkinetic_implicit) then
            z_scratch = maxwell_mu_avg(ia, :, imu, is)
            call center_zed(iv, z_scratch, -nzgrid)
         else
            z_scratch = maxwell_mu(ia, :, imu, is)
            call center_zed(iv, z_scratch, -nzgrid)
         end if

         ! Multiply by Maxwellian factor
         do izext = 1, nz_ext
            rhs(izext) = rhs(izext) * z_scratch(iz_from_izext(izext))
         end do         

         ! NB: could do this once at beginning of simulation to speed things up
         ! this is vpa*Z/T*exp(-vpa^2)
         z_scratch = vpa(iv) * spec(is)%zt * maxwell_vpa(iv, is) * maxwell_fac(is)
         ! If including neoclassical correction to equilibrium distribution function
         ! then must also account for -vpa*dF_neo/dvpa*Z/T
         ! CHECK TO ENSURE THAT DFNEO_DVPA EXCLUDES EXP(-MU*B/T) FACTOR !!
         if (include_neoclassical_terms) then
            do iz = -nzgrid, nzgrid
               z_scratch(iz) = z_scratch(iz) - 0.5 * dfneo_dvpa(ia, iz, ivmu) * spec(is)%zt
            end do
            call center_zed(iv, z_scratch, -nzgrid)
         end if

         ! Make sure to use the correctly centered (b . grad z) pre-factor 
         ! This will depend on the sign of vpa
         ! Note that stream_sign = -1 corresponds to positive advection velocity
         if (stream_sign(iv) > 0) then
            z_scratch = z_scratch * b_dot_gradz_centeredinz(:, -1) * code_dt * spec(is)%stm_psi0
         else
            z_scratch = z_scratch * b_dot_gradz_centeredinz(:, 1) * code_dt * spec(is)%stm_psi0
         end if

         ! Add -(b . grad z)*F_0*J_0*phi term to the RHS of the GK equaiton
         ! NB: the upwinding factor is added in the main advance_implicit_terms routine
         do izext = 1, nz_ext
            rhs(izext) = -z_scratch(iz_from_izext(izext)) * rhs(izext)
         end do

      end subroutine add_streaming_contribution_phi

      !*************************************************************************
      !                       RHS CONTRIBTUIONS FROM PHI DRIFTS
      !*************************************************************************
      ! If treating the drifts implicitly, then we also need to add a RHS source 
      ! contribtion from these. This is done here for the phi contibutions.
      ! This is: 
      !         i * (k . omega_d + k_y * omega_* ) J_0 * phi 
      !*************************************************************************
      subroutine add_drifts_contribution_phi
         
         use constants, only: zi
         use grids_kxky, only: aky, akx, kx_shift
         use arrays, only: wstar, wdriftx_phi, wdrifty_phi
         use gk_parallel_streaming, only: center_zed
         use grids_extended_zgrid, only: periodic

         integer :: izext, iz, ikx

         !----------------------------------------------------------------------
       
         if (debug) write (*, *) 'implicit_solve::add_drifts_contribution_phi'

         ! 'scratch' starts out as the gyro-average of phi, evaluated at zed grid points
         select case (phi_part)
         case (part_drift)
            ! Diagnostic split: the magnetic-drift coefficients only
            do izext = 1, nz_ext
               ikx = ikx_from_izext(izext)
               iz = iz_from_izext(izext)
               scratch(izext) = zi * scratch(izext) * ((akx(ikx) + kx_shift(iky, iz)) * wdriftx_phi(ia, iz, ivmu) &
                              + aky(iky) * wdrifty_phi(ia, iz, ivmu))
            end do
         case (part_drive)
            ! Diagnostic split: the drive (wstar) coefficient only
            do izext = 1, nz_ext
               iz = iz_from_izext(izext)
               scratch(izext) = zi * scratch(izext) * aky(iky) * wstar(ia, iz, ivmu)
            end do
         case default
            do izext = 1, nz_ext
               ikx = ikx_from_izext(izext)
               iz = iz_from_izext(izext)
               scratch(izext) = zi * scratch(izext) * ((akx(ikx) + kx_shift(iky, iz)) * wdriftx_phi(ia, iz, ivmu) &
                              + aky(iky) * (wdrifty_phi(ia, iz, ivmu) + wstar(ia, iz, ivmu)))
            end do
         end select
         call center_zed(iv, scratch, 1, periodic(iky))

         rhs = rhs + scratch

      end subroutine add_drifts_contribution_phi

   end subroutine get_contributions_from_phi

   !****************************************************************************
   !                          RHS CONTRIBTUIONS FROM BPAR
   !****************************************************************************
   ! get_contributions_from_bpar takes as input the appropriately averaged
   ! electrostatic potential bpar and returns in rhs the sum of the source terms
   ! involving bpar that appear on the RHS of the GK equation when g is the pdf
   !****************************************************************************
   subroutine get_contributions_from_bpar(bpar, ivmu, iky, iz_from_izext, ikx_from_izext, scratch, rhs)

      use grids_time, only: code_dt
      use grids_species, only: spec
      use grids_z, only: nzgrid
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
      use grids_velocity, only: vpa, mu
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext
      use parameters_numerical, only: driftkinetic_implicit
      use parameters_numerical, only: drifts_implicit
      use parallelisation_layouts, only: vmu_lo, iv_idx, imu_idx, is_idx
      use neoclassical_terms, only: include_neoclassical_terms
      use neoclassical_terms, only: dfneo_dvpa

      implicit none

      complex, dimension(:), intent(in) :: bpar
      integer, dimension(:), intent(in) :: iz_from_izext, ikx_from_izext
      integer, intent(in) :: ivmu, iky

      complex, dimension(:), intent(out) :: scratch, rhs
      
      real, dimension(-nzgrid:nzgrid) :: z_scratch
      integer :: ia, iz, iv, imu, is
      integer :: nz_ext

      !-------------------------------------------------------------------------

      ia = 1
      iv = iv_idx(vmu_lo, ivmu)
      imu = imu_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      ! nz_ext is the number of grid points in the extended zed domain
      nz_ext = size(bpar)
      

      ! Set scratch to be bpar or <bpar> depending on whether parallel streaming is
      ! Implicit or only implicit in the kperp = 0 (drift kinetic) piece
      if (driftkinetic_implicit) then
         scratch = bpar
      else
         call gyro_average_j1_zext(iky, ivmu, ikx_from_izext, iz_from_izext, bpar, scratch)
      end if
      
      call add_streaming_contribution_bpar
      if (drifts_implicit) call add_drifts_contribution_bpar


   contains

      !*************************************************************************
      !                       RHS CONTRIBTUIONS FROM BPAR STREAMING
      !*************************************************************************
      ! If we are including electromagnetic effects with bpar then we need to 
      ! add a RHS source from the bpar component of parallel streaming. 
      ! This is:
      !       - vth * vpa * (b . grad z) * F_0 * 4 * mu * (J_1/a) * bpar
      ! NB: (J_1/a) =! J_1 
      !
      ! Note that the appropriate upwinding factor is added in the main 
      ! advance_implicit_terms routine, as this subroutine is used for both the
      ! 'explicit' and 'implicit' contributions to the equation.
      !*************************************************************************
      subroutine add_streaming_contribution_bpar

         use grids_extended_zgrid, only: fill_zext_ghost_zones
         use gk_parallel_streaming, only: get_zed_derivative_extended_domain
         use gk_parallel_streaming, only: center_zed
         use gk_parallel_streaming, only: b_dot_gradz_centeredinz, stream_sign

         integer :: izext
         complex :: scratch_left, scratch_right

         !----------------------------------------------------------------------
       
         if (debug) write (*, *) 'implicit_solve::add_streaming_contribution_bpar'

         ! Fill ghost zones beyond ends of extended zed domain for <bpar>
         ! and store values in scratch_left and scratch_right
         call fill_zext_ghost_zones(iky, scratch, scratch_left, scratch_right)

         ! Obtain the zed derivative of <bpar> (stored in scratch) and store in work_scratch2
         call get_zed_derivative_extended_domain(iv, scratch, scratch_left, scratch_right, work_scratch2(:nz_ext))

         ! Center Maxwellian factor in mu and store in dummy variable z_scratch
         z_scratch = maxwell_mu(ia, :, imu, is)
         call center_zed(iv, z_scratch, -nzgrid)
         ! multiply by Maxwellian factor
         do izext = 1, nz_ext
            work_scratch2(izext) = work_scratch2(izext) * z_scratch(iz_from_izext(izext))
         end do

         ! NB: could do this once at beginning of simulation to speed things up
         ! this is vpa*Z/T*exp(-vpa^2)
         z_scratch = vpa(iv) * 4. * mu(imu) * maxwell_vpa(iv, is) * maxwell_fac(is)
         ! If including neoclassical correction to equilibrium distribution function
         ! then must also account for -vpa*dF_neo/dvpa*4*mu
         ! CHECK TO ENSURE THAT DFNEO_DVPA EXCLUDES EXP(-MU*B/T) FACTOR !!
         if (include_neoclassical_terms) then
            do iz = -nzgrid, nzgrid
               z_scratch(iz) = z_scratch(iz) - 0.5 * dfneo_dvpa(ia, iz, ivmu) * 4. * mu(imu)
            end do
            call center_zed(iv, z_scratch, -nzgrid)
         end if

         if (stream_sign(iv) > 0) then
            z_scratch = z_scratch * b_dot_gradz_centeredinz(:, -1) * code_dt * spec(is)%stm_psi0
         else
            z_scratch = z_scratch * b_dot_gradz_centeredinz(:, 1) * code_dt * spec(is)%stm_psi0
         end if

         do izext = 1, nz_ext
            work_scratch2(izext) = -z_scratch(iz_from_izext(izext)) * work_scratch2(izext)
         end do
         ! add work_scratch2 to rhs
         rhs = rhs + work_scratch2(:nz_ext)
      end subroutine add_streaming_contribution_bpar

      !*************************************************************************
      !                     RHS CONTRIBTUIONS FROM BPAR DRIFTS
      !*************************************************************************
      ! If we are including electromagnetic effects with bpar, and if the drifts
      ! are being treated implicitly, then we also need to add a RHS source 
      ! contribtion from these. This is done here for the phi contibutions.
      ! This is:
      !       i * (k . omega_d + T/Z * k_y * 4 * mu * omega_* ) * (J_1/a) * bpar 
      ! NB: (J_1/a) =! J_1 
      !
      ! Note that the factors of T/Z * k_y * 4 * mu are already included in the
      ! definitions of wdriftx_bpar and wdrifty_bpar
      !*************************************************************************
      subroutine add_drifts_contribution_bpar

         use constants, only: zi
         use grids_kxky, only: aky, akx, kx_shift
         use arrays, only: wstar, wdriftx_bpar, wdrifty_bpar
         use gk_parallel_streaming, only: center_zed
         use grids_extended_zgrid, only: periodic

         integer :: izext, iz, ikx
         real :: constant_factor 

         !----------------------------------------------------------------------
       
         if (debug) write (*, *) 'implicit_solve::add_drifts_contribution_bpar'
         
         ! 'scratch' starts out as the gyro-average of bpar, evaluated at zed grid points
         constant_factor = 4. * mu(imu) * spec(is)%tz
         do izext = 1, nz_ext
            ikx = ikx_from_izext(izext)
            iz = iz_from_izext(izext)
            scratch(izext) = zi * scratch(izext) * ((akx(ikx) + kx_shift(iky, iz)) * wdriftx_bpar(ia, iz, ivmu) &
                             + aky(iky) * (wdrifty_bpar(ia, iz, ivmu) + constant_factor * wstar(ia, iz, ivmu)))
         end do
         call center_zed(iv, scratch, 1, periodic(iky))

         rhs = rhs + scratch

      end subroutine add_drifts_contribution_bpar

   end subroutine get_contributions_from_bpar

   !****************************************************************************
   !                          RHS CONTRIBTUIONS FROM APAR
   !****************************************************************************
   ! get_contributions_from_apar takes as input the appropriately averaged
   ! parallel component of the vector potential, apar, and returns in rhs 
   ! the sum of the source terms involving apar that appear on the RHS of 
   ! the GK equation when g is the distribution function.
   !****************************************************************************
   subroutine get_contributions_from_apar(apar, aparnew, ivmu, iky, iz_from_izext, ikx_from_izext, scratch, rhs)

      use parameters_numerical, only: driftkinetic_implicit, drifts_implicit
      use parallelisation_layouts, only: vmu_lo, iv_idx, imu_idx, is_idx

      implicit none

      complex, dimension(:), intent(in) :: apar, aparnew
      integer, intent(in) :: ivmu, iky
      integer, dimension(:), intent(in) :: iz_from_izext, ikx_from_izext
      complex, dimension(:), intent(out) :: scratch
      complex, dimension(:), intent(in out) :: rhs

      integer :: ia, iv, imu, is
      integer :: nz_ext

      !-------------------------------------------------------------------------
      
      ia = 1
      iv = iv_idx(vmu_lo, ivmu)
      imu = imu_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      ! nz_ext is number of grid points in extended zed domain
      nz_ext = size(scratch)

      ! set scratch to be apar or <apar> depending on whether parallel streaming is
      ! implicit or only implicit in the kperp = 0 (drift kinetic) piece
      if (driftkinetic_implicit) then
         scratch = apar
         work_scratch2(:nz_ext) = aparnew
      else
         call gyro_average_zext(iky, ivmu, ikx_from_izext, iz_from_izext, apar, scratch)
         call gyro_average_zext(iky, ivmu, ikx_from_izext, iz_from_izext, aparnew, work_scratch2(:nz_ext))
      end if

      call add_gbar_to_g_contribution_apar(work_scratch2(:nz_ext), iky, ia, iv, imu, is, nz_ext, iz_from_izext, rhs)
      if (drifts_implicit) call add_drifts_contribution_apar(scratch, iky, ia, ivmu, iv, is, nz_ext, iz_from_izext, rhs)

   end subroutine get_contributions_from_apar

   !****************************************************************************
   !                      RHS CONTRIBTUIONS FROM APAR STREAMING
   !****************************************************************************
   ! If we are including electromagnetic effects with apar then we need to 
   ! add the contributions to the GKE RHS that comes from switching from
   ! gbar^{n+1} = g^{n+1} + (Ze/T)*(vpa/c)*<Apar^{n+1}>*F0 to g^{n+1} = <f^{n+1}>
   ! in the time derivative;
   ! as it involves apar^{n+1}, it should not be present in the solution of the
   ! 'inhomogeneous' GKE; this should have been accounted for by passing in
   ! aparnew=0 so that scratch2 will be zero below
   !****************************************************************************
   subroutine add_gbar_to_g_contribution_apar(scratch2, iky, ia, iv, imu, is, nz_ext, iz_from_izext, rhs)

      use grids_velocity, only: vpa, maxwell_vpa, maxwell_mu, maxwell_fac
      use grids_species, only: spec
      use grids_extended_zgrid, only: periodic
      use gk_parallel_streaming, only: center_zed

      implicit none

      complex, dimension(:), intent(in out) :: scratch2
      integer, intent(in) :: iky, ia, iv, imu, is, nz_ext
      integer, dimension(:), intent(in) :: iz_from_izext
      complex, dimension(:), intent(in out) :: rhs

      integer :: izext, iz
      real :: constant_factor

      !-------------------------------------------------------------------------
       
      if (debug) write (*, *) 'implicit_solve::add_gbar_to_g_contribution_apar'

      ! Avoid repeated multiplication in below izext loop
      constant_factor = -2.0 * spec(is)%zt_psi0 * spec(is)%stm_psi0 * vpa(iv)

      ! Incoming 'scratch2' is <apar^{n+1}>
      do izext = 1, nz_ext
         iz = iz_from_izext(izext)
         scratch2(izext) = constant_factor * scratch2(izext)
      end do

      ! The source term contains a Maxwellian factor
      do izext = 1, nz_ext
         iz = iz_from_izext(izext)
         scratch2(izext) = scratch2(izext) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is) * maxwell_fac(is)
      end do

      call center_zed(iv, scratch2, 1, periodic(iky))
      rhs = rhs + scratch2

   end subroutine add_gbar_to_g_contribution_apar

   !*************************************************************************
   !                     RHS CONTRIBTUIONS FROM APAR DRIFTS
   !*************************************************************************
   ! If we are including electromagnetic effects with bpar, and if the drifts
   ! are being treated implicitly, then we also need to add a RHS source 
   ! contribtion from these. This is done here for the phi contibutions.
   ! This is:
   !         - 2 * i * vth * vpa * k_y * omega_* * J_0 * apar
   !*************************************************************************
   subroutine add_drifts_contribution_apar(scratch, iky, ia, ivmu, iv, is, nz_ext, iz_from_izext, rhs)

      use constants, only: zi
      use grids_species, only: spec
      use grids_kxky, only: aky
      use arrays, only: wstar
      use gk_parallel_streaming, only: center_zed
      use grids_extended_zgrid, only: periodic
      use grids_velocity, only: vpa

      implicit none

      complex, dimension(:), intent(in out) :: scratch, rhs
      integer, intent(in) :: iky, ia, ivmu, iv, is, nz_ext
      integer, dimension(:), intent(in) :: iz_from_izext

      integer :: izext, iz
      complex :: constant_factor

      !-------------------------------------------------------------------------
       
      if (debug) write (*, *) 'implicit_solve::add_drifts_contribution_apar'

      constant_factor = -2.0 * zi * spec(is)%stm_psi0 * vpa(iv) * aky(iky)
      do izext = 1, nz_ext
         iz = iz_from_izext(izext)
         scratch(izext) = constant_factor * scratch(izext) * wstar(ia, iz, ivmu)
      end do
      call center_zed(iv, scratch, 1, periodic(iky))
      rhs = rhs + scratch

   end subroutine add_drifts_contribution_apar

   !****************************************************************************
   !                         SWITCH BETWEEN GBAR AND G 
   !****************************************************************************
   ! Routine to swap beteen gbar and g when on the extended zed grid
   ! g = gbar - (Ze/T) * (vpa/c) * <apar> * F0
   ! ****************************************************************************
   subroutine gbar_to_g_zext(pdf, apar, facapar, iky, ivmu, ikx_from_izext, iz_from_izext)

      use grids_species, only: spec
      use grids_velocity, only: vpa, maxwell_vpa, maxwell_mu, maxwell_fac
      use parallelisation_layouts, only: vmu_lo, iv_idx, imu_idx, is_idx
      
      implicit none

      complex, dimension(:), intent(in out) :: pdf
      integer, intent(in) :: ivmu, iky
      integer, dimension(:), intent(in) :: ikx_from_izext, iz_from_izext
      complex, dimension(:), intent(in) :: apar
      real, intent(in) :: facapar

      integer :: iv, imu, is
      integer :: izext, iz, ia
      integer :: nz_ext


      !-------------------------------------------------------------------------
      
      if (debug) write (*, *) 'implicit_solve::gbar_to_g_zext'

      iv = iv_idx(vmu_lo, ivmu)
      imu = imu_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      nz_ext = size(apar)

      ia = 1

      work_field(:nz_ext) = 2.0 * spec(is)%zt * spec(is)%stm_psi0 * vpa(iv) * facapar * apar

      do izext = 1, nz_ext
         iz = iz_from_izext(izext)
         work_field(izext) = work_field(izext) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is) * maxwell_fac(is)
      end do

      call gyro_average_zext(iky, ivmu, ikx_from_izext, iz_from_izext, work_field(:nz_ext), work_gyro_field(:nz_ext))
      pdf = pdf - work_gyro_field(:nz_ext)

   end subroutine gbar_to_g_zext

   !****************************************************************************
   !                                GYROAVERAGE
   !****************************************************************************
   ! Gyroaverage routine for fields on the extended zed domain
   ! This is J0 * ....
   !****************************************************************************
   subroutine gyro_average_zext(iky, ivmu, ikx_from_izext, iz_from_izext, fld, gyro_fld)

      use calculations_gyro_averages, only: gyro_average

      implicit none

      integer, intent(in) :: iky, ivmu
      integer, dimension(:), intent(in) :: ikx_from_izext, iz_from_izext
      complex, dimension(:), intent(in) :: fld
      complex, dimension(:), intent(out) :: gyro_fld

      integer :: izext, nz_ext

      !-------------------------------------------------------------------------

      nz_ext = size(fld)

      do izext = 1, nz_ext
         call gyro_average(fld(izext), iky, ikx_from_izext(izext), iz_from_izext(izext), ivmu, gyro_fld(izext))
      end do

   end subroutine gyro_average_zext

   !****************************************************************************
   !                           GYROAVERAGE WITH J1
   !****************************************************************************
   ! Gyroaverage routine for bpar on the extended zed domain
   ! This is J1 * .... 
   !****************************************************************************
   subroutine gyro_average_j1_zext(iky, ivmu, ikx_from_izext, iz_from_izext, fld, gyro_fld)

      use calculations_gyro_averages, only: gyro_average_j1

      implicit none

      integer, intent(in) :: iky, ivmu
      integer, dimension(:), intent(in) :: ikx_from_izext, iz_from_izext
      complex, dimension(:), intent(in) :: fld
      complex, dimension(:), intent(out) :: gyro_fld

      integer :: izext, nz_ext

      !-------------------------------------------------------------------------

      nz_ext = size(fld)

      do izext = 1, nz_ext
         call gyro_average_j1(fld(izext), iky, ikx_from_izext(izext), iz_from_izext(izext), ivmu, gyro_fld(izext))
      end do

   end subroutine gyro_average_j1_zext

   !****************************************************************************
   !                            GET CONTRIBUTIONS FROM G
   !****************************************************************************
   ! get_contributions_from_pdf takes as an argument the evolved distribution
   ! function (either guiding center distribution g=<f> or maxwellian-normlized, 
   ! non-Boltzmann distribution h/F0=f/F0+(Ze*phi/T))
   ! and the scratch array RHS, and returns the source terms that depend on 
   ! the distribtion function on the RHS of the GK equation
   !****************************************************************************
   subroutine get_contributions_from_pdf(pdf, apar, ivmu, iky, ie, rhs, source_ffs, part)

      use constants, only: zi
      use grids_time, only: code_dt
      use parameters_physics, only: include_apar
      use grids_species, only: spec
      use grids_z, only: nzgrid
      use grids_kxky, only: aky, akx, kx_shift
      use grids_velocity, only: vpa
      use parallelisation_layouts, only: vmu_lo, iv_idx, is_idx
      use parameters_numerical, only: time_upwind_minus
      use parameters_numerical, only: drifts_implicit
      use gk_parallel_streaming, only: get_zed_derivative_extended_domain, center_zed
      use gk_parallel_streaming, only: b_dot_gradz_centeredinz, stream_sign
      use arrays, only: wdriftx_g, wdrifty_g
      use grids_extended_zgrid, only: fill_zext_ghost_zones
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext
      use grids_extended_zgrid, only: periodic

      implicit none

      complex, dimension(:), intent(in) :: pdf, apar
      integer, intent(in) :: ivmu, iky, ie
      complex, dimension(:), intent(out) :: rhs

      real, dimension(-nzgrid:nzgrid) :: b_dot_gradz_fac
      real :: constant_factor
      integer :: iv, is, iz
      integer :: ia, ikx

      integer :: nz_ext, izext
      complex :: pdf_left, pdf_right

      complex, dimension(:), optional, intent(in) :: source_ffs
      ! Optional term selector (part_center, part_stream or part_drift) for the
      ! diagnostic split; absent means all terms, as used by the solver.
      integer, intent(in), optional :: part

      integer :: pdf_part

      !-------------------------------------------------------------------------

      pdf_part = 0
      if (present(part)) pdf_part = part

      ia = 1
      iv = iv_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      ! nz_ext is the number of grid points in the extended zed domain
      nz_ext = size(pdf)

      ! Determine the mapping from the extended domain zed index (izext) to the
      ! zed and kx domain indices (iz, ikx)
      call map_to_iz_ikx_from_izext(iky, ie, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext))

      ! Fill ghost zones beyond ends of extended zed domain for the pdf
      ! and store values in scratch_left and scratch_right
      call fill_zext_ghost_zones(iky, pdf, pdf_left, pdf_right)

      ! Obtain the zed derivative of the pdf and store in work_dpdf_dz
      call get_zed_derivative_extended_domain(iv, pdf, pdf_left, pdf_right, work_dpdf_dz(:nz_ext))

      ! Compute the z-independent factor appearing in front of the d(pdf)/dz term on the RHS of the Gk equation
      constant_factor = -code_dt * spec(is)%stm_psi0 * vpa(iv) * time_upwind_minus
      ! Use the correctly centered (b . grad z) pre-factor for this sign of vpa
      if (stream_sign(iv) > 0) then
         b_dot_gradz_fac = b_dot_gradz_centeredinz(:, -1) * constant_factor
      else
         b_dot_gradz_fac = b_dot_gradz_centeredinz(:, 1) * constant_factor
      end if

      if (pdf_part /= 0) then
         call get_pdf_part
         return
      end if

      rhs = pdf
      ! If advancing apar, need to use gbar rather than g=<f> for part of source on RHS of GKE,
      ! so convert from g to gbar
      if (include_apar) then
         call gbar_to_g_zext(rhs, apar, -1.0, iky, ivmu, work_ikx_from_izext(:nz_ext), work_iz_from_izext(:nz_ext))
      end if

      if (drifts_implicit) then
         do izext = 1, nz_ext
            ikx = work_ikx_from_izext(izext)
            iz = work_iz_from_izext(izext)
            rhs(izext) = rhs(izext) + pdf(izext) * zi * time_upwind_minus &
                         * (wdriftx_g(ia, iz, ivmu) * (akx(ikx) + kx_shift(iky, iz)) + wdrifty_g(ia, iz, ivmu) * aky(iky))
!            rhs(izext) = rhs(izext) * (1.0 + zi * time_upwind_minus &
!                                       * (wdriftx_g(ia, iz, ivmu) * akx(ikx) + wdrifty_g(ia, iz, ivmu) * aky(iky)))
         end do
      end if

      ! cell-center the terms involving the pdf
      call center_zed(iv, rhs, 1, periodic(iky))

      ! Construct the source term on the RHS of the GK equation coming from
      ! the pdf evaluated at the previous time level
      ! If we are on a full flux surface, then we have an additional source term
      if(present(source_ffs)) then 
         do izext = 1, nz_ext
            rhs(izext) = rhs(izext) + b_dot_gradz_fac(work_iz_from_izext(izext)) * work_dpdf_dz(izext) + source_ffs(izext)
         end do
      else
         do izext = 1, nz_ext
            rhs(izext) = rhs(izext) + b_dot_gradz_fac(work_iz_from_izext(izext)) * work_dpdf_dz(izext)
         end do
      end if

   contains

      !*************************************************************************
      ! One linear piece of the pdf contribution, for the diagnostic split of
      ! the implicit step (electrostatic flux tube only). The pieces add up to
      ! the full contribution above: part_center is the centred pdf,
      ! part_drift the centred time_upwind_minus drift term, and part_stream
      ! the time_upwind_minus streaming term.
      !*************************************************************************
      subroutine get_pdf_part

         select case (pdf_part)
         case (part_center)
            rhs = pdf
            call center_zed(iv, rhs, 1, periodic(iky))
         case (part_drift)
            rhs = 0.
            if (drifts_implicit) then
               do izext = 1, nz_ext
                  ikx = work_ikx_from_izext(izext)
                  iz = work_iz_from_izext(izext)
                  rhs(izext) = pdf(izext) * zi * time_upwind_minus &
                               * (wdriftx_g(ia, iz, ivmu) * (akx(ikx) + kx_shift(iky, iz)) + wdrifty_g(ia, iz, ivmu) * aky(iky))
               end do
               call center_zed(iv, rhs, 1, periodic(iky))
            end if
         case (part_stream)
            do izext = 1, nz_ext
               rhs(izext) = b_dot_gradz_fac(work_iz_from_izext(izext)) * work_dpdf_dz(izext)
            end do
         case default
            rhs = 0.
         end select

      end subroutine get_pdf_part

   end subroutine get_contributions_from_pdf

   !****************************************************************************
   !                                 SWEEP G IN ZED
   !****************************************************************************
   ! This routine sweeps the distribution function
   ! We start with the boundary point and update the next grid point on the 
   ! extended zed grid 
   ! We have obtained the inhomogeneous terms using g and fields at the previous 
   ! time step, so we know g_inhom for all zed locations (we will label the zed 
   ! location using the index j here)
   ! Also define Z+/- to be the upwinding/downwinding factors in zed
   ! and T+/- to be the upwinding/downwinding factors in time.
   !
   ! First get the boundary points and then update the subsequent zed points.
   ! For vpa > 0 (positive advection) we have the following: 
   ! g_{j+1} =
   !  [ - g_{j} * Z- * (1.0 + T+ * wdrift_{j-1}) + T+ * stream_term{j+1}/dz ) + g^inhom_{j+1} ]
   !               / (Z+ * (1 + T+ * wdrift_{j-1} ) - T+ * stream_term{j+1}/ dz)
   !****************************************************************************
   subroutine sweep_g_zext(iky, ie, it, ivmu, pdf)

      use constants, only: zi
      use grids_z, only: nzgrid, delzed
      use parameters_numerical, only: drifts_implicit
      use parameters_numerical, only: zed_upwind_plus, zed_upwind_minus
      use parameters_numerical, only: time_upwind_plus
      use grids_kxky, only: akx, aky, kx_shift
      use arrays, only: wdriftx_g, wdrifty_g
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext, nzext, izext_iz
      use grids_kxky, only: non_twisting
      use grids_extended_zgrid, only: periodic, phase_shift
      use gk_parallel_streaming, only: stream_sign, stream_c
      use parallelisation_layouts, only: vmu_lo, iv_idx, is_idx

      implicit none

      integer, intent(in) :: iky, ie, it, ivmu
      complex, dimension(:), intent(in out) :: pdf

      complex :: wd_factor, fac1, phase_factor
      real :: zupwnd_p, zupwnd_m, tupwnd_p
      real :: stream_term
      integer :: iz, ikx, ia
      integer :: iv, is
      integer :: ulim, sgn, iz1, iz2, izext, nz_ext

      !-------------------------------------------------------------------------

      iv = iv_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)

      ! Allocate the work arrays if they are shorter than the chain
      nz_ext = size(pdf)
      call get_chain_work_arrays(nz_ext)

      sgn = stream_sign(iv)
      ! Avoid repeated calculation of constants
      zupwnd_p = 2.0 * zed_upwind_plus
      zupwnd_m = 2.0 * zed_upwind_minus
      tupwnd_p = 2.0 * time_upwind_plus

      ! If treating magentic drifts implicitly in time,
      ! get the drift frequency on the extended zed grid
      if (drifts_implicit) then
         ia = 1
         ! Sum up the kx and ky contributions to the magnetic drift frequency at every point of the chain.
         ! The drift frequency is a coefficient, not a field, so it must not pick up the phase factor of the
         ! twist-and-shift boundary condition that map_to_extended_zgrid applies to the segments of a chain
         ulim = nzext(ie, iky)
         call map_to_iz_ikx_from_izext(iky, ie, work_iz_from_izext(:ulim), work_ikx_from_izext(:ulim))
         do izext = 1, ulim
            iz = work_iz_from_izext(izext)
            ikx = work_ikx_from_izext(izext)
            work_wdrift_ext(izext) = -zi * (wdriftx_g(ia, iz, ivmu) * (akx(ikx) + kx_shift(iky, iz)) + wdrifty_g(ia, iz, ivmu) * aky(iky))
         end do
      else
         ulim = size(pdf)
      end if
      ! Determine the starting and ending indices for sweep over the extended zed grid.
      ! As we are using a zero-incoming BC, these indices depend on the sign of the advection velocity
      ! note that sgn < 0 actually corresponds to positive advection velocity
      if (sgn < 0) then
         iz1 = 1; iz2 = ulim
      else
         iz1 = ulim; iz2 = 1
      end if

      ! The chains of the non-twisting flux tube can start and end at any z, so the z index of
      ! every point of the chain is taken from the chain itself (the chains of the twist-and-shift
      ! BC always run from z(-nzgrid) to z(nzgrid), and get_updated_pdf steps through z)
      if (non_twisting) then
         do izext = 1, ulim
            work_iz_ext(izext) = izext_iz(izext, ie, iky)
         end do
      end if
      ! The case of periodic BC must be treated separately from the zero-incoming-BC case
      if (periodic(iky)) then
         ! To enforce periodicity, decompose the pdf into a particular integral
         ! and complementary function.

         ! Calculate the particular integral, with zero BC, and store in pdf
         iz = sgn * nzgrid
         pdf(iz1) = 0.0
         call get_updated_pdf(iz, iv, is, sgn, iz1, iz2, work_wdrift_ext(:nz_ext), pdf, work_iz_ext(:ulim))
         ! Calculate the complementary function, with unit BC, and store in work_pdf_cf
         iz = sgn * nzgrid
         work_pdf_cf(:ulim) = 0.0; work_pdf_cf(iz1) = 1.0
         call get_updated_pdf(iz, iv, is, sgn, iz1, iz2, work_wdrift_ext(:nz_ext), work_pdf_cf(:ulim), work_iz_ext(:ulim))
         ! Construct pdf = pdf_PI + (pdf_PI(zend)/(1-pdf_CF(zend))) * pdf_CF
         phase_factor = phase_shift(iky)**(-sgn)
         pdf = pdf + (phase_factor * pdf(iz2) / (1.0 - phase_factor * work_pdf_cf(iz2))) * work_pdf_cf(:ulim)
      else
         ! Specially treat the most upwind grid point
         iz = sgn * nzgrid
         if (non_twisting) iz = work_iz_ext(iz1)
         wd_factor = 1.0
         if (drifts_implicit) wd_factor = 1.0 + 0.5 * tupwnd_p * work_wdrift_ext(iz1)
         stream_term = tupwnd_p * stream_c(iz, iv, is) / delzed(0)
         fac1 = zupwnd_p * wd_factor + sgn * stream_term
         pdf(iz1) = pdf(iz1) * 2.0 / fac1
         ! Now that we have the pdf at the most upwind point, sweep over the
         ! rest of the extended zed domain to obtain the pdf(z)
         call get_updated_pdf(iz, iv, is, sgn, iz1, iz2, work_wdrift_ext(:nz_ext), pdf, work_iz_ext(:ulim))
      end if

   end subroutine sweep_g_zext

   subroutine get_updated_pdf(iz, iv, is, sgn, iz1, iz2, wdrift_ext, pdf, iz_ext)

      use grids_z, only: nzgrid, delzed
      use parameters_numerical, only: drifts_implicit
      use parameters_numerical, only: zed_upwind_plus, zed_upwind_minus
      use parameters_numerical, only: time_upwind_plus
      use gk_parallel_streaming, only: stream_c
      use grids_kxky, only: non_twisting

      implicit none

      integer, intent(in out) :: iz
      integer, intent(in) :: iv, is, sgn, iz1, iz2
      ! Only used when the magnetic drifts are treated implicitly
      complex, dimension(:), intent(in) :: wdrift_ext
      complex, dimension(:), intent(in out) :: pdf
      ! z index of every point of the chain (non-twisting flux tube); otherwise z is stepped through
      integer, dimension(:), intent(in) :: iz_ext

      integer :: izext
      real :: stream_term
      real :: tupwnd_p, zupwnd_p, zupwnd_m
      complex :: wd_factor, wd_factor_up, fac1, fac2

      !-------------------------------------------------------------------------

      tupwnd_p = 2.0 * time_upwind_plus
      zupwnd_p = 2.0 * zed_upwind_plus
      zupwnd_m = 2.0 * zed_upwind_minus

      ! wd_factor will be modified from below unity to account for magnetic drifts
      ! if the drifts are treated implicitly
      wd_factor = 1.0

      do izext = iz1 - sgn, iz2, -sgn
         if (non_twisting) then
            iz = iz_ext(izext)
         else if (iz == -sgn * nzgrid) then
            iz = sgn * nzgrid - sgn
         else
            iz = iz - sgn
         end if
         ! The drift term is cell-centred in z in the same way as on the RHS (center_zed of wdrift * g),
         ! so every point keeps its own drift frequency
         if (drifts_implicit) then
            wd_factor = 1.0 + 0.5 * tupwnd_p * wdrift_ext(izext)
            wd_factor_up = 1.0 + 0.5 * tupwnd_p * wdrift_ext(izext + sgn)
         else
            wd_factor_up = 1.0
         end if
         stream_term = tupwnd_p * stream_c(iz, iv, is) / delzed(0)
         fac1 = zupwnd_p * wd_factor + sgn * stream_term
         fac2 = zupwnd_m * wd_factor_up - sgn * stream_term
         pdf(izext) = (-pdf(izext + sgn) * fac2 + 2.0 * pdf(izext)) / fac1
      end do

   end subroutine get_updated_pdf

   !****************************************************************************
   !              FORWARD IMPLICIT OPERATOR (FOR THE DIAGNOSTIC SPLIT)
   !****************************************************************************
   ! sweep_g_zext solves L pdf = rhs on one chain of the extended zed grid, with
   !     (L x)_j = 1/2 [ fac1_j x_j + fac2_j x_u ],   u = j + sgn (upwind point),
   ! and fac1, fac2 as in sweep_g_zext / get_updated_pdf. This routine applies L
   ! to x, split into the centring part (lc), the implicit streaming of g (ls)
   ! and the implicit drifts of g (ld), so that lc + ls + ld = L x and
   ! sweep_g_zext(lc + ls + ld) = x. It mirrors the coefficients and the zed
   ! stepping of sweep_g_zext and get_updated_pdf; the two must change together.
   ! On periodic chains there is no equation at the most upwind point, so the
   ! output there is zero (sweep_g_zext ignores the rhs at that point).
   !****************************************************************************
   subroutine apply_implicit_lhs_zext(iky, ie, ivmu, x, lc, ls, ld)

      use constants, only: zi
      use grids_z, only: nzgrid, delzed
      use parameters_numerical, only: drifts_implicit
      use parameters_numerical, only: zed_upwind_plus, zed_upwind_minus
      use parameters_numerical, only: time_upwind_plus
      use grids_kxky, only: akx, aky, kx_shift
      use arrays, only: wdriftx_g, wdrifty_g
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext, izext_iz
      use grids_kxky, only: non_twisting
      use grids_extended_zgrid, only: periodic
      use gk_parallel_streaming, only: stream_sign, stream_c
      use parallelisation_layouts, only: vmu_lo, iv_idx, is_idx

      implicit none

      integer, intent(in) :: iky, ie, ivmu
      complex, dimension(:), intent(in) :: x
      complex, dimension(:), intent(out) :: lc, ls, ld

      complex, dimension(:), allocatable :: w
      complex :: wdf, wdf_up, x_up
      real :: zupwnd_p, zupwnd_m, tupwnd_p
      real :: stream_term
      integer :: iz, ikx, ia, iv, is
      integer :: sgn, iz1, iz2, izext, nz_ext

      !-------------------------------------------------------------------------

      iv = iv_idx(vmu_lo, ivmu)
      is = is_idx(vmu_lo, ivmu)
      ia = 1
      nz_ext = size(x)
      call get_chain_work_arrays(nz_ext)

      sgn = stream_sign(iv)
      zupwnd_p = 2.0 * zed_upwind_plus
      zupwnd_m = 2.0 * zed_upwind_minus
      tupwnd_p = 2.0 * time_upwind_plus

      ! Drift frequency on the chain, as in sweep_g_zext (zero without implicit drifts)
      allocate (w(nz_ext)); w = 0.
      if (drifts_implicit) then
         call map_to_iz_ikx_from_izext(iky, ie, work_iz_from_izext(:nz_ext), work_ikx_from_izext(:nz_ext))
         do izext = 1, nz_ext
            iz = work_iz_from_izext(izext)
            ikx = work_ikx_from_izext(izext)
            w(izext) = -zi * (wdriftx_g(ia, iz, ivmu) * (akx(ikx) + kx_shift(iky, iz)) + wdrifty_g(ia, iz, ivmu) * aky(iky))
         end do
      end if

      if (sgn < 0) then
         iz1 = 1; iz2 = nz_ext
      else
         iz1 = nz_ext; iz2 = 1
      end if
      if (non_twisting) then
         do izext = 1, nz_ext
            work_iz_ext(izext) = izext_iz(izext, ie, iky)
         end do
      end if

      lc = 0.; ls = 0.; ld = 0.

      ! Most upwind point
      iz = sgn * nzgrid
      if (.not. periodic(iky)) then
         ! zero incoming boundary: pdf(iz1) = 2 rhs(iz1) / fac1
         if (non_twisting) iz = work_iz_ext(iz1)
         wdf = 0.5 * tupwnd_p * w(iz1)
         stream_term = tupwnd_p * stream_c(iz, iv, is) / delzed(0)
         lc(iz1) = 0.5 * zupwnd_p * x(iz1)
         ld(iz1) = 0.5 * zupwnd_p * wdf * x(iz1)
         ls(iz1) = 0.5 * sgn * stream_term * x(iz1)
      end if

      ! Remaining points, with the zed stepping of get_updated_pdf
      do izext = iz1 - sgn, iz2, -sgn
         if (non_twisting) then
            iz = work_iz_ext(izext)
         else if (iz == -sgn * nzgrid) then
            iz = sgn * nzgrid - sgn
         else
            iz = iz - sgn
         end if
         wdf = 0.5 * tupwnd_p * w(izext)
         wdf_up = 0.5 * tupwnd_p * w(izext + sgn)
         stream_term = tupwnd_p * stream_c(iz, iv, is) / delzed(0)
         x_up = x(izext + sgn)
         lc(izext) = 0.5 * (zupwnd_p * x(izext) + zupwnd_m * x_up)
         ld(izext) = 0.5 * (zupwnd_p * wdf * x(izext) + zupwnd_m * wdf_up * x_up)
         ls(izext) = 0.5 * sgn * stream_term * (x(izext) - x_up)
      end do

      deallocate (w)

   end subroutine apply_implicit_lhs_zext

   !****************************************************************************
   !             SPLIT ONE IMPLICIT STEP INTO STREAMING, DRIFTS, DRIVE
   !****************************************************************************
   ! For the free-energy diagnostic (electrostatic flux tube, nitt = 1).
   ! The final pass of advance_implicit_terms computes, on every chain,
   !     g_b = Sweep[ rhs(g_a, phi_theta) ],
   !     phi_theta = time_upwind_minus * phi_old + time_upwind_plus * phi_new,
   ! where Sweep = sweep_g_zext = L^{-1} and rhs = get_gke_rhs. Both L and rhs
   ! are sums of linear pieces, and Sweep is linear, so
   !     g_b - g_a = Sweep[rhs - L g_a] = Sweep[R_stream] + Sweep[R_drift] + Sweep[R_drive],
   !     R_stream = Q_s g_a + F_s phi_theta - L_s g_a + (Q_c g_a - L_c g_a),
   !     R_drift  = Q_d g_a + F_d phi_theta - L_d g_a,
   !     R_drive  = F_w phi_theta,
   ! with Q_* the pdf parts of rhs, F_* the phi parts, and L_c, L_s, L_d the
   ! parts of L (apply_implicit_lhs_zext). Q_c g_a - L_c g_a vanishes inside a
   ! chain and can differ from zero only at chain ends; it is added to the
   ! streaming part and its size is returned in rc_max (rs_max is max|R_stream|).
   ! Nothing here changes module state other than the chain work arrays.
   ! inverse_error = max|Sweep[L g_a] - g_a| / max|g_a| checks that
   ! apply_implicit_lhs_zext inverts sweep_g_zext.
   !****************************************************************************
   subroutine split_implicit_increment(g_a, phi_old, phi_new, dg_stream, dg_drift, dg_drive, &
                                       rc_max, rs_max, inverse_error)

      use parallelisation_layouts, only: vmu_lo
      use grids_extended_zgrid, only: map_to_extended_zgrid, map_from_extended_zgrid
      use grids_extended_zgrid, only: map_to_iz_ikx_from_izext
      use grids_extended_zgrid, only: nzext, neigen, periodic
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx
      use parameters_numerical, only: tupwnd_m => time_upwind_minus
      use parameters_numerical, only: tupwnd_p => time_upwind_plus
      use parallelisation_layouts, only: iv_idx
      use gk_parallel_streaming, only: stream_sign

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g_a
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi_old, phi_new
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(out) :: dg_stream, dg_drift, dg_drive
      real, intent(out) :: rc_max, rs_max, inverse_error

      complex, dimension(:, :, :, :), allocatable :: phi_theta
      complex, dimension(:), allocatable :: xa, phiext, zero_ext, scr
      complex, dimension(:), allocatable :: lc, ls, ld, qc, qs, qd, fs, fd, fw
      complex, dimension(:), allocatable :: r_stream, r_drift, r_drive
      integer, dimension(:), allocatable :: iz_from, ikx_from
      real :: xa_max, inv_max
      integer :: ivmu, iky, it, ie, nz_ext, nz_max, ulim, iz1, iv

      !-------------------------------------------------------------------------

      allocate (phi_theta(naky, nakx, -nzgrid:nzgrid, ntubes))
      phi_theta = tupwnd_m * phi_old + tupwnd_p * phi_new

      nz_max = maxval(nzext)
      allocate (xa(nz_max), phiext(nz_max), zero_ext(nz_max), scr(nz_max))
      allocate (lc(nz_max), ls(nz_max), ld(nz_max), qc(nz_max), qs(nz_max), qd(nz_max))
      allocate (fs(nz_max), fd(nz_max), fw(nz_max))
      allocate (r_stream(nz_max), r_drift(nz_max), r_drive(nz_max))
      allocate (iz_from(nz_max), ikx_from(nz_max))
      zero_ext = 0.

      rc_max = 0.; rs_max = 0.; xa_max = 0.; inv_max = 0.
      dg_stream = 0.; dg_drift = 0.; dg_drive = 0.

      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         iv = iv_idx(vmu_lo, ivmu)
         do iky = 1, naky
            do it = 1, ntubes
               do ie = 1, neigen(iky)
                  nz_ext = nzext(ie, iky)
                  call get_chain_work_arrays(nz_ext)
                  call map_to_extended_zgrid(it, ie, iky, g_a(iky, :, :, :, ivmu), xa(:nz_ext), ulim)
                  call map_to_extended_zgrid(it, ie, iky, phi_theta(iky, :, :, :), phiext(:nz_ext), ulim)
                  call map_to_iz_ikx_from_izext(iky, ie, iz_from(:nz_ext), ikx_from(:nz_ext))

                  ! Parts of L g_a
                  call apply_implicit_lhs_zext(iky, ie, ivmu, xa(:nz_ext), lc(:nz_ext), ls(:nz_ext), ld(:nz_ext))

                  ! Parts of rhs(g_a, phi_theta)
                  call get_contributions_from_pdf(xa(:nz_ext), zero_ext(:nz_ext), ivmu, iky, ie, qc(:nz_ext), part=part_center)
                  call get_contributions_from_pdf(xa(:nz_ext), zero_ext(:nz_ext), ivmu, iky, ie, qs(:nz_ext), part=part_stream)
                  call get_contributions_from_pdf(xa(:nz_ext), zero_ext(:nz_ext), ivmu, iky, ie, qd(:nz_ext), part=part_drift)
                  call get_contributions_from_phi(phiext(:nz_ext), ivmu, iky, iz_from(:nz_ext), ikx_from(:nz_ext), &
                                                  scr(:nz_ext), fs(:nz_ext), part=part_stream)
                  call get_contributions_from_phi(phiext(:nz_ext), ivmu, iky, iz_from(:nz_ext), ikx_from(:nz_ext), &
                                                  scr(:nz_ext), fd(:nz_ext), part=part_drift)
                  call get_contributions_from_phi(phiext(:nz_ext), ivmu, iky, iz_from(:nz_ext), ikx_from(:nz_ext), &
                                                  scr(:nz_ext), fw(:nz_ext), part=part_drive)

                  r_stream(:nz_ext) = qs(:nz_ext) + fs(:nz_ext) - ls(:nz_ext) + (qc(:nz_ext) - lc(:nz_ext))
                  r_drift(:nz_ext) = qd(:nz_ext) + fd(:nz_ext) - ld(:nz_ext)
                  r_drive(:nz_ext) = fw(:nz_ext)

                  ! Size of the centring mismatch; on periodic chains the rhs at
                  ! the most upwind point is not used by the sweep
                  qc(:nz_ext) = qc(:nz_ext) - lc(:nz_ext)
                  if (periodic(iky)) then
                     if (stream_sign(iv) < 0) then
                        iz1 = 1
                     else
                        iz1 = nz_ext
                     end if
                     qc(iz1) = 0.
                     r_stream(iz1) = 0.; r_drift(iz1) = 0.; r_drive(iz1) = 0.
                  end if
                  rc_max = max(rc_max, maxval(abs(qc(:nz_ext))))
                  rs_max = max(rs_max, maxval(abs(r_stream(:nz_ext))))

                  ! Inverse check: Sweep[L g_a] = g_a
                  lc(:nz_ext) = lc(:nz_ext) + ls(:nz_ext) + ld(:nz_ext)
                  call sweep_g_zext(iky, ie, it, ivmu, lc(:nz_ext))
                  inv_max = max(inv_max, maxval(abs(lc(:nz_ext) - xa(:nz_ext))))
                  xa_max = max(xa_max, maxval(abs(xa(:nz_ext))))

                  ! Increments through the solver's own sweep
                  call sweep_g_zext(iky, ie, it, ivmu, r_stream(:nz_ext))
                  call sweep_g_zext(iky, ie, it, ivmu, r_drift(:nz_ext))
                  call sweep_g_zext(iky, ie, it, ivmu, r_drive(:nz_ext))
                  call map_from_extended_zgrid(it, ie, iky, r_stream(:nz_ext), dg_stream(iky, :, :, :, ivmu))
                  call map_from_extended_zgrid(it, ie, iky, r_drift(:nz_ext), dg_drift(iky, :, :, :, ivmu))
                  call map_from_extended_zgrid(it, ie, iky, r_drive(:nz_ext), dg_drive(iky, :, :, :, ivmu))
               end do
            end do
         end do
      end do

      inverse_error = inv_max / max(xa_max, 1.0e-30)

      deallocate (phi_theta, xa, phiext, zero_ext, scr, lc, ls, ld, qc, qs, qd, fs, fd, fw)
      deallocate (r_stream, r_drift, r_drive, iz_from, ikx_from)

   end subroutine split_implicit_increment


   !****************************************************************************
   !                  WORK ARRAYS OF THE SWEEP OVER THE CHAINS
   !****************************************************************************
   ! Allocate the work arrays (see the module variables)
   ! if they are shorter than nz_ext, at the length of the longest chain
   !****************************************************************************
   subroutine get_chain_work_arrays(nz_ext)

      use grids_extended_zgrid, only: nzext

      implicit none

      integer, intent(in) :: nz_ext

      integer :: n

      if (allocated(work_rhs_fields)) then
         if (size(work_rhs_fields) >= nz_ext) return
         deallocate (work_rhs_fields, work_scratch2, work_dpdf_dz, work_field, work_gyro_field, work_wdrift_ext, work_pdf_cf)
         deallocate (work_iz_from_izext, work_ikx_from_izext, work_iz_ext)
      end if
      n = max(nz_ext, maxval(nzext))
      allocate (work_rhs_fields(n), work_scratch2(n), work_dpdf_dz(n), work_field(n), work_gyro_field(n), work_wdrift_ext(n), work_pdf_cf(n))
      allocate (work_iz_from_izext(n), work_ikx_from_izext(n), work_iz_ext(n))

   end subroutine get_chain_work_arrays

   !****************************************************************************
   !                           SWEEP G IN ZED FOR ZONAL
   !****************************************************************************
   ! This is special becuase we need to enforce periodicity in the zonal flow.
   ! To do this we initialise the boundaries with 0 and 1 amplitude, and sweep.
   ! Then we find the linear combinations of these solutions that give the same 
   ! values at the +/- zed boundaries. 
   !****************************************************************************
   subroutine sweep_zed_zonal(iky, iv, is, sgn, g, llim)

      use grids_z, only: nzgrid, delzed
      use grids_extended_zgrid, only: phase_shift
      use parameters_numerical, only: zed_upwind, time_upwind
      use gk_parallel_streaming, only: stream_c

      implicit none

      integer, intent(in) :: iky, iv, is, sgn, llim
      complex, dimension(llim:), intent(in out) :: g

      integer :: iz, izext, iz1, iz2, npts, ulim
      real :: fac1, fac2
      complex :: pf
      complex, dimension(:), allocatable :: gcf, gpi

      !-------------------------------------------------------------------------
      
      if (debug) write (*, *) 'implicit_solve::sweep_zed_zonal'

      npts = size(g)
      ulim = llim + npts - 1

      allocate (gpi(llim:ulim))
      allocate (gcf(llim:ulim))
      ! ky=0 is 2pi periodic (no extended z_grid)
      ! decompose into complementary function + particular integral
      ! zero BC for particular integral
      ! unit BC for complementary function (no source)
      if (sgn < 0) then
         iz1 = llim; iz2 = ulim
      else
         iz1 = ulim; iz2 = llim
      end if
      pf = phase_shift(iky)**(-sgn)
      gpi(iz1) = 0.; gcf(iz1) = 1.
      iz = sgn * nzgrid
      do izext = iz1 - sgn, iz2, -sgn
         if (iz == -sgn * nzgrid) then
            iz = sgn * nzgrid - sgn
         else
            iz = iz - sgn
         end if
         fac1 = 1.0 + zed_upwind + sgn * (1.0 + time_upwind) * stream_c(iz, iv, is) / delzed(0)
         fac2 = 1.0 - zed_upwind - sgn * (1.0 + time_upwind) * stream_c(iz, iv, is) / delzed(0)
         gpi(izext) = (-gpi(izext + sgn) * fac2 + 2.0 * g(izext)) / fac1
         gcf(izext) = -gcf(izext + sgn) * fac2 / fac1
      end do
      ! g = g_PI + (g_PI(pi)/(1-g_CF(pi))) * g_CF
      g = gpi + (pf * gpi(iz2) / (1.0 - pf * gcf(iz2))) * gcf
      deallocate (gpi, gcf)

   end subroutine sweep_zed_zonal

   !****************************************************************************
   !                         GET FIELDS AT UPDATES TIME STEP 
   !****************************************************************************
   ! use the LU-decomposed response matrix and the contributions from the
   ! 'inhomogeneous' fields (phi, apar) to solve for (phi^{n+1}, apar^{n+1})
   !****************************************************************************
   subroutine invert_parstream_response(phi, apar, bpar)

      use linear_solve, only: lu_back_substitution
      use parameters_physics, only: include_apar, include_bpar
      use grids_z, only: nzgrid, ntubes
      use grids_extended_zgrid, only: neigen
      use grids_extended_zgrid, only: nzext
      use grids_extended_zgrid, only: map_to_extended_zgrid
      use grids_extended_zgrid, only: map_from_extended_zgrid
      use grids_extended_zgrid, only: izext_ikx
      use grids_extended_zgrid, only: periodic, phase_shift
      use grids_kxky, only: non_twisting
      use grids_kxky, only: naky
      use field_equations, only: nfields
      use arrays, only: response_matrix

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar

      integer :: iky, ie, it, ulim
      integer :: ikx
      integer :: offset_apar, offset_bpar
      integer :: nresponse_per_field, nresponse, nzp, nz_ext
      complex, dimension(:), allocatable :: fld_ext, phi_ext, apar_ext, bpar_ext
      complex, dimension(:), allocatable :: fld

      !-------------------------------------------------------------------------

      if (debug) write (*, *) 'implicit_solve::invert_parstream_response'

      ! Put the fields onto the extended zed grid and use LU back substitution
      do iky = 1, naky
         ! Avoid double counting of periodic endpoints for zonal (and any other periodic) modes.
         ! In the non-twisting flux tube a periodic chain can change kx along z, so it uses the
         ! general branch below, which maps the chain to the extended zed grid
         if (periodic(iky) .and. .not. non_twisting) then
            nzp = 2 * nzgrid
            allocate (fld(nzp * nfields))
            ! Set offset integers for array slices involving apar and bpar
            if (include_apar) then
               offset_apar = nzp
            else
               offset_apar = 0
            end if
            if (include_bpar) offset_bpar = offset_apar + nzp
            do it = 1, ntubes
               do ie = 1, neigen(iky)
                  ikx = izext_ikx(1, ie, iky)
                  ! Construct the field vector, consisting of phi (and apar if evolving)
                  fld(:nzp) = phi(iky, ikx, -nzgrid:nzgrid - 1, it)
                  if (include_apar) fld(offset_apar + 1:nzp + offset_apar) = apar(iky, ikx, -nzgrid:nzgrid - 1, it)
                  if (include_bpar) fld(offset_bpar + 1:nzp + offset_bpar) = bpar(iky, ikx, -nzgrid:nzgrid - 1, it)
                  ! Use LU back substitution to solve the linear response matrix system
                  call lu_back_substitution(response_matrix(iky)%eigen(ie)%zloc, &
                                            response_matrix(iky)%eigen(ie)%idx, fld)
                  ! Unpack phi (and apar if evolving) from the field vector;
                  ! also apply phase shift at periodic point
                  phi(iky, ikx, -nzgrid:nzgrid - 1, it) = fld(:nzp)
                  phi(iky, ikx, nzgrid, it) = phi(iky, ikx, -nzgrid, it) / phase_shift(iky)
                  if (include_apar) then
                     apar(iky, ikx, -nzgrid:nzgrid - 1, it) = fld(offset_apar + 1:nzp + offset_apar)
                     apar(iky, ikx, nzgrid, it) = apar(iky, ikx, -nzgrid, it) / phase_shift(iky)
                  end if
                  if (include_bpar) then
                     bpar(iky, ikx, -nzgrid:nzgrid - 1, it) = fld(offset_bpar + 1:nzp + offset_bpar)
                     bpar(iky, ikx, nzgrid, it) = bpar(iky, ikx, -nzgrid, it) / phase_shift(iky)
                  end if
               end do
            end do
            deallocate (fld)
         else
            do it = 1, ntubes
               do ie = 1, neigen(iky)
                  ! Solve response_matrix*(phi^{n+1}, apar^{n+1}) = (phi_{inh}^{n+1}, apar_{inh}^{n+1})
                  ! The last point of a periodic chain is the same as the first one
                  nz_ext = nzext(ie, iky)
                  nresponse_per_field = nz_ext - merge(1, 0, periodic(iky))
                  nresponse = nresponse_per_field * nfields
                  ! fld_ext will contain phi or (phi, apar), depending on whether apar is evolved
                  allocate (fld_ext(nresponse))
                  ! Set offset integers for array slices involving apar and bpar
                  if (include_apar) then
                     offset_apar = nresponse_per_field
                  else
                     offset_apar = 0
                  end if
                  if (include_bpar) offset_bpar = offset_apar + nresponse_per_field
                  
                  ! phi_ext contains phi on the extended zed domain
                  allocate (phi_ext(nz_ext))
                  call map_to_extended_zgrid(it, ie, iky, phi(iky, :, :, :), phi_ext, ulim)
                  ! Include the phi_ext contribution to fld_ext
                  fld_ext(:nresponse_per_field) = phi_ext(:nresponse_per_field)

                  ! If apar evolved, obtain apar on the extended zed domain (apar_ext)
                  ! and include its contribution to fld_ext
                  if (include_apar) then
                     allocate (apar_ext(nz_ext))
                     call map_to_extended_zgrid(it, ie, iky, apar(iky, :, :, :), apar_ext, ulim)
                     fld_ext(offset_apar + 1:nresponse_per_field + offset_apar) = apar_ext(:nresponse_per_field)
                  end if
                  if (include_bpar) then
                     allocate (bpar_ext(nz_ext))
                     call map_to_extended_zgrid(it, ie, iky, bpar(iky, :, :, :), bpar_ext, ulim)
                     fld_ext(offset_bpar + 1:nresponse_per_field + offset_bpar) = bpar_ext(:nresponse_per_field)
                  end if

                  ! Use LU back substitution to solve linear response matrix system
                  call lu_back_substitution(response_matrix(iky)%eigen(ie)%zloc, &
                                            response_matrix(iky)%eigen(ie)%idx, fld_ext)

                  ! Get phi_ext contribution from fld_ext and map back to normal (z, kx) grid
                  phi_ext(:nresponse_per_field) = fld_ext(:nresponse_per_field)
                  if (periodic(iky)) phi_ext(nz_ext) = phi_ext(1) / phase_shift(iky)
                  call map_from_extended_zgrid(it, ie, iky, phi_ext, phi(iky, :, :, :))

                  ! If advancing apar, get apar_ext from fld_ext and map back to (z, kx) grid
                  if (include_apar) then
                     apar_ext(:nresponse_per_field) = fld_ext(offset_apar + 1:nresponse_per_field + offset_apar)
                     if (periodic(iky)) apar_ext(nz_ext) = apar_ext(1) / phase_shift(iky)
                     call map_from_extended_zgrid(it, ie, iky, apar_ext, apar(iky, :, :, :))
                  end if
                  if (include_bpar) then
                     bpar_ext(:nresponse_per_field) = fld_ext(offset_bpar + 1:nresponse_per_field + offset_bpar)
                     if (periodic(iky)) bpar_ext(nz_ext) = bpar_ext(1) / phase_shift(iky)
                     call map_from_extended_zgrid(it, ie, iky, bpar_ext, bpar(iky, :, :, :))
                  end if

                  deallocate (fld_ext)
                  deallocate (phi_ext)
                  if (allocated(apar_ext)) deallocate (apar_ext)
                  if (allocated(bpar_ext)) deallocate (bpar_ext)
               end do
            end do
         end if
      end do

   end subroutine invert_parstream_response


end module gk_implicit_terms
