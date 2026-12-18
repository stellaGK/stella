!###############################################################################
!############################# DIAGNOSE POTENTIAL ##############################
!###############################################################################
! 
! Routines for calculating and writing the potential.
! 
! The following fields are evolved within stella:
!   - The perturbed electrostatic potential (phi)
!   - The perturbed parallel magnetic potential (apar)
!   - The perturbed parallel magnetic field (bpar)
! 
!---------------------------------- Input file ---------------------------------
! 
! The diagnostics are writen to text files after every <nwrite> time steps. Moreover,
! they are written to the NetCDF file at every <nwrite>*<nc_mult> time steps.
! 
!&diagnostics
!   nwrite = 50.0
!   nc_mult = 1.0
!   write_all = .false.
!   write_all_time_traces = .true.
!   write_all_spectra_kxkyz = .false.
!   write_all_spectra_kxky = .false.
!   write_all_potential = .false.
!/
!&diagnostics_potential
!   write_all_potential_time_traces = .false.
!   write_all_potential_spectra = .false.
!   write_phi2_vs_time = .true.
!   write_apar2_vs_time = .true.
!   write_bpar2_vs_time = .true.
!   write_phi_vs_kxkyz = .false.
!   write_apar_vs_kxkyz = .false.
!   write_bpar_vs_kxkyz = .false.
!   write_phi2_vs_kxky = .false.
!   write_apar2_vs_kxky = .false.
!   write_bpar2_vs_kxky = .false.
!/
! 
!---------------------------------- Diagnostics --------------------------------
! 
! The volume averages |phi|^2(t), |apar|^2(t) and |bpar|^2(t) are always written to the *.out file and to the
! terminal. If <write_all_potential_time_traces> = .true., or <write_phi2_vs_time>, <write_apar2_vs_time>
! and <write_bpar2_vs_time> are True (the default), they are also written to the NetCDF file; to switch one off,
! also set <write_all_time_traces> = .false., which is .true. by default and switches on every time trace:
!   - |phi|^2(t)   -->  phi2 in the NetCDF file
!   - |apar|^2(t)  -->  apar2 in the NetCDF file (with include_apar = .true.)
!   - |bpar|^2(t)  -->  bpar2 in the NetCDF file (with include_bpar = .true.)
!   
! If <write_phi2_vs_kxky>, <write_apar2_vs_kxky> and <write_bpar2_vs_kxky> are
! True, then the following quantities are calculated:
!   - |phi|^2(t, kx, ky)   -->  phi2_vs_kxky in the NetCDF file
!   - |apar|^2(t, kx, ky)  -->  apar2_vs_kxky in the NetCDF file
!   - |bpar|^2(t, kx, ky)  -->  bpar2_vs_kxky in the NetCDF file
! together with the zonal part of |phi|^2 at ky = 0, i.e. the square of the field-line average of phi,
!   - |<phi(ky=0)>_z|^2(t, kx)  -->  phi2zonal_vs_kx in the NetCDF file
! Since <|phi|^2>_z = |<phi>_z|^2 + <|phi - <phi>_z|^2>_z, the part of phi2_vs_kxky(ky=0) that varies
! along z (i.e. without the zonal flow) is phi2_vs_kxky(ky=0) - phi2zonal_vs_kx.
!   
! If <write_phi_vs_kxkyz>, <write_apar_vs_kxkyz> and <write_bpar_vs_kxkyz> are
! True, then the following complex quantities are calculated:
!   - phi(t, kx, ky, z, ri)   -->  phi_vs_t in the NetCDF file
!   - apar(t, kx, ky, z, ri)  -->  apar_vs_t in the NetCDF file
!   - bpar(t, kx, ky, z, ri)  -->  bpar_vs_t in the NetCDF file
! 
!###############################################################################
module diagnostics_potential

   ! Load debug flags
   use debug_flags, only: debug => diagnostics_debug

   implicit none
 
   ! Make routines available to other modules
   public :: init_diagnostics_potential
   public :: finish_diagnostics_potential
   public :: write_potential_to_netcdf_file

   private

   ! The <units> are used to identify the external ascii files
   integer :: stdout_unit

contains

!###############################################################################
!############################### WRITE POTENTIAL ###############################
!###############################################################################

   !============================================================================
   !=============== CALCULATE AND WRITE POTENTIAL TO NETCDF FILE ===============
   !============================================================================
   subroutine write_potential_to_netcdf_file(istep, nout, timer, write_to_netcdf_file)

      ! Parallelisation
      use mp, only: proc0
      use job_manage, only: time_message
      
      ! Fields
      use arrays_fields, only: phi
      use arrays_fields, only: apar
      use arrays_fields, only: bpar
      use arrays_fields, only: phi_corr_QN

      ! Grids
      use grids_kxky, only: naky, nakx, zonal_mode
      use grids_z, only: ntubes, nzgrid
      use geometry, only: dl_over_b
      use grids_time, only: code_dt, code_time

      ! Flags
      use parameters_physics, only: radial_variation
      use parameters_physics, only: include_apar
      use parameters_physics, only: include_bpar

      ! Calculations
      use calculations_volume_averages, only: volume_average
      use calculations_volume_averages, only: fieldline_average
      use field_equations, only: advance_fields

      ! Write to netcdf file
      use write_diagnostics_to_netcdf, only: write_time_nc
      use write_diagnostics_to_netcdf, only: write_phi2_nc
      use write_diagnostics_to_netcdf, only: write_apar2_nc
      use write_diagnostics_to_netcdf, only: write_bpar2_nc
      use write_diagnostics_to_netcdf, only: write_phi_nc
      use write_diagnostics_to_netcdf, only: write_apar_nc
      use write_diagnostics_to_netcdf, only: write_bpar_nc
      use write_diagnostics_to_netcdf, only: write_kspectra_nc
      use write_diagnostics_to_netcdf, only: write_zonal_kspectrum_nc
      
      ! Input file
      use parameters_diagnostics, only: write_phi2_vs_time
      use parameters_diagnostics, only: write_apar2_vs_time
      use parameters_diagnostics, only: write_bpar2_vs_time
      use parameters_diagnostics, only: write_phi_vs_kxkyz
      use parameters_diagnostics, only: write_apar_vs_kxkyz
      use parameters_diagnostics, only: write_bpar_vs_kxkyz
      use parameters_diagnostics, only: write_phi2_vs_kxky
      use parameters_diagnostics, only: write_apar2_vs_kxky
      use parameters_diagnostics, only: write_bpar2_vs_kxky

      implicit none

      ! Arguments
      integer, intent(in) :: istep  ! The current time step
      integer, intent(in) :: nout   ! The pointer in the netcdf file
      logical, intent(in) :: write_to_netcdf_file
      real, dimension(:), intent(in out) :: timer

      ! Local variable
      complex, dimension(:, :, :, :), allocatable :: phi_vs_kykxzt, apar_vs_kykxzt, bpar_vs_kykxzt
      real, dimension(:, :), allocatable :: phi2_vs_kxky, apar2_vs_kxky, bpar2_vs_kxky
      real, dimension(:), allocatable :: phi2zonal_vs_kx
      integer :: ikx, it
      real :: phi2 = 0, apar2 = 0, bpar2 = 0

      !---------------------------------------------------------------------- 

      ! Start timer
      if (proc0) call time_message(.false., timer(:), 'Write phi')

      ! Allocate arrays 
      allocate (phi_vs_kykxzt(naky, nakx, -nzgrid:nzgrid, ntubes))
      if (include_apar) allocate (apar_vs_kykxzt(naky, nakx, -nzgrid:nzgrid, ntubes))
      if (include_bpar) allocate (bpar_vs_kykxzt(naky, nakx, -nzgrid:nzgrid, ntubes))

      ! Get <phi_vs_kykxzt>(ky,kx,z,tube)
      phi_vs_kykxzt = phi
      if (include_apar) apar_vs_kykxzt = apar
      if (include_bpar) bpar_vs_kykxzt = bpar
      if (radial_variation) phi_vs_kykxzt = phi_vs_kykxzt + phi_corr_QN
     
      ! Write the potential squared to the ascii file and to the standard output file with unit=*.
      ! The header of the standard output file is printed in the <stella.f90> routine.
      if (proc0) then
         call volume_average(phi_vs_kykxzt, phi2)
         if (include_apar) call volume_average(apar_vs_kykxzt, apar2)
         if (include_bpar) call volume_average(bpar_vs_kykxzt, bpar2)
         call write_potential_to_ascii_file(istep, phi2, apar2, bpar2)
         if (include_apar .and. include_bpar) then 
            write (*, '(A2,I7,A2,ES12.4,A2,ES12.4,A2,ES12.4,A2,ES12.4,A2,ES12.4)') &
            " ", istep, " ", code_time, " ", code_dt, " ", phi2, " ", apar2, " ", bpar2
         else if (include_apar) then 
            write (*, '(A2,I7,A2,ES12.4,A2,ES12.4,A2,ES12.4,A2,ES12.4)') &
            " ", istep, " ", code_time, " ", code_dt, " ", phi2, " ", apar2
         else if (include_bpar) then 
            write (*, '(A2,I7,A2,ES12.4,A2,ES12.4,A2,ES12.4,A2,ES12.4)') &
            " ", istep, " ", code_time, " ", code_dt, " ", phi2, " ", bpar2
         else
            write (*, '(A2,I7,A2,ES12.4,A2,ES12.4,A2,ES12.4)') &
            " ", istep, " ", code_time, " ", code_dt, " ", phi2
         end if
      end if

      ! Write the potential to the netcdf file
      if (proc0 .and. write_to_netcdf_file) then

         ! Write the time axis to the netcdf file
         if (debug) write (*, *) 'diagnostics::write_time_nc'
         call write_time_nc(nout, code_time)

         ! Write phi2(t), apar2(t) and bpar2(t) to the netcdf file
         if (debug) write (*, *) 'diagnostics::diagnostics_potential::write_phi2_nc'
         if (write_phi2_vs_time) call write_phi2_nc(nout, phi2)
         if (write_apar2_vs_time .and. include_apar) call write_apar2_nc(nout, apar2)
         if (write_bpar2_vs_time .and. include_bpar) call write_bpar2_nc(nout, bpar2)

         ! Write phi(t,ky,kx,z,tube), apar(t,ky,kx,z,tube) and bpar(t,ky,kx,z,tube) to the netcdf file
         if (write_phi_vs_kxkyz) then
            if (debug) write (*, *) 'diagnostics::diagnostics_potential::write_phi_nc'
            call write_phi_nc(nout, phi_vs_kykxzt)
         end if
         if (write_apar_vs_kxkyz .and. include_apar) then
            if (debug) write (*, *) 'diagnostics::diagnostics_potential::write_apar_nc'
            call write_apar_nc(nout, apar_vs_kykxzt)
         end if
         if (write_bpar_vs_kxkyz .and. include_bpar) then
            if (debug) write (*, *) 'diagnostics::diagnostics_potential::write_bpar_nc'
            call write_bpar_nc(nout, bpar_vs_kykxzt)
         end if

         ! Write phi2(t,ky,kx) to the netcdf file
         if (write_phi2_vs_kxky) then
            if (debug) write (*, *) 'diagnostics::diagnostics_potential::write_kspectra_nc'
            allocate (phi2_vs_kxky(naky, nakx)) 
            call fieldline_average(real(phi_vs_kykxzt * conjg(phi_vs_kykxzt)), phi2_vs_kxky)
            call write_kspectra_nc(nout, phi2_vs_kxky, "phi2_vs_kxky", "electrostatic potential")
            deallocate (phi2_vs_kxky)
         end if

         ! Write the zonal part |<phi(ky=0)>_z|^2(t,kx) of phi2_vs_kxky(ky=0) to the netcdf file
         if (write_phi2_vs_kxky .and. zonal_mode(1)) then
            allocate (phi2zonal_vs_kx(nakx)); phi2zonal_vs_kx = 0.
            do it = 1, ntubes
               do ikx = 1, nakx
                  phi2zonal_vs_kx(ikx) = phi2zonal_vs_kx(ikx) + abs(sum(dl_over_b(1, :) * phi_vs_kykxzt(1, ikx, :, it)))**2
               end do
            end do
            phi2zonal_vs_kx = phi2zonal_vs_kx / real(ntubes)
            call write_zonal_kspectrum_nc(nout, phi2zonal_vs_kx, "phi2zonal_vs_kx", &
               "zonal part |<phi>_z|^2 of phi2_vs_kxky at ky = 0")
            deallocate (phi2zonal_vs_kx)
         end if
         if (write_apar2_vs_kxky .and. include_apar) then
            allocate (apar2_vs_kxky(naky, nakx))
            call fieldline_average(real(apar_vs_kykxzt * conjg(apar_vs_kykxzt)), apar2_vs_kxky)
            call write_kspectra_nc(nout, apar2_vs_kxky, "apar2_vs_kxky", "parallel vector potential")
            deallocate (apar2_vs_kxky)
         end if 
         if (write_bpar2_vs_kxky .and. include_bpar) then
            allocate (bpar2_vs_kxky(naky, nakx))
            call fieldline_average(real(bpar_vs_kykxzt * conjg(bpar_vs_kykxzt)), bpar2_vs_kxky)
            call write_kspectra_nc(nout, bpar2_vs_kxky, "bpar2_vs_kxky", "parallel magnetic field fluctuation")
            deallocate (bpar2_vs_kxky)
         end if 
         
      end if
      
      ! TODO - GA - Fix this TODO-GA
      ! if (full_flux_surface) then
      !    it = 1
	      
      !    allocate (phi2_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes))
      !    allocate (phi_swap(naky_all, ikx_max))
      !    allocate (phi2_y(ny, ikx_max, -nzgrid:nzgrid, ntubes))
      !    allocate (flxfac(ny, -nzgrid:nzgrid))
      !    allocate (phi2_mod(naky, nakx, -nzgrid:nzgrid, ntubes))

      !    phi2 = 0.0
      !    phi2_kxkyz = real(phi_out * conjg(phi_out))

      !    do iz = -nzgrid, nzgrid
      !       call swap_kxky(phi2_kxkyz(:, :, iz, it), phi_swap(:, :))
      !       call transform_ky2y(phi_swap(:, :), phi2_y(:, :, iz, it))
      !    end do

      !    flxfac = spread(delzed * dy, 1, ny) * jacob
      !    flxfac(:, -nzgrid) = 0.5 * flxfac(:, -nzgrid)
      !    flxfac(:, nzgrid) = 0.5 * flxfac(:, nzgrid)

      !    !! Area of flux annulus
      !    area = sum(flxfac) / ny 
      !    !! Ny * Area of fluxtube for ia = 1 
      !    area1 = sum(flxfac(1,:))

      !    flxfac = flxfac * area / area1**2

      !    call get_modified_fourier_coefficient(phi2_y, phi2_mod, flxfac)

      !    do iz = -nzgrid, nzgrid
      !       do ikx = 1, nakx
      !          do iky = 1, naky
      !             phi2 = phi2 + mode_fac(iky) * phi2_mod(iky, ikx, iz, it)
      !          end do
      !       end do
      !    end do
	      
      !    apar2 = 0.0 
      !    deallocate (phi2_kxkyz, phi_swap, phi2_y, flxfac, phi2_mod)
      ! else

      ! Deallocate arrays
      deallocate (phi_vs_kykxzt)
      if (include_apar) deallocate (apar_vs_kykxzt)
      if (include_bpar) deallocate (bpar_vs_kykxzt)

      ! End timer
      if (proc0) call time_message(.false., timer(:), 'Write phi')

   end subroutine write_potential_to_netcdf_file

!###############################################################################
!############################### WRITE FILES ###################################
!###############################################################################

   !=========================================================================
   !===================== WRITE POTENTIAL TO ASCII FILE =====================
   !=========================================================================
   subroutine write_potential_to_ascii_file(istep, phi2, apar2, bpar2)

      use grids_time, only: code_time

      implicit none

      integer, intent(in) :: istep
      real, intent(in) :: phi2, apar2, bpar2

      write (stdout_unit, '(i10,es14.4e3,es14.4e3,es14.4e3,es14.4e3)') istep, code_time, phi2, apar2, bpar2
      flush (stdout_unit)

   end subroutine write_potential_to_ascii_file

   !=========================================================================
   !======== WRITE POTENTIAL(Z) AT THE FINAL TIME STEP TO ASCII FILE ========
   !=========================================================================
   subroutine write_potential_to_ascii_file_atfinaltimestep

      ! Fields
      use arrays_fields, only: phi, apar, bpar
      use parameters_physics, only: include_apar, include_bpar

      ! Geometry
      USE arrays, only: kperp2
      use geometry, only: zed_eqarc

      ! Dimensions
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: aky, akx, zed0
      use grids_z, only: nzgrid, ntubes, zed

      ! Read and write files
      use file_utils, only: open_output_file
      use file_utils, only: close_output_file

      implicit none

      ! Local variables
      integer :: tmpunit
      integer :: iky, ikx, iz, it

      !-------------------------------------------------------------------------

      ! Open a new ascii file
      call open_output_file(tmpunit, '.final_fields')

      ! Write the header
      if (include_apar .and. include_bpar) then
         write (tmpunit, '(13a15)') '# z    ', 'z-zed0  ', 'aky   ', 'akx   ', &
            'real(phi) ', 'imag(phi) ', 'real(apar) ', 'imag(apar) ', &
            'real(bpar) ', 'imag(bpar) ', 'z_eqarc-zed0', 'kperp2   ', 'tube           '
      else if (include_apar) then
         write (tmpunit, '(11a15)') '# z    ', 'z-zed0  ', 'aky   ', 'akx   ', &
            'real(phi) ', 'imag(phi) ', 'real(apar) ', 'imag(apar) ', 'z_eqarc-zed0', 'kperp2   ', 'tube           '
      else if (include_bpar) then
         write (tmpunit, '(11a15)') '# z    ', 'z-zed0  ', 'aky   ', 'akx   ', &
            'real(phi) ', 'imag(phi) ', 'real(bpar) ', 'imag(bpar) ', 'z_eqarc-zed0', 'kperp2   ', 'tube           '
      else
         write (tmpunit, '(9a15)') '# z    ', 'z-zed0  ', 'aky   ', 'akx   ', &
            'real(phi) ', 'imag(phi) ', 'z_eqarc-zed0', 'kperp2   ', 'tube           '
      end if

      ! Write the final fields versus z
      do iky = 1, naky
         do ikx = 1, nakx
            do it = 1, ntubes
               do iz = -nzgrid, nzgrid
                  if (include_apar .and. include_bpar) then
                     write (tmpunit, '(12es15.4e3,i3)') zed(iz), zed(iz) - zed0(iky, ikx), aky(iky), akx(ikx), &
                        real(phi(iky, ikx, iz, it)), aimag(phi(iky, ikx, iz, it)), &
                        real(apar(iky, ikx, iz, it)), aimag(apar(iky, ikx, iz, it)), &
                        real(bpar(iky, ikx, iz, it)), aimag(bpar(iky, ikx, iz, it)), &
                        zed_eqarc(iz) - zed0(iky, ikx), kperp2(iky, ikx, it, iz), it
                   else if (include_apar) then
                     write (tmpunit, '(10es15.4e3,i3)') zed(iz), zed(iz) - zed0(iky, ikx), aky(iky), akx(ikx), &
                        real(phi(iky, ikx, iz, it)), aimag(phi(iky, ikx, iz, it)), &
                        real(apar(iky, ikx, iz, it)), aimag(apar(iky, ikx, iz, it)), &
                        zed_eqarc(iz) - zed0(iky, ikx), kperp2(iky, ikx, it, iz), it
                   else if (include_bpar) then
                     write (tmpunit, '(10es15.4e3,i3)') zed(iz), zed(iz) - zed0(iky, ikx), aky(iky), akx(ikx), &
                        real(phi(iky, ikx, iz, it)), aimag(phi(iky, ikx, iz, it)), &
                        real(bpar(iky, ikx, iz, it)), aimag(bpar(iky, ikx, iz, it)), &
                        zed_eqarc(iz) - zed0(iky, ikx), kperp2(iky, ikx, it, iz), it
                  else
                     write (tmpunit, '(8es15.4e3,i3)') zed(iz), zed(iz) - zed0(iky, ikx), aky(iky), akx(ikx), &
                        real(phi(iky, ikx, iz, it)), aimag(phi(iky, ikx, iz, it)), &
                        zed_eqarc(iz) - zed0(iky, ikx), kperp2(iky, ikx, it, iz), it
                  end if
               end do
               write (tmpunit, *)
            end do
         end do
      end do

      ! Close the ascii file
      call close_output_file(tmpunit)

   end subroutine write_potential_to_ascii_file_atfinaltimestep

   !============================================================================
   !========================== OPEN FLUXES ASCII FILE ==========================
   !============================================================================ 
   ! Open the '.fluxes' ascii files. When running a new simulation, create a new file
   ! or replace an old file. When restarting a simulation, append to the old files.
   subroutine open_potential_ascii_file(restart)

      use file_utils, only: open_output_file
      use mp, only: proc0

      implicit none

      logical, intent(in) :: restart
      logical :: overwrite

      !------------------------------------------------------------------------

      ! We only open the ascii file on the first processor
      if (.not. proc0) return
 
      ! For a new simulation <overwrite> = True since we wish to create a new ascii file.
      ! For a restart <overwrite> = False since we wish to append to the existing file.
      overwrite = .not. restart

      ! Open the '.out' files.
      call open_output_file(stdout_unit, '.out', overwrite)

      ! Write the header for the '.out' file.
      if (.not. restart) then
         write (stdout_unit, '(a10,a11,a15,a15,a15)') 'istep', 'time', '|phi|^2', '|apar|^2', '|bpar|^2' 
         write (stdout_unit, '(a)') '---------------------------------------------------------------------' 
      end if

   end subroutine open_potential_ascii_file

!###############################################################################
!############################ INITALIZE & FINALIZE #############################
!###############################################################################

   !============================================================================
   !======================== INITALIZE THE DIAGNOSTICS =========================
   !============================================================================
   subroutine init_diagnostics_potential(restart)
  
      use mp, only: proc0

      implicit none
 
      logical, intent(in) :: restart

      !-------------------------------------------------------------------------

      ! We only need the module arrays on the first processor 
      if (.not. proc0) return

      ! Open the '.out' ascii file
      call open_potential_ascii_file(restart)

   end subroutine init_diagnostics_potential

   !============================================================================
   !======================== FINALISE THE DIAGNOSTICS ==========================
   !============================================================================
   subroutine finish_diagnostics_potential

      use file_utils, only: close_output_file
      use mp, only: proc0

      implicit none

      ! We only have the module arrays on the first processor 
      if (.not. proc0) return

      ! Close the ascii file
      call close_output_file(stdout_unit)

      ! Write potential(z) at the last time step to an ascii file
      call write_potential_to_ascii_file_atfinaltimestep

   end subroutine finish_diagnostics_potential

end module diagnostics_potential
