!###############################################################################
!                         CALCULATIONS - VOLUME AVERAGES                                                    
!###############################################################################
! This module is used for spacial averages. This has fieldline integrals, and 
! volume integrals
!###############################################################################
module calculations_volume_averages

   ! Make routines available to other modules
   public :: init_volume_averages, finish_volume_averages
   
   ! Make parameters available to other modules
   public :: fieldline_average
   public :: volume_average
   public :: flux_surface_average_ffs
   public :: mode_fac
   public :: jacobian_ky
   public :: volume_total

   private

   interface fieldline_average
      module procedure fieldline_average_real
      module procedure fieldline_average_complex
   end interface

   ! In volume averages we count each ky-mode twice, since we only evolve
   ! positive ky-values due to the reality condition: phi[ikx,iky] = conj(phi)[-ikx,-iky]
   ! Only the ky=0 mode needs to be counted only once. <mode_fac> contains this factor
   real, dimension(:), allocatable :: mode_fac

   !> Flux-tube volume per kx: sum over zed of dVolume. Valid only when dVolume
   !> does not depend on kx, i.e. without radial_variation and without a full
   !> flux surface; the free-energy diagnostic uses it to normalise its per-mode
   !> arrays.
   real :: volume_total
   
   ! Fourier coefficients in y of the Jacobian;
   ! needed for full flux surface simulations
   complex, dimension(:, :), allocatable :: jacobian_ky

contains

!###############################################################################
!######################### INITIALISE VOLUME AVERAGES ##########################
!############################################################################### 

   !****************************************************************************
   !                         Initialise volume averages                         
   !****************************************************************************
   subroutine init_volume_averages

      use grids_z, only: nzgrid, nztot, delzed
      use grids_kxky, only: nalpha, nakx, naky
      use grids_kxky, only: rho_d_clamped, aky
      use geometry, only: geo_surf, drhodpsip
      use geometry, only: geo_surf, jacob, djacdrho, q_as_x, dVolume
      use parameters_physics, only: full_flux_surface, radial_variation

      implicit none

      real :: dqdrho

      !----------------------------------------------------------------------

      ! In volume averages we count each ky-mode twice, since we only evolve
      ! positive ky-values due to the reality condition: phi[ikx,iky] = conj(phi)[-ikx,-iky]
      ! Only the ky=0 mode needs to be counted only once
      if (.not. allocated(mode_fac)) then
         allocate (mode_fac(naky)); mode_fac = 2.0
         if (aky(1) < epsilon(0.)) mode_fac(1) = 1.0
      end if
      
      ! Initialise full flux surface volume averages
      if (full_flux_surface) then
         call init_flux_surface_average_ffs
      end if

      ! Factor in the Jacobian used if x = q
      dqdrho = geo_surf%shat * geo_surf%qinp / geo_surf%rhoc
      
      ! Allocate arrays
      if (.not. allocated(dVolume)) allocate (dVolume(nalpha, nakx, -nzgrid:nzgrid))

      ! dVolume contains the volume element jacob, which may vary with x or alpha
      ! NB: dVolume does not contain the factor dx, as this should always be uniform
      dVolume = spread(jacob * spread(delzed, 1, nalpha), 2, nakx)
      if (q_as_x) then
         dVolume = dVolume / (dqdrho * drhodpsip)
      end if

      ! Radial variation
      if (radial_variation) then
         if (q_as_x) then
            dVolume = dVolume * (1.+spread(spread(rho_d_clamped, 1, nalpha), 3, nztot) &
               * (spread(djacdrho / jacob, 2, nakx) - geo_surf%d2qdr2 / dqdrho &
                  + geo_surf%d2psidr2 * drhodpsip))
         else
            dVolume = dVolume * (1.+spread(spread(rho_d_clamped, 1, nalpha), 3, nztot) &
               * spread(djacdrho / jacob, 2, nakx))
         end if
      end if

      ! Avoid double counting at the zed boundaries
      dVolume(:, :, -nzgrid) = 0.5 * dVolume(:, :, -nzgrid)
      dVolume(:, :, nzgrid) = 0.5 * dVolume(:, :, nzgrid)

      ! Flux-tube volume per kx (valid without radial variation / FFS).
      volume_total = sum(dVolume(1, 1, :))

   end subroutine init_volume_averages
   
   !****************************************************************************
   !                Initialise full-flux-surface volume averages                
   !****************************************************************************
   subroutine init_flux_surface_average_ffs

      use grids_z, only: nzgrid
      use grids_kxky, only: naky
      use grids_extended_zgrid, only: periodic
      use geometry, only: jacob
      use calculations_transforms, only: transform_alpha2kalpha

      implicit none

      integer :: iz

      !----------------------------------------------------------------------

      ! Allocate arrays
      if (.not. allocated(jacobian_ky)) allocate (jacobian_ky(naky, -nzgrid:nzgrid))

      ! Calculate the Fourier coefficients in y of the Jacobian
      ! This is needed in the computation of the flux surface average of phi
      do iz = -nzgrid, nzgrid
         call transform_alpha2kalpha(jacob(:, iz), jacobian_ky(:, iz))
      end do
      where (periodic)
         jacobian_ky(:, nzgrid) = 0.0
      end where

   end subroutine init_flux_surface_average_ffs

!###############################################################################
!########################### FINISH VOLUME AVERAGES ############################
!############################################################################### 

   subroutine finish_volume_averages

      use geometry, only: dVolume
      use parameters_physics, only: full_flux_surface

      implicit none

      !----------------------------------------------------------------------

      if (allocated(mode_fac)) deallocate (mode_fac)
      if (allocated(dVolume)) deallocate (dVolume)
      if (full_flux_surface) then
         if (allocated(jacobian_ky)) deallocate (jacobian_ky)
      end if

   end subroutine finish_volume_averages

!###############################################################################
!################################# CALCULATIONS ################################
!############################################################################### 

   !****************************************************************************
   !                        Fieldline Average - Real
   !****************************************************************************
   subroutine fieldline_average_real(unavg, avg)

      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: nakx, naky
      use geometry, only: dl_over_b

      implicit none

      real, dimension(:, :, -nzgrid:, :), intent(in) :: unavg
      real, dimension(:, :), intent(out) :: avg

      integer :: it, ia

      !----------------------------------------------------------------------

      ia = 1

      avg = 0.0
      do it = 1, ntubes
         avg = avg + sum(spread(spread(dl_over_b(ia, :), 1, naky), 2, nakx) * unavg(:, :, :, it), dim=3)
      end do
      avg = avg / real(ntubes)

   end subroutine fieldline_average_real

   !****************************************************************************
   !                         Fieldline Average - Complex
   !****************************************************************************
   subroutine fieldline_average_complex(unavg, avg)

      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: nakx, naky
      use geometry, only: dl_over_b

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in) :: unavg
      complex, dimension(:, :), intent(out) :: avg

      integer :: it, ia

      !----------------------------------------------------------------------

      ia = 1

      avg = 0.0
      do it = 1, ntubes
         avg = avg + sum(spread(spread(dl_over_b(ia, :), 1, naky), 2, nakx) * unavg(:, :, :, it), dim=3)
      end do
      avg = avg / real(ntubes)

   end subroutine fieldline_average_complex

   !****************************************************************************
   !                                Volume Average
   !****************************************************************************
   subroutine volume_average(unavg, avg)

      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx
      use geometry, only: dl_over_b

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in) :: unavg
      real, intent(out) :: avg

      integer :: iky, ikx, iz, it, ia

      !----------------------------------------------------------------------

      ia = 1

      avg = 0.
      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ikx = 1, nakx
               do iky = 1, naky
                  avg = avg + real(unavg(iky, ikx, iz, it) * conjg(unavg(iky, ikx, iz, it))) * mode_fac(iky) * dl_over_b(ia, iz)
               end do
            end do
         end do
      end do

      avg = avg / real(ntubes)

   end subroutine volume_average

   !****************************************************************************
   !                             Flux Surface Average
   !****************************************************************************
   subroutine flux_surface_average_ffs(no_fsa, fsa)

      use grids_z, only: nzgrid, delzed 
      use grids_kxky, only: naky, naky_all 

      implicit none

      complex, dimension(:, -nzgrid:), intent(in) :: no_fsa
      complex, intent(out) :: fsa

      integer :: iky, ikymod
      complex :: area

      !----------------------------------------------------------------------

      ! The normalising factor int dy dz Jacobian
      area = 0.0
      fsa = 0.0
      
      ! Get contribution from negative ky values
      ! For no_fsa, iky=1 corresponds to -kymax, and iky=naky-1 to -dky
      do iky = 1, naky - 1
         ! jacobian_ky only defined for positive ky values
         ! use reality of the jacobian to fill in negative ky values
         ! i.e., jacobian_ky(-ky) = conjg(jacobian_ky(ky))
         ! ikymod runs from naky down to 2, which corresponds
         ! to ky values in jacobian_ky from kymax down to dky
         ikymod = naky - iky + 1
         ! for each ky, add the integral over zed
         fsa = fsa + sum(delzed * no_fsa(iky, :) * jacobian_ky(ikymod, :))
         area = area + sum(delzed * jacobian_ky(ikymod, :))
      end do
      
      ! Get contribution from zero and positive ky values
      ! iky = naky correspond to ky=0 for no_fsa and iky=naky_all to ky=kymax
      do iky = naky, naky_all
         ! ikymod runs from 1 to naky
         ! ikymod = 1 corresponds to ky=0 for jacobian_ky and ikymod=naky to ky=kymax
         ikymod = iky - naky + 1
         ! for each ky, add the integral over zed
         fsa = fsa + sum(delzed * no_fsa(iky, :) * conjg(jacobian_ky(ikymod, :)))
         ! TODO-GA: WARNING: Possible change of value in conversion from COMPLEX(8) to REAL(8)
         area = area + sum(delzed * jacobian_ky(ikymod, :))
      end do
      
      ! Normalise by the flux surface area
      fsa = fsa / area

   end subroutine flux_surface_average_ffs

end module calculations_volume_averages
