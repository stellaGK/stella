!###############################################################################
!#################### CALCULATIONS - ADD EXPLICIT TERMS ########################
!###############################################################################
! 
! This module is used in the following subroutines, to add factor*field
! to the right-hand-side of the gyrokinetic equation, at one ivmu point
! (flux tube) or looping over ivmu (full flux surface).
!     - advance_wdrift_and_wstar_explicit_flux_tube
!     - advance_wdriftx_explicit (full flux surface)
!     - advance_wdrifty_explicit (full flux surface)
!     - advance_wstar_explicit_ffs
! 
!###############################################################################
module calculations_add_explicit_terms

   implicit none
   
   ! Make these routine available
   public :: add_explicit_term
   public :: add_explicit_term_ffs

   private

contains

   !****************************************************************************
   !                               Add explicit term
   !****************************************************************************
   ! Add pre_factor*g to src at a single (vpa,mu,s) point ivmu, where g has the
   ! size (ky,kx,z,tube) of one ivmu point
   subroutine add_explicit_term(ivmu, g, pre_factor, src)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx

      implicit none

      ! Arguments
      integer, intent(in) :: ivmu
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: g
      real, dimension(-nzgrid:, vmu_lo%llim_proc:), intent(in) :: pre_factor
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: src

      ! Local variables
      integer :: iky, ikx, iz, it

      !-------------------------------------------------------------------------

      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ikx = 1, nakx
               do iky = 1, naky
                  src(iky, ikx, iz, it, ivmu) = src(iky, ikx, iz, it, ivmu) + pre_factor(iz, ivmu) * g(iky, ikx, iz, it)
               end do
            end do
         end do
      end do

   end subroutine add_explicit_term

   !****************************************************************************
   !                       Add explicit term - FFS
   !****************************************************************************
   ! add vM . grad y d<phi>/dy or vM . grad x d<phi>/dx (or equivalents with g) or omega_* * d<phi>/dy term to RHS of GK equation
   subroutine add_explicit_term_ffs(g, pre_factor, src)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: ikx_max, nalpha

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g
      real, dimension(:, -nzgrid:, vmu_lo%llim_proc:), intent(in) :: pre_factor
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: src

      ! Local variables
      integer :: ivmu
      integer :: ia, ikx, iz, it

      !-------------------------------------------------------------------------

      !$omp parallel default(none) &
      !$omp firstprivate(vmu_lo, nzgrid, ntubes, ikx_max, nalpha) &
      !$omp private(ivmu, it, iz, ikx, ia) &
      !$omp shared(g, src, pre_factor)
      !$omp do collapse(3)
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         do it = 1, ntubes
            do iz = -nzgrid, nzgrid
               do ikx = 1, ikx_max
                  do ia = 1, nalpha
                     src(ia, ikx, iz, it, ivmu) = src(ia, ikx, iz, it, ivmu) + pre_factor(ia, iz, ivmu) * g(ia, ikx, iz, it, ivmu)
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine add_explicit_term_ffs

end module calculations_add_explicit_terms
