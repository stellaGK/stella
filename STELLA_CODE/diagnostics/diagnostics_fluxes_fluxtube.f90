!###############################################################################
!####################### CALCULATE FLUXES IN A FLUXTUBE ########################
!###############################################################################
! 
! Routines for calculating and writing the turbulent fluxes.
! 
! 
! DEFINITION DISTRIBUTION FUNCTION
! --------------------------------
! δf = h - Zs*e/Ts * phi * F0
! h = <h>_gyroaverage
! g = <delta f>_gyroaverage 
! g = h - Zs*e/Ts * <phi>_gyroaverage * F0 
! δf = g + Zs*e/Ts * (<phi>_gyroaverage - phi) * F0
! 
! 
! DEFINITIONS FLUXES
! ------------------ 
! The particle flux is the first order moment of the fluctuating distribution function, 
!     Gamma_s = δn_s * vec{upar}_s = int (δf) * vec{v} dvec{v}
! 
! The radial component of the particle flux, along ∇ψ, is defined as 
!     Gamma_s,radial = 1/<|∇ψ|>_ψ < int (vec{v_Es} . ∇ψ ) δf  dvec{v} >_ψ
! 
! In stella we calculate the flux surface averaged radial component of the particle flux
!     pflux(kx,ky,s) = <Re[Gamma_s,radial]>_ψ 
!        = -(1/C)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ int J*(Im[conj(phi)*δf*J0])*dz / int(J*dz) 
!        = -(1/C)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) * int(Im[conj(phi) * (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ (δf*J0) ])*J*dz ) / int(J*dz) 
!        = sum_z (-(1/C)(k̃_y/2) * ñ_s * Im[conj(phi)*integrate_vmu(δf*J0)]*J*dz) / (sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ
! 
! The expression for the heat flux and the momentum flux are similar and we can write,
!     flux(kx,ky,s) = sum_z ( -(1/C)*(k̃_y/2) * CONSTANT * Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)] * NORM ) 
!                   = CONSTANT * get_one_flux(norm, velocityintegrand_vs_vpamu, phi)
! 
! Here NORM is a function of <z> and takes care of the flux surface average (or field line average) + a factor 1/<|tilde{∇}ρ>_ζ
! The extra factor 1/<|tilde{∇}ρ>_ζ is included if <flux_norm> = True, otherwise it is not included.
!     NORM(iz) = J[iz]*delzed[iz]/(sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ = < . >_ψ[iz] / <|tilde{∇}ρ>_ζ
! 
!            CONSTANT       VELOCITY_INTEGRAND
! pflux:       ñ_s                δf*J0 
! qflux:     ñ_s*T̃_s            δf*J0*v^2 
! vflux:   ñ_s*√(m̃_s*T̃_s)    δf*J0*vpa*R*Btor/B - i*δf*J1*ky*vperp^2*rho*(gradx_dot_grady*shat+theta0*gradx_dot_gradx*shat^2)*(sqrt(T*m)/Z)/(q*shat*B^2))
!  
! Note that for pflux and qflux, we can replace δf by g or h in the integrand.
! This has been tested numerically, and gives the same fluxes.
!###############################################################################
module diagnostics_fluxes_fluxtube

   ! Load debug flags
   use debug_flags, only: debug => diagnostics_fluxes_fluxtube_debug
  
   implicit none
   
   ! Make routines available to other modules
   public :: calculate_fluxes_fluxtube
   public :: pflux_vs_sf, qflux_vs_sf

   private

   ! The particle and heat flux of each species split into the contributions of phi, A_par and B_par: flux_vs_sf(s, field) with
   ! field = 1, 2, 3 for phi, apar, bpar; flux_vs_s is their sum
   real, dimension(:, :), allocatable :: pflux_vs_sf, qflux_vs_sf

contains

!###############################################################################
!############################### CALCULATE FLUXES ##############################
!###############################################################################
 
   !============================================================================
   !====================== CALCULATE ONE FLUX(KX,KY,Z,S) =======================
   !============================================================================
   ! In stella we calculate the flux surface averaged radial component of the particle flux
   !     pflux(kx,ky,s) = <Re[Gamma_s,radial]>_ψ 
   !        = -sgn(psi_t)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ int J*(Im[conj(phi)*δf*J0])*dz / int(J*dz) 
   !        = -sgn(psi_t)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) * int(Im[conj(phi) * (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ (δf*J0) ])*J*dz ) / int(J*dz) 
   !        = sum_z (-sgn(psi_t)(k̃_y/2) * ñ_s * Im[conj(phi)*integrate_vmu(δf*J0)]*J*dz) / (sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ
   ! 
   ! The expression for the heat flux and the momentum flux are similar and we can write,
   !     flux(kx,ky,s) = sum_z ( -sgn(psi_t)*(k̃_y/2) * CONSTANT * Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)] * NORM ) 
   !                   = CONSTANT * get_one_flux(norm, velocityintegrand_vs_vpamu, phi)
   ! 
   ! Here NORM is a function of <z> and takes care of the flux surface average (or field line average) + a factor 1/<|tilde{∇}ρ>_ζ
   ! The extra factor 1/<|tilde{∇}ρ>_ζ is included if <flux_norm> = True, otherwise it is not included.
   !     NORM(iz) = J[iz]*delzed[iz]/(sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ = < . >_ψ[iz] / <|tilde{∇}ρ>_ζ
   ! 
   !            CONSTANT       VELOCITY_INTEGRAND
   ! pflux:       ñ_s                δf*J0 
   ! qflux:     ñ_s*T̃_s            δf*J0*v^2 
   ! vflux:   ñ_s*√(m̃_s*T̃_s)    δf*J0*vpa*R*Btor/B - i*δf*J1*ky*vperp^2*rho*(gradx_dot_grady*shat+theta0*gradx_dot_gradx*shat^2)*(sqrt(T*m)/Z)/(q*shat*B^2))
   ! 
   ! For <flux>(s) we integrate over all the z-points so we need to add the factor <fluxnorm_vs_z> = < . >_ψ / <∇̃ρ>_ψ
   ! For <flux>(ky,kx,z,t,s) we do not integrate over z so we only add the factor 1/<∇̃ρ>_ψ 
   !  
   ! This subroutine assumes that the trubulent component of the distribution function, δf, is passed in.
   ! We know that δf = h - Zs*e/Ts * phi * F0, assuming now that h = <h>_gyroaverage and defining g = <delta f>_gyroaverage 
   ! we have g = h - Zs*e/Ts * <phi>_gyroaverage * F0 and δf = g + Zs*e/Ts * (<phi>_gyroaverage - phi) * F0   
   ! It's been tested numerically, and whether we give <g>, <h> or <δf> does not make a difference for 
   ! <qflux> or <pflux>, but it does matter for <vflux>! Only <δf> is the correct options for <vflux> TODO is it? 
   !============================================================================
   subroutine calculate_fluxes_fluxtube(df_vs_vpamuikxkyzs, pflux_vs_s, vflux_vs_s, qflux_vs_s, &
      pflux_vs_kxkyzts, vflux_vs_kxkyzts, qflux_vs_kxkyzts, pflux_vs_kxkys, vflux_vs_kxkys, qflux_vs_kxkys)

      ! Flags
      use parameters_physics, only: include_apar, include_bpar
      use parameters_diagnostics, only: flux_norm
      
      ! Input file
      use parameters_diagnostics, only: write_fluxes_kxkyz
      use parameters_diagnostics, only: write_fluxes_kxky

      ! Data 
      use arrays_fields, only: phi, apar, bpar
      use parameters_physics, only: fphi
      
      ! Geometry 
      use geometry, only: geo_surf
      use geometry, only: grady_dot_grady, gradx_dot_grady, gradx_dot_gradx
      use geometry, only: gradzeta_gradx_R2overB2
      use geometry, only: gradzeta_grady_R2overB2
      use geometry, only: b_dot_gradzeta_RR
      use geometry, only: clebsch_factor, dxdpsi, dydalpha
      use geometry, only: one_over_nablarho
      use geometry, only: fluxnorm_vs_z
      
      ! Dimensions
      use grids_velocity, only: vperp2, vpa, mu
      use grids_velocity, only: nvpa, nmu
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: aky, theta0
      use grids_species, only: spec, nspec

      ! Calculations
      use calculations_volume_averages, only: fieldline_average
      use calculations_gyro_averages, only: gyro_average, gyro_average_j1
      use constants, only: zi

      ! Routines
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx, kxkyz_lo
      use mp, only: sum_reduce

      implicit none

      ! We receive the distribution function <δf>(vpa,mu,i[kx,ky,z,s]) 
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: df_vs_vpamuikxkyzs

      ! Return the fluxes in the flux tube 
      real, dimension(:, :, -nzgrid:, :, :), intent(out) :: pflux_vs_kxkyzts, vflux_vs_kxkyzts, qflux_vs_kxkyzts
      real, dimension(:, :, :), intent(out) :: pflux_vs_kxkys, vflux_vs_kxkys, qflux_vs_kxkys
      real, dimension(:), intent(out) :: pflux_vs_s, vflux_vs_s, qflux_vs_s

      ! Local variables
      complex, dimension(:, :), allocatable :: velocityintegrand_vs_vpamu, temp1_vs_vpamu, temp2_vs_vpamu
      integer :: ikxkyz, iky, ikx, iz, it, is, ia, ifield
      logical :: write_vs_kxkyz
      real :: prefac, bhat_factor

      !-------------------------------------------------------------------------

      ! Allocate arrays
      allocate (velocityintegrand_vs_vpamu(nvpa, nmu), temp1_vs_vpamu(nvpa, nmu), temp2_vs_vpamu(nvpa, nmu))
      
      ! Track the code 
      if (debug) write (*, *) 'diagnostics::diagnostics_fluxes_fluxtube::calculate_fluxes_fluxtube'

      ! Make sure that the ararys we will fill are empty
      pflux_vs_s = 0.; vflux_vs_s = 0.; qflux_vs_s = 0.
      pflux_vs_kxkyzts = 0.; vflux_vs_kxkyzts = 0.; qflux_vs_kxkyzts = 0.
      if (.not. allocated(pflux_vs_sf)) allocate (pflux_vs_sf(nspec, 3), qflux_vs_sf(nspec, 3))
      pflux_vs_sf = 0.; qflux_vs_sf = 0.

      ! Define the factor in front of the defintion of the fluxes
      ! If <flux_norm> = True, we include the factor <∇̃ρ>_ψ in the flux definition, otherwise we ignore it 
      ! 1/<∇̃ρ>_ψ = int dV / int ∇̃ρ dV = sum(jacob[iz]*delzed[iz]) / sum(grho[iz]*jacob[iz]*delzed[iz])
      ! If <flux_norm> = False:  fluxnorm_vs_z[iz] = < . >_ψ = jacob[iz]*delzed[iz] / sum(jacob[iz]*delzed[iz])
      ! If <flux_norm> = True:   fluxnorm_vs_z[iz] = < . >_ψ / <∇̃ρ>_ψ = jacob[iz]*delzed[iz] / sum(grho[iz]*jacob[iz]*delzed[iz]) 
      if (flux_norm) prefac = one_over_nablarho
      if (.not. flux_norm) prefac = 1.0

      ! We only have one flux tube since <radial_variation> = False
      ia = 1
      
      ! We need to calculate fluxes(kx,ky,z,s,t) both for <write_fluxes_kxkyz> and 
      ! <write_fluxes_kxky> since the latter will field line average fluxes(kx,ky,z,s,t)
      ! If both are false only fluxes(s,t) are calculated.
      write_vs_kxkyz = write_fluxes_kxkyz .or. write_fluxes_kxky

      ! The perpendicular part of the momentum flux contains (b x k) . ∇ζ, with the unit vector b = B/B
      ! We have B = <clebsch_factor> ∇ψ x ∇α and ∇x x ∇y = <dxdpsi> <dydalpha> ∇ψ x ∇α (in normalised units),
      ! so that b = <bhat_factor> (∇x x ∇y) / B with <bhat_factor> = <clebsch_factor> / (<dxdpsi> <dydalpha>)
      ! The sign of <bhat_factor> changes with the sign of B, e.g., <bhat_factor> = -1 for Miller,
      ! and <bhat_factor> = sgn(psi_t) for VMEC with <radial_coordinate> = 'sgn(psi_t) psi_t'
      bhat_factor = clebsch_factor / (dxdpsi * dydalpha)

      !===================================
      !           ELECTROSTATIC           
      !===================================
      ! Get electrostatic contributions to the fluxes
      ! TODO heat flux and particle flux should be the same with g or h, test both options!
      if (debug) write (*, *) 'diagnostics::diagnostics_fluxes_fluxtube::calculate_fluxes_fluxtube::phi'
      if (fphi > epsilon(0.0)) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc

            ! Get the (kx,ky,z,tube,s) indices on this processor
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            ! For the particle flux we have <VELOCITY_INTEGRAND>(vpa,mu) = h(mu,vpa)*J0 
            ! Add the contribution (-sgn(psi_t)*(k̃_y/2)*Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)]*NORM) to the particle flux 
            call gyro_average(df_vs_vpamuikxkyzs(:, :, ikxkyz), ikxkyz, velocityintegrand_vs_vpamu)
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, phi(iky, ikx, iz, it), pflux_vs_sf(is, 1))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, & 
                  phi(iky, ikx, iz, it), pflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! For the heat flux we have <VELOCITY_INTEGRAND>(vpa,mu) = h(mu,vpa)*J0*v^2
            ! Add the contribution (-sgn(psi_t)*(k̃_y/2)*Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)]*NORM) to the heat flux 
            velocityintegrand_vs_vpamu = velocityintegrand_vs_vpamu * (spread(vpa**2, 2, nmu) + spread(vperp2(1, iz, :), 1, nvpa))
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, phi(iky, ikx, iz, it), qflux_vs_sf(is, 1))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, &
                  phi(iky, ikx, iz, it), qflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! For the parallel (first term) and perpendicular (second term) component of the momentum flux we have,
            ! <VELOCITY_INTEGRAND>(vpa,mu) = δf*J0*vpa*(b.∇ζ)*R^2 + i*δf*(J1/x)*vperp^2*(sqrt(T*m)/Z)*(R^2/B)*(b x k).∇ζ
            ! with k = kx ∇x + ky ∇y, kx = theta0*shat*ky and b = <bhat_factor> (∇x x ∇y) / B, so that
            ! (R^2/B)*(b x k).∇ζ = <bhat_factor>*ky*(R^2/B^2)*[(∇ζ.∇y)*(gradx_dot_grady+theta0*shat*gradx_dot_gradx)
            !        - (∇ζ.∇x)*(theta0*shat*gradx_dot_grady+grady_dot_grady)]
            ! Both terms change sign with B, so that the momentum flux does not change when B is reversed
            
            ! First add the parallel component of the momentum flux: δf*J0*vpa*(b.∇ζ)*R^2 
            velocityintegrand_vs_vpamu = df_vs_vpamuikxkyzs(:, :, ikxkyz) * spread(vpa, 2, nmu) * b_dot_gradzeta_RR(ia, iz)
            call gyro_average(velocityintegrand_vs_vpamu, ikxkyz, temp1_vs_vpamu)
            
            ! Next add the perpendicular component
            ! NOTE: For the non-twisting flux tube (boundary_option = 'non-twisting') this still uses
            ! the grid kx through theta0(iky, ikx), not the ballooning kx = akx + kx_shift(iky, iz),
            ! so the momentum flux is not exact there. The heat and particle fluxes are fine.
            velocityintegrand_vs_vpamu = bhat_factor * df_vs_vpamuikxkyzs(:, :, ikxkyz) * spread(vperp2(ia, iz, :), 1, nvpa) * spec(is)%smz &
                    * zi * aky(iky) * (gradzeta_grady_R2overB2(ia, iz) *  &
                    (gradx_dot_grady(ia, iz) + theta0(iky, ikx) * gradx_dot_gradx (ia, iz) * geo_surf%shat) &
                    - gradzeta_gradx_R2overB2(ia, iz) * (theta0(iky, ikx) * gradx_dot_grady(ia, iz) * geo_surf%shat + grady_dot_grady(ia, iz)))
            call gyro_average_j1(velocityintegrand_vs_vpamu, ikxkyz, temp2_vs_vpamu)
            
            ! Sum parallel and perpendicular components together
            velocityintegrand_vs_vpamu = temp1_vs_vpamu + temp2_vs_vpamu

            ! Add the contribution (-sgn(psi_t)*(k̃_y/2)*Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)]*NORM) to the momentum flux
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, phi(iky, ikx, iz, it), vflux_vs_s(is))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, &
               phi(iky, ikx, iz, it), vflux_vs_kxkyzts(iky, ikx, iz, it, is))

         end do
      end if

      !===================================
      !          ELECTROMAGNETIC    
      !===================================
      if (debug) write (*, *) 'diagnostics::diagnostics_fluxes_fluxtube::calculate_fluxes_fluxtube::apar'
      if (include_apar) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            ! Apar contribution to particle flux
            temp1_vs_vpamu = -2.0*df_vs_vpamuikxkyzs(:, :, ikxkyz) * spec(is)%stm * spread(vpa, 2, nmu)
            call gyro_average(temp1_vs_vpamu, ikxkyz, velocityintegrand_vs_vpamu)
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, apar(iky, ikx, iz, it), pflux_vs_sf(is, 2))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, & 
               apar(iky, ikx, iz, it), pflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! Apar contribution to heat flux
            velocityintegrand_vs_vpamu = velocityintegrand_vs_vpamu * (spread(vpa**2, 2, nmu) + spread(vperp2(ia, iz, :), 1, nvpa))
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, apar(iky, ikx, iz, it), qflux_vs_sf(is, 2))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, & 
               apar(iky, ikx, iz, it), qflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! TODO -- NEED TO ADD IN CONTRIBUTION FROM BOLTZMANN PIECE !! Only valid for axis-symmetric devices now
            ! Apar contribution to the parallel (first term) and perpendicular (second term) component of the momentum flux,
            ! which is the phi contribution with phi replaced by -2*stm*vpa*apar
            ! NOTE: theta0 is not exact for the non-twisting flux tube, see the phi contribution above
            velocityintegrand_vs_vpamu = -2.0*spread(vpa**2, 2, nmu) * spec(is)%stm * df_vs_vpamuikxkyzs(:, :, ikxkyz) &
                    * b_dot_gradzeta_RR(ia, iz)
            call gyro_average(velocityintegrand_vs_vpamu, ikxkyz, temp1_vs_vpamu)
            velocityintegrand_vs_vpamu = -2.0*spread(vpa, 2, nmu) * spec(is)%stm * df_vs_vpamuikxkyzs(:, :, ikxkyz) &
                    * bhat_factor * zi * aky(iky) * spread(vperp2(ia, iz, :), 1, nvpa) * spec(is)%smz &
                    * (gradzeta_grady_R2overB2(ia, iz) * (gradx_dot_grady(ia, iz) + theta0(iky, ikx) * gradx_dot_gradx(ia, iz) * geo_surf%shat) &
                    - gradzeta_gradx_R2overB2(ia, iz) * (theta0(iky, ikx) * gradx_dot_grady(ia, iz) * geo_surf%shat + grady_dot_grady(ia, iz)))
            call gyro_average_j1(velocityintegrand_vs_vpamu, ikxkyz, temp2_vs_vpamu)
            velocityintegrand_vs_vpamu = temp1_vs_vpamu + temp2_vs_vpamu
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, apar(iky, ikx, iz, it), vflux_vs_s(is))
            if (write_vs_kxkyz) call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, & 
               apar(iky, ikx, iz, it), vflux_vs_kxkyzts(iky, ikx, iz, it, is))

         end do
      end if
      
      
      if (debug) write (*, *) 'diagnostics::diagnostics_fluxes_fluxtube::calculate_fluxes_fluxtube::bpar'
      if (include_bpar) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            ! Bpar contribution to particle flux
            temp1_vs_vpamu = 4.0 * df_vs_vpamuikxkyzs(:, :, ikxkyz) * spec(is)%tz * spread(mu, 1, nvpa)
            call gyro_average_j1(temp1_vs_vpamu, ikxkyz, velocityintegrand_vs_vpamu)
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), pflux_vs_sf(is, 3))
            call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), pflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! Bpar contribution to heat flux
            velocityintegrand_vs_vpamu = velocityintegrand_vs_vpamu * (spread(vpa**2, 2, nmu) + spread(vperp2(ia, iz, :), 1, nvpa))
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), qflux_vs_sf(is, 3))
            call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), qflux_vs_kxkyzts(iky, ikx, iz, it, is))

            ! Bpar contribution to momentum flux
            ! NOT SUPPORTED, REQUIRES d J1(x)/ d x 
            velocityintegrand_vs_vpamu = 4.0 * spec(is)%tz * spread(mu, 1, nvpa) * df_vs_vpamuikxkyzs(:, :, ikxkyz) &
                    * spread(vpa, 2, nmu) * b_dot_gradzeta_RR(ia, iz)
            call gyro_average_j1(velocityintegrand_vs_vpamu, ikxkyz, temp1_vs_vpamu)
            temp2_vs_vpamu = 0.0
            velocityintegrand_vs_vpamu = temp1_vs_vpamu + temp2_vs_vpamu
            call get_one_flux(iky, iz, fluxnorm_vs_z(iz), velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), vflux_vs_s(is)) 
            call get_one_flux(iky, iz, prefac, velocityintegrand_vs_vpamu, bpar(iky, ikx, iz, it), vflux_vs_kxkyzts(iky, ikx, iz, it, is))
         end do
      end if

      ! The particle and heat fluxes are the sums of the contributions of phi, A_par and B_par
      pflux_vs_s = sum(pflux_vs_sf, dim=2)
      qflux_vs_s = sum(qflux_vs_sf, dim=2)

      ! Sum the values on all processors and send them to <proc0>
      call sum_reduce(pflux_vs_s, 0)
      call sum_reduce(qflux_vs_s, 0)
      call sum_reduce(vflux_vs_s, 0)
      call sum_reduce(pflux_vs_sf, 0)
      call sum_reduce(qflux_vs_sf, 0)

      ! Add the CONSTANT to the fluxes (ñ_s for pflux; ñ_s*T̃_s for qflux and ñ_s*√(m̃_s*T̃_s) for vflux) 
      pflux_vs_s = pflux_vs_s * spec%dens_psi0
      qflux_vs_s = qflux_vs_s * spec%dens_psi0 * spec%temp_psi0
      vflux_vs_s = vflux_vs_s * spec%dens_psi0 * sqrt(spec%mass * spec%temp_psi0)
      do ifield = 1, 3
         pflux_vs_sf(:, ifield) = pflux_vs_sf(:, ifield) * spec%dens_psi0 / real(ntubes)
         qflux_vs_sf(:, ifield) = qflux_vs_sf(:, ifield) * spec%dens_psi0 * spec%temp_psi0 / real(ntubes)
      end do

      ! Normalise to account for contributions from multiple flux tubes in a flux tube train
      pflux_vs_s = pflux_vs_s / real(ntubes)
      qflux_vs_s = qflux_vs_s / real(ntubes)
      vflux_vs_s = vflux_vs_s / real(ntubes)

      ! Sum the values on all processors and send them to <proc0>
      call sum_reduce(pflux_vs_kxkyzts, 0)
      call sum_reduce(qflux_vs_kxkyzts, 0)
      call sum_reduce(vflux_vs_kxkyzts, 0) 

      ! Add the CONSTANT to the fluxes (ñ_s for pflux; ñ_s*T̃_s for qflux and ñ_s*√(m̃_s*T̃_s) for vflux) 
      do is = 1, nspec
         pflux_vs_kxkyzts(:, :, :, :, is) = pflux_vs_kxkyzts(:, :, :, :, is) * spec(is)%dens_psi0
         qflux_vs_kxkyzts(:, :, :, :, is) = qflux_vs_kxkyzts(:, :, :, :, is) * spec(is)%dens_psi0 * spec(is)%temp_psi0
         vflux_vs_kxkyzts(:, :, :, :, is) = vflux_vs_kxkyzts(:, :, :, :, is) * spec(is)%dens_psi0 * sqrt(spec(is)%mass * spec(is)%temp_psi0)
      end do

      ! Field line average will average over <z> and <tube> 
      if (write_fluxes_kxky) then 
         do is = 1, nspec
            call fieldline_average(pflux_vs_kxkyzts(:, :, :, :, is), pflux_vs_kxkys(:, :, is))
            call fieldline_average(qflux_vs_kxkyzts(:, :, :, :, is), qflux_vs_kxkys(:, :, is))
            call fieldline_average(vflux_vs_kxkyzts(:, :, :, :, is), vflux_vs_kxkys(:, :, is)) 
         end do
      end if

      ! Deallocate the arrays
      deallocate (velocityintegrand_vs_vpamu, temp1_vs_vpamu, temp2_vs_vpamu)
      
      ! Track code
      if (debug) write (*, *) 'diagnostics::diagnostics_fluxes_fluxtube::calculate_fluxes_fluxtube::finished'

   end subroutine calculate_fluxes_fluxtube

   !============================================================================
   !==================== CALCULATE ONE FLUX(iKX,iKY,iZ,iS) =====================
   !============================================================================
   ! For example, the flux surface averaged particle flux in the radial direction is defined as,
   ! 
   !     pflux(kx,ky,s) = <Re[Gamma_s,radial]>_ψ 
   !        = -sgn(psi_t)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ int J*(Im[conj(phi)*δf*J0])*dz / int(J*dz) 
   !        = -sgn(psi_t)(ñ_s/2)(k̃_y/<∇̃ρ>_zeta) * int(Im[conj(phi) * (2*B̃/√π) int_0^inf dμ̃ int_-inf^inf dṽ (δf*J0) ])*J*dz ) / int(J*dz) 
   !        = sum_z (-sgn(psi_t)(k̃_y/2) * ñ_s * Im[conj(phi)*integrate_vmu(δf*J0)]*J*dz) / (sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ
   ! 
   ! The expression for the heat flux and the momentum flux are similar and we can write,
   !     flux(kx,ky,s) = sum_z ( -sgn(psi_t)*(k̃_y/2) * CONSTANT * Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)] * NORM )
   ! 
   ! This routine will calculate flux(kx,ky,z) without the CONSTANT, as it can be added later
   !    flux(kx,ky,s) = CONSTANT * get_one_flux(norm, velocityintegrand_vs_vpamu, phi)
   ! 
   ! Here NORM is a function of <z> and takes care of the flux surface average (or field line average) + a factor 1/<|tilde{∇}ρ>_ζ
   ! The extra factor 1/<|tilde{∇}ρ>_ζ is included if <flux_norm> = True, otherwise it is not included.
   !     NORM(iz) = J[iz]*delzed[iz]/(sum_z J*dz) * 1/<|tilde{∇}ρ>_ζ = < . >_ψ[iz] / <|tilde{∇}ρ>_ζ
   ! 
   !            CONSTANT       VELOCITY_INTEGRAND
   ! pflux:       ñ_s                δf*J0 
   ! qflux:     ñ_s*T̃_s            δf*J0*v^2 
   ! vflux:   ñ_s*√(m̃_s*T̃_s)    δf*J0*vpa*R*Btor/B - i*δf*J1*ky*vperp^2*rho*(gradx_dot_grady*shat+theta0*gradx_dot_gradx*shat²)*(sqrt(T*m)/Z)/(q*shat*B^2))
   ! 
   ! If the goal is to integrate over z, then NORM = < . >_ψ[iz] / <∇̃ρ>_ψ if
   ! If we want to calculate the flux at every z-point, then NORM = 1 / <∇̃ρ>_ψ and the integral can be performed manually later
   !============================================================================ 
   subroutine get_one_flux(iky, iz, norm, velocityintegrand_vs_vpamu, phi, flux_out)

      use calculations_velocity_integrals, only: integrate_vmu
      use calculations_volume_averages, only: mode_fac
      use geometry, only: flux_fac
      use grids_kxky, only: aky

      implicit none
      
      ! We receive <velocityintegrand>(vpa,mu) and <phi> for a specific point i[kx,ky,z,tube,s]
      complex, dimension(:, :), intent(in) :: velocityintegrand_vs_vpamu
      complex, intent(in) :: phi

      ! We add each contribution (-sgn(psi_t)*(k̃_y/2)*Im[conj(phi)*integrate_vmu(VELOCITY_INTEGRAND)]*NORM) to <flux_out>  
      real, intent(in out) :: flux_out
      real, intent(in) :: norm

      ! The specific ky-point is needed to multiple with <ky>
      ! The specific z-point is needed since the integration weights for the velocity depend on <z>
      integer, intent(in) :: iky, iz

      ! We first calculate the velocity integral, and then the contribution to the flux
      complex :: velocity_integral

      ! Calculate the velocity integral <velocity_integral> = (2B̃/√π) int( int( (velocityintegrand(vpa,mu) ) dṽparallel) dμ̃)
      call integrate_vmu(velocityintegrand_vs_vpamu, iz, velocity_integral)

      ! Add the contribution (-(1/C)*(k̃_y/2)*Im[conj(phi)*VELOCITY_INTEGRAL]*NORM) to the flux 
      flux_out = flux_out + flux_fac * mode_fac(iky) * aky(iky) * aimag(velocity_integral * conjg(phi)) * norm

   end subroutine get_one_flux

end module diagnostics_fluxes_fluxtube
