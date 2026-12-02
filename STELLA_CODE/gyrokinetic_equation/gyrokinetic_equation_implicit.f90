!###############################################################################
!################## IMPLICIT TERMS OF THE GYROKINETIC EQUATION #################
!###############################################################################
! 
! This module adds the implicit gyrokinetic terms to the right-hand-side of the 
! gyrokinetic equation, in order to advance the distribution function in time.
! 
! First advance the distribution function <g> in time using the gyrokinetic equation.
! Next, adance the fields (electrostatic potential <phi>, as well as the electromagnetic
! fields <apar> and <bpar>) in time using the quasi-neutrality condition.
! 
!###############################################################################
module gyrokinetic_equation_implicit

   ! Load debug flags
   use debug_flags, only: debug => time_advance_debug

   implicit none
   
   ! Make routines available to stella.f90
   public :: advance_distribution_function_using_implicit_gyrokinetic_terms

   private

contains

   !****************************************************************************
   !                      IMPLICIT TIME ADVANCE SUBROUTINE                      
   !****************************************************************************
   subroutine advance_distribution_function_using_implicit_gyrokinetic_terms(istep, phi, apar, bpar, g)

      ! Parallelisation
      use mp, only: proc0
      use job_manage, only: time_message
      use parallelisation_layouts, only: vmu_lo
      use timers, only: time_gke
      
      ! Fields
      use field_equations, only: advance_fields
      use field_equations, only: fields_updated

      ! Grids
      use grids_z, only: nzgrid

      ! Physics flags
      use parameters_physics, only: include_parallel_streaming
      use parameters_physics, only: include_mirror
      use gk_flow_shear, only: prp_shear_enabled
      
      ! Numerical flags
      use parameters_numerical, only: stream_implicit
      use parameters_numerical, only: mirror_implicit
      use parameters_numerical, only: flip_flop
      
      ! Radial variation
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Collisions
      use dissipation_and_collisions, only: hyper_dissipation
      use dissipation_and_collisions, only: include_collisions
      use dissipation_and_collisions, only: collisions_implicit
      use dissipation_and_collisions, only: advance_collisions_implicit
      use parameters_physics, only: include_apar
      
      ! Advance implicit terms of the gyrokinetic equation
      use dissipation_hyper, only: advance_hyper_dissipation
      use gk_implicit_terms, only: advance_implicit_terms
      use gk_mirror, only: advance_mirror_implicit

      implicit none

      ! Arguments
      integer, intent(in) :: istep
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g

      ! Local variables
      logical :: apply_collisions, apply_mirror, collisions_with_induction

      !-------------------------------------------------------------------------

      ! Start the timer for the implicit part of the solve
      if (proc0) call time_message(.false., time_gke(:, 9), ' implicit')

      ! Reverse the order of operations every time step
      ! as part of alternating direction operator splitting
      ! this is needed to ensure 2nd order accuracy in time
      ! if (mod(istep,2)==0) then
      ! g^{*} (coming from explicit solve) is input
      ! get g^{**}, with g^{**}-g^{*} due to mirror term

      if (rk_step) call mb_communicate(g)

      ! The implicit collisions and the implicit mirror term both work on the velocity-local
      ! distribution <gvmu>. When the collisions are directly followed by the mirror term, the
      ! collisions leave their result in <gvmu> and the mirror term continues from it, which
      ! saves two redistributions. This hand-over is only valid in that order: when the order is
      ! reversed (flip_flop), the mirror term has to scatter <g> itself, and the collisions have
      ! to gather their result back into <g>; otherwise the mirror term acts on a stale <gvmu>
      ! and the collision update is lost on every other time step.
      apply_collisions = collisions_implicit .and. include_collisions
      apply_mirror = mirror_implicit .and. include_mirror
      ! With A_par, the collisions change the parallel current, so they change A_par, and the inductive
      ! electric field -dA_par/dt acts back on the distribution (see add_collisional_induction). This needs
      ! <g> itself after the collisions, so there is no hand-over of <gvmu> to the mirror term.
      collisions_with_induction = apply_collisions .and. include_apar

      if (mod(istep, 2) == 1 .or. .not. flip_flop) then

         if (prp_shear_enabled) then
            call remap_flow_shear(g, phi, apar, bpar)
            fields_updated = .false.
         end if

         if (hyper_dissipation) then
            call advance_hyper_dissipation(g)
            fields_updated = .false.
         end if

         ! Collisions followed by the mirror term: hand over <gvmu> (see above)
         if (apply_collisions) then
            call advance_fields(g, phi, apar, bpar, dist='g')
            if (collisions_with_induction) then
               call add_collisional_induction(g, phi, apar, bpar)
            else
               call advance_collisions_implicit(apply_mirror, phi, apar, bpar, g)
            end if
            fields_updated = .false.
         end if

         if (apply_mirror) then
            call advance_mirror_implicit(apply_collisions .and. .not. collisions_with_induction, g, apar)
            fields_updated = .false.
         end if

         ! If the distribution function has been updated due to the addition
         ! of any implicit terms of the gyrokinetic equation, we need to use the 
         ! quasi-neutrality condition to update the fields <phi>, <apar> and <bpar>
         call advance_fields(g, phi, apar, bpar, dist='g')
         fields_updated = .true. 
         
         ! g^{**} is input
         ! get g^{***}, with g^{***}-g^{**} due to parallel streaming term
         if (stream_implicit .and. include_parallel_streaming) then
            call advance_implicit_terms(g, phi, apar, bpar)
            fields_updated = .false.
         end if

         ! Update the fields if not already updated
         call advance_fields(g, phi, apar, bpar, dist='g')
         fields_updated = .true. 
         
      else

         ! Get updated fields corresponding to advanced g
         ! note that hyper-dissipation and mirror advances
         ! depended only on g and so did not need field update
         call advance_fields(g, phi, apar, bpar, dist='g')
         fields_updated = .true. 

         ! g^{**} is input
         ! get g^{***}, with g^{***}-g^{**} due to parallel streaming term
         if (stream_implicit .and. include_parallel_streaming) then
            call advance_implicit_terms(g, phi, apar, bpar)
            fields_updated = .false.            
         end if

         ! Mirror term followed by the collisions: no hand-over, so the mirror term scatters <g>
         ! itself and the collisions gather their result back into <g>
         if (apply_mirror) then
            call advance_mirror_implicit(.false., g, apar)
            fields_updated = .false.
         end if

         if (apply_collisions) then
            call advance_fields(g, phi, apar, bpar, dist='g')
            if (collisions_with_induction) then
               call add_collisional_induction(g, phi, apar, bpar)
            else
               call advance_collisions_implicit(.false., phi, apar, bpar, g)
            end if
            fields_updated = .false.
         end if

         if (hyper_dissipation) then
            call advance_hyper_dissipation(g)
            fields_updated = .false.
         end if

         if (prp_shear_enabled) then
            call remap_flow_shear(g, phi, apar, bpar)
            fields_updated = .false.
         end if

      end if

      ! Stop the timer for the implict part of the solve
      if (proc0) call time_message(.false., time_gke(:, 9), ' implicit')

   end subroutine advance_distribution_function_using_implicit_gyrokinetic_terms

   !****************************************************************************
   !               IMPLICIT COLLISIONS WITH THE INDUCTIVE ELECTRIC FIELD
   !****************************************************************************
   ! With A_par, the time derivative in the gyrokinetic equation acts on
   !     gbar = g + 2 (Z_s/T_s) J_0 vpa A_par F_s,
   ! so the collisions advance gbar: gbar^{n+1} = gbar^{n} + Delta t C[h], and A_par^{n+1} follows from
   ! Ampere's law written for gbar. This is what the explicit time advance does. The implicit collision
   ! operators advance g with A_par fixed instead; A_par was then recomputed from g, so the change of A_par
   ! caused by the collisional change of the parallel current had no inductive electric field. For the
   ! electrons this lets the collisions damp the current with nu_ei, instead of resistively, with
   ! nu_ei (k_perp d_e)^2 / (1 + (k_perp d_e)^2), where d_e is the electron skin depth.
   ! Here the change of g in the implicit collision step is added to gbar (with the A_par of the start of
   ! the step, so C[h] is evaluated with A_par lagged), and A_par^{n+1} is obtained from gbar.
   !****************************************************************************
   subroutine add_collisional_induction(g, phi, apar, bpar)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid
      use calculations_tofrom_ghf, only: gbar_to_g
      use dissipation_and_collisions, only: advance_collisions_implicit

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g

      complex, dimension(:, :, :, :), allocatable :: apar_old

      !-------------------------------------------------------------------------

      ! A_par of the start of the collision step, consistent with the incoming g
      allocate (apar_old, source=apar)

      ! g^{n+1} = g^{n} + Delta t C[h^{n+1}] with A_par fixed
      call advance_collisions_implicit(.false., phi, apar, bpar, g)

      ! gbar^{n+1} = gbar^{n} + (g^{n+1} - g^{n}) = g^{n+1} + 2 (Z_s/T_s) J_0 vpa A_par^{n} F_s
      call gbar_to_g(g, apar_old, -1.0)

      ! A_par^{n+1} (and phi, B_par) from gbar^{n+1}, then back to g^{n+1}
      call solve_fields_from_gbar_and_convert_to_g(g, phi, apar, bpar)

      deallocate (apar_old)

   end subroutine add_collisional_induction

   !****************************************************************************
   !        Solve the fields from gbar and convert the distribution back to g
   !****************************************************************************
   ! The incoming <g> holds gbar.  Ampere's law written for gbar,
   !     (k_perp^2 + S) A_par = j(gbar),      S = sum_s (2 beta Z_s^2 n_s/m_s) int vpa^2 J_0^2 F_s,
   ! gives the A_par that includes the inductive response to whatever last changed gbar, and phi and
   ! B_par follow with it.  <g> is then converted back, because the rest of the time step works with g.
   !
   ! <fields_updated> is cleared on both sides: advance_fields returns at once while the flag is set, so
   ! it has to be cleared before the solve, and <g> changes afterwards, so it has to be cleared again.
   ! Getting that discipline wrong silently reuses stale fields, which is why both callers share this.
   !****************************************************************************
   subroutine solve_fields_from_gbar_and_convert_to_g(g, phi, apar, bpar)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid
      use field_equations, only: advance_fields
      use field_equations, only: fields_updated
      use calculations_tofrom_ghf, only: gbar_to_g

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar

      !-------------------------------------------------------------------------

      fields_updated = .false.
      call advance_fields(g, phi, apar, bpar, dist='gbar')
      call gbar_to_g(g, apar, 1.0)
      fields_updated = .false.

   end subroutine solve_fields_from_gbar_and_convert_to_g

   !****************************************************************************
   !            THE PERPENDICULAR FLOW-SHEAR REMAP (remap_gbar)
   !****************************************************************************
   ! The Hammett remap moves each k_y to the neighbouring k_x cell once its drifted k_x has passed half
   ! a cell.  The mode's true wavenumber does not change, only its grid label, but k_perp^2, J_0 and S
   ! are taken at the new label, so the coefficients of Ampere's law jump.  g, gbar and A_par cannot all
   ! stay unchanged, and the remap has to choose which one it keeps:
   !
   !   remap_gbar = F (original): keep g.  A_par is then solved from g on the new cell,
   !     A_par = j(g)/k_perp^2, so it jumps by k_perp,old^2/k_perp,new^2.  That is an impulsive parallel
   !     electric field applied to every remapped mode at every remap.
   !   remap_gbar = T: keep gbar, built on the old cell.  Integrating the gyrokinetic equation across
   !     the remap gives Delta gbar = 0 whether it is written in g or in gbar, so this is the jump
   !     condition the equation itself asks for.  A_par comes from Ampere's law for gbar and stays
   !     nearly continuous, since S >> k_perp^2 at the scales where flow shear matters.
   !
   ! See DOCUMENTATION/flow_shear_gbar_remap.md for the derivation and the numerical evidence.
   !
   ! Only the k_y that move on this call go through g -> gbar -> g; every other k_y is restored from a
   ! copy afterwards.  The field solve is local in (k_y, k_x), so for an unmoved k_y the round trip is
   ! exact wherever k_perp /= 0 and the restore only removes round-off.  At k_x = k_y = 0 it is not
   ! exact: get_apar sets A_par = 0 there when solving from g, because k_perp^2 = 0, but solving from
   ! gbar divides by k_perp^2 + S /= 0 and gives A_par = j/S instead.  The restore covers that.
   !
   ! An electrostatic run has gbar = g, and the full-flux-surface field solve takes no <dist> argument
   ! and so cannot solve from gbar; both take the plain remap.  The upwind remap
   ! (hammett_flow_shear = F) is excluded as well: it advects every k_y by a phase factor on every call
   ! rather than jumping one cell, so there is no "unmoved k_y" to restore.  check_inputs_flow_shear
   ! rejects that combination rather than letting it pass silently.
   !****************************************************************************
   subroutine remap_flow_shear(g, phi, apar, bpar)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo

      ! Grids
      use grids_z, only: nzgrid
      use grids_kxky, only: naky

      ! Physics flags
      use parameters_physics, only: include_apar
      use parameters_physics, only: full_flux_surface

      ! Fields
      use field_equations, only: advance_fields
      use field_equations, only: fields_updated

      ! Calculations
      use calculations_tofrom_ghf, only: gbar_to_g

      ! Flow shear
      use gk_flow_shear, only: advance_perp_flow_shear
      use gk_flow_shear, only: perp_shift_mask
      use gk_flow_shear, only: hammett_flow_shear
      use gk_flow_shear, only: remap_gbar

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar

      ! Local variables
      complex, dimension(:, :, :, :, :), allocatable :: gkeep
      logical, dimension(naky) :: moved
      integer :: iky

      !-------------------------------------------------------------------------

      if (debug) write (*, *) 'gyrokinetic_equation_implicit::remap_flow_shear'

      ! Whole classes of run take the plain remap (see above).  These are all settings that are fixed
      ! for the run, so test them before doing any per-step work.
      if (.not. remap_gbar .or. .not. hammett_flow_shear .or. .not. include_apar &
          .or. full_flux_surface) then
         call advance_perp_flow_shear(g)
         return
      end if

      ! Which k_y the remap is about to move.  Ask before advance_perp_flow_shear advances the clock,
      ! and only once the gbar path is live: an electrostatic run would just discard the answer.
      call perp_shift_mask(moved)
      if (.not. any(moved)) then
         call advance_perp_flow_shear(g)
         return
      end if

      ! Keep the whole distribution function, to restore the k_y that do not move
      allocate (gkeep, source=g)

      ! Build gbar on the old cells, from the A_par that is consistent with the incoming g
      fields_updated = .false.
      call advance_fields(g, phi, apar, bpar, dist='g')
      call gbar_to_g(g, apar, -1.0)

      ! Move gbar (this also advances <shift_state>)
      call advance_perp_flow_shear(g)

      ! A_par on the new cells from gbar, then back to g
      call solve_fields_from_gbar_and_convert_to_g(g, phi, apar, bpar)

      ! Restore the k_y the remap left alone
      do iky = 1, naky
         if (.not. moved(iky)) g(iky, :, :, :, :) = gkeep(iky, :, :, :, :)
      end do

      deallocate (gkeep)
      fields_updated = .false.

   end subroutine remap_flow_shear

end module gyrokinetic_equation_implicit
