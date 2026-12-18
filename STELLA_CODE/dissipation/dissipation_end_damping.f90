!###############################################################################
!############ DISSIPATION AT THE ENDS OF THE CHAINS (EXTENDED Z-GRID) ##########
!###############################################################################
!
! With twist-and-shift (or stellarator) boundary conditions the (kx, ky) modes with ky > 0 form
! chains of 2pi segments along the extended z-grid (see grids_extended_zgrid.f90). Each chain
! ends at |kx| = kx_max, and stella sets the incoming distribution function to zero there. When
! the turbulence still has amplitude at |kx| ~ kx_max, energy piles up at the ends of the chains
! instead of continuing to higher kx, where finite-Larmor-radius averaging would remove it. In the
! low-shear CBC ITG case of Adkins et al. (shat = 0.2, a/LTi = 7-13) this gave twice the heat flux
! at kx_max = 2.06 (stella and GX without end damping), see the report of the kx_max convergence in
! fusion-research-projects/p2026_10_aLTi_scans_Adkins (December 2026).
!
! This module damps the distribution function g near both ends of every chain of the modes with
! ky > 0, as GX does with damp_ends_amp (the zonal modes are periodic and have no ends):
!
!   dg/dt = - nu(ky) * f(x) * g,   f(x) = 1 - 2 x^2 / (1 + x^4),   x = d / w
!
! with d the number of points to the nearest end of the chain and w = int(widthfrac * nzext) the
! width of the damped region (nzext the number of points of the chain); f = 1 at the end and 0 at
! d = w. It is advanced implicitly, g -> g / (1 + dt nu f), which is stable for any dt. The copies
! of a point of the chain (the shared end points of the 2pi segments) get the same factor, so the
! chains stay continuous.
!
! The rate nu(ky) is either fixed (amplitude, in v_th/a, or amplitude/dt per time step with
! amplitude_per_time_step = .true., the convention of GX), or adapted during the run:
!
!   adaptive = .true.: for every ky, the sensor R(ky) is the mean |phi|^2 of the points in the
!   damped region (d < w) divided by the mean |phi|^2 of the points just inside it (w <= d < 2w),
!   over all chains of that ky. A chain that is resolved in kx has a spectrum that falls towards
!   its ends, R << 1; when energy piles up at the ends, R ~ 1 or larger. R is averaged in time over
!   <adaptive_averaging_time> (exponential moving average), and the rate follows
!
!       d nu / dt = (adaptive_rate_scale / adaptive_time) * ln(R_avg / adaptive_target_ratio),
!
!   limited to 0 <= nu <= adaptive_rate_max. A resolved run keeps nu = 0; an under-resolved one is
!   damped only at the ky where the energy piles up, and only as much as needed to bring R back to
!   the target. The rates and the sensor are written to <run_name>.end_damping every <nwrite> time
!   steps, and are read back from that file when the simulation is restarted.
!
! The damping is a numerical fix, not physics: check the results against a run at larger kx_max.
!
!   dissipation_and_collisions_options
!     end_damping = .false.
!
!   end_damping
!     widthfrac = 0.125
!     amplitude = 0.1
!     amplitude_per_time_step = .false.
!     damp_single_segment_modes = .true.
!     adaptive = .false.
!     adaptive_target_ratio = 0.3
!     adaptive_time = 20.0
!     adaptive_averaging_time = 5.0
!     adaptive_rate_scale = 1.0
!     adaptive_rate_max = 10.0
!
!###############################################################################
module dissipation_end_damping

   implicit none

   public :: read_parameters_end_damping
   public :: init_end_damping
   public :: advance_end_damping
   public :: update_end_damping
   public :: finish_end_damping

   private

   ! Input parameters
   real :: widthfrac, amplitude
   logical :: amplitude_per_time_step, damp_single_segment_modes
   logical :: adaptive
   real :: adaptive_target_ratio, adaptive_time, adaptive_averaging_time
   real :: adaptive_rate_scale, adaptive_rate_max

   ! Damping rate nu(ky) in v_th/a, the sensor R(ky) and its time average, and which ky are damped
   real, dimension(:), allocatable :: rate, ratio, ratio_avg
   logical, dimension(:), allocatable :: damped

   ! Output file
   integer :: unit_end_damping = -1
   logical :: first_update = .true.

   logical :: initialised = .false.

contains

!###############################################################################
!################################ READ NAMELIST ################################
!###############################################################################

   subroutine read_parameters_end_damping

      use mp, only: broadcast, mp_abort
      use namelist_dissipation, only: read_namelist_end_damping

      implicit none

      call read_namelist_end_damping(widthfrac, amplitude, amplitude_per_time_step, &
         damp_single_segment_modes, adaptive, adaptive_target_ratio, adaptive_time, &
         adaptive_averaging_time, adaptive_rate_scale, adaptive_rate_max)

      call broadcast(widthfrac)
      call broadcast(amplitude)
      call broadcast(amplitude_per_time_step)
      call broadcast(damp_single_segment_modes)
      call broadcast(adaptive)
      call broadcast(adaptive_target_ratio)
      call broadcast(adaptive_time)
      call broadcast(adaptive_averaging_time)
      call broadcast(adaptive_rate_scale)
      call broadcast(adaptive_rate_max)

      if (widthfrac <= 0. .or. widthfrac > 0.5) call mp_abort('end_damping: widthfrac must be in (0, 0.5]. Aborting.')
      if (adaptive .and. (adaptive_target_ratio <= 0. .or. adaptive_time <= 0. .or. adaptive_averaging_time <= 0. &
         .or. adaptive_rate_max < 0.)) then
         call mp_abort('end_damping: adaptive_target_ratio, adaptive_time and adaptive_averaging_time must be > 0, '// &
            'and adaptive_rate_max >= 0. Aborting.')
      end if
      if (adaptive .and. amplitude_per_time_step) then
         call mp_abort('end_damping: amplitude_per_time_step is only used with a fixed rate (adaptive = .false.). Aborting.')
      end if

   end subroutine read_parameters_end_damping

!###############################################################################
!################################# INITIALISE ##################################
!###############################################################################

   subroutine init_end_damping

      use grids_kxky, only: naky
      use grids_extended_zgrid, only: periodic, neigen, nzext, nzed_segment

      implicit none

      integer :: iky, ie

      if (initialised) return
      initialised = .true.

      allocate (rate(naky)); allocate (ratio(naky)); allocate (ratio_avg(naky))
      allocate (damped(naky))

      ! Damp the chains of every non-periodic ky; a ky whose chains are all single 2pi segments
      ! (no connections) only with damp_single_segment_modes
      do iky = 1, naky
         damped(iky) = .not. periodic(iky) .and. neigen(iky) > 0
         if (damped(iky) .and. .not. damp_single_segment_modes) then
            damped(iky) = .false.
            do ie = 1, neigen(iky)
               if (nzext(ie, iky) > nzed_segment + 1) damped(iky) = .true.
            end do
         end if
      end do

      ! A fixed rate from the start; the adaptive rate starts at zero (or at the value of the
      ! previous run, read in the first call of update_end_damping)
      if (adaptive) then
         rate = 0.
      else
         rate = amplitude
      end if
      where (.not. damped) rate = 0.
      ratio = 0.; ratio_avg = 0.

   end subroutine init_end_damping

!###############################################################################
!################################### ADVANCE ###################################
!###############################################################################

   !****************************************************************************
   !       g -> g / (1 + dt nu(ky) f(x)) near both ends of every damped chain
   !****************************************************************************
   subroutine advance_end_damping(g)

      use parallelisation_layouts, only: vmu_lo
      use grids_time, only: code_dt
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky
      use grids_extended_zgrid, only: neigen, nzext, ndup
      use grids_extended_zgrid, only: izext_iz, izext_ikx, izext_dtube
      use grids_extended_zgrid, only: dup_iz, dup_ikx, dup_dtube, dup_src
      use grids_extended_zgrid, only: tube_index

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g

      integer :: ivmu, iky, ie, it, izext, idup, n, w, d
      real :: nu, fac

      !$omp parallel do default(none) &
      !$omp private(ivmu, iky, ie, it, izext, idup, n, w, d, nu, fac) &
      !$omp shared(g, vmu_lo, naky, ntubes, neigen, nzext, ndup, damped, rate, code_dt, &
      !$omp amplitude_per_time_step, widthfrac)
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         do iky = 1, naky
            if (.not. damped(iky)) cycle
            nu = damping_rate(iky)
            if (nu <= 0.) cycle
            do ie = 1, neigen(iky)
               n = nzext(ie, iky); w = width(n)
               do it = 1, ntubes
                  ! The points of the chain in the damped regions at both ends
                  do izext = 1, n
                     d = min(izext - 1, n - izext)
                     if (d >= w) cycle
                     fac = 1. / (1. + code_dt * nu * shape(d, w))
                     g(iky, izext_ikx(izext, ie, iky), izext_iz(izext, ie, iky), tube_index(it, izext_dtube(izext, ie, iky)), ivmu) = &
                        g(iky, izext_ikx(izext, ie, iky), izext_iz(izext, ie, iky), tube_index(it, izext_dtube(izext, ie, iky)), ivmu) * fac
                  end do
                  ! The copies of these points (the shared end points of the 2pi segments) get the same factor
                  do idup = 1, ndup(ie, iky)
                     d = min(dup_src(idup, ie, iky) - 1, n - dup_src(idup, ie, iky))
                     if (d >= w) cycle
                     fac = 1. / (1. + code_dt * nu * shape(d, w))
                     g(iky, dup_ikx(idup, ie, iky), dup_iz(idup, ie, iky), tube_index(it, dup_dtube(idup, ie, iky)), ivmu) = &
                        g(iky, dup_ikx(idup, ie, iky), dup_iz(idup, ie, iky), tube_index(it, dup_dtube(idup, ie, iky)), ivmu) * fac
                  end do
               end do
            end do
         end do
      end do
      !$omp end parallel do

   end subroutine advance_end_damping

   !****************************************************************************
   !        The damping rate of ky in v_th/a (amplitude/dt in the GX convention)
   !****************************************************************************
   real function damping_rate(iky)

      use grids_time, only: code_dt

      implicit none

      integer, intent(in) :: iky

      damping_rate = rate(iky)
      if (amplitude_per_time_step) damping_rate = rate(iky) / code_dt

   end function damping_rate

   !****************************************************************************
   !            Width of the damped region of a chain of n points
   !****************************************************************************
   pure integer function width(n)

      implicit none

      integer, intent(in) :: n

      width = max(1, int(widthfrac * n))

   end function width

   !****************************************************************************
   !   Profile f(x) = 1 - 2 x^2 / (1 + x^4), x = d/w: 1 at the end, 0 at d = w
   !****************************************************************************
   pure real function shape(d, w)

      implicit none

      integer, intent(in) :: d, w
      real :: x

      x = real(d) / real(w)
      shape = 1. - 2. * x**2 / (1. + x**4)

   end function shape

!###############################################################################
!############################## ADAPTIVE RATE ##################################
!###############################################################################

   !****************************************************************************
   ! Once per completed time step: measure the sensor R(ky) from phi, adapt the rate,
   ! and write the rates and the sensor every <nwrite> time steps
   !****************************************************************************
   subroutine update_end_damping(istep)

      use arrays_fields, only: phi
      use grids_time, only: code_dt, code_time
      use grids_kxky, only: naky
      use parameters_diagnostics, only: nwrite

      implicit none

      integer, intent(in) :: istep

      integer :: iky
      real :: a

      ! On the first call, take the rates of the previous run when restarted, and open the output
      if (first_update) then
         first_update = .false.
         call open_end_damping_file(istep > 1)
      end if

      call measure_sensor(phi)

      ! Exponential moving average of the sensor; the first value starts the average
      a = min(1., code_dt / adaptive_averaging_time)
      do iky = 1, naky
         if (.not. damped(iky)) cycle
         if (ratio_avg(iky) <= 0.) then
            ratio_avg(iky) = ratio(iky)
         else
            ratio_avg(iky) = ratio_avg(iky) + a * (ratio(iky) - ratio_avg(iky))
         end if
      end do

      ! Integral controller on ln(R_avg / R_target)
      if (adaptive) then
         do iky = 1, naky
            if (.not. damped(iky) .or. ratio_avg(iky) <= 0.) cycle
            rate(iky) = rate(iky) + code_dt * adaptive_rate_scale / adaptive_time * log(ratio_avg(iky) / adaptive_target_ratio)
            rate(iky) = min(max(rate(iky), 0.), adaptive_rate_max)
         end do
      end if

      if (mod(istep, nwrite) == 0) call write_end_damping(code_time)

   end subroutine update_end_damping

   !****************************************************************************
   ! R(ky) = mean |phi|^2 in the damped regions (d < w) / mean |phi|^2 just inside them
   ! (w <= d < 2w), over all chains of ky. phi is known on every processor, so every
   ! processor computes the same R and the same rate.
   !****************************************************************************
   subroutine measure_sensor(phi)

      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky
      use grids_extended_zgrid, only: neigen, nzext
      use grids_extended_zgrid, only: izext_iz, izext_ikx, izext_dtube, tube_index

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi

      integer :: iky, ie, it, izext, n, w, d, n_end, n_in
      real :: e_end, e_in, p2

      do iky = 1, naky
         ratio(iky) = 0.
         if (.not. damped(iky)) cycle
         e_end = 0.; e_in = 0.; n_end = 0; n_in = 0
         do ie = 1, neigen(iky)
            n = nzext(ie, iky); w = width(n)
            do it = 1, ntubes
               do izext = 1, n
                  d = min(izext - 1, n - izext)
                  if (d >= 2 * w) cycle
                  p2 = abs(phi(iky, izext_ikx(izext, ie, iky), izext_iz(izext, ie, iky), &
                     tube_index(it, izext_dtube(izext, ie, iky))))**2
                  if (d < w) then
                     e_end = e_end + p2; n_end = n_end + 1
                  else
                     e_in = e_in + p2; n_in = n_in + 1
                  end if
               end do
            end do
         end do
         if (n_end > 0 .and. n_in > 0 .and. e_in > 0.) ratio(iky) = (e_end / n_end) / (e_in / n_in)
      end do

   end subroutine measure_sensor

!###############################################################################
!################################### OUTPUT ####################################
!###############################################################################

   !****************************************************************************
   ! Open <run_name>.end_damping. When the simulation is restarted, append to it and take the
   ! rates and the averaged sensor from its last line (if it has the same ky).
   !****************************************************************************
   subroutine open_end_damping_file(restarted)

      use mp, only: proc0, broadcast
      use file_utils, only: open_output_file, run_name
      use grids_kxky, only: naky, aky

      implicit none

      logical, intent(in) :: restarted

      integer :: iky, unit, ios, nread
      logical :: exists
      character(len=200000) :: line, last
      real :: t
      real, dimension(:), allocatable :: values

      exists = .false.
      if (proc0) inquire (file=trim(run_name)//'.end_damping', exist=exists)

      if (restarted) then
         if (proc0) then
            nread = 0
            if (exists) then
               last = ''
               open (newunit=unit, file=trim(run_name)//'.end_damping', status='old', action='read')
               do
                  read (unit, '(A)', iostat=ios) line
                  if (ios /= 0) exit
                  if (len_trim(line) > 0 .and. line(1:1) /= '#') last = line
               end do
               close (unit)
               if (len_trim(last) > 0) then
                  allocate (values(2 * naky))
                  read (last, *, iostat=ios) t, values
                  if (ios == 0) then
                     if (adaptive) rate = values(1:naky)
                     ratio_avg = values(naky + 1:2 * naky)
                     nread = 1
                  end if
                  deallocate (values)
               end if
            end if
            if (nread == 0) write (*, '(A)') ' end_damping: no rates of a previous run found, starting from the defaults.'
         end if
         call broadcast(rate)
         call broadcast(ratio_avg)
         where (.not. damped) rate = 0.
      end if

      ! Append to the file of the previous run, or start a new one with a header
      if (proc0) then
         call open_output_file(unit_end_damping, '.end_damping', overwrite_in=.not. (restarted .and. exists))
         if (.not. (restarted .and. exists)) then
            write (unit_end_damping, '(A)') '# Damping at the ends of the chains (dissipation_end_damping.f90): time, then the rate nu(ky) [v_th/a] '// &
               '(per time step if amplitude_per_time_step), then the time-averaged sensor R(ky) for every ky'
            write (unit_end_damping, '(A)', advance='no') '# ky ='
            do iky = 1, naky
               write (unit_end_damping, '(ES12.4)', advance='no') aky(iky)
            end do
            write (unit_end_damping, *)
         end if
      end if

   end subroutine open_end_damping_file

   subroutine write_end_damping(time)

      use mp, only: proc0
      use grids_kxky, only: naky

      implicit none

      real, intent(in) :: time

      integer :: iky

      if (.not. proc0) return
      write (unit_end_damping, '(ES14.6)', advance='no') time
      do iky = 1, naky
         write (unit_end_damping, '(ES12.4)', advance='no') rate(iky)
      end do
      do iky = 1, naky
         write (unit_end_damping, '(ES12.4)', advance='no') ratio_avg(iky)
      end do
      write (unit_end_damping, *)
      flush (unit_end_damping)

   end subroutine write_end_damping

!###############################################################################
!################################### FINISH ####################################
!###############################################################################

   subroutine finish_end_damping

      use mp, only: proc0

      implicit none

      if (proc0 .and. unit_end_damping > 0) close (unit_end_damping)
      if (allocated(rate)) deallocate (rate, ratio, ratio_avg, damped)
      unit_end_damping = -1
      first_update = .true.
      initialised = .false.

   end subroutine finish_end_damping

end module dissipation_end_damping
