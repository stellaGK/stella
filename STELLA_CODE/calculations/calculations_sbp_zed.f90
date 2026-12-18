!###############################################################################
!############ FOURTH-ORDER SCHEME IN Z FOR THE IMPLICIT PARALLEL STREAMING ######
!###############################################################################
!
! This module holds the z-discretisation of zed_scheme = 'central_4th', which
! replaces the second-order cell-centred scheme of the implicit parallel
! streaming (stella JCP 2019) by a fourth-order central scheme on the grid points
! of a chain of the extended z-grid, written as a summation-by-parts (SBP)
! operator with a diagonal norm. The routines only work on one chain and do not
! use any stella module, so that they can be tested on their own
! (p2026_11_stella_GX_GENE_GS2_benchmarks/report_stella_compact_zed/test_order_of_accuracy).
!
! Streaming operator
! ------------------
! On the grid points z_j = z_1 + (j-1) h, j = 1, ..., N, of a chain the z-derivative
! of the streaming term is replaced by
!     D_s g = D g + sigma eps H^{-1} D2^T D2 g + (tau sigma / H_jin) g_jin e_jin,
! with sigma = sign of the advection speed and eps = <zed_dissipation>:
!  - D is the fourth-order central difference (g_{j-2} - 8 g_{j-1} + 8 g_{j+1} - g_{j+2}) / (12h)
!    with the second-order boundary closures of Strand (1994) on the first and last four points,
!    which make D a summation-by-parts operator: H D + D^T H = diag(-1, 0, ..., 0, 1), with the
!    diagonal norm H = h diag(17/48, 59/48, 43/48, 49/48, 1, ..., 1, 49/48, ..., 17/48);
!  - D3 is the undivided third difference, (N-3) rows (-1, 3, -3, 1), so that
!    eps H^{-1} D3^T D3 ~ -eps h^5 d^6/dz^6 is a sixth-order hyperdiffusion proportional to |v|,
!    which damps the grid-scale mode (-1)^j at the rate 64 eps |v| / h and is negative
!    semi-definite in the norm H (Mattsson, Svard and Nordstrom 2004). Near the ends of open
!    chains it is O(eps h^2) for smooth g, so it does not lower the order of the scheme (the
!    fourth-order form H^{-1} D2^T D2 is O(eps h) there, which made the open chains second order);
!  - open chains have the zero incoming boundary condition imposed weakly (simultaneous
!    approximation term, SAT) at the incoming point jin (j = 1 for v > 0, j = N for v < 0),
!    with the penalty tau = 1.
! With a diagonal norm, terms that act point by point (the magnetic drifts, the mirror term,
! the field terms) keep their energy properties, so that the scheme is energy stable, as the
! old scheme. A compact (Pade) derivative is only stable in a non-diagonal norm, which the
! point-by-point terms with a z-dependent coefficient (e.g. the drifts at the ends of long
! chains) do not conserve: in stella it gave an unstable mode at the ends of the chains
! (Nov 2026, see the report). Periodic chains (zonal modes) use the interior stencils
! everywhere, with g_{j+n} = g_j / phase (the first and last points of the chain are the
! same point, n = N - 1).
! The scheme is fourth order in the interior and second order at the closures, so third
! order on open chains and fourth order on periodic chains.
!
! Implicit solve
! --------------
! On every grid point the time-centred gyrokinetic equation of the implicit solve reads
!     w_j g_j - theta s_j (D_s g)_j = r_j,
! with w_j = 1 + theta * (implicit drift factor), s_j = <stream_c> = -dt v_th vpa b.grad z and
! theta = <time_upwind_plus>. The matrix is banded (three diagonals on each side) and is
! solved with LAPACK's band LU (zgbsv); on periodic chains the elements that wrap around
! the chain are added with the Woodbury formula (rank 6).
!
!###############################################################################
module calculations_sbp_zed

   implicit none

   public :: sbp_zed_derivative
   public :: sbp_zed_implicit_solve

   private

   ! Band width of the streaming operator on open chains (kl = ku = 3) and inside a periodic chain (2)
   integer, parameter :: nb_open = 3, nb_per = 3
   ! Penalty of the weak incoming boundary condition
   real, parameter :: tau_sat = 1.0

contains

   !****************************************************************************
   !                 Band of the streaming operator D_s on an open chain
   !****************************************************************************
   ! band(k, j) = D_s(j, j + k), k = -3, ..., 3, see the header
   !****************************************************************************
   subroutine open_chain_operator(n, h, sgn_v, eps, band)

      implicit none

      integer, intent(in) :: n, sgn_v
      real, intent(in) :: h, eps
      real, dimension(-nb_open:, :), intent(out) :: band

      real, dimension(4, 6) :: blk
      real, dimension(n) :: hw
      real, dimension(4) :: d3row
      integer :: j, i, c, a, b, jin

      !-------------------------------------------------------------------------

      band = 0.0

      ! Fourth-order central differences in the interior
      do j = 3, n - 2
         band(-2:2, j) = (/1.0, -8.0, 0.0, 8.0, -1.0/) / (12.0 * h)
      end do

      ! Second-order SBP closures (Strand 1994) on the first and last four points
      blk = 0.0
      blk(1, 1:4) = (/-24.0 / 17.0, 59.0 / 34.0, -4.0 / 17.0, -3.0 / 34.0/)
      blk(2, 1:3) = (/-0.5, 0.0, 0.5/)
      blk(3, 1:5) = (/4.0 / 43.0, -59.0 / 86.0, 0.0, 59.0 / 86.0, -4.0 / 43.0/)
      blk(4, 1:6) = (/3.0 / 98.0, 0.0, -59.0 / 98.0, 0.0, 32.0 / 49.0, -4.0 / 49.0/)
      do i = 1, 4
         band(:, i) = 0.0
         band(:, n + 1 - i) = 0.0
      end do
      do i = 1, 4
         do c = 1, 6
            if (c - i >= -nb_open .and. c - i <= nb_open) then
               band(c - i, i) = blk(i, c) / h
               ! D(n+1-i, n+1-c) = -blk(i, c)
               band(i - c, n + 1 - i) = -blk(i, c) / h
            end if
         end do
      end do

      ! Diagonal norm
      hw = h
      hw(1:4) = h * (/17.0, 59.0, 43.0, 49.0/) / 48.0
      hw(n - 3:n) = h * (/49.0, 43.0, 59.0, 17.0/) / 48.0

      ! Dissipation sigma eps H^{-1} D3^T D3: add the outer product of every row of D3,
      ! row i of D3 being (-1, 3, -3, 1) on the points i, ..., i + 3
      d3row = (/-1.0, 3.0, -3.0, 1.0/)
      if (eps > 0.0) then
         do i = 1, n - 3
            do a = 0, 3
               do b = 0, 3
                  band(b - a, i + a) = band(b - a, i + a) + sgn_v * eps * d3row(a + 1) * d3row(b + 1) / hw(i + a)
               end do
            end do
         end do
      end if

      ! Weak zero incoming boundary condition
      jin = merge(1, n, sgn_v > 0)
      band(0, jin) = band(0, jin) + tau_sat * sgn_v / hw(jin)

   end subroutine open_chain_operator

   !****************************************************************************
   !               Band of the streaming operator inside a periodic chain
   !****************************************************************************
   ! band(k) = D_s(j, j + k), k = -3, ..., 3, the same for every point
   !****************************************************************************
   subroutine periodic_chain_operator(h, sgn_v, eps, band)

      implicit none

      real, intent(in) :: h, eps
      integer, intent(in) :: sgn_v
      real, dimension(-nb_per:nb_per), intent(out) :: band

      band = (/0.0, 1.0, -8.0, 0.0, 8.0, -1.0, 0.0/) / (12.0 * h) &
             + sgn_v * eps * (/-1.0, 6.0, -15.0, 20.0, -15.0, 6.0, -1.0/) / h

   end subroutine periodic_chain_operator

   !****************************************************************************
   !                  Streaming derivative D_s g along one chain
   !****************************************************************************
   ! Returns in <df> the derivative D_s f (see the header) of <f> along a chain with grid
   ! spacing <h>. For a periodic chain, f(N) is the copy f(1) / phase and is not used;
   ! df(N) = df(1) / phase.
   !****************************************************************************
   subroutine sbp_zed_derivative(f, h, sgn_v, eps, periodic, phase, df)

      implicit none

      complex, dimension(:), intent(in) :: f
      real, intent(in) :: h, eps
      integer, intent(in) :: sgn_v
      logical, intent(in) :: periodic
      complex, intent(in) :: phase
      complex, dimension(:), intent(out) :: df

      real, dimension(:, :), allocatable :: band
      real, dimension(-nb_per:nb_per) :: pband
      integer :: n, j, k, c

      !-------------------------------------------------------------------------

      n = size(f)
      if (periodic) then
         n = n - 1
         call periodic_chain_operator(h, sgn_v, eps, pband)
         do j = 1, n
            df(j) = 0.0
            do k = -nb_per, nb_per
               c = j + k
               if (c < 1) then
                  df(j) = df(j) + pband(k) * f(c + n) * phase
               else if (c > n) then
                  df(j) = df(j) + pband(k) * f(c - n) / phase
               else
                  df(j) = df(j) + pband(k) * f(c)
               end if
            end do
         end do
         df(n + 1) = df(1) / phase
      else
         allocate (band(-nb_open:nb_open, n))
         call open_chain_operator(n, h, sgn_v, eps, band)
         do j = 1, n
            df(j) = 0.0
            do k = max(-nb_open, 1 - j), min(nb_open, n - j)
               df(j) = df(j) + band(k, j) * f(j + k)
            end do
         end do
         deallocate (band)
      end if

   end subroutine sbp_zed_derivative

   !****************************************************************************
   !                   Implicit solve of the streaming along one chain
   !****************************************************************************
   ! Solves  w_j g_j - ths_j (D_s g)_j = r_j  on one chain, with <ths> = theta * s_j.
   ! On input <g> holds r, on output the solution g. Periodic chains: g(N) = g(1) / phase.
   !****************************************************************************
   subroutine sbp_zed_implicit_solve(w, ths, h, sgn_v, eps, periodic, phase, g)

      implicit none

      complex, dimension(:), intent(in) :: w
      real, dimension(:), intent(in) :: ths
      real, intent(in) :: h, eps
      integer, intent(in) :: sgn_v
      logical, intent(in) :: periodic
      complex, intent(in) :: phase
      complex, dimension(:), intent(in out) :: g

      real, dimension(:, :), allocatable :: band
      real, dimension(-nb_per:nb_per) :: pband
      complex, dimension(:, :), allocatable :: ab, rhs, vt
      complex, dimension(2 * nb_per, 2 * nb_per) :: cap
      complex, dimension(2 * nb_per, 1) :: q
      integer, dimension(:), allocatable :: ipiv
      integer, dimension(2 * nb_per) :: wrap_rows
      integer :: n, j, k, c, kb, iw

      !-------------------------------------------------------------------------

      n = size(g)
      if (periodic) n = n - 1

      if (periodic) then
         if (n < 4 * nb_per) error stop 'sbp_zed_implicit_solve: a periodic chain needs at least 13 points'
         kb = nb_per
         call periodic_chain_operator(h, sgn_v, eps, pband)
         allocate (band(-kb:kb, n))
         do j = 1, n
            band(:, j) = pband
         end do
      else
         if (n < 8) error stop 'sbp_zed_implicit_solve: an open chain needs at least 8 points'
         kb = nb_open
         allocate (band(-kb:kb, n))
         call open_chain_operator(n, h, sgn_v, eps, band)
      end if

      ! Band storage of LAPACK: A(i, c) is ab(2 kb + 1 + i - c, c)
      allocate (ab(3 * kb + 1, n), ipiv(n))
      ab = 0.0
      if (periodic) then
         allocate (vt(2 * kb, n)); vt = 0.0
         wrap_rows = (/(j, j = 1, kb), (n - kb + j, j = 1, kb)/)
      end if
      do j = 1, n
         do k = -kb, kb
            c = j + k
            if (c >= 1 .and. c <= n) then
               ab(2 * kb + 1 - k, c) = -ths(j) * band(k, j)
            else if (periodic) then
               ! Elements that wrap around the periodic chain, g_{c} = g_{c+n} phase = g_{c-n} / phase:
               ! row iw of V^T in A = T + U V^T, with U = (e_1, ..., e_kb, e_{n-kb+1}, ..., e_n)
               iw = merge(j, j - n + 2 * kb, j <= kb)
               if (c < 1) then
                  vt(iw, c + n) = vt(iw, c + n) - ths(j) * band(k, j) * phase
               else
                  vt(iw, c - n) = vt(iw, c - n) - ths(j) * band(k, j) / phase
               end if
            end if
         end do
         ab(2 * kb + 1, j) = ab(2 * kb + 1, j) + w(j)
      end do

      if (.not. periodic) then
         allocate (rhs(n, 1))
         rhs(:, 1) = g
         call band_solve(n, kb, ab, ipiv, rhs)
         g = rhs(:, 1)
      else
         ! Woodbury formula: x = y - Z (I + V^T Z)^{-1} V^T y, with T y = r and T Z = U
         allocate (rhs(n, 1 + 2 * kb))
         rhs = 0.0
         rhs(:, 1) = g(:n)
         do iw = 1, 2 * kb
            rhs(wrap_rows(iw), 1 + iw) = 1.0
         end do
         call band_solve(n, kb, ab, ipiv, rhs)
         cap = matmul(vt, rhs(:, 2:))
         do iw = 1, 2 * kb
            cap(iw, iw) = cap(iw, iw) + 1.0
         end do
         q(:, 1) = matmul(vt, rhs(:, 1))
         call dense_solve(cap, q)
         g(:n) = rhs(:, 1) - matmul(rhs(:, 2:), q(:, 1))
         g(n + 1) = g(1) / phase
         deallocate (vt)
      end if

      deallocate (band, ab, ipiv, rhs)

   end subroutine sbp_zed_implicit_solve

   !****************************************************************************
   !                    Band solve with LAPACK (zgbsv or cgbsv)
   !****************************************************************************
   ! Solves A X = B for the n x n band matrix A with kb sub- and super-diagonals,
   ! stored in <ab> as for zgbsv; B is overwritten with X
   !****************************************************************************
   subroutine band_solve(n, kb, ab, ipiv, b)

      implicit none

      integer, intent(in) :: n, kb
      complex, dimension(:, :), intent(in out) :: ab, b
      integer, dimension(:), intent(out) :: ipiv

      integer :: info

      if (kind(ab) == kind((1.0d0, 0.0d0))) then
         call zgbsv(n, kb, kb, size(b, 2), ab, size(ab, 1), ipiv, b, size(b, 1), info)
      else
         call cgbsv(n, kb, kb, size(b, 2), ab, size(ab, 1), ipiv, b, size(b, 1), info)
      end if
      if (info /= 0) error stop 'calculations_sbp_zed: the band matrix of the implicit streaming is singular'

   end subroutine band_solve

   !****************************************************************************
   !                       Small dense solve with LAPACK
   !****************************************************************************
   subroutine dense_solve(a, b)

      implicit none

      complex, dimension(:, :), intent(in out) :: a, b

      integer, dimension(size(a, 1)) :: ipiv
      integer :: info

      if (kind(a) == kind((1.0d0, 0.0d0))) then
         call zgesv(size(a, 1), size(b, 2), a, size(a, 1), ipiv, b, size(b, 1), info)
      else
         call cgesv(size(a, 1), size(b, 2), a, size(a, 1), ipiv, b, size(b, 1), info)
      end if
      if (info /= 0) error stop 'calculations_sbp_zed: singular capacitance matrix on a periodic chain'

   end subroutine dense_solve

end module calculations_sbp_zed
