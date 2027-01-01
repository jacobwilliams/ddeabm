!*****************************************************************************************
!>
!  Unit tests for the event finding edge cases in [[ddeabm_module]].
!
!  Every case is run forward and backward in time, for the scalar and vector
!  event classes, and with the default steps and a fixed step size (`tstep`).
!
!  All tests use the harmonic oscillator `x'' = -x`, with the solution
!  `x = [cos(t), -sin(t)]`. The cases are written using the "elapsed" time
!  `tau = dir*t`, which always increases (`dir` is the direction: +1 or -1).
!  The event functions have the same roots in `tau` for both directions.
!
!  The program stops with a nonzero exit code if any check fails.

module ddeabm_event_test_module

   use ddeabm_module, wp => ddeabm_rk
   use, intrinsic :: iso_fortran_env, only: real64

   implicit none

   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: pi2 = pi/2.0_wp

   ! event functions (the roots are values of `tau`):
   integer, parameter :: ev_x1 = 1     !! `x(1)`: roots at `pi/2 + k*pi`
   integer, parameter :: ev_x2 = 2     !! `x(2)`: roots at `k*pi`
   integer, parameter :: ev_time = 3   !! one root at `tau = tau_event`
   integer, parameter :: ev_fast = 4   !! `sin(100*t)`: roots at `k*pi/100`
   integer, parameter :: ev_pulse = 5  !! two close roots at `tau = 1` and `tau = 1.01`

   real(wp) :: dir = 1.0_wp                         !! direction of time (+1 or -1)
   integer, dimension(2) :: ev = ev_x1              !! event functions to use
   real(wp), dimension(2) :: slope = 1.0_wp         !! scale factors for the event functions
   real(wp), dimension(2) :: tau_event = 0.0_wp     !! roots for `ev_time`

   integer :: n_reports = 0                          !! number of reported points
   real(wp), dimension(100000) :: tau_reports = 0.0_wp !! the reported times
   integer :: n_checks = 0                           !! number of checks
   integer :: n_failed = 0                           !! number of failed checks

   ! tolerances in the tests are specified for real64. for a lower precision
   ! real kind (REAL32), they are scaled to the same fraction of the available
   ! digits: x -> x**pw, where pw = log(eps)/log(eps_real64).
   real(wp), parameter :: pw = merge(log(epsilon(1.0_wp))/log(real(epsilon(1.0_real64), wp)), 1.0_wp, &
                                     epsilon(1.0_wp) > real(epsilon(1.0_real64), wp))

contains

   elemental function sc(x) result(xs)
      !! scale a tolerance specified for real64 to the real kind used (see `pw`)
      real(wp), intent(in) :: x
      real(wp) :: xs
      xs = x**pw
   end function sc

   subroutine osc(me, t, x, xdot)
      !! derivative routine: harmonic oscillator
      class(ddeabm_class), intent(inout) :: me
      real(wp), intent(in) :: t
      real(wp), dimension(:), intent(in) :: x
      real(wp), dimension(:), intent(out) :: xdot
      xdot = [x(2), -x(1)]
   end subroutine osc

   subroutine report(me, t, x)
      !! records the reported times
      class(ddeabm_class), intent(inout) :: me
      real(wp), intent(in) :: t
      real(wp), dimension(:), intent(in) :: x
      n_reports = n_reports + 1
      tau_reports(n_reports) = dir*t
   end subroutine report

   pure function event(i, t, x) result(g)
      !! the `i`th event function
      integer, intent(in) :: i
      real(wp), intent(in) :: t
      real(wp), dimension(:), intent(in) :: x
      real(wp) :: g
      select case (ev(i))
      case (ev_x1); g = x(1)
      case (ev_x2); g = x(2)
      case (ev_time); g = dir*t - tau_event(i)
      case (ev_fast); g = sin(100.0_wp*t)
      case default; g = 1.0e4_wp*(dir*t - 1.0_wp)*(dir*t - 1.01_wp)
      end select
      g = slope(i)*g
   end function event

   subroutine g_scalar(me, t, x, g)
      !! scalar event function: the first one
      class(ddeabm_with_event_class), intent(inout) :: me
      real(wp), intent(in) :: t
      real(wp), dimension(:), intent(in) :: x
      real(wp), intent(out) :: g
      g = event(1, t, x)
   end subroutine g_scalar

   subroutine g_vector(me, t, x, g, ig)
      !! vector event function
      class(ddeabm_with_event_class_vec), intent(inout) :: me
      real(wp), intent(in) :: t
      real(wp), dimension(:), intent(in) :: x
      real(wp), dimension(:), intent(out) :: g
      integer, intent(in), optional :: ig
      integer :: i
      do i = 1, size(g)
         g(i) = event(i, t, x)
      end do
   end subroutine g_vector

   logical function bracket_scalar(me, t1, t2, x1, x2, g1, g2) result(bracketed)
      !! only accept roots where `g` is decreasing (in the direction of integration)
      class(ddeabm_with_event_class), intent(inout) :: me
      real(wp), intent(in) :: t1, t2, g1, g2
      real(wp), dimension(:), intent(in) :: x1, x2
      bracketed = g1 > 0.0_wp .and. dir*(t2 - t1) > 0.0_wp
   end function bracket_scalar

   logical function bracket_vector(me, ig, t1, t2, x1, x2, g1, g2) result(bracketed)
      !! only accept roots where `g(ig)` is decreasing (in the direction of integration)
      class(ddeabm_with_event_class_vec), intent(inout) :: me
      integer, intent(in), optional :: ig
      real(wp), intent(in) :: t1, t2, g1, g2
      real(wp), dimension(:), intent(in) :: x1, x2
      bracketed = g1 > 0.0_wp .and. dir*(t2 - t1) > 0.0_wp
   end function bracket_vector

end module ddeabm_event_test_module

program ddeabm_event_test

   use ddeabm_event_test_module

   implicit none

   real(wp), parameter :: tol = 1.0e-10_wp**pw    !! integration tolerance
   real(wp), parameter :: etol = 1.0e-8_wp**pw    !! tolerance for checking results
   real(wp), parameter :: tiny_tol = 1.0e-12_wp**pw !! a small root tolerance
   real(wp), dimension(3), parameter :: slopes = [1.0e4_wp, 1.0e6_wp, 1.0e8_wp]
   real(wp), dimension(3), parameter :: root_tols = [1.0e-12_wp, 1.0e-8_wp, 1.0e-4_wp]**pw

   type(ddeabm_with_event_class) :: se
   type(ddeabm_with_event_class_vec) :: sv
   logical :: vector   !! if using the vector class
   logical :: fixed    !! if using a fixed step size
   integer :: n_events !! number of event functions
   character(len=:), allocatable :: label  !! description of the configuration

   ! the current point, and results from the last call to `go`:
   real(wp) :: t, y(2), gval(2)
   integer :: idid
   integer :: iroot  !! the event function with the root (0 if no root was found)

   integer :: idir, ivec, istep, i, j, n
   real(wp) :: tr, rt, tau0
   logical :: ok

   write (*, '(A)') ''
   write (*, '(A)') '---------------------------'
   write (*, '(A)') ' ddeabm_event_test'
   write (*, '(A)') '---------------------------'

   do idir = 1, 2
      dir = merge(1.0_wp, -1.0_wp, idir == 1)
      do ivec = 1, 2
         vector = ivec == 2
         do istep = 1, 2
            fixed = istep == 2
            label = trim(merge('forward ', 'backward', idir == 1))//', '// &
                    merge('vector', 'scalar', vector)//', '// &
                    trim(merge('fixed step   ', 'default steps', fixed))
            write (*, '(/A)') label
            call single_event_tests()
            if (vector) call two_event_tests()
         end do
      end do
   end do

   write (*, '(A)') ''
   if (n_failed > 0) then
      write (*, '(A,I0,A,I0,A)') 'FAILED: ', n_failed, ' of ', n_checks, ' checks failed'
      error stop 1
   else
      write (*, '(A,I0,A)') 'All ', n_checks, ' checks passed.'
   end if

contains

   subroutine single_event_tests()
      !! cases with one event function

      call setup([ev_x1], tiny_tol)
      call start(0.0_wp)
      call go(20.0_wp)
      call check('first root: time, state and gval', root_at(pi2) .and. &
                 abs(y(1) - cos(t)) < etol .and. abs(y(2) + sin(t)) < etol .and. abs(gval(1)) < etol)

      call start(0.0_wp)
      call go(1.0_wp)
      call check('no root: stops at tmax with gval set', stopped_at(1.0_wp) .and. gval(1) == y(1))
      call go(20.0_wp, cont=.true.)
      call check('no root, then continue: root is found', root_at(pi2))

      call start(0.0_wp)
      call go(1.0_wp, tau_stop=1.0_wp)
      call check('no root, tmax = tstop: stops at tmax', stopped_at(1.0_wp))

      ! a time interval that contains t=0 (the sign of the time changes):
      call start(-5.0_wp)
      ok = .true.
      do n = 1, 4   ! roots at -3pi/2, -pi/2, pi/2, 3pi/2
         call go(20.0_wp, cont=n > 1)
         ok = ok .and. root_at((2*n - 5)*pi2)
      end do
      call check('successive roots, starting before t=0', ok)

      ! a root at t=0, where the relative time tolerance is zero:
      call setup([ev_x2], tiny_tol)
      call start(-1.0_wp)
      call go(20.0_wp)
      ok = root_at(0.0_wp)
      call go(20.0_wp, cont=.true.)
      call check('root at t=0, then continue: next root', ok .and. root_at(pi))
      call start(-1.0_wp)
      call go(20.0_wp)
      ok = root_at(0.0_wp)
      call restart()
      call go(20.0_wp)
      call check('root at t=0, then restart: next root', ok .and. root_at(pi))
      call start(0.0_wp)
      call go(20.0_wp)
      call check('event function exactly zero at the start: ignored, next root', root_at(pi))

      ! fast crossings: |g| at the located root can be much larger than the root tolerance.
      do i = 1, size(slopes)
         do j = 1, size(root_tols)
            rt = root_tols(j)
            call setup([ev_x1], rt, slopes=[slopes(i)])

            call start(0.0_wp)
            ok = .true.
            do n = 1, 6
               call go(20.0_wp, cont=n > 1)
               ok = ok .and. root_at((2*n - 1)*pi2, rt + etol)  ! (the integration error accumulates)
            end do
            call check('fast crossing'//str(i, j)//': continue, 6 successive roots', ok)

            call start(0.0_wp)
            ok = .true.
            do n = 1, 6
               call go(20.0_wp)
               ok = ok .and. root_at((2*n - 1)*pi2, rt + etol)  ! (the integration error accumulates)
               call restart()
            end do
            call check('fast crossing'//str(i, j)//': restart, 6 successive roots', ok)

            ! turn around at the root (the crossing may be on either side of it):
            call start(0.0_wp)
            call go(20.0_wp)
            ok = root_at(pi2, rt)
            call restart()
            call go(-20.0_wp)
            call check('fast crossing'//str(i, j)//': restart in the opposite direction, previous root', &
                       ok .and. root_at(-pi2, rt))

            call start(pi2 - 10.0_wp*(rt + etol))
            call go(20.0_wp)
            call check('fast crossing'//str(i, j)//': root just after the start is found', root_at(pi2, rt))

            ! stop just before a root, which is a new event when continuing:
            call start(0.0_wp)
            call go(pi2 - 10.0_wp*(rt + etol))
            ok = stopped_at(pi2 - 10.0_wp*(rt + etol))
            call go(20.0_wp, cont=.true.)
            call check('fast crossing'//str(i, j)//': tmax just before a root, then continue', &
                       ok .and. root_at(pi2, rt))

            ! stop at tmax immediately after (or at) a root, then continue:
            do n = 0, 1
               call start(0.0_wp)
               call go(20.0_wp)
               ok = root_at(pi2, rt)
               tr = dir*t + n*0.5_wp*rt
               call go(tr, cont=.true.)
               ok = ok .and. stopped_at(tr)
               call go(20.0_wp, cont=.true.)
               call check('fast crossing'//str(i, j)//': tmax '// &
                          trim(merge('at the root                   ', &
                                     'within the tolerance of a root', n == 0))// &
                          ', then continue: next root', ok .and. root_at(3.0_wp*pi2, rt))
            end do
         end do
      end do

      ! a crossing within the root tolerance of the initial time is ignored:
      rt = root_tols(3)
      call setup([ev_x1], rt, slopes=[1.0e6_wp])
      call start(pi2 - 0.5_wp*rt)
      call go(20.0_wp)
      call check('crossing within the tolerance of the start: ignored, next root', root_at(3.0_wp*pi2, rt))

      ! stop at a tmax before a root, but within the root tolerance of it. it has not
      ! been found yet, so it must be when continuing (with or without `continue`):
      do i = 1, 2
         call setup([ev_time], rt, slopes=[merge(1.0_wp, 1.0e6_wp, i == 1)], taus=[1.0_wp])
         do n = 1, 2
            call start(0.0_wp)
            call go(1.0_wp - 0.5_wp*rt)
            ok = stopped_at(1.0_wp - 0.5_wp*rt)
            call go(3.0_wp, cont=n == 1)
            ok = ok .and. root_at(1.0_wp, rt)
            call go(3.0_wp, cont=.true.)
            call check('tmax within the tolerance before a root ('//merge('slow', 'fast', i == 1)// &
                       ' crossing), then '//trim(merge('continue  ', 'call again', n == 1))//': root is found once', &
                       ok .and. stopped_at(3.0_wp))
         end do
      end do

      ! the first call is interrupted before taking a step (the tolerances are too
      ! small): the root at the initial time is still ignored after resuming.
      do i = 1, 2
         call setup([ev_x1], rt, slopes=[merge(1.0_wp, 1.0e6_wp, i == 1)], int_tol=0.0_wp)
         call start(pi2 - 0.5_wp*rt)
         tr = dir*t
         call go(20.0_wp)
         ok = idid == -2 .and. dir*t == tr
         do n = 1, 20
            if (idid /= -2) exit
            if (vector) then
               call sv%resume_integration()
            else
               call se%resume_integration()
            end if
            call go(20.0_wp)
         end do
         call check('root at the start ('//merge('slow', 'fast', i == 1)// &
                    ' crossing), interrupted and resumed: ignored, next root', ok .and. root_at(3.0_wp*pi2, rt))
      end do

      ! at large times, where roundoff in the time is larger than the root tolerance
      ! (using many start times, since the effect of the roundoff varies):
      call setup([ev_x1], 0.0_wp, slopes=[1.0e8_wp])
      do j = 1, 2
         ok = .true.
         do i = 1, 50
            tau0 = (merge(10, 1000, pw < 1.0_wp) + i)*2.0_wp*pi
            call start(tau0)
            do n = 1, 2
               call go(tau0 + 20.0_wp, cont=(j == 1 .and. n > 1))
               ok = ok .and. root_at(tau0 + (2*n - 1)*pi2, etol)
               if (j == 2) call restart()
            end do
         end do
         call check('large times, root_tol=0: '//trim(merge('continue', 'restart ', j == 1))//', next root', ok)
      end do

      ! the root is exactly at tmax (also the end of a step):
      call setup([ev_time], tiny_tol, taus=[1.0_wp])
      call start(0.0_wp)
      call go(1.0_wp)
      ok = root_at(1.0_wp)
      call go(3.0_wp, cont=.true.)
      call check('root at tmax is found, and not repeated when continuing', ok .and. stopped_at(3.0_wp))

      ! only the roots where the event function is decreasing:
      call setup([ev_x1], tiny_tol, use_bracket=.true.)
      call start(0.0_wp)
      call go(20.0_wp)
      ok = root_at(pi2)
      call go(20.0_wp, cont=.true.)
      call check('bracket function: increasing roots are rejected', ok .and. root_at(5.0_wp*pi2))

      ! invalid continuation calls:
      call setup([ev_x1], tiny_tol)
      call start(0.0_wp)
      call go(20.0_wp)
      call go(0.0_wp, cont=.true.)
      call check('continue in the opposite direction: idid=-33', idid == -33)
      call start(0.0_wp)
      call go(20.0_wp)
      call go(3.0_wp, cont=.true., tau_stop=2.0_wp)
      call check('continue with tmax beyond tstop: idid=-33', idid == -33)

      ! reported points, continuing through several roots:
      call start(0.0_wp)
      n_reports = 0
      ok = .true.
      do n = 1, 3
         call go(20.0_wp, cont=n > 1, mode=2)
         ok = ok .and. root_at((2*n - 1)*pi2)
         if (ok) ok = tau_reports(n_reports) == dir*t
      end do
      call go(9.0_wp, cont=.true., mode=2)
      ok = ok .and. stopped_at(9.0_wp) .and. tau_reports(1) == 0.0_wp .and. tau_reports(n_reports) == 9.0_wp
      call check('reported points: in order with no duplicates, including the roots', &
                 ok .and. all(tau_reports(2:n_reports) > tau_reports(1:n_reports - 1)))

      if (fixed) then

         ! two roots of the same function in one integration step:
         call setup([ev_pulse], tiny_tol)
         call start(0.0_wp)
         call go(2.0_wp, tstep=0.004_wp)
         ok = root_at(1.0_wp)
         call go(2.0_wp, cont=.true., tstep=0.004_wp)
         ok = ok .and. root_at(1.01_wp)
         call go(2.0_wp, cont=.true., tstep=0.004_wp)
         call check('two close roots, then none', ok .and. stopped_at(2.0_wp))

         ! many roots in each integration step, stopping at a tmax before each of them:
         call setup([ev_fast], sc(1.0e-10_wp), int_tol=sc(1.0e-6_wp))
         call start(0.1_wp)
         call go(10.0_wp, tstep=0.003_wp)
         ok = root_at(4*pi/100.0_wp)
         do n = 5, 60
            tr = n*pi/100.0_wp
            call go(tr - 0.001_wp, cont=.true., tstep=0.003_wp)
            ok = ok .and. stopped_at(tr - 0.001_wp)
            call go(10.0_wp, cont=.true., tstep=0.003_wp)
            ok = ok .and. root_at(tr)
         end do
         call check('many roots per step: tmax within the step, just before each root', ok)

         ! a root exactly at a point of the fixed step grid:
         call setup([ev_time], tiny_tol, taus=[1.0_wp])
         call start(0.0_wp)
         call go(3.0_wp, tstep=0.25_wp)
         ok = root_at(1.0_wp)
         call go(3.0_wp, cont=.true., tstep=0.25_wp)
         call check('root at a grid point is found once', ok .and. stopped_at(3.0_wp))

      end if

   end subroutine single_event_tests

   subroutine two_event_tests()
      !! cases with two event functions (vector class only)

      call setup([ev_x1, ev_x2], tiny_tol)
      call start(0.1_wp)
      ok = .true.
      do n = 1, 6   ! alternating functions, at multiples of pi/2
         call go(20.0_wp, cont=n > 1)
         ok = ok .and. root_at(n*pi2, ifun=2 - mod(n, 2))
      end do
      call check('two functions: roots found in order', ok)

      ! both roots in the same step: the first one in the direction of integration
      ! must be returned, whatever the order of the functions:
      do i = 1, 2
         call setup([ev_time, ev_time], tiny_tol, taus=merge([1.0_wp, 1.0001_wp], [1.0001_wp, 1.0_wp], i == 1), &
                    slopes=[1.0e6_wp, 1.0e6_wp])
         call start(0.0_wp)
         call go(3.0_wp)
         ok = root_at(1.0_wp, ifun=i)
         call go(3.0_wp, cont=.true.)
         ok = ok .and. root_at(1.0001_wp, ifun=3 - i)
         call go(3.0_wp, cont=.true.)
         call check('two close roots, function '//achar(48 + i)//' first: continue', ok .and. stopped_at(3.0_wp))

         call start(0.0_wp)
         call go(3.0_wp)
         ok = root_at(1.0_wp, ifun=i)
         call restart()
         call go(3.0_wp)
         ok = ok .and. root_at(1.0001_wp, ifun=3 - i)
         call restart()
         call go(3.0_wp)
         call check('two close roots, function '//achar(48 + i)//' first: restart', ok .and. stopped_at(3.0_wp))

         ! stop at a tmax between the two roots:
         call start(0.0_wp)
         call go(3.0_wp)
         ok = root_at(1.0_wp, ifun=i)
         call go(1.00005_wp, cont=.true.)
         ok = ok .and. stopped_at(1.00005_wp)
         call go(3.0_wp, cont=.true.)
         ok = ok .and. root_at(1.0001_wp, ifun=3 - i)
         call go(3.0_wp, cont=.true.)
         call check('two close roots, function '//achar(48 + i)//' first: tmax between them', &
                    ok .and. stopped_at(3.0_wp))
      end do

      ! the second root can be anywhere relative to the end of the integration step
      ! with the first root, including just after it (within the root tolerance):
      ok = .true.
      do i = 1, 200
         tr = 1.003_wp + i*0.5e-3_wp
         call setup([ev_time, ev_time], 1.0e-3_wp, taus=[1.0_wp, tr])
         call start(0.0_wp)
         call go(3.0_wp)
         ok = ok .and. root_at(1.0_wp, 1.0e-3_wp, ifun=1)
         call go(3.0_wp, cont=.true.)
         ok = ok .and. root_at(tr, 1.0e-3_wp, ifun=2)
         call go(3.0_wp, cont=.true.)
         ok = ok .and. stopped_at(3.0_wp)
      end do
      call check('second root just after the end of the step with the first one', ok)

      ! a function with a root at the start does not hide the other one:
      call setup([ev_time, ev_time], tiny_tol, taus=[0.0_wp, 1.0e-3_wp])
      call start(0.0_wp)
      call go(3.0_wp)
      ok = root_at(1.0e-3_wp, ifun=2)
      call go(3.0_wp, cont=.true.)
      call check('root of one function at the start: only the other one is found', ok .and. stopped_at(3.0_wp))

      ! both functions have a root at the same time:
      call setup([ev_time, ev_time], tiny_tol, taus=[1.0_wp, 1.0_wp])
      call start(0.0_wp)
      call go(3.0_wp)
      ok = root_at(1.0_wp, ifun=1)
      call go(3.0_wp, cont=.true.)
      call check('simultaneous roots are returned once', ok .and. stopped_at(3.0_wp))

      ! each function has its own root tolerance. only the crossing of the
      ! function with the larger one is within the tolerance of the start:
      call setup([ev_time, ev_time], sc(1.0e-4_wp), taus=1.0_wp + [0.5_wp, 0.5_wp]*sc(1.0e-4_wp), &
                 slopes=[1.0e6_wp, 1.0e6_wp], root_tol2=sc(1.0e-10_wp))
      call start(1.0_wp)
      call go(3.0_wp)
      call check('separate tolerances: only the function within its own is ignored at the start', &
                 root_at(1.0_wp + 0.5_wp*sc(1.0e-4_wp), ifun=2))

   end subroutine two_event_tests

   subroutine setup(events, root_tol, root_tol2, slopes, taus, use_bracket, int_tol)
      !! initialize the integrator to use (with one or two event functions)
      integer, dimension(:), intent(in) :: events           !! the event functions
      real(wp), intent(in) :: root_tol                      !! root tolerance
      real(wp), intent(in), optional :: root_tol2           !! for the second function, if different
      real(wp), dimension(:), intent(in), optional :: slopes !! scale factors (default is 1)
      real(wp), dimension(:), intent(in), optional :: taus  !! roots for `ev_time`
      logical, intent(in), optional :: use_bracket          !! only accept decreasing roots
      real(wp), intent(in), optional :: int_tol             !! integration tolerance (default is `tol`)
      real(wp) :: rtols(2), tl
      logical :: br
      n_events = size(events)
      ev(1:n_events) = events
      slope = 1.0_wp
      if (present(slopes)) slope(1:n_events) = slopes
      if (present(taus)) tau_event(1:n_events) = taus
      rtols = root_tol
      if (present(root_tol2)) rtols(2) = root_tol2
      tl = tol
      if (present(int_tol)) tl = int_tol
      br = .false.
      if (present(use_bracket)) br = use_bracket
      if (vector) then
         if (br) then
            call sv%initialize_event(2, 100000, osc, [tl], [tl], n_events, g_vector, rtols(1:n_events), &
                                     report=report, bracket=bracket_vector)
         else
            call sv%initialize_event(2, 100000, osc, [tl], [tl], n_events, g_vector, rtols(1:n_events), report=report)
         end if
      else
         if (br) then
            call se%initialize_event(2, 100000, osc, [tl], [tl], g_scalar, rtols(1), &
                                     report=report, bracket=bracket_scalar)
         else
            call se%initialize_event(2, 100000, osc, [tl], [tl], g_scalar, rtols(1), report=report)
         end if
      end if
   end subroutine setup

   subroutine start(tau)
      !! start a new problem at `tau`
      real(wp), intent(in) :: tau
      t = dir*tau
      y = [cos(t), -sin(t)]
      call restart()
   end subroutine start

   subroutine restart()
      !! start a new problem at the current point
      if (vector) then
         call sv%first_call()
      else
         call se%first_call()
      end if
   end subroutine restart

   subroutine go(tau_max, cont, tstep, tau_stop, mode)
      !! integrate to an event or `tau_max`
      real(wp), intent(in) :: tau_max
      logical, intent(in), optional :: cont      !! continue after a previous call
      real(wp), intent(in), optional :: tstep    !! step size (if `fixed`; default is 0.3)
      real(wp), intent(in), optional :: tau_stop !! `tstop`
      integer, intent(in), optional :: mode      !! integration mode
      real(wp), allocatable :: dt, tstop  ! (not present in the calls if not allocated)
      integer :: m
      if (fixed) then
         dt = 0.3_wp
         if (present(tstep)) dt = tstep
      end if
      if (present(tau_stop)) tstop = dir*tau_stop
      m = 1
      if (present(mode)) m = mode
      gval = -999.0_wp
      if (vector) then
         call sv%integrate_to_event(t, y, dir*tau_max, tstop=tstop, idid=idid, gval=gval(1:n_events), &
                                    integration_mode=m, tstep=dt, continue=cont)
      else
         call se%integrate_to_event(t, y, dir*tau_max, tstop=tstop, idid=idid, gval=gval(1), &
                                    integration_mode=m, tstep=dt, continue=cont)
      end if
      iroot = 0
      if (.not. vector .and. idid == 1000) iroot = 1
      if (vector .and. idid > 1000) iroot = idid - 1000
   end subroutine go

   logical function root_at(tau, root_tol, ifun)
      !! if the last call to `go` found a root at `tau`
      real(wp), intent(in) :: tau
      real(wp), intent(in), optional :: root_tol !! root tolerance, if not small
      integer, intent(in), optional :: ifun      !! the function with the root (default is 1)
      real(wp) :: dtau
      integer :: k
      dtau = etol
      if (present(root_tol)) dtau = dtau + 2.0_wp*root_tol
      k = 1
      if (present(ifun)) k = ifun
      root_at = iroot == k .and. abs(dir*t - tau) < dtau
   end function root_at

   logical function stopped_at(tau)
      !! if the last call to `go` stopped at `tau_max` with no root, with the correct state
      real(wp), intent(in) :: tau
      stopped_at = (idid == 2 .or. idid == 3) .and. dir*t == tau .and. abs(y(1) - cos(t)) < 10.0_wp*max(etol, sc(1.0e-6_wp))
   end function stopped_at

   function str(i, j) result(s)
      !! description of a slope and root tolerance
      integer, intent(in) :: i, j
      character(len=:), allocatable :: s
      character(len=40) :: tmp
      write (tmp, '(A,ES7.1,A,ES7.1,A)') ' (slope=', slopes(i), ', root_tol=', root_tols(j), ')'
      s = trim(tmp)
   end function str

   subroutine check(name, passed)
      !! record the result of a check
      character(len=*), intent(in) :: name
      logical, intent(in) :: passed
      n_checks = n_checks + 1
      if (passed) then
         write (*, '(A)') '  PASS: '//name
      else
         write (*, '(A)') '  FAIL: '//label//': '//name
         n_failed = n_failed + 1
      end if
   end subroutine check

end program ddeabm_event_test
!*****************************************************************************************
