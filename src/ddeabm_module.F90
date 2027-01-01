!*****************************************************************************************
!> author: Jacob Williams
!  license: BSD
!
!  Modern Fortran implementation of the DDEABM Adams-Bashforth algorithm.
!
!### See also
!   * [SLATEC](http://www.netlib.org/slatec/src/)
!
!### History
!   * Jacob Williams : July 2014 : Created module from the SLATEC Fortran 77 code.
!   * Development continues at [GitHub](https://github.com/jacobwilliams/ddeabm).
!
!### License
!  The original SLATEC code is a public domain work of the US Government.
!  The modifications are
!  [Copyright (c) 2014-2018, Jacob Williams](https://github.com/jacobwilliams/ddeabm/blob/master/LICENSE).
!
!@note This module depends on [roots-fortran](https://github.com/jacobwilliams/roots-fortran).
!      When compiled with FPM, this will automatically be downloaded (see `fpm.toml`)
!
!@note The default real kind (`wp`) can be
!      changed using optional preprocessor flags.
!      This library was built with real kind:
#ifdef REAL32
!      `real(kind=real32)` [4 bytes]
#elif REAL64
!      `real(kind=real64)` [8 bytes]
#elif REAL128
!      `real(kind=real128)` [16 bytes]
#else
!      `real(kind=real64)` [8 bytes]
#endif

module ddeabm_module

   use root_module, only: root_scalar, root_method_brent
   use iso_fortran_env

   implicit none

   private

#ifdef REAL32
   integer, parameter, public :: ddeabm_rk = real32   !! real kind used by this module [4 bytes]
#elif REAL64
   integer, parameter, public :: ddeabm_rk = real64   !! real kind used by this module [8 bytes]
#elif REAL128
   integer, parameter, public :: ddeabm_rk = real128  !! real kind used by this module [16 bytes]
#else
   integer, parameter, public :: ddeabm_rk = real64   !! real kind used by this module [8 bytes]
#endif

   integer, parameter :: wp = ddeabm_rk  !! local copy of `ddeabm_rk` with a shorter name

   !parameters:
   integer, parameter, public :: ddeabm_default_max_order = 12  !! default maximum order of the method
   integer, parameter, public :: ddeabm_max_order_limit = 20    !! largest allowed value of the maximum order
   real(wp), parameter :: d1mach2 = huge(1.0_wp)        !! the largest magnitude
   real(wp), parameter :: d1mach4 = epsilon(1.0_wp)     !! the largest relative spacing

   type, public :: ddeabm_class

      !! The main DDEABM integration class.

      private

      integer :: neq = 0
            !! the number of (first order) differential equations to be integrated (>=0)

      integer :: maxnum = 500
            !!  the expense of solving the problem is monitored by counting the
            !!  number of steps attempted. when this exceeds `maxnum`, the counter
            !!  is reset to zero and the user is informed about possible excessive
            !!  work.

      procedure(deriv_func), pointer :: df => null()
            !!  to define the system of first order differential equations
            !!  which is to be solved.  for the given values of `x` and the
            !!  vector `u(*)=(u(1),u(2),...,u(neq))`, the subroutine must
            !!  evaluate the `neq` components of the system of differential
            !!  equations `du/dx=df(x,u)` and store the derivatives in the
            !!  array `uprime(*)`, that is, `uprime(i) = du(i)/dx` for
            !!  equations `i=1,...,neq`.

      procedure(report_func), pointer :: report => null()
            !! a function for reporting the integration steps (optional).
            !! this can be associated in [[ddeabm_initialize]] or
            !! [[ddeabm_with_event_initialize]], and is enabled
            !! using the `mode` argument in [[ddeabm_wrapper]]
            !! or [[ddeabm_with_event_wrapper]]

      !tolerances
      logical :: scalar_tols = .true.
      real(wp), allocatable, dimension(:) :: rtol        !! the user input rel tol
      real(wp), allocatable, dimension(:) :: atol        !! the user input abs tol
      real(wp), allocatable, dimension(:) :: rtol_tmp    !! rel tol used internally
      real(wp), allocatable, dimension(:) :: atol_tmp    !! abs tol used internally

      integer, dimension(4) :: info = 0  !! info array

      ! initial step mode:
      integer :: initial_step_mode = 1    !! how to choose the initial step `h`:
                                          !!
                                          !! 1. Use [[dhstrt]].
                                          !! 2. Use the older (quicker) algorithm.
                                          !! 3. Use a user-specified value.
      real(wp) :: initial_step_size = 0.0_wp !! when `initial_step_mode=3`, the `h` value to use.
                                             !! (for the other modes, this will also contain the value used)
      real(wp) :: max_step_size = 0.0_wp !! maximum step size magnitude. If `<=0`, there is no limit.
      integer :: max_order = ddeabm_default_max_order !! maximum order of the method (`1` to `ddeabm_max_order_limit`)

      !variables formerly in work arrays:

      integer :: icount = 0         !! replaced `iwork(liw)` in original code
      real(wp) :: tprev = 0.0_wp    !! replaced `rwork(itstar)` in original code

      !these were fixed in the original code:
      real(wp), dimension(:), allocatable :: two     !! \( 2^i \) array
      real(wp), dimension(:), allocatable :: gstr    !! \( | \gamma^{*}_i | \) array

      real(wp), allocatable, dimension(:)    :: ypout    !! `(neq)` contains the approximate derivative
                                                         !! of the solution component `y(i)`.  in [[ddeabm]], it
                                                         !! is obtained by calling subroutine `df` to
                                                         !! evaluate the differential equation using `t` and
                                                         !! `y(*)` when `idid=1` or `2`, and by interpolation
                                                         !! when `idid=3`.
      real(wp), allocatable, dimension(:)    :: yp       !! `(neq)`
      real(wp), allocatable, dimension(:)    :: yy       !! `(neq)`
      real(wp), allocatable, dimension(:)    :: wt       !! `(neq)`
      real(wp), allocatable, dimension(:)    :: p        !! `(neq)`
      real(wp), allocatable, dimension(:, :)  :: phi      !! `(neq,max(max_order+4,6))`. Columns `1:max_order+2`
                                                         !! are the modified divided differences, and the last
                                                         !! two are used for roundoff control.
      ! these are sized using the maximum order `max_order`:
      real(wp), allocatable, dimension(:)    :: alpha    !! `(max_order)`
      real(wp), allocatable, dimension(:)    :: beta     !! `(max_order)`
      real(wp), allocatable, dimension(:)    :: psi      !! `(max_order)`
      real(wp), allocatable, dimension(:)    :: v        !! `(max_order)`
      real(wp), allocatable, dimension(:)    :: w        !! `(max_order)`
      real(wp), allocatable, dimension(:)    :: sig      !! `(max_order+1)`
      real(wp), allocatable, dimension(:)    :: g        !! `(max_order+1)`
      real(wp), allocatable, dimension(:)    :: gi       !! `(max_order)`
      real(wp)                             :: h = 0.0_wp  !! the step size `h` to be attempted on the next step.
      real(wp)                             :: eps = 0.0_wp  !! if the tolerances have been increased by the
                                                            !! code (`idid=-2`), they were multiplied by `eps`.
      real(wp)                             :: x = 0.0_wp  !! contains the current value of the
                                                         !! independent variable, i.e. the farthest point
                                                         !! integration has reached. this will be different
                                                         !! from `t` only when interpolation has been
                                                         !! performed (`idid=3`).
      real(wp)                             :: xold = 0.0_wp
      real(wp)                             :: hold = 0.0_wp
      real(wp)                             :: told = 0.0_wp
      real(wp)                             :: delsgn = 0.0_wp
      real(wp)                             :: tstop = 0.0_wp  !! (see `info(4)`)
      real(wp)                             :: twou = 0.0_wp  !! machine dependent parameter
      real(wp)                             :: fouru = 0.0_wp  !! machine dependent parameter
      logical                              :: start = .false. !! indicator for [[dsteps]] code
      logical                              :: phase1 = .false. !! indicator for [[dsteps]] code
      logical                              :: nornd = .false. !! indicator for [[dsteps]] code
      logical                              :: stiff = .false. !! indicator for stiffness detection
      logical                              :: intout = .false. !! indicator for intermediate-output
      integer                              :: ns = 0
      integer                              :: kord = 0
      integer                              :: kold = 0
      integer                              :: init = 0  !! initialization indicator
      integer                              :: ksteps = 0  !! counter for attempted steps
      integer                              :: kle4 = 0  !! step counter for stiffness detection
      integer                              :: iquit = 0  !! termination flag
      integer                              :: kprev = 0
      integer                              :: ivc = 0
      integer, allocatable, dimension(:)     :: iv       !! `(max_order)`
      integer                              :: kgi = 0

      logical :: error = .false.  !! will be set in `stop_integration`.
                                  !! indicates an error and to
                                  !! abort the integration

   contains

      private

      procedure, non_overridable, public :: initialize => ddeabm_initialize
      procedure, non_overridable, public :: integrate => ddeabm_wrapper
      procedure, non_overridable, public :: destroy => destroy_ddeabm
      procedure, non_overridable, public :: first_call => ddeabm_new_problem
      procedure, non_overridable, public :: interpolate => ddeabm_interp !! state interpolation function

      procedure, non_overridable, public :: stop_integration => ddeabm_stop_integration
                !! user can call this in `df` routine to stop the integration
      procedure, non_overridable, public :: resume_integration => ddeabm_resume_integration
                !! call this after an interrupted task (`idid` = -1, -2, -3, -4)
                !! to continue the integration (equivalent to setting `info(1)=1`)

      !support routines:
      procedure, non_overridable :: set_working_tols
      procedure, non_overridable :: ddeabm
      procedure, non_overridable :: ddes
      procedure, non_overridable :: dhstrt
      procedure, non_overridable :: dsteps

   end type ddeabm_class

   type, extends(ddeabm_class), public :: ddeabm_with_event_class

        !! A version of [[ddeabm_class]] with event location (root finding).
        !!
        !! Call *initialize_event* to set up the integration.

      private

      real(wp) :: tol = 0.0_wp  !! tolerance for root finding

      real(wp) :: t_saved = 0.0_wp           !! time of last successful step
                                             !! (used to continue after a root finding)
      real(wp), dimension(:), allocatable :: x_saved !! state of last successful step.  size `(neq)`.
                                                     !! (used to continue after a root finding)
      real(wp) :: t_resume = 0.0_wp          !! time from which to resume event checking
                                             !! within the last step (the location of the
                                             !! last root found)
      logical :: resume_pending = .false.    !! if the interval `[t_resume, t_saved]` of the
                                             !! last step has not yet been checked for events
      logical :: root_at_resume = .false.    !! if `t_resume` is a root of the event function
                                             !! (it can also be the `tmax` of the previous call)

      real(wp) :: t_initial = 0.0_wp         !! initial time of the problem (a root there is ignored)
      logical :: has_t_initial = .false.     !! if `t_initial` has been set

      procedure(event_func), pointer :: gfunc => null()  !! event function: g(t,x)=0 at event

      procedure(bracket_func), pointer :: bracket => null()
            !! a function for determining if the root is bracketed.
            !! the default just checks for a sign change in the event function.
            !! the user can specify this to use other conditions.

   contains

      private

      procedure, non_overridable, public :: initialize_event => ddeabm_with_event_initialize
      procedure, non_overridable, public :: integrate_to_event => ddeabm_with_event_wrapper
            !! main routine for integration to an event
            !! (note that *integrate* can also still be used from [[ddeabm_class]])

   end type ddeabm_with_event_class

   type, extends(ddeabm_class), public :: ddeabm_with_event_class_vec

        !! A version of [[ddeabm_class]] with event location (root finding)
        !! of a vector function (it will stop on the first root it encounters)
        !!
        !! Call *initialize_event* to set up the integration.
        !!
        !! See also: [[ddeabm_with_event_class]]

      private

      integer :: n_g_eqns = 0 !! number of `gfunc` event equations

      real(wp), dimension(:), allocatable :: tol   !! tolerance for root finding.
                                                   !! this is a vector (size `n_g_eqns`)

      real(wp) :: t_saved = 0.0_wp            !! time of last successful step
                                              !! (used to continue after a root finding)
      real(wp), dimension(:), allocatable :: x_saved !! state of last successful step.  size `(neq)`.
                                                     !! (used to continue after a root finding)
      real(wp) :: t_resume = 0.0_wp           !! time from which to resume event checking
                                              !! within the last step (the location of the
                                              !! last root found)
      logical :: resume_pending = .false.     !! if the interval `[t_resume, t_saved]` of the
                                              !! last step has not yet been checked for events
      integer :: i_resume = 0                 !! the event function whose root was found at `t_resume`
                                              !! (0 if `t_resume` is the `tmax` of the previous call)

      real(wp) :: t_initial = 0.0_wp         !! initial time of the problem (a root there is ignored)
      logical :: has_t_initial = .false.     !! if `t_initial` has been set

      procedure(event_func_vec), pointer :: gfunc => null()  !! event function: g(t,x)=0 at event

      procedure(bracket_func_vec), pointer :: bracket => null()
            !! a function for determining if the root is bracketed.
            !! the default just checks for a sign change in the event function.
            !! the user can specify this to use other conditions.

   contains

      private

      procedure, non_overridable, public :: initialize_event => ddeabm_with_event_initialize_vec
      procedure, non_overridable, public :: integrate_to_event => ddeabm_with_event_wrapper_vec
            !! main routine for integration to an event
            !! (note that *integrate* can also still be used from [[ddeabm_class]])

   end type ddeabm_with_event_class_vec

   abstract interface

      subroutine deriv_func(me, t, x, xdot)
            !! Interface to the [[ddeabm_class]] derivative function.
            !!
            !! Known as `df` in the documentation. provided by the user
            !! to define the system of first order differential equations
            !! which is to be solved.  for the given values of t and the
            !! vector x(*)=(x(1),x(2),...,x(neq)), the subroutine must
            !! evaluate the neq components of the system of differential
            !! equations dx/dt=df(t,x) and store the derivatives in the
            !! array xdot(*), that is, xdot(i) = dx(i)/dt for
            !! equations i=1,...,neq.
         import :: wp, ddeabm_class
         implicit none
         class(ddeabm_class), intent(inout) :: me
         real(wp), intent(in)               :: t    !! time
         real(wp), dimension(:), intent(in)  :: x    !! state
         real(wp), dimension(:), intent(out) :: xdot !! derivative of state (\( dx/dt \))
      end subroutine deriv_func

      subroutine report_func(me, t, x)
         !! Interface to the step reporting function.
         import :: wp, ddeabm_class
         implicit none
         class(ddeabm_class), intent(inout) :: me
         real(wp), intent(in)               :: t    !! time
         real(wp), dimension(:), intent(in)  :: x    !! state
      end subroutine report_func

      function bracket_func(me, t1, t2, x1, x2, g1, g2) result(bracketed)
            !! function to determine if a root is bracketed
         import :: wp, ddeabm_with_event_class
         implicit none
         class(ddeabm_with_event_class), intent(inout) :: me
         real(wp), intent(in)               :: t1  !! first time point
         real(wp), intent(in)               :: t2  !! second time point
         real(wp), dimension(:), intent(in)  :: x1  !! state at t1
         real(wp), dimension(:), intent(in)  :: x2  !! state at t1
         real(wp), intent(in)               :: g1  !! event function value at t1
         real(wp), intent(in)               :: g2  !! event function value at t2
         logical                           :: bracketed  !! if the root is bracketed
      end function bracket_func

      subroutine event_func(me, t, x, g)
            !! Interface to the [[ddeabm_with_event_class]] scalar event function.
         import :: wp, ddeabm_with_event_class
         implicit none
         class(ddeabm_with_event_class), intent(inout) :: me
         real(wp), intent(in)               :: t  !! time
         real(wp), dimension(:), intent(in)  :: x  !! state
         real(wp), intent(out)              :: g  !! event function: \( g(t,x) \).
                                                    !! The event is located when \( g(t,x)=0 \).
      end subroutine event_func

      subroutine event_func_vec(me, t, x, g, ig)
            !! Interface to the [[ddeabm_with_event_class_vec]] scalar event function.
         import :: wp, ddeabm_with_event_class_vec
         implicit none
         class(ddeabm_with_event_class_vec), intent(inout) :: me
         real(wp), intent(in)               :: t  !! time
         real(wp), dimension(:), intent(in)  :: x  !! state
         real(wp), dimension(:), intent(out) :: g  !! vector event function: \( g(t,x) \).
                                                    !! The event is located when any \( g(t,x)=0 \).
         integer, intent(in), optional       :: ig !! the event function to compute:
                                                    !!
                                                    !! * if not present, then they are all computed.
                                                    !! * if `i>0` then `g(i)` is computed, and
                                                    !!   the other elements are ignored.
                                                    !!
                                                    !! If `i<=0` or `i>ng`, then this is a fatal error.
      end subroutine event_func_vec

      function bracket_func_vec(me, ig, t1, t2, x1, x2, g1, g2) result(bracketed)
            !! function to determine if a root is bracketed (vector event version)
         import :: wp, ddeabm_with_event_class_vec
         implicit none
         class(ddeabm_with_event_class_vec), intent(inout) :: me
         integer, intent(in), optional       :: ig  !! the event function number
         real(wp), intent(in)               :: t1  !! first time point
         real(wp), intent(in)               :: t2  !! second time point
         real(wp), dimension(:), intent(in)  :: x1  !! state at t1
         real(wp), dimension(:), intent(in)  :: x2  !! state at t1
         real(wp), intent(in)               :: g1  !! event function ig value at t1
         real(wp), intent(in)               :: g2  !! event function ig value at t2
         logical                           :: bracketed  !! if the root is bracketed
      end function bracket_func_vec

   end interface

contains
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Call this to abort the integration if there is an error.
!  (Can be called in `df` by the user.) The step
!  will be considered invalid and not returned.
!
!@note This will produce an `idid = -1000` exit code from the integrator.

   subroutine ddeabm_stop_integration(me)

      implicit none

      class(ddeabm_class), intent(inout) :: me

      me%error = .true.

   end subroutine ddeabm_stop_integration
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Call this to continue the integration after an interrupted task
!  (`idid` = -1, -2, -3, or -4). This is equivalent to setting
!  `info(1) = 1` as described in the [[ddeabm]] documentation.
!  It has no effect if the previous task was not interrupted.
!
!  Note that for `idid=-2` the relaxed tolerances recommended by the
!  code are retained and used for the remainder of the problem.
!  For `idid=-3`, the problem must be corrected (a positive `atol`)
!  by calling `initialize` again, which also restarts the problem.

   subroutine ddeabm_resume_integration(me)

      implicit none

      class(ddeabm_class), intent(inout) :: me

      if (me%info(1) == -1) me%info(1) = 1

   end subroutine ddeabm_resume_integration
!*****************************************************************************************

!*****************************************************************************************
!>
!  Set the working copy of the tolerances (`rtol_tmp`, `atol_tmp`)
!  which may be modified by [[ddes]].
!
!  They are only reset to the user values at the start of a new problem,
!  so that tolerances increased by the code (`idid=-2`) are retained
!  if the integration is resumed.

   subroutine set_working_tols(me)

      implicit none

      class(ddeabm_class), intent(inout) :: me

      ! (if the class has not been initialized, the tolerances are not
      ! allocated, and ddeabm will return an error)
      if (me%info(1) == 0 .and. allocated(me%rtol) .and. allocated(me%atol)) then
         me%rtol_tmp = me%rtol
         me%atol_tmp = me%atol
      end if

   end subroutine set_working_tols
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Call this to indicate that a new problem is being solved.
!  It sets `info(1) = 0` (see [[ddeabm]] documentation).

   subroutine ddeabm_new_problem(me)

      implicit none

      class(ddeabm_class), intent(inout) :: me

      me%info(1) = 0
      me%error = .false.

      select type (me)
      class is (ddeabm_with_event_class)
         if (allocated(me%x_saved)) deallocate (me%x_saved)
         me%resume_pending = .false.
         me%has_t_initial = .false.
         me%root_at_resume = .false.
      class is (ddeabm_with_event_class_vec)
         if (allocated(me%x_saved)) deallocate (me%x_saved)
         me%resume_pending = .false.
         me%has_t_initial = .false.
         me%i_resume = 0
      end select

   end subroutine ddeabm_new_problem
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Initialize the [[ddeabm_class]], and set the variables that
!  cannot be changed during a problem.

   subroutine ddeabm_initialize(me, neq, maxnum, df, rtol, atol, report, initial_step_mode, initial_step_size, &
                                max_step_size, max_order)

      implicit none

      class(ddeabm_class), intent(inout)   :: me
      integer, intent(in)                  :: neq     !! number of equations to be integrated
      integer, intent(in)                  :: maxnum  !! maximum number of integration steps allowed
      procedure(deriv_func)               :: df      !! derivative function dx/dt
      real(wp), dimension(:), intent(in)    :: rtol    !! relative tolerance for integration (see [[ddeabm]])
      real(wp), dimension(:), intent(in)    :: atol    !! absolution tolerance for integration (see [[ddeabm]])
      procedure(report_func), optional     :: report  !! reporting function
      integer, intent(in), optional         :: initial_step_mode !! how to choose the initial step `h`:
                                                             !!
                                                             !! 1. Use [[dhstrt]].
                                                             !! 2. Use the older (quicker) algorithm.
                                                             !! 3. Use the user-specified value `initial_step_size` (>0).
      real(wp), intent(in), optional        :: initial_step_size !! for `initial_step_mode=3`
      real(wp), intent(in), optional        :: max_step_size !! maximum step size magnitude (>0).
                                                             !! If not present, the step size is not limited.
      integer, intent(in), optional         :: max_order !! maximum order of the method
                                                         !! (`1` to `ddeabm_max_order_limit`). If not present,
                                                         !! `ddeabm_default_max_order` (12) is used.
                                                         !! A lower value can improve stability on some problems.
                                                         !! A higher value can reduce the number of steps for very
                                                         !! tight tolerances when using higher precision (`REAL128`).

      logical :: vector_tols
      integer :: i, j, k
      integer :: kmax !! maximum order of the method
      character(len=100) :: msg !! error message

      !initialize the class:
      call me%destroy()

      !maximum order of the method:
      kmax = ddeabm_default_max_order
      if (present(max_order)) then
         if (max_order < 1 .or. max_order > ddeabm_max_order_limit) then
            write (msg, '(A,I0,A,I0)') 'Error in ddeabm_initialize: max_order must be in the range 1 to ', &
               ddeabm_max_order_limit, '. It was ', max_order
            error stop trim(msg)
         end if
         kmax = max_order
      end if
      me%max_order = kmax

      !number of equations:
      me%neq = neq

      !maximum number of steps:
      me%maxnum = maxnum

      !set the derivative routine pointer:
      me%df => df

      !set the report function (optional):
      if (present(report)) then
         me%report => report
      else
         nullify (me%report)
      end if

      !allocate the work arrays:
      allocate (me%ypout(neq))
      allocate (me%yp(neq))
      allocate (me%yy(neq))
      allocate (me%wt(neq))
      allocate (me%p(neq))
      allocate (me%phi(neq, max(kmax + 4, 6)))  ! (dhstrt uses columns 3:6 as work arrays)
      allocate (me%alpha(kmax), me%beta(kmax), me%psi(kmax), me%v(kmax), me%w(kmax), me%gi(kmax))
      allocate (me%sig(kmax + 1), me%g(kmax + 1))
      allocate (me%iv(kmax))
      me%alpha = 0.0_wp
      me%beta = 0.0_wp
      me%psi = 0.0_wp
      me%v = 0.0_wp
      me%w = 0.0_wp
      me%gi = 0.0_wp
      me%sig = 0.0_wp
      me%g = 0.0_wp
      me%iv = 0
      ! so that interpolation before the first step is well defined:
      me%ypout = 0.0_wp
      me%yp = 0.0_wp
      me%yy = 0.0_wp
      me%wt = 0.0_wp
      me%p = 0.0_wp
      me%phi = 0.0_wp

      !tolerances:
      ! [for now, we are considering these unchangeable, although they do not have to be]
      ! each of rtol and atol can be size 1 (used for all equations) or size neq.

      if (size(rtol) /= 1 .and. size(rtol) /= neq) &
         error stop 'Error in ddeabm_initialize: rtol must be size 1 or neq'
      if (size(atol) /= 1 .and. size(atol) /= neq) &
         error stop 'Error in ddeabm_initialize: atol must be size 1 or neq'

      vector_tols = (size(rtol) == neq .or. size(atol) == neq) .and. neq > 1
      me%scalar_tols = .not. vector_tols

      if (me%scalar_tols) then
         allocate (me%rtol(1)); allocate (me%rtol_tmp(1))
         allocate (me%atol(1)); allocate (me%atol_tmp(1))
         me%rtol = rtol(1)
         me%atol = atol(1)
      else
         ! a size-1 tolerance is used for all the equations
         allocate (me%rtol(neq)); allocate (me%rtol_tmp(neq))
         allocate (me%atol(neq)); allocate (me%atol_tmp(neq))
         if (size(rtol) == 1) then
            me%rtol = rtol(1)
         else
            me%rtol = rtol
         end if
         if (size(atol) == 1) then
            me%atol = atol(1)
         else
            me%atol = atol
         end if
      end if

      !Compute the two and gstr arrays:
      !  Note: this is a modification of the original dsteps code.
      !  The full-precision coefficients are used here, instead
      !  of the less precise ones in the original.
      !  These are computed recursively using the equation on p. 159 of
      !  Shampine/Gordon, "Computer Solution of Ordinary Differential Equations", 1975.
      allocate (me%two(kmax + 1))
      allocate (me%gstr(0:kmax + 1))
      do i = 1, kmax + 1
         me%two(i) = 2.0_wp**i
      end do
      me%gstr = 0.0_wp
      me%gstr(0) = 1.0_wp
      do i = 1, kmax + 1
         k = 1
         do j = i - 1, 0, -1
            k = k + 1
            me%gstr(i) = me%gstr(i) + 1.0_wp/real(k, wp)*me%gstr(j)
         end do
         me%gstr(i) = -me%gstr(i)
      end do
      me%gstr = abs(me%gstr)

      ! initial step size (can have initial_step_mode 1, 2, or 3):
      me%initial_step_size = 0.0_wp ! dummy value (only used if initial_step_mode is 3)
      if (present(initial_step_mode)) then
         select case (initial_step_mode)
         case (1, 2, 3)
            me%initial_step_mode = initial_step_mode
            if (initial_step_mode == 3) then
               if (present(initial_step_size)) then
                  if (initial_step_size > 0.0_wp) then
                     me%initial_step_size = initial_step_size
                  else
                     error stop 'Error in ddeabm_initialize: initial_step_size must be > 0'
                  end if
               else
                  error stop 'Error in ddeabm_initialize: initial_step_size must be input when initial_step_mode=3'
               end if
            end if
         case default
            error stop 'Error in ddeabm_initialize: invalid input for initial_step_mode'
         end select
      else
         me%initial_step_mode = 1 ! original method (dhstrt) if none is specified
      end if

      ! maximum step size (optional):
      me%max_step_size = 0.0_wp ! no limit
      if (present(max_step_size)) then
         if (max_step_size > 0.0_wp) then
            me%max_step_size = max_step_size
         else
            error stop 'Error in ddeabm_initialize: max_step_size must be > 0'
         end if
      end if

   end subroutine ddeabm_initialize
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Initialize [[ddeabm_with_event_class]] class,
!  and set the variables that cannot be changed during a problem.
!
!### See also
!  * [[ddeabm_initialize]]

   subroutine ddeabm_with_event_initialize(me, neq, maxnum, df, rtol, atol, &
                                           g, root_tol, report, bracket, &
                                           initial_step_mode, initial_step_size, max_step_size, max_order)

      implicit none

      class(ddeabm_with_event_class), intent(inout) :: me
      integer, intent(in)                           :: neq       !! number of equations to be integrated
      integer, intent(in)                           :: maxnum    !! maximum number of integration steps allowed
      procedure(deriv_func)                        :: df        !! derivative function \( dx/dt \)
      real(wp), dimension(:), intent(in)             :: rtol      !! relative tolerance for integration (see [[ddeabm]])
      real(wp), dimension(:), intent(in)             :: atol      !! absolution tolerance for integration (see [[ddeabm]])
      procedure(event_func)                        :: g         !! Event function \( g(t,x) \). This should be a smooth function
                                                              !! than can have values \( <0 \) and \( \ge 0 \).
                                                              !! When \( g=0 \) (within the tolerance),
                                                              !! then a root has been located and
                                                              !! the integration will stop.
      real(wp), intent(in)                          :: root_tol  !! tolerance for the root finding
      procedure(report_func), optional              :: report    !! reporting function
      procedure(bracket_func), optional             :: bracket   !! root bracketing function. if not present,
                                                              !! the default is used.
      integer, intent(in), optional         :: initial_step_mode !! how to choose the initial step `h`:
                                                             !!
                                                             !! 1. Use [[dhstrt]].
                                                             !! 2. Use the older (quicker) algorithm.
                                                             !! 3. Use the user-specified value `initial_step_size` (>0).
      real(wp), intent(in), optional        :: initial_step_size !! for `initial_step_mode=3`
      real(wp), intent(in), optional        :: max_step_size !! maximum step size magnitude (>0).
                                                             !! If not present, the step size is not limited.
      integer, intent(in), optional         :: max_order !! maximum order of the method
                                                         !! (`1` to `ddeabm_max_order_limit`). If not present,
                                                         !! `ddeabm_default_max_order` (12) is used.
                                                         !! A lower value can improve stability on some problems.
                                                         !! A higher value can reduce the number of steps for very
                                                         !! tight tolerances when using higher precision (`REAL128`).

      !base class initialization:
      call me%initialize(neq, maxnum, df, rtol, atol, report, initial_step_mode, initial_step_size, &
                         max_step_size, max_order)

      ! saved time and state:
      if (allocated(me%x_saved)) deallocate (me%x_saved)

      !event finding variables:
      me%tol = root_tol
      me%gfunc => g

      ! bracketing function
      ! (if not specified, use the default):
      if (present(bracket)) then
         me%bracket => bracket
      else
         me%bracket => null()
      end if

   end subroutine ddeabm_with_event_initialize
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Initialize [[ddeabm_with_event_class_vec]] class,
!  and set the variables that cannot be changed during a problem.
!
!### See also
!  * [[ddeabm_initialize]]

   subroutine ddeabm_with_event_initialize_vec(me, neq, maxnum, df, rtol, atol, &
                                               ng, g, root_tol, report, bracket, &
                                               initial_step_mode, initial_step_size, max_step_size, max_order)

      implicit none

      class(ddeabm_with_event_class_vec), intent(inout) :: me
      integer, intent(in)                           :: neq       !! number of equations to be integrated
      integer, intent(in)                           :: maxnum    !! maximum number of integration steps allowed
      procedure(deriv_func)                        :: df        !! derivative function \( dx/dt \)
      real(wp), dimension(:), intent(in)             :: rtol      !! relative tolerance for integration (see [[ddeabm]])
      real(wp), dimension(:), intent(in)             :: atol      !! absolution tolerance for integration (see [[ddeabm]])
      integer, intent(in)                           :: ng        !! number of event functions in `g`
      procedure(event_func_vec)                    :: g         !! Event function \( g(t,x) \). This should be a smooth function
                                                              !! than can have values \( <0 \) and \( \ge 0 \).
                                                              !! When \( g=0 \) (within the tolerance),
                                                              !! then a root has been located and
                                                              !! the integration will stop.
      real(wp), dimension(:), intent(in)             :: root_tol  !! tolerance for the root finding.
                                                              !! This should be sized `ng` or `1` (in which
                                                              !! case the value is used for all elements)
      procedure(report_func), optional              :: report    !! reporting function
      procedure(bracket_func_vec), optional         :: bracket   !! root bracketing function. if not present,
                                                              !! the default is used.
      integer, intent(in), optional         :: initial_step_mode !! how to choose the initial step `h`:
                                                             !!
                                                             !! 1. Use [[dhstrt]].
                                                             !! 2. Use the older (quicker) algorithm.
                                                             !! 3. Use the user-specified value `initial_step_size` (>0).
      real(wp), intent(in), optional        :: initial_step_size !! for `initial_step_mode=3`
      real(wp), intent(in), optional        :: max_step_size !! maximum step size magnitude (>0).
                                                             !! If not present, the step size is not limited.
      integer, intent(in), optional         :: max_order !! maximum order of the method
                                                         !! (`1` to `ddeabm_max_order_limit`). If not present,
                                                         !! `ddeabm_default_max_order` (12) is used.
                                                         !! A lower value can improve stability on some problems.
                                                         !! A higher value can reduce the number of steps for very
                                                         !! tight tolerances when using higher precision (`REAL128`).

      !base class initialization:
      call me%initialize(neq, maxnum, df, rtol, atol, report, initial_step_mode, initial_step_size, &
                         max_step_size, max_order)

      !event finding variables:
      me%n_g_eqns = ng
      allocate (me%tol(ng))
      if (size(root_tol) == 1) then
         me%tol = root_tol(1) ! use this one for all of them
      elseif (size(root_tol) == ng) then
         me%tol = root_tol
      else
         write (*, *) 'Error in ddeabm_with_event_initialize_vec: '// &
            'incorrect size for root_tol input. Using first element only.'
         me%tol = root_tol(1)
      end if
      me%gfunc => g

      ! bracketing function
      ! (if not specified, use the default):
      if (present(bracket)) then
         me%bracket => bracket
      else
         me%bracket => null()
      end if

   end subroutine ddeabm_with_event_initialize_vec
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Destructor for [[ddeabm_class]].

   subroutine destroy_ddeabm(me)

      implicit none

      class(ddeabm_class), intent(out) :: me

   end subroutine destroy_ddeabm
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Wrapper routine for [[ddeabm]].
!
!  If starting a new problem, must first call `me%first_call()`.
!
!@note After an interrupted task (`idid` = -1, -2, -3, -4), call
!      `me%resume_integration()` to continue. For `idid=-2`, the
!      tolerances increased by the code are used from then on.

   subroutine ddeabm_wrapper(me, t, y, tout, tstop, idid, integration_mode, tstep)

      implicit none

      class(ddeabm_class), intent(inout)        :: me
      real(wp), intent(inout)                   :: t
      real(wp), dimension(me%neq), intent(inout) :: y
      real(wp), intent(in)                      :: tout    !! time at which a solution is desired.
      real(wp), intent(in), optional             :: tstop   !! for some problems it may not be permissible to integrate
                                                        !! past a point `tstop` because a discontinuity occurs there
                                                        !! or the solution or its derivative is not defined beyond
                                                        !! `tstop`.  when you have declared a `tstop` point (see `info(4)`),
                                                        !! you have told the code not to integrate past `tstop`.
                                                        !! in this case any `tout` beyond `tstop` is invalid input.
                                                        !! [not used if not present]
      integer, intent(out)                      :: idid    !! indicator reporting what the code did.
                                                        !! you must monitor this integer variable to
                                                        !! decide what action to take next.
      integer, intent(in), optional :: integration_mode     !! Step mode:
                                                        !! *1* - normal integration from `t` to `tout`, no reporting [default].
                                                        !! *2* - normal integration from `t` to `tout`, report each step.
      real(wp), intent(in), optional :: tstep    !! Fixed time step to use for `integration_mode=2`.
                                             !! If not present, then default integrator steps are used.
                                             !! If `integration_mode=1`, then this is ignored.

      integer :: mode                 !! local copy of `integration_mode`
      logical :: fixed_output_step    !! if reporting output at a fixed step size
      real(wp) :: t2                  !! for fixed step size: an intermediate step
      logical :: last                 !! for fixed step size: the last step
      real(wp) :: dt                  !! for fixed step size: actual signed time step
      real(wp) :: direction           !! direction of integration for
                                    !! fixed step size: `+1: dt>=0`, `-1: dt<0`

      !optional input:
      if (present(integration_mode)) then
         mode = integration_mode
      else
         mode = 1  !default
      end if

      ! if we are reporting the output at a fixed step size:
      fixed_output_step = present(tstep) .and. mode == 2
      if (fixed_output_step) then
         direction = sign(1.0_wp, tout - t)
         dt = direction*abs(tstep)
         last = .false.
      end if

      !check for invalid inputs:
      if (mode /= 1 .and. mode /= 2) then
         call report_error('ddeabm_wrapper', 'integration_mode must be 1 or 2.', 0, 0)
         idid = -33
         return
      end if
      if ((mode == 2) .and. (.not. associated(me%report))) then
         call report_error('ddeabm_wrapper', 'REPORT procedure must be associated for integration_mode=2.', 0, 0)
         idid = -33
         return
      end if
      if (.not. allocated(me%rtol_tmp) .or. .not. allocated(me%atol_tmp)) then
         call report_error('ddeabm_wrapper', &
                           'the class has not been initialized.', 0, 0)
         idid = -33
         return
      end if

      !set info array:

      !info(1) is set when ddeabm_new_problem is called

      !info(2)
      if (me%scalar_tols) then
         me%info(2) = 0
      else
         me%info(2) = 1
      end if

      !info(3)
      if (mode == 2 .and. .not. fixed_output_step) then  !requires the intermediate steps
         me%info(3) = 1
      else
         me%info(3) = 0
      end if

      !info(4)
      if (present(tstop)) then
         me%info(4) = 1
         me%tstop = tstop
      else
         me%info(4) = 0
         me%tstop = 0.0_wp !not used
      end if

      call me%set_working_tols()

      select case (mode)
      case (1)  !normal integration with no reporting

         !call the lower-level routine:
         call me%ddeabm(neq=me%neq, &
                        t=t, &
                        y=y, &
                        tout=tout, &
                        info=me%info, &
                        rtol=me%rtol_tmp, &
                        atol=me%atol_tmp, &
                        idid=idid)

         !if there was a user-triggered error:
         if (me%error) idid = -1000

      case (2) !normal integration, reporting the default intermediate points

         call me%report(t, y)  !initial point

         do

            if (fixed_output_step) then
               t2 = t + dt  ! take one step to t2 and return
               last = direction*(tout - t2) <= 0.0_wp  ! if last point
               if (last) t2 = tout  ! adjust last time step if necessary
            else
               t2 = tout  ! take a step in the direction of tout and return
            end if

            !take one step (note: info(3)=1 for this case):
            call me%ddeabm(neq=me%neq, &
                           t=t, &
                           y=y, &
                           tout=t2, &
                           info=me%info, &
                           rtol=me%rtol_tmp, &
                           atol=me%atol_tmp, &
                           idid=idid)

            !if there was a user-triggered error:
            if (me%error) then
               idid = -1000
               exit
            end if

            !check status (see ddeabm or idid codes):
            if (idid > 0) call me%report(t, y)  ! report a successful intermediate or final step

            if (fixed_output_step) then
               if (last) exit  ! exit if finished
               if (.not. (idid == 2 .or. idid == 3)) exit  ! exit on error
            else
               if (idid /= 1) exit      ! exit if finished, or if there was an error
            end if

         end do

      end select

   end subroutine ddeabm_wrapper
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Wrapper routine for [[ddeabm]], with event finding.
!  It will integrate until `g(t,x)=0` or `t=tmax` (whichever comes first).
!  Note that a root at the initial time is ignored (user should check for
!  this manually). The initial time is considered to be a root if the event
!  function is zero there (`|g|` within the root tolerance), or if it changes
!  sign within the root tolerance (in time) of it, as it can when starting
!  from a root located by a previous call.
!
!  If starting a new problem, must first call `me%first_call()`.
!
!### See also
!  * Inspired by [sderoot](http://www.netlib.no/netlib/ode/sderoot.f),
!    but no code from that routine was used here.
!  * [[ddeabm_with_event_wrapper_vec]] -- for vector `g` function
!
!@note After an interrupted task (`idid` = -1, -2, -3, -4), call
!      `me%resume_integration()` to continue. For `idid=-2`, the
!      tolerances increased by the code are used from then on.

   subroutine ddeabm_with_event_wrapper(me, t, y, tmax, tstop, idid, gval, integration_mode, tstep, continue)

      implicit none

      class(ddeabm_with_event_class), intent(inout)   :: me
      real(wp), intent(inout)                         :: t
      real(wp), dimension(me%neq), intent(inout)       :: y
      real(wp), intent(in)                            :: tmax    !! max time at which a solution is desired.
                                                              !! (if root not located, it will integrate to `tmax`)
      real(wp), intent(in), optional                   :: tstop   !! for some problems it may not be permissible to integrate
                                                              !! past a point `tstop` because a discontinuity occurs there
                                                              !! or the solution or its derivative is not defined beyond
                                                              !! `tstop`.  when you have declared a `tstop` point (see `info(4)`),
                                                              !! you have told the code not to integrate past `tstop`.
                                                              !! in this case any `tmax` beyond `tstop` is invalid input.
                                                              !! [not used if not present]
      integer, intent(out)                            :: idid    !! indicator reporting what the code did.
                                                              !! you must monitor this integer variable to
                                                              !! decide what action to take next.
                                                              !! `idid=1000` means a root was found.
                                                              !! See [[ddeabm]] for other values.
      real(wp), intent(out)                           :: gval    !! value of the event function `g(t,x)` at the final time `t`
                                                              !! (not set if the inputs are invalid: `idid=-33`)
      integer, intent(in), optional :: integration_mode           !! Step mode:
                                                              !! *1* - normal integration from `t` to `tout`,
                                                              !!  no reporting [default].
                                                              !! *2* - normal integration from `t` to `tout`,
                                                              !!  report each step.
      real(wp), intent(in), optional :: tstep    !! Fixed time step to use for reporting and
                                             !! evaluation of the event function (the points are
                                             !! interpolated within each integrator step). If not
                                             !! present, then default integrator steps are used.
                                             !! The event function is also evaluated at the end of
                                             !! each integrator step.
      logical, intent(in), optional :: continue !! to continue after a previous event location.
                                            !! This option can be used after a previous call to this routine
                                            !! has found an event, to continue integration to the next event
                                            !! without having to restart the integration. It will not report
                                            !! the initial point (which would have been reported as the last
                                            !! point of the previous call). The rest of the integration step
                                            !! in which the previous event was found is checked for events
                                            !! (using interpolation) before integration continues.
                                            !! Limitation: on that remaining interval, the event function
                                            !! is ignored (it has a root at the start), so a second root of it
                                            !! within the same integration step will not be found.

      ! local variables:
      real(wp), dimension(:), allocatable :: y1  !! initial state in an interval
      real(wp), dimension(:), allocatable :: y2  !! final state in an interval
      real(wp), dimension(:), allocatable :: yc  !! interpolated state at `tc`
      real(wp) :: g1          !! value of event function at `t1`
      real(wp) :: g2          !! value of event function at `t2`
      real(wp) :: t1          !! initial time of an interval
      real(wp) :: t2          !! final time of an interval
      integer :: mode         !! local copy of integration_mode
      logical :: first        !! flag for the first interval
      logical :: mask         !! if the event function is to be ignored at the start of the interval
      logical :: ignore_start !! if a root within the root tolerance (in time) of
                              !! the initial time `t_start` is ignored
      real(wp) :: t_start     !! the initial time of the problem (if `ignore_start`)
      logical :: fixed_step   !! if reporting at the fixed step size `tstep`
      logical :: continuing   !! local copy of optional `continue` argument
      logical :: resuming     !! if the rest of the last step must be checked first
      logical :: found        !! if a root was found (or root finding failed)
      logical :: done         !! if finished after checking the rest of the last step
      real(wp) :: dt          !! for fixed step size: actual signed time step
      real(wp) :: direction   !! direction of integration: `+1: tmax>=t`, `-1: tmax<t`
      real(wp) :: t_anchor    !! for fixed step size: start of the reporting grid
      integer :: n_grid       !! for fixed step size: number of grid points reported after `t_anchor`

      idid = 0

      ! optional inputs:
      if (present(integration_mode)) then
         mode = integration_mode
      else
         mode = 1  !default
      end if
      if (present(continue)) then
         ! if there has not yet been a successful
         ! step yet, then proceed as normal without
         ! continuing. Otherwise, enable continue mode.
         continuing = (continue .and. allocated(me%x_saved))
      else
         continuing = .false.
      end if
      resuming = continuing .and. me%resume_pending
      fixed_step = present(tstep)

      !check for invalid inputs:
      if (mode /= 1 .and. mode /= 2) then
         call report_error('ddeabm_with_event_wrapper', &
                           'integration_mode must be 1 or 2.', 0, 0)
         idid = -33
         return
      end if
      if ((mode == 2) .and. (.not. associated(me%report))) then
         call report_error('ddeabm_with_event_wrapper', &
                           'REPORT procedure must be associated for integration_mode=2.', 0, 0)
         idid = -33
         return
      end if
      if (.not. allocated(me%rtol_tmp) .or. .not. allocated(me%atol_tmp)) then
         call report_error('ddeabm_with_event_wrapper', &
                           'the class has not been initialized.', 0, 0)
         idid = -33
         return
      end if
      if (.not. associated(me%gfunc)) then
         call report_error('ddeabm_with_event_wrapper', &
                           'the event function GFUNC has not been associated.', 0, 0)
         idid = -33
         return
      end if
      ! direction of integration (it cannot be changed when continuing):
      if (continuing) then
         direction = me%delsgn
      else
         direction = sign(1.0_wp, tmax - t)
      end if

      ! the fixed step reporting grid starts at the initial point,
      ! or at the last root found if continuing from one:
      if (resuming) then
         t_anchor = me%t_resume
      else if (continuing) then
         t_anchor = me%t_saved
      else
         t_anchor = t
      end if
      n_grid = 0

      if (resuming) then
         ! (the rest of the last step may be processed using interpolation
         ! only, so these are checked here rather than by ddes)
         if (direction*(tmax - me%t_resume) < 0.0_wp) then
            call report_error('ddeabm_with_event_wrapper', &
                              'cannot change the direction of integration when continuing.', 0, 0)
            idid = -33
            return
         end if
         if (present(tstop)) then
            if (direction*(tstop - me%t_resume) < 0.0_wp .or. direction*(tmax - tstop) > 0.0_wp) then
               call report_error('ddeabm_with_event_wrapper', &
                                 'tmax is beyond tstop. these instructions conflict.', 0, 0)
               idid = -33
               return
            end if
         end if
      end if

      if (fixed_step) then
         ! the step must advance the time everywhere on the interval
         ! (it is not lost in roundoff), and the number of points
         ! must not overflow the counter:
         dt = direction*abs(tstep)
         if (t_anchor + dt == t_anchor .or. tmax - dt == tmax .or. &
             abs(tmax - t_anchor) >= abs(dt)*real(huge(n_grid), wp)) then
            call report_error('ddeabm_with_event_wrapper', &
                              'tstep is too small (or zero) to advance the time.', 0, 0)
            idid = -33
            return
         end if
      end if

      ! work arrays:
      allocate (y1(me%neq), y2(me%neq), yc(me%neq))

      if (continuing) then
         ! if continuing, then we reset the t,y inputs
         ! to the values from the last successful step
         ! (note that an event may have been found in the
         ! last call, so the input values are not at the
         ! end of the step)
         t = me%t_saved
         y = me%x_saved
         me%info(1) = 1   ! continuation call
      end if

      !set info array:

      !info(1) is set when ddeabm_new_problem is called

      !info(2)
      if (me%scalar_tols) then
         me%info(2) = 0
      else
         me%info(2) = 1
      end if

      !info(3): intermediate-output mode: return after each integration step.
      ! the event is checked on each step, since the interpolating
      ! polynomial is only valid on the last step. If using a fixed
      ! step size, the reported points are interpolated within each step.
      me%info(3) = 1

      !info(4)
      if (present(tstop)) then
         me%info(4) = 1
         me%tstop = tstop
      else
         me%info(4) = 0
         me%tstop = 0.0_wp !not used
      end if

      call me%set_working_tols()

      ! a root at the initial time of the problem is ignored, including a crossing
      ! within the root tolerance (in time) of it (see locate_root). the initial time is
      ! saved, since this call may not be the first one (e.g, if the first one was
      ! interrupted before taking a step). a root just after any other starting
      ! point (such as the tmax of a previous call) is a new event, and is not ignored.
      ! note: this must be set before check_rest_of_last_step, which also uses locate_root.
      if (me%info(1) == 0) then   ! new problem
         me%t_initial = t
         me%has_t_initial = .true.
      end if
      ignore_start = me%has_t_initial
      t_start = me%t_initial

      if (resuming) then
         ! the last step was only checked for events up to the
         ! root that was found, so check the rest of it first:
         call check_rest_of_last_step(done)
         if (done) return
      else
         ! evaluate the event function at the initial point:
         t1 = t
         y1 = y
         call me%gfunc(t1, y1, g1)
         if (mode == 2 .and. .not. continuing) call me%report(t, y)  !initial point
      end if
      first = .true.  ! to ignore a root at the start of the first interval

      do

         ! take one step in the direction of tmax:
         call me%ddeabm(neq=me%neq, &
                        t=t, &
                        y=y, &
                        tout=tmax, &
                        info=me%info, &
                        rtol=me%rtol_tmp, &
                        atol=me%atol_tmp, &
                        idid=idid)

         !if there was a user-triggered error, return the last good point:
         if (me%error) then
            idid = -1000
            t = t1
            y = y1
            gval = g1
            me%resume_pending = .false.
            return
         end if

         ! invalid input (see ddeabm or idid codes): no integration was
         ! attempted, so the event function is not evaluated (gval is not set):
         if (idid == -33) then
            me%resume_pending = .false.
            return
         end if

         ! an interrupted task (idid = -1 to -4, see ddeabm or idid codes).
         ! (in intermediate-output mode, the integration has not advanced)
         if (idid < 0) then
            call me%gfunc(t, y, gval)
            me%resume_pending = .false.
            return
         end if

         !save the last successful step in the class:
         me%t_saved = t
         me%x_saved = y

         !evaluate event function at new point:
         t2 = t
         y2 = y
         call me%gfunc(t2, y2, g2)

         ! check for a root on [t1,t2] and report the points. ignore a root at the initial
         ! time of the problem. at any other starting point, only ignore it if it is exactly
         ! zero (it was found by a previous call): if it is only within the tolerance,
         ! the crossing may not have occurred yet.
         if (ignore_start .and. t1 == t_start) then
            mask = first .and. abs(g1) <= me%tol
         else
            mask = first .and. g1 == 0.0_wp
         end if
         call process_interval(t1, t2, y1, y2, g1, g2, mask, found)
         if (found) return

         ! integration is finished (see ddeabm or idid codes):
         if (idid == 2 .or. idid == 3) then
            gval = g2
            me%resume_pending = .false.
            return
         end if

         ! set up for next step:
         first = .false.
         g1 = g2
         t1 = t2
         y1 = y2

      end do

   contains

      subroutine process_interval(ta, tb, ya, yb, ga, gb, mask, found)

            !! Check for roots of the event function on `[ta,tb]`
            !! (which must be within the last integration step), and
            !! report the points on the interval (if `mode=2`).
            !!
            !! If using a fixed step size, the interval is divided at the points on
            !! the fixed step grid (using interpolation), so that the event function
            !! is evaluated at least every `tstep`, and each subinterval is checked
            !! in order.
            !!
            !! If a root is found, the outputs (`t`, `y`, `idid`, `gval`) are set.

         implicit none

         real(wp), intent(in)               :: ta    !! start of the interval
         real(wp), intent(in)               :: tb    !! end of the interval
         real(wp), dimension(:), intent(in) :: ya    !! state at `ta`
         real(wp), dimension(:), intent(in) :: yb    !! state at `tb`
         real(wp), intent(in)               :: ga    !! event function at `ta`
         real(wp), intent(in)               :: gb    !! event function at `tb`
         logical, intent(in)                :: mask  !! if the function is to be ignored on the first subinterval
         logical, intent(out)               :: found !! if a root was found
                                                     !! (or there was an error locating it)

         real(wp) :: tl                     !! start of the current subinterval
         real(wp) :: tn                     !! next point on the fixed step grid
         real(wp), dimension(me%neq) :: yl  !! state at `tl`
         real(wp), dimension(me%neq) :: yn  !! state at `tn`
         real(wp) :: gl, gn  !! event function at `tl` and `tn`
         logical :: m  !! mask for the current subinterval

         found = .false.
         if (tb == ta) return

         tl = ta
         yl = ya
         gl = ga
         m = mask

         if (fixed_step) then
            ! subintervals ending at the grid points in (ta,tb), before tmax:
            do
               tn = t_anchor + real(n_grid + 1, wp)*dt
               if (direction*(tn - tl) <= 0.0_wp) then
                  ! (should not happen) skip points not after tl
                  n_grid = n_grid + 1
                  cycle
               end if
               if (direction*(tn - tb) >= 0.0_wp .or. direction*(tn - tmax) >= 0.0_wp) exit
               call me%interpolate(tn, yn)
               call me%gfunc(tn, yn, gn)
               call locate_root(tl, tn, yl, yn, gl, gn, m, found)
               if (found) then
                  call root_located()
                  return
               end if
               if (mode == 2) call me%report(tn, yn)
               n_grid = n_grid + 1
               tl = tn
               yl = yn
               gl = gn
               m = .false.
            end do
         end if

         ! the last subinterval (or the whole interval):
         call locate_root(tl, tb, yl, yb, gl, gb, m, found)
         if (found) then
            call root_located()
            return
         end if

         ! (tn is only defined if fixed_step)
         if (fixed_step) then
            if (tb == tmax) then
               if (mode == 2) call me%report(tb, yb) ! the last point
            else if (tn == tb) then
               if (mode == 2) call me%report(tb, yb) ! a grid point at the end of the step
               n_grid = n_grid + 1
            end if
         else
            if (mode == 2) call me%report(tb, yb) ! the end of the integration step (or tmax)
         end if

      end subroutine process_interval

      subroutine root_located()

            !! A root (or an error locating it) was found by `locate_root`:
            !! report it, and set up for continuing from it.

         implicit none

         if (idid > 0) then ! a root was found
            if (mode == 2) call me%report(t, y) ! report the root
            ! a subsequent call with continue=.true. will
            ! check the rest of the step from this point:
            me%t_resume = t
            me%root_at_resume = .true.
            me%resume_pending = .true.
         end if

      end subroutine root_located

      subroutine locate_root(ta, tb, ya, yb, ga, gb, mask, found)

            !! Check for a root of the event function on `[ta,tb]` and,
            !! if there is one, locate it.
            !! If found, the outputs (`t`, `y`, `idid`, `gval`) are set.

         implicit none

         real(wp), intent(in)               :: ta    !! start of the interval
         real(wp), intent(in)               :: tb    !! end of the interval
         real(wp), dimension(:), intent(in) :: ya    !! state at `ta`
         real(wp), dimension(:), intent(in) :: yb    !! state at `tb`
         real(wp), intent(in)               :: ga    !! event function at `ta`
         real(wp), intent(in)               :: gb    !! event function at `tb`
         logical, intent(in)                :: mask  !! if the function is to be ignored
         logical, intent(out)               :: found !! if a root was found
                                                     !! (or there was an error locating it)

         real(wp) :: tzero   !! time where an event occurs in `[ta,tb]`
         real(wp) :: gzero   !! event function value at `tzero`
         integer :: iflag    !! root finder status flag

         found = .false.
         if (mask) return
         if (ga*gb > 0.0_wp) return  ! no change in sign of the event function

         ! the user bracket function can impose
         ! additional constraints on the root, so
         ! we check that now if it was associated:
         if (associated(me%bracket)) then
            if (.not. me%bracket(ta, tb, ya, yb, ga, gb)) return
         end if

         ! root somewhere on [ta,tb]
         ! call the root finder:
         found = .true.
         call root_scalar(root_method_brent, &
                          fun=zeroin_func, &
                          ax=ta, &
                          bx=tb, &
                          rtol=me%tol, &
                          ftol=me%tol, &
                          xzero=tzero, &
                          fzero=gzero, &
                          iflag=iflag, &
                          fax=ga, &
                          fbx=gb)
         if (iflag == 0 .and. ignore_start) then
            if (direction*(tzero - t_start) <= root_time_offset(t_start, me%tol)) then
               ! a root at the initial time: ignore it. this is not determined
               ! only by |g| at the initial time, since the root tolerance is
               ! applied to the time by the root finder: at a root located by a
               ! previous call (which can be just before the crossing), |g| can
               ! be much larger than the tolerance if the function changes quickly.
               found = .false.
               return
            end if
         end if
         if (iflag == 0) then ! root found at tzero
            idid = 1000 ! root found
            !evaluate again to get the final state for output:
            gval = zeroin_func(tzero)
            t = tzero
            y = yc
         else
            ! unlikely to occur since zeroin is
            ! "guaranteed" to converge, but just in case:
            call report_error('ddeabm_with_event_wrapper', &
                              'Error locating root.', 0, 0)
            idid = -2000 ! no root is found
            t = tb
            y = yb
            gval = gb
            me%resume_pending = .false.
         end if

      end subroutine locate_root

      subroutine check_rest_of_last_step(done)

            !! When continuing after a root was found, check the rest of the
            !! last integration step (`[t_resume, t_saved]`) for events, using
            !! interpolation. Points on this interval are also reported if necessary.
            !! On return, if not `done`, the integration continues from the end of
            !! the last step (`t1`, `y1`, `g1` are set for that).

         implicit none

         logical, intent(out) :: done !! if finished (a root was found or `tmax` was reached)

         logical :: reached_tmax !! if `tmax` is within the last step

         done = .false.

         ! the interval is from the last root to the end of the
         ! last step, or to tmax if it is before that:
         reached_tmax = direction*(me%t_saved - tmax) >= 0.0_wp
         t1 = me%t_resume
         call me%interpolate(t1, y1)
         call me%gfunc(t1, y1, g1)
         if (reached_tmax) then
            t2 = tmax
            call me%interpolate(t2, y2)
         else
            t2 = me%t_saved
            y2 = me%x_saved
         end if
         call me%gfunc(t2, y2, g2)

         ! ignore the function if it has a root at t1. note that this is
         ! not determined only by testing abs(g1) against the root tolerance:
         ! that tolerance is applied to the time by the root finder, so
         ! g1 can be much larger than it if the function changes quickly.
         ! t1 can also be just before the crossing, so that the sign
         ! change would be found again. (if t1 is the tmax of the previous
         ! call, it is not a root, and a root just after it must be found).
         call process_interval(t1, t2, y1, y2, g1, g2, &
                               me%root_at_resume .or. g1 == 0.0_wp, found)
         if (found) then
            done = .true.
            return
         end if

         if (reached_tmax) then
            ! finished: tmax is within the last step
            t = tmax
            y = y2
            gval = g2
            idid = 3
            ! the next call resumes from tmax, which is not a root (unless it is
            ! within the tolerance of the last one), so don't ignore the function there:
            if (direction*(tmax - t1) > root_time_offset(t1, me%tol)) me%root_at_resume = .false.
            me%t_resume = tmax
            me%resume_pending = direction*(me%t_saved - tmax) > 0.0_wp
            done = .true.
            return
         end if

         ! continue the integration from the end of the last step:
         t = me%t_saved
         y = me%x_saved
         t1 = t2
         y1 = y2
         g1 = g2
         me%resume_pending = .false.

      end subroutine check_rest_of_last_step

      function zeroin_func(tc) result(g)

        !! evaluate the g function at `tc`
        !! using interpolation ([[dintp]]).

         implicit none

         real(wp), intent(in)  :: tc  !! current time
         real(wp)             :: g   !! value of event function

         ! interpolate to get the state at tc:
         call me%interpolate(tc, yc)

         ! user defined event function:
         call me%gfunc(tc, yc, g)

      end function zeroin_func

   end subroutine ddeabm_with_event_wrapper
!*****************************************************************************************

!*****************************************************************************************
!>
!  Interpolation function. Can be used for dense output after a step.
!  It calls the low-level routine [[dintp]].

   subroutine ddeabm_interp(me, tc, yc, istat)

      implicit none

      class(ddeabm_class), intent(inout)       :: me
      real(wp), intent(in)                     :: tc  !! point at which solution is desired
      real(wp), dimension(me%neq), intent(out)  :: yc  !! interpolated state at `tc`
      integer, intent(out), optional           :: istat !! status flag:
                                                        !!
                                                        !! * 0 : success
                                                        !! * -1 : no integration step is available
                                                        !!   to interpolate (`yc` is set to the
                                                        !!   current integrator state, which is zero
                                                        !!   before the first call to `integrate`),
                                                        !!   or the class has not been initialized
                                                        !!   (`yc` has size zero, since `neq=0`).
                                                        !!
                                                        !! If not present, an error message is
                                                        !! printed in this case.

      if (present(istat)) istat = 0

      if (.not. allocated(me%yy)) then
         yc = 0.0_wp
         if (present(istat)) then
            istat = -1
         else
            call report_error('ddeabm_interp', &
                              'the class has not been initialized.', 0, 0)
         end if
         return
      end if

      ! the interpolating polynomial is not defined until a step
      ! has been taken (and the step size must be nonzero):
      if (me%kold < 1 .or. me%x == me%xold) then
         yc = me%yy
         if (present(istat)) then
            istat = -1
         else
            call report_error('ddeabm_interp', &
                              'no integration step is available for interpolation.', 0, 0)
         end if
         return
      end if

      ! interpolate to get the state at tc:
      call dintp(me%x, me%yy, tc, yc, &
                 me%ypout, me%neq, me%kold, me%phi, &
                 me%ivc, me%iv, me%kgi, me%gi, me%alpha, &
                 me%g, me%w, me%xold, me%p)

   end subroutine ddeabm_interp
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Wrapper routine for [[ddeabm]], with event finding for multiple functions.
!  It will integrate until any `g(t,x)=0` or `t=tmax` (whichever comes first).
!  Note that a root at the initial time is ignored (user should check for
!  this manually). The initial time is considered to be a root if the event
!  function is zero there (`|g|` within the root tolerance), or if it changes
!  sign within the root tolerance (in time) of it, as it can when starting
!  from a root located by a previous call.
!
!  If starting a new problem, must first call `me%first_call()`.
!
!### See also
!  * [[ddeabm_with_event_wrapper]] -- for scalar `g` function
!
!@note After an interrupted task (`idid` = -1, -2, -3, -4), call
!      `me%resume_integration()` to continue. For `idid=-2`, the
!      tolerances increased by the code are used from then on.

   subroutine ddeabm_with_event_wrapper_vec(me, t, y, tmax, tstop, idid, gval, integration_mode, tstep, continue)

      implicit none

      class(ddeabm_with_event_class_vec), intent(inout) :: me
      real(wp), intent(inout)                         :: t
      real(wp), dimension(me%neq), intent(inout)       :: y
      real(wp), intent(in)                            :: tmax !! max time at which a solution is desired.
                                                              !! (if root not located, it will integrate to `tmax`)
      real(wp), intent(in), optional                   :: tstop !! for some problems it may not be permissible to integrate
                                                                !! past a point `tstop` because a discontinuity occurs there
                                                                !! or the solution or its derivative is not defined beyond
                                                                !! `tstop`.  when you have declared a `tstop` point (see `info(4)`),
                                                                !! you have told the code not to integrate past `tstop`.
                                                                !! in this case any `tmax` beyond `tstop` is invalid input.
                                                                !! [not used if not present]
      integer, intent(out)                            :: idid !! indicator reporting what the code did.
                                                              !! you must monitor this integer variable to
                                                              !! decide what action to take next.
                                                              !! `idid>1000` means a root was found for the
                                                              !! (`idid-1000`)th `g` function.
                                                              !! See [[ddeabm]] for other values.
      real(wp), dimension(:), intent(out)              :: gval !! value of the event functions `g(t,x)` at the final time `t`.
                                                              !! Must be size `ng` (not set if the inputs are invalid:
                                                              !! `idid=-33`)
      integer, intent(in), optional :: integration_mode !! Step mode:
                                                        !! *1* - normal integration from `t` to `tout`,
                                                        !!  no reporting [default].
                                                        !! *2* - normal integration from `t` to `tout`,
                                                        !!  report each step.
      real(wp), intent(in), optional :: tstep !! Fixed time step to use for reporting and
                                              !! evaluation of the event functions (the points are
                                              !! interpolated within each integrator step). If not
                                              !! present, then default integrator steps are used.
                                              !! The event functions are also evaluated at the end of
                                              !! each integrator step.
      logical, intent(in), optional :: continue !! to continue after a previous event location.
                                                !! This option can be used after a previous call to this routine
                                                !! has found an event, to continue integration to the next event
                                                !! without having to restart the integration. It will not report
                                                !! the initial point (which would have been reported as the last
                                                !! point of the previous call). The rest of the integration step
                                                !! in which the previous event was found is checked for events
                                                !! (using interpolation) before integration continues.
                                                !! Limitation: on that remaining interval, the event function
                                                !! that triggered the previous event is ignored (it has a root
                                                !! at the start), so a second root of the same function within
                                                !! the same integration step will not be found. Roots of the
                                                !! other functions are found.

      ! local variables:
      real(wp), dimension(:), allocatable :: g1   !! value of event functions at `t1`
      real(wp), dimension(:), allocatable :: g2   !! value of event functions at `t2`
      logical, dimension(:), allocatable :: mask  !! event functions to ignore on an interval
                                                  !! (those that are zero at its start)
      real(wp), dimension(:), allocatable :: y1   !! initial state in an interval
      real(wp), dimension(:), allocatable :: y2   !! final state in an interval
      real(wp), dimension(:), allocatable :: yc   !! interpolated state at `tc`
      real(wp) :: t1          !! initial time of an interval
      real(wp) :: t2          !! final time of an interval
      integer :: mode         !! local copy of integration_mode
      integer :: ig           !! `gfunc` to compute in `zeroin_func`
      logical :: first        !! flag for the first interval
      logical :: ignore_start !! if a root within the root tolerance (in time) of
                              !! the initial time `t_start` is ignored
      real(wp) :: t_start     !! the initial time of the problem (if `ignore_start`)
      logical :: fixed_step   !! if reporting at the fixed step size `tstep`
      logical :: continuing   !! local copy of optional `continue` argument
      logical :: resuming     !! if the rest of the last step must be checked first
      logical :: found        !! if a root was found (or root finding failed)
      logical :: done         !! if finished after checking the rest of the last step
      real(wp) :: dt          !! for fixed step size: actual signed time step
      real(wp) :: direction   !! direction of integration: `+1: tmax>=t`, `-1: tmax<t`
      real(wp) :: t_anchor    !! for fixed step size: start of the reporting grid
      integer :: n_grid       !! for fixed step size: number of grid points reported after `t_anchor`

      idid = 0

      ! optional inputs:
      if (present(integration_mode)) then
         mode = integration_mode
      else
         mode = 1  !default
      end if
      if (present(continue)) then
         ! if there has not yet been a successful
         ! step yet, then proceed as normal without
         ! continuing. Otherwise, enable continue mode.
         continuing = (continue .and. allocated(me%x_saved))
      else
         continuing = .false.
      end if
      resuming = continuing .and. me%resume_pending
      fixed_step = present(tstep)

      !check for invalid inputs:
      if (mode /= 1 .and. mode /= 2) then
         call report_error('ddeabm_with_event_wrapper_vec', &
                           'integration_mode must be 1 or 2.', 0, 0)
         idid = -33
         return
      end if
      if ((mode == 2) .and. (.not. associated(me%report))) then
         call report_error('ddeabm_with_event_wrapper_vec', &
                           'REPORT procedure must be associated for integration_mode=2.', 0, 0)
         idid = -33
         return
      end if
      if (.not. allocated(me%rtol_tmp) .or. .not. allocated(me%atol_tmp)) then
         call report_error('ddeabm_with_event_wrapper_vec', &
                           'the class has not been initialized.', 0, 0)
         idid = -33
         return
      end if
      if (.not. associated(me%gfunc)) then
         call report_error('ddeabm_with_event_wrapper_vec', &
                           'the event function GFUNC has not been associated.', 0, 0)
         idid = -33
         return
      end if
      if (size(gval) /= me%n_g_eqns) then
         call report_error('ddeabm_with_event_wrapper_vec', &
                           'gval must have the same size as the number of event functions.', 0, 0)
         idid = -33
         return
      end if
      ! direction of integration (it cannot be changed when continuing):
      if (continuing) then
         direction = me%delsgn
      else
         direction = sign(1.0_wp, tmax - t)
      end if

      ! the fixed step reporting grid starts at the initial point,
      ! or at the last root found if continuing from one:
      if (resuming) then
         t_anchor = me%t_resume
      else if (continuing) then
         t_anchor = me%t_saved
      else
         t_anchor = t
      end if
      n_grid = 0

      if (resuming) then
         ! (the rest of the last step may be processed using interpolation
         ! only, so these are checked here rather than by ddes)
         if (direction*(tmax - me%t_resume) < 0.0_wp) then
            call report_error('ddeabm_with_event_wrapper_vec', &
                              'cannot change the direction of integration when continuing.', 0, 0)
            idid = -33
            return
         end if
         if (present(tstop)) then
            if (direction*(tstop - me%t_resume) < 0.0_wp .or. direction*(tmax - tstop) > 0.0_wp) then
               call report_error('ddeabm_with_event_wrapper_vec', &
                                 'tmax is beyond tstop. these instructions conflict.', 0, 0)
               idid = -33
               return
            end if
         end if
      end if

      if (fixed_step) then
         ! the step must advance the time everywhere on the interval
         ! (it is not lost in roundoff), and the number of points
         ! must not overflow the counter:
         dt = direction*abs(tstep)
         if (t_anchor + dt == t_anchor .or. tmax - dt == tmax .or. &
             abs(tmax - t_anchor) >= abs(dt)*real(huge(n_grid), wp)) then
            call report_error('ddeabm_with_event_wrapper_vec', &
                              'tstep is too small (or zero) to advance the time.', 0, 0)
            idid = -33
            return
         end if
      end if

      ! work arrays:
      allocate (g1(me%n_g_eqns), g2(me%n_g_eqns), mask(me%n_g_eqns))
      allocate (y1(me%neq), y2(me%neq), yc(me%neq))

      if (continuing) then
         ! if continuing, then we reset the t,y inputs
         ! to the values from the last successful step
         ! (note that an event may have been found in the
         ! last call, so the input values are not at the
         ! end of the step)
         t = me%t_saved
         y = me%x_saved
         me%info(1) = 1   ! continuation call
      end if

      !set info array:

      !info(1) is set when ddeabm_new_problem is called

      !info(2)
      if (me%scalar_tols) then
         me%info(2) = 0
      else
         me%info(2) = 1
      end if

      !info(3): intermediate-output mode: return after each integration step.
      ! the events are checked on each step, since the interpolating
      ! polynomial is only valid on the last step. If using a fixed
      ! step size, the reported points are interpolated within each step.
      me%info(3) = 1

      !info(4)
      if (present(tstop)) then
         me%info(4) = 1
         me%tstop = tstop
      else
         me%info(4) = 0
         me%tstop = 0.0_wp !not used
      end if

      call me%set_working_tols()

      ! a root at the initial time of the problem is ignored, including a crossing
      ! within the root tolerance (in time) of it (see locate_root). the initial time is
      ! saved, since this call may not be the first one (e.g, if the first one was
      ! interrupted before taking a step). a root just after any other starting
      ! point (such as the tmax of a previous call) is a new event, and is not ignored.
      ! note: this must be set before check_rest_of_last_step, which also uses locate_root.
      if (me%info(1) == 0) then   ! new problem
         me%t_initial = t
         me%has_t_initial = .true.
      end if
      ignore_start = me%has_t_initial
      t_start = me%t_initial

      if (resuming) then
         ! the last step was only checked for events up to the
         ! root that was found, so check the rest of it first:
         call check_rest_of_last_step(done)
         if (done) return
      else
         ! evaluate the event functions at the initial point:
         t1 = t
         y1 = y
         call me%gfunc(t1, y1, g1)  ! compute all the g functions
         if (mode == 2 .and. .not. continuing) call me%report(t, y)  !initial point
      end if
      first = .true.  ! to ignore a root at the start of the first interval

      do

         ! take one step in the direction of tmax:
         call me%ddeabm(neq=me%neq, &
                        t=t, &
                        y=y, &
                        tout=tmax, &
                        info=me%info, &
                        rtol=me%rtol_tmp, &
                        atol=me%atol_tmp, &
                        idid=idid)

         !if there was a user-triggered error, return the last good point:
         if (me%error) then
            idid = -1000
            t = t1
            y = y1
            gval = g1
            me%resume_pending = .false.
            return
         end if

         ! invalid input (see ddeabm or idid codes): no integration was
         ! attempted, so the event function is not evaluated (gval is not set):
         if (idid == -33) then
            me%resume_pending = .false.
            return
         end if

         ! an interrupted task (idid = -1 to -4, see ddeabm or idid codes).
         ! (in intermediate-output mode, the integration has not advanced)
         if (idid < 0) then
            call me%gfunc(t, y, gval)
            me%resume_pending = .false.
            return
         end if

         !save the last successful step in the class:
         me%t_saved = t
         me%x_saved = y

         !evaluate all event functions at new point:
         t2 = t
         y2 = y
         call me%gfunc(t2, y2, g2)

         ! check for a root on [t1,t2] and report the points. ignore a root at the initial
         ! time of the problem. at any other starting point, only ignore it if it is exactly
         ! zero (it was found by a previous call): if it is only within the tolerance,
         ! the crossing may not have occurred yet.
         if (ignore_start .and. t1 == t_start) then
            mask = first .and. abs(g1) <= me%tol
         else
            mask = first .and. g1 == 0.0_wp
         end if
         call process_interval(t1, t2, y1, y2, g1, g2, mask, found)
         if (found) return

         ! integration is finished (see ddeabm or idid codes):
         if (idid == 2 .or. idid == 3) then
            gval = g2
            me%resume_pending = .false.
            return
         end if

         ! set up for next step:
         first = .false.
         g1 = g2
         t1 = t2
         y1 = y2

      end do

   contains

      subroutine process_interval(ta, tb, ya, yb, ga, gb, mask, found)

            !! Check for roots of the event functions on `[ta,tb]`
            !! (which must be within the last integration step), and
            !! report the points on the interval (if `mode=2`).
            !!
            !! If using a fixed step size, the interval is divided at the points on
            !! the fixed step grid (using interpolation), so that the event functions
            !! is evaluated at least every `tstep`, and each subinterval is checked
            !! in order.
            !!
            !! If a root is found, the outputs (`t`, `y`, `idid`, `gval`) are set.

         implicit none

         real(wp), intent(in)               :: ta    !! start of the interval
         real(wp), intent(in)               :: tb    !! end of the interval
         real(wp), dimension(:), intent(in) :: ya    !! state at `ta`
         real(wp), dimension(:), intent(in) :: yb    !! state at `tb`
         real(wp), dimension(:), intent(in) :: ga    !! event functions at `ta`
         real(wp), dimension(:), intent(in) :: gb    !! event functions at `tb`
         logical, dimension(:), intent(in)  :: mask  !! functions to ignore on the first subinterval
         logical, intent(out)               :: found !! if a root was found
                                                     !! (or there was an error locating it)

         real(wp) :: tl                     !! start of the current subinterval
         real(wp) :: tn                     !! next point on the fixed step grid
         real(wp), dimension(me%neq) :: yl  !! state at `tl`
         real(wp), dimension(me%neq) :: yn  !! state at `tn`
         real(wp), dimension(me%n_g_eqns) :: gl, gn  !! event functions at `tl` and `tn`
         logical, dimension(me%n_g_eqns) :: m  !! mask for the current subinterval

         found = .false.
         if (tb == ta) return

         tl = ta
         yl = ya
         gl = ga
         m = mask

         if (fixed_step) then
            ! subintervals ending at the grid points in (ta,tb), before tmax:
            do
               tn = t_anchor + real(n_grid + 1, wp)*dt
               if (direction*(tn - tl) <= 0.0_wp) then
                  ! (should not happen) skip points not after tl
                  n_grid = n_grid + 1
                  cycle
               end if
               if (direction*(tn - tb) >= 0.0_wp .or. direction*(tn - tmax) >= 0.0_wp) exit
               call me%interpolate(tn, yn)
               call me%gfunc(tn, yn, gn)
               call locate_root(tl, tn, yl, yn, gl, gn, m, found)
               if (found) then
                  call root_located()
                  return
               end if
               if (mode == 2) call me%report(tn, yn)
               n_grid = n_grid + 1
               tl = tn
               yl = yn
               gl = gn
               m = .false.
            end do
         end if

         ! the last subinterval (or the whole interval):
         call locate_root(tl, tb, yl, yb, gl, gb, m, found)
         if (found) then
            call root_located()
            return
         end if

         ! (tn is only defined if fixed_step)
         if (fixed_step) then
            if (tb == tmax) then
               if (mode == 2) call me%report(tb, yb) ! the last point
            else if (tn == tb) then
               if (mode == 2) call me%report(tb, yb) ! a grid point at the end of the step
               n_grid = n_grid + 1
            end if
         else
            if (mode == 2) call me%report(tb, yb) ! the end of the integration step (or tmax)
         end if

      end subroutine process_interval

      subroutine root_located()

            !! A root (or an error locating it) was found by `locate_root`:
            !! report it, and set up for continuing from it.

         implicit none

         if (idid > 0) then ! a root was found
            if (mode == 2) call me%report(t, y) ! report the root
            ! a subsequent call with continue=.true. will
            ! check the rest of the step from this point:
            me%t_resume = t
            me%i_resume = idid - 1000 ! the function with the root
            me%resume_pending = .true.
         end if

      end subroutine root_located

      subroutine locate_root(ta, tb, ya, yb, ga, gb, mask, found)

            !! Check for roots of the event functions on `[ta,tb]` and,
            !! if any, locate the earliest one (in the direction of integration).
            !! If found, the outputs (`t`, `y`, `idid`, `gval`) are set.

         implicit none

         real(wp), intent(in)               :: ta    !! start of the interval
         real(wp), intent(in)               :: tb    !! end of the interval
         real(wp), dimension(:), intent(in) :: ya    !! state at `ta`
         real(wp), dimension(:), intent(in) :: yb    !! state at `tb`
         real(wp), dimension(:), intent(in) :: ga    !! event functions at `ta`
         real(wp), dimension(:), intent(in) :: gb    !! event functions at `tb`
         logical, dimension(:), intent(in)  :: mask  !! functions to ignore
         logical, intent(out)               :: found !! if a root was found
                                                     !! (or there was an error locating it)

         logical, dimension(me%n_g_eqns) :: root_found  !! if a root was found
         real(wp) :: tzero   !! time where an event occurs in `[ta,tb]`
         real(wp) :: gzero   !! event function value at `tzero`
         real(wp) :: tbest   !! earliest root found so far
         integer :: i        !! counter
         integer :: ibest    !! function with the earliest root
         integer :: iflag    !! `root_scalar` status flag
         integer :: istat    !! for write statement `iostat`
         character(len=10) :: istr   !! for integer to string conversion

         found = .false.

         ! find the one(s) with sign change:
         do i = 1, me%n_g_eqns
            root_found(i) = (.not. mask(i)) .and. ga(i)*gb(i) <= 0.0_wp
         end do
         ! the user bracket function can impose
         ! additional constraints on the root, so
         ! we check that now if it was associated:
         if (associated(me%bracket)) then
            do i = 1, me%n_g_eqns
               if (root_found(i)) then
                  root_found(i) = me%bracket(i, ta, tb, ya, yb, ga(i), gb(i))
               end if
            end do
         end if
         if (.not. any(root_found)) return

         ! root somewhere on [ta,tb]. have to check all the functions
         ! where this is true, and select the one with the earlier root.
         found = .true.
         ibest = 0
         tbest = tb
         do i = 1, me%n_g_eqns
            if (.not. root_found(i)) cycle

            ! Note: it's possible that zeroing in on one root
            ! will cause another earlier root to be detected?
            ! This is not currently handled. Only the ones identified
            ! by the normal stepping process are considered.

            ig = i  ! when calling zeroin, we only need to compute the ith function
            call root_scalar(root_method_brent, &
                             fun=zeroin_func, &
                             ax=ta, &
                             bx=tb, &
                             rtol=me%tol(i), &
                             ftol=me%tol(i), &
                             xzero=tzero, &
                             fzero=gzero, &
                             iflag=iflag, &
                             fax=ga(i), &
                             fbx=gb(i))
            if (iflag == 0 .and. ignore_start) then
               if (direction*(tzero - t_start) <= root_time_offset(t_start, me%tol(i))) then
                  ! a root at the initial time: ignore it. this is not determined
                  ! only by |g| at the initial time, since the root tolerance is
                  ! applied to the time by the root finder: at a root located by a
                  ! previous call (which can be just before the crossing), |g| can
                  ! be much larger than the tolerance if the function changes quickly.
                  root_found(i) = .false.
                  cycle
               end if
            end if
            if (iflag == 0) then ! root found at tzero
               if (ibest == 0 .or. direction*(tzero - tbest) < 0.0_wp) then
                  ! this is an earlier root so use it
                  ibest = i
                  tbest = tzero
               end if
            else
               ! unlikely to occur since zeroin is
               ! "guaranteed" to converge, but just in case:
               write (istr, '(I10)', iostat=istat) i
               call report_error('ddeabm_with_event_wrapper_vec', &
                                 'Error locating root for function '// &
                                 trim(adjustl(istr)), 0, 0)
            end if
         end do

         if (.not. any(root_found)) then
            ! the only roots were at the initial time, and were ignored
            found = .false.
            return
         end if

         if (ibest > 0) then
            idid = 1000 + ibest  ! root found
            t = tbest
            ! state at the root (note: yc is not necessarily at tbest):
            call me%interpolate(t, y)
            call me%gfunc(t, y, gval) ! compute all funcs for output
         else
            call report_error('ddeabm_with_event_wrapper_vec', &
                              'Error locating root.', 0, 0)
            idid = -2000
            t = tb
            y = yb
            gval = gb
            me%resume_pending = .false.
         end if

      end subroutine locate_root

      subroutine check_rest_of_last_step(done)

            !! When continuing after a root was found, check the rest of the
            !! last integration step (`[t_resume, t_saved]`) for events, using
            !! interpolation. Points on this interval are also reported if necessary.
            !! On return, if not `done`, the integration continues from the end of
            !! the last step (`t1`, `y1`, `g1` are set for that).

         implicit none

         logical, intent(out) :: done !! if finished (a root was found or `tmax` was reached)

         logical :: reached_tmax !! if `tmax` is within the last step

         done = .false.

         ! the interval is from the last root to the end of the
         ! last step, or to tmax if it is before that:
         reached_tmax = direction*(me%t_saved - tmax) >= 0.0_wp
         t1 = me%t_resume
         call me%interpolate(t1, y1)
         call me%gfunc(t1, y1, g1)
         if (reached_tmax) then
            t2 = tmax
            call me%interpolate(t2, y2)
         else
            t2 = me%t_saved
            y2 = me%x_saved
         end if
         call me%gfunc(t2, y2, g2)

         ! ignore the function with the root at t1. note that this is not
         ! determined by testing abs(g1) against the root tolerance: that
         ! tolerance is applied to the time by the root finder, so g1 can
         ! be much larger than it if the function changes quickly. t1 can
         ! also be just before the crossing, so that the sign change would
         ! be found again. any other functions that are zero at t1 are also ignored.
         ! (if t1 is the tmax of the previous call, it is not a root, and a
         ! root just after it must be found).
         if (me%i_resume >= 1 .and. me%i_resume <= me%n_g_eqns) then
            mask = abs(g1) <= me%tol
            mask(me%i_resume) = .true.
         else
            mask = g1 == 0.0_wp
         end if
         call process_interval(t1, t2, y1, y2, g1, g2, mask, found)
         if (found) then
            done = .true.
            return
         end if

         if (reached_tmax) then
            ! finished: tmax is within the last step
            t = tmax
            y = y2
            gval = g2
            idid = 3
            ! the next call resumes from tmax, which is not a root (unless it is
            ! within the tolerance of the last one), so don't ignore the function there:
            if (me%i_resume >= 1 .and. me%i_resume <= me%n_g_eqns) then
               if (direction*(tmax - t1) > root_time_offset(t1, me%tol(me%i_resume))) me%i_resume = 0
            end if
            me%t_resume = tmax
            me%resume_pending = direction*(me%t_saved - tmax) > 0.0_wp
            done = .true.
            return
         end if

         ! continue the integration from the end of the last step:
         t = me%t_saved
         y = me%x_saved
         t1 = t2
         y1 = y2
         g1 = g2
         me%resume_pending = .false.

      end subroutine check_rest_of_last_step

      function zeroin_func(tc) result(g)

            !! evaluate the `ig`th `g` function at `tc`
            !! using interpolation ([[dintp]]).

         implicit none

         real(wp), intent(in) :: tc  !! current time
         real(wp)             :: g   !! value of event function

         real(wp), dimension(me%n_g_eqns) :: gtmp

         ! interpolate to get the state at tc:
         call me%interpolate(tc, yc)

         ! user defined event function:
         ! [only compute the one we need]
         call me%gfunc(tc, yc, gtmp, ig)
         g = gtmp(ig)

      end function zeroin_func

   end subroutine ddeabm_with_event_wrapper_vec
!*****************************************************************************************

!*****************************************************************************************
!>
!  solve an initial value problem in ordinary differential
!  equations using an adams-bashforth method.
!
!  subroutine ddeabm uses the adams-bashforth-moulton
!  predictor-corrector formulas of orders one through twelve to
!  integrate a system of neq first order ordinary differential
!  equations of the form `du/dx = df(x,u)`
!  when the vector `y(*)` of initial values for `u(*)` at `x=t` is given.
!  the subroutine integrates from `t` to `tout`. it is easy to continue the
!  integration to get results at additional `tout`.  this is the interval
!  mode of operation.  it is also easy for the routine to return with
!  the solution at each intermediate step on the way to `tout`.  this is
!  the intermediate-output mode of operation.
!
!  ddeabm is primarily designed to solve non-stiff and
!  mildly stiff differential equations when derivative evaluations
!  are expensive, high accuracy results are needed or answers at
!  many specific points are required. ddeabm attempts to discover
!  when it is not suitable for the task posed.
!
!  **quantities which are used as input items are:**
!    `neq, t, y(*), tout, info(*), rtol, atol`
!
!  **quantities which may be altered by the code are:**
!    `t, y(*), info(1), rtol, atol, idid`
!
!### Description of the arguments to ddeabm (an overview)
!
!   the parameters are
!
!      neq -- this is the number of (first order) differential
!             equations to be integrated.
!
!      t -- this is a double precision value of the independent
!           variable.
!
!      y(*) -- this double precision array contains the solution
!              components at t.
!
!      tout -- this is a double precision point at which a solution is
!              desired.
!
!      info(*) -- the basic task of the code is to integrate the
!             differential equations from t to tout and return an
!             answer at tout.  info(*) is an integer array which is used
!             to communicate exactly how you want this task to be
!             carried out.
!
!      rtol, atol -- these double precision quantities represent
!                    relative and absolute error tolerances which you
!                    provide to indicate how accurately you wish the
!                    solution to be computed.  you may choose them to be
!                    both scalars or else both vectors.
!
!      idid -- this scalar quantity is an indicator reporting what
!             the code did.  you must monitor this integer variable to
!             decide what action to take next.
!
!### input -- what to do on the first call to ddeabm
!
!   the first call of the code is defined to be the start of each new
!   problem.  read through the descriptions of all the following items,
!   provide sufficient storage space for designated arrays, set
!   appropriate variables for the initialization of the problem, and
!   give information about how you want the problem to be solved.
!
!      neq -- set it to the number of differential equations.
!             (neq >= 1)
!
!      t -- set it to the initial point of the integration.
!             you must use a program variable for t because the code
!             changes its value.
!
!      y(*) -- set this vector to the initial values of the neq solution
!             components at the initial point.  you must dimension y at
!             least neq in your calling program.
!
!      tout -- set it to the first point at which a solution
!             is desired.  you can take tout = t, in which case the code
!             will evaluate the derivative of the solution at t and
!             return. integration either forward in t (tout > t) or
!             backward in t (tout < t) is permitted.
!
!             the code advances the solution from t to tout using
!             step sizes which are automatically selected so as to
!             achieve the desired accuracy.  if you wish, the code will
!             return with the solution and its derivative following
!             each intermediate step (intermediate-output mode) so that
!             you can monitor them, but you still must provide tout in
!             accord with the basic aim of the code.
!
!             the first step taken by the code is a critical one
!             because it must reflect how fast the solution changes near
!             the initial point.  the code automatically selects an
!             initial step size which is practically always suitable for
!             the problem. by using the fact that the code will not step
!             past tout in the first step, you could, if necessary,
!             restrict the length of the initial step size.
!
!             for some problems it may not be permissible to integrate
!             past a point tstop because a discontinuity occurs there
!             or the solution or its derivative is not defined beyond
!             tstop.  when you have declared a tstop point (see info(4)),
!             you have told the code not to integrate past tstop.
!             in this case any tout beyond tstop is invalid input.
!
!      info(*) -- use the info array to give the code more details about
!             how you want your problem solved.  this array should be
!             dimensioned of length 4.  you must respond to all of
!             the following items which are arranged as questions.  the
!             simplest use of the code corresponds to answering all
!             questions as yes ,i.e. setting all entries of info to 0.
!
!        info(1) -- this parameter enables the code to initialize
!               itself.  you must set it to indicate the start of every
!               new problem.
!
!            **** is this the first call for this problem ...
!                  yes -- set info(1) = 0
!                   no -- not applicable here.
!                         see below for continuation calls.  ****
!
!        info(2) -- how much accuracy you want of your solution
!               is specified by the error tolerances rtol and atol.
!               the simplest use is to take them both to be scalars.
!               to obtain more flexibility, they can both be vectors.
!               the code must be told your choice.
!
!            **** are both error tolerances rtol, atol scalars ...
!                  yes -- set info(2) = 0
!                         and input scalars for both rtol and atol
!                   no -- set info(2) = 1
!                         and input arrays for both rtol and atol ****
!
!        info(3) -- the code integrates from t in the direction
!               of tout by steps.  if you wish, it will return the
!               computed solution and derivative at the next
!               intermediate step (the intermediate-output mode) or
!               tout, whichever comes first.  this is a good way to
!               proceed if you want to see the behavior of the solution.
!               if you must have solutions at a great many specific
!               tout points, this code will compute them efficiently.
!
!            **** do you want the solution only at
!                 tout (and not at the next intermediate step) ...
!                  yes -- set info(3) = 0
!                   no -- set info(3) = 1 ****
!
!        info(4) -- to handle solutions at a great many specific
!               values tout efficiently, this code may integrate past
!               tout and interpolate to obtain the result at tout.
!               sometimes it is not possible to integrate beyond some
!               point tstop because the equation changes there or it is
!               not defined past tstop.  then you must tell the code
!               not to go past.
!
!            **** can the integration be carried out without any
!                 restrictions on the independent variable t ...
!                  yes -- set info(4)=0
!                   no -- set info(4)=1
!                         and define the stopping point me%tstop ****
!
!      rtol, atol -- you must assign relative (rtol) and absolute (atol)
!             error tolerances to tell the code how accurately you want
!             the solution to be computed.  they must be defined as
!             program variables because the code may change them.  you
!             have two choices --
!                  both rtol and atol are scalars. (info(2)=0)
!                  both rtol and atol are vectors. (info(2)=1)
!             in either case all components must be non-negative.
!
!             the tolerances are used by the code in a local error test
!             at each step which requires roughly that
!                     abs(local error) <= rtol*abs(y)+atol
!             for each vector component.
!             (more specifically, a euclidean norm is used to measure
!             the size of vectors, and the error test uses the magnitude
!             of the solution at the beginning of the step.)
!
!             the true (global) error is the difference between the true
!             solution of the initial value problem and the computed
!             approximation.  practically all present day codes,
!             including this one, control the local error at each step
!             and do not even attempt to control the global error
!             directly.  roughly speaking, they produce a solution y(t)
!             which satisfies the differential equations with a
!             residual r(t), dy(t)/dt = df(t,y(t)) + r(t),
!             and, almost always, r(t) is bounded by the error
!             tolerances.  usually, but not always, the true accuracy of
!             the computed y is comparable to the error tolerances. this
!             code will usually, but not always, deliver a more accurate
!             solution if you reduce the tolerances and integrate again.
!             by comparing two such solutions you can get a fairly
!             reliable idea of the true error in the solution at the
!             bigger tolerances.
!
!             setting atol=0.0_wp results in a pure relative error test on
!             that component. setting rtol=0. results in a pure absolute
!             error test on that component.  a mixed test with non-zero
!             rtol and atol corresponds roughly to a relative error
!             test when the solution component is much bigger than atol
!             and to an absolute error test when the solution component
!             is smaller than the threshold atol.
!
!             proper selection of the absolute error control parameters
!             atol  requires you to have some idea of the scale of the
!             solution components.  to acquire this information may mean
!             that you will have to solve the problem more than once. in
!             the absence of scale information, you should ask for some
!             relative accuracy in all the components (by setting  rtol
!             values non-zero) and perhaps impose extremely small
!             absolute error tolerances to protect against the danger of
!             a solution component becoming zero.
!
!             the code will not attempt to compute a solution at an
!             accuracy unreasonable for the machine being used.  it will
!             advise you if you ask for too much accuracy and inform
!             you as to the maximum accuracy it believes possible.
!
!### output -- after any return from ddeabm
!
!   the principal aim of the code is to return a computed solution at
!   tout, although it is also possible to obtain intermediate results
!   along the way.  to find out whether the code achieved its goal
!   or if the integration process was interrupted before the task was
!   completed, you must check the idid parameter.
!
!      t -- the solution was successfully advanced to the
!             output value of t.
!
!      y(*) -- contains the computed solution approximation at t.
!             you may also be interested in the approximate derivative
!             of the solution at t.  it is contained in me%ypout.
!
!      idid -- reports what the code did
!
!                         *** task completed ***
!                   reported by positive values of idid
!
!             idid = 1 -- a step was successfully taken in the
!                       intermediate-output mode.  the code has not
!                       yet reached tout.
!
!             idid = 2 -- the integration to tout was successfully
!                       completed (t=tout) by stepping exactly to tout.
!
!             idid = 3 -- the integration to tout was successfully
!                       completed (t=tout) by stepping past tout.
!                       y(*) is obtained by interpolation.
!
!                         *** task interrupted ***
!                   reported by negative values of idid
!
!             idid = -1 -- a large amount of work has been expended.
!                       (maxnum steps attempted)
!
!             idid = -2 -- the error tolerances are too stringent.
!
!             idid = -3 -- the local error test cannot be satisfied
!                       because you specified a zero component in atol
!                       and the corresponding computed solution
!                       component is zero.  thus, a pure relative error
!                       test is impossible for this component.
!
!             idid = -4 -- the problem appears to be stiff.
!
!             idid = -5,-6,-7,..,-32  -- not applicable for this code
!                       but used by other members of depac or possible
!                       future extensions.
!
!                         *** task terminated ***
!                   reported by the value of idid=-33
!
!             idid = -33 -- the code has encountered trouble from which
!                       it cannot recover.  a message is printed
!                       explaining the trouble and control is returned
!                       to the calling program. for example, this occurs
!                       when invalid input is detected.
!
!      rtol, atol -- these quantities remain unchanged except when
!             idid = -2.  in this case, the error tolerances have been
!             increased by the code to values which are estimated to be
!             appropriate for continuing the integration.  however, the
!             reported solution at t was obtained using the input values
!             of rtol and atol.
!
!### input -- what to do to continue the integration (calls after the first)
!
!  this code is organized so that subsequent calls to continue the
!  integration involve little (if any) additional effort on your
!  part. you must monitor the `idid` parameter in order to determine
!  what to do next.
!
!  recalling that the principal task of the code is to integrate
!  from `t` to `tout` (the interval mode), usually all you will need
!  to do is specify a new `tout` upon reaching the current `tout`.
!
!  do not alter any quantity not specifically permitted below,
!  in particular do not alter `neq`, `t`, `y(*)`, the internal work variables
!  or the differential equation in subroutine `df`. any such alteration
!  constitutes a new problem and must be treated as such, i.e.
!  you must start afresh.
!
!  you cannot change from vector to scalar error control or vice
!  versa (`info(2)`) but you can change the size of the entries of
!  `rtol`, `atol`.  increasing a tolerance makes the equation easier
!  to integrate.  decreasing a tolerance will make the equation
!  harder to integrate and should generally be avoided.
!
!  you can switch from the intermediate-output mode to the
!  interval mode (`info(3)`) or vice versa at any time.
!
!  if it has been necessary to prevent the integration from going
!  past a point tstop (`info(4)`), keep in mind that the
!  code will not integrate to any `tout` beyond the currently
!  specified `tstop`.  once `tstop` has been reached you must change
!  the value of `tstop` or set `info(4)=0`.  you may change `info(4)`
!  or `tstop` at any time but you must supply the value of `tstop`
!  whenever you set `info(4)=1`.
!
!  the parameter `info(1)` is used by the code to indicate the
!  beginning of a new problem and to indicate whether integration
!  is to be continued.  you must input the value `info(1)=0`
!  when starting a new problem.  you must input the value
!  `info(1)=1` if you wish to continue after an interrupted task.
!  do not set `info(1)=0` on a continuation call unless you
!  want the code to restart at the current `t`.
!
!                         *** following a completed task ***
!         if
!             idid = 1, call the code again to continue the integration
!                     another step in the direction of tout.
!
!             idid = 2 or 3, define a new tout and call the code again.
!                     tout must be different from t. you cannot change
!                     the direction of integration without restarting.
!
!                         *** following an interrupted task ***
!                     to show the code that you realize the task was
!                     interrupted and that you want to continue, you
!                     must take appropriate action and reset info(1) = 1
!         if
!             idid = -1, the code has attempted maxnum steps.
!                     if you want to continue, set info(1) = 1 and
!                     call the code again. an additional maxnum steps
!                     will be allowed.
!
!             idid = -2, the error tolerances rtol, atol have been
!                     increased to values the code estimates appropriate
!                     for continuing.  you may want to change them
!                     yourself.  if you are sure you want to continue
!                     with relaxed error tolerances, set info(1)=1 and
!                     call the code again.
!
!             idid = -3, a solution component is zero and you set the
!                     corresponding component of atol to zero.  if you
!                     are sure you want to continue, you must first
!                     alter the error criterion to use positive values
!                     for those components of atol corresponding to zero
!                     solution components, then set info(1)=1 and call
!                     the code again.
!
!             idid = -4, the problem appears to be stiff.  it is very
!                     inefficient to solve such problems with ddeabm.
!                     the code ddebdf in depac handles this task
!                     efficiently.  if you are absolutely sure you want
!                     to continue with ddeabm, set info(1)=1 and call
!                     the code again.
!
!                         *** following a terminated task ***
!         if
!             idid = -33, you cannot continue the solution of this
!                     problem.  an attempt to do so will result in your
!                     run being terminated.
!
!### Authors
!   * L. F. Shampine
!   * H. A. Watts
!   * M. K. Gordon
!
!### Reference
!  * L. F. Shampine, H. A. Watts, "DEPAC - Design of a user oriented package of ode solvers",
!    Report SAND79-2374, Sandia Laboratories, 1979.
!
!### History
!   * 820301  date written
!   * 890531  changed all specific intrinsics to generic.  (wrb)
!   * 890831  modified array declarations.  (wrb)
!   * 891006  cosmetic changes to prologue.  (wrb)
!   * 891024  changed references from dvnorm to dhvnrm.  (wrb)
!   * 891024  revision date from version 3.2
!   * 891214  prologue converted to version 4.0 format.  (bab)
!   * 900510  convert xerrwv calls to xermsg calls.  (rwc)
!   * 920501  reformatted the references section.  (wrb)
!   * July, 2014 : Major refactoring into modern Fortran (jw)
!   * December, 2015 : Additional refactoring (jw)

   subroutine ddeabm(me, neq, t, y, tout, info, rtol, atol, idid)

      implicit none

      class(ddeabm_class), intent(inout)     :: me
      integer, intent(in)                    :: neq    !! the number of (first order) differential
                                                    !! equations to be integrated. (neq >= 1)
      real(wp), intent(inout)                :: t      !! value of the independent variable.
                                                    !! on input, set it to the initial point of
                                                    !! the integration. the code changes its value.
                                                    !! on output, the solution was successfully
                                                    !! advanced to the output value of t.
      real(wp), dimension(neq), intent(inout) :: y
      real(wp), intent(in)                   :: tout
      integer, dimension(4), intent(inout)    :: info
      real(wp), dimension(:), intent(inout)   :: rtol
      real(wp), dimension(:), intent(inout)   :: atol
      integer, intent(out)                   :: idid

      character(len=16) :: xern3

      ! idid is intent(out), and ddes tests its value (for -33 and -2),
      ! so it must be defined before calling ddes. Otherwise a stale
      ! value in the caller's variable can cause a valid call to fail.
      idid = 0

      if (me%error) return  ! if user-triggered error

      ! check for an apparent infinite loop

      if (info(1) == 0) me%icount = 0

      if (me%icount >= 5) then
         if (t == me%tprev) then
            write (xern3, '(1pe15.6)') t
            call report_error('ddeabm', &
                              'an apparent infinite loop has been detected.  '// &
                              'you have made repeated calls at t = '//xern3// &
                              ' and the integration has not advanced.  check the '// &
                              'way you have set parameters for the call to the '// &
                              'code, particularly info(1).', 13, 2)
            idid = -33
            return
         end if
      end if

      !make sure the deriv function was set:
      if (.not. associated(me%df)) then
         call report_error('ddeabm', 'the derivative function DF '// &
                           ' has not been associated.', 0, 0)
         idid = -33
         return
      end if

      me%tprev = t

      call me%ddes(neq, t, y, tout, info, rtol, atol, idid, &
                   me%ypout, me%yp, me%yy, me%wt, me%p, me%phi, me%alpha, me%beta, &
                   me%psi, me%v, me%w, me%sig, me%g, me%gi, &
                   me%h, me%eps, me%x, me%xold, me%hold, me%told, me%delsgn, &
                   me%tstop, me%twou, me%fouru, me%start, &
                   me%phase1, me%nornd, me%stiff, me%intout, me%ns, me%kord, &
                   me%kold, me%init, me%ksteps, &
                   me%kle4, me%iquit, me%kprev, me%ivc, me%iv, me%kgi)

      if (me%error) return ! user-triggered error

      if (idid /= (-2)) me%icount = me%icount + 1
      if (t /= me%tprev) me%icount = 0

   end subroutine ddeabm
!*****************************************************************************************

!*****************************************************************************************
!>
!  [[ddeabm]] merely allocates storage for ddes to relieve the user of the
!  inconvenience of a long call list.  consequently ddes is used as
!  described in the comments for [[ddeabm]].
!
!### Author
!   * watts, h. a., (snla)
!
!### History
!   * 820301  date written
!   * 890531  changed all specific intrinsics to generic.  (wrb)
!   * 890831  modified array declarations.  (wrb)
!   * 891214  prologue converted to version 4.0 format.  (bab)
!   * 900328  added type section.  (wrb)
!   * 900510  convert xerrwv calls to xermsg calls, cvt gotos to if-then-else.  (rwc)
!   * 910722  updated author section.  (als)
!   * December, 2015 : Refactored this routine (jw)

   subroutine ddes(me, neq, t, y, tout, info, rtol, atol, idid, &
                   ypout, yp, yy, wt, p, phi, alpha, beta, psi, v, w, sig, g, gi, &
                   h, eps, x, xold, hold, told, delsgn, tstop, twou, fouru, start, &
                   phase1, nornd, stiff, intout, ns, kord, kold, init, ksteps, &
                   kle4, iquit, kprev, ivc, iv, kgi)

      implicit none

      class(ddeabm_class), intent(inout)        :: me
      integer, intent(in)                       :: neq
      real(wp), intent(inout)                   :: t
      real(wp), dimension(neq), intent(inout)    :: y
      real(wp), intent(in)                      :: tout
      integer, dimension(4), intent(inout)       :: info
      real(wp), dimension(:), intent(inout)      :: rtol
      real(wp), dimension(:), intent(inout)      :: atol
      integer, intent(inout)                    :: idid
      real(wp), dimension(neq), intent(inout)    :: ypout
      real(wp), dimension(neq), intent(inout)    :: yp
      real(wp), dimension(neq), intent(inout)    :: yy
      real(wp), dimension(neq), intent(inout)    :: wt
      real(wp), dimension(neq), intent(inout)    :: p
      real(wp), dimension(:, :), intent(inout)   :: phi
      real(wp), dimension(:), intent(inout)      :: alpha
      real(wp), dimension(:), intent(inout)      :: beta
      real(wp), dimension(:), intent(inout)      :: psi
      real(wp), dimension(:), intent(inout)      :: v
      real(wp), dimension(:), intent(inout)      :: w
      real(wp), dimension(:), intent(inout)      :: sig
      real(wp), dimension(:), intent(inout)      :: g
      real(wp), dimension(:), intent(inout)      :: gi
      real(wp), intent(inout)                   :: h
      real(wp), intent(inout)                   :: eps
      real(wp), intent(inout)                   :: x
      real(wp), intent(inout)                   :: xold
      real(wp), intent(inout)                   :: hold
      real(wp), intent(inout)                   :: told
      real(wp), intent(inout)                   :: delsgn
      real(wp), intent(inout)                   :: tstop
      real(wp), intent(inout)                   :: twou
      real(wp), intent(inout)                   :: fouru
      logical, intent(inout)                    :: start
      logical, intent(inout)                    :: phase1
      logical, intent(inout)                    :: nornd
      logical, intent(inout)                    :: stiff
      logical, intent(inout)                    :: intout
      integer, intent(inout)                    :: ns
      integer, intent(inout)                    :: kord
      integer, intent(inout)                    :: kold
      integer, intent(inout)                    :: init
      integer, intent(inout)                    :: ksteps
      integer, intent(inout)                    :: kle4
      integer, intent(inout)                    :: iquit
      integer, intent(inout)                    :: kprev
      integer, intent(inout)                    :: ivc
      integer, dimension(:), intent(inout)       :: iv
      integer, intent(inout)                    :: kgi

      integer :: k, l, m, ltol, natolp, nrtolp
      real(wp) :: a, absdel, del, dt, ha, u
      logical :: crash
      character(len=8) :: xern1
      character(len=16) :: xern3, xern4

      if (me%error) return  ! if user-triggered error

      ! on the first call, perform initialization

      if (info(1) == 0) then
         u = d1mach4    ! machine unit roundoff quantity
         twou = 2.0_wp*u   ! set associated machine dependent parameters
         fouru = 4.0_wp*u   !
         iquit = 0          ! set termination flag
         init = 0          ! set initialization indicator
         ksteps = 0          ! set counter for attempted steps
         intout = .false.    ! set indicator for intermediate-output
         stiff = .false.    ! set indicator for stiffness detection
         kle4 = 0          ! set step counter for stiffness detection
         start = .true.     ! set indicators for steps code
         phase1 = .true.     !
         nornd = .true.     !
         info(1) = 1          ! reset info(1) for subsequent calls
      end if

      ! check validity of input parameters on each entry

      if (info(1) /= 0 .and. info(1) /= 1) then
         write (xern1, '(i8)') info(1)
         call report_error('ddes', 'in ddeabm, info(1) must be '// &
                           'set to 0 for the start of a new problem, and must be '// &
                           'set to 1 following an interrupted task.  you are '// &
                           'attempting to continue the integration illegally by '// &
                           'calling the code with info(1) = '//xern1, 3, 1)
         idid = -33
      end if

      if (info(2) /= 0 .and. info(2) /= 1) then
         write (xern1, '(i8)') info(2)
         call report_error('ddes', 'in ddeabm, info(2) must be '// &
                           '0 or 1 indicating scalar and vector error tolerances, '// &
                           'respectively.  you have called the code with info(2) = '// &
                           xern1, 4, 1)
         idid = -33
      end if

      if (info(3) /= 0 .and. info(3) /= 1) then
         write (xern1, '(i8)') info(3)
         call report_error('ddes', 'in ddeabm, info(3) must be '// &
                           '0 or 1 indicating the interval or intermediate-output '// &
                           'mode of integration, respectively.  you have called '// &
                           'the code with  info(3) = '//xern1, 5, 1)
         idid = -33
      end if

      if (info(4) /= 0 .and. info(4) /= 1) then
         write (xern1, '(i8)') info(4)
         call report_error('ddes', 'in ddeabm, info(4) must be '// &
                           '0 or 1 indicating whether or not the integration '// &
                           'interval is to be restricted by a point tstop.  you '// &
                           'have called the code with info(4) = '//xern1, 14, 1)
         idid = -33
      end if

      if (neq < 1) then
         write (xern1, '(i8)') neq
         call report_error('ddes', 'in ddeabm,  the number of '// &
                           'equations neq must be a positive integer.  you have '// &
                           'called the code with  neq = '//xern1, 6, 1)
         idid = -33
      end if

      nrtolp = 0
      natolp = 0
      do k = 1, neq
         if (nrtolp == 0 .and. rtol(k) < 0.0_wp) then
            write (xern1, '(i8)') k
            write (xern3, '(1pe15.6)') rtol(k)
            call report_error('ddes', 'in ddeabm, the relative '// &
                              'error tolerances rtol must be non-negative.  you '// &
                              'have called the code with  rtol('//xern1//') = '// &
                              xern3//'.  in the case of vector error tolerances, '// &
                              'no further checking of rtol components is done.', 7, 1)
            idid = -33
            nrtolp = 1
         end if

         if (natolp == 0 .and. atol(k) < 0.0_wp) then
            write (xern1, '(i8)') k
            write (xern3, '(1pe15.6)') atol(k)
            call report_error('ddes', 'in ddeabm, the absolute '// &
                              'error tolerances atol must be non-negative.  you '// &
                              'have called the code with  atol('//xern1//') = '// &
                              xern3//'.  in the case of vector error tolerances, '// &
                              'no further checking of atol components is done.', 8, 1)
            idid = -33
            natolp = 1
         end if

         if (info(2) == 0) exit
         if (natolp > 0 .and. nrtolp > 0) exit
      end do

      if (info(4) == 1) then
         if (sign(1.0_wp, tout - t) /= sign(1.0_wp, tstop - t) &
             .or. abs(tout - t) > abs(tstop - t)) then
            write (xern3, '(1pe15.6)') tout
            write (xern4, '(1pe15.6)') tstop
            call report_error('ddes', 'in ddeabm, you have '// &
                              'called the code with tout = '//xern3//' but '// &
                              'you have also told the code (info(4) = 1) not to '// &
                              'integrate past the point tstop = '//xern4// &
                              ' these instructions conflict.', 14, 1)
            idid = -33
         end if
      end if

      ! check some continuation possibilities

      if (init /= 0) then
         if (t == tout) then
            write (xern3, '(1pe15.6)') t
            call report_error('ddes', 'in ddeabm, you have '// &
                              'called the code with  t = tout = '//xern3// &
                              '  this is not allowed on continuation calls.', 9, 1)
            idid = -33
         end if

         if (t /= told) then
            write (xern3, '(1pe15.6)') told
            write (xern4, '(1pe15.6)') t
            call report_error('ddes', 'in ddeabm, you have '// &
                              'changed the value of t from '//xern3//' to '// &
                              xern4//'  this is not allowed on continuation calls.', &
                              10, 1)
            idid = -33
         end if

         if (init /= 1) then
            if (delsgn*(tout - t) < 0.0_wp) then
               write (xern3, '(1pe15.6)') tout
               call report_error('ddes', 'in ddeabm, by '// &
                                 'calling the code with tout = '//xern3// &
                                 ' you are attempting to change the direction of '// &
                                 'integration.  this is not allowed without '// &
                                 'restarting.', 11, 1)
               idid = -33
            end if
         end if
      end if

      ! invalid input detected

      if (idid == -33) then
         if (iquit /= -33) then
            iquit = -33
            info(1) = -1
         else
            call report_error('ddes', 'in ddeabm, invalid '// &
                              'input was detected on successive entries.  it is '// &
                              'impossible to proceed because you have not '// &
                              'corrected the problem, so execution is being '// &
                              'terminated.', 12, 2)
         end if
         return
      end if

      ! rtol = atol = 0. is allowed as valid input and interpreted as
      ! asking for the most accurate solution possible. in this case,
      ! the relative error tolerance rtol is reset to the smallest value
      ! fouru which is likely to be reasonable for this method and machine

      do k = 1, neq
         if (rtol(k) + atol(k) <= 0.0_wp) then
            rtol(k) = fouru
            idid = -2
         end if
         if (info(2) == 0) exit
      end do

      if (idid == -2) then
         ! rtol=atol=0 on input, so rtol is changed to a small positive value
         info(1) = -1
         return
      end if

      ! branch on status of initialization indicator
      !  init=0 means initial derivatives and nominal step size and direction not yet set
      !  init=1 means nominal step size and direction not yet set
      !  init=2 means no further initialization required

      if (init == 0) then
         ! more initialization --
         ! -- evaluate initial derivatives
         init = 1
         a = t
         call me%df(a, y, yp)
         if (me%error) return ! user-triggered error
         if (t == tout) then
            idid = 2
            ypout = yp
            told = t
            return
         end if
      end if

      if (init == 1) then
         ! -- set independent and dependent variables
         !                      x and yy(*) for steps
         ! -- set sign of integration direction
         ! -- initialize the step size
         init = 2
         x = t
         yy = y
         delsgn = sign(1.0_wp, tout - t)
         h = sign(max(fouru*abs(x), abs(tout - x)), tout - x)
      end if

      ! on each call set information which determines the allowed interval
      ! of integration before returning with an answer at tout

      del = tout - t
      absdel = abs(del)

      do

         ! if already past output point, interpolate and return
         if (abs(x - t) >= absdel) then
            call dintp(x, yy, tout, y, ypout, neq, kold, phi, ivc, iv, kgi, gi, alpha, g, w, xold, p)
            idid = 3
            if (x == tout) then
               idid = 2
               intout = .false.
            end if
            t = tout
            told = t
            return
         end if

         ! if cannot go past tstop and sufficiently close, extrapolate and return
         if (info(4) == 1 .and. abs(tstop - x) < fouru*abs(x)) then
            dt = tout - x
            y = yy + dt*yp
            call me%df(tout, y, ypout)
            if (me%error) return ! user-triggered error
            idid = 3
            t = tout
            told = t
            return
         end if

         ! intermediate-output mode
         if (info(3) /= 0 .and. intout) then
            idid = 1
            y = yy
            ypout = yp
            t = x
            told = t
            intout = .false.
            return
         end if

         ! monitor number of steps attempted

         if (ksteps > me%maxnum) then
            ! a significant amount of work has been expended
            idid = -1
            ksteps = 0
            if (stiff) then
               ! problem appears to be stiff
               idid = -4
               stiff = .false.
               kle4 = 0
            end if
            y = yy
            ypout = yp
            t = x
            told = t
            info(1) = -1
            intout = .false.
            return
         end if

         ! limit step size, set weight vector and take a step

         ha = abs(h)
         if (info(4) == 1) ha = min(ha, abs(tstop - x))
         if (me%max_step_size > 0.0_wp) ha = min(ha, me%max_step_size)
         h = sign(ha, h)
         eps = 1.0_wp
         ltol = 1
         do l = 1, neq
            if (info(2) == 1) ltol = l
            wt(l) = rtol(ltol)*abs(yy(l)) + atol(ltol)
            if (wt(l) <= 0.0_wp) then
               ! relative error criterion inappropriate
               idid = -3
               y = yy
               ypout = yp
               t = x
               told = t
               info(1) = -1
               intout = .false.
               return
            end if
         end do

         call me%dsteps(neq, yy, x, h, eps, wt, start, hold, kord, kold, crash, phi, p, &
                        yp, psi, alpha, beta, sig, v, w, g, phase1, ns, nornd, ksteps, &
                        twou, fouru, xold, kprev, ivc, iv, kgi, gi)
         if (me%error) return !user-triggered error

         if (crash) then
            ! tolerances too small
            idid = -2
            rtol = eps*rtol
            atol = eps*atol
            y = yy
            ypout = yp
            t = x
            told = t
            info(1) = -1
            intout = .false.
            return
         end if

         ! (stiffness test) count number of consecutive steps taken with the
         ! order of the method being less or equal to four

         ! (not done if the maximum order is <= 4)
         kle4 = kle4 + 1
         if (kold > 4 .or. me%max_order <= 4) kle4 = 0
         stiff = (kle4 >= 50)
         intout = .true.

      end do

   end subroutine ddes
!*****************************************************************************************

!*****************************************************************************************
!>
!  Computes a starting step size to be used in solving initial
!  value problems in ordinary differential equations.
!
!  It is based on an estimate of the local lipschitz constant for the
!  differential equation (lower bound on a norm of the jacobian) ,
!  a bound on the differential equation (first derivative), and
!  a bound on the partial derivative of the equation with respect to
!  the independent variable. (all approximated near the initial point a)
!
!  subroutine dhstrt uses a function subprogram [[dhvnrm]] for computing
!  a vector norm. the maximum norm is presently utilized though it
!  can easily be replaced by any other vector norm. it is presumed
!  that any replacement norm routine would be carefully coded to
!  prevent unnecessary underflows or overflows from occurring, and
!  also, would not alter the vector or number of components.
!
!### History
!   * 820301  date written -- watts, h. a., (snla)
!   * 890531  changed all specific intrinsics to generic.  (wrb)
!   * 890831  modified array declarations.  (wrb)
!   * 890911  removed unnecessary intrinsics.  (wrb)
!   * 891024  changed references from dvnorm to dhvnrm.  (wrb)
!   * 891214  prologue converted to version 4.0 format.  (bab)
!   * 900328  added type section.  (wrb)
!   * 910722  updated author section.  (als)
!   * December, 2015 : Refactored this routine (jw)

   subroutine dhstrt(me, neq, a, b, y, yprime, etol, morder, small, big, spy, pv, yp, sf, h)

      implicit none

      class(ddeabm_class), intent(inout)  :: me
      integer, intent(in)                 :: neq       !! the number of (first order) differential equations to be integrated.
      real(wp), intent(in)                :: a         !! the initial point of integration.
      real(wp), intent(in)                :: b         !! a value of the independent variable used to define
                                                    !! the direction of integration. a reasonable choice is to
                                                    !! set `b` to the first point at which a solution is desired.
                                                    !! you can also use `b`, if necessary, to restrict the length
                                                    !! of the first integration step because the algorithm will
                                                    !! not compute a starting step length which is bigger than
                                                    !! `abs(b-a)`, unless `b` has been chosen too close to `a`.
                                                    !! (it is presumed that dhstrt has been called with `b`
                                                    !! different from `a` on the machine being used. also see the
                                                    !! discussion about the parameter `small`.)
      real(wp), dimension(neq), intent(in) :: y         !! the vector of initial values of the `neq` solution
                                                    !! components at the initial point `a`.
      real(wp), dimension(neq), intent(in) :: yprime    !! the vector of derivatives of the `neq`
                                                    !! solution components at the initial point `a`.
                                                    !! (defined by the differential equations in subroutine `me%df`)
      real(wp), dimension(neq), intent(in) :: etol      !! the vector of error tolerances corresponding to
                                                    !! the `neq` solution components. it is assumed that all
                                                    !! elements are positive. following the first integration
                                                    !! step, the tolerances are expected to be used by the
                                                    !! integrator in an error test which roughly requires that
                                                    !! `abs(local error) <= etol` for each vector component.
      integer, intent(in) :: morder    !! the order of the formula which will be used by
                                    !! the initial value method for taking the first integration
                                    !! step.
      real(wp), intent(in) :: small    !! a small positive machine dependent constant
                                    !! which is used for protecting against computations with
                                    !! numbers which are too small relative to the precision of
                                    !! floating point arithmetic.  `small` should be set to
                                    !! (approximately) the smallest positive double precision
                                    !! number such that `(1.0_wp+small) > 1.0_wp`.  on the machine being
                                    !! used. the quantity `small**(3.0_wp/8.0_wp)` is used in computing
                                    !! increments of variables for approximating derivatives by
                                    !! differences.  also the algorithm will not compute a
                                    !! starting step length which is smaller than
                                    !! `100.0_wp*small*abs(a)`.
      real(wp), intent(in) :: big      !! a large positive machine dependent constant which
                                    !! is used for preventing machine overflows. a reasonable
                                    !! choice is to set big to (approximately) the square root of
                                    !! the largest double precision number which can be held in
                                    !! the machine.
      real(wp), intent(out) :: h       !! appropriate starting step size to be attempted by the
                                    !! differential equation method.
      real(wp), dimension(neq), intent(inout) :: spy  !! work array of length `neq` which provide the routine with needed storage space.
      real(wp), dimension(neq), intent(inout) :: pv   !! work array of length `neq` which provide the routine with needed storage space.
      real(wp), dimension(neq), intent(inout) :: yp   !! work array of length `neq` which provide the routine with needed storage space.
      real(wp), dimension(neq), intent(inout) :: sf   !! work array of length `neq` which provide the routine with needed storage space.

      integer :: j, k, lk
      real(wp) :: absdx, da, delf, dely, &
                  dfdub, dfdxb, &
                  dx, dy, fbnd, relper, &
                  srydpb, tolexp, tolmin, tolp, tolsum, ydpb

      if (me%error) return !user-triggered error

      ! begin block permitting
      dx = b - a
      absdx = abs(dx)
      relper = small**0.375_wp

      ! compute an approximate bound (dfdxb) on the partial
      ! derivative of the equation with respect to the
      ! independent variable. protect against an overflow.
      ! also compute a bound (fbnd) on the first derivative
      ! locally.

      da = sign(max(min(relper*abs(a), absdx), 100.0_wp*small*abs(a)), dx)
      if (da == 0.0_wp) da = relper*dx
      call me%df(a + da, y, sf)
      if (me%error) return ! user-triggered error
      yp = sf - yprime
      delf = dhvnrm(yp, neq)
      dfdxb = big
      if (delf < big*abs(da)) dfdxb = delf/abs(da)
      fbnd = dhvnrm(sf, neq)

      ! compute an estimate (dfdub) of the local lipschitz
      ! constant for the system of differential equations. this
      ! also represents an estimate of the norm of the jacobian
      ! locally.  three iterations (two when neq=1) are used to
      ! estimate the lipschitz constant by numerical differences.
      ! the first perturbation vector is based on the initial
      ! derivatives and direction of integration. the second
      ! perturbation vector is formed using another evaluation of
      ! the differential equation.  the third perturbation vector
      ! is formed using perturbations based only on the initial
      ! values. components that are zero are always changed to
      ! non-zero values (except on the first iteration). when
      ! information is available, care is taken to ensure that
      ! components of the perturbation vector have signs which are
      ! consistent with the slopes of local solution curves.
      ! also choose the largest bound (fbnd) for the first
      ! derivative.
      !
      ! perturbation vector size is held
      ! constant for all iterations. compute
      ! this change from the
      ! size of the vector of initial
      ! values.

      dely = relper*dhvnrm(y, neq)
      if (dely == 0.0_wp) dely = relper
      dely = sign(dely, dx)
      delf = dhvnrm(yprime, neq)
      fbnd = max(fbnd, delf)
      if (delf == 0.0_wp) then
         ! cannot have a null perturbation vector
         spy = 0.0_wp
         yp = 1.0_wp
         delf = dhvnrm(yp, neq)
      else
         ! use initial derivatives for first perturbation
         spy = yprime
         yp = yprime
      end if

      dfdub = 0.0_wp
      lk = min(neq + 1, 3)
      do k = 1, lk
         ! define perturbed vector of initial values
         pv = y + yp*(dely/delf)
         if (k == 2) then
            ! use a shifted value of the independent variable
            ! in computing one estimate
            call me%df(a + da, pv, yp)
            if (me%error) return ! user-triggered error
            pv = yp - sf
         else
            ! evaluate derivatives associated with perturbed
            ! vector and compute corresponding differences
            call me%df(a, pv, yp)
            if (me%error) return ! user-triggered error
            pv = yp - yprime
         end if
         ! choose largest bounds on the first derivative
         ! and a local lipschitz constant
         fbnd = max(fbnd, dhvnrm(yp, neq))
         delf = dhvnrm(pv, neq)
         if (delf >= big*abs(dely)) then
            ! protect against an overflow
            dfdub = big
            exit
         end if
         dfdub = max(dfdub, delf/abs(dely))
         if (k == lk) exit

         ! choose next perturbation vector
         if (delf == 0.0_wp) delf = 1.0_wp
         do j = 1, neq
            if (k == 2) then
               dy = y(j)
               if (dy == 0.0_wp) dy = dely/relper
            else
               dy = abs(pv(j))
               if (dy == 0.0_wp) dy = delf
            end if
            if (spy(j) == 0.0_wp) spy(j) = yp(j)
            if (spy(j) /= 0.0_wp) dy = sign(dy, spy(j))
            yp(j) = dy
         end do
         delf = dhvnrm(yp, neq)
      end do

      ! compute a bound (ydpb) on the norm of the second derivative

      ydpb = dfdxb + dfdub*fbnd

      ! define the tolerance parameter upon which the starting step
      ! size is to be based.  a value in the middle of the error
      ! tolerance range is selected.

      tolmin = big
      tolsum = 0.0_wp
      do k = 1, neq
         tolexp = log10(etol(k))
         tolmin = min(tolmin, tolexp)
         tolsum = tolsum + tolexp
      end do
      tolp = 10.0_wp**(0.5_wp*(tolsum/neq + tolmin)/(morder + 1))

      ! compute a starting step size based on the above first and
      ! second derivative information
      !
      ! restrict the step length to be not bigger
      ! than abs(b-a). (unless b is too close to a)

      h = absdx

      if (ydpb == 0.0_wp .and. fbnd == 0.0_wp) then
         ! both first derivative term (fbnd) and second
         ! derivative term (ydpb) are zero
         if (tolp < 1.0_wp) h = absdx*tolp
      else if (ydpb == 0.0_wp) then
         ! only second derivative term (ydpb) is zero
         if (tolp < fbnd*absdx) h = tolp/fbnd
      else
         ! second derivative term (ydpb) is non-zero
         srydpb = sqrt(0.5_wp*ydpb)
         if (tolp < srydpb*absdx) h = tolp/srydpb
      end if

      ! further restrict the step length to be not bigger than  1/dfdub
      if (h*dfdub > 1.0_wp) h = 1.0_wp/dfdub

      ! finally, restrict the step length to be not
      ! smaller than 100*small*abs(a). however, if
      ! a=0. and the computed h underflowed to zero,
      ! the algorithm returns small*abs(b) for the step length.
      h = max(h, 100.0_wp*small*abs(a))
      if (h == 0.0_wp) h = small*abs(b)

      ! now set direction of integration
      h = sign(h, dx)

   end subroutine dhstrt
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date: 7/1/2014
!
!  Compute the maximum norm of the first `n` elements of vector `v`.
!  Replacement for the original [SLATEC](http://www.netlib.org/slatec/src/dhvnrm.f) routine.

   function dhvnrm(v, n) result(m)

      implicit none

      real(wp)                         :: m
      integer, intent(in)               :: n
      real(wp), dimension(:), intent(in) :: v

      m = maxval(abs(v(1:n)))

   end function dhvnrm
!*****************************************************************************************

!*****************************************************************************************
!>
!  approximate the solution at `xout` by evaluating the
!  polynomial computed in [[dsteps]] at `xout`.  must be used in
!  conjunction with [[dsteps]].
!
!  the methods in subroutine [[dsteps]] approximate the solution near `x`
!  by a polynomial.  subroutine [[dintp]] approximates the solution at
!  `xout` by evaluating the polynomial there.  information defining this
!  polynomial is passed from [[dsteps]] so [[dintp]] cannot be used alone.
!
!### References
!   * L. F. Shampine, M. K. Gordon, "Computer solution of ordinary differential equations, the initial value problem",
!     W. H. Freeman and Company, 1975.
!   * H. A. Watts, "A smoother interpolant for DE/STEP, INTRP and DEABM: II",
!     Report SAND84-0293, Sandia Laboratories, 1984.
!
!### History
!   * 840201  date written -- watts, h. a., (snla)
!   * 890831  modified array declarations.  (wrb)
!   * 890831  revision date from version 3.2
!   * 891214  prologue converted to version 4.0 format.  (bab)
!   * 920501  reformatted the references section.  (wrb)
!   * December, 2015 : Refactored this routine (jw)

   subroutine dintp(x, y, xout, yout, ypout, neqn, kold, phi, ivc, iv, kgi, gi, alpha, og, ow, ox, oy)

      implicit none

      integer, intent(in)                     :: neqn
      real(wp), intent(in)                    :: x
      real(wp), dimension(neqn), intent(in)    :: y
      real(wp), intent(in)                    :: xout   !! point at which solution is desired
      real(wp), dimension(neqn), intent(out)   :: yout   !! solution at xout
      real(wp), dimension(neqn), intent(out)   :: ypout  !! derivative of solution at xout
      integer, intent(in)                     :: kold
      real(wp), dimension(:, :), intent(in)    :: phi
      integer, intent(in)                     :: ivc
      integer, dimension(:), intent(in)        :: iv
      integer, intent(in)                     :: kgi
      real(wp), dimension(:), intent(in)       :: gi
      real(wp), dimension(:), intent(in)       :: alpha
      real(wp), dimension(:), intent(in)       :: og  !! `(max_order+1)`
      real(wp), dimension(:), intent(in)       :: ow
      real(wp), dimension(neqn), intent(in)    :: oy
      real(wp), intent(in)                    :: ox

      !local variables:
      integer  :: i, iq, iw, j, jq, kp1, kp2, l, m
      real(wp), dimension(size(og)) :: c, g, w
      real(wp) :: alp, gdi, gdif, gamma, h, hi, &
                  hmu, rmu, sigma, temp1, temp2, temp3, &
                  xi, xim1, xiq

      kp1 = kold + 1
      kp2 = kold + 2
      hi = xout - ox
      h = x - ox
      xi = hi/h
      xim1 = xi - 1.0_wp

      ! initialize w(*) for computing g(*)
      xiq = xi
      do iq = 1, kp1
         xiq = xi*xiq
         temp1 = iq*(iq + 1)
         w(iq) = xiq/temp1
      end do

      ! compute the double integral term gdi
      if (kold <= kgi) then
         gdi = gi(kold)
      else
         if (ivc > 0) then
            iw = iv(ivc)
            gdi = ow(iw)
            m = kold - iw + 3
         else
            gdi = 1.0_wp/temp1
            m = 2
         end if
         if (m <= kold) then
            do i = m, kold
               gdi = ow(kp2 - i) - alpha(i)*gdi
            end do
         end if
      end if

      ! compute g(*) and c(*)
      g(1) = xi
      g(2) = 0.5_wp*xi*xi
      c(1) = 1.0_wp
      c(2) = xi
      if (kold >= 2) then
         do i = 2, kold
            alp = alpha(i)
            gamma = 1.0_wp + xim1*alp
            l = kp2 - i
            do jq = 1, l
               w(jq) = gamma*w(jq) - alp*w(jq + 1)
            end do
            g(i + 1) = w(1)
            c(i + 1) = gamma*c(i)
         end do
      end if

      ! define interpolation parameters
      sigma = (w(2) - xim1*w(1))/gdi
      rmu = xim1*c(kp1)/gdi
      hmu = rmu/h

      ! interpolate for the solution -- yout
      ! and for the derivative of the solution -- ypout
      yout = 0.0_wp
      ypout = 0.0_wp
      do j = 1, kold
         i = kp2 - j
         gdif = og(i) - og(i - 1)
         temp2 = (g(i) - g(i - 1)) - sigma*gdif
         temp3 = (c(i) - c(i - 1)) + rmu*gdif
         do l = 1, neqn
            yout(l) = yout(l) + temp2*phi(l, i)
            ypout(l) = ypout(l) + temp3*phi(l, i)
         end do
      end do
      do l = 1, neqn
         yout(l) = ((1.0_wp - sigma)*oy(l) + sigma*y(l)) + &
                   h*(yout(l) + (g(1) - sigma*og(1))*phi(l, 1))
         ypout(l) = hmu*(oy(l) - y(l)) + &
                    (ypout(l) + (c(1) + rmu*og(1))*phi(l, 1))
      end do

   end subroutine dintp
!*****************************************************************************************

!*****************************************************************************************
!>
!  integrate a system of first order ordinary differential equations one step.
!
!   subroutine dsteps is normally used indirectly through subroutine
!   ddeabm.  because ddeabm suffices for most problems and is much
!   easier to use, using it should be considered before using dsteps
!   alone.
!
!   subroutine dsteps integrates a system of `neqn` first order ordinary
!   differential equations one step, normally from `x` to `x+h`, using a
!   modified divided difference form of the adams pece formulas.  local
!   extrapolation is used to improve absolute stability and accuracy.
!   the code adjusts its order and step size to control the local error
!   per unit step in a generalized sense.  special devices are included
!   to control roundoff error and to detect when the user is requesting
!   too much accuracy.
!
!### Input to dsteps
!
!   **first call**
!
!   the user must provide storage in his calling program for all arrays
!   in the call list, namely
!
!     dimension y(neqn),wt(neqn),phi(neqn,16),p(neqn),yp(neqn),psi(12),&
!               alpha(12),beta(12),sig(13),v(12),w(12),g(13),gi(11),iv(10)
!
!   **note**
!
!   the user must also declare `start`, `crash`, `phase1` and `nornd`
!   logical variables and `df` an external subroutine, supply the
!   subroutine `df(x,y,yp)` to evaluate
!        `dy(i)/dx = yp(i) = df(x,y(1),y(2),...,y(neqn))`
!   and initialize only the following parameters:
!
!        neqn   : number of equations to be integrated
!        y(*)   : vector of initial values of dependent variables
!        x      : initial value of the independent variable
!        h      : nominal step size indicating direction of integration
!               : and maximum size of step.  must be variable
!        eps    : local error tolerance per step.  must be variable
!        wt(*)  : vector of non-zero weights for error criterion
!        start  : .true.
!        yp(*)  : vector of initial derivative values
!        ksteps : set ksteps to zero
!        twou   : 2.*u where u is machine unit roundoff quantity
!        fouru  : 4.*u where u is machine unit roundoff quantity
!
!   define u to be the machine unit roundoff quantity by calling
!   the function routine `d1mach`, `u = d1mach(4)`, or by
!   computing `u` so that `u` is the smallest positive number such
!   that `1.0+u > 1.0`.
!
!   dsteps requires that the l2 norm of the vector with components
!   local error(l)/wt(l)  be less than  eps  for a successful step.  the
!   array  wt  allows the user to specify an error test appropriate
!   for his problem.  for example,
!      wt(l) = 1.0  specifies absolute error,
!            = abs(y(l))  error relative to the most recent value of the
!                 l-th component of the solution,
!            = abs(yp(l))  error relative to the most recent value of
!                 the l-th component of the derivative,
!            = max(wt(l),abs(y(l)))  error relative to the largest
!                 magnitude of l-th component obtained so far,
!            = abs(y(l))*relerr/eps + abserr/eps  specifies a mixed
!                 relative-absolute test where  relerr  is relative
!                 error,  abserr  is absolute error and  eps =
!                 max(relerr,abserr) .
!
!### Subsequent calls
!
!   subroutine dsteps is designed so that all information needed to
!   continue the integration, including the step size `h` and the order
!   `k`, is returned with each step.  with the exception of the step
!   size, the error tolerance, and the weights, none of the parameters
!   should be altered.  the array `wt` must be updated after each step
!   to maintain relative error tests like those above.  normally the
!   integration is continued just beyond the desired endpoint and the
!   solution interpolated there with subroutine [[dintp]].  if it is
!   impossible to integrate beyond the endpoint, the step size may be
!   reduced to hit the endpoint since the code will not take a step
!   larger than the `h` input.  changing the direction of integration,
!   i.e., the sign of `h`, requires the user set `start = .true.` before
!   calling dsteps again.  this is the only situation in which `start`
!   should be altered.
!
!### Output from dsteps
!
!   **successful step**
!
!   the subroutine returns after each successful step with `start` and
!   `crash` set .false. .  `x` represents the independent variable
!   advanced one step of length `hold` from its value on input and `y`
!   the solution vector at the new value of `x`.  all other parameters
!   represent information corresponding to the new `x` needed to
!   continue the integration.
!
!   **unsuccessful step**
!
!   when the error tolerance is too small for the machine precision,
!   the subroutine returns without taking a step and `crash = .true.`.
!   an appropriate step size and error tolerance for continuing are
!   estimated and all other information is restored as upon input
!   before returning.  to continue with the larger tolerance, the user
!   just calls the code again.  a restart is neither required nor
!   desirable.
!
!### References
!   * L. F. Shampine, M. K. Gordon, "Solving ordinary differential equations with ODE, STEP, and INTERP",
!     Report SLA-73-1060,
!     Sandia Laboratories, 1973.
!   * L. F. Shampine, M. K. Gordon, "Computer solution of ordinary differential equations, the initial value problem",
!     W. H. Freeman and Company, 1975.
!
!### History
!   * 740101  date written --
!     shampine, l. f., (snla)
!     gordon, m. k., (snla)
!     modified by h.a. watts
!   * 890531  changed all specific intrinsics to generic.  (wrb)
!   * 890831  modified array declarations.  (wrb)
!   * 890831  revision date from version 3.2
!   * 891214  prologue converted to version 4.0 format.  (bab)
!   * 920501  reformatted the references section.  (wrb)
!   * December, 2015 : Refactored this routine (jw)
!   * January, 2017 : Added options for initial step mode (jw)

   subroutine dsteps(me, neqn, y, x, h, eps, wt, start, hold, k, &
                     kold, crash, phi, p, yp, psi, alpha, beta, sig, v, w, g, &
                     phase1, ns, nornd, ksteps, twou, fouru, xold, kprev, ivc, iv, &
                     kgi, gi)

      implicit none

      class(ddeabm_class), intent(inout) :: me
      real(wp), intent(inout) :: x      !! independent variable
      real(wp), intent(inout) :: h      !! appropriate step size for next step.  normally determined by code
      real(wp), intent(inout) :: eps    !! local error tolerance
      real(wp), intent(inout) :: hold   !! step size used for last successful step
      integer, intent(inout)  :: k      !! appropriate order for next step (determined by code)
      integer, intent(inout)  :: kold   !! order used for last successful step
      integer, intent(inout)  :: ns     !! number of dsteps taken with size h
      integer, intent(inout)  :: ksteps !! counter on attempted steps
      real(wp), intent(inout) :: twou   !! 2.*u where u is machine unit roundoff quantity
      real(wp), intent(inout) :: fouru  !! 4.*u where u is machine unit roundoff quantity
      real(wp), intent(inout) :: xold   !! required for the interpolation subroutine [[dintp]]
      integer, intent(inout)  :: kprev
      integer, intent(inout)  :: ivc    !! required for the interpolation subroutine [[dintp]]
      integer, intent(inout)  :: kgi    !! required for the interpolation subroutine [[dintp]]
      integer, intent(in)     :: neqn   !! number of equations to be integrated
      logical, intent(inout)  :: start  !! logical variable set .true. for first step, .false. otherwise
      logical, intent(inout)  :: crash  !! logical variable set .true. when no step can be taken, .false. otherwise.
      logical, intent(inout)  :: phase1
      logical, intent(inout)  :: nornd
      real(wp), dimension(neqn), intent(inout) :: y      !! solution vector at x
      real(wp), dimension(neqn), intent(inout) :: wt     !! vector of weights for error criterion
      real(wp), dimension(:, :), intent(inout) :: phi !! required for the interpolation subroutine [[dintp]]
      real(wp), dimension(neqn), intent(inout) :: p      !! required for the interpolation subroutine [[dintp]]
      real(wp), dimension(neqn), intent(inout) :: yp     !! derivative of solution vector at x after successful step
      real(wp), dimension(:), intent(inout) :: psi
      real(wp), dimension(:), intent(inout) :: alpha    !! required for the interpolation subroutine [[dintp]]
      real(wp), dimension(:), intent(inout) :: beta
      real(wp), dimension(:), intent(inout) :: sig
      real(wp), dimension(:), intent(inout) :: v
      real(wp), dimension(:), intent(inout) :: w        !! required for the interpolation subroutine [[dintp]]
      real(wp), dimension(:), intent(inout) :: g        !! required for the interpolation subroutine [[dintp]]
      real(wp), dimension(:), intent(inout) :: gi       !! required for the interpolation subroutine [[dintp]]
      integer, dimension(:), intent(inout)  :: iv       !! required for the interpolation subroutine [[dintp]]

      integer  :: i, ifail, im1, ip1, iq, j, km1, km2, knew, &
                  kp1, kp2, l, limit1, limit2, nsm2, &
                  nsp1, nsp2, jv
      integer :: iround1, iround2 !! columns of `phi` used for roundoff control
      real(wp) :: absh, big, &
                  erk, erkm1, erkm2, erkp1, err, &
                  hnew, p5eps, r, &
                  reali, realns, rho, round, sum, tau, temp1, &
                  temp2, temp3, temp4, temp5, temp6, u

      if (me%error) return !user-triggered error

      ! the last two columns of phi are used for roundoff control
      ! (columns 15 and 16 in the original code, with a maximum order of 12):
      iround1 = me%max_order + 3
      iround2 = me%max_order + 4

      !       ***     begin block 0     ***
      !   check if step size or error tolerance is too small for machine
      !   precision.  if first step, initialize phi array and estimate a
      !   starting step size.
      !                   ***

      ! if step size is too small, determine an acceptable one
      crash = .true.
      if (abs(h) < fouru*abs(x)) then
         h = sign(fouru*abs(x), h)
         return
      end if

      p5eps = 0.5_wp*eps

      ! if error tolerance is too small, increase it to an acceptable value
      round = 0.0_wp
      do l = 1, neqn
         round = round + (y(l)/wt(l))**2
      end do
      round = twou*sqrt(round)
      if (p5eps < round) then
         eps = 2.0_wp*round*(1.0_wp + fouru)
         return
      end if

      crash = .false.
      g(1) = 1.0_wp
      g(2) = 0.5_wp
      sig(1) = 1.0_wp

      if (start) then

         ! initialize.  compute appropriate step size for first step
         ! [There are three modes]

         if (me%initial_step_mode == 2) then
            call me%df(x, y, yp)
            if (me%error) return ! user-triggered error
         end if
         u = d1mach4
         big = sqrt(d1mach2)
         if (me%initial_step_mode == 2) sum = 0.0_wp
         do l = 1, neqn
            phi(l, 1) = yp(l)
            phi(l, 2) = 0.0_wp
            if (me%initial_step_mode == 2) sum = sum + (yp(l)/wt(l))**2
         end do
         select case (me%initial_step_mode)
         case (1)
            call me%dhstrt(neqn, x, x + h, y, yp, wt, 1, u, big, &
                           phi(:, 3), phi(:, 4), phi(:, 5), phi(:, 6), h)
            if (me%error) return !user-triggered error
            me%initial_step_size = h ! save it
         case (2)
            sum = sqrt(sum)
            absh = abs(h)
            if (eps < 16.0_wp*sum*h*h) absh = 0.25_wp*sqrt(eps/sum)
            h = sign(max(absh, fouru*abs(x)), h)
            me%initial_step_size = h ! save it
         case (3)
            ! user specified, but not larger than the input h
            ! (which ddes has limited by tout and tstop)
            h = sign(min(abs(me%initial_step_size), abs(h)), h)
         case default
            error stop 'invalid value for initial_step_mode'
         end select

         hold = 0.0_wp
         k = 1
         kold = 0
         kprev = 0
         start = .false.
         phase1 = .true.
         nornd = .true.
         if (p5eps <= 100.0_wp*round) then
            nornd = .false.
            do l = 1, neqn
               phi(l, iround1) = 0.0_wp
            end do
         end if

      end if

      ifail = 0

      !       ***     end block 0     ***

      !       ***     begin block 1     ***
      !   compute coefficients of formulas for this step.  avoid computing
      !   those quantities not changed when step size is not changed.
      !                   ***
      main: do

         kp1 = k + 1
         kp2 = k + 2
         km1 = k - 1
         km2 = k - 2

         ! ns is the number of dsteps taken with size h, including the current
         ! one.  when k<ns, no coefficients change

         if (h /= hold) ns = 0
         if (ns <= kold) ns = ns + 1
         nsp1 = ns + 1

         if (k >= ns) then

            ! compute those components of alpha(*),beta(*),psi(*),sig(*) which
            ! are changed

            beta(ns) = 1.0_wp
            realns = ns
            alpha(ns) = 1.0_wp/realns
            temp1 = h*realns
            sig(nsp1) = 1.0_wp
            if (k >= nsp1) then
               do i = nsp1, k
                  im1 = i - 1
                  temp2 = psi(im1)
                  psi(im1) = temp1
                  beta(i) = beta(im1)*psi(im1)/temp2
                  temp1 = temp2 + h
                  alpha(i) = h/temp1
                  reali = i
                  sig(i + 1) = reali*alpha(i)*sig(i)
               end do
            end if
            psi(k) = temp1

            ! compute coefficients g(*)
            !
            ! initialize v(*) and set w(*).

            if (ns > 1) then

               ! if order was raised, update diagonal part of v(*)

               if (k > kprev) then
                  if (ivc /= 0) then
                     jv = kp1 - iv(ivc)
                     ivc = ivc - 1
                  else
                     jv = 1
                     temp4 = k*kp1
                     v(k) = 1.0_wp/temp4
                     w(k) = v(k)
                     if (k == 2) then
                        kgi = 1
                        gi(1) = w(2)
                     end if
                  end if
                  nsm2 = ns - 2
                  if (nsm2 >= jv) then
                     do j = jv, nsm2
                        i = k - j
                        v(i) = v(i) - alpha(j + 1)*v(i + 1)
                        w(i) = v(i)
                     end do
                     if (i == 2) then
                        kgi = ns - 1
                        gi(kgi) = w(2)
                     end if
                  end if
               end if

               !update v(*) and set w(*)

               limit1 = kp1 - ns
               temp5 = alpha(ns)
               do iq = 1, limit1
                  v(iq) = v(iq) - temp5*v(iq + 1)
                  w(iq) = v(iq)
               end do
               g(nsp1) = w(1)
               if (limit1 /= 1) then
                  kgi = ns
                  gi(kgi) = w(2)
               end if
               w(limit1 + 1) = v(limit1 + 1)
               if (k < kold) then
                  ivc = ivc + 1
                  iv(ivc) = limit1 + 2
               end if

            else

               do iq = 1, k
                  temp3 = iq*(iq + 1)
                  v(iq) = 1.0_wp/temp3
                  w(iq) = v(iq)
               end do
               ivc = 0
               kgi = 0
               if (k /= 1) then
                  kgi = 1
                  gi(1) = w(2)
               end if

            end if

            ! compute the g(*) in the work vector w(*)

            nsp2 = ns + 2
            kprev = k
            if (kp1 >= nsp2) then
               do i = nsp2, kp1
                  limit2 = kp2 - i
                  temp6 = alpha(i - 1)
                  do iq = 1, limit2
                     w(iq) = w(iq) - temp6*w(iq + 1)
                  end do
                  g(i) = w(1)
               end do
            end if

         end if

         !       ***     end block 1     ***

         !       ***     begin block 2     ***
         !   predict a solution p(*), evaluate derivatives using predicted
         !   solution, estimate local error at order k and errors at orders k,
         !   k-1, k-2 as if constant step size were used.
         !                   ***
         !
         !   increment counter on attempted dsteps
         !
         ksteps = ksteps + 1
         !
         !   change phi to phi star
         !
         if (k >= nsp1) then
            do i = nsp1, k
               temp1 = beta(i)
               do l = 1, neqn
                  phi(l, i) = temp1*phi(l, i)
               end do
            end do
         end if
         !
         !   predict solution and differences
         !
         do l = 1, neqn
            phi(l, kp2) = phi(l, kp1)
            phi(l, kp1) = 0.0_wp
            p(l) = 0.0_wp
         end do
         do j = 1, k
            i = kp1 - j
            ip1 = i + 1
            temp2 = g(i)
            do l = 1, neqn
               p(l) = p(l) + temp2*phi(l, i)
               phi(l, i) = phi(l, i) + phi(l, ip1)
            end do
         end do
         if (nornd) then
            p = y + h*p
         else
            do l = 1, neqn
               tau = h*p(l) - phi(l, iround1)
               p(l) = y(l) + tau
               phi(l, iround2) = (p(l) - y(l)) - tau
            end do
         end if
         xold = x
         x = x + h
         absh = abs(h)
         call me%df(x, p, yp)
         if (me%error) return ! user-triggered error
         !
         !   estimate errors at orders k,k-1,k-2
         !
         erkm2 = 0.0_wp
         erkm1 = 0.0_wp
         erk = 0.0_wp
         do l = 1, neqn
            temp3 = 1.0_wp/wt(l)
            temp4 = yp(l) - phi(l, 1)
            if (km2 >= 0.0_wp) then
               if (km2 > 0.0_wp) erkm2 = erkm2 + ((phi(l, km1) + temp4)*temp3)**2
               erkm1 = erkm1 + ((phi(l, k) + temp4)*temp3)**2
            end if
            erk = erk + (temp4*temp3)**2
         end do
         if (km2 >= 0.0_wp) then
            if (km2 > 0.0_wp) erkm2 = absh*sig(km1)*me%gstr(km2)*sqrt(erkm2)
            erkm1 = absh*sig(k)*me%gstr(km1)*sqrt(erkm1)
         end if
         temp5 = absh*sqrt(erk)
         err = temp5*(g(k) - g(kp1))
         erk = temp5*sig(kp1)*me%gstr(k)
         knew = k

         !   test if order should be lowered
         if (km2 > 0.0_wp) then
            if (max(erkm1, erkm2) <= erk) knew = km1
         else if (km2 == 0.0_wp) then
            if (erkm1 <= 0.5_wp*erk) knew = km1
         end if
         !       ***     end block 2     ***

         !test if step successful
         if (err > eps) then

            !       ***     begin block 3     ***
            !   the step is unsuccessful.  restore  x, phi(*,*), psi(*) .
            !   if third consecutive failure, set order to one.  if step fails more
            !   than three times, consider an optimal step size.  double error
            !   tolerance and return if estimated step size is too small for machine
            !   precision.

            !   restore x, phi(*,*) and psi(*)

            phase1 = .false.
            x = xold
            do i = 1, k
               temp1 = 1.0_wp/beta(i)
               ip1 = i + 1
               do l = 1, neqn
                  phi(l, i) = temp1*(phi(l, i) - phi(l, ip1))
               end do
            end do
            if (k >= 2) then
               do i = 2, k
                  psi(i - 1) = psi(i) - h
               end do
            end if

            !   on third failure, set order to one.  thereafter, use optimal step
            !   size

            ifail = ifail + 1
            temp2 = 0.5_wp
            if (ifail - 3 >= 0.0_wp) then
               if (ifail - 3 > 0.0_wp .and. p5eps < 0.25_wp*erk) &
                  temp2 = sqrt(p5eps/erk)
               knew = 1
            end if
            h = temp2*h
            k = knew
            ns = 0
            if (abs(h) >= fouru*abs(x)) cycle main
            crash = .true.
            h = sign(fouru*abs(x), h)
            eps = eps + eps
            return

         else
            exit main
         end if

      end do main

      !       ***     end block 3     ***

      block4: block
         !       ***     begin block 4     ***
         !   the step is successful.  correct the predicted solution, evaluate
         !   the derivatives using the corrected solution and update the
         !   differences.  determine best order and step size for next step.

         kold = k
         hold = h

         !   correct and evaluate

         temp1 = h*g(kp1)
         if (nornd) then
            do l = 1, neqn
               temp3 = y(l)
               y(l) = p(l) + temp1*(yp(l) - phi(l, 1))
               p(l) = temp3
            end do
         else
            do l = 1, neqn
               temp3 = y(l)
               rho = temp1*(yp(l) - phi(l, 1)) - phi(l, iround2)
               y(l) = p(l) + rho
               phi(l, iround1) = (y(l) - p(l)) - rho
               p(l) = temp3
            end do
         end if
         call me%df(x, y, yp)
         if (me%error) return ! user-triggered error

         !   update differences for next step

         do l = 1, neqn
            phi(l, kp1) = yp(l) - phi(l, 1)
            phi(l, kp2) = phi(l, kp1) - phi(l, kp2)
         end do
         do i = 1, k
            do l = 1, neqn
               phi(l, i) = phi(l, i) + phi(l, kp1)
            end do
         end do

         !   estimate error at order k+1 unless:
         !     in first phase when always raise order,
         !     already decided to lower order,
         !     step size not constant so estimate unreliable

         erkp1 = 0.0_wp
         if (knew == km1 .or. k == me%max_order) phase1 = .false.
         if (phase1) then
            call raise_order()
            exit block4
         end if
         if (knew == km1) then
            call lower_order()
            exit block4
         end if
         if (kp1 > ns) exit block4
         do l = 1, neqn
            erkp1 = erkp1 + (phi(l, kp2)/wt(l))**2
         end do
         erkp1 = absh*me%gstr(kp1)*sqrt(erkp1)

         !   using estimated error at order k+1, determine appropriate order
         !   for next step

         if (k > 1) then
            if (erkm1 <= min(erk, erkp1)) then
               call lower_order()
               exit block4
            end if
            if (erkp1 >= erk .or. k == me%max_order) exit block4
         else
            if (erkp1 >= 0.5_wp*erk .or. k == me%max_order) exit block4
         end if

         !   here erkp1 < erk < max(erkm1,erkm2) else order would have
         !   been lowered in block 2.  thus order is to be raised
         call raise_order()

      end block block4

      ! with new order determine appropriate step size for next step
      hnew = h + h
      if (.not. phase1) then
         if (p5eps < erk*me%two(k + 1)) then
            hnew = h
            if (p5eps < erk) then
               temp2 = k + 1
               r = (p5eps/erk)**(1.0_wp/temp2)
               hnew = absh*max(0.5_wp, min(0.9_wp, r))
               hnew = sign(max(hnew, fouru*abs(x)), h)
            end if
         end if
      end if
      h = hnew
      !       ***     end block 4     ***

   contains

      subroutine raise_order()
         !! raise order
         k = kp1
         erk = erkp1
      end subroutine raise_order

      subroutine lower_order()
         !! lower order
         k = km1
         erk = erkm1
      end subroutine lower_order

   end subroutine dsteps
!*****************************************************************************************

!*****************************************************************************************
!>
!  The largest distance in time between a root of an event function
!  returned by the root finder and the actual crossing.
!
!  The root finder (Brent's method) stops when the interval containing the
!  root satisfies `|c-b| <= 2*tol1`, where `tol1 = 2*eps*|b| + 0.5*tol`, and
!  returns `b`. So a crossing within this distance of `t` cannot be
!  distinguished from a root at `t`.

   pure function root_time_offset(t, tol) result(dt)

      implicit none

      real(wp), intent(in) :: t    !! the time of the root
      real(wp), intent(in) :: tol  !! the root tolerance (`me%tol`)
      real(wp)             :: dt   !! the distance (>0)

      dt = abs(tol) + 4.0_wp*epsilon(1.0_wp)*abs(t)
      if (dt == 0.0_wp) dt = tiny(1.0_wp)

   end function root_time_offset
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Report an error message.
!
!  Replacement for original [XERMSG](http://www.netlib.org/slatec/src/xermsg.f)
!  error message printing routine. This one just prints the message to the console.

   subroutine report_error(subrou, messg, nerr, level)

      implicit none

      character(len=*), intent(in) :: subrou  !! subroutine where error occurred
      character(len=*), intent(in) :: messg   !! error message
      integer, intent(in)          :: nerr    !! error code
      integer, intent(in)          :: level   !! [Not used here]
                                              !!  * -1: warning message (once),
                                              !!  * 0: warning message,
                                              !!  * 1: recoverable error,
                                              !!  * 2: fatal error

      write (error_unit, '(A)') 'Error in '//trim(subrou)//': '//trim(messg)

   end subroutine report_error
!*****************************************************************************************

!*****************************************************************************************
end module ddeabm_module
!*****************************************************************************************
