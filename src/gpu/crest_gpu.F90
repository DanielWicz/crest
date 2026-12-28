!================================================================================!
! This file is part of crest.
! SPDX-Identifier: LGPL-3.0-or-later
!
! crest is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! crest is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!================================================================================!

module crest_gpu
!**********************************************************************
!* Decides when the concurrent loops of crest use the GFN-FF GPU code.
!*
!* Optimisations: the GPU relaxes all structures at once. Each result
!* is then CERTIFIED by the fp64 CPU code: its energy is the one that
!* is reported, and if its gradient does not fulfil the convergence
!* threshold the structure is handed to the regular optimiser.
!* MD/MTD: only energy and gradient come from the GPU, the propagation
!* (thermostat, SHAKE, bias) is the unchanged fp64 code.
!*
!* CREST_GPU=off disables all of this, CREST_GPU=force skips the check
!* whether the GPU is worth its start-up time.
!**********************************************************************
  use crest_parameters,only:wp,stdout
  use crest_calculator
  use strucrd,only:coord
  use optimize_utils,only:get_optthr
  use gfnff_gpu
  use omp_lib,only:omp_get_wtime,omp_get_max_threads,omp_set_num_threads
  implicit none
  private

  public :: gpu_relax,gpu_certify,gpu_report,gpu_md_begin

  !> approximate start-up cost of the GPU code (driver + run-time compilation), s
  real(wp),parameter :: tstart = 3.0_wp
  !> number of atoms of the last topology seen by the GPU; it is compiled already
  integer,save :: lastnat = 0
  !> estimated wall time of the loops which were left to the CPU so far
  real(wp),save :: tspent = 0.0_wp
  !> structures checked by gpu_certify since the last gpu_relax, and how many passed
  integer,save :: nchecked = 0,npassed = 0

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  logical function forced()
    character(len=16) :: val
    integer :: r
    call get_environment_variable('CREST_GPU',val,status=r)
    forced = r == 0.and.trim(val) == 'force'
  end function forced

  logical function worth_it(nat,test)
!*******************************************************************
!* Is it time to pay for the start-up of the GPU code? A conformer
!* search consists of many loops of moderate length, so their times
!* have to be added up. test: estimated time of the next loop
!*******************************************************************
    integer,intent(in) :: nat
    real(wp),intent(in) :: test
    worth_it = forced().or.nat == lastnat.or.tspent+test > tstart
    if (.not.worth_it) tspent = tspent+test
  end function worth_it

  logical function pure_gfnff(calc,gradonly)
!*******************************************************************
!* Is calc a plain GFN-FF potential with ONE fixed topology?
!* apiclean/optnewinit rebuild the topology for every structure
!* (e.g. protonation tools), which the batch code must not touch.
!*******************************************************************
    type(calcdata),intent(in) :: calc
    logical,intent(in) :: gradonly !> constraints etc. are added by the caller on the CPU
    character(len=:),allocatable :: why
    integer :: i
    character(len=8) :: val
    integer :: r
    pure_gfnff = .false.
    why = ''
    if (calc%ncalculations /= 1.or.calc%id > 1.or.calc%id < 0) then
      why = 'more than one calculation level is active'
    else if (allocated(calc%ONIOM)) then
      why = 'ONIOM'
    else if (calc%calcs(1)%id /= jobtype%gfnff) then
      return !> another method, nothing to report
    else if (.not.gradonly.and.calc%nfreeze > 0) then
      why = 'frozen atoms'
    else if (.not.gradonly.and.calc%nscans > 0) then
      why = 'scan'
    else if (calc%optnewinit.or.calc%calcs(1)%apiclean) then
      why = 'the topology is set up for every structure'
    else if (.not.calc%calcs(1)%active.or.calc%calcs(1)%weight /= 1.0_wp) then
      why = 'weighted potential'
    else if (calc%calcs(1)%numgrad.or.calc%calcs(1)%pr.or.allocated(calc%calcs(1)%getsasa)) then
      why = 'numerical gradient or additional output requested'
    end if
    if (.not.gradonly.and.why == '') then
      do i = 1,calc%nconstraints
        if (calc%cons(i)%active.and..not.is_harmonic(calc%cons(i))) why = 'constraints other than harmonic distances'
      end do
    end if
    pure_gfnff = why == ''
    if (pure_gfnff) return
    call get_environment_variable('CREST_GPU_VERBOSE',val,status=r)
    if (r == 0) write (stdout,'(1x,2a)') 'GPU not used: ',why
  end function pure_gfnff

  pure logical function is_harmonic(c)
    type(constraint),intent(in) :: c
    is_harmonic = c%type == 1.and.c%subtype == 1.and.c%n == 2
  end function is_harmonic

  subroutine share_topology(calcs,nat,at,xyz,tcpu,io)
!*******************************************************************
!* make sure that all clones have the same topology. If there is
!* none yet it is created from the given structure.
!* tcpu: wall time of one energy evaluation with the CPU code on ONE
!*       thread, as in the concurrent loops this is compared with
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,at(nat)
    real(wp),intent(in) :: xyz(3,nat)
    real(wp),intent(out) :: tcpu
    integer,intent(out) :: io
    type(coord) :: mol
    real(wp),allocatable :: g(:,:)
    real(wp) :: e
    integer :: i,nthr
    allocate (g(3,nat))
    mol%nat = nat
    mol%at = at
    mol%xyz = xyz
    call engrad(mol,calcs(1),e,g,io) !> first call: includes the topology setup
    if (io /= 0) return
    nthr = omp_get_max_threads()
    call omp_set_num_threads(1)
    tcpu = omp_get_wtime()
    call engrad(mol,calcs(1),e,g,io)
    tcpu = omp_get_wtime()-tcpu
    call omp_set_num_threads(nthr)
#ifdef WITH_GFNFF
    if (.not.allocated(calcs(1)%calcs(1)%ff_dat)) then
      io = 1
      return
    end if
    do i = 2,size(calcs)
      if (.not.allocated(calcs(i)%calcs(1)%ff_dat)) then
        allocate (calcs(i)%calcs(1)%ff_dat,source=calcs(1)%calcs(1)%ff_dat)
      end if
    end do
#endif
  end subroutine share_topology

!========================================================================================!
  subroutine gpu_relax(calcs,nat,nall,at,xyz,state)
!*******************************************************************
!* Optimise the ensemble xyz (Bohr) on the GPU.
!* state(i) = 0  structure i was not treated, xyz(:,:,i) unchanged
!*          = 1  converged according to the GPU, needs gpu_certify
!*          = 3  relaxed but not converged
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,nall,at(nat)
    real(wp),intent(inout) :: xyz(3,nat,nall)
    integer,intent(out) :: state(nall)
    real(wp),allocatable :: e(:),gn(:)
    integer,allocatable :: it(:),ra(:,:)
    real(wp),allocatable :: rr(:),rk(:)
    integer :: id,io,olev,i,nr
    real(wp) :: ethr,gthr,tcpu,t0
    state(:) = 0
    nchecked = 0
    npassed = 0
    if (nall < 2.or..not.pure_gfnff(calcs(1),.false.)) return
    if (calcs(1)%opt_engine /= 0.or.calcs(1)%tsopt) return
    if (.not.gfnff_gpu_available()) return
#ifdef WITH_GFNFF
    call share_topology(calcs,nat,at,xyz(:,:,1),tcpu,io)
    if (io /= 0) return
    !> an optimisation takes 300 to 900 times as long as a gradient (24-98 atoms)
    if (.not.worth_it(nat,400*tcpu*nall/size(calcs))) return
    id = gfnff_gpu_register(nat,at,calcs(1)%calcs(1)%ff_dat)
    if (id < 1) then
      write (stdout,'(1x,2a)') 'GPU not used: ',gfnff_gpu_message()
      return
    end if
    lastnat = nat
    olev = calcs(1)%optlev
    call get_optthr(nat,olev,calcs(1),ethr,gthr)
    !> harmonic distance constraints (set for all bonds in GFN-FF conformer searches)
    associate (c => calcs(1))
      allocate (ra(2,c%nconstraints),rr(c%nconstraints),rk(c%nconstraints))
      nr = 0
      do i = 1,c%nconstraints
        if (.not.c%cons(i)%active) cycle
        nr = nr+1
        ra(:,nr) = c%cons(i)%atms(1:2)
        rr(nr) = c%cons(i)%ref(1)
        rk(nr) = c%cons(i)%fc(1)
      end do
    end associate
    allocate (e(nall),gn(nall),it(nall))
    t0 = omp_get_wtime()
    !> slightly tighter than requested, so that the fp64 check normally succeeds
    call gfnff_gpu_optimize(id,nat,nall,xyz,e,gn,it,state,ethr,0.9_wp*gthr, &
    &                       0.4_wp,max(10*calcs(1)%maxcycle,1000), &
    &                       ra(:,1:nr),rr(1:nr),rk(1:nr),io)
    if (io /= 0) then
      state(:) = 0
      write (stdout,'(1x,2a)') 'GPU optimisation failed, continuing on the CPU: ',gfnff_gpu_message()
      return
    end if
    where (state == 2) state = 0
    write (stdout,'(1x,a,i0,a,i0,a,f0.2,a)') 'GPU relaxation: ',count(state == 1),' of ',nall, &
    &     ' structures converged in ',omp_get_wtime()-t0,' s, checking them in double precision'
#endif
  end subroutine gpu_relax

  subroutine gpu_certify(mol,calc,energy,grad,ok)
!*******************************************************************
!* fp64 energy and gradient of a structure relaxed on the GPU.
!* ok: it is converged by the criterion of the regular optimiser
!*******************************************************************
    type(coord),intent(inout) :: mol
    type(calcdata),intent(inout) :: calc
    real(wp),intent(inout) :: energy,grad(3,mol%nat)
    logical,intent(out) :: ok
    real(wp) :: ethr,gthr
    integer :: io,olev
#ifdef WITH_GFNFF
    !> The CPU code keeps hydrogen bond lists from its last structure as long as
    !> the coordinates are similar, also across structures. Without the charges it
    !> would trust the flag, so both have to go to get a new list.
    associate (ff => calc%calcs(1)%ff_dat)
      if (allocated(ff%nlist)) then
        if (allocated(ff%nlist%q)) deallocate (ff%nlist%q)
        ff%nlist%initialized = .false.
      end if
    end associate
#endif
    call engrad(mol,calc,energy,grad,io)
    olev = calc%optlev
    call get_optthr(mol%nat,olev,calc,ethr,gthr)
    ok = io == 0.and.norm2(grad) < gthr
    !$omp atomic
    nchecked = nchecked+1
    if (ok) then
      !$omp atomic
      npassed = npassed+1
    end if
  end subroutine gpu_certify

  subroutine gpu_report()
!*******************************************************************
!* result of the double precision check, after all structures
!*******************************************************************
    if (nchecked < 1) return
    write (stdout,'(">",1x,i0,a,i0,a)',advance='no') npassed,' of ',nchecked, &
    &    ' GPU results confirmed in double precision'
    if (npassed < nchecked) write (stdout,'(", ",i0,a)',advance='no') nchecked-npassed,' refined on the CPU'
    write (stdout,*)
  end subroutine gpu_report

!========================================================================================!
  subroutine gpu_md_begin(calcs,mol,nsim,nsteps)
!*******************************************************************
!* Let the clones used for nsim concurrent simulations take energies
!* and gradients from the GPU if that is measurably faster than the
!* CPU code. The clones carry the id, so this ends with them.
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    type(coord),intent(in) :: mol
    integer,intent(in) :: nsim,nsteps
    integer :: id,io,i,T
    real(wp) :: tcpu,tgpu
    real(wp),allocatable :: x(:,:,:),g(:,:,:),e(:)
    integer,allocatable :: st(:)
    if (.not.pure_gfnff(calcs(1),.true.)) return
    if (.not.gfnff_gpu_available()) return
#ifdef WITH_GFNFF
    call share_topology(calcs,mol%nat,mol%at,mol%xyz,tcpu,io)
    if (io /= 0) return
    T = min(size(calcs),nsim)
    !> a batch takes at least 0.2 ms, there is nothing to gain for small molecules
    if (.not.forced().and.tcpu < 3.0e-4_wp) return
    if (.not.worth_it(mol%nat,tcpu*nsteps*nsim/T)) return
    id = gfnff_gpu_register(mol%nat,mol%at,calcs(1)%calcs(1)%ff_dat)
    if (id < 1) return
    lastnat = mol%nat
    allocate (x(3,mol%nat,T),g(3,mol%nat,T),e(T),st(T))
    do i = 1,T
      x(:,:,i) = mol%xyz
    end do
    call gfnff_gpu_batch(id,mol%nat,T,x,calcs(1)%calcs(1)%ff_dat,e,g,st)
    if (any(st /= 0)) return
    tgpu = omp_get_wtime()
    do i = 1,10
      call gfnff_gpu_batch(id,mol%nat,T,x,calcs(1)%calcs(1)%ff_dat,e,g,st)
    end do
    tgpu = (omp_get_wtime()-tgpu)/10
    if (.not.forced().and.tgpu > 0.7_wp*tcpu) return
    do i = 1,size(calcs)
      calcs(i)%calcs(1)%ffgpu = id
    end do
    write (stdout,'(1x,a,f0.3,a,i0,a,f0.3,a)') 'GFN-FF gradients on the GPU: ',tgpu*1e3_wp, &
    &    ' ms for ',T,' structures (CPU: ',tcpu*1e3_wp,' ms per structure and thread)'
#endif
  end subroutine gpu_md_begin

!========================================================================================!
end module crest_gpu
