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
!* threshold the structure is handed to the regular optimiser. In the
!* preliminary optimisations of a search this is done for a sample.
!* MD/MTD: all simulations run together and completely on the GPU
!* (gpu_md_run). If they need something the GPU code does not have, at
!* least energy and gradient come from the GPU (gpu_md_begin) and the
!* propagation is the regular fp64 code.
!*
!* CREST_GPU=off disables all of this, CREST_GPU=force skips the check
!* whether the GPU is worth its start-up time.
!**********************************************************************
  use crest_parameters,only:wp,sp,int64,stdout
  use crest_calculator
  use strucrd,only:coord
  use optimize_utils,only:get_optthr
  use gfnff_gpu
  use crest_tbgpu
  use optimize_module,only:optimize_geometry
  use dynamics_module,only:mddata,dynamics_batch,dynamics_batchable
  use calc_type,only:optengine_ancopt,optengine_default
  use omp_lib,only:omp_get_wtime,omp_get_max_threads,omp_set_num_threads,omp_get_thread_num
  implicit none
  private

  public :: gpu_relax,gpu_certify,gpu_report,gpu_md_begin,gpu_md_run
  public :: gpu_rmsd,rmsd_pairs
  public :: gpu_tb_begin,gpu_tb_optimize,gpu_tb_energies

  !> approximate start-up cost of the GPU code (driver + run-time compilation), s
  real(wp),parameter :: tstart = 3.0_wp
  !> number of atoms of the last topology seen by the GPU; it is compiled already
  integer,save :: lastnat = 0
  !> estimated wall time of the loops which were left to the CPU so far
  real(wp),save :: tspent = 0.0_wp
  !> most structures optimised at the same time; more do not make better use of the GPU
  integer,parameter :: maxpool = 96
  !> work of the thread pool in gpu_tb_optimize
  type :: pooldata
    integer :: nat = 0,nall = 0,next = 0
    integer,allocatable :: at(:)
    type(calcdata),allocatable :: calcs(:)  !> one per thread
    real(wp),allocatable :: xyz(:,:,:),energy(:),grad(:,:,:)
    real(wp),allocatable :: elevel(:,:)     !> energies of the calculation levels
    integer,allocatable :: io(:)
  end type pooldata
  type(pooldata),save :: pool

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

  subroutine get_restraints(calc,ra,rr,rk)
!*******************************************************************
!* harmonic distance constraints (set for all bonds in GFN-FF
!* conformer searches)
!*******************************************************************
    type(calcdata),intent(in) :: calc
    integer,allocatable,intent(out) :: ra(:,:)
    real(wp),allocatable,intent(out) :: rr(:),rk(:)
    integer :: i,nr
    nr = count(calc%cons(1:calc%nconstraints)%active)
    allocate (ra(2,nr),rr(nr),rk(nr))
    nr = 0
    do i = 1,calc%nconstraints
      if (.not.calc%cons(i)%active) cycle
      nr = nr+1
      ra(:,nr) = calc%cons(i)%atms(1:2)
      rr(nr) = calc%cons(i)%ref(1)
      rk(nr) = calc%cons(i)%fc(1)
    end do
  end subroutine get_restraints

!========================================================================================!
  subroutine gpu_relax(calcs,nat,nall,at,xyz,state,energy,gnorm)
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
    real(wp),intent(inout) :: energy(nall)
    real(wp),allocatable,intent(out) :: gnorm(:)
    real(wp),allocatable :: e(:),gn(:)
    integer,allocatable :: it(:),ra(:,:)
    real(wp),allocatable :: rr(:),rk(:)
    integer :: id,io,olev
    real(wp) :: ethr,gthr,tcpu,t0,eshift
    state(:) = 0
    nchecked = 0
    npassed = 0
    if (nall < 2.or..not.pure_gfnff(calcs(1),.false.)) return
    !> the default for pure force fields is ANCopt
    if (calcs(1)%opt_engine /= optengine_ancopt.and.calcs(1)%opt_engine /= optengine_default) return
    if (calcs(1)%tsopt) return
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
    call get_restraints(calcs(1),ra,rr,rk)
    allocate (e(nall),gn(nall),it(nall))
    t0 = omp_get_wtime()
    !> slightly tighter than requested, so that the fp64 check normally succeeds
    call gfnff_gpu_optimize(id,nat,nall,xyz,e,gn,it,state,ethr,0.9_wp*gthr, &
    &                       0.4_wp,max(10*calcs(1)%maxcycle,1000), &
    &                       ra,rr,rk,io)
    if (io /= 0) then
      state(:) = 0
      write (stdout,'(1x,2a)') 'GPU optimisation failed, continuing on the CPU: ',gfnff_gpu_message()
      return
    end if
    where (state == 2) state = 0
    write (stdout,'(1x,a,i0,a,i0,a,f0.2,a)') 'GPU relaxation: ',count(state == 1),' of ',nall, &
    &     ' structures converged in ',omp_get_wtime()-t0,' s, checking them in double precision'
    !> finished, or converged but not checked in fp64
    if (calcs(1)%intermediate) then
      eshift = 0.0_wp
      associate (ff => calcs(1)%calcs(1)%ff_dat)
        if (allocated(ff%solvation)) eshift = ff%solvation%gshift
      end associate
      e(:) = e(:)+eshift
      call check_sample(calcs,nat,nall,at,xyz,e,state)
      energy(:) = e(:)
      call move_alloc(gn,gnorm)
      allocate (gn(1))
    end if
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
  subroutine check_sample(calcs,nat,nall,at,xyz,e,state)
!*******************************************************************
!* Preliminary optimisation: the structures will be optimised again, so the
!* energies of the GPU (error below 1e-6 Eh) are good enough if those
!* of a sample are confirmed. Then state changes from 1 to 2: finished.
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,nall,at(nat)
    real(wp),intent(in) :: xyz(3,nat,nall),e(nall)
    integer,intent(inout) :: state(nall)
    integer,parameter :: nsample = 32
    type(coord) :: mol
    real(wp) :: ecpu
    real(wp),allocatable :: g(:,:)
    integer :: i,k,t,nbad
    logical :: ok
    if (nall < 4*nsample) return
    nbad = 0
!$omp parallel default(shared) private(i,k,t,mol,ecpu,g,ok) reduction(+:nbad) num_threads(size(calcs))
    t = omp_get_thread_num()+1
    call omp_set_num_threads(1) !> of this thread: the energy code has parallel regions, too
    allocate (g(3,nat))
!$omp do schedule(dynamic)
    do k = 1,nsample
      i = 1+int((k-1)*real(nall-1,wp)/(nsample-1))
      if (state(i) /= 1) cycle
      mol%nat = nat
      mol%at = at
      mol%xyz = xyz(:,:,i)
      call gpu_certify(mol,calcs(t),ecpu,g,ok)
      if (.not.ok.or.abs(ecpu-e(i)) > 1.0e-6_wp+2.0e-8_wp*nat) nbad = nbad+1
    end do
!$omp end do
!$omp end parallel
    if (nbad > 0) then
      nchecked = 0
      npassed = 0
      return
    end if
    where (state == 1) state = 2
  end subroutine check_sample

!========================================================================================!
  subroutine gpu_rmsd(nat,nall,xyz,mask,npairs,offset,first,mirror,rmsd,done)
!*******************************************************************
!* RMSDs for the comparison of all structures in CREGEN, in fp64.
!* Only atoms with mask > 0. Structure i is compared with
!* first(i)...i-1, the results are rmsd(offset(i)+1...)
!*******************************************************************
    integer,intent(in) :: nat,nall,mask(nat),first(nall)
    real(wp),intent(in) :: xyz(3,nat,nall)
    integer(int64),intent(in) :: npairs,offset(nall)
    logical,intent(in) :: mirror
    real(sp),intent(inout) :: rmsd(*)
    logical,intent(out) :: done
    real(wp),allocatable :: x(:,:,:)
    integer,allocatable :: atoms(:),j1(:)
    real(wp) :: tcpu
    integer(int64) :: m
    integer :: i,n,io
    done = .false.
    n = count(mask > 0)
    if (n < 1.or.npairs < 1) return
    tcpu = real(npairs,wp)*(10.0_wp+0.3_wp*n)*1.0e-6_wp/omp_get_max_threads()
    !> the GPU is not started just for a short comparison
    if (tcpu < merge(0.01_wp,1.0_wp,lastnat /= 0.or.forced())) return
    if (.not.gfnff_gpu_available()) return
    !> the pairs of a structure have to be consecutive: true if the energies are sorted
    allocate (j1(nall))
    do i = 1,nall
      if (i < nall) then
        m = offset(i+1)-offset(i)
      else
        m = npairs-offset(i)
      end if
      j1(i) = i-int(m)
      if (m > 0.and.j1(i) /= first(i)) return
    end do
    atoms = pack([(i,i=1,nat)],mask > 0)
    allocate (x(3,n,nall))
    !$omp parallel do
    do i = 1,nall
      x(:,:,i) = xyz(:,atoms,i)
    end do
    call gfnff_gpu_rmsd(n,nall,x,j1,mirror,rmsd,io)
    done = io == 0
  end subroutine gpu_rmsd

!========================================================================================!
  subroutine rmsd_pairs(nat,nall,xyz,np,pairs,r)
!*******************************************************************
!* RMSDs after superposition of np pairs of structures, on the GPU
!* if it is in use already, or with all threads
!*******************************************************************
    use ls_rmsd,only:rmsd
    integer,intent(in) :: nat,nall,np,pairs(2,np)
    real(wp),intent(in) :: xyz(3,nat,nall)
    real(sp),intent(out) :: r(np)
    real(wp) :: U(3,3),x(3),y(3),g(3,3),d,tgpu,tcpu
    integer :: i
    if (np < 1) return
    !> measured: transfer of the structures to the GPU against the RMSDs on the CPU
    tgpu = 3.0e-3_wp+5.0e-8_wp*nall*nat
    tcpu = np*(5.0_wp+0.15_wp*nat)*1.0e-6_wp/omp_get_max_threads()
    if ((lastnat /= 0.and.tcpu > tgpu).or.forced()) then
      if (gffcu_rmsd_pairs(nat,nall,xyz,int(np,int64),pairs-1,r) == 0) return
    end if
    !$omp parallel do default(shared) private(i,U,x,y,g,d) schedule(static)
    do i = 1,np
      call rmsd(nat,xyz(:,:,pairs(1,i)),xyz(:,:,pairs(2,i)),0,U,x,y,d,.false.,g)
      r(i) = real(d,sp)
    end do
  end subroutine rmsd_pairs

!========================================================================================!
  subroutine gpu_md_run(calcs,mols,mddats,term,done,more,again)
!*******************************************************************
!* Run the simulations mddats, starting from mols, on the GPU.
!* done(i)=.false.: simulation i was not done, use subroutine dynamics
!* again: the same simulations will be needed again, see dynamics_batch
!* more: factor by which the simulations to follow are longer than these
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    type(coord),intent(inout) :: mols(:)
    type(mddata),intent(inout) :: mddats(:)
    integer,intent(out) :: term(:)
    logical,intent(out) :: done(:)
    real(wp),intent(in),optional :: more
    logical,intent(in),optional :: again
    integer,allocatable :: ra(:,:)
    real(wp),allocatable :: rr(:),rk(:),g(:,:,:),gref(:,:)
    real(wp) :: tcpu,test,e(1),eref,eshift
    integer :: id,io,T,st(1)
    term(:) = 0
    done(:) = .false.
    do io = 1,size(mols)
      if (allocated(mols(io)%lat)) return !> no periodic boundaries on the GPU
    end do
    if (.not.pure_gfnff(calcs(1),.false.)) return
    if (.not.dynamics_batchable(mddats,calcs(1))) return
    if (.not.gfnff_gpu_available()) return
#ifdef WITH_GFNFF
    associate (nat => mols(1)%nat,ff => calcs(1)%calcs(1))
      call share_topology(calcs,nat,mols(1)%at,mols(1)%xyz,tcpu,io)
      if (io /= 0) return
      T = min(size(calcs),size(mddats))
      test = tcpu*size(mddats)/T !> per time step
      if (.not.forced().and.test < 1.0e-4_wp) return
      if (present(more)) test = test*max(1.0_wp,more)
      if (.not.worth_it(nat,test*mddats(1)%length_steps)) return
      call gfnff_gpu_prepare(.true.,.true.)
      id = gfnff_gpu_register(nat,mols(1)%at,ff%ff_dat)
      if (id < 1) return
      lastnat = nat
      !> the same energy as with the CPU code?
      allocate (g(3,nat,1),gref(3,nat))
      call gfnff_gpu_batch(id,nat,1,reshape(mols(1)%xyz, [3,nat,1]),ff%ff_dat,e,g,st)
      call get_restraints(calcs(1),ra,rr,rk)
      if (st(1) /= 0) return
      if (size(rk) == 0) then
        call engrad(mols(1),calcs(1),eref,gref,io)
        if (io /= 0) return
        if (abs(e(1)-eref) > 2.0e-8_wp*nat+5.0e-6_wp.or.maxval(abs(g(:,:,1)-gref)) > 5.0e-5_wp) then
          write (stdout,'(1x,a,es9.1,a)') 'GPU not used: it deviates from the CPU code by',abs(e(1)-eref),' Eh'
          return
        end if
      end if
      eshift = 0.0_wp
      if (allocated(ff%ff_dat%solvation)) eshift = ff%ff_dat%solvation%gshift
      call dynamics_batch(mols,mddats,id,eshift,ra,rr,rk,term,done,again, &
      &                   extxyz=calcs(1)%logextxyz)
    end associate
#endif
  end subroutine gpu_md_run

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
    logical :: used
    if (allocated(mol%lat)) return !> no periodic boundaries on the GPU
    call gpu_tb_begin(calcs,mol%nat,mol%at,mol%xyz,nsteps*nsim,used)
    if (used) write (stdout,'(1x,a)') 'energies and gradients of the simulations are evaluated on the GPU'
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
!> GFN2-xTB and g-xTB: every energy request of a registered level goes to the GPU
!========================================================================================!

  subroutine gpu_tb_begin(calcs,nat,at,xyz,neval,used)
!*******************************************************************
!* Register the calculation levels of a loop with neval energy
!* evaluations and mark them in all clones.
!* used: all levels which take part are evaluated on the GPU
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,at(nat),neval
    real(wp),intent(in) :: xyz(3,nat)
    logical,intent(out) :: used
    type(coord) :: mol
    integer :: i,j
    character(len=8) :: val
    integer :: r
    used = .false.
    if (calcs(1)%ncalculations < 1.or.allocated(calcs(1)%ONIOM)) return
    call get_environment_variable('CREST_GPU_VERBOSE',val,status=r)
    mol%nat = nat
    mol%at = at
    mol%xyz = xyz
    used = .true.
    do j = 1,calcs(1)%ncalculations
      associate (level => calcs(1)%calcs(j))
        !> levels which take part, as in engrad
        if (level%refine_lvl /= calcs(1)%refine_stage.or..not.level%active) cycle
        if (calcs(1)%id > 0.and.calcs(1)%id /= j) cycle
        if (.not.tbgpu_supported(level)) then
          used = .false.
          if (r == 0.and.tbgpu_message() /= '') write (stdout,'(1x,2a)') 'GPU not used: ',tbgpu_message()
          cycle
        end if
        if (.not.worth_it(-nat,tbgpu_cost(level,nat,at)*neval/size(calcs))) then
          used = .false.
          cycle
        end if
        call tbgpu_register(level,mol)
        if (level%tbgpu < 1) then
          used = .false.
          if (r == 0) write (stdout,'(1x,2a)') 'GPU not used: ',tbgpu_message()
          cycle
        end if
        lastnat = -nat
        if (.not.reproduced(calcs(1),j,mol)) then
          level%tbgpu = 0
          used = .false.
          cycle
        end if
        do i = 1,size(calcs)
          calcs(i)%calcs(j)%tbgpu = level%tbgpu
          if (allocated(calcs(i)%calcs(j)%tbgpu_wf)) deallocate (calcs(i)%calcs(j)%tbgpu_wf,calcs(i)%calcs(j)%tbgpu_xyz)
        end do
      end associate
    end do
  end subroutine gpu_tb_begin

  logical function reproduced(calc,j,mol)
!*******************************************************************
!* Compare level j of calc, which has been registered, with the
!* calculation it stands for. Settings or parameters which the GPU
!* code does not know of are found here. Done once per system.
!*******************************************************************
    type(calcdata),intent(inout) :: calc
    integer,intent(in) :: j
    type(coord),intent(inout) :: mol
    real(wp),parameter :: ethr = 5.0e-6_wp,gthr = 5.0e-5_wp !> SCF thresholds of both
    integer,parameter :: maxid = 64
    integer,save :: known(maxid) = 0 !> 1 = the same, -1 = different
    real(wp),allocatable :: g(:,:),gref(:,:)
    real(wp) :: e,eref
    integer :: id,io,ioref
    id = calc%calcs(j)%tbgpu
    if (id <= maxid) then
      reproduced = known(id) == 1
      if (known(id) /= 0) return
    end if
    allocate (g(3,mol%nat),gref(3,mol%nat),source=0.0_wp)
    calc%calcs(j)%tbgpu = 0
    call engrad(mol,calc,eref,gref,ioref)
    calc%calcs(j)%tbgpu = id
    call engrad(mol,calc,e,g,io)
    reproduced = io == 0.and.ioref == 0
    if (reproduced) reproduced = abs(e-eref) < ethr.and.maxval(abs(g-gref)) < gthr
    if (id <= maxid) known(id) = merge(1,-1,reproduced)
    if (reproduced) return
    if (io /= 0.or.ioref /= 0) then
      write (stdout,'(1x,a)') 'GPU not used: the test calculation failed'
    else
      write (stdout,'(1x,a,2(es9.1,a))') 'GPU not used: it deviates from the CPU code by',abs(e-eref), &
      & ' Eh,',maxval(abs(g-gref)),' Eh/Bohr'
    end if
  end function reproduced

  subroutine gpu_tb_optimize(calcs,nat,nall,at,xyz,energies,elevel,grads,state)
!*******************************************************************
!* Optimise the ensemble xyz (Bohr) with the regular optimiser of
!* crest. Many structures are treated at the same time, so that
!* their energies and gradients are evaluated in batches.
!* state(i) = 2: done, xyz, energies, elevel (energies of the levels)
!*               and grads are final
!*            0: not treated or failed, xyz unchanged
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,nall,at(nat)
    real(wp),intent(inout) :: xyz(3,nat,nall)
    real(wp),intent(inout) :: energies(nall)
    real(wp),allocatable,intent(out) :: elevel(:,:),grads(:,:,:)
    integer,intent(inout) :: state(nall)
    integer :: n,i,started
    logical :: used
    real(wp) :: t0
    if (nall < 2) return
    call gpu_tb_begin(calcs,nat,at,xyz(:,:,1),40*nall,used)
    if (.not.used) return
    t0 = omp_get_wtime()
    n = tbgpu_poolsize(min(nall,maxpool),nat)
    pool%nat = nat
    pool%nall = nall
    pool%next = 0
    pool%at = at
    pool%xyz = xyz
    allocate (pool%energy(nall),pool%grad(3,nat,nall),source=0.0_wp)
    allocate (pool%elevel(calcs(1)%ncalculations,nall),source=0.0_wp)
    allocate (pool%io(nall),source=-1)
    allocate (pool%calcs(n),source=calcs(1))
    !> upstream's default would choose intopt or the trust radius ANCopt here, which have
    !> not been run in these threads: keep the classic ANCopt
    do i = 1,n
      if (pool%calcs(i)%opt_engine == optengine_default) then
        pool%calcs(i)%opt_engine = optengine_ancopt
        pool%calcs(i)%anc%trust = .false.
        pool%calcs(i)%anc%trust_set = .true.
      end if
    end do
    do i = 1,n
      call tbgpu_clients(pool%calcs(i),1)
    end do
    call tbgpu_pool(n,size(calcs),nat,pool_worker,started)
    do i = started+1,n !> those that never ran have not withdrawn
      call tbgpu_clients(pool%calcs(i),-1)
    end do
    do i = 1,nall
      if (pool%io(i) /= 0) cycle
      state(i) = 2
      xyz(:,:,i) = pool%xyz(:,:,i)
      energies(i) = pool%energy(i)
    end do
    call move_alloc(pool%grad,grads)
    call move_alloc(pool%elevel,elevel)
    deallocate (pool%calcs,pool%energy,pool%io,pool%xyz,pool%at)
    write (stdout,'(1x,a,i0,a,i0,a,f0.2,a)') 'GPU: ',count(state == 2),' of ',nall, &
    &     ' structures optimised in ',omp_get_wtime()-t0,' s'
  end subroutine gpu_tb_optimize

  subroutine tbgpu_clients(calc,delta)
!*************************************************
!* announce or withdraw a thread for all levels
!*************************************************
    type(calcdata),intent(in) :: calc
    integer,intent(in) :: delta
    integer :: j
    do j = 1,calc%ncalculations
      if (calc%id > 0.and.calc%id /= j) cycle
      call tbgpu_client(calc%calcs(j)%tbgpu,delta)
    end do
  end subroutine tbgpu_clients

  subroutine pool_worker(me) bind(C)
!*************************************************
!* thread of the pool: take structures until none
!* is left
!*************************************************
    use iso_c_binding,only:c_int
    integer(c_int),value :: me
    type(coord) :: mol,molnew
    real(wp),allocatable :: g(:,:)
    real(wp) :: e
    integer :: k,io
    call omp_set_num_threads(1)
    allocate (g(3,pool%nat))
    do
      !$omp critical (crest_gpu_pool)
      pool%next = pool%next+1
      k = pool%next
      !$omp end critical (crest_gpu_pool)
      if (k > pool%nall) exit
      mol%nat = pool%nat
      mol%at = pool%at
      mol%xyz = pool%xyz(:,:,k)
      e = 0.0_wp
      g(:,:) = 0.0_wp
      call optimize_geometry(mol,molnew,pool%calcs(me),e,g,.false.,.false.,io)
      pool%io(k) = io
      if (io /= 0) cycle
      pool%xyz(:,:,k) = molnew%xyz(:,:)
      pool%energy(k) = e
      if (allocated(pool%calcs(me)%etmp)) pool%elevel(:,k) = pool%calcs(me)%etmp(:)
      pool%grad(:,:,k) = g
    end do
    call tbgpu_clients(pool%calcs(me),-1)
  end subroutine pool_worker

  subroutine gpu_tb_energies(calcs,nat,nall,at,xyz,energies,ok)
!*******************************************************************
!* Energies of an ensemble, if the energy is that of a single level
!* without anything added to it. ok(i): energies(i) is valid
!*******************************************************************
    type(calcdata),intent(inout) :: calcs(:)
    integer,intent(in) :: nat,nall,at(nat)
    real(wp),intent(in) :: xyz(3,nat,nall)
    real(wp),intent(inout) :: energies(nall)
    logical,intent(out) :: ok(nall)
    logical :: used
    integer :: j
    ok(:) = .false.
    associate (c => calcs(1))
      j = c%id
      if (j == 0.and.c%ncalculations == 1) j = 1
      if (j < 1.or.j > c%ncalculations) return
      if (c%nconstraints > 0) return
      if (c%id == 0.and.c%calcs(j)%weight /= 1.0_wp) return
      if (c%calcs(j)%refine_lvl /= c%refine_stage.or..not.c%calcs(j)%active) return
    end associate
    call gpu_tb_begin(calcs,nat,at,xyz(:,:,1),nall,used)
    if (used) call tbgpu_energies(calcs(1)%calcs(j),nat,nall,xyz,energies,ok)
  end subroutine gpu_tb_energies

!========================================================================================!
end module crest_gpu
