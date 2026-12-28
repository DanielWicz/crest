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

module crest_tbgpu
!**********************************************************************
!* GFN2-xTB and g-xTB on the GPU, through the engine of tblite.
!*
!* The unit is ONE calculation level (calculation_settings). It is
!* registered with the engine and carries the number of the system, so
!* every energy request of crest (optimiser, MD, refinement) can be
!* served, and the energy expression around it (constraints, weights,
!* bias) stays untouched. Requests made at the same time by several
!* threads form one batch.
!*
!* What is reproduced: the level as it is without a GPU. For levels
!* which call the xtb program with --gfn 2 this includes xtb's cutoffs
!* of the dispersion energy. A level the engine cannot reproduce is
!* left to the CPU, and so is every structure whose SCF fails.
!**********************************************************************
  use crest_parameters,only:wp,stdout
  use calc_type
  use strucrd,only:coord
#ifdef WITH_TBLITE_GPU
  use mctc_env,only:error_type
  use mctc_io,only:structure_type,new
  use tblite_gpu,only:gpu_system
  use tblite_container,only:container_type
  use tblite_disp_d4,only:d4_dispersion
  use tblite_solvation,only:solvation_type,solvation_input,alpb_input,cds_input,shift_input, &
  &                         new_solvation,new_solvation_cds,new_solvation_shift,solvent_data,get_solvent_data,born_kernel
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblite_xtb_gxtb,only:gxtb_calculator,new_gxtb_calculator,gxtb_add_alpb_water,gxtb_add_alpb_octanol
#endif
  use iso_c_binding,only:c_int,c_size_t,c_funptr,c_funloc
  implicit none
  private

  public :: tbgpu_register,tbgpu_engrad,tbgpu_energies,tbgpu_client,tbgpu_supported,tbgpu_message
  public :: tbgpu_pool,tbgpu_poolsize,tbgpu_cost

  integer,parameter :: maxsys = 32
#ifdef WITH_TBLITE_GPU
  !> registered systems; calculation_settings%tbgpu is the index
  type(gpu_system),save,target :: systems(maxsys)
#endif
  integer,save :: nsys = 0
  character(len=:),allocatable,save :: lastmsg

  !> atomic units of the electronic temperature
  real(wp),parameter :: ktoau = 3.166808578545117e-06_wp
  !> largest displacement of an atom (Bohr) for which the last density is a good start
  real(wp),parameter :: maxmove = 0.5_wp

  interface
    subroutine crest_pool_wait_begin() bind(C)
    end subroutine crest_pool_wait_begin
    subroutine crest_pool_wait_end() bind(C)
    end subroutine crest_pool_wait_end
    function crest_pool_size(n,stack) bind(C) result(threads)
      import :: c_int,c_size_t
      integer(c_int),value :: n
      integer(c_size_t),value :: stack
      integer(c_int) :: threads
    end function crest_pool_size
    function crest_pool_run(n,ncpu,stack,fn) bind(C) result(started)
      import :: c_int,c_size_t,c_funptr
      integer(c_int),value :: n,ncpu
      integer(c_size_t),value :: stack
      type(c_funptr),value :: fn
      integer(c_int) :: started
    end function crest_pool_run
  end interface

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  function tbgpu_message() result(msg)
!*************************************************
!* why the last registration failed
!*************************************************
    character(len=:),allocatable :: msg
    msg = ''
    if (allocated(lastmsg)) msg = lastmsg
  end function tbgpu_message

  integer function method_of(level)
!*************************************************
!* 2: GFN2 of tblite, -2: GFN2 of the xtb program,
!* 3: g-xTB of the xtb program, 0: anything else
!*************************************************
    type(calculation_settings),intent(in) :: level
    method_of = 0
    select case (level%id)
    case (jobtype%tblite)
      if (level%tblitelvl == 2) method_of = 2
    case (jobtype%xtbsys)
      if (.not.allocated(level%other)) return
      select case (trim(adjustl(level%other)))
      case ('--gfn 2','--gfn2')
        method_of = -2
      case ('--gxtb')
        method_of = 3
      end select
    end select
  end function method_of

  logical function tbgpu_supported(level)
!*************************************************************************
!* Can the engine provide everything this level is asked for?
!* Properties besides energy and gradient come from the CPU programs only.
!* Whether there is a GPU is not looked up here, that takes about a second.
!*************************************************************************
    type(calculation_settings),intent(in) :: level
    tbgpu_supported = .false.
#ifdef WITH_TBLITE_GPU
    if (method_of(level) == 0) return
    lastmsg = ''
    if (level%rdwbo.or.level%rddip.or.level%rdqat.or.level%dumpq.or.level%rddipgrad.or.level%getlmocent) &
    &  lastmsg = 'properties besides energy and gradient are requested'
    if (level%numgrad.or.level%prstdout.or.level%pr) lastmsg = 'numerical gradient or additional output requested'
    if (allocated(level%draco)) lastmsg = 'DRACO radii depend on the structure'
    if (level%restart.or.allocated(level%refcharges).or.allocated(level%getsasa)) lastmsg = 'special settings of the level'
    if (allocated(level%tbliteparam)) lastmsg = 'parameter file'
    if (allocated(level%solvmodel).and.allocated(level%solvent)) then
      select case (trim(level%solvmodel))
      case ('alpb','gbsa')
      case default
        lastmsg = 'solvation model '//trim(level%solvmodel)
      end select
    end if
    tbgpu_supported = lastmsg == ''
#endif
  end function tbgpu_supported

  real(wp) function tbgpu_cost(level,nat,at)
!*************************************************
!* Approximate time (s) of one gradient with the
!* CPU code on one thread, 80 to 600 orbitals
!*************************************************
    type(calculation_settings),intent(in) :: level
    integer,intent(in) :: nat,at(nat)
    real(wp) :: nao
    nao = count(at <= 2)+4*count(at > 2.and.at <= 12)+9*count(at > 12)
    tbgpu_cost = 0.25_wp*(nao/200.0_wp)**2.6_wp
    if (method_of(level) == 3) tbgpu_cost = 6.0_wp*tbgpu_cost
  end function tbgpu_cost

  subroutine tbgpu_register(level,mol)
!*************************************************************************
!* Describe level and molecule to the engine and set level%tbgpu, which
!* is 0 if that is not possible. The structure itself does not matter.
!*************************************************************************
    type(calculation_settings),intent(inout) :: level
    type(coord),intent(in) :: mol
#ifdef WITH_TBLITE_GPU
    type(structure_type) :: smol
    type(xtb_calculator) :: calc
    type(gxtb_calculator) :: gcalc
    type(error_type),allocatable :: error
    type(gpu_system) :: new_system
    real(wp) :: etemp
    integer :: i
    level%tbgpu = 0
    if (.not.tbgpu_supported(level)) return
    call new(smol,mol%at,mol%xyz,charge=real(level%chrg,wp),uhf=level%uhf)
    select case (method_of(level))
    case (2,-2)
      call new_gfn2_calculator(calc,smol,error)
      if (.not.allocated(error)) then
        etemp = 300.0_wp
        if (method_of(level) == 2) then
          etemp = level%etemp
          calc%max_iter = level%maxscc
        else
          select type (disp => calc%dispersion)
          type is (d4_dispersion)
            disp%cutoff%disp2 = 72.0_wp !> as in xtb
            disp%cutoff%disp3 = 40.0_wp
          end select
        end if
        call add_solvation(calc,smol,level,error)
      end if
      if (.not.allocated(error)) call new_system%init(calc,smol,etemp*ktoau)
    case (3)
      call new_gxtb_calculator(gcalc,smol,error)
      if (.not.allocated(error).and.allocated(level%solvmodel).and.allocated(level%solvent)) then
        select case (trim(level%solvent))
        case ('water','h2o')
          call gxtb_add_alpb_water(gcalc,smol)
        case ('octanol','1-octanol')
          call gxtb_add_alpb_octanol(gcalc,smol)
        case default
          lastmsg = 'no g-xTB solvation parameters for '//trim(level%solvent)
          return
        end select
      end if
      if (.not.allocated(error)) call new_system%init(gcalc,smol)
    end select
    if (allocated(error)) then
      lastmsg = error%message
      return
    end if
    if (.not.new_system%ready()) then
      lastmsg = 'unknown reason'
      if (allocated(new_system%reason)) lastmsg = new_system%reason
      return
    end if
    !$omp critical (crest_tbgpu)
    do i = 1,nsys
      if (systems(i)%index() == new_system%index()) level%tbgpu = i
    end do
    if (level%tbgpu == 0.and.nsys < maxsys) then
      nsys = nsys+1
      systems(nsys) = new_system
      level%tbgpu = nsys
    end if
    !$omp end critical (crest_tbgpu)
#else
    level%tbgpu = 0
#endif
  end subroutine tbgpu_register

#ifdef WITH_TBLITE_GPU
  subroutine add_solvation(calc,smol,level,error)
!*************************************************************************
!* ALPB or GBSA with the kernels and parameters of xtb. (The tblite route
!* of crest, tblite_add_solv, uses the ALPB kernel for GBSA as well.)
!*************************************************************************
    type(xtb_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: smol
    type(calculation_settings),intent(in) :: level
    type(error_type),allocatable,intent(out) :: error
    type(solvation_input) :: inp
    type(solvent_data) :: dat
    class(solvation_type),allocatable :: solv
    class(container_type),allocatable :: cont
    character(len=:),allocatable :: name
    logical :: alpb
    integer :: k
    if (.not.(allocated(level%solvmodel).and.allocated(level%solvent))) return
    name = trim(level%solvent)
    if (name == 'h2o') name = 'water'
    dat = get_solvent_data(name)
    if (dat%eps <= 0.0_wp) then
      allocate (error)
      error%message = 'unknown solvent '//name
      return
    end if
    alpb = trim(level%solvmodel) == 'alpb'
    if (.not.alpb.and.level%id == jobtype%tblite) then
      allocate (error)
      error%message = 'GBSA of the tblite level'
      return
    end if
    inp%alpb = alpb_input(dat%eps,solvent=dat%solvent,alpb=alpb,kernel=merge(born_kernel%p16,born_kernel%still,alpb))
    inp%cds = cds_input(alpb=alpb,solvent=dat%solvent)
    inp%shift = shift_input(alpb=alpb,solvent=dat%solvent)
    do k = 1,3
      if (k == 1) call new_solvation(solv,smol,inp,error,'gfn2')
      if (k == 2) call new_solvation_cds(solv,smol,inp,error,'gfn2')
      if (k == 3) call new_solvation_shift(solv,inp,error,'gfn2')
      if (allocated(error)) return
      call move_alloc(solv,cont)
      call calc%push_back(cont)
    end do
  end subroutine add_solvation
#endif

!========================================================================================!

  subroutine tbgpu_engrad(mol,level,energy,grad,ok)
!*************************************************************************
!* Energy and gradient of one structure. ok = .false.: use the CPU.
!* The density of the previous call is the start if the structure is
!* similar, as it is in optimisations and MD.
!*************************************************************************
    type(coord),intent(in) :: mol
    type(calculation_settings),intent(inout) :: level
    real(wp),intent(inout) :: energy
    real(wp),intent(inout) :: grad(3,mol%nat)
    logical,intent(out) :: ok
#ifdef WITH_TBLITE_GPU
    real(wp),allocatable :: x(:,:),g(:,:)
    real(wp) :: e,acc
    logical :: warm
    integer :: io,nv
    ok = .false.
    if (level%tbgpu < 1) return
    associate (sys => systems(level%tbgpu))
      nv = sys%nvar()
      if (allocated(level%tbgpu_wf)) then
        if (size(level%tbgpu_wf) /= nv.or.size(level%tbgpu_xyz,2) /= mol%nat) deallocate (level%tbgpu_wf,level%tbgpu_xyz)
      end if
      warm = allocated(level%tbgpu_wf)
      if (warm) warm = maxval(sum((level%tbgpu_xyz-mol%xyz(:,1:mol%nat))**2,1)) < maxmove**2
      if (.not.allocated(level%tbgpu_wf)) allocate (level%tbgpu_wf(nv),level%tbgpu_xyz(3,mol%nat),source=0.0_wp)
      allocate (x(3,mol%nat),g(3,mol%nat))
      x(:,:) = mol%xyz(:,1:mol%nat)
      acc = 1.0_wp
      if (level%id == jobtype%tblite) acc = level%accuracy
      call crest_pool_wait_begin()
      call sys%engrad_single(x,acc,e,g,io,wfn=level%tbgpu_wf,warm=warm,energy_only=level%energyonly)
      call crest_pool_wait_end()
    end associate
    ok = io == 0
    if (ok) then
      level%tbgpu_xyz(:,:) = x
      energy = e
      grad(:,:) = g
    else
      deallocate (level%tbgpu_wf,level%tbgpu_xyz)
    end if
#else
    ok = .false.
#endif
  end subroutine tbgpu_engrad

  subroutine tbgpu_energies(level,nat,nall,xyz,energies,ok)
!*************************************************************************
!* Energies of many structures in batches, without any threads
!*************************************************************************
    type(calculation_settings),intent(in) :: level
    integer,intent(in) :: nat,nall
    real(wp),intent(in) :: xyz(3,nat,nall)
    real(wp),intent(inout) :: energies(nall)
    logical,intent(out) :: ok(nall)
#ifdef WITH_TBLITE_GPU
    real(wp),allocatable :: g(:,:,:),e(:)
    integer,allocatable :: st(:)
    real(wp) :: acc
    ok(:) = .false.
    if (level%tbgpu < 1) return
    allocate (g(3,nat,nall),e(nall),st(nall))
    acc = 1.0_wp
    if (level%id == jobtype%tblite) acc = level%accuracy
    call systems(level%tbgpu)%engrad(xyz,acc,e,g,st,energy_only=.true.)
    ok(:) = st == 0
    where (ok) energies = e
#else
    ok(:) = .false.
#endif
  end subroutine tbgpu_energies

  subroutine tbgpu_client(id,delta)
!*************************************************************************
!* A thread starts (+1) or stops (-1) to request energies regularly
!*************************************************************************
    integer,intent(in) :: id,delta
#ifdef WITH_TBLITE_GPU
    if (id > 0) call systems(id)%client(delta)
#endif
  end subroutine tbgpu_client

  function stacksize(nat) result(stack)
!*************************************************************************
!* Stack of a thread which optimises a structure: it has to hold the
!* automatic arrays of the optimiser, which grow with (3 nat)^2
!*************************************************************************
    integer,intent(in) :: nat
    integer(c_size_t) :: stack
    stack = 16_c_size_t*1024_c_size_t**2+10_c_size_t*8_c_size_t*(3_c_size_t*nat)**2
  end function stacksize

  integer function tbgpu_poolsize(n,nat)
!*************************************************************************
!* How many threads, n at most, tbgpu_pool should be called with
!*************************************************************************
    integer,intent(in) :: n,nat
    tbgpu_poolsize = crest_pool_size(int(n,c_int),stacksize(nat))
  end function tbgpu_poolsize

  subroutine tbgpu_pool(n,ncpu,nat,fn,started)
!*************************************************************************
!* Run fn(1) ... fn(n) in n threads of which ncpu compute at a time, see
!* pool.c
!*************************************************************************
    integer,intent(in) :: n,ncpu,nat
    integer,intent(out) :: started
    interface
      subroutine fn(i) bind(C)
        import :: c_int
        integer(c_int),value :: i
      end subroutine fn
    end interface
    started = crest_pool_run(int(n,c_int),int(ncpu,c_int),stacksize(nat),c_funloc(fn))
  end subroutine tbgpu_pool

!========================================================================================!
end module crest_tbgpu
