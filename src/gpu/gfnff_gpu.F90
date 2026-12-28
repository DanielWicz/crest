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

module gfnff_gpu
!*********************************************************************
!* Fortran interface of the GFN-FF CUDA engine. The engine is kept in
!* a separate repository, see README.md in this directory.
!* Everything about the device is hidden behind an integer id:
!*   id > 0  the topology is registered and can be evaluated on the GPU
!*   id = 0  not looked at yet
!*   id < 0  use the CPU code (no GPU, or a feature the GPU code lacks)
!* All routines are safe to call without a GPU.
!*********************************************************************
  use iso_c_binding
  use iso_fortran_env,only:wp => real64
#ifdef WITH_GFNFF
  use gfnff_interface,only:gfnff_data
  use gfnff_param,only:gffVersion,gfnff_thresholds,sqrtZr4r2
  use gfnff_rab,only:gfnffdrab
  use gfnff_solvation_solv_kernel,only:gbKernel
#endif
  implicit none
  private

  public :: gfnff_gpu_available,gfnff_gpu_message
  public :: gfnff_gpu_client,gfnff_gpu_optimize
#ifdef WITH_GFNFF
  public :: gfnff_gpu_register,gfnff_gpu_sp,gfnff_gpu_batch
#endif

  integer,parameter :: ne = 12  !> energy terms returned per structure (GFFCU_NE)
  integer,parameter :: nscal = 40
  integer,parameter :: abi = 1  !> interface version, checked by the engine (GFFCU_ABI)

  !> mirrors gffcu_input in gfnff_cuda.h
  type,bind(C) :: gffcu_input
    integer(c_int) :: n,nfrag,nbond,nangl,ntors,nbatm,nab,nhh,nxb,nstors,numnb,nbondhb,bmax,solv,nang,maxref,maxelem,c6elem,abi
    type(c_ptr) :: scal
    type(c_ptr) :: at,frag,qfrag,chi,gam,alp2,qa,cnf
    type(c_ptr) :: alphanb,bpair,zeta,d3r0,r4r2
    type(c_ptr) :: rcov,rad,repa,repz,zb3,xbaci,hbbas,hbaci
    type(c_ptr) :: blist,vbond,rab0,rabdcn,nrhb,bhbAH,bhbB,bhbBn
    type(c_ptr) :: alist,vangl,tlist,vtors,b3list,stors
    type(c_ptr) :: ablist,hlist,xblist,nb
    type(c_ptr) :: nref,cnref,c6
    type(c_ptr) :: vdwr,rho,svdw,vdwsa,wrp,gamsasa,hbmag,anggrid,angwt
  end type gffcu_input

  interface
    function gffcu_available() bind(C) result(n)
      import :: c_int
      integer(c_int) :: n
    end function gffcu_available
    subroutine gffcu_message(buf,l) bind(C)
      import :: c_int,c_char
      character(kind=c_char),intent(out) :: buf(*)
      integer(c_int),value :: l
    end subroutine gffcu_message
    function gffcu_register(in) bind(C) result(id)
      import :: c_int,gffcu_input
      type(gffcu_input),intent(in) :: in
      integer(c_int) :: id
    end function gffcu_register
    function gffcu_engrad(id,nconf,xyz,e,g,q,stat) bind(C) result(rc)
      import :: c_int,c_double
      integer(c_int),value :: id,nconf
      real(c_double),intent(in) :: xyz(*)
      real(c_double),intent(out) :: e(*),g(*),q(*)
      integer(c_int),intent(out) :: stat(*)
      integer(c_int) :: rc
    end function gffcu_engrad
    function gffcu_engrad1(id,xyz,e,g,q) bind(C) result(rc)
      import :: c_int,c_double
      integer(c_int),value :: id
      real(c_double),intent(in) :: xyz(*)
      real(c_double),intent(out) :: e(*),g(*),q(*)
      integer(c_int) :: rc
    end function gffcu_engrad1
    subroutine gffcu_client(id,delta) bind(C)
      import :: c_int
      integer(c_int),value :: id,delta
    end subroutine gffcu_client
    function gffcu_optimize(id,nconf,xyz,e,gnorm,iter,state,ethr,gthr,maxdispl,maxcycle, &
    &                       nrest,restat,restr0,restk) bind(C) result(rc)
      import :: c_int,c_double
      integer(c_int),value :: id,nconf,maxcycle,nrest
      integer(c_int),intent(in) :: restat(2,*)
      real(c_double),intent(in) :: restr0(*),restk(*)
      real(c_double),intent(inout) :: xyz(*)
      real(c_double),intent(out) :: e(*),gnorm(*)
      integer(c_int),intent(out) :: iter(*),state(*)
      real(c_double),value :: ethr,gthr,maxdispl
      integer(c_int) :: rc
    end function gffcu_optimize
  end interface

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  logical function gfnff_gpu_available()
    gfnff_gpu_available = gffcu_available() > 0
  end function gfnff_gpu_available

  function gfnff_gpu_message() result(msg)
!*************************************************
!* device in use, or the reason why there is none
!*************************************************
    character(len=:),allocatable :: msg
    character(kind=c_char) :: buf(512)
    integer :: i
    call gffcu_message(buf,512)
    msg = ''
    do i = 1,512
      if (buf(i) == c_null_char) exit
      msg = msg//buf(i)
    end do
  end function gfnff_gpu_message

  subroutine gfnff_gpu_client(id,delta)
!****************************************************************
!* announce (+1) or withdraw (-1) a thread that is going to call
!* gfnff_gpu_sp repeatedly; the backend waits for announced
!* threads in order to evaluate their structures together
!****************************************************************
    integer,intent(in) :: id,delta
    if (id > 0) call gffcu_client(int(id,c_int),int(delta,c_int))
  end subroutine gfnff_gpu_client

  subroutine gfnff_gpu_optimize(id,nat,nall,xyz,energy,gnorm,iter,state,ethr,gthr,maxdispl,maxcycle, &
  &                             restat,restr0,restk,io)
!****************************************************************
!* optimise nall structures (Bohr) at once.
!* state: 1 converged, 2 failed (xyz unchanged), 3 out of cycles
!* rest*: harmonic distance restraints 1/2 k (r-r0)**2 (may be empty)
!****************************************************************
    integer,intent(in) :: id,nat,nall,maxcycle
    real(wp),intent(inout) :: xyz(3,nat,nall)
    real(wp),intent(out) :: energy(nall),gnorm(nall)
    integer,intent(out) :: iter(nall),state(nall),io
    real(wp),intent(in) :: ethr,gthr,maxdispl
    integer,intent(in) :: restat(:,:)
    real(wp),intent(in) :: restr0(:),restk(:)
    io = gffcu_optimize(int(id,c_int),int(nall,c_int),xyz,energy,gnorm,iter,state, &
    &                   ethr,gthr,maxdispl,int(maxcycle,c_int),int(size(restk),c_int),restat,restr0,restk)
  end subroutine gfnff_gpu_optimize

#ifdef WITH_GFNFF
!========================================================================================!
  function gfnff_gpu_register(nat,at,dat) result(id)
!******************************************************************
!* hand the topology and parameters in dat to the GPU backend.
!* Returns -1 if there is no GPU or if the setup needs a feature
!* which only the CPU code has (periodic cells, other GFN-FF
!* versions, salt or Still-type solvation).
!******************************************************************
    integer,intent(in) :: nat
    integer,intent(in),target :: at(nat)
    type(gfnff_data),intent(in),target :: dat
    integer :: id
    type(gffcu_input) :: in
    real(wp),target :: s(nscal)
    integer,allocatable,target :: alist(:,:),tlist(:,:),b3(:,:),st(:,:),ab(:,:),hl(:,:),xl(:,:),bl(:,:)
    integer,allocatable,target :: bah(:,:),bb(:,:,:),bn(:),nrhb(:),nb(:,:),bp(:,:),frag(:)
    real(wp),allocatable,target :: rab0(:),rabdcn(:,:),vb(:,:),va(:,:),vt(:,:),anb(:,:),r42(:)
    real(wp),allocatable :: cn0(:),dcn0(:,:,:),grab(:,:,:)
    integer :: m,nst

    id = -1
    if (gffcu_available() < 1) return
    if (.not. (allocated(dat%topo).and.allocated(dat%param).and.allocated(dat%neigh).and.allocated(dat%cell))) return
    if (dat%cell%npbc /= 0.or.dat%neigh%numctr /= 1) return
    if (dat%version == gffVersion%harmonic2020.or.dat%version == gffVersion%mcgfnff2023) return
    if (dat%topo%nfrag < 1.or.nat < 2) return
    if (allocated(dat%solvation)) then
      if (dat%solvation%kernel /= gbKernel%p16.or.dat%solvation%lsalt) return
    end if

    associate (p => dat%param,t => dat%topo,ng => dat%neigh)
      s = 0.0_wp
      s(1:24) = [p%repscaln,p%repscalb,p%atcuta,p%atcutt,p%hbacut,p%hbscut,p%xbacut,p%xbscut,p%hbalp, &
      &          p%hblongcut,p%hblongcut_xb,p%hbst,p%hbsf,p%xbst,p%xbsf,p%xhaci_globabh,p%xhaci_coh, &
      &          p%hbabmix,p%hbnbcut,p%tors_hb,p%bend_hb,p%vbond_scale,p%cnmax,p%dispscale]
      call gfnff_thresholds(dat%accuracy,s(25),s(26),s(27),s(28),s(29))

      in%n = nat; in%nfrag = t%nfrag; in%nbond = ng%nbond; in%nangl = t%nangl; in%ntors = t%ntors
      in%nbatm = t%nbatm; in%nab = t%nathbAB; in%nhh = t%nathbH; in%nxb = t%natxbAB
      in%numnb = ng%numnb; in%nbondhb = 0; in%bmax = 1; in%solv = 0; in%nang = 0; in%abi = abi
      in%maxref = size(t%dispm%cn,1); in%maxelem = size(p%rcov); in%c6elem = size(t%dispm%c6,3)
      in%scal = c_loc(s)

      in%at = c_loc(at)
      frag = t%fraglist(1:nat); in%frag = c_loc(frag)
      in%qfrag = c_loc(t%qfrag); in%chi = c_loc(t%chieeq); in%gam = c_loc(t%gameeq)
      in%alp2 = c_loc(t%alpeeq); in%qa = c_loc(t%qa); in%cnf = c_loc(p%cnf)
      anb = t%alphanb(1:nat,1:nat,1); in%alphanb = c_loc(anb)
      bp = ng%bpair(1:nat,1:nat,1); in%bpair = c_loc(bp)
      in%zeta = c_loc(t%zetac6); in%d3r0 = c_loc(p%d3r0)
      r42 = sqrtZr4r2; in%r4r2 = c_loc(r42)
      in%rcov = c_loc(p%rcov); in%rad = c_loc(p%rad); in%repa = c_loc(p%repa); in%repz = c_loc(p%repz)
      in%zb3 = c_loc(p%zb3atm); in%xbaci = c_loc(p%xbaci); in%hbbas = c_loc(t%hbbas); in%hbaci = c_loc(t%hbaci)

      !> bonds. The reference bond length is linear in both CN, so evaluating it
      !> at CN = 0 yields the constant and the two slopes
      m = max(1,ng%nbond)
      allocate (bl(3,m),vb(3,m),rab0(m),rabdcn(2,m),nrhb(m))
      bl = 0; vb = 0.0_wp; rab0 = 0.0_wp; rabdcn = 0.0_wp; nrhb = 0
      if (ng%nbond > 0) then
        bl(:,:) = ng%blist(1:3,1:ng%nbond); vb(:,:) = ng%vbond(1:3,1:ng%nbond); nrhb(:) = ng%nr_hb(1:ng%nbond)
        allocate (cn0(nat),dcn0(3,nat,nat),grab(3,nat,ng%nbond),source=0.0_wp)
        rab0(:) = vb(1,:)
        call gfnffdrab(nat,at,cn0,dcn0,ng%nbond,bl,rab0,grab,rabdcn)
        deallocate (cn0,dcn0,grab)
      end if
      in%blist = c_loc(bl); in%vbond = c_loc(vb); in%rab0 = c_loc(rab0); in%rabdcn = c_loc(rabdcn); in%nrhb = c_loc(nrhb)
      if (any(nrhb > 0)) then
        in%nbondhb = t%bond_hb_nr; in%bmax = size(t%bond_hb_B,2)
        bah = t%bond_hb_AH(1:4,1:t%bond_hb_nr); bb = t%bond_hb_B(1:2,:,1:t%bond_hb_nr); bn = t%bond_hb_Bn(1:t%bond_hb_nr)
      else
        allocate (bah(4,1),bb(2,1,1),bn(1),source=0)
      end if
      in%bhbAH = c_loc(bah); in%bhbB = c_loc(bb); in%bhbBn = c_loc(bn)

      call icopy(alist,t%alist,5,t%nangl); in%alist = c_loc(alist)
      call icopy(tlist,t%tlist,8,t%ntors); in%tlist = c_loc(tlist)
      call icopy(b3,t%b3list,5,t%nbatm); in%b3list = c_loc(b3)
      call rcopy(va,t%vangl,2,t%nangl); in%vangl = c_loc(va)
      call rcopy(vt,t%vtors,2,t%ntors); in%vtors = c_loc(vt)
      nst = 0
      if (allocated(t%sTorsl)) nst = size(t%sTorsl,2)
      in%nstors = nst
      call icopy(st,t%sTorsl,6,nst); in%stors = c_loc(st)
      !> The gfnff library calls sTors_eg(m,...) instead of sTors_eg(i,...), i.e. it
      !> evaluates the LAST alkyne rotor nst times. The GPU has to give the energy of
      !> the CPU code, so do the same until this is fixed in the library.
      do m = 1,nst-1
        st(:,m) = st(:,nst)
      end do
      call icopy(ab,t%hbatABl,2,t%nathbAB); in%ablist = c_loc(ab)
      call icopy(hl,t%hbatHl,1,t%nathbH,2); in%hlist = c_loc(hl)
      call icopy(xl,t%xbatABl,5,t%natxbAB); in%xblist = c_loc(xl)
      nb = ng%nb(:,1:nat,1); in%nb = c_loc(nb)
      in%nref = c_loc(t%dispm%nref); in%cnref = c_loc(t%dispm%cn); in%c6 = c_loc(t%dispm%c6)

      in%vdwr = c_null_ptr; in%rho = c_null_ptr; in%svdw = c_null_ptr; in%vdwsa = c_null_ptr; in%wrp = c_null_ptr
      in%gamsasa = c_null_ptr; in%hbmag = c_null_ptr; in%anggrid = c_null_ptr; in%angwt = c_null_ptr
      if (allocated(dat%solvation)) then
        associate (v => dat%solvation)
          s(30:33) = [v%keps,v%alpbet,v%lrcut,v%bornScale]
          in%solv = 1; in%nang = size(v%angGrid,2)
          in%vdwr = c_loc(v%vdwr); in%rho = c_loc(v%rho); in%svdw = c_loc(v%svdw); in%vdwsa = c_loc(v%vdwsa)
          in%wrp = c_loc(v%wrp); in%gamsasa = c_loc(v%gamsasa); in%hbmag = c_loc(v%hbmag)
          in%anggrid = c_loc(v%angGrid); in%angwt = c_loc(v%angWeight)
        end associate
      end if
    end associate

    id = gffcu_register(in)
    if (id < 1) id = -1
  contains
    subroutine icopy(to,from,k,n,lead)
      integer,allocatable,intent(inout) :: to(:,:)
      integer,allocatable,intent(in) :: from(:,:)
      integer,intent(in) :: k,n
      integer,intent(in),optional :: lead !> leading dimension of the copy, if not k
      integer :: l
      l = k
      if (present(lead)) l = lead
      allocate (to(l,max(1,n)),source=0)
      if (n > 0) to(1:k,1:n) = from(1:k,1:n)
    end subroutine icopy
    subroutine rcopy(to,from,k,n)
      real(wp),allocatable,intent(inout) :: to(:,:)
      real(wp),allocatable,intent(in) :: from(:,:)
      integer,intent(in) :: k,n
      allocate (to(k,max(1,n)),source=0.0_wp)
      if (n > 0) to(1:k,1:n) = from(1:k,1:n)
    end subroutine rcopy
  end function gfnff_gpu_register

!========================================================================================!
  subroutine gfnff_gpu_sp(id,nat,xyz,dat,energy,gradient,io)
!******************************************************************
!* singlepoint of one structure; calls from different threads are
!* merged into one batch. Fills dat%res and the charges like the
!* CPU code. io /= 0: nothing was changed, use the CPU code.
!******************************************************************
    integer,intent(in) :: id,nat
    real(wp),intent(in) :: xyz(3,nat)
    type(gfnff_data),intent(inout) :: dat
    real(wp),intent(inout) :: energy,gradient(3,nat)
    integer,intent(out) :: io
    real(wp) :: e(ne),etot
    real(wp),allocatable :: g(:,:),q(:)
    allocate (g(3,nat),q(nat))
    io = gffcu_engrad1(int(id,c_int),xyz,e,g,q)
    if (io /= 0) return
    if (.not.allocated(dat%res)) allocate (dat%res)
    if (.not.allocated(dat%nlist)) allocate (dat%nlist)
    call total(e,dat,etot)
    energy = etot
    gradient = g
    associate (r => dat%res)
      r%e_total = etot; r%gnorm = norm2(g)
      r%e_rep = e(1); r%e_es = e(2); r%e_disp = e(3); r%e_bond = e(4); r%e_angl = e(5); r%e_tors = e(6)
      r%e_hb = e(7); r%e_xb = e(8); r%e_batm = e(9); r%e_ext = 0.0_wp
      r%g_born = e(10); r%g_sasa = e(11); r%g_hb = e(12); r%g_shift = 0.0_wp
      if (allocated(dat%solvation)) r%g_shift = dat%solvation%gshift
      r%g_solv = r%g_born+r%g_sasa+r%g_hb+r%g_shift
      r%dipole = matmul(xyz,q)
    end associate
    if (allocated(dat%nlist%q)) then
      if (size(dat%nlist%q) /= nat) deallocate (dat%nlist%q)
    end if
    if (.not.allocated(dat%nlist%q)) allocate (dat%nlist%q(nat))
    dat%nlist%q(:) = q
  end subroutine gfnff_gpu_sp

  subroutine gfnff_gpu_batch(id,nat,nall,xyz,dat,energy,gradient,stat)
!******************************************************************
!* energies and gradients of nall structures.
!* stat(i) /= 0: structure i has to be done by the CPU code
!******************************************************************
    integer,intent(in) :: id,nat,nall
    real(wp),intent(in) :: xyz(3,nat,nall)
    type(gfnff_data),intent(in) :: dat
    real(wp),intent(out) :: energy(nall),gradient(3,nat,nall)
    integer,intent(out) :: stat(nall)
    real(wp),allocatable :: e(:,:),q(:,:)
    integer :: i
    allocate (e(ne,nall),q(nat,nall))
    if (gffcu_engrad(int(id,c_int),int(nall,c_int),xyz,e,gradient,q,stat) /= 0) stat = 1
    do i = 1,nall
      if (stat(i) == 0) call total(e(:,i),dat,energy(i))
    end do
  end subroutine gfnff_gpu_batch

  subroutine total(e,dat,etot)
    real(wp),intent(in) :: e(ne)
    type(gfnff_data),intent(in) :: dat
    real(wp),intent(out) :: etot
    etot = sum(e)
    if (allocated(dat%solvation)) etot = etot+dat%solvation%gshift
  end subroutine total
#endif
!========================================================================================!
end module gfnff_gpu
