!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2026 Philipp Pracht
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
!
! You should have received a copy of the GNU Lesser General Public License
! along with crest.  If not, see <https://www.gnu.org/licenses/>.
!================================================================================!



! ══════════════════════════════════════════════════════════════════════════════
!
! NOTE: While there are the two types "ensemble" and "mollist", the best way 
!       to handle a list of structures is as "type(coord),allocatable :: structures(:)"
!       which is mapped in the rdensemble_coord_type routine to rdensemble.
!       Both of the other types wrap that, but it would be better to not use them.
!
! ──────────────────────────────────────────────────────────────────────────────

module molecule_type_ensemble
  use iso_c_binding
  use iso_fortran_env,only:int64
!$ use omp_lib,only:omp_in_parallel
  use molecule_parameters
  use molecule_io
  use molecule_type
  use molecule_type_components
  implicit none

! ══════════════════════════════════════════════════════════════════════════════
!>--- private module variables and parameters
  private

  public :: rdensembleparam   !-- read Nat and Nall for a XYZ trajectory
  public :: rdensemble        !-- read a XYZ trajectory
  interface rdensemble
    module procedure rdensemble_conf1
    module procedure rdensemble_conf2
    module procedure rdensemble_conf3

    module procedure rdensemble_mixed2

    module procedure rdensemble_coord_type
  end interface rdensemble

  public :: wrensemble
  interface wrensemble
    module procedure wrensemble_conf
    module procedure wrensemble_conf_energy
    module procedure wrensemble_conf_energy_comment

    module procedure wrensemble_coord_name
    module procedure wrensemble_coord_channel
  end interface wrensemble

  public :: ensemble
  public :: mollist
  public :: append_ensemble

!>-- the ensemble file seen last by rdensembleparam
  type :: readbuffer
    character(len=:),allocatable :: name,buf
    integer(int64),allocatable :: first(:)
    real(wp),allocatable :: xyz(:,:,:)
  end type readbuffer
  type(readbuffer),save :: lastread

! ──────────────────────────────────────────────────────────────────────────────
  !> ensemble class. contains all structures of an ensemble
  !> by convention coordinates are in Angström for an ensemble!
  type :: ensemble

    logical :: mixed = .false.   !> if all molecules were the same == .false.

    !> data
    integer :: nat = 0              !> (max) number of total atoms
    integer :: nall = 0             !> number of structures

    !> if all structures were the same molecule these are filled
    !> mixed==.false.
    integer,allocatable  :: at(:)      !> atom types as integer, dimension will be at(nat)
    real(wp),allocatable :: xyz(:,:,:) !> coordinates, dimension will be xyz(3,nat,nall)
    real(wp),allocatable :: er(:)      !> energy of each structure, dimension will be eread(nall)

    !> otherwise this is filled
    !> mixed == .true.
    type(coord),allocatable :: structures(:)

    real(wp)            :: g         !gibbs free energy
    real(wp)            :: s         !entropy
    real(wp),allocatable :: gt(:)    !gibbs free energy of each member
    real(wp),allocatable :: ht(:)    !enthalpy of each member
    real(wp),allocatable :: svib(:)  !vibrational entropy of each member
    real(wp),allocatable :: srot(:)  !rotational entropy of each member
    real(wp),allocatable :: stra(:)  !translational entropy of each member

  contains
    procedure :: deallocate => deallocate_ensembletype !clear memory space
    procedure :: open => openensemble !read an ensemble file
    procedure :: write => write_ensemble !write to file
    procedure :: get_mol => ensemble_get_mol !extract the i-th mol from ensemble type
  end type ensemble

!==========================================================================================!
  type :: mollist
    integer :: nall = 0
    type(coord),allocatable :: structure(:)
  end type mollist

! ══════════════════════════════════════════════════════════════════════════════
contains  !> MODULE PROCEDURES START HERE
! ══════════════════════════════════════════════════════════════════════════════
!  1. ROUTINES FOR READING ENTIRE ENSEMBLES (OR TRAJECTORIES)
! ──────────────────────────────────────────────────────────────────────────────

!==================================================================!
! subroutine rdensembleparam
! read a ensemble file and get some information from
! it:
! On Input: fname - name of the file, should be in
!                   the Xmol (*.xyz) format.
!
! On Output: nat  - number of atoms
!                   (if different sized structures are present,
!                    nat is the largest)
!            nall - number of structures
!            conform - (optional) do all structures
!                      have the same number of atoms?
!=================================================================!
  subroutine rdensembleparam(fname,nat,nall,conform)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(out) :: nat
    integer,intent(out) :: nall
    logical,intent(out),optional :: conform
    logical :: conformdum
    integer :: dum,iosum
    integer :: natref
    real(wp) :: x,y,z,xyz(3)
    integer :: i,j,k,ich,io
    logical :: ex
    character(len=10) :: str
    character(len=128) :: line
    conformdum = .true.
    nat = 0
    nall = 0
    natref = 0
    inquire (file=fname,exist=ex)
    if (.not.ex) return
    if (quickparam(fname,nat,nall,conformdum)) then
      if (present(conform)) conform = conformdum
      return
    end if
    conformdum = .true.
    nat = 0
    nall = 0
    open (newunit=ich,file=fname)
    do
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      if (io > 0) cycle
      if (nat == 0) natref = dum
      read (ich,*,iostat=io)
      if (io < 0) exit
      iosum = 0
      do i = 1,dum
        read (ich,'(a)',iostat=io) line
        if (io < 0) exit
        if (quickline(line,str,xyz)) cycle
        backspace (ich)
        read (ich,*,iostat=io) str,x,y,z
        if (io < 0) exit
        iosum = iosum+io
      end do
      if (iosum > 0) cycle
      nat = max(dum,nat)
      if (dum .ne. natref) conformdum = .false.
      nall = nall+1
    end do
    close (ich)
    if (present(conform)) conform = conformdum
    return
  end subroutine rdensembleparam

!==================================================================!
! subroutine rdensemble_conf1
! read a conformer ensemble/a MD trajectory, i.e.,
! all structures have the same number and order of atoms.
! version 1 also reads the energy
!=================================================================!
  subroutine rdensemble_conf1(fname,nat,nall,at,xyz,eread)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(inout) :: nat
    integer,intent(inout) :: nall
    integer,intent(inout),allocatable :: at(:)
    real(wp),intent(inout),allocatable :: xyz(:,:,:)
    real(wp),intent(inout),allocatable :: eread(:)
    integer :: i,j,k,ich,io
    logical :: ex
    integer :: dum
    character(len=512) :: line
    character(len=6) :: sym
    character(len=512),allocatable :: comments(:)
    if (.not.allocated(xyz).or..not.allocated(at)) then
      call rdensembleparam(fname,nat,nall)
    end if
    if (.not.allocated(xyz)) allocate (xyz(3,nat,nall))
    if (.not.allocated(at)) allocate (at(nat))
    if (.not.allocated(eread)) allocate (eread(nall))

    allocate (comments(nall))
    if (quickensemble(fname,nat,nall,at,xyz,comments)) then
!$omp parallel do
      do i = 1,nall
        eread(i) = grepenergy(comments(i))
      end do
!$omp end parallel do
      return
    end if
    eread = 0.0_wp
    xyz = 0.0_wp
    open (newunit=ich,file=fname)
    do i = 1,nall
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      if (io > 0) cycle
      if (dum .ne. nat) then
        call ensemble_strucskip(ich,nat,io)
        if (io < 0) exit
      end if
      read (ich,'(a)',iostat=io) line
      if (io < 0) exit
      eread(i) = grepenergy(line)
      do j = 1,dum
        read (ich,'(a)',iostat=io) line
        if (io < 0) exit
        call coordline(line,sym,xyz(1:3,j,i),io)
        if (io .ne. 0) then
          backspace (ich)
          exit
        end if
        at(j) = e2i(sym)
      end do
    end do
    close (ich)

    if (io < 0) then
      error stop 'error while reading ensemble file.'
    end if

    return
  end subroutine rdensemble_conf1

!==================================================================!
! subroutine rdensemble_conf2
! read a conformer ensemble/a MD trajectory, i.e.,
! all structures have the same number and order of atoms.
! version 2 does not read the energy
!=================================================================!
  subroutine rdensemble_conf2(fname,nat,nall,at,xyz)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(inout) :: nat
    integer,intent(inout) :: nall
    integer,intent(inout),allocatable :: at(:)
    real(wp),intent(inout),allocatable :: xyz(:,:,:)
    integer :: i,j,k,ich,io
    logical :: ex
    integer :: dum,nallnew
    character(len=512) :: line
    character(len=6) :: sym
    if (.not.allocated(xyz).or..not.allocated(at)) then
      call rdensembleparam(fname,nat,nall)
    end if
    if (.not.allocated(xyz)) allocate (xyz(3,nat,nall))
    if (.not.allocated(at)) allocate (at(nat))
    if (quickensemble(fname,nat,nall,at,xyz)) return
    io = 0
    xyz = 0.0_wp
    open (newunit=ich,file=fname)
    do i = 1,nall
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      if (io > 0) cycle
      if (dum .ne. nat) then
        call ensemble_strucskip(ich,nat,io)
        if (io < 0) exit
      end if
      read (ich,'(a)',iostat=io) line
      if (io < 0) exit
      do j = 1,dum
        read (ich,'(a)',iostat=io) line
        if (io < 0) exit
        call coordline(line,sym,xyz(1:3,j,i),io)
        if (io .ne. 0) then
          backspace (ich)
          exit
        end if
        at(j) = e2i(sym)
      end do
    end do
    close (ich)

    if (io < 0) then
      error stop 'error while reading ensemble file.'
    end if

    return
  end subroutine rdensemble_conf2

!==================================================================!
! subroutine rdensemble_conf3
! read a conformer ensemble/a MD trajectory, i.e.,
! all structures have the same number and order of atoms.
! version 3 saves the comment line for each structure
!=================================================================!
  subroutine rdensemble_conf3(fname,nat,nall,at,xyz,comments)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(inout) :: nat
    integer,intent(inout) :: nall
    integer :: at(nat)
    integer,allocatable :: atdum(:)
    real(wp) :: xyz(3,nat,nall)
    character(len=*) :: comments(nall)
    integer :: i,j,k,ich,io
    logical :: ex
    integer :: dum,nallnew
    character(len=512) :: line
    character(len=6) :: sym
    character(len=512),allocatable :: lines(:)
    allocate (lines(nall),atdum(nat))
    if (quickensemble(fname,nat,nall,atdum,xyz,lines)) then
      at(:) = atdum(:)
      do i = 1,nall
        comments(i) = trim(lines(i))
      end do
      return
    end if
    deallocate (lines,atdum)
    io = 0
    xyz = 0.0_wp
    k = 0
    open (newunit=ich,file=fname)
    do i = 1,nall
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      if (io > 0) cycle
      if (dum .ne. nat) then
        call ensemble_strucskip(ich,nat,io)
        if (io < 0) exit
      end if
      read (ich,'(a)',iostat=io) line
      if (io < 0) exit
      comments(i) = trim(line)
      do j = 1,dum
        k = k+1
        read (ich,'(a)',iostat=io) line
        if (io < 0) exit
        call coordline(line,sym,xyz(1:3,j,i),io)
        if (io .ne. 0) then
          backspace (ich)
          exit
        end if
        at(j) = e2i(sym)
      end do
    end do
    close (ich)

    if (io < 0) then
      error stop 'error while reading ensemble file.'
    end if

    return
  end subroutine rdensemble_conf3

  subroutine ensemble_strucskip(ich,nat,io)
    implicit none
    integer,intent(in) :: ich
    integer,intent(in) :: nat
    integer,intent(out) :: io
    integer :: io2,dum,k
    io = 0
    dum = 0
    k = 0
    do while (dum .ne. nat)
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      k = k+1
      if (io > 0) cycle
    end do
  end subroutine ensemble_strucskip

!==================================================================!
! subroutine rdensemble_mixed2
! read an ensemble of mixed strcutres, i.e., all stuctures
! can have a diferent number and order of atoms.
! version 2 does not read energies
!=================================================================!
  subroutine rdensemble_mixed2(fname,natmax,nall,nats,ats,xyz,comments)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: natmax
    integer,intent(in) :: nall
    integer  :: nats(nall)
    integer  :: ats(natmax,nall)
    real(wp) :: xyz(3,natmax,nall)
    character(len=*) :: comments(nall)
    integer :: i,j,k,ich,io
    logical :: ex
    integer :: dum
    character(len=512) :: line
    character(len=6) :: sym
    integer,allocatable :: atdum(:)
    !> all structures of the same size: read with all threads
    allocate (atdum(natmax))
    if (quickensemble(fname,natmax,nall,atdum,xyz,comments,ats)) then
      nats(:) = natmax
      return
    end if
    open (newunit=ich,file=fname)
    do i = 1,nall
      read (ich,*,iostat=io) dum
      if (io < 0) exit
      if (io > 0) cycle
      nats(i) = dum
      read (ich,'(a)',iostat=io) line
      if (io < 0) exit
      comments(i) = trim(line)
      do j = 1,dum
        read (ich,'(a)',iostat=io) line
        if (io < 0) exit
        call coordline(line,sym,xyz(1:3,j,i),io)
        if (io < 0) exit
        ats(j,i) = e2i(sym)
      end do
    end do
    close (ich)

    if (io < 0) then
      error stop 'error while reading ensemble file.'
    end if

    return
  end subroutine rdensemble_mixed2

! ══════════════════════════════════════════════════════════════════════════════
!> most important routine in this module: read into a list of coord objects!
! ══════════════════════════════════════════════════════════════════════════════
  subroutine rdensemble_coord_type(fname,nall,structures)
!**********************************************************
!* subroutine rdensemble_coord_type                       *
!* A variant of the rdensemble routine that automatically *
!* produces an array of coord containers                  *
!**********************************************************
    implicit none
    character(len=*),intent(in) :: fname !> name of the ensemble file
    integer,intent(out) :: nall  !> number of structures in ensemble
    type(coord),intent(out),allocatable :: structures(:)

    real(wp),allocatable :: xyz(:,:,:)
    integer :: nat
    integer,allocatable :: nats(:)
    integer,allocatable :: at(:)
    integer,allocatable :: ats(:,:)
    real(wp),allocatable :: eread(:)
    character(len=512),allocatable :: comments(:)
    integer :: i,j,k,ich,io,nat_i,iunit,ii
    logical :: ex,multiple_sizes,is_extxyz,success

    type(extxyz_signatures) :: ext_sigs
    type(extxyz_properties) :: ext_props
    real(wp),allocatable :: exyz(:,:),egrd(:,:),lat(:,:)
    integer,allocatable :: eat(:)
    real(wp) :: energy
    character(len=32) :: eu,fu

    is_extxyz = has_properties(fname)

    call rdensembleparam(fname,nat,nall,multiple_sizes)

    !>--- multiple sizes possible
    allocate (structures(nall))

    if (is_extxyz) then
      !>-- extended xyz case
      open (newunit=iunit,file=trim(fname))
      do ii = 1,nall
        call read_extxyz_frame(iunit,ext_sigs,ext_props,nat,energy,lat,success, &
        &                      energy_units=eu,forces_units=fu)
        if (success) then
          select case (trim(eu))
          case ('hartree','ha','au')
            ! energy already in Hartree, no conversion needed
          case default  !> 'ev' and anything unrecognised
            energy = energy/autoeV
          end select
          call get_at_from_ext(ext_props,eat)
          call get_xyz_from_ext(ext_props,exyz)
          call get_grad_from_ext(ext_props,egrd,forces_units=fu)
          if (allocated(eat)) call move_alloc(eat,structures(ii)%at)
          if(allocated(exyz)) call move_alloc(exyz,structures(ii)%xyz)
          if (allocated(lat)) call move_alloc(lat,structures(ii)%lat)
          if (allocated(egrd)) call move_alloc(egrd,structures(ii)%gradient)
          structures(ii)%energy = energy
          structures(ii)%wrextxyz = .true.
          structures(ii)%nat = nat
        end if
      end do
      close (iunit)
    else
      !>-- regular xyz case
      allocate (xyz(3,nat,nall),ats(nat,nall),nats(nall),eread(nall))
      allocate (comments(nall))
      call rdensemble_mixed2(fname,nat,nall,nats,ats,xyz,comments)
      !>>>>>>>>>>>>>>>>>>>>>><<<<<<<<<<<<<<<<<<<<<<<!
      !>--- Important: coord types must be in Bohrs
      xyz = xyz/bohr
      !>>>>>>>>>>>>>>>>>>>>>><<<<<<<<<<<<<<<<<<<<<<<!
!$omp parallel do default(shared) private(i,nat_i) schedule(static)
      do i = 1,nall
        nat_i = nats(i)
        structures(i)%nat = nats(i)
        allocate (structures(i)%at(nat_i))
        structures(i)%at(:) = ats(1:nat_i,i)
        allocate (structures(i)%xyz(3,nat_i))
        structures(i)%xyz(:,:) = xyz(1:3,1:nat_i,i)
        eread(i) = grepenergy(comments(i))
        structures(i)%energy = eread(i)
        structures(i)%comment = trim(comments(i))
      end do
!$omp end parallel do
      deallocate (comments,eread,nats,ats,xyz)
    end if
  end subroutine rdensemble_coord_type

!=================================================================!
! subroutine wrensemble_conf
! write a ensemble file/a trajectory from memory.
!=================================================================!
  subroutine wrensemble_conf(fname,nat,nall,at,xyz)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: nat
    integer,intent(in) :: nall
    integer :: at(nat)
    real(wp) :: xyz(3,nat,nall)
    integer :: i,j,k,ich,io
    logical :: ex
    call unlink_file(fname)
    open (newunit=ich,file=fname,status='replace')
    do i = 1,nall
      call wrxyz(ich,nat,at,xyz(:,:,i))
    end do
    close (ich)
    return
  end subroutine wrensemble_conf

!=================================================================!
! subroutine wrensemble_conf_energy
! write a ensemble file/a trajectory from memory.
!=================================================================!
  subroutine wrensemble_conf_energy(fname,nat,nall,at,xyz,er)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: nat
    integer,intent(in) :: nall
    integer :: at(nat)
    real(wp) :: xyz(3,nat,nall)
    real(wp) :: er(nall)
    integer :: i,j,k,ich,io
    logical :: ex
    integer,parameter :: nblock = 256
    character(len=30) :: etmp
    character(len=37),allocatable :: comm(:)
    character(len=:),allocatable :: text(:)

    call unlink_file(fname)
    open (newunit=ich,file=fname,status='replace')
    !> format in blocks of structures with all threads,
    !> comment line as written by wrxyz_channel_energy
    allocate (comm(min(nall,nblock)))
    allocate (character(len=65*nat-1) :: text(min(nall,nblock)))
    do k = 1,nall,nblock
!$omp parallel do default(shared) private(i,etmp)
      do i = k,min(nall,k+nblock-1)
        etmp = f2010(er(i))
        comm(i-k+1) = 'energy='//adjustl(etmp)
        text(i-k+1) = xyztext(nat,at,xyz(:,:,i))
      end do
!$omp end parallel do
      do i = k,min(nall,k+nblock-1)
        write (ich,'(2x,i0,a,2x,a,a,a)') nat,new_line('a'),comm(i-k+1),new_line('a'),text(i-k+1)
      end do
    end do
    close (ich)

    return
  end subroutine wrensemble_conf_energy

!=================================================================!
! subroutine wrensemble_conf_energy_comment
! write a ensemble file/a trajectory from memory.
!=================================================================!
  subroutine wrensemble_conf_energy_comment(fname,nat,nall,at,xyz,er,comments)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: nat
    integer,intent(in) :: nall
    integer :: at(nat)
    real(wp) :: xyz(3,nat,nall)
    real(wp) :: er(nall)
    character(len=*) :: comments(nall)
    character(len=512) :: line
    integer :: i,j,k,ich,io
    logical :: ex

    call unlink_file(fname)
    open (newunit=ich,file=fname,status='replace')
    do i = 1,nall
      write (line,'(2x,f18.8,2x,a)') er(i),trim(comments(i))
      call wrxyz(ich,nat,at,xyz(:,:,i),trim(line))
    end do
    close (ich)

    return
  end subroutine wrensemble_conf_energy_comment

!==================================================================!
! subroutine write_ensemble
! wrapper to write an ensemble from the "ensemble" class
!==================================================================!
  subroutine write_ensemble(self,fname)
    implicit none
    class(ensemble) :: self
    character(len=*),intent(in) :: fname
    if (.not.self%mixed) then
      call wrensemble_conf_energy(fname,self%nat,self%nall,self%at,self%xyz,self%er)
    else
      self%structures(:)%energy = self%er(:)
      call wrensemble_coord_name(fname,self%nall,self%structures)
    end if
    return
  end subroutine write_ensemble

  subroutine wrensemble_coord_name(fname,nall,structures)
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: nall
    type(coord) :: structures(nall)
    integer :: ich
    call unlink_file(fname)
    open (newunit=ich,file=fname,status='replace')
    call wrensemble_coord_channel(ich,nall,structures)
    close (ich)
    return
  end subroutine wrensemble_coord_name

  subroutine wrensemble_coord_channel(ich,nall,structures)
!*****************************************************************
!* Same order as calling %append() for each structure. Plain xyz structures are formatted with all threads, extended
!* xyz ones are left to the extxyz writer.
!*****************************************************************
    implicit none
    integer,intent(in) :: ich
    integer,intent(in) :: nall
    type(coord) :: structures(nall)
    type :: textblock
      character(len=:),allocatable :: s
    end type textblock
    integer,parameter :: nblock = 256
    type(textblock),allocatable :: text(:)
    integer :: i,k
    allocate (text(min(nall,nblock)))
    do k = 1,nall,nblock
!$omp parallel do default(shared) private(i)
      do i = k,min(nall,k+nblock-1)
        if (.not.structures(i)%use_extxyz()) call frametext(structures(i),text(i-k+1)%s)
      end do
!$omp end parallel do
      do i = k,min(nall,k+nblock-1)
        if (structures(i)%use_extxyz()) then
          call structures(i)%append(ich)
        else
          write (ich,'(a)') text(i-k+1)%s
          deallocate (text(i-k+1)%s)
        end if
      end do
    end do
    return
  end subroutine wrensemble_coord_channel

  subroutine frametext(mol,s)
!*****************************************************************
!* one plain xyz frame. The comment starts with the energy as a bare
!* number, as in the ensemble files of all versions before 3.1, which
!* scripts rely on. Not a function:
!* gfortran keeps the length of such results in a variable which
!* the threads of a parallel region share
!*****************************************************************
    implicit none
    type(coord),intent(in) :: mol
    character(len=:),allocatable,intent(out) :: s
    character(len=64) :: atmp
    character(len=32) :: btmp
    character(len=12) :: ntmp
    if (abs(mol%energy) < 1.0e8_wp) then
      btmp = f2010(mol%energy)
    else
      write (btmp,'(f22.10)') mol%energy
    end if
    atmp = '  '//adjustl(btmp)
    write (ntmp,'(i0)') mol%nat
    s = trim(atmp)
    if (allocated(mol%comment)) s = s//' '//trim(mol%comment)
    s = '  '//trim(ntmp)//new_line('a')//trim(s)
    if (mol%nat > 0) s = s//new_line('a')//xyztext(mol%nat,mol%at,mol%xyz*bohr)
  end subroutine frametext

! ──────────────────────────────────────────────────────────────────────────────
!  FAST READING OF ENSEMBLE FILES
! ──────────────────────────────────────────────────────────────────────────────

  logical function has_properties(fname) result(yes)
!*****************************************************************
!* sgrep(fname,'Properties=',casesensitive=.false.) for large files
!*****************************************************************
    implicit none
    character(len=*),intent(in) :: fname
    character(len=:),allocatable :: buf,line
    integer(int64),allocatable :: first(:)
    integer :: nl,l,i,c
    logical :: ex
    yes = .false.
    inquire (file=fname,exist=ex)
    if (.not.ex) return
    call slurp(fname,buf,first,nl)
    if (nl < 1) then
      yes = sgrep(fname,'Properties=',casesensitive=.false.)
      return
    end if
    do l = 1,nl
      if (index(buf(first(l):first(l+1)-2),'=') == 0) cycle
      line = buf(first(l):first(l+1)-2)
      do i = 1,len(line)
        c = iachar(line(i:i))
        if (c >= iachar('A').and.c <= iachar('Z')) line(i:i) = achar(c+32)
      end do
      if (index(line,'properties=') /= 0) then
        yes = .true.
        return
      end if
    end do
  end function has_properties

  logical function quickparam(fname,nat,nall,conform) result(ok)
!***************************************************************
!* rdensembleparam for files in the usual format
!***************************************************************
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(out) :: nat,nall
    logical,intent(out) :: conform
    character(len=:),allocatable :: buf
    character(len=10) :: sym
    real(wp) :: x(3)
    integer(int64),allocatable :: first(:)
    logical,allocatable :: coordinates(:)
    integer,allocatable :: first1(:)
    real(wp),allocatable :: xyz(:,:,:)
    integer :: nl,l,n,natref,nbad
    ok = .false.
    nat = 0
    nall = 0
    natref = 0
    conform = .true.
    call slurp(fname,buf,first,nl)
    if (nl < 1) return
    allocate (coordinates(nl),first1(nl),stat=l)
    if (l /= 0) return
    coordinates = .false.
    first1 = 0
    l = 1
    do while (l <= nl)
      n = headline(buf(first(l):first(l+1)-2))
      if (n < 1.or.l+1+n > nl) return
      if (nall == 0) natref = n
      if (n /= natref) conform = .false.
      coordinates(l+2:l+1+n) = .true.
      nat = max(nat,n)
      nall = nall+1
      first1(l+2:l+1+n) = l
      l = l+2+n
    end do
    nbad = 0
    if (conform) allocate (xyz(3,nat,nall),stat=l)
    if (conform.and.l /= 0) return
!$omp parallel do default(shared) private(l,sym,x,n) reduction(+:nbad)
    do l = 1,nl
      if (.not.coordinates(l)) cycle
      if (.not.quickline(buf(first(l):first(l+1)-2),sym,x)) nbad = nbad+1
      if (conform) xyz(:,l-first1(l)-1,(first1(l)-1)/(nat+2)+1) = x(:)
    end do
!$omp end parallel do
    ok = nbad == 0
    !> as a rule the coordinates are needed next
!$  if (omp_in_parallel()) return
    if (ok.and.conform.and.nl == nall*(nat+2)) then
      lastread%name = fname
      call move_alloc(buf,lastread%buf)
      call move_alloc(first,lastread%first)
      call move_alloc(xyz,lastread%xyz)
    end if
  end function quickparam

  logical function quickensemble(fname,nat,nall,at,xyz,comments,ats) result(ok)
!***************************************************************
!* Read an ensemble in the usual format, structures of the same
!* size without gaps, with all threads.
!* .false.: something is different, use the general routines
!***************************************************************
    implicit none
    character(len=*),intent(in) :: fname
    integer,intent(in) :: nat,nall
    integer,intent(inout) :: at(nat)
    real(wp),intent(inout) :: xyz(3,nat,nall)
    character(len=*),intent(out),optional :: comments(nall)
    integer,intent(inout),optional :: ats(nat,nall) !> elements of every structure
    character(len=:),allocatable :: buf
    character(len=6) :: sym
    integer(int64),allocatable :: first(:)
    integer :: nl,i,j,l,nbad
    real(wp) :: x(3)
    logical :: found,inpar
    ok = .false.
    if (known()) then
      call move_alloc(lastread%buf,buf)
      call move_alloc(lastread%first,first)
!$omp parallel do default(shared) private(i,l)
      do i = 1,nall
        l = (i-1)*(nat+2)+1
        xyz(:,:,i) = lastread%xyz(:,:,i)
        if (present(comments)) comments(i) = buf(first(l+1):min(first(l+2)-2,first(l+1)+511))
      end do
!$omp end parallel do
      do j = 1,nat
        l = (nall-1)*(nat+2)+2+j
        ok = quickline(buf(first(l):first(l+1)-2),sym,x)
        at(j) = e2i(sym)
      end do
      if (present(ats)) then
!$omp parallel do default(shared) private(i,j,l,sym,x,found)
        do i = 1,nall
          do j = 1,nat
            l = (i-1)*(nat+2)+2+j
            found = quickline(buf(first(l):first(l+1)-2),sym,x)
            ats(j,i) = e2i(sym)
          end do
        end do
!$omp end parallel do
      end if
      deallocate (lastread%xyz,lastread%name)
      ok = .true.
      return
    end if
    !> a cache which does not match this file is dropped
    inpar = .false.
!$  inpar = omp_in_parallel()
    if (allocated(lastread%buf).and..not.inpar) then
      deallocate (lastread%buf,lastread%first,lastread%xyz,lastread%name)
    end if
    call slurp(fname,buf,first,nl)
    if (nl < nall*(nat+2)) return
    nbad = 0
!$omp parallel do default(shared) private(i,j,l,sym) reduction(+:nbad)
    do i = 1,nall
      l = (i-1)*(nat+2)+1
      if (headline(buf(first(l):first(l+1)-2)) /= nat) then
        nbad = nbad+1
        cycle
      end if
      if (present(comments)) comments(i) = buf(first(l+1):min(first(l+2)-2,first(l+1)+511))
      do j = 1,nat
        if (.not.quickline(buf(first(l+1+j):first(l+2+j)-2),sym,xyz(:,j,i))) then
          nbad = nbad+1
          cycle
        end if
        if (i == nall) at(j) = e2i(sym)
        if (present(ats)) ats(j,i) = e2i(sym)
      end do
    end do
!$omp end parallel do
    ok = nbad == 0
  contains
    logical function known()
!> has this file just been read by rdensembleparam and not been changed since?
      character(len=:),allocatable :: now
      integer(int64) :: n
      integer :: ich,io
      known = .false.
      !> the cache is shared, it is not used inside parallel regions
!$    if (omp_in_parallel()) return
      if (.not.allocated(lastread%buf)) return
      if (lastread%name /= fname) return
      if (size(lastread%xyz,2) /= nat.or.size(lastread%xyz,3) /= nall) return
      open (newunit=ich,file=fname,access='stream',form='unformatted',status='old',action='read',iostat=io)
      if (io /= 0) return
      inquire (unit=ich,size=n)
      if (n == len(lastread%buf,int64)-1) then
        allocate (character(len=n) :: now,stat=io)
        if (io == 0) read (ich,iostat=io) now
        if (io == 0) known = now == lastread%buf(1:n)
      end if
      close (ich)
    end function known
  end function quickensemble

  subroutine append_ensemble(io,nat,nall,at,xyz,comments)
!***************************************************************
!* appendcoord for many structures (Bohr) with comment lines
!***************************************************************
    implicit none
    integer,intent(in) :: io,nat,nall,at(nat)
    real(wp),intent(in) :: xyz(3,nat,nall)
    character(len=*),intent(in) :: comments(nall)
    integer,parameter :: nblock = 256
    character(len=:),allocatable :: text(:)
    integer :: i,k
    allocate (character(len=65*nat-1) :: text(min(nall,nblock)))
    do k = 1,nall,nblock
!$omp parallel do default(shared) private(i)
      do i = k,min(nall,k+nblock-1)
        text(i-k+1) = xyztext(nat,at,xyz(:,:,i)*bohr)
      end do
!$omp end parallel do
      do i = k,min(nall,k+nblock-1)
        write (io,'(2x,i0,a,a,a,a)') nat,new_line('a'),trim(comments(i)),new_line('a'),text(i-k+1)
      end do
    end do
  end subroutine append_ensemble

!==================================================================!
! subroutine deallocate_ensembletype
! is used to clear memory for the ensemble type
!==================================================================!
  subroutine deallocate_ensembletype(self)
    implicit none
    class(ensemble) :: self

    self%mixed = .false.
    self%nat = 0
    self%nall = 0
    if (allocated(self%at)) deallocate (self%at)
    if (allocated(self%xyz)) deallocate (self%xyz)
    if (allocated(self%er)) deallocate (self%er)

    if (allocated(self%structures)) deallocate (self%structures)

    if (allocated(self%gt)) deallocate (self%gt)
    if (allocated(self%ht)) deallocate (self%ht)
    if (allocated(self%svib)) deallocate (self%svib)
    if (allocated(self%srot)) deallocate (self%srot)
    if (allocated(self%stra)) deallocate (self%stra)
    return
  end subroutine deallocate_ensembletype

!==================================================================!
! subroutine openensemble
! is the open procedure for the "ensemble" class.
! a ensemble (trajectory) fname is read into a new ensemble object
!==================================================================!
  subroutine openensemble(self,fname)
    implicit none
    class(ensemble) :: self
    character(len=*),intent(in) :: fname
    integer :: nat
    integer,allocatable :: at(:)
    real(wp),allocatable :: xyz(:,:,:)
    real(wp),allocatable :: eread(:)
    integer :: nall
    integer :: i,j,k,ich,io
    logical :: ex,conform
    type(coord),allocatable :: structures(:)

    inquire (file=fname,exist=ex)
    if (.not.ex) then
      error stop 'ensemble file does not exist.'
    end if

    !> we check if all the structures in the file
    !> are actually the same length (nat), if not we need to
    !> take care of this and read into self%structures instead
    call rdensembleparam(fname,nat,nall,conform)
    self%mixed = .not.conform

    if (conform) then
      if (nat > 0.and.nall > 0) then
        call self%deallocate()
        allocate (at(nat),xyz(3,nat,nall),eread(nall))
        call rdensemble(fname,nat,nall,at,xyz,eread)

        self%nat = nat
        self%nall = nall
        call move_alloc(at,self%at)
        call move_alloc(xyz,self%xyz)
        call move_alloc(eread,self%er)
      else
        error stop 'format error while reading ensemble file.'
      end if
    else
      call rdensemble_coord_type(fname,self%nall,self%structures)
      allocate (self%er(nall),source=0.0_wp)
      self%er(:) = self%structures(:)%energy
    end if

    return
  end subroutine openensemble

  subroutine ensemble_get_mol(self,i,mol)
    class(ensemble) :: self
    integer,intent(in) :: i
    class(coord),intent(inout) :: mol
    integer :: n
    logical :: reinitialize
    if (i > self%nall) error stop 'can´t get molecule from ensemble. i>nall'
    if (i < 1) error stop 'can´t get molecule from ensemble. i<1'
    if (.not.self%mixed) then
      n = self%nat
      reinitialize = .not. (mol%nat == n)
      if (reinitialize) then
        mol%nat = n
        if (allocated(mol%at)) deallocate (mol%at)
        allocate (mol%at(n),source=0)
        if (allocated(mol%xyz)) deallocate (mol%xyz)
        allocate (mol%xyz(3,n),source=0.0_wp)
      end if
      mol%energy = self%er(i)
      mol%at(:) = self%at(:)
      !> Important, ens is in Angström, mol is in Bohrs
      mol%xyz(1:3,1:n) = self%xyz(1:3,1:n,i)*aatoau
    else !> self%mixed == .true.
      n = self%structures(i)%nat
      reinitialize = .not. (mol%nat == n)
      if (reinitialize) then
        if (allocated(mol%at)) deallocate (mol%at)
        allocate (mol%at(n),source=0)
        if (allocated(mol%xyz)) deallocate (mol%xyz)
        allocate (mol%xyz(3,n),source=0.0_wp)
      end if
      mol%nat = self%structures(i)%nat
      mol%at(:) = self%structures(i)%at(:)
      mol%xyz(:,:) = self%structures(i)%xyz(:,:)
      mol%energy = self%structures(i)%energy
    end if
  end subroutine ensemble_get_mol

! ══════════════════════════════════════════════════════════════════════════════
! ══════════════════════════════════════════════════════════════════════════════
end module molecule_type_ensemble
