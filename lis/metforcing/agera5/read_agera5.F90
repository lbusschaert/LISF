!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
#include "LIS_misc.h"
!BOP
!
! !ROUTINE: read_agera5
! \label{read_agera5}
!
! !REVISION HISTORY:
! Dec 2025: Initial implementation
!
! !INTERFACE:
subroutine read_agera5(n, kk, findex, order, filename, ferror)
! !USES:
  use LIS_coreMod, only : LIS_rc, LIS_domain, LIS_masterproc
  use LIS_logMod
  use LIS_metforcingMod
  use agera5_forcingMod, only : agera5_struc
#if (defined SPMD)
  use LIS_mpiMod,        only : LIS_mpi_comm, MPI_REAL, MPI_INTEGER
#endif

#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  use netcdf
#endif

  implicit none
! !ARGUMENTS:
  integer, intent(in)          :: n
  integer, intent(in)          :: kk
  integer, intent(in)          :: findex
  integer, intent(in)          :: order
  character(len=*), intent(in) :: filename
  integer, intent(out)         :: ferror
!
! !DESCRIPTION:
!  Reads and interpolates AgERA5 forcing.
!
!  AgERA5 FORCING VARIABLES (daily values):
!  1. Temperature_Air_2m_Min_24h (Tmin) [K]
!  2. Temperature_Air_2m_Max_24h (Tmax) [K]
!  3. Precipitation_Flux (Rainf) [mm/day]
!  4. Evapotranspiration_Reference_Crop (ETo) [mm/day]
!
!EOP

  integer :: ftn, month
  logical :: file_exists
  integer :: nc_index, nr_index
  integer :: c, r, t, iret
  integer :: istat, ierr
  integer :: c0, c1, fr0, fr1, st3(3), ct3(3)

  real    :: tmin(agera5_struc(n)%ncold, agera5_struc(n)%nrold)
  real    :: tmax(agera5_struc(n)%ncold, agera5_struc(n)%nrold)
  real    :: rainf(agera5_struc(n)%ncold, agera5_struc(n)%nrold)
  real    :: eto(agera5_struc(n)%ncold, agera5_struc(n)%nrold)

#if (defined USE_NETCDF3)
  write(LIS_logunit,*) "[ERR] AgERA5 reader requires NetCDF4"
  call LIS_endrun()
#endif

#if (defined USE_NETCDF4)

  ferror = 0
  nr_index = agera5_struc(n)%nrold
  nc_index = agera5_struc(n)%ncold
  month = LIS_rc%mo

  ! Read only the box of the AgERA5 grid that the spatial interpolation of all
  ! processes uses (agera5_input_box: the union of the boxes of the processes),
  ! not the global field. The master process opens the file, reads the box and
  ! broadcasts it to the other processes (agera5_get_box), so that the file is
  ! read once per run instead of once per process. The arrays keep their global
  ! size; outside the box they are not set, and not used (interp_agera5_var
  ! uses only the box of its own process, which lies inside).
  ! The files are stored north to south: interpolation row R (from the south)
  ! is file row nrold-R+1.
  c0  = agera5_struc(n)%cg0
  c1  = agera5_struc(n)%cg1
  fr0 = nr_index - agera5_struc(n)%rg1 + 1
  fr1 = nr_index - agera5_struc(n)%rg0 + 1
  st3 = (/c0, fr0, 1/)
  ct3 = (/c1-c0+1, fr1-fr0+1, 1/)

  ! Master checks and opens the file; all processes get the status, so that
  ! they all stop (ferror) or all go on reading together
  istat = 0
  ftn = -1
  if (LIS_masterproc) then
     inquire(file=filename, exist=file_exists)
     if (.not. file_exists) then
        write(LIS_logunit,*) "[ERR] AgERA5 file not found: ", trim(filename)
        istat = 1
     else
        iret = nf90_open(path=trim(filename), mode=NF90_NOWRITE, ncid=ftn)
        if (iret .ne. 0) then
           write(LIS_logunit,*) "[ERR] Failed to open AgERA5 file: ", trim(filename)
           istat = 1
        endif
     endif
  endif
#if (defined SPMD)
  call MPI_Bcast(istat, 1, MPI_INTEGER, 0, LIS_mpi_comm, ierr)
#endif
  if (istat .ne. 0) then
     ferror = 1
     return
  endif

  call agera5_get_box(ftn, 'Temperature_Air_2m_Min_24h', tmin)
  call agera5_get_box(ftn, 'Temperature_Air_2m_Max_24h', tmax)
  call agera5_get_box(ftn, 'Precipitation_Flux', rainf)
  call agera5_get_box(ftn, 'ReferenceET_PenmanMonteith_FAO56', eto)

  ! Close NetCDF file
  if (LIS_masterproc) then
     iret = nf90_close(ftn)
     call LIS_verify(iret, 'nf90_close failed in read_agera5')
  endif

  ! Interpolate each variable to the LIS grid
  ! Store in order-specific array (1=ageraforc1, 2=ageraforc2)
  if (order == 1) then
     ! Variable 1: Tmin
     call interp_agera5_var(n, kk, findex, 3, tmin, .false., &
          agera5_struc(n)%ageraforc1(kk,:,:,:))

     ! Variable 2: Tmax
     call interp_agera5_var(n, kk, findex, 4, tmax, .false., &
          agera5_struc(n)%ageraforc1(kk,:,:,:))

     ! Variable 3: Rainf (convert from mm/day to mm/s)
     call interp_agera5_var(n, kk, findex, 1, rainf, .true., &
          agera5_struc(n)%ageraforc1(kk,:,:,:))

     ! Variable 4: ETo (convert from mm/day to mm/s)
     call interp_agera5_var(n, kk, findex, 2, eto, .true., &
          agera5_struc(n)%ageraforc1(kk,:,:,:))
  else
     ! Variable 1: Tmin
     call interp_agera5_var(n, kk, findex, 3, tmin, .false., &
          agera5_struc(n)%ageraforc2(kk,:,:,:))

     ! Variable 2: Tmax
     call interp_agera5_var(n, kk, findex, 4, tmax, .false., &
          agera5_struc(n)%ageraforc2(kk,:,:,:))

     ! Variable 3: Rainf (convert from mm/day to mm/s)
     call interp_agera5_var(n, kk, findex, 1, rainf, .true., &
          agera5_struc(n)%ageraforc2(kk,:,:,:))

     ! Variable 4: ETo (convert from mm/day to mm/s)
     call interp_agera5_var(n, kk, findex, 2, eto, .true., &
          agera5_struc(n)%ageraforc2(kk,:,:,:))
  endif

#endif

contains

  ! Reads variable vname of the open file ftn (master process only) in the box
  ! c0:c1, fr0:fr1 (file rows), broadcasts it to all processes, and stores it
  ! in the same box of fld (ncold x nrold, file row order). Every process must
  ! call it in the same order: all processes read the same files at the same
  ! time steps.
  subroutine agera5_get_box(ftn, vname, fld)
    integer, intent(in)          :: ftn
    character(len=*), intent(in) :: vname
    real, intent(inout)          :: fld(:,:)
#if (defined USE_NETCDF4)
    real    :: buf(c0:c1, fr0:fr1)
    integer :: varid, ierr

    if (LIS_masterproc) then
       call LIS_verify(nf90_inq_varid(ftn, vname, varid), &
            'nf90_inq_varid failed for '//vname//' in read_agera5')
       call LIS_verify(nf90_get_var(ftn, varid, buf, start=st3, count=ct3), &
            'nf90_get_var failed for '//vname//' in read_agera5')
    endif
#if (defined SPMD)
    call MPI_Bcast(buf, size(buf), MPI_REAL, 0, LIS_mpi_comm, ierr)
#endif
    fld(c0:c1, fr0:fr1) = buf
#endif
  end subroutine agera5_get_box

end subroutine read_agera5

!BOP
! !ROUTINE: interp_agera5_var
! \label{interp_agera5_var}
!
! !INTERFACE:
subroutine interp_agera5_var(n, kk, findex, var_index, varfield, convert_rate, ageraforc)
! !USES:
  use LIS_coreMod
  use LIS_logMod
  use agera5_forcingMod, only: agera5_struc

  implicit none
! !ARGUMENTS:
  integer, intent(in)    :: n
  integer, intent(in)    :: kk
  integer, intent(in)    :: findex
  integer, intent(in)    :: var_index
  real, intent(in)       :: varfield(agera5_struc(n)%ncold, agera5_struc(n)%nrold)
  logical, intent(in)    :: convert_rate
  ! 3D array: (nvars, 1, ngrid)
  real, intent(inout)    :: ageraforc(LIS_rc%met_nf(findex), 1, LIS_rc%lnc(n)*LIS_rc%lnr(n))
!
! !DESCRIPTION:
!  This subroutine spatially interpolates a AgERA5 field to the
!  LIS grid.
!
!EOP

  integer :: c, r, t, iret
  logical*1 :: lb(agera5_struc(n)%ncold * agera5_struc(n)%nrold)
  logical*1 :: lo(LIS_rc%lnc(n)*LIS_rc%lnr(n))                      ! FIXED: Use full grid size
  real    :: f(agera5_struc(n)%ncold * agera5_struc(n)%nrold)
  real    :: varfield_out(LIS_rc%lnc(n)*LIS_rc%lnr(n))            ! FIXED: Use full grid size
  real    :: conversion_factor

  ! Determine conversion factor
  if (convert_rate) then
     conversion_factor = 1.0 / 86400.0  ! mm/day to mm/s
  else
     conversion_factor = 1.0
  endif

  ! Flatten 2D field into 1D array
  ! varfield holds data only in the box read by read_agera5 (agera5_input_box),
  ! which contains every input point the interpolation of this process uses:
  ! copy only this process's box, the rest of the grid stays missing
  lb = .false.
  f = LIS_rc%udef

  do r = agera5_struc(n)%r0, agera5_struc(n)%r1
     do c = agera5_struc(n)%c0, agera5_struc(n)%c1
        ! Interpolation grid row r counts from the south; the file (varfield)
        ! rows count from the north: file row nrold-r+1
        t = c + (r - 1) * agera5_struc(n)%ncold
        f(t) = varfield(c, agera5_struc(n)%nrold - r + 1)
        if (f(t) .ne. LIS_rc%udef .and. f(t) .gt. -9000.0) then
           lb(t) = .true.
        endif
     enddo
  enddo


  select case (trim(LIS_rc%met_interp(findex)))

  case ("bilinear")
     
     call bilinear_interp(LIS_rc%gridDesc(n,:), lb, f, lo, varfield_out, &
          agera5_struc(n)%mi, LIS_rc%lnc(n)*LIS_rc%lnr(n), &    ! FIXED: Use full grid size
          LIS_domain(n)%lat, LIS_domain(n)%lon, &
          agera5_struc(n)%w111, agera5_struc(n)%w121, &
          agera5_struc(n)%w211, agera5_struc(n)%w221, &
          agera5_struc(n)%n111, agera5_struc(n)%n121, &
          agera5_struc(n)%n211, agera5_struc(n)%n221, &
          LIS_rc%udef, iret)

  case ("budget-bilinear")
     call conserv_interp(LIS_rc%gridDesc(n,:), lb, f, lo, varfield_out, &
          agera5_struc(n)%mi, LIS_rc%lnc(n)*LIS_rc%lnr(n), &    ! FIXED: Use full grid size
          LIS_domain(n)%lat, LIS_domain(n)%lon, &
          agera5_struc(n)%w112, agera5_struc(n)%w122, &
          agera5_struc(n)%w212, agera5_struc(n)%w222, &
          agera5_struc(n)%n112, agera5_struc(n)%n122, &
          agera5_struc(n)%n212, agera5_struc(n)%n222, &
          LIS_rc%udef, iret)

  case ("neighbor")
     call neighbor_interp(LIS_rc%gridDesc(n,:), lb, f, lo, varfield_out, &
          agera5_struc(n)%mi, LIS_rc%lnc(n)*LIS_rc%lnr(n), &    ! FIXED: Use full grid size
          LIS_domain(n)%lat, LIS_domain(n)%lon, &
          agera5_struc(n)%n113, LIS_rc%udef, iret)

  case default
     write(LIS_logunit,*) "[ERR] Invalid interpolation option: ", &
          trim(LIS_rc%met_interp(findex))
     call LIS_endrun()

  end select

  ! Store in 3D array with correct indexing
  ! ageraforc dimensions: (nvars, 1, lnc*lnr)
  do t = 1, LIS_rc%lnc(n)*LIS_rc%lnr(n)
    ageraforc(var_index, 1, t) = varfield_out(t) * conversion_factor
  enddo

end subroutine interp_agera5_var
