!-------------------------------------------------------------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------------------------------------------------------
!BOP
! !ROUTINE: timeinterp_agera5
! \label{timeinterp_agera5}
!
! !REVISION HISTORY:
! Dec 2025: Initial implementation for AgERA5 with AquaCrop
! Nov 2026: Louise Busschaert; transfer daily fields to the LIS forcing
!           state (tile space) so that they can be perturbed
!
! !INTERFACE:
subroutine timeinterp_agera5(n, findex)
! !USES:
  use ESMF
  use LIS_coreMod,        only : LIS_rc, LIS_domain
  use LIS_metforcingMod,  only : LIS_FORC_Base_State
  use LIS_FORC_AttributesMod
  use LIS_logMod,         only : LIS_verify
  use LIS_forecastMod,    only : LIS_get_iteration_index
  use agera5_forcingMod,  only : agera5_struc
  implicit none
! !ARGUMENTS:
  integer, intent(in) :: n
  integer, intent(in) :: findex
! !DESCRIPTION:
!  AgERA5 provides daily values, so no temporal interpolation is done:
!  the values of the current day (agera5\_struc\%metdata1) are copied
!  from grid space to tile space (incl. ensemble members) in the
!  LIS forcing base state. This allows the generic LIS forcing
!  perturbation to act on them.
!
!  Variables in metdata1:
!   1 = Rainf [mm/s], 2 = ETo [mm/s], 3 = Tmin [K], 4 = Tmax [K]
!
!  The following variables must be enabled in the forcing variables
!  list file: Rainf, RefET, Tmin, Tmax.
!
!EOP
  integer            :: t, k, m, kk, index1, mfactor
  integer            :: status
  type(ESMF_Field)   :: pcpField, etoField, tminField, tmaxField
  real, pointer      :: pcp(:), eto(:), tmin(:), tmax(:)

  call ESMF_StateGet(LIS_FORC_Base_State(n,findex), &
       trim(LIS_FORC_Rainf%varname(1)), pcpField, rc=status)
  call LIS_verify(status, &
       'timeinterp_agera5: enable Rainf in the forcing variables list')
  call ESMF_FieldGet(pcpField, localDE=0, farrayPtr=pcp, rc=status)
  call LIS_verify(status, 'timeinterp_agera5: error retrieving Rainf')

  call ESMF_StateGet(LIS_FORC_Base_State(n,findex), &
       trim(LIS_FORC_RefET%varname(1)), etoField, rc=status)
  call LIS_verify(status, &
       'timeinterp_agera5: enable RefET in the forcing variables list')
  call ESMF_FieldGet(etoField, localDE=0, farrayPtr=eto, rc=status)
  call LIS_verify(status, 'timeinterp_agera5: error retrieving RefET')

  call ESMF_StateGet(LIS_FORC_Base_State(n,findex), &
       trim(LIS_FORC_Tmin%varname(1)), tminField, rc=status)
  call LIS_verify(status, &
       'timeinterp_agera5: enable Tmin in the forcing variables list')
  call ESMF_FieldGet(tminField, localDE=0, farrayPtr=tmin, rc=status)
  call LIS_verify(status, 'timeinterp_agera5: error retrieving Tmin')

  call ESMF_StateGet(LIS_FORC_Base_State(n,findex), &
       trim(LIS_FORC_Tmax%varname(1)), tmaxField, rc=status)
  call LIS_verify(status, &
       'timeinterp_agera5: enable Tmax in the forcing variables list')
  call ESMF_FieldGet(tmaxField, localDE=0, farrayPtr=tmax, rc=status)
  call LIS_verify(status, 'timeinterp_agera5: error retrieving Tmax')

  mfactor = LIS_rc%nensem(n)/agera5_struc(n)%nIter

  do k=1,LIS_rc%ntiles(n)/mfactor
     do m=1,mfactor
        t = m + (k-1)*mfactor
        index1 = LIS_domain(n)%tile(t)%index
        kk = LIS_get_iteration_index(n, k, index1, mfactor)

        pcp(t)  = agera5_struc(n)%metdata1(kk,1,index1)
        eto(t)  = agera5_struc(n)%metdata1(kk,2,index1)
        tmin(t) = agera5_struc(n)%metdata1(kk,3,index1)
        tmax(t) = agera5_struc(n)%metdata1(kk,4,index1)
     enddo
  enddo

end subroutine timeinterp_agera5
