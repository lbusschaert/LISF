!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!BOP
!
! !ROUTINE: AC72_readcrd
! \label{AC72_readcrd}
!
! !REVISION HISTORY:
!   04 NOV 2024, Louise Busschaert; initial implementation for AC72
!  22 APR 2025, Louise Busschaert; added plating criterion
!
! !INTERFACE:
#include "LIS_misc.h"
subroutine AC72_readcrd()

  ! !USES:
  use AC72_lsmMod, only    : AC72_struc
  use ESMF
  use LIS_coreMod, only    : LIS_rc , LIS_config
  use LIS_logMod, only     : LIS_logunit , LIS_verify, LIS_endrun
  use LIS_timeMgrMod, only : LIS_parseTimeString
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  use netcdf
#endif

  !
  ! !DESCRIPTION:
  !
  !  This routine reads the options specific to AC72 model from
  !  the LIS configuration file.
  !
  !EOP

  implicit none

  integer      :: rc
  integer      :: n, i
  character*10 :: time
  integer :: ios
  integer, allocatable :: nids(:)
  character*32 :: soil_scheme_name,str

#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  allocate(nids(LIS_rc%nnest))

  write(LIS_logunit, *) "[INFO] Start reading LIS configuration file for AquaCrop.7.2 model"
  ! open NetCDF parameter file for reading global attributes
  do n=1,LIS_rc%nnest
     ios = nf90_open(path=trim(LIS_rc%paramfile(n)), mode=NF90_NOWRITE,ncid=nids(n))
     call LIS_verify(ios,'Error in nf90_open in '//trim(LIS_rc%paramfile(n))//' in AC72_readcrd')
  enddo

  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 model timestep:", rc = rc)
  do n=1,LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, Time, rc = rc)
     call LIS_verify(rc, "AquaCrop.7.2 model timestep: not defined")
     call LIS_parseTimeString(time, AC72_struc(n)%ts)
     if (AC72_struc(n)%ts.ne.86400) then
        write(LIS_logunit, *) "Fatal error: AquaCrop.7.2 only runs with a daily time step ..."
        write(LIS_logunit, *) "Please select AquaCrop.7.2 model timestep: 1da"
        call LIS_endrun()
     endif
  enddo

  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 restart output interval:", rc = rc)
  do n=1,LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, Time, rc = rc)
     call LIS_verify(rc,"AquaCrop.7.2 restart output interval: not defined")
     call LIS_parseTimeString(time, AC72_struc(n)%rstInterval)
  enddo

  ! First day of year of simulation period
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 starting day of sim period:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Sim_AnnualStartDay, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 starting day of sim period: not defined")
  enddo

  ! First month of year of simulation period
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 starting month of sim period:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Sim_AnnualStartMonth, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 starting month of sim period: not defined")
  enddo

  ! First day of year of cropping period
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 starting day of crop period:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Crop_AnnualStartDay, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 starting day of crop period: not defined")
  enddo


  ! First month of year of cropping period
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 starting month of crop period:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Crop_AnnualStartMonth, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 starting month of crop period: not defined")
  enddo

  ! Temperature criterion (above threshold, e.g. spring sowing)
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion for cropping start:", rc = rc)
  if (rc == 0) then
      do n=1, LIS_rc%nnest
         call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit, rc=rc)
         if (AC72_struc(n)%Temp_crit) then
            write(LIS_logunit, *)'[INFO] AC72 temperature criterion for cropping start'
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion Tmin:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_tmin, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion Tmin: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion consecutive days:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_days, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion consecutive days: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion occurrence:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_occurrence, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion occurrence: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 criterion search window length:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%crit_window, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 criterion search window length: not defined")
         else
            write(LIS_logunit, *)'[INFO] AC72 no temperature criterion for cropping start'
            AC72_struc(n)%Temp_crit = .false.
         endif
      enddo
  else
      write(LIS_logunit, *)'[INFO] AC72 no temperature criterion for cropping start'
      do n=1, LIS_rc%nnest
         AC72_struc(n)%Temp_crit = .false.
      enddo
  endif

  ! Temperature criterion (below threshold, e.g. winter sowing)
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion below for cropping start:", rc = rc)
  if (rc == 0) then
      do n=1, LIS_rc%nnest
         call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_below, rc=rc)
         if (AC72_struc(n)%Temp_crit_below) then
            write(LIS_logunit, *)'[INFO] AC72 temperature criterion (below) for cropping start'
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion Tmean below:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_tmean_below, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion Tmean below: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion below consecutive days:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_below_days, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion below consecutive days: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 temperature criterion below occurrence:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Temp_crit_below_occurrence, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 temperature criterion below occurrence: not defined")
            call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 criterion search window length:", rc = rc)
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%crit_window, rc=rc)
            call LIS_verify(rc, "AquaCrop.7.2 criterion search window length: not defined")
         else
            write(LIS_logunit, *)'[INFO] AC72 no temperature criterion (below) for cropping start'
            AC72_struc(n)%Temp_crit_below = .false.
         endif
      enddo
  else
      write(LIS_logunit, *)'[INFO] AC72 no temperature criterion (below) for cropping start'
      do n=1, LIS_rc%nnest
         AC72_struc(n)%Temp_crit_below = .false.
      enddo
  endif

  do n=1, LIS_rc%nnest
     if (AC72_struc(n)%Temp_crit .and. AC72_struc(n)%Temp_crit_below) then
        write(LIS_logunit, *) "Fatal error: AquaCrop.7.2 temperature criterion for cropping start ", &
             "and AquaCrop.7.2 temperature criterion below for cropping start cannot both be enabled."
        call LIS_endrun()
     endif
  enddo
  
  ! Rainfall criterion
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 rainfall criterion for cropping start:", rc = rc)
  if (rc == 0) then
      do n=1, LIS_rc%nnest
            call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Rainfall_crit, rc=rc)
            if (AC72_struc(n)%Rainfall_crit) then
               write(LIS_logunit, *)'[INFO] AC72 rainfall criterion for cropping start'
               call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 rainfall criterion amount:", rc = rc)
               call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Rainfall_crit_amount, rc=rc)
               call LIS_verify(rc, "AquaCrop.7.2 rainfall criterion amount: not defined")
               call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 rainfall criterion days:", rc = rc)
               call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Rainfall_crit_days, rc=rc)
               call LIS_verify(rc, "AquaCrop.7.2 rainfall criterion days: not defined")
               call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 rainfall criterion occurrence:", rc = rc)
               call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%Rainfall_crit_occurrence, rc=rc)
               call LIS_verify(rc, "AquaCrop.7.2 rainfall criterion occurrence: not defined")
               call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 criterion search window length:", rc = rc)
               call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%crit_window, rc=rc)
               call LIS_verify(rc, "AquaCrop.7.2 criterion search window length: not defined")
            else
               AC72_struc(n)%Rainfall_crit = .false.
               write(LIS_logunit, *)'[INFO] AC72 no rainfall criterion for cropping start'
            endif
      enddo
  else
      write(LIS_logunit, *)'[INFO] AC72 no rainfall criterion for cropping start'
      do n=1, LIS_rc%nnest
         AC72_struc(n)%Rainfall_crit = .false.
      enddo
  endif

  ! PathNameSimul
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 input path:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, &
          AC72_struc(n)%PathNameSimul, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 input path: not defined")
  enddo

  ! CO2_Filename
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 CO2_Filename:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, &
          AC72_struc(n)%CO2_Filename, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 CO2_Filename: not defined")
  enddo

  ! Management_Filename
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 Management_Filename:", rc = rc)
  do n=1, LIS_rc%nnest
     if (rc == 0) then
        call ESMF_ConfigGetAttribute(LIS_config, &
             AC72_struc(n)%Management_Filename, rc=rc)
        ! change lis none to AquaCrop (None)
        if ((AC72_struc(n)%Management_Filename .eq. 'none') .or. &
             (AC72_struc(n)%Management_Filename .eq. 'None')) then
           AC72_struc(n)%Management_Filename = '(None)'
        endif
     else
        write(LIS_logunit, *)'[INFO] AC72 Management_Filename: not defined, default management'
        AC72_struc(n)%Management_Filename = '(None)'
     endif
  enddo

  ! Irrigation_Filename
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 Irrigation_Filename:", rc = rc)
  do n=1, LIS_rc%nnest
     if (rc == 0) then
        call ESMF_ConfigGetAttribute(LIS_config, &
             AC72_struc(n)%Irrigation_Filename, rc=rc)
        ! change lis none to AquaCrop (None)
        if ((AC72_struc(n)%Irrigation_Filename .eq. 'none') .or. &
             (AC72_struc(n)%Irrigation_Filename .eq. 'None')) then
           AC72_struc(n)%Irrigation_Filename = '(None)'
        endif
     else
        write(LIS_logunit, *)'[INFO] AC72 Irrigation_Filename: not defined, no irrigation'
        AC72_struc(n)%Irrigation_Filename = '(None)'
     endif
  enddo

   ! Variable CCx method
   do n=1, LIS_rc%nnest
      call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 variable CCx:", rc = rc)
      if (rc == 0) then
            call ESMF_ConfigGetAttribute(LIS_config, &
               AC72_struc(n)%variable_CCx, rc=rc)
            write(LIS_logunit, *)'[INFO] AC72 variable CCx turned ON'
      else
            AC72_struc(n)%variable_CCx = .false.
            write(LIS_logunit, *)'[INFO] AC72 variable CCx turned OFF'
      endif
      if (AC72_struc(n)%variable_CCx) then
         call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 CCx:", rc = rc)
         call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%CCx_config, rc=rc)
         call LIS_verify(rc, "AquaCrop.7.2 CCx: not defined")
         call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 CCx range:", rc = rc)
         call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%CCx_range, rc=rc)
         call LIS_verify(rc, "AquaCrop.7.2 CCx range: not defined")
      endif
   enddo

  ! Paddy rice: flood window (overrides the depth of the IRR file outside
  ! the window) and restrictive subsoil layer
  do n=1, LIS_rc%nnest
     call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 paddy rice:", rc = rc)
     if (rc == 0) then
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%paddy, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 paddy rice: invalid value")
     else
        AC72_struc(n)%paddy = .false.
     endif

     if (AC72_struc(n)%paddy) then
        call ESMF_ConfigFindLabel(LIS_config, &
             "AquaCrop.7.2 paddy flood start (days after sowing):", rc = rc)
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%paddy_flood_start, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 paddy flood start (days after sowing): not defined")

        call ESMF_ConfigFindLabel(LIS_config, &
             "AquaCrop.7.2 paddy flood end (days before maturity):", rc = rc)
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%paddy_flood_end, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 paddy flood end (days before maturity): not defined")

        call ESMF_ConfigFindLabel(LIS_config, &
             "AquaCrop.7.2 paddy restrictive layer Ksat (mm/day):", rc = rc)
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%paddy_ksat_sub, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 paddy restrictive layer Ksat (mm/day): not defined")

        call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 paddy drain days:", rc = rc)
        if (rc == 0) then
           call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%paddy_drain_days, rc=rc)
           call LIS_verify(rc, "AquaCrop.7.2 paddy drain days: invalid value")
        else
           AC72_struc(n)%paddy_drain_days = 0
        endif
        if (AC72_struc(n)%paddy_drain_days < 0) then
           write(LIS_logunit, *)'[ERR] AquaCrop.7.2 paddy drain days must be >= 0'
           call LIS_endrun
        endif

        write(LIS_logunit, *)'[INFO] AC72 paddy rice turned ON: flood from DAS > ', &
             AC72_struc(n)%paddy_flood_start, ' to DAS <= DaysToHarvest - ', &
             AC72_struc(n)%paddy_flood_end, '; Ksat soil layers 2-n (mm/day) = ', &
             AC72_struc(n)%paddy_ksat_sub, '; drain days = ', AC72_struc(n)%paddy_drain_days
     else
        write(LIS_logunit, *)'[INFO] AC72 paddy rice turned OFF'
     endif
  enddo

  ! Perturb irrigation (ensembles, LIS_rc%nensem >= 2). The arguments depend on
  ! the paddy switch (read above):
  !  - paddy off (generated irrigation, e.g. sprinkler): start day, fixed amount
  !    and the refill thresholds (% RAW), either as a list of values in the config
  !    ("irrigation perturbation thresholds:") or one value per member in a file
  !    ("irrigation perturbation file:", old format)
  !  - paddy on: lists of flood start and flood end values; every combination
  !    is used (members in blocks, see ac72_setup)
  ! Lists: values separated by blanks on one line, a '#' ends the list.
  do n=1, LIS_rc%nnest
     call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 perturb irrigation:", rc = rc)
     if (rc == 0) then
        call ESMF_ConfigGetAttribute(LIS_config, &
              AC72_struc(n)%irrpert, rc=rc)
     else
        AC72_struc(n)%irrpert = .false.
     endif
     AC72_struc(n)%irrpert_thr_nvals = -1
     AC72_struc(n)%paddy_nstart = 0
     AC72_struc(n)%paddy_nend = 0

     if (AC72_struc(n)%irrpert) then
        if (AC72_struc(n)%paddy) then
           call read_int_list("AquaCrop.7.2 paddy flood start values (days after sowing):", &
                AC72_struc(n)%paddy_start_vals, AC72_struc(n)%paddy_nstart)
           if (AC72_struc(n)%paddy_nstart < 1) then
              write(LIS_logunit, *)'[ERR] AquaCrop.7.2 paddy flood start values (days after sowing): not defined'
              call LIS_endrun
           endif
           call read_int_list("AquaCrop.7.2 paddy flood end values (days before maturity):", &
                AC72_struc(n)%paddy_end_vals, AC72_struc(n)%paddy_nend)
           if (AC72_struc(n)%paddy_nend < 1) then
              write(LIS_logunit, *)'[ERR] AquaCrop.7.2 paddy flood end values (days before maturity): not defined'
              call LIS_endrun
           endif
           write(LIS_logunit, *)'[INFO] AC72 perturb irrigation turned ON (paddy): flood start values ', &
                AC72_struc(n)%paddy_start_vals, '; flood end values ', AC72_struc(n)%paddy_end_vals
        else
           call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 start day irrigation (DAP):", rc = rc)
           call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%irrpert_start, rc=rc)
           call LIS_verify(rc, "AquaCrop.7.2 start day irrigation (DAP): not defined")

           call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 fixed amount (mm):", rc = rc)
           call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%irrpert_amount, rc=rc)
           call LIS_verify(rc, "AquaCrop.7.2 fixed amount (mm): not defined")

           call read_int_list("AquaCrop.7.2 irrigation perturbation thresholds:", &
                AC72_struc(n)%irrpert_thr_vals, AC72_struc(n)%irrpert_thr_nvals)
           if (AC72_struc(n)%irrpert_thr_nvals == 0) then
              write(LIS_logunit, *)'[ERR] AquaCrop.7.2 irrigation perturbation thresholds: no values'
              call LIS_endrun
           elseif (AC72_struc(n)%irrpert_thr_nvals < 0) then
              call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 irrigation perturbation file:", rc = rc)
              call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%irrpert_thresholdfile, rc=rc)
              call LIS_verify(rc, "AquaCrop.7.2 irrigation perturbation thresholds: or "// &
                   "AquaCrop.7.2 irrigation perturbation file: not defined")
              write(LIS_logunit, *)'[INFO] AC72 perturb irrigation turned ON: thresholds from file ', &
                   trim(AC72_struc(n)%irrpert_thresholdfile)
           else
              write(LIS_logunit, *)'[INFO] AC72 perturb irrigation turned ON: thresholds ', &
                   AC72_struc(n)%irrpert_thr_vals
           endif
        endif
     endif
  enddo

   ! Spatially varying Brel (soil fertility stress from Brel = 1 - SF)
   do n=1, LIS_rc%nnest
      call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 use spatially varying Brel:", rc = rc)
      if (rc == 0) then
            call ESMF_ConfigGetAttribute(LIS_config, &
               AC72_struc(n)%use_brel, rc=rc)
      else
            AC72_struc(n)%use_brel = .false.
      endif
      if (AC72_struc(n)%use_brel) then
         write(LIS_logunit, *)'[INFO] AC72 spatially varying Brel turned ON'
      else
         write(LIS_logunit, *)'[INFO] AC72 spatially varying Brel turned OFF, '//&
            'using constant soil fertility stress from the management file'
      endif
   enddo

  ! AquaCrop model soil parameter table
  call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 soil parameter table:", rc = rc)
  do n=1, LIS_rc%nnest
     call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%soil_tbl_name, rc=rc)
     call LIS_verify(rc, "AquaCrop.7.2 soil parameter table: not defined")
  enddo


  ! soil classification scheme
  do n=1, LIS_rc%nnest
     ios = nf90_get_att(nids(n), NF90_GLOBAL, 'SOILTEXT_SCHEME', soil_scheme_name)
     call LIS_verify(ios, 'Error in nf90_get_att: SOILTEXT_SCHEME')
     if (trim(soil_scheme_name) .eq. "STATSGO") then
        AC72_struc(n)%soil_scheme_name = "STAS"
     else
        write(LIS_logunit, *) "Fatal error: currently, only STATSGO soil scheme is supported by AquaCrop!"
        call LIS_endrun()
     endif
  enddo

  ! ZH: not applying the recommended QC to avoid out of bounds soil
  ! moisture;
  ! can be useful when performing a run excluding the increment
  ! updates (e.g., before CDF matching)
  call ESMF_ConfigFindLabel(LIS_config, &
       "Aquacrop.7.2 apply soil moisture observation QC:", rc=rc)
  do n=1, LIS_rc%nnest
       call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%QC_opt, &
          default=.true., rc=rc)
       write(LIS_logunit,*) "applying QC:", &
            AC72_struc(n)%QC_opt
  enddo

  ! Read Nrsoil layers from LDT
  do n=1, LIS_rc%nnest
     ios = nf90_get_att(nids(n), NF90_GLOBAL, 'SOIL_LAYERS', AC72_struc(n)%NrSoilLayers)
     call LIS_verify(ios,'Error in nf90_get_att in ac72_readcrd')
     write(LIS_logunit,*)"[INFO] Number of soil layers from LDT: ",AC72_struc(n)%NrSoilLayers
     allocate(AC72_struc(n)%Thickness(AC72_struc(n)%NrSoilLayers))
     allocate(AC72_struc(n)%init_smc(AC72_struc(n)%NrSoilLayers))

     ! Get thickness of soil layers from LDT
     do i=1, AC72_struc(n)%NrSoilLayers
        write (str, '(i0)') i
        ios = nf90_get_att(nids(n), NF90_GLOBAL, "THICKNESS_LAYER_"//trim(str), &
             AC72_struc(n)%Thickness(i))
        call LIS_verify(ios,'Error in nf90_get_att in ac72_readcrd')
        write(LIS_logunit,*)"[INFO] AC72 THICKNESS_LAYER_"//trim(str), &
             AC72_struc(n)%Thickness(i)
     enddo
  enddo

  ! Reference year for climatology (stress functions)
  do n=1, LIS_rc%nnest
     ios = nf90_get_att(nids(n), NF90_GLOBAL, 'AC_CLIM_REF_YEAR', AC72_struc(n)%tempcli_refyr)
     call LIS_verify(ios,'Error in nf90_get_att in ac72_readcrd')
     write(LIS_logunit,*)"[INFO] Reference year for climatology from LDT: ",AC72_struc(n)%tempcli_refyr
  enddo

  do n=1, LIS_rc%nnest
     AC72_struc(n)%dt = AC72_struc(n)%ts
  enddo

  do n=1,LIS_rc%nnest
     ios = nf90_close(nids(n))
     call LIS_verify(ios,'Error in nf90_close in '//trim(LIS_rc%paramfile(n))//' in AC72_readcrd')
  enddo

  ! The following lines hard code the LDT NetCDF variable names.
  do n=1, LIS_rc%nnest
     AC72_struc(n)%LDT_ncvar_soiltype = 'AC72_SOILTYPE'
     AC72_struc(n)%LDT_ncvar_tmincli_monthly = 'AC_Tmin_clim'
     AC72_struc(n)%LDT_ncvar_tmaxcli_monthly = 'AC_Tmax_clim'
     AC72_struc(n)%LDT_ncvar_gdd_cco = 'GDD_CCo'
     AC72_struc(n)%LDT_ncvar_gdd_maturity = 'GDD_maturity'
     AC72_struc(n)%LDT_ncvar_gdd_flowering = 'GDD_flowering'
     AC72_struc(n)%LDT_ncvar_gdd_hio= 'GDD_HIo'
     AC72_struc(n)%LDT_ncvar_gdd_senescence = 'GDD_senescence'
     AC72_struc(n)%LDT_ncvar_gdd_maxr = 'GDD_maxR'
     AC72_struc(n)%LDT_ncvar_gdd_lengthflowering = 'GDD_lengthflowering'
     AC72_struc(n)%LDT_ncvar_cgc = 'CGC'
     AC72_struc(n)%LDT_ncvar_cdc = 'CDC'
     AC72_struc(n)%LDT_ncvar_sowday = 'AC_SOWDAY'
     AC72_struc(n)%LDT_ncvar_sowmonth = 'AC_SOWMONTH'
     AC72_struc(n)%LDT_ncvar_brel = 'AC_Brel'
  enddo

  ! set default restart format to netcdf
  do n=1,LIS_rc%nnest
     AC72_struc(n)%rformat = "netcdf"
  enddo
  ! restart run, read restart file
  if (trim(LIS_rc%startcode) == "restart") then
     Call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 restart file:", rc=rc)
     do n=1,LIS_rc%nnest
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%rfile, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 restart file: not defined")
     enddo

     Call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 restart file format:", rc=rc)
     do n=1,LIS_rc%nnest
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%rformat, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 restart file format: not defined")
     enddo
     ! cold start run, read initial state variables
  else
     ! volumetric liquid soil moisture
     call ESMF_ConfigFindLabel(LIS_config, "AquaCrop.7.2 initial liquid soil moistures:", rc = rc)
     do n=1,LIS_rc%nnest
        call ESMF_ConfigGetAttribute(LIS_config, AC72_struc(n)%init_smc, rc=rc)
        call LIS_verify(rc, "AquaCrop.7.2 initial liquid soil moistures: not defined")
     enddo
  endif

  deallocate(nids)

  write(LIS_logunit, *) "[INFO] Finish reading LIS configuration file for AquaCrop.7.2 model"

#endif

contains

  subroutine read_int_list(label, vals, nv)
    ! Reads the integers after label (one line, blank separated, a '#' ends
    ! the list). nv = -1 if the label is not in the config file.
    character(len=*), intent(in)      :: label
    integer, allocatable, intent(out) :: vals(:)
    integer, intent(out)              :: nv
    integer, parameter :: maxv = 100
    integer            :: tmp(maxv), nw, k, rc2, ios
    character(len=64)  :: word

    nv = -1
    call ESMF_ConfigFindLabel(LIS_config, label, rc=rc2)
    if (rc2 /= 0) return
    nw = ESMF_ConfigGetLen(LIS_config, label=label, rc=rc2)
    call LIS_verify(rc2, trim(label)//' could not be read')
    call ESMF_ConfigFindLabel(LIS_config, label, rc=rc2)
    nv = 0
    do k = 1, nw
       call ESMF_ConfigGetAttribute(LIS_config, word, rc=rc2)
       if (rc2 /= 0) exit
       if (word(1:1) == '#') exit
       if (nv >= maxv) then
          write(LIS_logunit, *)'[ERR] ', trim(label), ' more than ', maxv, ' values'
          call LIS_endrun
       endif
       read(word, *, iostat=ios) tmp(nv+1)
       if (ios /= 0) then
          write(LIS_logunit, *)'[ERR] ', trim(label), ' invalid value: ', trim(word)
          call LIS_endrun
       endif
       nv = nv + 1
    enddo
    allocate(vals(max(nv,1)))
    if (nv > 0) vals(1:nv) = tmp(1:nv)
  end subroutine read_int_list

end subroutine AC72_readcrd
