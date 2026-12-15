MODULE MO_ICNC_HELMOS
  USE PARKIND1, ONLY: JPRB, JPIM
  USE MO_PHYSICAL_CONSTANTS, ONLY: RD, VTMPC1
  USE MO_HAM_M7CTL, ONLY: SIGMA
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: HELMOS_INP_TARGET, LGAO_INP_REPLACE
  ! NAEAER INP_GAO, read by SU_AERW before physics; not modified during timestepping.
  ! FALSE preserves the original Meyers closure; TRUE selects valid Gao targets.
  LOGICAL, SAVE :: LGAO_INP_REPLACE = .FALSE.
  PUBLIC :: ICNC_HELMOS, ICNC_OK, ICNC_EMPTY, ICNC_TEMPERATURE, ICNC_INVALID, ICNC_NUMERIC
  PUBLIC :: ZHELMOS_TSTD, ZHELMOS_PSTD, ZHELMOS_TMIN_C, ZHELMOS_TMAX_C, ZHELMOS_DMIN, ZHELMOS_DMAX

  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_TSTD = 273.15_JPRB ! reference temperature [K]
  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_PSTD = 101325._JPRB ! reference pressure [Pa]
  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_TMIN_C = -25._JPRB ! inclusive diagnostic test minimum [deg C]
  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_TMAX_C = -15._JPRB ! inclusive diagnostic test maximum [deg C]
  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_DMIN(7) = 5.E-7_JPRB ! dry geometric diameter [m], NS:CI
  REAL(KIND=JPRB), PARAMETER :: ZHELMOS_DMAX(7) = 1.E-5_JPRB ! dry geometric diameter [m], NS:CI

  INTEGER(KIND=JPIM), PARAMETER :: ICNC_OK=0, ICNC_EMPTY=1, ICNC_TEMPERATURE=2
  INTEGER(KIND=JPIM), PARAMETER :: ICNC_INVALID=3, ICNC_NUMERIC=4

CONTAINS

  SUBROUTINE ICNC_HELMOS(PT, PP, PQ, PNUMBER, PRADIUS, PDMIN, PDMAX, &
                       PTSTD, PPSTD, PTMIN_C, PTMAX_C, PINP_STD_L, PICNC_M3, KSTATUS, PNAER_STD_CM3)
    ! Author: Carl Svenhag - 2026
    !
    ! Single grid point/level diagnostic, independent of cloud ice tracers.
    ! Gao et al. (2026), Table 1, Adapted DeMott2010:
    ! https://doi.org/10.5194/egusphere-2026-2699
    ! INP [std L-1] = 1.946e-12 * (-T_C)**8.8976
    !                * N[std cm-3]**(0.0095*T_C+0.9973).
    ! N represents total particles >0.5 um (WIBS optical size in the fit).
    ! Model mapping: 0.5:10 um dry geometric diameter in all seven modes;
    ! the existing 10 um upper cutoff is retained as a modelling convention.
    ! Each activated INP is interpreted as one initial primary ice crystal
    ! under suitable freezing conditions. This is NOT total cloud ICNC:
    ! existing ice, secondary ice, transport and losses are excluded.
    ! No tendencies, prognostic ice, or aerosol populations are modified.
    !
    ! Inputs (all required; configuration is supplied explicitly by caller):
    ! PT: ambient temperature [K]; PP: ambient total pressure [Pa].
    ! PQ: specific humidity [kg/kg moist air], 0 <= PQ < 1.
    ! PNUMBER: post-M7 modal number mixing ratios [#/kg moist air].
    ! PRADIUS: dry number geometric mean (count median) radius [m].
    ! Mode order: NS, KS, AS, CS, KI, AI, CI; all seven are included.
    ! Use ZM6DRY for modes 1:4, ZM6RP for dry insoluble modes 5:7.
    ! PDMIN/PDMAX: one lower/upper geometric DIAMETER bound [m] per mode.
    ! The caller must map the merged measurement interval to these bounds.
    ! WIBS optical diameter, APS aerodynamic diameter, and M7 geometric
    ! diameter are not interchangeable. Density, shape/slip corrections,
    ! and sample humidity/water assumptions must be documented by caller.
    ! This routine integrates a single sharp interval, avoiding overlap.
    ! It does not implement a PM10 transmission curve: a sharp 10 um bound
    ! is an approximation; an unweighted 20 um bound is not PM10 sampling.
    ! A measured transmission treatment requires extending this interface.
    ! PTSTD/PPSTD: approved standard-volume reference [K, Pa], with ideal
    ! gas scaling using total pressure (no additional drying correction).
    ! These values are NOT the Celsius offset or freezing temperature.
    ! PTMIN_C/PTMAX_C: inclusive diagnostic application window [deg C].
    ! These need not be verified fit limits; no extrapolation beyond window.
    ! Initial caller assumptions (modelling choices, NOT dataset conventions):
    ! PTSTD=273.15 K, PPSTD=101325 Pa, total-pressure volume scaling;
    ! dry geometric diameter 0.5:10 um, sharp PM10 inlet approximation;
    ! optical/aerodynamic diameter approximated by dry geometric diameter.
    ! No particle-density, shape or growth corrections; coarse-particle
    ! inclusion can differ from measurements because of this approximation.
    ! Test window -25:-15 deg C is provisional, not published fit validity.
    !
    ! Outputs: PINP_STD_L [#/standard litre], PICNC_M3 [#/ambient m3].
    ! Status OK/EMPTY means usable outputs. All other statuses return -1
    ! (invalid marker, never a physical concentration). No INP minimum or cap.
    ! Reject nonfinite numbers. Floor only the filtered total at zero. Exactly empty modes need no
    ! valid radius. Nonempty modes require positive finite dry radii.

    REAL(KIND=JPRB), INTENT(IN) :: PT, PP, PQ, PTSTD, PPSTD, PTMIN_C, PTMAX_C
    REAL(KIND=JPRB), INTENT(IN) :: PNUMBER(7), PRADIUS(7), PDMIN(7), PDMAX(7)
    REAL(KIND=JPRB), INTENT(OUT) :: PINP_STD_L, PICNC_M3
    REAL(KIND=JPRB), OPTIONAL, INTENT(OUT) :: PNAER_STD_CM3 ! filtered aerosol, independent of fit window
    INTEGER(KIND=JPIM), INTENT(OUT) :: KSTATUS
    INTEGER(KIND=JPIM) :: JM
    REAL(KIND=JPRB) :: ZLO, ZHI, ZFRAC, ZLOGD, ZLOGSUM, ZTERM
    REAL(KIND=JPRB) :: ZLOGRHO, ZLOGCONV, ZLOGN
    REAL(KIND=JPRB) :: ZSUM, ZNEXT, ZCORR
    INTEGER(KIND=JPIM) :: ISHIFT
    LOGICAL :: LLPOPULATED, LLSIGNED

    IF (PRESENT(PNAER_STD_CM3)) PNAER_STD_CM3=-1._JPRB
    PINP_STD_L=-1._JPRB
    PICNC_M3=-1._JPRB
    KSTATUS=ICNC_INVALID
    IF (.NOT. ALL(IEEE_IS_FINITE([PT, PP, PQ, PTSTD, PPSTD, PTMIN_C, PTMAX_C]))) THEN
      RETURN
    END IF
    IF (MIN(PT, PP, PTSTD, PPSTD) <= 0._JPRB) THEN
      RETURN
    END IF
    IF (PQ < 0._JPRB .OR. PQ >= 1._JPRB .OR. PTMIN_C > PTMAX_C) THEN
      RETURN
    END IF
    IF (.NOT. ALL(IEEE_IS_FINITE(PNUMBER))) THEN
      DO JM=1,7
        IF (.NOT. IEEE_IS_FINITE(PNUMBER(JM))) THEN
          RETURN
        END IF
      END DO
    END IF
    IF (.NOT. ALL(IEEE_IS_FINITE(PDMIN)) .OR. .NOT. ALL(IEEE_IS_FINITE(PDMAX))) THEN
      RETURN
    END IF
    IF (ANY(PDMIN <= 0._JPRB) .OR. ANY(PDMAX <= PDMIN)) THEN
      RETURN
    END IF
    IF (ALL(PNUMBER == 0._JPRB)) THEN
      IF (PRESENT(PNAER_STD_CM3)) PNAER_STD_CM3=0._JPRB
      CALL HELMOS_INP_TARGET(PT, PP, 0._JPRB, PTSTD, PPSTD, PTMIN_C, PTMAX_C, &
        & PINP_STD_L, PICNC_M3, KSTATUS)
      RETURN
    END IF

    LLSIGNED=ANY(PNUMBER < 0._JPRB)
    ZSUM=0._JPRB
    ZCORR=0._JPRB
    ! Leave headroom for seven signed terms near the floating-point limit.
    ISHIFT=0
    IF (LLSIGNED) THEN
      IF (MAXVAL(ABS(PNUMBER)) > HUGE(1._JPRB)/8._JPRB) ISHIFT=3
    END IF
    LLPOPULATED=.FALSE.
    ZLOGSUM=0._JPRB
    DO JM=1,7
      IF (PNUMBER(JM) == 0._JPRB) CYCLE
      IF (.NOT. IEEE_IS_FINITE(PRADIUS(JM))) THEN
        RETURN
      END IF
      IF (PRADIUS(JM) <= 0._JPRB) THEN
        RETURN
      END IF
      ZLOGD=LOG(PRADIUS(JM))+LOG(2._JPRB)
      ZLO=(LOG(PDMIN(JM))-ZLOGD)/(SQRT(2._JPRB)*LOG(SIGMA(JM)))
      ZHI=(LOG(PDMAX(JM))-ZLOGD)/(SQRT(2._JPRB)*LOG(SIGMA(JM)))
      ! ERFC avoids subtracting two ERFs close to +1 or -1 in the tails.
      IF (ZLO >= 0._JPRB) THEN
        ZFRAC=0.5_JPRB*(ERFC(ZLO)-ERFC(ZHI))
      ELSE IF (ZHI <= 0._JPRB) THEN
        ZFRAC=0.5_JPRB*(ERFC(-ZHI)-ERFC(-ZLO))
      ELSE
        ZFRAC=0.5_JPRB*(ERF(ZHI)-ERF(ZLO))
      END IF
      KSTATUS=ICNC_NUMERIC
      IF (.NOT. IEEE_IS_FINITE(ZFRAC)) THEN
        RETURN
      END IF
      ! A nonempty lognormal has a positive integral. Do not report
      ! numerical tail underflow/cancellation as a physically empty mode.
      IF (ZFRAC <= 0._JPRB .OR. ZFRAC > 1._JPRB) THEN
        RETURN
      END IF
      IF (LLSIGNED) THEN
        ! Sum signed in-band contributions with Neumaier compensation.
        ZTERM=SCALE(PNUMBER(JM),-ISHIFT)*ZFRAC
        IF (ABS(ZTERM) < TINY(1._JPRB)) RETURN
        ZNEXT=ZSUM+ZTERM
        IF (ABS(ZSUM) >= ABS(ZTERM)) THEN
          ZCORR=ZCORR+((ZSUM-ZNEXT)+ZTERM)
        ELSE
          ZCORR=ZCORR+((ZTERM-ZNEXT)+ZSUM)
        END IF
        ZSUM=ZNEXT
        KSTATUS=ICNC_INVALID
        CYCLE
      END IF
      ZTERM=LOG(PNUMBER(JM))+LOG(ZFRAC)
      IF (.NOT. LLPOPULATED) THEN
        ZLOGSUM=ZTERM
        LLPOPULATED=.TRUE.
      ELSE
        ZLOGSUM=MAX(ZLOGSUM,ZTERM)+LOG(1._JPRB+EXP(-ABS(ZLOGSUM-ZTERM)))
      END IF
      KSTATUS=ICNC_INVALID
    END DO

    IF (LLSIGNED) THEN
      ZSUM=ZSUM+ZCORR
      ! Apply zero only after summing all signed in-band contributions.
      IF (ZSUM <= 0._JPRB) THEN
        IF (PRESENT(PNAER_STD_CM3)) PNAER_STD_CM3=0._JPRB
        CALL HELMOS_INP_TARGET(PT, PP, 0._JPRB, PTSTD, PPSTD, PTMIN_C, PTMAX_C, &
          & PINP_STD_L, PICNC_M3, KSTATUS)
        RETURN
      END IF
      ZLOGSUM=LOG(ZSUM)+ISHIFT*LOG(2._JPRB)
    END IF

    ! Match moist-air density in HAM_SUBM_INTERFACE, not interface ZRHO.
    ! Caller supplies #/kg, not #/m3: apply this density exactly once.
    ZLOGRHO=LOG(PP)-LOG(RD)-LOG(PT)-LOG(1._JPRB+VTMPC1*PQ)
    ! N_std = N_ambient * (P_std/P_ambient)*(T_ambient/T_std).
    ! No extra water-vapour correction in C; humidity above belongs only
    ! to the independent HAM mixing-ratio-to-ambient-volume conversion.
    ZLOGCONV=LOG(PPSTD)-LOG(PP)+LOG(PT)-LOG(PTSTD)
    ZLOGN=ZLOGSUM+ZLOGRHO-LOG(1.E6_JPRB)+ZLOGCONV
    KSTATUS=ICNC_NUMERIC
    IF (.NOT. IEEE_IS_FINITE(ZLOGN)) THEN
      RETURN
    END IF
    IF (ZLOGN >= LOG(HUGE(1._JPRB)) .OR. ZLOGN <= LOG(TINY(1._JPRB))) THEN
      RETURN
    END IF
    IF (PRESENT(PNAER_STD_CM3)) PNAER_STD_CM3=EXP(ZLOGN)
    CALL HELMOS_INP_TARGET(PT, PP, EXP(ZLOGN), PTSTD, PPSTD, PTMIN_C, PTMAX_C, &
      & PINP_STD_L, PICNC_M3, KSTATUS)
  END SUBROUTINE ICNC_HELMOS

  SUBROUTINE HELMOS_INP_TARGET(PT, PP, PNAER_STD_CM3, PTSTD, PPSTD, PTMIN_C, PTMAX_C, &
                            PINP_STD_L, PINP_M3, KSTATUS)
    ! Gao target at CURRENT cloud temperature/pressure, using lagged filtered aerosol.
    ! Standard aerosol [cm-3] -> INP [standard L-1] -> INP [ambient m-3].
    ! No RNICE floor, ice-number overwrite, or additive nucleation source.
    REAL(KIND=JPRB), INTENT(IN) :: PT, PP, PNAER_STD_CM3, PTSTD, PPSTD, PTMIN_C, PTMAX_C
    REAL(KIND=JPRB), INTENT(OUT) :: PINP_STD_L, PINP_M3
    INTEGER(KIND=JPIM), INTENT(OUT) :: KSTATUS
    REAL(KIND=JPRB) :: ZTC, ZLOGINP, ZLOGICE, ZLOGCONV, ZMAX, ZMIN

    PINP_STD_L=-1._JPRB
    PINP_M3=-1._JPRB
    KSTATUS=ICNC_INVALID
    IF (.NOT. ALL(IEEE_IS_FINITE([PT, PP, PNAER_STD_CM3, PTSTD, PPSTD, PTMIN_C, PTMAX_C]))) RETURN
    IF (MIN(PT, PP, PTSTD, PPSTD) <= 0._JPRB .OR. PNAER_STD_CM3 < 0._JPRB) RETURN
    IF (PTMIN_C > PTMAX_C) RETURN
    ZTC=PT-273.15_JPRB
    KSTATUS=ICNC_TEMPERATURE
    IF (ZTC < PTMIN_C .OR. ZTC > PTMAX_C) RETURN
    IF (PNAER_STD_CM3 == 0._JPRB) THEN
      PINP_STD_L=0._JPRB
      PINP_M3=0._JPRB
      KSTATUS=ICNC_EMPTY
      RETURN
    END IF
    ZLOGCONV=LOG(PPSTD)-LOG(PP)+LOG(PT)-LOG(PTSTD)
    ! Table 1 uses -c*T_C+d with c=-0.0095, hence the positive sign.
    IF (ZTC >= 0._JPRB) RETURN ! fractional power of -T_C requires subzero T
    ZLOGINP=LOG(1.946E-12_JPRB)+8.8976_JPRB*LOG(-ZTC) &
      & +(0.0095_JPRB*ZTC+0.9973_JPRB)*LOG(PNAER_STD_CM3)
    ZLOGICE=ZLOGINP+LOG(1000._JPRB)-ZLOGCONV
    ZMAX=LOG(HUGE(1._JPRB))
    ZMIN=LOG(TINY(1._JPRB))
    KSTATUS=ICNC_NUMERIC
    IF (.NOT. ALL(IEEE_IS_FINITE([ZLOGINP,ZLOGICE]))) RETURN
    IF (MAX(ZLOGINP,ZLOGICE) >= ZMAX .OR. MIN(ZLOGINP,ZLOGICE) <= ZMIN) RETURN
    PINP_STD_L=EXP(ZLOGINP)
    PINP_M3=EXP(ZLOGICE)
    KSTATUS=ICNC_OK
  END SUBROUTINE HELMOS_INP_TARGET

END MODULE MO_ICNC_HELMOS
