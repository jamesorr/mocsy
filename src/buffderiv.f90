!> \file buffderiv.f90
!! \BRIEF
!> Module with buffderiv subroutine - compute the Bolin sensitivity Be and its partial derivatives
MODULE mbuffderiv
  USE mlcase
CONTAINS
!>    Computes the Bolin sensitivity Be = d(DIC)/d[CO2*] (at constant Alk, T, and S) and its partial derivatives
!!    with respect to Alk, DIC, phosphate, silicate, temperature, and salinity, as 1D arrays FROM
!!    temperature, salinity, pressure,
!!    total alkalinity (ALK), dissolved inorganic carbon (DIC),
!!    silica and phosphate concentrations (all 1-D arrays).
!!    Fortran counterpart of buffderiv() in the seacarb R package (Orr), with the derivatives obtained by automatic
!!    differentiation (dual numbers, DNAD, as in derivauto) instead of analytical derivatives.
SUBROUTINE buffderiv(Be, Be_deriv,                                          &
                temp, sal, alk, dic, sil, phos, Patm, depth, lat, N,        &
                optCON, optT, optP, optB, optK1K2, optKf, optGAS            )
  !   Purpose:
  !     Computes Be and its 6 partial derivatives, with respect to
  !         alk, dic, phosphate, silicate, temperature and salinity (in this order, as in derivauto)
  !     at constant values of the other five, including at constant concentrations in the units of optCON.
  !     So with optCON = 'mol/m3', the derivatives with respect to temperature and salinity include
  !     the change of the in situ density.
  !
  !   Method:
  !     Be = 1 + c/s + (X*b - 4*c^2) / (s * (b + 4*c + X)) (see buffsun), where s, b, and c are [CO2*], [HCO3-], and [CO3--]
  !     in mol/kg and X = h*w. [H+] and the equilibrium constants are dual numbers (as in derivauto), and w is
  !     -d(Anc)/dh from the alkalinity equation of mocsy's own pH solver. So the derivatives are exact derivatives of the
  !     same equations that vars solves, for any of the options optB, optK1K2, and optKf.
  !
  !   INPUT variables and options: as in derivauto (no optS: practical salinity is assumed).
  !
  !   OUTPUT variables:
  !     Be       = Bolin sensitivity (dimensionless)
  !     Be_deriv = derivatives of Be (6 x N): d/dAlk, d/dDIC, d/dPt, d/dSit [per mol/kg or per mol/m^3], d/dT [per deg C],
  !                d/dS [per psu]

#if USE_PRECISION == 2
#   define SGLE(x)    (x)
#else
#   define SGLE(x)    REAL(x)
#endif

  USE msingledouble
  USE mconstants
  USE mp80
  USE mrho
  USE msw_temp
  USE mphsolvers
  USE Dual_Num_Auto_Diff
  
  IMPLICIT NONE

! Input variables
  !>     number of records
!f2py intent(hide) n
  INTEGER, INTENT(in) :: N
  !> either <b>in situ temperature</b> (when optT='Tinsitu', typical data) 
  !! OR <b>potential temperature</b> (when optT='Tpot', typical models) <b>[degree C]</b>
  REAL(kind=rx), INTENT(in),    DIMENSION(N) :: temp
  !> salinity <b>[psu]</b>
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: sal
  !> total alkalinity in <b>[eq/m^3]</b> (when optCON = 'mol/m3') OR in <b>[eq/kg]</b>  (when optCON = 'mol/kg')
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: alk
  !> dissolved inorganic carbon in <b>[mol/m^3]</b> (when optCON = 'mol/m3') OR in <b>[mol/kg]</b> (when optCON = 'mol/kg')
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: dic
  !> SiO2 concentration in <b>[mol/m^3]</b> (when optCON = 'mol/m3') OR in <b>[mol/kg]</b> (when optCON = 'mol/kg')
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: sil
  !> phosphate concentration in <b>[mol/m^3]</b> (when optCON = 'mol/m3') OR in <b>[mol/kg]</b> (when optCON = 'mol/kg')
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: phos
  !> atmospheric pressure <b>[atm]</b>
  REAL(kind=rx), INTENT(in), DIMENSION(N) :: Patm
  !> depth in \b meters (when optP='m') or \b decibars (when optP='db')
  REAL(kind=rx), INTENT(in),    DIMENSION(N) :: depth
  !> latitude <b>[degrees north]</b>
  REAL(kind=rx), INTENT(in),    DIMENSION(N) :: lat

  !> choose either \b 'mol/kg' (std DATA units) or \b 'mol/m3' (std MODEL units) to select 
  !! concentration units for input (for alk, dic, sil, phos) & output (co2, hco3, co3)
  CHARACTER(6), INTENT(in) :: optCON
  !> choose \b 'Tinsitu' for in situ temperature or \b 'Tpot' for potential temperature (in situ Temp is computed, needed for models)
  CHARACTER(7), INTENT(in) :: optT
  !> for depth input, choose \b "db" for decibars (in situ pressure) or \b "m" for meters (pressure is computed, needed for models)
  CHARACTER(2), INTENT(in) :: optP
  !> for total boron, choose either \b 'u74' (Uppstrom, 1974) or \b 'l10' (Lee et al., 2010).
  !! The 'l10' formulation is based on 139 measurements (instead of 20), 
  !! uses a more accurate method, and
  !! generally increases total boron in seawater by 4% 
!f2py character*3 optional, intent(in) :: optB='u74'
  CHARACTER(3), OPTIONAL, INTENT(in) :: optB
  !> for Kf, choose either \b 'pf' (Perez & Fraga, 1987) or \b 'dg' (Dickson & Riley, 1979)
!f2py character*2 optional, intent(in) :: optKf='pf'
  CHARACTER(2), OPTIONAL, INTENT(in) :: optKf
  !> for K1,K2 choose either \b 'l' (Lueker et al., 2000), \b 'm10' (Millero, 2010), or \b 'w14' (Waters et al., 2014)
!f2py character*3 optional, intent(in) :: optK1K2='l'
  CHARACTER(3), OPTIONAL, INTENT(in) :: optK1K2
  !> for K0,fugacity coefficient choose either \b 'Ppot' (no pressure correction) or \b 'Pinsitu' (with pressure correction) 
  !! 'Ppot'    - for 'potential' fCO2 and pCO2 (water parcel brought adiabatically to the surface)
  !! 'Pinsitu' - for 'in situ' values of fCO2 and pCO2, accounting for pressure on K0 and Cf
  !! with 'Pinsitu' the fCO2 and pCO2 will be many times higher in the deep ocean
!f2py character*7 optional, intent(in) :: optGAS='Pinsitu'
  CHARACTER(7), OPTIONAL, INTENT(in) :: optGAS

! Output variables:
  !> Bolin sensitivity Be = d(DIC)/d[CO2*] at constant Alk, T, S (dimensionless)
  REAL(kind=rx), INTENT(out), DIMENSION(N) :: Be
  !> derivatives of Be with respect to Alk, DIC, phosphate, silicate, temperature, and salinity
  !! (in this order), per [mol/kg] or per [mol/m^3] depending on optCON, per degree C, and per psu
  REAL(kind=rx), INTENT(out), DIMENSION(6,N) :: Be_deriv

! Local variables
  !> pressure <b>[decibars]</b>; p = f(depth, latitude) if computed from depth [m] (when optP='m') OR p = depth [db] (when optP='db')
  REAL(kind=rx) :: press

  REAL(kind=rx) :: ssal, salk, sdic, ssil, sphos

  TYPE(DUAL_NUM) :: tempot, tempis68, tempot68, tempis90
! REAL(kind=r8) :: dtempot, dtempot68
  TYPE(DUAL_NUM) :: drho_sw, drho

  TYPE(DUAL_NUM), DIMENSION(1) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc
  TYPE(DUAL_NUM), DIMENSION(1) :: Kspa, K1p, K2p, K3p, Ksi
  TYPE(DUAL_NUM), DIMENSION(1) :: St, Ft, Bt

  TYPE(DUAL_NUM), DIMENSION(1) :: Patmd
  TYPE(DUAL_NUM) :: pd
  REAL(kind=r8) :: Ptot
  REAL(kind=r8) :: Phydro_atm

  INTEGER :: i, icount

  TYPE(DUAL_NUM), DIMENSION(1) :: t
  TYPE(DUAL_NUM), DIMENSION(1) :: s
  TYPE(DUAL_NUM) :: prb
  TYPE(DUAL_NUM) :: tc, ta
  TYPE(DUAL_NUM) :: sit, pt

  ! Carbonate system variables (mol/kg), buffering slope of the non-carbonate alkalinity, and Be, all with derivatives
  TYPE(DUAL_NUM) :: Hd, Dc, co2d, hco3d, co3d, Xd, dAdh, eqn, Bed

  TYPE (DUAL_NUM),PARAMETER:: zero = DUAL_NUM(0d0 ,(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))

! Arrays to pass optional arguments into or use defaults (Dickson et al., 2007)
  CHARACTER(3) :: opB
  CHARACTER(2) :: opKf
  CHARACTER(3) :: opK1K2
  CHARACTER(7) :: opGAS

! Set defaults for optional arguments (in Fortran 90)
! Note:  Optional arguments with f2py (python) are set above with 
!        the !f2py statements that precede each type declaraion
  IF (PRESENT(optB)) THEN
    opB = optB
  ELSE
!   Default is Uppstrom (1974) for total boron
    opB = 'u74'
  ENDIF
  IF (PRESENT(optKf)) THEN
    opKf = optKf
  ELSE
!   Default is Perez & Fraga (1987) for Kf
    opKf = 'pf'
  ENDIF
  IF (PRESENT(optK1K2)) THEN
    opK1K2 = optK1K2
  ELSE
!   Default is Lueker et al. 2000) for K1 & K2
    opK1K2 = 'l'
  ENDIF
  IF (PRESENT(optGAS)) THEN
    opGAS = optGAS
  ELSE
    opGAS = 'Pinsitu'
  ENDIF

  icount = 0
  DO i = 1, N
     icount = icount + 1
!    ===============================================================
!    Convert model depth -> press; convert model Theta -> T in situ
!    ===============================================================
!    * Model temperature tracer is usually "potential temperature"
!    * Model vertical grid is usually in meters
!    BUT carbonate chem routines require pressure & in-situ T
!    Thus before computing chemistry, if appropriate,
!    convert these 2 model vars (input to this routine)
!    - depth [m] => convert to pressure [db]
!    - potential temperature (C) => convert to in-situ T (C)
!    -------------------------------------------------------
!    1)  Compute pressure [db] from depth [m] and latitude [degrees] (if input is m, for models)
     !print *,"optP =", optP, "end"
     IF (lcase(trim(optP)) == 'm' ) THEN
!       Compute pressure [db] from depth [m] and latitude [degrees]
        press = p80(depth(i), lat(i))
     ELSEIF (lcase(trim(optP)) == 'db') THEN
!       In this case (where optP = 'db'), p is input & output (no depth->pressure conversion needed)
        press = depth(i)
     ELSE
        !print *,"optP =", optP, "end"
        PRINT *,"optP must be either 'm' or 'db'"
        STOP
     ENDIF

!    2) Convert potential T to in-situ T (if input is Tpot, i.e. case for models):
     IF (lcase(trim(optT)) == 'tpot') THEN
        tempot = DUAL_NUM(DBLE(temp(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
!       This is the case for most models and some data
!       a) Convert the pot. temp on today's "ITS 90" scale to older IPTS 68 scale
!          (see Dickson et al., Best Practices Guide, 2007, Chap. 5, p. 7, including footnote)
        tempot68 = (tempot - 0.0002) / 0.99975
!       b) Compute "in-situ Temperature" from "Potential Temperature" (both on IPTS 68)
!       Salinity (in double precision and with derivatives)
        s(1) = DUAL_NUM(DBLE(sal(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,1.0D0/))
!       Pressure (in double precision and with derivatives)
        pd = DUAL_NUM(DBLE(press),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        tempis68 = sw_temp_DNAD(s(1), tempot68, pd, zero )
!       c) Convert the in-situ temp on older IPTS 68 scale to modern scale (ITS 90)
        tempis90 = 0.99975*tempis68 + 0.0002
!       Note: parts (a) and (c) above are tiny corrections;
!             part  (b) is a big correction for deep waters (but zero at surface)
     ELSEIF (lcase(trim(optT)) == 'tinsitu') THEN
!       When optT = 'Tinsitu', tempis is input & output (no tempot needed)
        tempis90 = DUAL_NUM(DBLE(temp(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
        tempis68  = (tempis90 - 0.0002) / 0.99975
!       dtempot68 = sw_ptmp(DBLE(sal(i)), DBLE(tempis68), DBLE(p), 0.0d0)
!       dtempot   = 0.99975*dtempot68 + 0.0002
     ELSEIF (lcase(trim(optT)) == 'tcsv') THEN
!       Conservative temperature: in-situ temperature and its derivatives (salinity taken as practical)
        tempot = DUAL_NUM(DBLE(temp(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
        s(1) = DUAL_NUM(DBLE(sal(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,1.0D0/))
        pd = DUAL_NUM(DBLE(press),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        CALL tcsv2tis_DNAD (tempot, s(1), pd, 'Sprc', tempis90)
        tempis68 = (tempis90 - 0.0002) / 0.99975
     ELSE
        PRINT *,"optT must be either 'Tpot', 'Tinsitu', or 'Tcsv'"
        PRINT *,"you specified optT =", trim(optT) 
        STOP
     ENDIF

!    ================================================================
!    Carbonate chemistry computations
!    ================================================================
     IF (dic(i) > 0. .AND. dic(i) < 1.0e+4) THEN
!       Test to indicate if any of input variables are unreasonable
        IF (       sal(i) < 0.   &
             .OR.  alk(i) < 0.   &
             .OR.  dic(i) < 0.   &
             .OR.  sil(i) < 0.   &
             .OR. phos(i) < 0.   &
             .OR.  sal(i) > 1e+3 &
             .OR.  alk(i) > 1e+3 &
             .OR.  dic(i) > 1e+3 &
             .OR.  sil(i) > 1e+3 &
             .OR. phos(i) > 1e+3) THEN
           PRINT *, 'i, icount, tempot, sal,    alk,    dic,    sil,    phos =', &
                     i, icount, tempot, sal(i), alk(i), dic(i), sil(i), phos(i)
        ENDIF
!       Zero out any negative salinity, phosphate, silica, dic, and alk
        IF (sal(i) < 0.0) THEN
           ssal = 0.0
        ELSE
           ssal = sal(i)
        ENDIF
        IF (phos(i) < 0.0) THEN
           sphos = 0.0
        ELSE
           sphos = phos(i)
        ENDIF
        IF (sil(i) < 0.0) THEN
           ssil = 0.0
        ELSE
           ssil = sil(i)
        ENDIF
        IF (dic(i) < 0.0) THEN
          sdic = 0.0
        ELSE
          sdic = dic(i)
        ENDIF
        IF (alk(i) < 0.0) THEN
          salk = 0.0
        ELSE
          salk = alk(i)
        ENDIF

!       Atmospheric pressure
        Patmd(1) = DUAL_NUM(DBLE(Patm(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
!       Hydrostatic pressure (prb is in bars)
        prb = DUAL_NUM(DBLE(press) / 10.0d0,(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        Phydro_atm = prb%x_ad_ / 1.01325d0  ! convert hydrostatic pressure from bar to atm (1.01325 bar / atm)
!       Total pressure [atm]
        IF     (lcase(trim(opGAS)) == 'pzero') THEN
           Ptot = Patmd(1)%x_ad_               ! total pressure (in atm) = atmospheric pressure ONLY
        ELSEIF (lcase(trim(opGAS)) == 'ppot') THEN
           Ptot = Patmd(1)%x_ad_               ! total pressure (in atm) = atmospheric pressure ONLY
        ELSEIF (lcase(trim(opGAS)) == 'pinsitu') THEN
           Ptot = Patmd(1)%x_ad_ + Phydro_atm   ! total pressure (in atm) = atmospheric pressure + hydrostatic pressure
        ELSE
           PRINT *, "optGAS must be 'Pzero', 'Ppot', or 'Pinsitu'"
           STOP
        ENDIF

!       Salinity (in double precision and with derivative w/ respect to itelf)
        s(1) = DUAL_NUM(DBLE(ssal),(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,1.0D0/))

!       Temperature (Celsius) and its derivatives relative to input variables
!       (variable 't' used here just for calculation of constants)
        t(1) = DUAL_NUM(DBLE(temp(i)),(/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))

!       Get all equilibrium constants and total concentrations of SO4, F, B
!       and their derivatives with respect to temperature and salinity
        CALL constants_DNAD( K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa,     &
                              K1p, K2p, K3p, Ksi, St, Ft, Bt,            &
                              t, s, Patmd,                               &
                              depth(i), lat(i), 1,                       &
                              optT, optP, opB, opK1K2, opKf, opGAS       )

!       Compute in-situ density [kg/m^3]
!       and derivatives with respect to temperature and salinity
        drho_sw = rho_DNAD(s(1), tempis68, prb)

!       Either convert units of DIC and ALK (MODEL case) or not (DATA case)
        IF     (lcase(trim(optCON)) == 'mol/kg') THEN
!          No conversion:  drho = 1.
!          print *,'DIC and ALK already given in mol/kg (std DATA units)'
           drho = DUAL_NUM(1.0,(/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        ELSEIF (lcase(trim(optCON)) == 'mol/m3') THEN
!          Do conversion:
!          print *,"DIC and ALK given in mol/m^3 (std MODEL units)"
           drho = drho_sw
        ELSE
           PRINT *,"optCON must be either 'mol/kg' or 'mol/m3'"
           STOP
        ENDIF

!       Initialise ta, tc, pt and sit and their derivatives 
        ta  = DUAL_NUM(DBLE(salk),  (/1.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/)) / drho
        tc  = DUAL_NUM(DBLE(sdic),  (/0.0D0,1.0D0,0.0D0,0.0D0,0.0D0,0.0D0/)) / drho
        pt  = DUAL_NUM(DBLE(sphos), (/0.0D0,0.0D0,1.0D0,0.0D0,0.0D0,0.0D0/)) / drho
        sit = DUAL_NUM(DBLE(ssil),  (/0.0D0,0.0D0,0.0D0,1.0D0,0.0D0,0.0D0/)) / drho

!       Solve for pH and all other variables
!       ------------------------------------

!       [H+] (total scale) and its derivatives with respect to the 6 input variables, from the same solver as vars
        Hd = solve_at_general_DNAD(ta, tc, Bt(1),                                 &
                                   pt, sit,                                       &
                                   St(1), Ft(1),                                  &
                                   K0(1), K1(1), K2(1), Kb(1), Kw(1), Ks(1), Kf(1), K1p(1), K2p(1), K3p(1), Ksi(1) )

!       CO2*, HCO3-, and CO3-- in mol/kg (tc is already in mol/kg: divided by drho above)
        Dc    = Hd**2 + K1(1)*Hd + K1(1)*K2(1)
        co2d  = tc * Hd**2 / Dc
        hco3d = tc * K1(1) * Hd / Dc
        co3d  = tc * K1(1) * K2(1) / Dc

!       X = h * w, with w = -d(Anc)/dh the buffering slope of the non-carbonate alkalinity members, from the derivative of the
!       alkalinity equation of the solver itself, evaluated with zero DIC (see buffsun)
        eqn = equation_at_DNAD(zero, Hd, zero, Bt(1), pt, sit, St(1), Ft(1),          &
                               K0(1), K1(1), K2(1), Kb(1), Kw(1), Ks(1), Kf(1),       &
                               K1p(1), K2p(1), K3p(1), Ksi(1), dAdh)
        Xd = Hd * (-1.0d0 * dAdh)

!       Condensed Bolin sensitivity (see buffsun); its derivatives follow from the dual-number arithmetic
        Bed = 1.0d0 + co3d/co2d + (Xd*hco3d - 4.0d0*co3d*co3d) / (co2d*(hco3d + 4.0d0*co3d + Xd))

!       Save value and derivatives
        Be(i)         = REAL(Bed%x_ad_, kind=rx)
        Be_deriv(:,i) = SGLE(Bed%xp_ad_)

     ELSE

        Be(i)         = 1.e20_rx
        Be_deriv(:,i) = 1.e20_rx

     ENDIF

  END DO

  RETURN
END SUBROUTINE buffderiv
END MODULE mbuffderiv
