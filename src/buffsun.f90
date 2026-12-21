!> \file buffsun.f90
!! \BRIEF
!> Module with buffsun subroutine - compute the Bolin sensitivity Be and the Revelle factor Rf from DIC, Alk, T, S, P, nutrients
MODULE mbuffsun
  USE mlcase
CONTAINS
!>    Computes the Bolin sensitivity Be = d(DIC)/d[CO2*] and the classical Revelle factor Rf = DIC / ([CO2*] Be),
!!    both at constant total alkalinity, temperature, and salinity, as 1D arrays FROM
!!    temperature, salinity, pressure,
!!    total alkalinity (ALK), dissolved inorganic carbon (DIC),
!!    silica and phosphate concentrations (all 1-D arrays).
!!    This is the Fortran counterpart of buffsun() in the seacarb R package (Orr), which uses the condensed
!!    form common to Sundquist et al. (1979), Zeebe and Wolf-Gladrow (2001), Egleston et al. (2010),
!!    and Frankignoulle (1994), all corrected.
SUBROUTINE buffsun(Be, Rf,                                                       &
                temp, sal, alk, dic, sil, phos, Patm, depth, lat, N,             &
                optCON, optT, optP, optB, optK1K2, optKf, optGAS, optS, lon      )

  !   Purpose:
  !     Computes the Bolin sensitivity Be and the Revelle factor Rf (both dimensionless), as 1D arrays
  !     FROM:
  !     temperature, salinity, pressure,
  !     total alkalinity (ALK), dissolved inorganic carbon (DIC),
  !     silica and phosphate concentrations (also, all 1-D arrays)
  !
  !   Method:
  !     With s = [CO2*], b = [HCO3-], c = [CO3--] (all in mol/kg), and X = h*w, where h = [H+] on the total pH scale
  !     and w = -d(Anc)/dh is the buffering slope of all NON-carbonate members of the total alkalinity,
  !
  !        Be = 1 + c/s + (X*b - 4*c^2) / (s * (b + 4*c + X))
  !        Rf = DIC / (s * Be)
  !
  !     The slope w is taken from the derivative of the alkalinity equation that mocsy's own pH solver inverts
  !     (equation_at in phsolvers.f90, called with zero DIC). So w contains the borate, water, phosphate, silicate,
  !     sulfate, and fluoride terms exactly as they enter the solution for pH, whatever the pH-scale conventions
  !     of the solver. Ammonia and sulfide are not carried by mocsy and are therefore ignored.
  !     Setting X = 0 gives Be = 1 + b*c/(s*(b + 4*c)), the (incorrect) constant-carbonate-alkalinity case.
  !
  !   INPUT variables, options, and units: as in buffesm (and vars).
  !     alk, dic, sil, phos are in [eq/m^3] or [mol/m^3] with optCON = 'mol/m3' and in [eq/kg] or [mol/kg] with optCON = 'mol/kg'.
  !     Be and Rf are dimensionless, so their values do not depend on optCON.
  !
  !   OUTPUT variables:
  !     Be = d(DIC)/d[CO2*] at constant Alk, T, S  (Bolin sensitivity, dimensionless)
  !     Rf = (dpCO2/pCO2) / (dDIC/DIC) at constant Alk, T, S  (Revelle factor, dimensionless)

  USE msingledouble
  USE mconstants
  USE mvars
  USE mphsolvers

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
  !! concentration units for input (for alk, dic, sil, phos)
  CHARACTER(6), INTENT(in) :: optCON
  !> choose \b 'Tinsitu' for in situ temperature or \b 'Tpot' for potential temperature
  !>  \b 'Tcsv" for conservative temperature (in two last cases, in-situ Temp is computed, needed for models)
  CHARACTER(7), INTENT(in) :: optT
  !> for depth input, choose \b "db" for decibars (in situ pressure) or \b "m" for meters (pressure is computed, needed for models)
  CHARACTER(2), INTENT(in) :: optP
  !> for total boron, choose either \b 'u74' (Uppstrom, 1974) or \b 'l10' (Lee et al., 2010).
!f2py character*3 optional, intent(in) :: optB='u74'
  CHARACTER(3), OPTIONAL, INTENT(in) :: optB
  !> for Kf, choose either \b 'pf' (Perez & Fraga, 1987) or \b 'dg' (Dickson & Riley, 1979)
!f2py character*2 optional, intent(in) :: optKf='pf'
  CHARACTER(2), OPTIONAL, INTENT(in) :: optKf
  !> for K1,K2 choose either \b 'l' (Lueker et al., 2000) or \b 'm10' (Millero, 2010)
!f2py character*3 optional, intent(in) :: optK1K2='l'
  CHARACTER(3), OPTIONAL, INTENT(in) :: optK1K2
  !> for K0,fugacity coefficient choose either \b 'Ppot' (no pressure correction) or \b 'Pinsitu' (with pressure correction)
!f2py character*7 optional, intent(in) :: optGAS='Pinsitu'
  CHARACTER(7), OPTIONAL, INTENT(in) :: optGAS
  !> choose \b 'Sprc' for practical sal. (EOS-80, default) or \b 'Sabs' for absolute salinity (TEOS-10)
!f2py character*4 optional, intent(in) :: optS='Sprc'
  CHARACTER(4), OPTIONAL, INTENT(in) :: optS
  !> longitude <b>[degrees east]</b>
!!!f2py real(8) optional, intent(in), dimension(n) :: lon = -25.
  REAL(kind=rx), OPTIONAL, INTENT(in),    DIMENSION(N) :: lon
!f2py optional :: lon = -25.

! Output variables:
! -----------------
  !> Bolin sensitivity d(DIC)/d[CO2*] at constant Alk, T, S (dimensionless)
  REAL(kind=rx), INTENT(out), DIMENSION(N) :: Be
  !> Revelle factor, i.e., dpCO2/pCO2 / dDIC/DIC (dimensionless)
  REAL(kind=rx), INTENT(out), DIMENSION(N) :: Rf

! Local variables
! -----------------
  ! 1) Output from constants.f90:
  REAL(kind=r8), DIMENSION(N) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa
  REAL(kind=r8), DIMENSION(N) :: K1p, K2p, K3p, Ksi
  REAL(kind=r8), DIMENSION(N) :: St, Ft, Bt

  ! 2) Output from vars.f90:
  REAL(kind=rx), DIMENSION(N) :: ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
  ! practical salinity [psu] computed when absolute salinity is given
  REAL(kind=rx), DIMENSION(N) :: salprac

  ! 3) Other local variables
  REAL(kind=r8) :: h, w, X, s, b, c, DICkg, Ptkg, Sitkg, drho, eqn, dAdh
  INTEGER :: i
  CHARACTER(3) :: opB
  CHARACTER(2) :: opKf
  CHARACTER(3) :: opK1K2
  CHARACTER(7) :: opGAS
  CHARACTER(4) :: opS

! Set defaults for optional arguments (in Fortran 90)
! Note:  Optional arguments with f2py (python) are set above with
!        the !f2py statements that precede each type declaraion
  IF (PRESENT(optB)) THEN
    opB = optB
  ELSE
    opB = 'u74'
  ENDIF
  IF (PRESENT(optKf)) THEN
    opKf = optKf
  ELSE
    opKf = 'pf'
  ENDIF
  IF (PRESENT(optK1K2)) THEN
    opK1K2 = optK1K2
  ELSE
    opK1K2 = 'l'
  ENDIF
  IF (PRESENT(optGAS)) THEN
    opGAS = optGAS
  ELSE
    opGAS = 'Pinsitu'
  ENDIF
  IF (PRESENT(optS)) THEN
    opS = optS
  ELSE
    opS = 'Sprc'
  ENDIF

!  Compute carbonate system variables from DIC, ALK, T, S, nutrients, etc
!  -------------------------------------------------------------------------------------
  CALL vars_sprac(ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dic, sil, phos, Patm, depth, lat, N,                           &
             optCON, optT, optP, opB, opK1K2, opKf, opGAS, opS, lon, salprac      )

! Practical salinity is the input unless it is absolute salinity (optS = 'Sabs', converted in vars_sprac).
! Note: f2py changes the default 'Sprc' to lower case 'sprc', so do not test for 'Sprc' (that left salprac undefined
! when optS was not given in a call from python).
  IF (lcase(trim(opS)) /= 'sabs') THEN
     salprac = sal
  ENDIF

! Get equilibrium constants and total concentrations of SO4, F, B
! ------------------------------------------------------------------
  ! salprac is already practical salinity, so tell constants 'Sprc' (with 'Sabs' it would convert a second time)
  CALL constants(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa,           &
                 K1p, K2p, K3p, Ksi,                               &
                 St, Ft, Bt,                                       &
                 temp, salprac, Patm,                              &
                 depth, lat, N,                                    &
                 optT, optP, opB, opK1K2, opKf, opGAS, 'Sprc', lon    )

!  Compute Be and Rf
!  -----------------
   DO i=1,N
      IF (ph(i) .EQ. 1.e20_rx) THEN
         ! Missing input data, thus mask values
         Be(i) = 1.e20_rx
         Rf(i) = 1.e20_rx
      ELSE
         ! Concentrations from vars are in the units of the input (optCON); work in mol/kg
         IF (lcase(trim(optCON)) == 'mol/m3') THEN
            drho = DBLE(rhoSW(i))
         ELSE
            drho = 1.0d0
         ENDIF
         s     = DBLE(co2(i))  / drho
         b     = DBLE(hco3(i)) / drho
         c     = DBLE(co3(i))  / drho
         DICkg = DBLE(dic(i))  / drho
         Ptkg  = DBLE(phos(i)) / drho
         Sitkg = DBLE(sil(i))  / drho

         ! [H+] on the total scale, as solved by vars
         h = 10.0d0**(-DBLE(ph(i)))

         ! Slope of the non-carbonate alkalinity members: w = -d(Anc)/dh from the solver's own equation,
         ! evaluated with zero DIC so that the carbonate term drops out
         eqn = equation_at(0.0d0, h, 0.0d0, Bt(i), Ptkg, Sitkg, St(i), Ft(i),               &
                           K0(i), K1(i), K2(i), Kb(i), Kw(i), Ks(i), Kf(i),                  &
                           K1p(i), K2p(i), K3p(i), Ksi(i), dAdh)
         w = -dAdh
         X = h * w

         ! Condensed template, common to the four derivations
         Be(i) = REAL(1.0d0 + c/s + (X*b - 4.0d0*c*c) / (s*(b + 4.0d0*c + X)), kind=rx)
         Rf(i) = REAL(DICkg / (s * DBLE(Be(i))), kind=rx)
      ENDIF
   END DO

  RETURN
END SUBROUTINE buffsun
END MODULE mbuffsun
