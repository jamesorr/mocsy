!> \file buffderiv_an.f90
!! \BRIEF
!> Module with buffderiv_an subroutine - Bolin sensitivity Be and its partial derivatives, analytical (port of buffderiv of seacarb)
MODULE mbuffderiv_an
  USE mlcase
  PRIVATE :: be_core, fast_dK, be_general
  !> Switch for testing: when .TRUE., the general path (derivatives of the constants from constants_DNAD) is used
  !! even where the faster path with hand-coded derivatives of the constants would apply
  LOGICAL :: buffderiv_an_general = .FALSE.
CONTAINS
!>    Computes the Bolin sensitivity Be = d(DIC)/d[CO2*] (at constant Alk, T, and S) and its partial derivatives
!!    with respect to Alk, DIC, phosphate, silicate, temperature, and salinity, as 1D arrays FROM
!!    temperature, salinity, pressure,
!!    total alkalinity (ALK), dissolved inorganic carbon (DIC),
!!    silica and phosphate concentrations (all 1-D arrays).
!!    Same results and same options as buffderiv (automatic differentiation), but computed with analytical derivatives.
!!    Fortran port of the analytical derivatives of buffderiv() in the seacarb R package (Orr), extended to phosphate and
!!    silicate, to all the options of buffderiv, and to any depth.
!!    Two paths, chosen for each record:
!!      1) FAST PATH (about 3 times faster than buffderiv): optCON = 'mol/kg', optK1K2 = 'l', optT = 'Tinsitu' or 'Tpot',
!!         and pressure zero (surface, depth = 0). The derivatives of the equilibrium constants with respect to T and S are
!!         coded by hand. Any optB, optKf = 'dg' or 'pf', any optGAS and optS. For the fastest calculation, choose these
!!         options and call the routine for surface data only (records with pressure not zero are handled by path 2, record by
!!         record, so mixed input is fine but not fast);
!!      2) general path (about 1.2 to 1.4 times faster than buffderiv): all the other cases, i.e. optCON = 'mol/m3',
!!         optK1K2 = 'm10' or 'w14', optT = 'Tcsv', or any depth. The derivatives of the constants come from constants_DNAD
!!         (as in buffderiv) and the rest is analytical.
!!    Negative inputs are set to zero. With optS = 'Sabs' the derivatives are still with respect to practical salinity.
!!    With optT = 'Tcsv' salinity is taken as practical (optS = 'Sprc') for the conversion to in situ temperature.
SUBROUTINE buffderiv_an(Be, Be_deriv,                                              &
                temp, sal, alk, dic, sil, phos, Patm, depth, lat, N,             &
                optCON, optT, optP, optB, optK1K2, optKf, optGAS, optS, lon      )

  !   Purpose:
  !     Computes Be and its 6 partial derivatives, with respect to
  !         alk, dic, phosphate, silicate, temperature and salinity (in this order, as in derivauto and buffderiv)
  !     at constant values of the other five, as 1D arrays. Units: per [mol/kg] for alk, dic, phosphate, and silicate,
  !     per [degree C] for temperature, and per [psu] for salinity (practical salinity; with optS = 'Sabs' the
  !     derivative is still with respect to practical salinity).
  !
  !   Method:
  !     Be is the explicit function G(h, CT, K1, K2, X) of buffsun, with h = [H+] (total scale), CT = DIC, and X = h*w, where
  !     w = -d(Anc)/dh is the buffering slope of the non-carbonate members of the alkalinity. The alkalinity constraint
  !         F(h; T, S, CT, AT, Pt, Sit) = Ac(h, CT) + Anc(h) - AT = 0
  !     fixes h implicitly. By the implicit function theorem, for Y in {T, S, CT, AT, Pt, Sit}
  !         dBe/dY = G_Y + G_h * (-F_Y / F_h)
  !     and every term is an algebraic expression. The solver's pH is polished by 3 Newton steps on F so that Be and its
  !     derivatives follow from the same h to machine precision. dK/dT and dK/dS come from the logarithmic derivatives of the
  !     formulations of K1, K2 (Lueker et al., 2000), Kb (Dickson, 1990a), Kw (Millero, 1995), Ksi (Yao and Millero, 1995),
  !     K1p, K2p, K3p (Yao and Millero, 1995), Ks (Dickson, 1990b), and Kf (Dickson and Riley, 1979, or Perez and Fraga, 1987, both on the free scale), as in dlnK.R of
  !     seacarb (which has Kf of Dickson and Riley only; the Perez and Fraga derivatives are new). The sulfate term follows mocsy's own
  !     equation_at, which uses the free-scale Ks (seacarb uses Ks*aphscale there), so its derivatives were derived
  !     again (with sympy). Ammonia and sulfide are not carried by mocsy and are ignored. The routine checks that its
  !     alkalinity equals equation_at of the solver at the polished h.
  !
  !   INPUT variables and options: as in buffsun (alk, dic, sil, phos in mol/kg).
  !
  !   OUTPUT variables:
  !     Be       = d(DIC)/d[CO2*] at constant Alk, T, S  (Bolin sensitivity, dimensionless)
  !     Be_deriv = (6,N) array with the partial derivatives of Be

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
  !> choose \b 'Tinsitu' for in situ temperature, \b 'Tpot' for potential temperature, or \b 'Tcsv' for conservative temperature
  !! (in the two last cases, in-situ Temp is computed, needed for models). The fast path needs 'Tinsitu' or 'Tpot'.
  CHARACTER(7), INTENT(in) :: optT
  !> for depth input, choose \b "db" for decibars (in situ pressure) or \b "m" for meters (pressure is computed, needed for models)
  CHARACTER(2), INTENT(in) :: optP
  !> for total boron, choose either \b 'u74' (Uppstrom, 1974) [default] or \b 'l10' (Lee et al., 2010).
!f2py character*3 optional, intent(in) :: optB='u74'
  CHARACTER(3), OPTIONAL, INTENT(in) :: optB
  !> for Kf, choose either \b 'pf' (Perez & Fraga, 1987) or \b 'dg' (Dickson & Riley, 1979)
!f2py character*2 optional, intent(in) :: optKf='pf'
  CHARACTER(2), OPTIONAL, INTENT(in) :: optKf
  !> for K1,K2 choose either \b 'l' (Lueker et al., 2000) [default], \b 'm10' (Millero, 2010), or \b 'w14' (Waters et al., 2014)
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
  !> partial derivatives of Be with respect to alk, dic, phosphate, silicate (per mol/kg), temperature (per degree C), salinity (per psu)
  REAL(kind=rx), INTENT(out), DIMENSION(6,N) :: Be_deriv

! Local variables
! -----------------
  ! 1) Output from constants.f90 (fast path only):
  REAL(kind=r8), DIMENSION(N) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa
  REAL(kind=r8), DIMENSION(N) :: K1p, K2p, K3p, Ksi
  REAL(kind=r8), DIMENSION(N) :: St, Ft, Bt

  ! 2) Output from vars.f90:
  REAL(kind=rx), DIMENSION(N) :: ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
  ! practical salinity [psu] computed when absolute salinity is given
  REAL(kind=rx), DIMENSION(N) :: salprac

  ! 3) Other local variables
  REAL(kind=r8) :: h, hp, Bev, dB(6), resid, eqn, TK, dKin(2,13), ak, ck, pk, sk
  LOGICAL :: fastopt, kfpf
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

!  Check the options (the others are checked in vars_sprac and constants_DNAD)
  IF (lcase(trim(optCON)) /= 'mol/kg' .AND. lcase(trim(optCON)) /= 'mol/m3') THEN
     PRINT *, "buffderiv_an: optCON must be either 'mol/kg' or 'mol/m3'"
     STOP 1
  ENDIF
  IF (lcase(trim(optT)) /= 'tinsitu' .AND. lcase(trim(optT)) /= 'tpot' .AND. lcase(trim(optT)) /= 'tcsv') THEN
     PRINT *, "buffderiv_an: optT must be either 'Tpot', 'Tinsitu', or 'Tcsv'"
     STOP 1
  ENDIF
  IF (lcase(trim(opK1K2)) /= 'l' .AND. lcase(trim(opK1K2)) /= 'm10' .AND. lcase(trim(opK1K2)) /= 'w14') THEN
     PRINT *, "buffderiv_an: optK1K2 must be either 'l', 'm10', or 'w14'"
     STOP 1
  ENDIF

!  The fast path needs: mol/kg, K1 and K2 of Lueker et al., and (checked for each record) pressure zero
  kfpf    = lcase(trim(opKf)) == 'pf'
  fastopt = (.NOT. buffderiv_an_general) .AND. lcase(trim(optCON)) == 'mol/kg' .AND. lcase(trim(opK1K2)) == 'l' &
            .AND. lcase(trim(optT)) /= 'tcsv' .AND. (lcase(trim(opKf)) == 'dg' .OR. lcase(trim(opKf)) == 'pf')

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

! Fast path only: equilibrium constants and total concentrations of SO4, F, B
! ------------------------------------------------------------------
  IF (fastopt) THEN
! salprac is already practical salinity, so tell constants 'Sprc' (with 'Sabs' it would convert a second time)
  CALL constants(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa,           &
                 K1p, K2p, K3p, Ksi,                               &
                 St, Ft, Bt,                                       &
                 temp, salprac, Patm,                              &
                 depth, lat, N,                                    &
                 optT, optP, opB, opK1K2, opKf, opGAS, 'Sprc', lon    )
  ENDIF

!  Compute Be and its derivatives
!  ------------------------------
   DO i=1,N
      IF (ph(i) .EQ. 1.e20_rx) THEN
         ! Missing input data, so mask values
         Be(i) = 1.e20_rx
         Be_deriv(:,i) = 1.e20_rx
      ELSEIF (fastopt .AND. ABS(p(i)) <= 1.0e-6_rx) THEN
         ! Fast path. Negative inputs are set to zero, as in vars and buffderiv. [H+] on the total scale, as solved by vars
         h = 10.0d0**(-DBLE(ph(i)))
         ! In situ temperature (ITS-90, as in constants) in K (at pressure zero, tempis = Tpot when optT = 'Tpot')
         TK = DBLE(tempis(i)) + 273.15d0
         CALL fast_dK(TK, MAX(DBLE(salprac(i)), 0.0d0), K1(i), K2(i), Kb(i), Kw(i), Ks(i), Kf(i), K1p(i), K2p(i),  &
                      K3p(i), Ksi(i), St(i), Ft(i), Bt(i), kfpf, dKin)
         ak = MAX(DBLE(alk(i)), 0.0d0) ; ck = MAX(DBLE(dic(i)), 0.0d0)
         pk = MAX(DBLE(phos(i)), 0.0d0) ; sk = MAX(DBLE(sil(i)), 0.0d0)
         CALL be_core(h, ck, ak, pk, sk,                                                                      &
                      K1(i), K2(i), Kb(i), Kw(i), Ks(i), Kf(i), K1p(i), K2p(i), K3p(i), Ksi(i),            &
                      St(i), Ft(i), Bt(i), dKin, Bev, dB, resid, hp)
         ! The alkalinity used here must be the one that the pH solver inverts (compared at the same, polished, h)
         eqn = equation_at(ak, hp, ck, Bt(i), pk, sk, St(i), Ft(i),                                           &
                           K0(i), K1(i), K2(i), Kb(i), Kw(i), Ks(i), Kf(i), K1p(i), K2p(i), K3p(i), Ksi(i))
         IF (ABS(resid - eqn) > 1.0d-12 * MAX(ak, 1.0d-9) .OR. ABS(resid) > 1.0d-12 * MAX(ak, 1.0d-9)) THEN
            PRINT *, 'buffderiv_an: internal inconsistency in the alkalinity equation at record', i
            PRINT *, '   residual, equation_at:', resid, eqn
            STOP 1
         ENDIF
         Be(i) = REAL(Bev, kind=rx)
         Be_deriv(:,i) = REAL(dB, kind=rx)
      ELSE
         ! General path
         CALL be_general(temp(i), MAX(salprac(i), 0.0_rx), MAX(alk(i), 0.0_rx), MAX(dic(i), 0.0_rx), MAX(sil(i), 0.0_rx),   &
                         MAX(phos(i), 0.0_rx), Patm(i), depth(i), lat(i),   &
                         optCON, optT, optP, opB, opK1K2, opKf, opGAS, 10.0d0**(-DBLE(ph(i))), Bev, dB)
         Be(i) = REAL(Bev, kind=rx)
         Be_deriv(:,i) = REAL(dB, kind=rx)
      ENDIF
   END DO

  RETURN
END SUBROUTINE buffderiv_an

!> Core of buffderiv_an for one record, with all quantities in mol/kg and K's from mocsy's constants (total scale, except Ks free)
SUBROUTINE be_core(h0, CT, ALKv, Ptv, Sitv,                                         &
                   K1, K2, Kb, Kw, Ks, Kfa, K1p, K2p, K3p, Ksi, ST, FT, BOR,        &
                   dKin, Be, dBe, resid, hout)
!  Be and its 6 partial derivatives for given [H+] (polished here), concentrations in mol/kg, constants K (Ks free scale,
!  Kfa total scale, as stored by constants), and their derivatives dKin(k,j) with respect to T (k = 1) and S (k = 2):
!  j = 1 K1, 2 K2, 3 Kb, 4 Kw, 5 Ksi, 6 K1p, 7 K2p, 8 K3p, 9 Ks, 10 Kfa, 11 BOR, 12 ST, 13 FT.
!  The derivatives dBe(1:4) are per mol/kg; dBe(5), dBe(6) are per unit of the variables that dKin is derived from.
  USE msingledouble
  IMPLICIT NONE
  REAL(kind=r8), INTENT(in)  :: h0, CT, ALKv, Ptv, Sitv
  REAL(kind=r8), INTENT(in)  :: K1, K2, Kb, Kw, Ks, Kfa, K1p, K2p, K3p, Ksi, ST, FT, BOR
  REAL(kind=r8), INTENT(in)  :: dKin(2,13)
  REAL(kind=r8), INTENT(out) :: Be, dBe(6), resid, hout

  INTEGER, PARAMETER :: npolish = 3
  REAL(kind=r8) :: h, Kf, aph
  REAL(kind=r8) :: Dc, Nc, Ac, CO2, HCO3, CO3
  REAL(kind=r8) :: DP, NP, DP_h, NP_h, DP_hh, NP_hh, Ap, wPO, wPO_h
  REAL(kind=r8) :: NP_1, DP_1, NP_h1, DP_h1, NP_2, DP_2, NP_h2, DP_h2, NP_3, DP_3, NP_h3, DP_h3
  REAL(kind=r8) :: dAp_dK1p, dAp_dK2p, dAp_dK3p, dwPO_dK1p, dwPO_dK2p, dwPO_dK3p
  REAL(kind=r8) :: D1, D2, D3, Ah, wA, wA_h
  REAL(kind=r8) :: dAh_dKs, dAh_dKf, dAh_dST, dAh_dFT, dwA_dKs, dwA_dKf, dwA_dST, dwA_dFT
  REAL(kind=r8) :: ASi, wSi, wSi_h, Anc, w, w_h, X
  REAL(kind=r8) :: r1, r2, alpha, beta, gam, dlt, Q, G_CO2, G_beta, G_gam, G_X, dCO2_dh, dX_dh, G_h, G_CT
  REAL(kind=r8) :: dCO2_dK1, dCO2_dK2, GK1, GK2, F_h, F_CT, dAc_dK1, dAc_dK2
  REAL(kind=r8) :: dX_dKw, dAnc_dKw, dX_dKb, dAnc_dKb, dX_dBOR, dAnc_dBOR, dX_dKsi, dAnc_dKsi
  REAL(kind=r8) :: dX_dK1p, dX_dK2p, dX_dK3p
  ! Derivatives of the constants (k = 1: temperature, k = 2: salinity)
  REAL(kind=r8), DIMENSION(2) :: dK1, dK2, dKb, dKw, dKsi, dK1p, dK2p, dK3p, dKs, dKf, dBOR, dSTk, dFTk
  REAL(kind=r8), DIMENSION(2) :: dAh_dY, dwA_dY, G_Y, F_Y
  REAL(kind=r8) :: dX_dY, dh_dY
  INTEGER :: it, k

  h = h0
  aph = 1.0d0 + ST/Ks
  Kf  = Kfa / aph                  ! free-scale Kf (mocsy's Kf is on the total scale)

! ---- 1) polish h with Newton steps on F(h) = Ac + Anc - ALK (F_h is needed anyway)
  DO it = 0, npolish
     Dc  = h**2 + K1*h + K1*K2
     Ac  = CT*(K1*h + 2.0d0*K1*K2)/Dc
     DP  = h**3 + K1p*h**2 + K1p*K2p*h + K1p*K2p*K3p
     NP  = K1p*K2p*h + 2.0d0*K1p*K2p*K3p - h**3
     DP_h = 3.0d0*h**2 + 2.0d0*K1p*h + K1p*K2p
     NP_h = K1p*K2p - 3.0d0*h**2
     Ap  = Ptv*NP/DP
     wPO  = Ptv*(NP*DP_h - NP_h*DP)/DP**2
     Ah  = -h/aph - ST*h/(Ks + h) - FT*h/(Kfa + h)
     wA  = 1.0d0/aph + ST*Ks/(Ks + h)**2 + FT*Kfa/(Kfa + h)**2
     ASi = Sitv*Ksi/(Ksi + h)
     wSi = Sitv*Ksi/(Ksi + h)**2
     Anc = BOR*Kb/(Kb + h) + Kw/h + ASi + Ap + Ah
     w   = wA + Kw/h**2 + BOR*Kb/(Kb + h)**2 + wSi + wPO
     F_h = -CT*K1*(h**2 + 4.0d0*K2*h + K1*K2)/Dc**2 - w
     resid = Ac + Anc - ALKv
     IF (it < npolish) h = h - resid/F_h
  END DO

! ---- 2) speciation, w, and X at the polished h
  hout = h
  CO2  = CT*h**2/Dc
  HCO3 = CT*K1*h/Dc
  CO3  = CT*K1*K2/Dc
  Nc   = K1*h + 2.0d0*K1*K2

  ! phosphate
  DP_hh = 6.0d0*h + 2.0d0*K1p
  NP_hh = -6.0d0*h
  wPO_h  = Ptv*((NP*DP_hh - NP_hh*DP)*DP - 2.0d0*(NP*DP_h - NP_h*DP)*DP_h)/DP**3
  NP_1 = K2p*h + 2.0d0*K2p*K3p ; DP_1 = h**2 + K2p*h + K2p*K3p ; NP_h1 = K2p ; DP_h1 = 2.0d0*h + K2p
  NP_2 = K1p*h + 2.0d0*K1p*K3p ; DP_2 = K1p*h + K1p*K3p        ; NP_h2 = K1p ; DP_h2 = K1p
  NP_3 = 2.0d0*K1p*K2p         ; DP_3 = K1p*K2p                ; NP_h3 = 0.0d0 ; DP_h3 = 0.0d0
  dAp_dK1p = Ptv*(NP_1*DP - NP*DP_1)/DP**2
  dAp_dK2p = Ptv*(NP_2*DP - NP*DP_2)/DP**2
  dAp_dK3p = Ptv*(NP_3*DP - NP*DP_3)/DP**2
  dwPO_dK1p = Ptv*((NP_1*DP_h + NP*DP_h1 - NP_h1*DP - NP_h*DP_1)*DP - 2.0d0*(NP*DP_h - NP_h*DP)*DP_1)/DP**3
  dwPO_dK2p = Ptv*((NP_2*DP_h + NP*DP_h2 - NP_h2*DP - NP_h*DP_2)*DP - 2.0d0*(NP*DP_h - NP_h*DP)*DP_2)/DP**3
  dwPO_dK3p = Ptv*((NP_3*DP_h + NP*DP_h3 - NP_h3*DP - NP_h*DP_3)*DP - 2.0d0*(NP*DP_h - NP_h*DP)*DP_3)/DP**3

  ! sulfate, fluoride, and proton block, exactly as in mocsy's equation_at (free-scale Ks in the sulfate term)
  wA_h = -2.0d0*ST*Ks/(Ks + h)**3 - 2.0d0*FT*Kfa/(Kfa + h)**3
  D1 = Kf*(Ks + ST) + Ks*h        ! = Ks*(Kfa + h)
  D2 = Ks + h
  D3 = Ks + ST
  dAh_dKs = -FT*Kf*ST*h/D1**2 + ST*h/D2**2 - ST*h/D3**2
  dAh_dKf =  FT*Ks*h*D3/D1**2
  dAh_dST =  FT*Kf*h/(Ks*(Kfa + h)**2) - h/D2 + h/(Ks*aph**2)
  dAh_dFT = -Ks*h/D1
  dwA_dKs =  FT*Kf**2*Ks*ST/D1**3 + FT*Kf**2*ST**2/D1**3 - FT*Kf*Ks*ST*h/D1**3 - Ks*ST/D2**3 + ST*h/D2**3 + ST/D3**2
  dwA_dKf =  FT*Ks*D3*(-Kf*D3 + Ks*h)/D1**3
  dwA_dST = -FT*Kf**2*Ks**2/D1**3 - FT*Kf**2*Ks*ST/D1**3 + FT*Kf*Ks**2*h/D1**3 + Ks/D2**2 - Ks/D3**2
  dwA_dFT =  Kf*Ks*D3/D1**2

  ! silicate (monoprotic, as in mocsy)
  wSi_h = -2.0d0*Sitv*Ksi/(Ksi + h)**3

  w_h = wA_h - 2.0d0*Kw/h**3 - 2.0d0*BOR*Kb/(Kb + h)**3 + wSi_h + wPO_h
  X   = h*w

  dX_dKw  = 1.0d0/h                                  ; dAnc_dKw  = 1.0d0/h
  dX_dKb  = h*BOR*(h - Kb)/(Kb + h)**3               ; dAnc_dKb  = BOR*h/(Kb + h)**2
  dX_dBOR = h*Kb/(Kb + h)**2                         ; dAnc_dBOR = Kb/(Kb + h)
  dX_dKsi = h*Sitv*(h - Ksi)/(Ksi + h)**3            ; dAnc_dKsi = Sitv*h/(Ksi + h)**2
  dX_dK1p = h*dwPO_dK1p
  dX_dK2p = h*dwPO_dK2p
  dX_dK3p = h*dwPO_dK3p

! ---- 3) derivatives of the constants with respect to T and S (k = 1, 2), from the caller
  dK1  = dKin(:,1)  ; dK2  = dKin(:,2)  ; dKb  = dKin(:,3)  ; dKw  = dKin(:,4)  ; dKsi = dKin(:,5)
  dK1p = dKin(:,6)  ; dK2p = dKin(:,7)  ; dK3p = dKin(:,8)  ; dKs  = dKin(:,9)
  dBOR = dKin(:,11) ; dSTk = dKin(:,12) ; dFTk = dKin(:,13)
  ! The formulas above use Kf on the free scale; the stored Kfa = Kf*aph is on the total scale (aph = 1 + ST/Ks)
  dKf = (dKin(:,10) - Kf*(dSTk/Ks - ST*dKs/Ks**2)) / aph

  DO k = 1, 2
     dAh_dY(k) = dAh_dKs*dKs(k) + dAh_dKf*dKf(k) + dAh_dST*dSTk(k) + dAh_dFT*dFTk(k)
     dwA_dY(k) = dwA_dKs*dKs(k) + dwA_dKf*dKf(k) + dwA_dST*dSTk(k) + dwA_dFT*dFTk(k)
  END DO

! ---- 4) Be and the partial derivatives of G
  r1    = K1/h
  r2    = K1*K2/h**2
  alpha = r1 + r2
  beta  = r1 + 2.0d0*r2
  gam   = r1 + 4.0d0*r2
  dlt   = r1 + 8.0d0*r2
  Q     = CO2*gam + X
  Be = 1.0d0 + CO3/CO2 + (X*HCO3 - 4.0d0*CO3**2)/(CO2*(HCO3 + 4.0d0*CO3 + X))

  G_CO2  = -beta**2*X/Q**2
  G_beta = -2.0d0*CO2*beta/Q
  G_gam  =  CO2**2*beta**2/Q**2
  G_X    =  CO2*beta**2/Q**2
  dCO2_dh = CO2**2*beta/(h*CT)
  dX_dh   = w + h*w_h
  G_h  = G_CO2*dCO2_dh - beta/h + G_beta*(-gam/h) + G_gam*(-dlt/h) + G_X*dX_dh
  G_CT = G_CO2*CO2/CT
  dCO2_dK1 = -CO2*(h + K2)/Dc
  dCO2_dK2 = -CO2*K1/Dc
  GK1 = G_CO2*dCO2_dK1 + alpha/K1 + G_beta*beta/K1   + G_gam*gam/K1
  GK2 = G_CO2*dCO2_dK2 + r2/K2    + G_beta*(2.0d0*r2/K2) + G_gam*(4.0d0*r2/K2)

  ! partials of the alkalinity constraint
  F_h  = -CT*K1*(h**2 + 4.0d0*K2*h + K1*K2)/Dc**2 - w
  dAc_dK1 = CT*((h + 2.0d0*K2)*Dc - Nc*(h + K2))/Dc**2
  dAc_dK2 = CT*K1*(2.0d0*Dc - Nc)/Dc**2
  F_CT = Ac/CT

  DO k = 1, 2
     G_Y(k) = GK1*dK1(k) + GK2*dK2(k) + G_X*(dX_dKw*dKw(k) + dX_dKb*dKb(k) + dX_dBOR*dBOR(k) +   &
              dX_dKsi*dKsi(k) + dX_dK1p*dK1p(k) + dX_dK2p*dK2p(k) + dX_dK3p*dK3p(k) + h*dwA_dY(k))
     F_Y(k) = dAc_dK1*dK1(k) + dAc_dK2*dK2(k) + dAnc_dKw*dKw(k) + dAnc_dKb*dKb(k) + dAnc_dBOR*dBOR(k) +  &
              dAnc_dKsi*dKsi(k) + dAp_dK1p*dK1p(k) + dAp_dK2p*dK2p(k) + dAp_dK3p*dK3p(k) + dAh_dY(k)
  END DO

! ---- 5) assemble (order: alk, dic, phosphate, silicate, temperature, salinity)
  dBe(1) = G_h*(1.0d0/F_h)                                   ! dBe/dAlk
  dBe(2) = G_CT + G_h*(-F_CT/F_h)                            ! dBe/dDIC
  dX_dY  = h*(NP*DP_h - NP_h*DP)/DP**2                       ! explicit dependence of X on Pt, per mol/kg
  dh_dY  = -(NP/DP)/F_h
  dBe(3) = G_X*dX_dY + G_h*dh_dY                             ! dBe/dPt
  dX_dY  = h*Ksi/(Ksi + h)**2
  dh_dY  = -(Ksi/(Ksi + h))/F_h
  dBe(4) = G_X*dX_dY + G_h*dh_dY                             ! dBe/dSit
  dBe(5) = G_Y(1) + G_h*(-F_Y(1)/F_h)                        ! dBe/dT
  dBe(6) = G_Y(2) + G_h*(-F_Y(2)/F_h)                        ! dBe/dS

END SUBROUTINE be_core

!> Derivatives of the constants with respect to T [degree C] and S [psu], coded by hand for K1 and K2 of Lueker et al. (2000),
!! Kb, Kw, Ks, Ksi, K1p, K2p, K3p, and Kf ('dg' or 'pf'), as in dlnK.R of seacarb. Output in the layout of dKin of be_core.
SUBROUTINE fast_dK(TK, S, K1, K2, Kb, Kw, Ks, Kfa, K1p, K2p, K3p, Ksi, ST, FT, BOR, kfpf, dKout)
  USE msingledouble
  IMPLICIT NONE
  REAL(kind=r8), INTENT(in)  :: TK, S
  REAL(kind=r8), INTENT(in)  :: K1, K2, Kb, Kw, Ks, Kfa, K1p, K2p, K3p, Ksi, ST, FT, BOR
  LOGICAL, INTENT(in) :: kfpf    ! .TRUE.: Kf of Perez and Fraga (1987), .FALSE.: Kf of Dickson and Riley (1979)
  REAL(kind=r8), INTENT(out) :: dKout(2,13)

  REAL(kind=r8) :: aph, Kf
  REAL(kind=r8) :: ln10, sqS, lnTK, Io, sqIo, dIo_dS, dlgS_dS, tb1, dtb1_dS, A_, B_, Bsi
  REAL(kind=r8) :: K1_T, K1_S, K2_T, K2_S, Kb_T, Kb_S, Ks_T, Ks_S, Kf_T, Kf_S, Kw_T, Kw_S, Ksi_T, Ksi_S
  REAL(kind=r8) :: K1p_T, K1p_S, K2p_T, K2p_S, K3p_T, K3p_S
  REAL(kind=r8) :: U, V, dST_dS, dFT_dS, dU_dT, dV_dT, dU_dS, dV_dS, Sig_T, Sig_S
  REAL(kind=r8), DIMENSION(2) :: dK1, dK2, dKb, dKw, dKsi, dK1p, dK2p, dK3p, dKs, dKf, dBOR, dSTk, dFTk

  aph = 1.0d0 + ST/Ks
  Kf  = Kfa / aph                  ! free-scale Kf (mocsy's Kf is on the total scale)

! ---- 3) logarithmic derivatives of the constants (as in dlnK.R of seacarb; Ks and Kf free scale)
  ln10 = LOG(10.0d0) ; sqS = SQRT(S) ; lnTK = LOG(TK)
  Io = 19.924d0*S/(1000.0d0 - 1.005d0*S) ; sqIo = SQRT(Io)
  dIo_dS  = 19.924d0*1000.0d0/(1000.0d0 - 1.005d0*S)**2
  dlgS_dS = -0.001005d0/(1.0d0 - 0.001005d0*S)

  K1_T = ln10*(3633.86d0/TK**2 - 9.67770d0/TK)
  K1_S = ln10*(0.011555d0 - 2.0d0*0.0001152d0*S)
  K2_T = ln10*(471.78d0/TK**2 + 3.16967d0/TK)
  K2_S = ln10*(0.01781d0 - 2.0d0*0.0001122d0*S)

  tb1     = -8966.90d0 - 2890.53d0*sqS - 77.942d0*S + 1.728d0*S**1.5d0 - 0.0996d0*S*S
  dtb1_dS = -2890.53d0*0.5d0/sqS - 77.942d0 + 1.728d0*1.5d0*sqS - 0.1992d0*S
  Kb_T = -tb1/TK**2 + (-24.4344d0 - 25.085d0*sqS - 0.2474d0*S)/TK + 0.053105d0*sqS
  Kb_S = dtb1_dS/TK + 137.1942d0*0.5d0/sqS + 1.62142d0 + (-25.085d0*0.5d0/sqS - 0.2474d0)*lnTK + 0.053105d0*0.5d0/sqS*TK

  A_ = -13856.0d0/TK + 324.57d0 - 47.986d0*lnTK
  B_ =  35474.0d0/TK - 771.54d0 + 114.723d0*lnTK
  Ks_T = 4276.1d0/TK**2 - 23.093d0/TK + (13856.0d0/TK**2 - 47.986d0/TK)*sqIo +                &
         (-35474.0d0/TK**2 + 114.723d0/TK)*Io + (2698.0d0/TK**2)*Io*sqIo - (1776.0d0/TK**2)*Io*Io
  Ks_S = (A_*0.5d0/sqIo + B_ + (-2698.0d0/TK)*1.5d0*sqIo + (1776.0d0/TK)*2.0d0*Io)*dIo_dS + dlgS_dS

  IF (kfpf) THEN
     ! Perez and Fraga (1987), free scale: ln Kf = 874/TK - 9.68 + 0.111*sqrt(S)
     Kf_T = -874.0d0/TK**2
     Kf_S = 0.111d0*0.5d0/sqS
  ELSE
     ! Dickson and Riley (1979), free scale: ln Kf = 1590.2/TK - 12.641 + 1.525*sqrt(Io) + ln(1 - 0.001005*S)
     Kf_T = -1590.2d0/TK**2
     Kf_S = 1.525d0*0.5d0/sqIo*dIo_dS + dlgS_dS
  ENDIF

  dST_dS = 0.14d0/96.062d0/1.80655d0
  dFT_dS = 6.7d-5/18.9984d0/1.80655d0
  U  = aph
  V  = U + FT/Kf
  dU_dT = -(ST/Ks)*Ks_T
  dV_dT = dU_dT - (FT/Kf)*Kf_T
  dU_dS = dST_dS/Ks - (ST/Ks)*Ks_S
  dV_dS = dU_dS + dFT_dS/Kf - (FT/Kf)*Kf_S
  Sig_T = dU_dT/U - dV_dT/V
  Sig_S = dU_dS/U - dV_dS/V

  Kw_T = 13847.26d0/TK**2 - 23.6521d0/TK + (-118.67d0/TK**2 + 1.0495d0/TK)*sqS
  Kw_S = (118.67d0/TK - 5.977d0 + 1.0495d0*lnTK)*0.5d0/sqS - 0.01615d0

  Bsi   = -8904.2d0 - 458.79d0*sqIo + 188.74d0*Io - 12.1652d0*Io*Io
  Ksi_T = -Bsi/TK**2 - 19.334d0/TK
  Ksi_S = (3.5913d0*0.5d0/sqIo - 1.5998d0 + 2.0d0*0.07871d0*Io +                              &
           (-458.79d0*0.5d0/sqIo + 188.74d0 - 2.0d0*12.1652d0*Io)/TK)*dIo_dS + dlgS_dS

  K1p_T = 4576.752d0/TK**2 - 18.453d0/TK + (106.736d0/TK**2)*sqS + (0.65643d0/TK**2)*S
  K1p_S = (-106.736d0/TK + 0.69171d0)*0.5d0/sqS + (-0.65643d0/TK - 0.01844d0)
  K2p_T = 8814.715d0/TK**2 - 27.927d0/TK + (160.34d0/TK**2)*sqS + (-0.37335d0/TK**2)*S
  K2p_S = (-160.34d0/TK + 1.3566d0)*0.5d0/sqS + (0.37335d0/TK - 0.05778d0)
  K3p_T = 3070.75d0/TK**2 + (-17.27039d0/TK**2)*sqS + (44.99486d0/TK**2)*S
  K3p_S = (17.27039d0/TK + 2.81197d0)*0.5d0/sqS + (-44.99486d0/TK - 0.09984d0)

  ! d/dT of the constants per degree C (mocsy's constants use T on the ITS-90 scale, tk = 273.15 + tempis)
  dK1(1)  = K1*K1_T                       ; dK1(2)  = K1*K1_S
  dK2(1)  = K2*K2_T                       ; dK2(2)  = K2*K2_S
  dKb(1)  = Kb*Kb_T                       ; dKb(2)  = Kb*Kb_S
  dKw(1)  = Kw*(Kw_T + Sig_T)             ; dKw(2)  = Kw*(Kw_S + Sig_S)
  dKsi(1) = Ksi*(Ksi_T + Sig_T)           ; dKsi(2) = Ksi*(Ksi_S + Sig_S)
  dK1p(1) = K1p*(K1p_T + Sig_T)           ; dK1p(2) = K1p*(K1p_S + Sig_S)
  dK2p(1) = K2p*(K2p_T + Sig_T)           ; dK2p(2) = K2p*(K2p_S + Sig_S)
  dK3p(1) = K3p*(K3p_T + Sig_T)           ; dK3p(2) = K3p*(K3p_S + Sig_S)
  dKs(1)  = Ks*Ks_T                       ; dKs(2)  = Ks*Ks_S
  dKf(1)  = Kf*Kf_T                       ; dKf(2)  = Kf*Kf_S
  dBOR(1) = 0.0d0                              ; dBOR(2) = BOR/S
  dSTk(1) = 0.0d0                              ; dSTk(2) = dST_dS
  dFTk(1) = 0.0d0                              ; dFTk(2) = dFT_dS


  ! stored Kfa = Kf*aph (total scale): d(Kfa) = aph*dKf + Kf*d(aph)
  dKout(:,1) = dK1  ; dKout(:,2) = dK2  ; dKout(:,3) = dKb  ; dKout(:,4) = dKw  ; dKout(:,5) = dKsi
  dKout(:,6) = dK1p ; dKout(:,7) = dK2p ; dKout(:,8) = dK3p ; dKout(:,9) = dKs
  dKout(:,10) = aph*dKf + Kf*(dSTk/Ks - ST*dKs/Ks**2)
  dKout(:,11) = dBOR ; dKout(:,12) = dSTk ; dKout(:,13) = dFTk

END SUBROUTINE fast_dK

!> General path for one record: the constants and their derivatives with respect to T and S come from constants_DNAD
!! (as in buffderiv, so all its options and any depth), the concentrations are converted with the density when optCON =
!! 'mol/m3' (derivatives of the density with respect to T and S from rho_DNAD), and the rest is analytical (be_core).
!! h0 is [H+] (total scale) from vars, polished in be_core. The derivatives are per unit of the inputs (concentrations
!! in optCON units, input temperature, and practical salinity).
SUBROUTINE be_general(temp, sal, alk, dic, sil, phos, Patm, depth, lat,                       &
                      optCON, optT, optP, opB, opK1K2, opKf, opGAS, h0, Be, dBe)
  USE msingledouble
  USE mconstants
  USE mp80
  USE mrho
  USE msw_temp
  USE mphsolvers
  USE Dual_Num_Auto_Diff
  IMPLICIT NONE
  REAL(kind=rx), INTENT(in) :: temp, sal, alk, dic, sil, phos, Patm, depth, lat
  CHARACTER(6), INTENT(in) :: optCON
  CHARACTER(7), INTENT(in) :: optT, opGAS
  CHARACTER(2), INTENT(in) :: optP, opKf
  CHARACTER(3), INTENT(in) :: opB, opK1K2
  REAL(kind=r8), INTENT(in)  :: h0
  REAL(kind=r8), INTENT(out) :: Be, dBe(6)

  REAL(kind=rx) :: press
  REAL(kind=rx), DIMENSION(1) :: dep1, lat1
  TYPE(DUAL_NUM) :: tempot, tempot68, tempis68, tempis, drho_sw, prb, pd
  TYPE(DUAL_NUM), DIMENSION(1) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt
  TYPE(DUAL_NUM), DIMENSION(1) :: Patmd, t, s
  TYPE(DUAL_NUM), PARAMETER :: zero = DUAL_NUM(0d0, (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
  REAL(kind=r8) :: dens, drhoT, drhoS, c(4), dB(6), dKin(2,13), resid, hp, eqn

! Pressure [db]
  IF (lcase(trim(optP)) == 'm') THEN
     press = p80(depth, lat)
  ELSEIF (lcase(trim(optP)) == 'db') THEN
     press = depth
  ELSE
     PRINT *, "buffderiv_an: optP must be either 'm' or 'db'"
     STOP 1
  ENDIF

! Constants and their derivatives with respect to T (component 5) and S (component 6)
  s(1)     = DUAL_NUM(DBLE(sal),  (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,1.0D0/))
  t(1)     = DUAL_NUM(DBLE(temp), (/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
  Patmd(1) = DUAL_NUM(DBLE(Patm), (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
  dep1(1)  = depth
  lat1(1)  = lat
  CALL constants_DNAD(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt,   &
                      t, s, Patmd, dep1, lat1, 1, optT, optP, opB, opK1K2, opKf, opGAS)

! Density and its derivatives (only when the concentrations are per m3)
  IF (lcase(trim(optCON)) == 'mol/m3') THEN
     prb = DUAL_NUM(DBLE(press) / 10.0d0, (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
     IF (lcase(trim(optT)) == 'tpot') THEN
        tempot   = DUAL_NUM(DBLE(temp), (/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
        tempot68 = (tempot - 0.0002) / 0.99975
        pd       = DUAL_NUM(DBLE(press), (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        tempis68 = sw_temp_DNAD(s(1), tempot68, pd, zero)
     ELSEIF (lcase(trim(optT)) == 'tcsv') THEN
        tempot   = DUAL_NUM(DBLE(temp), (/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
        pd       = DUAL_NUM(DBLE(press), (/0.0D0,0.0D0,0.0D0,0.0D0,0.0D0,0.0D0/))
        CALL tcsv2tis_DNAD (tempot, s(1), pd, 'Sprc', tempis)
        tempis68 = (tempis - 0.0002) / 0.99975
     ELSE
        tempot   = DUAL_NUM(DBLE(temp), (/0.0D0,0.0D0,0.0D0,0.0D0,1.0D0,0.0D0/))
        tempis68 = (tempot - 0.0002) / 0.99975
     ENDIF
     drho_sw = rho_DNAD(s(1), tempis68, prb)
     dens   = drho_sw%x_ad_
     drhoT = drho_sw%xp_ad_(5)
     drhoS = drho_sw%xp_ad_(6)
  ELSE
     dens   = 1.0d0
     drhoT = 0.0d0
     drhoS = 0.0d0
  ENDIF

! Concentrations in mol/kg: Alk, DIC, phosphate, silicate
  c(1) = DBLE(alk)  / dens
  c(2) = DBLE(dic)  / dens
  c(3) = DBLE(phos) / dens
  c(4) = DBLE(sil)  / dens

! Derivatives of the constants
  dKin(1,1)  = K1(1)%xp_ad_(5)  ; dKin(2,1)  = K1(1)%xp_ad_(6)
  dKin(1,2)  = K2(1)%xp_ad_(5)  ; dKin(2,2)  = K2(1)%xp_ad_(6)
  dKin(1,3)  = Kb(1)%xp_ad_(5)  ; dKin(2,3)  = Kb(1)%xp_ad_(6)
  dKin(1,4)  = Kw(1)%xp_ad_(5)  ; dKin(2,4)  = Kw(1)%xp_ad_(6)
  dKin(1,5)  = Ksi(1)%xp_ad_(5) ; dKin(2,5)  = Ksi(1)%xp_ad_(6)
  dKin(1,6)  = K1p(1)%xp_ad_(5) ; dKin(2,6)  = K1p(1)%xp_ad_(6)
  dKin(1,7)  = K2p(1)%xp_ad_(5) ; dKin(2,7)  = K2p(1)%xp_ad_(6)
  dKin(1,8)  = K3p(1)%xp_ad_(5) ; dKin(2,8)  = K3p(1)%xp_ad_(6)
  dKin(1,9)  = Ks(1)%xp_ad_(5)  ; dKin(2,9)  = Ks(1)%xp_ad_(6)
  dKin(1,10) = Kf(1)%xp_ad_(5)  ; dKin(2,10) = Kf(1)%xp_ad_(6)
  dKin(1,11) = Bt(1)%xp_ad_(5)  ; dKin(2,11) = Bt(1)%xp_ad_(6)
  dKin(1,12) = St(1)%xp_ad_(5)  ; dKin(2,12) = St(1)%xp_ad_(6)
  dKin(1,13) = Ft(1)%xp_ad_(5)  ; dKin(2,13) = Ft(1)%xp_ad_(6)

  CALL be_core(h0, c(2), c(1), c(3), c(4),                                                          &
               K1(1)%x_ad_, K2(1)%x_ad_, Kb(1)%x_ad_, Kw(1)%x_ad_, Ks(1)%x_ad_, Kf(1)%x_ad_,       &
               K1p(1)%x_ad_, K2p(1)%x_ad_, K3p(1)%x_ad_, Ksi(1)%x_ad_,                              &
               St(1)%x_ad_, Ft(1)%x_ad_, Bt(1)%x_ad_, dKin, Be, dB, resid, hp)

! The alkalinity used here must be the one that the pH solver inverts (compared at the same, polished, h)
  eqn = equation_at(c(1), hp, c(2), Bt(1)%x_ad_, c(3), c(4), St(1)%x_ad_, Ft(1)%x_ad_,              &
                    K0(1)%x_ad_, K1(1)%x_ad_, K2(1)%x_ad_, Kb(1)%x_ad_, Kw(1)%x_ad_, Ks(1)%x_ad_,   &
                    Kf(1)%x_ad_, K1p(1)%x_ad_, K2p(1)%x_ad_, K3p(1)%x_ad_, Ksi(1)%x_ad_)
  IF (ABS(resid - eqn) > 1.0d-12 * MAX(c(1), 1.0d-9) .OR. ABS(resid) > 1.0d-12 * MAX(c(1), 1.0d-9)) THEN
     PRINT *, 'buffderiv_an: internal inconsistency in the alkalinity equation'
     PRINT *, '   residual, equation_at:', resid, eqn
     STOP 1
  ENDIF

! Derivatives per unit of the inputs: concentrations are c_in = dens*c, so d/dc_in = (1/dens) d/dc, and
! dc/dT = -c*(drho/dT)/dens at constant c_in (same for S)
  dBe(1:4) = dB(1:4) / dens
  dBe(5)   = dB(5) - SUM(dB(1:4)*c) * drhoT / dens
  dBe(6)   = dB(6) - SUM(dB(1:4)*c) * drhoS / dens

END SUBROUTINE be_general

END MODULE mbuffderiv_an
