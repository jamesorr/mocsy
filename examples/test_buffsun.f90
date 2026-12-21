!> \file test_buffsun.f90
!! \BRIEF Fortran 90 program to test buffsun (Bolin sensitivity Be and Revelle factor Rf)
!!
!! Two checks at 3 points (surface, 1000 db with P and Si, 4000 db with P and Si):
!!  1) Be from buffsun versus a centered finite difference of vars: d(DIC)/d[CO2*] at constant Alk (tolerance 2e-5 in double precision, 2e-3 in single precision);
!!  2) Be and Rf versus buffsun() of seacarb 3.5.0, for DIC and Alk given, k1k2 = "l", kf = "pf", ks = "d",
!!     pHscale = "T", b = "u74", P = depth/10 bar. The tolerance of 2e-4 is larger than the 6.4e-5 maximum relative
!!     difference between mocsy and seacarb found on a grid of 216 cases, which comes from small differences in the
!!     speciation (CO2*, HCO3-, CO3--) given by the two packages, not from the buffsun equation.
PROGRAM test_buffsun

   USE msingledouble
   USE mvars
   USE mbuffsun

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 3
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat
   REAL(kind=rx), DIMENSION(n) :: Be, Rf, dicp, dicm, Be_lc, Rf_lc
   REAL(kind=rx), DIMENSION(n) :: ph, pco2, fco2, co2p, co2m, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
   REAL(kind=r8), DIMENSION(n) :: Be_fd, Be_sc, Rf_sc
   REAL(kind=r8) :: step, tol_fd
   INTEGER :: i, nfail

   temp  = (/ 2.0, 20.0, 30.0 /)
   sal   = (/ 31.0, 35.0, 38.0 /)
   depth = (/ 0.0, 1000.0, 4000.0 /)
   alk   = (/ 2300.0, 2400.0, 2250.0 /) * 1.0e-6_rx
   dic   = (/ 2000.0, 2150.0, 2250.0 /) * 1.0e-6_rx
   phos  = (/ 0.0, 2.0, 2.0 /) * 1.0e-6_rx
   sil   = (/ 0.0, 60.0, 60.0 /) * 1.0e-6_rx
   patm  = 1.0
   lat   = 0.0

!  seacarb 3.5.0 reference values
   Be_sc = (/ 25.6188593951D0, 13.3851531753D0, 1.8793691976D0 /)
   Rf_sc = (/ 9.9803006313D0, 10.9544307425D0, 15.8007811713D0 /)

   CALL buffsun(Be, Rf, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                       &
                optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf',  &
                optGAS='Pinsitu', optS='Sprc')

!  Finite difference: d(DIC)/d[CO2*] at constant Alk, using vars at DIC (1 +/- step).
!  In single precision, a larger step (and a looser tolerance) is needed to limit the cancellation in co2p - co2m.
   IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
      step = 1.0D-5
      tol_fd = 2.0D-5
   ELSE
      step = 3.0D-3
      tol_fd = 2.0D-3
   ENDIF
   dicp = dic*(1.0_rx + REAL(step, kind=rx))
   dicm = dic*(1.0_rx - REAL(step, kind=rx))
   CALL vars(ph, pco2, fco2, co2p, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dicp, sil, phos, patm, depth, lat, n,                      &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')
   CALL vars(ph, pco2, fco2, co2m, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dicm, sil, phos, patm, depth, lat, n,                      &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')
   Be_fd = DBLE(dicp - dicm) / DBLE(co2p - co2m)

!  f2py turns the default optS = 'Sprc' into lower case 'sprc': the results must not depend on it
   CALL buffsun(Be_lc, Rf_lc, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                 &
                optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf',  &
                optGAS='Pinsitu', optS='sprc')

   nfail = 0
   DO i = 1, n
      WRITE (*,'(A,I2,3(A,F12.6))') ' point', i, '  Be =', Be(i), '  Be(fd) =', Be_fd(i), '  Be(seacarb) =', Be_sc(i)
      IF (ABS(DBLE(Be(i))/Be_fd(i) - 1.0D0) > tol_fd) THEN
         WRITE (*,*) '   FAIL: Be differs from the finite difference'
         nfail = nfail + 1
      ENDIF
      IF (ABS(DBLE(Be(i))/Be_sc(i) - 1.0D0) > 2.0D-4) THEN
         WRITE (*,*) '   FAIL: Be differs from seacarb'
         nfail = nfail + 1
      ENDIF
      IF (Be_lc(i) /= Be(i) .OR. Rf_lc(i) /= Rf(i)) THEN
         WRITE (*,*) '   FAIL: results depend on the case of optS (sprc vs Sprc)'
         nfail = nfail + 1
      ENDIF
      IF (ABS(DBLE(Rf(i))/Rf_sc(i) - 1.0D0) > 2.0D-4) THEN
         WRITE (*,*) '   FAIL: Rf differs from seacarb'
         nfail = nfail + 1
      ENDIF
   END DO

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_buffsun: all checks passed'
   ELSE
      WRITE (*,*) 'test_buffsun: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF
END PROGRAM test_buffsun
