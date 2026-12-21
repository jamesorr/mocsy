!> \file test_buffesm_fix.f90
!! \BRIEF Fortran 90 program to check two corrections to buffesm
!!
!!  1) Rf must be computed record by record: Rf(i) = dic(i) / gammaDIC(i). Before the correction, the statement
!!     Rf = dic(i) / gammaDIC inside the loop over records overwrote the whole array at each pass, so that all
!!     records ended with the DIC of the LAST record in their ratio (only the last record was correct).
!!  2) With optCON = 'mol/m3', the concentrations returned by vars (co2, hco3, co3) are in mol/m3, whereas h, Kb, K1p, etc.
!!     are per kg of seawater. Before the correction these were mixed. Now the six buffer factors in mol/m3 must equal
!!     those in mol/kg multiplied by the in situ density, and Rf must not depend on optCON.
!!  3) f2py turns the default optS = 'Sprc' into lower case 'sprc'. Before the correction, buffesm only set the practical
!!     salinity when optS was 'Sprc', so that calls from python without optS used an undefined salinity for the constants.
PROGRAM test_buffesm_fix

   USE msingledouble
   USE mvars
   USE mbuffesm

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 3
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat
   REAL(kind=rx), DIMENSION(n) :: gDIC, bDIC, oDIC, gALK, bALK, oALK, Rf
   REAL(kind=rx), DIMENSION(n) :: gDIC3, bDIC3, oDIC3, gALK3, bALK3, oALK3, Rf3
   REAL(kind=rx), DIMENSION(n) :: gDIC4, bDIC4, oDIC4, gALK4, bALK4, oALK4, Rf4
   REAL(kind=rx), DIMENSION(n) :: ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
   REAL(kind=r8) :: tol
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

   IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
      tol = 1.0D-10
   ELSE
      tol = 1.0D-4
   ENDIF

!  Reference in mol/kg
   CALL buffesm(gDIC, bDIC, oDIC, gALK, bALK, oALK, Rf,                      &
                temp, sal, alk, dic, sil, phos, patm, depth, lat, n,         &
                optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optGAS='Pinsitu', optS='Sprc')

!  In situ density, to convert the inputs to mol/m3
   CALL vars(ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                      &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')

   CALL buffesm(gDIC3, bDIC3, oDIC3, gALK3, bALK3, oALK3, Rf3,                        &
                temp, sal, alk*rhoSW, dic*rhoSW, sil*rhoSW, phos*rhoSW, patm, depth, lat, n,  &
                optCON='mol/m3', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optGAS='Pinsitu', optS='Sprc')

!  Same as the first call, but with the lower case default that f2py gives to optS
   CALL buffesm(gDIC4, bDIC4, oDIC4, gALK4, bALK4, oALK4, Rf4,               &
                temp, sal, alk, dic, sil, phos, patm, depth, lat, n,         &
                optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optGAS='Pinsitu', optS='sprc')

   nfail = 0
   DO i = 1, n
      CALL cmp('gammaDIC (optS=sprc)', gDIC4(i), gDIC(i), i)
      CALL cmp('Rf (optS=sprc)      ', Rf4(i), Rf(i), i)
      IF (ABS(DBLE(Rf(i))/(DBLE(dic(i))/DBLE(gDIC(i))) - 1.0D0) > tol) THEN
         WRITE (*,*) 'FAIL: Rf(i) /= dic(i)/gammaDIC(i), record ', i
         nfail = nfail + 1
      ENDIF
      CALL cmp('gammaDIC', gDIC3(i), gDIC(i)*rhoSW(i), i)
      CALL cmp('betaDIC ', bDIC3(i), bDIC(i)*rhoSW(i), i)
      CALL cmp('omegaDIC', oDIC3(i), oDIC(i)*rhoSW(i), i)
      CALL cmp('gammaALK', gALK3(i), gALK(i)*rhoSW(i), i)
      CALL cmp('betaALK ', bALK3(i), bALK(i)*rhoSW(i), i)
      CALL cmp('omegaALK', oALK3(i), oALK(i)*rhoSW(i), i)
      CALL cmp('Rf      ', Rf3(i), Rf(i), i)
   END DO

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_buffesm_fix: all checks passed'
   ELSE
      WRITE (*,*) 'test_buffesm_fix: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE cmp(label, got, ref, i)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=rx), INTENT(in) :: got, ref
      INTEGER, INTENT(in) :: i
      IF (ABS(DBLE(got)/DBLE(ref) - 1.0D0) > tol) THEN
         WRITE (*,'(A,A,A,I2,A,ES10.2)') 'FAIL: ', label, ' mol/m3 vs mol/kg*rho, record', i, ', relative difference', DBLE(got)/DBLE(ref) - 1.0D0
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE cmp

END PROGRAM test_buffesm_fix
