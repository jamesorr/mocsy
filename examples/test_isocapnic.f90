!> \file test_isocapnic.f90
!! \BRIEF Fortran 90 program to test isocapnic (isocapnic quotient Qiso = dAlk/dDIC at constant CO2) and oaeeff (its inverse)
!!
!! Checks at 3 points (the same as in test_buffsun):
!!  1) Qiso versus isocapnic() of seacarb 3.5.0, with k1k2 = "l", kf = "pf", ks = "d", b = "u74", pHscale = "T"
!!     (tolerance 2e-5; the two packages differ by about 1e-5 in speciation);
!!  2) the defining property: after DIC -> DIC + d and Alk -> Alk + Qiso*d, [CO2*] is unchanged, to second order in d
!!     (relative change in [CO2*] smaller than 5e-8 in double precision with d = 1e-8 mol/kg, 5e-3 in single precision with d = 1e-6);
!!  3) oaeeff * Qiso = 1, and Qiso > 1.
PROGRAM test_isocapnic

   USE msingledouble
   USE mvars
   USE misocapnic
   USE moaeeff

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 3
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat
   REAL(kind=rx), DIMENSION(n) :: Qiso, eff, dicp, alkp
   REAL(kind=rx), DIMENSION(n) :: ph, pco2, fco2, co2, co2p, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
   REAL(kind=r8), DIMENSION(n) :: Q_sc
   REAL(kind=r8) :: dd, tol_iso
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

!  seacarb 3.5.0 reference values (isocapnic(), both methods give the same values)
   Q_sc = (/ 1.2230259362D0, 1.1839747957D0, 1.0540902081D0 /)

   IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
      dd = 1.0D-8 ; tol_iso = 5.0D-8
   ELSE
      dd = 1.0D-6 ; tol_iso = 5.0D-3
   ENDIF

   CALL isocapnic(Qiso, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                       &
                  optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf',  &
                  optGAS='Pinsitu', optS='Sprc')
   CALL oaeeff(eff, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                           &
               optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf',  &
               optGAS='Pinsitu', optS='Sprc')

!  [CO2*] before and after moving along the isocapnic line
   CALL vars(ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                      &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')
   dicp = dic + REAL(dd, kind=rx)
   alkp = alk + Qiso * REAL(dd, kind=rx)
   CALL vars(ph, pco2, fco2, co2p, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                       &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')
   CALL vars(ph, pco2, fco2, co2p, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,  &
             temp, sal, alkp, dicp, sil, phos, patm, depth, lat, n,                     &
             optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='pf', optS='Sprc')

   nfail = 0
   DO i = 1, n
      WRITE (*,'(A,I2,A,F12.8,A,F12.8,A,F12.8,A,ES10.2)') ' point', i, '  Qiso =', Qiso(i), '  seacarb =', Q_sc(i),  &
                                                          '  OAEeff =', eff(i), '  d[CO2*]/[CO2*] =', DBLE(co2p(i) - co2(i)) / DBLE(co2(i))
      IF (ABS(DBLE(Qiso(i))/Q_sc(i) - 1.0D0) > 2.0D-5) THEN
         WRITE (*,*) '   FAIL: Qiso differs from seacarb'
         nfail = nfail + 1
      ENDIF
      IF (ABS(DBLE(co2p(i) - co2(i)) / DBLE(co2(i))) > tol_iso) THEN
         WRITE (*,*) '   FAIL: [CO2*] is not constant along the isocapnic line'
         nfail = nfail + 1
      ENDIF
      IF (ABS(DBLE(eff(i)) * DBLE(Qiso(i)) - 1.0D0) > 1.0D-6 .OR. Qiso(i) <= 1.0_rx) THEN
         WRITE (*,*) '   FAIL: oaeeff * Qiso /= 1, or Qiso <= 1'
         nfail = nfail + 1
      ENDIF
   END DO

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_isocapnic: all checks passed'
   ELSE
      WRITE (*,*) 'test_isocapnic: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

END PROGRAM test_isocapnic
