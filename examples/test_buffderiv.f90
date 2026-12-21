!> \file test_buffderiv.f90
!! \BRIEF Fortran 90 program to test buffderiv (Bolin sensitivity Be and its partial derivatives)
!!
!! Three checks at 3 points (cold surface, 20 degC with P and Si, and 10 degC with P and Si):
!!  1) Be from buffderiv versus Be from buffsun (tolerance 1e-5);
!!  2) the derivatives from automatic differentiation versus centered finite differences of Be from buffderiv itself,
!!     with respect to Alk, DIC, T, and S (tolerance 1e-5 in double precision; 1e-2 in single precision, where
!!     the finite differences are noisy);
!!  3) the derivatives with respect to Alk, DIC, T, and S versus the analytical ones from buffderiv() of seacarb 3.5.0,
!!     with k1k2 = "l", kf = "dg", ks = "d", b = "u74", pHscale = "T", and P = 0 (tolerance 5e-4 for Alk and DIC,
!!     and 1e-3 for T and S for the first 2 points). The two packages differ by about 6e-5 in Be itself because of small
!!     differences in speciation, and this difference varies with T and S. It is negligible for derivatives that are
!!     large, but not for dBe/dT and dBe/dS when these are tiny (third point, Be about 1.9, derivatives of order 2e-4 per
!!     degC or psu), where the two packages differ by 8e-3 and 4e-4 and the check is therefore not made.
PROGRAM test_buffderiv

   USE msingledouble
   USE mbuffsun
   USE mbuffderiv

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 3
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat
   REAL(kind=rx), DIMENSION(n) :: Be, Be_s, Rf_s, Bp, Bm
   REAL(kind=rx), DIMENSION(6,n) :: dBe, dBe_dummy
   REAL(kind=rx), DIMENSION(n) :: Be_dummy
   REAL(kind=r8), DIMENSION(n) :: fdAlk, fdDIC, fdT, fdS
   REAL(kind=r8), DIMENSION(n) :: sc_dT, sc_dS, sc_dDIC, sc_dAlk
   REAL(kind=r8) :: tol_fd, step_rel, step_ts
   INTEGER :: i, nfail

   temp  = (/ 2.0, 20.0, 10.0 /)
   sal   = (/ 31.0, 35.0, 38.0 /)
   depth = 0.0
   alk   = (/ 2300.0, 2400.0, 2250.0 /) * 1.0e-6_rx
   dic   = (/ 2000.0, 2150.0, 2250.0 /) * 1.0e-6_rx
   phos  = (/ 0.0, 2.0, 2.0 /) * 1.0e-6_rx
   sil   = (/ 0.0, 60.0, 60.0 /) * 1.0e-6_rx
   patm  = 1.0
   lat   = 0.0

!  seacarb 3.5.0 reference values (buffderiv: dBe/dT, dBe/dS per degC and per psu; dBe/dCT, dBe/dAT per mol/kg)
   sc_dT   = (/ -2.0258935292D-01, -1.5167391704D-01, -2.3331325762D-04 /)
   sc_dS   = (/ -5.1639081305D-01, -2.1952119727D-01, -2.2107773728D-04 /)
   sc_dDIC = (/ -1.6245278961D+05, -8.9057536424D+04, -1.2581151460D+04 /)
   sc_dAlk = (/  1.4477345373D+05,  8.1282420982D+04,  1.2589108791D+04 /)

   IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
      tol_fd = 1.0D-5 ; step_rel = 1.0D-5 ; step_ts = 0.02D0
   ELSE
      tol_fd = 1.0D-2 ; step_rel = 3.0D-3 ; step_ts = 0.5D0
   ENDIF

   CALL buffderiv(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                      &
                  optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='dg', optGAS='Pinsitu')
   CALL buffsun(Be_s, Rf_s, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                     &
                optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='dg',   &
                optGAS='Pinsitu', optS='Sprc')

!  Centered finite differences of Be from buffderiv (derivatives are in the order Alk, DIC, Pt, Sit, T, S)
   CALL be_of(temp, sal, alk*(1.0_rx + REAL(step_rel, rx)), dic, Bp)
   CALL be_of(temp, sal, alk*(1.0_rx - REAL(step_rel, rx)), dic, Bm)
   fdAlk = DBLE(Bp - Bm) / (2.0D0*step_rel*DBLE(alk))
   CALL be_of(temp, sal, alk, dic*(1.0_rx + REAL(step_rel, rx)), Bp)
   CALL be_of(temp, sal, alk, dic*(1.0_rx - REAL(step_rel, rx)), Bm)
   fdDIC = DBLE(Bp - Bm) / (2.0D0*step_rel*DBLE(dic))
   CALL be_of(temp + REAL(step_ts, rx), sal, alk, dic, Bp)
   CALL be_of(temp - REAL(step_ts, rx), sal, alk, dic, Bm)
   fdT = DBLE(Bp - Bm) / (2.0D0*step_ts)
   CALL be_of(temp, sal + REAL(step_ts, rx), alk, dic, Bp)
   CALL be_of(temp, sal - REAL(step_ts, rx), alk, dic, Bm)
   fdS = DBLE(Bp - Bm) / (2.0D0*step_ts)

   nfail = 0
   DO i = 1, n
      WRITE (*,'(A,I2,A,F10.5,A,ES12.4,A,ES12.4)') ' point', i, '  Be =', Be(i), '  dBe/dT =', dBe(5,i), '  dBe/dAlk =', dBe(1,i)
      CALL chk('Be vs buffsun       ', DBLE(Be(i)), DBLE(Be_s(i)), 1.0D-5)
      CALL chk('dBe/dAlk vs FD      ', DBLE(dBe(1,i)), fdAlk(i), tol_fd)
      CALL chk('dBe/dDIC vs FD      ', DBLE(dBe(2,i)), fdDIC(i), tol_fd)
      CALL chk('dBe/dT   vs FD      ', DBLE(dBe(5,i)), fdT(i),   tol_fd)
      CALL chk('dBe/dS   vs FD      ', DBLE(dBe(6,i)), fdS(i),   tol_fd)
      CALL chk('dBe/dAlk vs seacarb ', DBLE(dBe(1,i)), sc_dAlk(i), 5.0D-4)
      CALL chk('dBe/dDIC vs seacarb ', DBLE(dBe(2,i)), sc_dDIC(i), 5.0D-4)
      IF (i < 3) THEN
         CALL chk('dBe/dT   vs seacarb ', DBLE(dBe(5,i)), sc_dT(i), 1.0D-3)
         CALL chk('dBe/dS   vs seacarb ', DBLE(dBe(6,i)), sc_dS(i), 1.0D-3)
      ENDIF
   END DO

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_buffderiv: all checks passed'
   ELSE
      WRITE (*,*) 'test_buffderiv: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE be_of(t_, s_, a_, d_, b_)
      REAL(kind=rx), DIMENSION(n), INTENT(in)  :: t_, s_, a_, d_
      REAL(kind=rx), DIMENSION(n), INTENT(out) :: b_
      REAL(kind=rx), DIMENSION(6,n) :: dd
      CALL buffderiv(b_, dd, t_, s_, a_, d_, sil, phos, patm, depth, lat, n,                       &
                     optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf='dg', optGAS='Pinsitu')
   END SUBROUTINE be_of

   SUBROUTINE chk(label, got, ref, tol)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=r8), INTENT(in) :: got, ref, tol
      IF (ABS(got/ref - 1.0D0) > tol) THEN
         WRITE (*,'(A,A,I2,A,ES10.2)') '   FAIL: ', label, i, ' relative difference', got/ref - 1.0D0
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE chk

END PROGRAM test_buffderiv
