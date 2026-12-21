!> \file test_kf_scale.f90
!! \BRIEF Fortran 90 program to check Kf (both 'pf' and 'dg') against seacarb 3.5.0
!!
!! Both Perez and Fraga (1987, 'pf') and Dickson and Riley (1979, 'dg') are formulated on the FREE pH scale.
!! This program checks that constants returns Kf on the TOTAL scale, with the reference values below
!! computed with seacarb 3.5.0: Kf(S, T, P=0, kf=, pHscale="T") and Kw(S, T, P=0, pHscale="T") after Kf(kf=).
!! The tolerance (1e-5 relative) is larger than the residual of about 3.5e-6 that 'dg' already had before
!! the 'pf' correction, which comes from other constants and not from Kf.
!! Before the correction, the 'pf' lines failed: Kf was 5 to 29 percent too low and Kw up to 1 percent.
PROGRAM test_kf_scale

   USE msingledouble
   USE mconstants

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 3
   REAL(kind=rx), DIMENSION(n) :: temp, sal, patm, depth, lat
   REAL(kind=r8), DIMENSION(n) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt
   REAL(kind=r8), DIMENSION(n) :: Kf_ref_pf, Kf_ref_dg, Kw_ref_pf, Kw_ref_dg
   REAL(kind=r8), PARAMETER :: tol = 1.0d-5
   CHARACTER(2) :: optKf
   INTEGER :: i, nfail

   temp  = (/ 25.0, 9.5, 35.0 /)
   sal   = (/ 35.0, 30.0, 40.0 /)
   patm  = 1.0
   depth = 0.0
   lat   = 0.0

!  seacarb 3.5.0 reference values (total scale, P = 0)
   Kf_ref_pf = (/ 2.89760602176549D-03, 2.89769931427586D-03, 3.02441478019152D-03 /)
   Kf_ref_dg = (/ 3.03139872963631D-03, 3.30490027264634D-03, 3.05408412085883D-03 /)
   Kw_ref_pf = (/ 6.01370643640369D-14, 1.25953953959612D-14, 1.54707312828280D-13 /)
   Kw_ref_dg = (/ 6.01982695556110D-14, 1.26262137566372D-14, 1.54745148370231D-13 /)

   nfail = 0
   DO i = 1, 2
      IF (i == 1) optKf = 'pf'
      IF (i == 2) optKf = 'dg'
      CALL constants(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt,  &
                     temp, sal, patm, depth, lat, n,                                           &
                     optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf=optKf, optGAS='Pinsitu', optS='Sprc')
      IF (i == 1) THEN
         CALL check('Kf pf', Kf, Kf_ref_pf)
         CALL check('Kw pf', Kw, Kw_ref_pf)
      ELSE
         CALL check('Kf dg', Kf, Kf_ref_dg)
         CALL check('Kw dg', Kw, Kw_ref_dg)
      ENDIF
   END DO

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_kf_scale: all checks passed'
   ELSE
      WRITE (*,*) 'test_kf_scale: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE check(label, got, ref)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=r8), DIMENSION(n), INTENT(in) :: got, ref
      INTEGER :: j
      DO j = 1, n
         IF (ABS(got(j)/ref(j) - 1.0d0) > tol) THEN
            WRITE (*,'(A,A,I2,A,ES12.4)') label, ' point', j, ' relative difference from seacarb: ', got(j)/ref(j) - 1.0d0
            nfail = nfail + 1
         ENDIF
      END DO
   END SUBROUTINE check

END PROGRAM test_kf_scale
