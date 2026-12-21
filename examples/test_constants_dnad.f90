!> \file test_constants_dnad.f90
!! \BRIEF Fortran 90 program to test that constants_DNAD is consistent with constants
!!
!! For every combination of the options optT ('Tinsitu', 'Tpot', 'Tcsv'), optP ('db', 'm'), optB ('u74', 'l10'),
!! optK1K2 ('l', 'm10', 'w14'), optKf ('dg', 'pf'), optGAS ('Pzero', 'Ppot', 'Pinsitu'), and optS ('Sprc', 'Sabs'),
!! at 6 points with depths down to 5000 and latitudes from -60 to 60, it checks that
!!  1) the values from constants_DNAD (the %x_ad_ part) equal the values from constants (relative difference < 1e-12; 1e-6 in single precision);
!!  2) (double precision only) the derivatives from constants_DNAD with respect to the input temperature (component 5)
!!     and the input salinity (component 6) equal centered finite differences of constants, for the same options. The input
!!     temperature and salinity are the ones given, so for 'Tpot' and 'Tcsv' the derivatives include the conversion to in situ
!!     temperature, and for 'Sabs' the one to practical salinity. Tolerance 1e-6 relative to the largest derivative of each kind.
PROGRAM test_constants_dnad

   USE msingledouble
   USE mconstants
   USE Dual_Num_Auto_Diff

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 6
   INTEGER, PARAMETER :: nk = 16
   REAL(kind=rx), DIMENSION(n) :: temp, sal, patm, depth, lat, lon
   REAL(kind=rx), DIMENSION(n) :: tp, tm, sp, sm
   TYPE(DUAL_NUM), DIMENSION(n) :: dtemp, dsal, dpatm
   REAL(kind=r8), DIMENSION(n,nk) :: v, vtp, vtm, vsp, vsm
   TYPE(DUAL_NUM), DIMENSION(n,nk) :: dv
   REAL(kind=r8), DIMENSION(n) :: x
   CHARACTER(7), DIMENSION(3) :: cT = (/ 'Tinsitu', 'Tpot   ', 'Tcsv   ' /)
   CHARACTER(2), DIMENSION(2) :: cP = (/ 'db', 'm ' /), cKf = (/ 'dg', 'pf' /)
   CHARACTER(3), DIMENSION(2) :: cB = (/ 'u74', 'l10' /)
   CHARACTER(3), DIMENSION(3) :: cK = (/ 'l  ', 'm10', 'w14' /)
   CHARACTER(7), DIMENSION(3) :: cG = (/ 'Pzero  ', 'Ppot   ', 'Pinsitu' /)
   CHARACTER(4), DIMENSION(2) :: cS = (/ 'Sprc', 'Sabs' /)
   CHARACTER(5), DIMENSION(nk) :: nm = (/ 'K0   ', 'K1   ', 'K2   ', 'Kb   ', 'Kw   ', 'Ks   ', 'Kf   ', 'Kspc ', &
                                           'Kspa ', 'K1p  ', 'K2p  ', 'K3p  ', 'Ksi  ', 'St   ', 'Ft   ', 'Bt   ' /)
   REAL(kind=r8) :: tolv, hT, hS, dT_fd, dS_fd, scl, worst_v, worst_t, worst_s
   INTEGER :: it, ip, ib, ik, ig, is, ikk, i, nfail, ncomb, nbad
   LOGICAL :: dbl
   CHARACTER(80) :: lb

   dbl = KIND(1.0_rx) == KIND(1.0D0)
   tolv = 1.0D-12
   IF (.NOT. dbl) tolv = 1.0D-6   ! constants computes part of the temperature chain in single precision
   temp  = (/ 2.0, 10.0, 20.0, 28.0, 15.0, 5.0 /)
   sal   = (/ 31.0, 34.0, 35.0, 38.0, 33.0, 35.5 /)
   depth = (/ 0.0, 100.0, 1000.0, 0.0, 4000.0, 5000.0 /)
   lat   = (/ 55.0, 30.0, -10.0, 0.0, -45.0, 60.0 /)
   lon   = (/ -30.0, 120.0, 50.0, 200.0, 10.0, -150.0 /)
   patm  = 1.0
   hT = 1.0D-3 ; hS = 1.0D-3
   nfail = 0 ; ncomb = 0 ; nbad = 0
   worst_v = 0.0D0 ; worst_t = 0.0D0 ; worst_s = 0.0D0

   DO it = 1, 3 ; DO ip = 1, 2 ; DO ib = 1, 2 ; DO ik = 1, 3 ; DO ig = 1, 3 ; DO is = 1, 2 ; DO ikk = 1, 2
      ncomb = ncomb + 1
      WRITE (lb, '(A)') TRIM(cT(it))//' '//TRIM(cP(ip))//' '//TRIM(cB(ib))//' '//TRIM(cK(ik))//' '//TRIM(cG(ig))// &
                          ' '//cS(is)//' '//cKf(ikk)
      CALL call_const(temp, sal, v)
      DO i = 1, n
         dtemp(i)  = DUAL_NUM(DBLE(temp(i)), (/ 0.0D0, 0.0D0, 0.0D0, 0.0D0, 1.0D0, 0.0D0 /))
         dsal(i)   = DUAL_NUM(DBLE(sal(i)),  (/ 0.0D0, 0.0D0, 0.0D0, 0.0D0, 0.0D0, 1.0D0 /))
         dpatm(i)  = DUAL_NUM(DBLE(patm(i)), (/ 0.0D0, 0.0D0, 0.0D0, 0.0D0, 0.0D0, 0.0D0 /))
      END DO
      CALL call_dnad(dv)
      IF (dbl) THEN
         tp = temp + REAL(hT, kind=rx) ; tm = temp - REAL(hT, kind=rx)
         sp = sal  + REAL(hS, kind=rx) ; sm = sal  - REAL(hS, kind=rx)
         CALL call_const(tp, sal, vtp) ; CALL call_const(tm, sal, vtm)
         CALL call_const(temp, sp, vsp) ; CALL call_const(temp, sm, vsm)
      ENDIF
      DO i = 1, nk
         x = dv(:,i)%x_ad_
         scl = MAXVAL(ABS(v(:,i)))
         IF (MAXVAL(ABS(x - v(:,i))) > tolv * scl) THEN
            CALL report('value', i, MAXVAL(ABS(x - v(:,i))) / scl)
         ENDIF
         worst_v = MAX(worst_v, MAXVAL(ABS(x - v(:,i))) / scl)
         IF (dbl) THEN
            CALL cmpd(i, 5, (vtp(:,i) - vtm(:,i)) / (2.0D0*hT), worst_t, 'dK/dT')
            CALL cmpd(i, 6, (vsp(:,i) - vsm(:,i)) / (2.0D0*hS), worst_s, 'dK/dS')
         ENDIF
      END DO
   END DO ; END DO ; END DO ; END DO ; END DO ; END DO ; END DO

   WRITE (*,'(A,I5,A)') ' combinations of options tested:', ncomb, ' (values, and derivatives in double precision)'
   WRITE (*,'(A,ES10.2)') ' largest relative difference in values:', worst_v
   IF (dbl) WRITE (*,'(A,2ES10.2)') ' largest difference in dK/dT and dK/dS relative to the largest derivative:', worst_t, worst_s
   IF (nfail == 0) THEN
      WRITE (*,*) 'test_constants_dnad: all checks passed'
   ELSE
      WRITE (*,*) 'test_constants_dnad: ', nfail, ' checks FAILED (in ', nbad, ' option combinations)'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE call_const(t, s, out)
      REAL(kind=rx), DIMENSION(n), INTENT(in) :: t, s
      REAL(kind=r8), DIMENSION(n,nk), INTENT(out) :: out
      REAL(kind=r8), DIMENSION(n) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt
      CALL constants(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt,   &
                     t, s, patm, depth, lat, n, cT(it), cP(ip), cB(ib), cK(ik), cKf(ikk), cG(ig), cS(is), lon)
      out(:,1) = K0 ; out(:,2) = K1 ; out(:,3) = K2 ; out(:,4) = Kb ; out(:,5) = Kw ; out(:,6) = Ks ; out(:,7) = Kf
      out(:,8) = Kspc ; out(:,9) = Kspa ; out(:,10) = K1p ; out(:,11) = K2p ; out(:,12) = K3p ; out(:,13) = Ksi
      out(:,14) = St ; out(:,15) = Ft ; out(:,16) = Bt
   END SUBROUTINE call_const

   SUBROUTINE call_dnad(out)
      TYPE(DUAL_NUM), DIMENSION(n,nk), INTENT(out) :: out
      TYPE(DUAL_NUM), DIMENSION(n) :: K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt
      CALL constants_DNAD(K0, K1, K2, Kb, Kw, Ks, Kf, Kspc, Kspa, K1p, K2p, K3p, Ksi, St, Ft, Bt,   &
                          dtemp, dsal, dpatm, depth, lat, n, cT(it), cP(ip), cB(ib), cK(ik), cKf(ikk), cG(ig), cS(is), lon)
      out(:,1) = K0 ; out(:,2) = K1 ; out(:,3) = K2 ; out(:,4) = Kb ; out(:,5) = Kw ; out(:,6) = Ks ; out(:,7) = Kf
      out(:,8) = Kspc ; out(:,9) = Kspa ; out(:,10) = K1p ; out(:,11) = K2p ; out(:,12) = K3p ; out(:,13) = Ksi
      out(:,14) = St ; out(:,15) = Ft ; out(:,16) = Bt
   END SUBROUTINE call_dnad

   SUBROUTINE cmpd(k, comp, fd, worst, what)
      INTEGER, INTENT(in) :: k, comp
      REAL(kind=r8), DIMENSION(n), INTENT(in) :: fd
      REAL(kind=r8), INTENT(inout) :: worst
      CHARACTER(*), INTENT(in) :: what
      REAL(kind=r8) :: d, sc
      d = MAXVAL(ABS(dv(:,k)%xp_ad_(comp) - fd))
      sc = MAX(MAXVAL(ABS(fd)), 1.0D-3 * MAXVAL(ABS(v(:,k))) * 1.0D-3)
      IF (sc == 0.0D0) sc = 1.0D0
      worst = MAX(worst, d / sc)
      IF (d > 1.0D-6 * sc) CALL report(what, k, d / sc)
   END SUBROUTINE cmpd

   SUBROUTINE report(what, k, val)
      CHARACTER(*), INTENT(in) :: what
      INTEGER, INTENT(in) :: k
      REAL(kind=r8), INTENT(in) :: val
      IF (nfail < 4000) WRITE (*,'(A,A,A,A,A,ES10.2)') '   FAIL: ', TRIM(lb), ' | ', nm(k), ' '//what, val
      nfail = nfail + 1
   END SUBROUTINE report

END PROGRAM test_constants_dnad
