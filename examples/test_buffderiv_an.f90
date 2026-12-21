!> \file test_buffderiv_an.f90
!! \BRIEF Fortran 90 program to test buffderiv_an (analytical derivatives of the Bolin sensitivity) against buffderiv
!!
!! buffderiv_an (analytical derivatives, a port of buffderiv() of seacarb) and buffderiv (automatic differentiation)
!! use the same equilibrium constants and the same alkalinity equation, so they must agree to near machine precision.
!! Checks, at 6 surface points with optK1K2 = 'l', optB = 'u74', and both optKf = 'dg' and optKf = 'pf':
!!  1) Be and the derivatives with respect to Alk, DIC, phosphate, silicate, and T: relative differences < 1e-9
!!     (1e-3 in single precision). The derivative with respect to S: < 1e-5 (1e-3 in single precision). In double
!!     precision all six agree to 1e-9 or better, except dBe/dS at the fourth point (30 degC) with 'dg', where the
!!     difference is 2.5e-7 (a derivative close to zero, where relative differences are magnified; the comparisons of check 4
!!     are relative to the largest derivative);
!!  2) (double precision only) the derivatives with respect to Alk, DIC, T, and S versus centered finite differences of
!!     Be from buffderiv_an itself, tolerance 1e-5. This check does not depend on buffderiv, so it is the one that
!!     verifies the new 'pf' derivatives independently of the AD routine;
!!  3) 'dg' only: the derivatives versus the analytical ones from buffderiv() of seacarb 3.5.0, at the first 3 points
!!     (the same as in test_buffderiv): Alk and DIC at all 3 points (tolerance 5e-4), and T and S at the first 2 points
!!     only (tolerance 1e-3), because at the third point dBe/dT and dBe/dS are tiny and the two packages differ by 8e-3 and
!!     4e-4 (see test_buffderiv). seacarb has no 'pf' option in buffderiv().
!!  4) all the options of buffderiv (optCON 'mol/kg' and 'mol/m3', optT 'Tinsitu', 'Tpot', and 'Tcsv', optP 'db' and 'm', optB 'u74' and
!!     'l10', optK1K2 'l', 'm10', and 'w14', optKf 'dg' and 'pf'; 144 combinations, 40 points each, with depth 0 to 5000 and
!!     latitude -60 to 60) versus buffderiv, with the differences measured relative to the largest derivative of each
!!     kind (tolerance 1e-7 in double precision), and the fast path versus the general path (switch
!!     buffderiv_an_general) for the surface points of check 1.
!!  5) negative phosphate and silicate (set to zero, as in vars and buffderiv; buffderiv prints a warning line for each such
!!     record, so a few lines of output from it are expected) at the surface (fast path) and at depth in mol/m3 (general path).
!! Not tested here: that the routine stops for options outside its limits (the program would stop).
!! Absolute salinity (optS = 'Sabs') is tested in test_options_case.
PROGRAM test_buffderiv_an

   USE msingledouble
   USE mbuffderiv
   USE mbuffderiv_an

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 6
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat, Be_ad, Be_an
   REAL(kind=rx), DIMENSION(6,n) :: d_ad, d_an
   REAL(kind=r8), DIMENSION(3) :: sc_dT, sc_dS, sc_dDIC, sc_dAlk
   REAL(kind=r8) :: tol_a, tol_s, tol_p, tol_o, tol_be
   INTEGER :: i, k, ik, nfail
   CHARACTER(2), DIMENSION(2) :: kfs = (/ 'dg', 'pf' /)
   CHARACTER(2) :: kf
   CHARACTER(40) :: lab
   CHARACTER(5), DIMENSION(6) :: nm = (/ 'Alk  ', 'DIC  ', 'Pt   ', 'Sit  ', 'T    ', 'S    ' /)

   temp  = (/ 2.0, 20.0, 10.0, 30.0, 15.0, 25.0 /)
   sal   = (/ 31.0, 35.0, 38.0, 38.0, 33.0, 36.0 /)
   depth = 0.0
   lat   = 0.0
   patm  = 1.0
   alk   = (/ 2300.0, 2400.0, 2250.0, 2250.0, 2350.0, 2300.0 /) * 1.0e-6_rx
   dic   = (/ 2000.0, 2150.0, 2250.0, 2250.0, 2050.0, 2000.0 /) * 1.0e-6_rx
   phos  = (/ 0.0, 2.0, 2.0, 2.0, 0.0, 0.0 /) * 1.0e-6_rx
   sil   = (/ 0.0, 60.0, 60.0, 60.0, 0.0, 5.0 /) * 1.0e-6_rx

!  seacarb 3.5.0 reference values (buffderiv: k1k2 = "l", kf = "dg", ks = "d", b = "u74", pHscale = "T", P = 0), first 3 points
   sc_dT   = (/ -2.0258935292D-01, -1.5167391704D-01, -2.3331325762D-04 /)
   sc_dS   = (/ -5.1639081305D-01, -2.1952119727D-01, -2.2107773728D-04 /)
   sc_dDIC = (/ -1.6245278961D+05, -8.9057536424D+04, -1.2581151460D+04 /)
   sc_dAlk = (/  1.4477345373D+05,  8.1282420982D+04,  1.2589108791D+04 /)

   IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
      tol_a = 1.0D-9 ; tol_s = 1.0D-5 ; tol_p = 1.0D-8 ; tol_o = 1.0D-7 ; tol_be = 1.0D-10
   ELSE
      tol_a = 1.0D-3 ; tol_s = 1.0D-3 ; tol_p = 1.0D-5 ; tol_o = 1.0D-5 ; tol_be = 1.0D-5
   ENDIF

   nfail = 0
   DO ik = 1, 2
      kf = kfs(ik)
      CALL buffderiv(Be_ad, d_ad, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                &
                     optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf=kf, optGAS='Pinsitu')
      CALL buffderiv_an(Be_an, d_an, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,             &
                        optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf=kf, optGAS='Pinsitu')
      lab = ' (optKf = '//kf//')'
      DO i = 1, n
         CALL chk('Be'//lab, DBLE(Be_an(i)), DBLE(Be_ad(i)), tol_a)
         DO k = 1, 5
            CALL chk('dBe/d'//nm(k)//lab, DBLE(d_an(k,i)), DBLE(d_ad(k,i)), tol_a)
         END DO
         CALL chk('dBe/d'//nm(6)//lab, DBLE(d_an(6,i)), DBLE(d_ad(6,i)), tol_s)
      END DO
      IF (KIND(1.0_rx) == KIND(1.0D0)) THEN
!        centered finite differences of Be from buffderiv_an itself
         DO i = 1, n
            CALL fd(kf, 1, 1.0D-7, 'Alk')
            CALL fd(kf, 2, 1.0D-7, 'DIC')
            CALL fd(kf, 5, 2.0D-2, 'T')
            CALL fd(kf, 6, 2.0D-2, 'S')
         END DO
      ENDIF
      IF (kf == 'dg') THEN
         DO i = 1, 3
            CALL chk('dBe/dAlk vs seacarb', DBLE(d_an(1,i)), sc_dAlk(i), 5.0D-4)
            CALL chk('dBe/dDIC vs seacarb', DBLE(d_an(2,i)), sc_dDIC(i), 5.0D-4)
            IF (i < 3) THEN
               CALL chk('dBe/dT   vs seacarb', DBLE(d_an(5,i)), sc_dT(i), 1.0D-3)
               CALL chk('dBe/dS   vs seacarb', DBLE(d_an(6,i)), sc_dS(i), 1.0D-3)
            ENDIF
         END DO
      ENDIF
      WRITE (*,'(A,A,6ES11.3)') ' dBe/dT (analytical), points 1 to 6, ', lab, DBLE(d_an(5,:))
   END DO

   CALL chk_paths()
   CALL chk_options()
   CALL chk_negative()
   IF (KIND(1.0_rx) == KIND(1.0D0)) CALL chk_fd_options()

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_buffderiv_an: all checks passed'
   ELSE
      WRITE (*,*) 'test_buffderiv_an: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE chk_paths()
!     fast path (default) versus general path (constants_DNAD) at the 6 surface points of check 1, for both Kf
      REAL(kind=rx), DIMENSION(n) :: bg
      REAL(kind=rx), DIMENSION(6,n) :: dg_
      INTEGER :: ikk
      DO ikk = 1, 2
         CALL buffderiv_an(Be_an, d_an, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,          &
                           optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf=kfs(ikk), optGAS='Pinsitu')
         buffderiv_an_general = .TRUE.
         CALL buffderiv_an(bg, dg_, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,              &
                           optCON='mol/kg', optT='Tinsitu', optP='db', optB='u74', optK1K2='l  ', optKf=kfs(ikk), optGAS='Pinsitu')
         buffderiv_an_general = .FALSE.
         CALL scaled('fast versus general path Be ('//kfs(ikk)//')', RESHAPE(DBLE(Be_an), (/ n /)), RESHAPE(DBLE(bg), (/ n /)), tol_p)
         DO k = 1, 6
            CALL scaled('fast versus general path d'//nm(k)//' ('//kfs(ikk)//')', DBLE(d_an(k,:)), DBLE(dg_(k,:)), tol_p)
         END DO
      END DO
   END SUBROUTINE chk_paths

   SUBROUTINE chk_options()
!     buffderiv_an versus buffderiv for 144 combinations of options, at 40 points that include depths down to 5000
      INTEGER, PARAMETER :: m = 40
      REAL(kind=rx), DIMENSION(m) :: t2, s2, a2, d2, si2, p2, pa2, z2, l2, ba, bd, ak, dk
      REAL(kind=rx), DIMENSION(6,m) :: da, dd
      CHARACTER(6), DIMENSION(2) :: con = (/ 'mol/kg', 'mol/m3' /)
      CHARACTER(7), DIMENSION(3) :: tt = (/ 'Tinsitu', 'Tpot   ', 'Tcsv   ' /)
      CHARACTER(2), DIMENSION(2) :: pp = (/ 'db', 'm ' /), ff = (/ 'dg', 'pf' /)
      CHARACTER(3), DIMENSION(2) :: bb = (/ 'u74', 'l10' /)
      CHARACTER(3), DIMENSION(3) :: kk = (/ 'l  ', 'm10', 'w14' /)
      REAL(kind=rx) :: fac
      INTEGER :: j, ic, it, ip, ib, ik1, ikf
      CHARACTER(60) :: lb
      DO j = 1, m
         t2(j)  = -1.0 + 30.0 * REAL(MOD(j*37, 101)) / 100.0
         s2(j)  = 30.0 + 10.0 * REAL(MOD(j*53, 97)) / 96.0
         ak(j)  = (2150.0 + 400.0 * REAL(MOD(j*29, 89)) / 88.0) * 1.0e-6_rx
         dk(j)  = (1850.0 + 500.0 * REAL(MOD(j*17, 83)) / 82.0) * 1.0e-6_rx
         p2(j)  = 3.0e-6_rx * REAL(MOD(j, 5)) / 4.0
         si2(j) = 120.0e-6_rx * REAL(MOD(j, 7)) / 6.0
         z2(j)  = 5000.0 * REAL(MOD(j*11, 41)) / 40.0 * REAL(MOD(j, 3)) / 2.0
         l2(j)  = -60.0 + 120.0 * REAL(MOD(j*7, 13)) / 12.0
         pa2(j) = 1.0
      END DO
      DO ic = 1, 2 ; DO it = 1, 3 ; DO ip = 1, 2 ; DO ib = 1, 2 ; DO ik1 = 1, 3 ; DO ikf = 1, 2
         fac = 1.0 ; IF (ic == 2) fac = 1025.0
         a2 = ak * fac ; d2 = dk * fac
         WRITE (lb, '(A,6(A,1X))') 'options:', TRIM(con(ic)), TRIM(tt(it)), TRIM(pp(ip)), TRIM(bb(ib)), TRIM(kk(ik1)), ff(ikf)
         CALL buffderiv(bd, dd, t2, s2, a2, d2, si2*fac, p2*fac, pa2, z2, l2, m, con(ic), tt(it), pp(ip),            &
                        optB=bb(ib), optK1K2=kk(ik1), optKf=ff(ikf))
         CALL buffderiv_an(ba, da, t2, s2, a2, d2, si2*fac, p2*fac, pa2, z2, l2, m, con(ic), tt(it), pp(ip),         &
                           optB=bb(ib), optK1K2=kk(ik1), optKf=ff(ikf))
         CALL rel_be(TRIM(lb)//' Be', DBLE(ba), DBLE(bd), tol_be)
         DO k = 1, 6
            CALL scaled(TRIM(lb)//' d'//nm(k), DBLE(da(k,:)), DBLE(dd(k,:)), tol_o)
         END DO
      END DO ; END DO ; END DO ; END DO ; END DO ; END DO
   END SUBROUTINE chk_options

   SUBROUTINE chk_fd_options()
!     Independent check (double precision only) of Tcsv, w14, and Tpot with depth in mol/m3: dBe/dT and dBe/dS versus centered
!     finite differences of Be from buffderiv_an itself (so not relying on buffderiv, which shares constants_DNAD)
      INTEGER, PARAMETER :: m = 1
      CHARACTER(7), DIMENSION(3) :: tt = (/ 'Tinsitu', 'Tpot   ', 'Tcsv   ' /)
      CHARACTER(3), DIMENSION(2) :: kk = (/ 'l  ', 'w14' /)
      CHARACTER(6), DIMENSION(2) :: con = (/ 'mol/kg', 'mol/m3' /)
      REAL(kind=rx), DIMENSION(m) :: t0, s0, a0, d0, si0, p0, pa0, z0, l0, bp, bm, b0
      REAL(kind=rx), DIMENSION(6,m) :: dd
      REAL(kind=rx) :: fac
      INTEGER :: it, ik1, ic, kd
      REAL(kind=rx), PARAMETER :: h = 1.0e-3_rx
      CHARACTER(70) :: lb
      DO ic = 1, 2 ; DO it = 1, 3 ; DO ik1 = 1, 2 ; DO kd = 5, 6
         fac = 1.0 ; IF (ic == 2) fac = 1025.0
         t0 = 9.0 ; s0 = 34.5 ; a0 = 2300.0e-6_rx*fac ; d0 = 2100.0e-6_rx*fac ; si0 = 20.0e-6_rx*fac ; p0 = 1.5e-6_rx*fac
         pa0 = 1.0 ; z0 = 2500.0 ; l0 = 35.0
         WRITE (lb, '(A,6(A,1X),I1)') 'FD check:', TRIM(con(ic)), TRIM(tt(it)), TRIM(kk(ik1)), ' d/d', kd
         IF (kd == 5) THEN
            CALL buffderiv_an(bp, dd, t0+h, s0, a0, d0, si0, p0, pa0, z0, l0, m, con(ic), tt(it), 'm ', optK1K2=kk(ik1), optKf='dg')
            CALL buffderiv_an(bm, dd, t0-h, s0, a0, d0, si0, p0, pa0, z0, l0, m, con(ic), tt(it), 'm ', optK1K2=kk(ik1), optKf='dg')
         ELSE
            CALL buffderiv_an(bp, dd, t0, s0+h, a0, d0, si0, p0, pa0, z0, l0, m, con(ic), tt(it), 'm ', optK1K2=kk(ik1), optKf='dg')
            CALL buffderiv_an(bm, dd, t0, s0-h, a0, d0, si0, p0, pa0, z0, l0, m, con(ic), tt(it), 'm ', optK1K2=kk(ik1), optKf='dg')
         ENDIF
         CALL buffderiv_an(b0, dd, t0, s0, a0, d0, si0, p0, pa0, z0, l0, m, con(ic), tt(it), 'm ', optK1K2=kk(ik1), optKf='dg')
         CALL chk(TRIM(lb), DBLE(dd(kd,1)), DBLE(bp(1) - bm(1)) / (2.0D0*DBLE(h)), 1.0D-5)
      END DO ; END DO ; END DO ; END DO
   END SUBROUTINE chk_fd_options

   SUBROUTINE chk_negative()
      INTEGER, PARAMETER :: m = 3
      REAL(kind=rx), DIMENSION(m) :: t3, s3, a3, d3, si3, p3, pa3, z3, l3, z0, ba, bd
      REAL(kind=rx), DIMENSION(6,m) :: da, dd
      t3 = (/ 10.0, 20.0, 5.0 /) ; s3 = (/ 35.0, 34.0, 33.0 /)
      a3 = 2300.0e-6_rx ; d3 = 2000.0e-6_rx
      si3 = (/ -2.0e-7_rx, 5.0e-6_rx, 5.0e-6_rx /) ; p3 = (/ 1.0e-6_rx, -1.0e-7_rx, 0.0_rx /)
      pa3 = 1.0 ; z3 = (/ 0.0, 500.0, 2000.0 /) ; l3 = 0.0 ; z0 = 0.0
      CALL buffderiv(bd, dd, t3, s3, a3, d3, si3, p3, pa3, z0, l3, m, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
      CALL buffderiv_an(ba, da, t3, s3, a3, d3, si3, p3, pa3, z0, l3, m, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
      CALL rel_be('negative nutrients, surface, Be', DBLE(ba), DBLE(bd), tol_be)
      DO k = 1, 6
         CALL scaled('negative nutrients, surface, d'//nm(k), DBLE(da(k,:)), DBLE(dd(k,:)), tol_o)
      END DO
      CALL buffderiv(bd, dd, t3, s3, a3*1025.0, d3*1025.0, si3*1025.0, p3*1025.0, pa3, z3, l3, m, 'mol/m3', 'Tpot   ', 'm ', &
                     optB='u74', optK1K2='l  ', optKf='pf')
      CALL buffderiv_an(ba, da, t3, s3, a3*1025.0, d3*1025.0, si3*1025.0, p3*1025.0, pa3, z3, l3, m, 'mol/m3', 'Tpot   ', 'm ', &
                        optB='u74', optK1K2='l  ', optKf='pf')
      CALL rel_be('negative nutrients, depth, mol/m3, Be', DBLE(ba), DBLE(bd), tol_be)
      DO k = 1, 6
         CALL scaled('negative nutrients, depth, mol/m3, d'//nm(k), DBLE(da(k,:)), DBLE(dd(k,:)), tol_o)
      END DO
   END SUBROUTINE chk_negative

   SUBROUTINE scaled(label, a, b, tol)
!     differences relative to the largest absolute value of b, so that derivatives that cross zero are not over-weighted
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=r8), DIMENSION(:), INTENT(in) :: a, b
      REAL(kind=r8), INTENT(in) :: tol
      REAL(kind=r8) :: dmax
      dmax = MAXVAL(ABS(a - b)) / MAXVAL(ABS(b))
      IF (dmax > tol) THEN
         WRITE (*,'(A,A,ES10.2)') '   FAIL: ', label, dmax
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE scaled

   SUBROUTINE rel_be(label, a, b, tol)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=r8), DIMENSION(:), INTENT(in) :: a, b
      REAL(kind=r8), INTENT(in) :: tol
      IF (MAXVAL(ABS(a/b - 1.0D0)) > tol) THEN
         WRITE (*,'(A,A,ES10.2)') '   FAIL: ', label, MAXVAL(ABS(a/b - 1.0D0))
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE rel_be

   SUBROUTINE fd(kfo, kd, dx, name)
!     centered finite difference of Be (buffderiv_an) at point i, compared with d_an(kd,i); kd = 1 Alk, 2 DIC, 5 T, 6 S
      CHARACTER(2), INTENT(in) :: kfo
      INTEGER, INTENT(in) :: kd
      REAL(kind=r8), INTENT(in) :: dx   ! step: umol/kg for Alk and DIC (given as 1e-7 mol/kg), degC or psu otherwise
      CHARACTER(*), INTENT(in) :: name
      REAL(kind=rx), DIMENSION(1) :: tp, sp, ap, dp, bp, bm
      REAL(kind=rx), DIMENSION(6,1) :: dd
      REAL(kind=rx), DIMENSION(1) :: t0, s0, a0, d0, si0, p0, pa0, z0, l0
      REAL(kind=rx) :: step
      step = REAL(dx, kind=rx)
      t0 = temp(i) ; s0 = sal(i) ; a0 = alk(i) ; d0 = dic(i) ; si0 = sil(i) ; p0 = phos(i) ; pa0 = patm(i) ; z0 = depth(i) ; l0 = lat(i)
      tp = t0 ; sp = s0 ; ap = a0 ; dp = d0
      SELECT CASE (kd)
      CASE (1) ; ap = a0 + step
      CASE (2) ; dp = d0 + step
      CASE (5) ; tp = t0 + step
      CASE (6) ; sp = s0 + step
      END SELECT
      CALL buffderiv_an(bp, dd, tp, sp, ap, dp, si0, p0, pa0, z0, l0, 1, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf=kfo)
      tp = t0 ; sp = s0 ; ap = a0 ; dp = d0
      SELECT CASE (kd)
      CASE (1) ; ap = a0 - step
      CASE (2) ; dp = d0 - step
      CASE (5) ; tp = t0 - step
      CASE (6) ; sp = s0 - step
      END SELECT
      CALL buffderiv_an(bm, dd, tp, sp, ap, dp, si0, p0, pa0, z0, l0, 1, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf=kfo)
      CALL chk('dBe/d'//name//' vs finite difference ('//kfo//')', DBLE(d_an(kd,i)), DBLE(bp(1) - bm(1)) / (2.0D0*DBLE(step)), 1.0D-5)
   END SUBROUTINE fd

   SUBROUTINE chk(label, got, ref, tol)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=r8), INTENT(in) :: got, ref, tol
      IF (ABS(got/ref - 1.0D0) > tol) THEN
         WRITE (*,'(A,A,A,I2,A,ES10.2)') '   FAIL: ', label, ' at point', i, ', relative difference', got/ref - 1.0D0
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE chk

END PROGRAM test_buffderiv_an
