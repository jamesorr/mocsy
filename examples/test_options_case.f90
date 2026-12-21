!> \file test_options_case.f90
!! \BRIEF Fortran 90 program to test that the character options are accepted without regard to case
!!
!! Every routine compares its options as lcase(trim(opt)) == 'lowercase literal'. This program calls vars, buffsun,
!! buffesm, buffderiv, derivauto, and phizero with each option written in lowercase (reference), in the documented
!! mixed case (e.g. 'Tinsitu'), and in all capitals, and requires bit-identical results.
PROGRAM test_options_case

   USE msingledouble
   USE mvars
   USE mbuffsun
   USE mbuffesm
   USE mbuffderiv
   USE mderivauto
   USE gasx
   USE mbuffderiv_an
   USE misocapnic
   USE moaeeff
   USE gsw_mod_toolbox, ONLY: gsw_sa_from_sp

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 2
   INTEGER, PARAMETER :: nv = 3          ! number of spellings: lowercase, documented case, capitals
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat
   REAL(kind=rx), DIMENSION(n) :: ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
   REAL(kind=rx), DIMENSION(n) :: Be, Rf, gDIC, bDIC, oDIC, gALK, bALK, oALK, RfE
   REAL(kind=rx), DIMENSION(6,n) :: dBe
   REAL(kind=r8), DIMENSION(n) :: phi0   ! phizero always returns r8
   REAL(kind=rx), DIMENSION(n,6) :: der, d2, d3, d4, d5, d6, d7, d8
   REAL(kind=rx), DIMENSION(n) :: ref_ph, ref_Rf, ref_Be, ref_gDIC
   REAL(kind=r8), DIMENSION(n) :: ref_phi0
   REAL(kind=rx), DIMENSION(6,n) :: ref_dBe
   REAL(kind=rx), DIMENSION(n,6) :: ref_der
   CHARACTER(6), DIMENSION(nv) :: cCON
   CHARACTER(7), DIMENSION(nv) :: cT, cGAS
   CHARACTER(2), DIMENSION(nv) :: cP, cKf
   CHARACTER(3), DIMENSION(nv) :: cB, cK1K2
   CHARACTER(4), DIMENSION(nv) :: cS
   CHARACTER(3), DIMENSION(nv) :: cgas2
   INTEGER :: k, nfail

   temp  = (/ 20.0, 2.0 /)
   sal   = (/ 35.2, 34.9 /)
   alk   = (/ 2300.0, 2250.0 /) * 1.0e-6_rx
   dic   = (/ 2050.0, 2200.0 /) * 1.0e-6_rx
   sil   = (/ 5.0, 60.0 /) * 1.0e-6_rx
   phos  = (/ 0.5, 2.0 /) * 1.0e-6_rx
   patm  = 1.0
   depth = (/ 0.0, 1000.0 /)
   lat   = (/ 30.0, -50.0 /)

!  Spelling 1: lowercase;  2: documented case;  3: all capitals
   cCON  = (/ 'mol/kg', 'mol/kg', 'MOL/KG' /)
   cT    = (/ 'tinsitu', 'Tinsitu', 'TINSITU' /)
   cP    = (/ 'db', 'db', 'DB' /)
   cB    = (/ 'u74', 'u74', 'U74' /)
   cK1K2 = (/ 'l  ', 'l  ', 'L  ' /)
   cKf   = (/ 'dg', 'dg', 'DG' /)
   cGAS  = (/ 'pinsitu', 'Pinsitu', 'PINSITU' /)
   cS    = (/ 'sprc', 'Sprc', 'SPRC' /)
   cgas2 = (/ 'co2', 'co2', 'CO2' /)

   nfail = 0
   DO k = 1, nv
      CALL vars(ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis,            &
                temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                                &
                cCON(k), cT(k), cP(k), optB=cB(k), optK1K2=cK1K2(k), optKf=cKf(k), optGAS=cGAS(k), optS=cS(k))
      CALL buffsun(Be, Rf, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                     &
                cCON(k), cT(k), cP(k), optB=cB(k), optK1K2=cK1K2(k), optKf=cKf(k), optGAS=cGAS(k), optS=cS(k))
      CALL buffesm(gDIC, bDIC, oDIC, gALK, bALK, oALK, RfE, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, &
                cCON(k), cT(k), cP(k), optB=cB(k), optK1K2=cK1K2(k), optKf=cKf(k), optGAS=cGAS(k), optS=cS(k))
      CALL buffderiv(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                  &
                cCON(k), cT(k), cP(k), optB=cB(k), optK1K2=cK1K2(k), optKf=cKf(k), optGAS=cGAS(k))
      CALL derivauto(der, d2, d3, d4, d5, d6, d7, d8, temp, sal, alk, dic, sil, phos, patm, depth, lat, n,                      &
                cCON(k), cT(k), cP(k), optB=cB(k), optK1K2=cK1K2(k), optKf=cKf(k), optGAS=cGAS(k))
      CALL phizero(cgas2(k), temp, sal, n, phi0)
      IF (k == 1) THEN
         ref_ph = ph ; ref_Rf = Rf ; ref_Be = Be ; ref_dBe = dBe ; ref_gDIC = gDIC ; ref_phi0 = phi0 ; ref_der = der
      ELSE
         CALL same('vars pH       ', ph,    ref_ph)
         CALL same('buffsun Rf    ', Rf,    ref_Rf)
         CALL same('buffesm gDIC  ', gDIC,  ref_gDIC)
         CALL same('buffderiv Be  ', Be,    ref_Be)
         CALL same('buffderiv dBe ', RESHAPE(dBe, (/ 6*n /)), RESHAPE(ref_dBe, (/ 6*n /)))
         CALL same('derivauto     ', RESHAPE(der, (/ 6*n /)), RESHAPE(ref_der, (/ 6*n /)))
         IF (ANY(phi0 /= ref_phi0)) THEN
            WRITE (*,'(A,I2)') '   FAIL: phizero', k
            nfail = nfail + 1
         ENDIF
      ENDIF
   END DO

!  Tpot and Tcsv spellings (vars only); Sabs spellings
   CALL pair('Tpot   ', 'tpot   ', 'TPOT   ', 'Sprc', 'sprc')
   CALL pair('Tcsv   ', 'tcsv   ', 'TCSV   ', 'Sabs', 'sabs')
   CALL pair('Tpot   ', 'tpot   ', 'TPOT   ', 'Sabs', 'SABS')

!  Default optB: vars, vars_pertK, and constants must default to 'u74' (Uppstrom, 1974), as the other routines do
   CALL chk_default_optB()

!  Absolute salinity: the same water given as Sabs must give the same Be, Rf, and derivatives as with Sprc
   CALL chk_sabs()

   IF (nfail == 0) THEN
      WRITE (*,*) 'test_options_case: all checks passed'
   ELSE
      WRITE (*,*) 'test_options_case: ', nfail, ' checks FAILED'
      STOP 1
   ENDIF

CONTAINS

   SUBROUTINE chk_default_optB()
      REAL(kind=rx), DIMENSION(1) :: t1, s1, a1, d1, si1, p1, pa1, z1, la1, phd, phe
      REAL(kind=rx), DIMENSION(1) :: x1, x2, x3, x4, x5, x6, x7, x8, x9, x10, x11
      t1 = 15.0 ; s1 = 35.0 ; a1 = 2300.0e-6_rx ; d1 = 2000.0e-6_rx ; si1 = 5.0e-6_rx ; p1 = 1.0e-6_rx
      pa1 = 1.0 ; z1 = 0.0 ; la1 = 0.0
      CALL vars(phd, x1, x2, x3, x4, x5, x6, x7, x8, x9, x10, x11, t1, s1, a1, d1, si1, p1, pa1, z1, la1, 1, &
                'mol/kg', 'Tinsitu', 'db', optK1K2='l  ', optKf='dg')
      CALL vars(phe, x1, x2, x3, x4, x5, x6, x7, x8, x9, x10, x11, t1, s1, a1, d1, si1, p1, pa1, z1, la1, 1, &
                'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
      IF (phd(1) /= phe(1)) THEN
         WRITE (*,*) '   FAIL: default optB of vars is not u74'
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE chk_default_optB

   SUBROUTINE chk_sabs()
!     buffsun, buffesm, buffderiv_an, isocapnic, and oaeeff convert Sabs to practical salinity once (in vars_sprac) and
!     must then give constants practical salinity. Before 2026-12 they passed optS = 'Sabs' to constants as well,
!     which converted a second time.
      REAL(kind=rx), DIMENSION(2) :: sa, lon, zz, rf1, rf2, be1, be2, q1, q2, e1, e2, g1, g2, x1, x2, x3, x4, x5, x6
      REAL(kind=rx), DIMENSION(6,2) :: da1, da2
      REAL(kind=r8), PARAMETER :: tol = MERGE(1.0D-9, 1.0D-3, KIND(1.0_rx) == KIND(1.0D0))
      INTEGER :: j
      lon = (/ -30.0, 100.0 /)
      zz  = 0.0
      DO j = 1, 2
         sa(j) = REAL(gsw_sa_from_sp(DBLE(sal(j)), 0.0D0, DBLE(lon(j)), DBLE(lat(j))), kind=rx)
      END DO
      CALL buffsun(be1, rf1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                   optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL buffsun(be2, rf2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                   optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      CALL cmp('Sabs buffsun Be', be2, be1, tol) ; CALL cmp('Sabs buffsun Rf', rf2, rf1, tol)
      CALL buffesm(g1, x1, x2, x3, x4, x5, rf1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                   optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL buffesm(g2, x1, x2, x3, x4, x5, rf2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                   optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      CALL cmp('Sabs buffesm gammaDIC', g2, g1, tol)
      CALL buffderiv_an(be1, da1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                        optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL buffderiv_an(be2, da2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                        optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      CALL cmp('Sabs buffderiv_an Be', be2, be1, tol)
      CALL cmp('Sabs buffderiv_an dBe/dS', da2(6,:), da1(6,:), tol)
      CALL cmp('Sabs buffderiv_an dBe/dT', da2(5,:), da1(5,:), tol)
!     the same through the general path of buffderiv_an (constants_DNAD)
      buffderiv_an_general = .TRUE.
      CALL buffderiv_an(be1, da1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                        optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL buffderiv_an(be2, da2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                        optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      buffderiv_an_general = .FALSE.
      CALL cmp('Sabs buffderiv_an general path Be', be2, be1, tol)
      CALL cmp('Sabs buffderiv_an general path dBe/dT', da2(5,:), da1(5,:), tol)
      CALL isocapnic(q1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                     optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL isocapnic(q2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                     optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      CALL cmp('Sabs isocapnic', q2, q1, tol)
      CALL oaeeff(e1, temp, sal, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                  optB='u74', optK1K2='l  ', optKf='dg', optS='Sprc', lon=lon)
      CALL oaeeff(e2, temp, sa, alk, dic, sil, phos, patm, zz, lat, n, 'mol/kg', 'Tinsitu', 'db', &
                  optB='u74', optK1K2='l  ', optKf='dg', optS='Sabs', lon=lon)
      CALL cmp('Sabs oaeeff', e2, e1, tol)
   END SUBROUTINE chk_sabs

   SUBROUTINE cmp(label, a, b, tol)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=rx), DIMENSION(:), INTENT(in) :: a, b
      REAL(kind=r8), INTENT(in) :: tol
      IF (ANY(ABS(DBLE(a)/DBLE(b) - 1.0D0) > tol)) THEN
         WRITE (*,'(A,A,ES10.2)') '   FAIL: ', label, MAXVAL(ABS(DBLE(a)/DBLE(b) - 1.0D0))
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE cmp

   SUBROUTINE same(label, a, b)
      CHARACTER(*), INTENT(in) :: label
      REAL(kind=rx), DIMENSION(:), INTENT(in) :: a, b
      IF (ANY(a /= b)) THEN
         WRITE (*,'(A,A,I2)') '   FAIL: ', label, k
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE same

   SUBROUTINE pair(tdoc, tlow, tup, sdoc, slow)
!     Compare vars for Tpot / Tcsv and Sprc / Sabs spellings: documented case, lowercase, and capitals
      CHARACTER(7), INTENT(in) :: tdoc, tlow, tup
      CHARACTER(4), INTENT(in) :: sdoc, slow
      REAL(kind=rx), DIMENSION(n) :: phA, phB, phC, lonv
      lonv = (/ 20.0, 100.0 /)
      CALL vars(phA, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, &
                'mol/kg', tdoc, 'db', optB='u74', optK1K2='l  ', optKf='dg', optGAS='Pinsitu', optS=sdoc, lon=lonv)
      CALL vars(phB, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, &
                'mol/kg', tlow, 'db', optB='u74', optK1K2='l  ', optKf='dg', optGAS='pinsitu', optS=slow, lon=lonv)
      CALL vars(phC, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, &
                'MOL/KG', tup, 'DB', optB='U74', optK1K2='L  ', optKf='DG', optGAS='PINSITU', optS=ucase4(sdoc), lon=lonv)
      IF (ANY(phA /= phB) .OR. ANY(phA /= phC)) THEN
         WRITE (*,'(A,A,A,A)') '   FAIL: vars ', tdoc, ' ', sdoc
         nfail = nfail + 1
      ENDIF
   END SUBROUTINE pair

   FUNCTION ucase4(a) RESULT(u)
      CHARACTER(4), INTENT(in) :: a
      CHARACTER(4) :: u
      INTEGER :: m
      u = a
      DO m = 1, 4
         IF (a(m:m) >= 'a' .AND. a(m:m) <= 'z') u(m:m) = ACHAR(IACHAR(a(m:m)) - 32)
      END DO
   END FUNCTION ucase4

END PROGRAM test_options_case
