!> \file time_buffderiv.f90
!! \BRIEF Fortran 90 program to time buffderiv (automatic differentiation) and buffderiv_an (analytical derivatives)
!!
!! Both routines first solve for pH (as vars does). The timing is for N surface records, repeated nrep times.
!! vars and buffsun are timed too, as references. Case 1 is a surface mol/kg case (the fast path of buffderiv_an, and the
!! general path forced with buffderiv_an_general); case 2 needs the general path (mol/m3, Tpot, depth in m, K1 and K2 of Millero).
PROGRAM time_buffderiv

   USE msingledouble
   USE mvars
   USE mbuffsun
   USE mbuffderiv
   USE mbuffderiv_an

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 20000, nrep = 5
   REAL(kind=rx), DIMENSION(n) :: temp, sal, alk, dic, sil, phos, patm, depth, lat, Be, Rf
   REAL(kind=rx), DIMENSION(n) :: ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis
   REAL(kind=rx), DIMENSION(6,n) :: dBe
   REAL(kind=r8) :: t0, t1, tv, tb, tad, tan, tgen, tad2, tan2
   REAL(kind=rx), DIMENSION(n) :: depm
   INTEGER :: i, k

   DO i = 1, n
      temp(i) = 0.0 + 30.0 * REAL(MOD(i*37, 1000)) / 1000.0
      sal(i)  = 31.0 + 7.0 * REAL(MOD(i*91, 1000)) / 1000.0
      alk(i)  = (2200.0 + 200.0 * REAL(MOD(i*53, 1000)) / 1000.0) * 1.0e-6
      dic(i)  = (1950.0 + 300.0 * REAL(MOD(i*29, 1000)) / 1000.0) * 1.0e-6
      phos(i) = (REAL(MOD(i, 3))) * 1.0e-6
      sil(i)  = (10.0 * REAL(MOD(i, 7))) * 1.0e-6
   END DO
   patm = 1.0 ; depth = 0.0 ; lat = 0.0

   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL vars(ph, pco2, fco2, co2, hco3, co3, OmegaA, OmegaC, BetaD, rhoSW, p, tempis, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, &
                'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
   END DO
   CALL CPU_TIME(t1) ; tv = (t1 - t0) / (REAL(nrep) * n)
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffsun(Be, Rf, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
   END DO
   CALL CPU_TIME(t1) ; tb = (t1 - t0) / (REAL(nrep) * n)
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffderiv(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
   END DO
   CALL CPU_TIME(t1) ; tad = (t1 - t0) / (REAL(nrep) * n)
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffderiv_an(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
   END DO
   CALL CPU_TIME(t1) ; tan = (t1 - t0) / (REAL(nrep) * n)

   buffderiv_an_general = .TRUE.
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffderiv_an(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depth, lat, n, 'mol/kg', 'Tinsitu', 'db', optB='u74', optK1K2='l  ', optKf='dg')
   END DO
   CALL CPU_TIME(t1) ; tgen = (t1 - t0) / (REAL(nrep) * n)
   buffderiv_an_general = .FALSE.

!  Case 2: mol/m3, potential temperature, depth in m, Millero K1 and K2
   DO i = 1, n
      depm(i) = 3000.0 * REAL(MOD(i*11, 1000)) / 1000.0
   END DO
   alk = alk * 1025.0 ; dic = dic * 1025.0 ; sil = sil * 1025.0 ; phos = phos * 1025.0
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffderiv(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depm, lat, n, 'mol/m3', 'Tpot   ', 'm ', optB='u74', optK1K2='m10', optKf='pf')
   END DO
   CALL CPU_TIME(t1) ; tad2 = (t1 - t0) / (REAL(nrep) * n)
   CALL CPU_TIME(t0)
   DO k = 1, nrep
      CALL buffderiv_an(Be, dBe, temp, sal, alk, dic, sil, phos, patm, depm, lat, n, 'mol/m3', 'Tpot   ', 'm ', optB='u74', optK1K2='m10', optKf='pf')
   END DO
   CALL CPU_TIME(t1) ; tan2 = (t1 - t0) / (REAL(nrep) * n)

   WRITE (*,'(A,I7,A,I2,A)') ' CPU time per record (microseconds), n =', n, ', ', nrep, ' repeats'
   WRITE (*,'(A)') ' Case 1: surface, mol/kg, Tinsitu, K1 and K2 of Lueker'
   WRITE (*,'(A,F10.2)') '   vars                              ', tv  * 1.0D6
   WRITE (*,'(A,F10.2)') '   buffsun                           ', tb  * 1.0D6
   WRITE (*,'(A,F10.2)') '   buffderiv   (automatic diff)      ', tad * 1.0D6
   WRITE (*,'(A,F10.2)') '   buffderiv_an, fast path           ', tan * 1.0D6
   WRITE (*,'(A,F10.2)') '   buffderiv_an, general path        ', tgen * 1.0D6
   WRITE (*,'(A,2F6.2)') '   ratios AD / fast, AD / general    ', tad / tan, tad / tgen
   WRITE (*,'(A)') ' Case 2: mol/m3, Tpot, depth in m (0 to 3000), K1 and K2 of Millero (general path only)'
   WRITE (*,'(A,F10.2)') '   buffderiv   (automatic diff)      ', tad2 * 1.0D6
   WRITE (*,'(A,F10.2)') '   buffderiv_an, general path        ', tan2 * 1.0D6
   WRITE (*,'(A,F6.2)')  '   ratio AD / general                ', tad2 / tan2

END PROGRAM time_buffderiv
