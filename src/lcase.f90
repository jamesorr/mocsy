!> \file lcase.f90
!! \BRIEF
!> Module with the helper function lcase, used to compare character options without regard to case
MODULE mlcase
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: lcase
CONTAINS

!>    Returns a copy of a string with all the ASCII capital letters converted to lowercase.
!!    All the option strings (optT, optP, optCON, optB, optK1K2, optKf, optGAS, optS) are compared as
!!    lcase(trim(opt)) == 'lowercase literal', so that e.g. 'Tinsitu', 'tinsitu', and 'TINSITU' are all accepted.
PURE FUNCTION lcase(str) RESULT(low)
  CHARACTER(LEN=*), INTENT(in) :: str
  CHARACTER(LEN=LEN(str))      :: low
  INTEGER :: i, k
  low = str
  DO i = 1, LEN(str)
     k = IACHAR(str(i:i))
     IF (k >= IACHAR('A') .AND. k <= IACHAR('Z')) low(i:i) = ACHAR(k + 32)
  END DO
END FUNCTION lcase

END MODULE mlcase
