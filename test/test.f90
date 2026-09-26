Program test
!
  Use kind_parameters_mod
  Use differentiation_data_mod
  Use differentiation_function_mod
!
  Implicit None
!
  Real(KIND=srkind), Parameter :: PI = 4.0_srkind * atan ( 1.0_srkind )
  Real(KIND=srkind), Parameter :: DEG2RAD = PI / 180.0_srkind
!
  Integer(KIND=ikind)                         :: i, N, CS_N
  Real(KIND=rkind)                            :: A, B, CS_Factor, tolXF, tol, h, CS_h
  Real(KIND=rkind), Allocatable, Dimension(:) :: X, F, Fp, Fpp, CS_X, CS_F, CS_Fp, CS_Fpp
  Real(KIND=rkind), Allocatable, Dimension(:) :: dF_dx, dF2_dx2
  Logical                                     :: debug = .true.
  Type ( Differentiation_Data )               :: DD
!
  Procedure ( Differentiation_Function ), Pointer :: F1 => null()
!
!****************************************************************************************************
! Tolerance corresponding to O(h**4) error
!****************************************************************************************************
!
  tolXF = 1.0e-4_rkind
  tol   = 3.0e-3_rkind
!
!****************************************************************************************************
! Input Constants
!****************************************************************************************************
!
  N         =    10_ikind
  A         =   0.0_rkind * DEG2RAD
  B         =  90.0_rkind * DEG2RAD
  h         = dble ( B - A ) / dble ( N - 1_ikind )
  CS_Factor =  2.0_rkind
  CS_N      = N * CS_Factor - 1
  CS_h      = dble ( B - A ) / dble ( CS_N - 1_ikind )
!
!****************************************************************************************************
! Differentiation function
!****************************************************************************************************
!
  F1 => Sin_Func
!
!****************************************************************************************************
! Input Data
!****************************************************************************************************
!
  Allocate ( X(N) )
  Do i = 1, N
     X(i) = dble(i-1) * h
  End Do
!
  Allocate ( F(N) )
  Do i = 1, N
     F(i) = Sin ( X(i) )
  End Do
!
!****************************************************************************************************
! Cubic Spline Data
!****************************************************************************************************
!
  Allocate ( CS_X(CS_N) )
  Do i = 1, CS_N
     CS_X(i) = dble(i-1) * CS_h
  End Do
!
  Allocate ( CS_F(CS_N) )
  Do i = 1, CS_N
     CS_F(i) = Sin ( CS_X(i) )
  End Do
!
!****************************************************************************************************
! First Derivative answers
!****************************************************************************************************
!
  Allocate ( Fp(N) )
  Do i = 1, N
     Fp(i) = Cos ( X(i) )
     If ( abs(Fp(i)) .le. 1.0e-16_rkind ) FP(i) = 0.0_rkind
  End Do
!
  Allocate ( CS_Fp(CS_N) )
  Do i = 1, CS_N
     CS_Fp(i) = Cos ( CS_X(i) )
     If ( abs(CS_Fp(i)) .le. 1.0e-16_rkind ) CS_FP(i) = 0.0_rkind
  End Do
!
!****************************************************************************************************
! Second Derivative answers
!****************************************************************************************************
!
  Allocate ( Fpp(N) )
  Do i = 1, N
     Fpp(i) = - Sin ( X(i) )
  End Do
!
  Allocate ( CS_Fpp(CS_N) )
  Do i = 1, CS_N
     CS_Fpp(i) = - Sin ( CS_X(i) )
  End Do
!
!****************************************************************************************************
! Debug for input
!****************************************************************************************************
!
  If ( debug ) Then
     Write ( *, '(a)' ) 'Input and Answers'
!                        12345 1234567890123456789012 1234567890123456789012 1234567890123456789012 1234567890123456789012 1234567890123456789012 1234567890123456789012
     Write ( *, '(a)' ) '  N             X                      F                    CS_X                   CS_F                  CS_Fp                  CS_Fpp'
     Do i = 1, N
        Write ( *, '(i5,6(1x,1pe22.15))'           ) i, X(i), F(i), CS_X(i), CS_F(i), CS_Fp(i), CS_Fpp(i)
     End Do
     Do i = N + 1, CS_N
        Write ( *, '(i5,2(1x,22x),4(1x,1pe22.15))' ) i,            CS_X(i), CS_F(i), CS_Fp(i), CS_Fpp(i)
     End Do
  End If
!
!****************************************************************************************************
! First Derivative table
!****************************************************************************************************
!
  If ( .not. DD%First_Differential ( X, F, CS_Factor )        ) Error Stop "Generation of 1st table failed"
  If ( debug ) Then
     Write ( *, '(a)' ) 'First Derivative Table output'
!                        12345     1234567890123456789012 1234567890123456789012      1234567890123456789012 1234567890123456789012      1234567890123456789012 1234567890123456789012
     Write ( *, '(a)' ) '  N             get_X                    CS_X                        get_F                  CS_F                   get_Differential            CS_Fp'
     Do i = 1, DD%get_N()
        If ( CS_Fp(i) .eq. 0.0_rkind ) Then
           Write ( *, '(i5,3(5x,2(1pe22.15,1x)),1pe22.15)' ) i, DD%get_X(i), CS_X(i), DD%get_F(i), CS_F(i), DD%get_Differential(i), CS_Fp(i), abs(DD%get_Differential(i)-CS_Fp(i))
        Else
           Write ( *, '(i5,3(5x,2(1pe22.15,1x)),1pe22.15)' ) i, DD%get_X(i), CS_X(i), DD%get_F(i), CS_F(i), DD%get_Differential(i), CS_Fp(i), abs(DD%get_Differential(i)-CS_Fp(i))/CS_Fp(i)
        End If
     End Do
  End If
  If ( Any ( absolute ( DD%get_X(),            CS_X,  tolXF ) ) ) Error Stop "X values of 1st table failed"
  If ( Any ( absolute ( DD%get_F(),            CS_F,  tolXF ) ) ) Error Stop "Function values of 1st table failed"
  If ( Any ( absolute ( DD%get_Differential(), CS_Fp, tol   ) ) ) Error Stop "dF/dx values of 1st table failed"
!
!****************************************************************************************************
! First derivative function
!****************************************************************************************************
!
  If ( .not. DD%First_Differential ( A, B, N, F1 )            ) Error Stop "Generation of 1st function failed"
  If ( debug ) Then
     Write ( *, '(a)' ) 'First Derivative Function output'
!                        12345     1234567890123456789012 1234567890123456789012      1234567890123456789012 1234567890123456789012      1234567890123456789012 1234567890123456789012
     Write ( *, '(a)' ) '  N              get_X                    X                        get_F                     F                     get_Differential             Fp'
     Do i = 1, DD%get_N()
        If ( Fp(i) .eq. 0.0_rkind ) Then
           Write ( *, '(i5,3(5x,2(1pe22.15,1x)),1pe22.15)' ) i, DD%get_X(i), X(i), DD%get_F(i), F(i), DD%get_Differential(i), Fp(i), abs(DD%get_Differential(i)-Fp(i))
        Else
           Write ( *, '(i5,3(5x,2(1pe22.15,1x)),1pe22.15)' ) i, DD%get_X(i), X(i), DD%get_F(i), F(i), DD%get_Differential(i), Fp(i), abs(DD%get_Differential(i)-Fp(i))/Fp(i)
        End If
     End Do
  End If
  If ( Any ( absolute ( DD%get_X(),            X,  tolXF ) ) ) Error Stop "X values of 1st function failed"
  If ( Any ( absolute ( DD%get_F(),            F,  tolXF ) ) ) Error Stop "Function values of 1st function failed"
  If ( Any ( absolute ( DD%get_Differential(), Fp, tol   ) ) ) Error Stop "dF/dx values of 1st function failed"

stop "Debug"
!
!****************************************************************************************************
! Second derivative table
!****************************************************************************************************
!
!  If ( .not. DD%Second_Differential ( X, F, CS_Factor )     ) Error Stop "Generation of 2nd table failed"
!
!****************************************************************************************************
! Second derivative function
!****************************************************************************************************
!
!  F1 => Sin_Func
!  If ( .not. DD%Second_Differential ( A, B, N, F1 )         ) Error Stop "Generation of 2nd function failed"
!
!****************************************************************************************************
! All passed
!****************************************************************************************************
!
  Print *, "Test passed."
!
Contains
!
  elemental function absolute ( val, expect, tol ) result ( failed )
    implicit none
    real(KIND=rkind), Intent(in) :: val, expect, tol
    logical                      :: failed
    real(KIND=rkind)             :: re
    if ( expect .ne. 0.0_rkind ) Then
       re = abs(val-expect)/abs(expect)
    else
       re = abs(val-expect)
    end if
    if ( re .le. tol ) then
       failed = .false.
    else
       failed = .true.
    end If
 end function absolute
!
End Program test
