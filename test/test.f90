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
  Real(KIND=rkind)                            :: A, B, CS_Factor, tolXF, tol1, tol2, h, CS_h
  Real(KIND=rkind), Allocatable, Dimension(:) :: X, F, Fp, Fpp, CS_X, CS_F, CS_Fp, CS_Fpp
  Real(KIND=rkind), Allocatable, Dimension(:) :: dF_dx, dF2_dx2
  Type ( Differentiation_Data )               :: DD
!
  Procedure ( Differentiation_Function ), Pointer :: F1 => null()
!
!****************************************************************************************************
! Tolerance corresponding to O(h**4) error
!****************************************************************************************************
!
  tolXF = 1.0e-6_rkind
  tol1  = 3.0e-5_rkind
  tol2  = 4.0e-4_rkind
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
! First Derivative table
!****************************************************************************************************
!
  If ( .not. DD%First_Differential ( X, F, CS_Factor )              ) Error Stop "Generation of 1st table failed"
  If ( Any ( absolute ( DD%get_X(),             CS_X,     tolXF ) ) ) Error Stop "X values of 1st table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_X(i),            CS_X(i),  tolXF )   ) Error Stop "X values of 1st table failed for element"
  End Do
  If ( Any ( absolute ( DD%get_F(),             CS_F,     tolXF ) ) ) Error Stop "Function values of 1st table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_F(i),            CS_F(i),  tolXF )   ) Error Stop "Function values of 1st table failed for element"
  End Do
  If ( Any ( absolute ( DD%get_Differential(),  CS_Fp,    tol1  ) ) ) Error Stop "dF/dx values of 1st table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_Differential(i), CS_Fp(i), tol1  )   ) Error Stop "dF/dx values of 1st table failed for element"
  End Do
!
!****************************************************************************************************
! First derivative function
!****************************************************************************************************
!
  If ( .not. DD%First_Differential ( A, B, CS_N, F1 )               ) Error Stop "Generation of 1st function failed"
  If ( Any ( absolute ( DD%get_X(),             CS_X,     tolXF ) ) ) Error Stop "X values of 1st function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_X(i),            CS_X(i),  tolXF )   ) Error Stop "X values of 1st function failed for element"
  End Do
  If ( Any ( absolute ( DD%get_F(),             CS_F,     tolXF ) ) ) Error Stop "Function values of 1st function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_F(i),            CS_F(i),  tolXF )   ) Error Stop "Function values of 1st function failed for element"
  End Do
  If ( Any ( absolute ( DD%get_Differential(),  CS_Fp,    tol1  ) ) ) Error Stop "dF/dx values of 1st function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_Differential(i), CS_Fp(i), tol1  )   ) Error Stop "dF/dx values of 1st function failed for element"
  End Do
!
!****************************************************************************************************
! Second derivative table
!****************************************************************************************************
!
  If ( .not. DD%Second_Differential ( X, F, CS_Factor )          ) Error Stop "Generation of 2nd table failed"
  If ( Any ( absolute ( DD%get_X(),             CS_X,      tolXF ) ) ) Error Stop "X values of 2nd table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_X(i),            CS_X(i),   tolXF )   ) Error Stop "X values of 2nd table failed for element"
  End Do
  If ( Any ( absolute ( DD%get_F(),             CS_F,      tolXF ) ) ) Error Stop "Function values of 2nd table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_F(i),            CS_F(i),   tolXF )   ) Error Stop "Function values of 2nd table failed for element"
  End Do
  If ( Any ( absolute ( DD%get_Differential(),  CS_Fpp,    tol2  ) ) ) Error Stop "dF/dx values of 2nd table failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_Differential(i), CS_Fpp(i), tol2  )   ) Error Stop "dF/dx values of 2nd table failed for element"
  End Do
!
!****************************************************************************************************
! Second derivative function
!****************************************************************************************************
!
  F1 => Sin_Func
  If ( .not. DD%Second_Differential ( A, B, CS_N, F1 )               ) Error Stop "Generation of 2nd function failed"
  If ( Any ( absolute ( DD%get_X(),             CS_X,     tolXF  ) ) ) Error Stop "X values of 2nd function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_X(i),            CS_X(i),   tolXF )   ) Error Stop "X values of 2nd function failed for element"
  End Do
  If ( Any ( absolute ( DD%get_F(),             CS_F,      tolXF ) ) ) Error Stop "Function values of 2nd function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_F(i),            CS_F(i),   tolXF )   ) Error Stop "Function values of 2nd function failed for element"
  End Do
  If ( Any ( absolute ( DD%get_Differential(),  CS_Fpp,    tol2  ) ) ) Error Stop "dF/dx values of 2nd function failed"
  Do i = 1, DD%get_N()
     If (    absolute ( DD%get_Differential(i), CS_Fpp(i), tol2  )   ) Error Stop "dF/dx values of 2nd function failed for element"
  End Do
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
