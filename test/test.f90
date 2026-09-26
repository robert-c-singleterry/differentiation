Program test
!
  Use kind_parameters_mod
  Use differentiation_data_mod
  Use differentiation_function_mod
!
  Implicit None
!
  Integer(KIND=ikind)                         :: N, i
  Real(KIND=rkind)                            :: A, B, CS_Factor
  Real(KIND=rkind), Allocatable, Dimension(:) :: X, F, Fp, Fpp
  Type ( Differentiation_Data )               :: DD
!
  Procedure ( Differentiation_Function ), Pointer :: F1 => null()
!
  N         =    19_ikind
  A         =   0.0_rkind
  B         = 180.0_rkind
  CS_Factor =  10.0_rkind
!
  Allocate ( X(N) )
  Do i = 1, N
     X(i) = (i-1) * ( B - A ) / ( N - 1_ikind )
  End Do
!
  Allocate ( F(N) )
  Do i = 1, N
     F(i) = SinD ( X(i) )
  End Do
!
  Allocate ( Fp(N) )
  Do i = 1, N
     Fp(i) = CosD ( X(i) )
  End Do
!
  Allocate ( Fpp(N) )
  Do i = 1, N
     Fp(i) = - CosD ( X(i) )
  End Do
!
  F1 => Sin_Func
  If ( .not. DD%First_Differential  ( X, F, CS_Factor ) ) Error Stop "1st table failed"
  If ( .not. DD%First_Differential  ( A, B, N, F1     ) ) Error Stop "1st function failed"
  If ( .not. DD%Second_Differential ( X, F, CS_Factor ) ) Error Stop "2nd table failed"
  If ( .not. DD%Second_Differential ( A, B, N, F1     ) ) Error Stop "2nd function failed"
!
End Program test
