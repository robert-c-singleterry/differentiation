Module differentiation_data_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Differentiation_Data
!
  Type Differentiation_Data
     Private
     Integer(KIND=ikind)                         :: N, CS_N
     Real(KIND=rkind)                            :: CS_Factor
     Real(KIND=rkind), Allocatable, Dimension(:) :: X, F, CS_X, CS_F
     Real(KIND=rkind), Allocatable, Dimension(:) :: dF_dx
  Contains
     Procedure, Public  :: Differential
  End Type Differentiation_Data
!
  Abstract Interface
     Function Differential_Function ( X ) Result ( ans )
       Use kind_parameters_mod
       Implicit None
       Real(KIND=rkind), Intent(in) :: X
       Real(KIND=rkind)             :: ans
     End Function Differential_Function
  End Interface
!
  Interface
!
     Module Function Differentiate_Table ( this, X, F, CS_Factor ) Result ( Success )
       Implicit None
       Class ( Differential_Data ), Intent(in) :: this
       Real(KIND=rkind),            Intent(in) :: X, F
       Integer(KIND=ikind),         Intent(in) :: CS_Factor
       Logical                                 :: Success
     End Function Differentiate_Table
!
     Module Function Differentiate_Function ( this, CS_N, Func ) Result ( Success )
       Implicit None
       Class ( Differential_Data ),      Intent(in) :: this
       Integer(KIND=ikind),              Intent(in) :: CS_N
       Procedure ( Differential_Function ), Pointer :: Func
       Logical                                      :: Success
     End Function Differentiate_Function
!
  End Interface
!
End Module differentiation_data_mod
