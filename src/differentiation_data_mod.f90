Module differentiation_data_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Differentiation_Data, Differentiation_Function
!
  Type Differentiation_Data
!
     Private
!
     Integer(KIND=ikind)                         :: N, CS_N
     Real(KIND=rkind)                            :: CS_Factor, CS_A, CS_B, DX
     Real(KIND=rkind), Allocatable, Dimension(:) :: X, F, CS_X, CS_F
     Real(KIND=rkind), Allocatable, Dimension(:) :: dF_dx
     Logical                                     :: First_Order
!
  Contains
!
     Procedure, Private ::                        Differentiate_1_Table, Differentiate_1_Function
     Generic,   Public  :: First_Differential  => Differentiate_1_Table, Differentiate_1_Function
     Procedure, Private ::                        Differentiate_2_Table, Differentiate_2_Function
     Generic,   Public  :: Second_Differential => Differentiate_2_Table, Differentiate_2_Function
!
! TBD
!
  End Type Differentiation_Data
!
  Abstract Interface
     Function Differentiation_Function ( X ) Result ( ans )
       Use kind_parameters_mod
       Implicit None
       Real(KIND=rkind), Intent(in) :: X
       Real(KIND=rkind)             :: ans
     End Function Differentiation_Function
  End Interface
!
  Interface
!
     Module Function Differentiate_1_Table ( this, X, F, CS_Factor ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),              Intent(out) :: this
       Real(KIND=rkind), Allocatable, Dimension(:), Intent(in)  :: X, F
       Real(KIND=rkind),                            Intent(in)  :: CS_Factor
       Logical                                                  :: Success
     End Function Differentiate_1_Table
!
     Module Function Differentiate_1_Function ( this, A, B, N, Func ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),      Intent(out) :: this
       Real(KIND=rkind),                    Intent(in)  :: A, B
       Integer(KIND=ikind),                 Intent(in)  :: N
       Procedure ( Differentiation_Function ), Pointer  :: Func
       Logical                                          :: Success
     End Function Differentiate_1_Function
!
     Module Function Differentiate_2_Table ( this, X, F, CS_Factor ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),              Intent(out) :: this
       Real(KIND=rkind), Allocatable, Dimension(:), Intent(in)  :: X, F
       Real(KIND=rkind),                            Intent(in)  :: CS_Factor
       Logical                                                  :: Success
     End Function Differentiate_2_Table
!
     Module Function Differentiate_2_Function ( this, A, B, N, Func ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),      Intent(out) :: this
       Real(KIND=rkind),                    Intent(in)  :: A, B
       Integer(KIND=ikind),                 Intent(in)  :: N
       Procedure ( Differentiation_Function ), Pointer  :: Func
       Logical                                          :: Success
     End Function Differentiate_2_Function
!
  End Interface
!
End Module differentiation_data_mod
