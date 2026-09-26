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
     Procedure, Public  :: get_N
     Procedure, Private ::                     get_X_array,            get_X_element
     Generic,   Public  :: get_X            => get_X_array,            get_X_element
     Procedure, Private ::                     get_F_array,            get_F_element
     Generic,   Public  :: get_F            => get_F_array,            get_F_element
     Procedure, Private ::                     get_Differential_array, get_Differential_element
     Generic,   Public  :: get_Differential => get_Differential_array, get_Differential_element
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
     End    Function Differentiate_1_Table
!
     Module Function Differentiate_1_Function ( this, A, B, N, Func ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),      Intent(out) :: this
       Real(KIND=rkind),                    Intent(in)  :: A, B
       Integer(KIND=ikind),                 Intent(in)  :: N
       Procedure ( Differentiation_Function ), Pointer  :: Func
       Logical                                          :: Success
     End    Function Differentiate_1_Function
!
     Module Function Differentiate_2_Table ( this, X, F, CS_Factor ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),              Intent(out) :: this
       Real(KIND=rkind), Allocatable, Dimension(:), Intent(in)  :: X, F
       Real(KIND=rkind),                            Intent(in)  :: CS_Factor
       Logical                                                  :: Success
     End    Function Differentiate_2_Table
!
     Module Function Differentiate_2_Function ( this, A, B, N, Func ) Result ( Success )
       Implicit None
       Class ( Differentiation_Data ),      Intent(out) :: this
       Real(KIND=rkind),                    Intent(in)  :: A, B
       Integer(KIND=ikind),                 Intent(in)  :: N
       Procedure ( Differentiation_Function ), Pointer  :: Func
       Logical                                          :: Success
     End    Function Differentiate_2_Function
!
     Module Function get_N ( this ) Result ( N )
       Implicit None
       Class ( Differentiation_Data ), Intent(in) :: this
       Integer(KIND=ikind)                        :: N
     End    Function get_N
!
     Module Function get_X_array ( this ) Result ( array )
       Implicit None
       Class ( Differentiation_Data ),  Intent(in) :: this
       Real(KIND=rkind), Allocatable, Dimension(:) :: array
     End    Function get_X_array
!
     Module Function get_X_element ( this, ind ) Result ( element )
       Implicit None
       Class ( Differentiation_Data ), Intent(in) :: this
       Integer(KIND=ikind),            Intent(in) :: ind
       Real(KIND=rkind)                           :: element
     End    Function get_X_element
!
     Module Function get_F_array ( this ) Result ( array )
       Implicit None
       Class ( Differentiation_Data ),  Intent(in) :: this
       Real(KIND=rkind), Allocatable, Dimension(:) :: array
     End    Function get_F_array
!
     Module Function get_F_element ( this, ind ) Result ( element )
       Implicit None
       Class ( Differentiation_Data ), Intent(in) :: this
       Integer(KIND=ikind),            Intent(in) :: ind
       Real(KIND=rkind)                           :: element
     End    Function get_F_element
!
     Module Function get_Differential_array ( this ) Result ( array )
       Implicit None
       Class ( Differentiation_Data ),  Intent(in) :: this
       Real(KIND=rkind), Allocatable, Dimension(:) :: array
     End    Function get_Differential_array
!
     Module Function get_Differential_element ( this, ind ) Result ( element )
       Implicit None
       Class ( Differentiation_Data ), Intent(in) :: this
       Integer(KIND=ikind),            Intent(in) :: ind
       Real(KIND=rkind)                           :: element
     End    Function get_Differential_element
!
  End Interface
!
End Module differentiation_data_mod
