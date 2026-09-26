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
! First derivative coefficients for a 4th-order central differencing scheme for a first-order derivative on a uniform table of data (x, y) with spacing h, a 5-point stencil is required
!
  Real(KIND=rkind), Parameter, Dimension(5) :: Yp1   = [ -25.0_rkind, +48.0_rkind, -36.0_rkind, +16.0_rkind, - 3.0_rkind ]
  Real(KIND=rkind), Parameter, Dimension(5) :: Yp2   = [ - 3.0_rkind, -10.0_rkind, +18.0_rkind, - 6.0_rkind, + 1.0_rkind ]
  Real(KIND=rkind), Parameter, Dimension(5) :: YpN1  = [ -Yp2(5),     -Yp2(4),     -Yp2(3),     -Yp2(2),     -Yp2(1)     ]
  Real(KIND=rkind), Parameter, Dimension(5) :: YpN0  = [ -Yp1(5),     -Yp1(4),     -Yp1(3),     -Yp1(2),     -Yp1(1)     ]
  Real(KIND=rkind), Parameter, Dimension(4) :: Ypf   = [ -1.0_rkind, +8.0_rkind, -8.0_rkind, +1.0_rkind ]
!
! Second derivative coefficients for a 4th-order central differencing scheme for a second-order derivative on a uniform table of data (x, y) with spacing h, a 5-point stencil is required
!
  Real(KIND=rkind), Parameter, Dimension(6) :: Ypp1  = [ +45.0_rkind, -154.0_rkind, +214.0_rkind, -156.0_rkind, +61.0_rkind, -10.0_rkind ]
  Real(KIND=rkind), Parameter, Dimension(6) :: Ypp2  = [ +10.0_rkind, - 15.0_rkind, -  4.0_rkind, + 14.0_rkind, - 6.0_rkind, + 1.0_rkind ]
  Real(KIND=rkind), Parameter, Dimension(6) :: YppN1 = [ +Ypp2(6),    +Ypp2(5),     +Ypp2(4),     +Ypp2(3),     +Ypp2(2),    +Ypp2(1)    ]
  Real(KIND=rkind), Parameter, Dimension(6) :: YppN0 = [ +Ypp1(6),    +Ypp1(5),     +Ypp1(4),     +Ypp1(3),     +Ypp1(2),    +Ypp1(1)    ]
  Real(KIND=rkind), Parameter, Dimension(5) :: Yppf  = [ -1.0_rkind, +16.0_rkind, -30.0_rkind, +16.0_rkind, -1.0_rkind ]
!
End Module differentiation_data_mod
