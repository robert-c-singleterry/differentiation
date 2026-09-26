Module differentiation_function_mod
!
  Use kind_parameters_mod
!
  Implicit None
!
  Private
  Public :: Sin_Func
!
  Interface
!
     Module Function Sin_Func ( X ) Result ( ans )
       Implicit None
       Real(KIND=rkind), Intent(in) :: X
       Real(KIND=rkind)             :: ans
     End Function Sin_Func
!
  End Interface
!
End Module differentiation_function_mod
