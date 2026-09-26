Submodule ( differentiation_data_mod ) differentiation_get_smod
!
  Implicit None
!
Contains
!
  Module Procedure get_N
     N = this%CS_N
  End    Procedure get_N
!
  Module Procedure get_X_array
     Allocate ( array, source=this%CS_X )
  End    Procedure get_X_array
!
  Module Procedure get_F_array
     Allocate ( array, source=this%CS_F )
  End    Procedure get_F_array
!
  Module Procedure get_Differential_array
     Allocate ( array, source=this%dF_dx )
  End    Procedure get_Differential_array
!
  Module Procedure get_X_element
     If ( ( ind .ge. lbound(this%CS_X,dim=1) )  .and.  ( ind .le. ubound(this%CS_X,dim=1) ) ) Then
        element = this%CS_X(ind)
     Else
        Error Stop "get_X_element: input ind is not within bounds"
     End If
  End    Procedure get_X_element
!
  Module Procedure get_F_element
     If ( ( ind .ge. lbound(this%CS_F,dim=1) )  .and.  ( ind .le. ubound(this%CS_F,dim=1) ) ) Then
        element = this%CS_F(ind)
     Else
        Error Stop "get_F_element: input ind is not within bounds"
     End If
  End    Procedure get_F_element
!
  Module Procedure get_Differential_element
     If ( ( ind .ge. lbound(this%dF_dx,dim=1) )  .and.  ( ind .le. ubound(this%dF_dx,dim=1) ) ) Then
        element = this%dF_dx(ind)
     Else
        Error Stop "get_Differential_element: input ind is not within bounds"
     End If
  End    Procedure get_Differential_element
!
End Submodule differentiation_get_smod
