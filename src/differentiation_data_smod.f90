Submodule ( differentiation_data_mod ) differentiation_data_smod
!
  Use kind_parameters_mod
!
  Implicit None
!
Contains
!
  Module Procedure Differentiate_1_Table
!
     Use interpolation_data_mod
!
     Integer(KIND=ikind)         :: i
     Type ( Interpolation_Data ) :: ID
!
     If ( Size(X) .eq. Size(F) ) Then
!
        this%First_Order = .true.
        this%N           = Size(X)
        this%CS_Factor   = CS_Factor
        this%CS_N        = int ( this%N * this%CS_Factor ) - 1_ikind
        this%CS_A        = X(1     )
        this%CS_B        = X(this%N)
!
        this%DX   = dble ( this%CS_B - this%CS_A ) / dble ( this%CS_N - 1_ikind )
!
        Allocate ( this%X   (this%N   ), source=X         )
        Allocate ( this%F   (this%N   ), source=F         )
        Allocate ( this%CS_X(this%CS_N), source=0.0_rkind )
        Allocate ( this%CS_F(this%CS_N), source=0.0_rkind )
!
        If ( ID%set_algorithm ( ID%Cubic_Spline )  .and.  ID%set_function ( this%X, this%F ) ) Then
           Do i = 1, this%CS_N
              this%CS_X(i) = this%CS_A + ( (i-1) * this%DX )
              this%CS_F(i) = ID%Interpolate ( this%CS_X(i) )
           End Do
        Else
           Write ( *, '(a)' ) 'Differentiate_1_Table: set_algorithm and set_function failed'
           Success = .false.
           Return
        End If
!
        Allocate ( this%Df_dx(this%CS_N), source=-1.0_rkind )
        this%Df_dx(1)           = ( - 25.0_rkind*this%CS_F(1) + 48.0_rkind*this%CS_F(2) - 36.0_rkind*this%CS_F(3) + 16.0_rkind*this%CS_F(4) -  3.0_rkind*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
        this%Df_dx(2)           = ( -  3.0_rkind*this%CS_F(1) - 10.0_rkind*this%CS_F(2) + 18.0_rkind*this%CS_F(3) -  6.0_rkind*this%CS_F(4) +  1.0_rkind*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
        Do i = 3, this%CS_N-2
           this%Df_dx(i)        = ( - 1.0_rkind*this%CS_F(i+2) + 8.0_rkind*this%CS_F(i+1) - 8.0_rkind*this%CS_F(i-1) + 1.0_rkind*this%CS_F(i-2)                       ) / ( 12.0_rkind*this%DX )
        End Do
        this%Df_dx(this%CS_N-1) = ( - 1.0_rkind*this%CS_F(this%CS_N-4) +  6.0_rkind*this%CS_F(this%CS_N-3) - 18.0_rkind*this%CS_F(this%CS_n-2) + 10.0_rkind*this%CS_F(this%CS_N-1) +  3.0_rkind*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
        this%Df_dx(this%CS_N  ) = ( + 3.0_rkind*this%CS_F(this%CS_N-4) - 16.0_rkind*this%CS_F(this%CS_N-3) + 36.0_rkind*this%CS_F(this%CS_N-2) - 48.0_rkind*this%CS_F(this%CS_N-1) + 25.0_rkind*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
!
        Success = .true.
!
     Else
!
        Write ( *, '(a)' ) 'Differential_1_Table: The size of X and F are not the same'
        Success = .false.
!
     End If
!
  End    Procedure Differentiate_1_Table
!
  Module Procedure Differentiate_1_Function
!
     Integer(KIND=ikind) :: i
!
     this%First_Order = .true.
     this%N           = N
     this%CS_Factor   = 1.0_rkind
     this%CS_N        = this%N * this%CS_Factor
     this%CS_A        = A
     this%CS_B        = B
!
     this%DX   = dble ( this%CS_B - this%CS_A ) / dble ( this%CS_N - 1_ikind )
!
     Allocate ( this%CS_X(this%CS_N), source=0.0_rkind )
     Allocate ( this%CS_F(this%CS_N), source=0.0_rkind )
!
     Do i = 1, this%CS_N
        this%CS_X(i) = this%CS_A + ( (i-1) * this%DX )
        this%CS_F(i) = Func ( this%CS_X(i) )
     End Do
!
     Allocate ( this%Df_dx(this%CS_N), source=-1.0_rkind )
     this%Df_dx(1)           = ( - 25.0_rkind*this%CS_F(1) + 48.0_rkind*this%CS_F(2) - 36.0_rkind*this%CS_F(3) + 16.0_rkind*this%CS_F(4) -  3.0_rkind*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
     this%Df_dx(2)           = ( -  3.0_rkind*this%CS_F(1) - 10.0_rkind*this%CS_F(2) + 18.0_rkind*this%CS_F(3) -  6.0_rkind*this%CS_F(4) +  1.0_rkind*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
     Do i = 3, this%CS_N-2
        this%Df_dx(i)        = ( - 1.0_rkind*this%CS_F(i+2) + 8.0_rkind*this%CS_F(i+1) - 8.0_rkind*this%CS_F(i-1) + 1.0_rkind*this%CS_F(i-2)                       ) / ( 12.0_rkind*this%DX )
     End Do
     this%Df_dx(this%CS_N-1) = ( - 1.0_rkind*this%CS_F(this%CS_N-4) +  6.0_rkind*this%CS_F(this%CS_N-3) - 18.0_rkind*this%CS_F(this%CS_n-2) + 10.0_rkind*this%CS_F(this%CS_N-1) +  3.0_rkind*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
     this%Df_dx(this%CS_N  ) = ( + 3.0_rkind*this%CS_F(this%CS_N-4) - 16.0_rkind*this%CS_F(this%CS_N-3) + 36.0_rkind*this%CS_F(this%CS_N-2) - 48.0_rkind*this%CS_F(this%CS_N-1) + 25.0_rkind*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
!
     Success = .true.
!
  End    Procedure Differentiate_1_Function
!
  Module Procedure Differentiate_2_Table
!
     Use interpolation_data_mod
!
     Integer(KIND=ikind)         :: i
     Type ( Interpolation_Data ) :: ID
!
     If ( Size(X) .eq. Size(F) ) Then
!
        this%First_Order = .false.
        this%N           = Size(X)
        this%CS_Factor   = CS_Factor
        this%CS_N        = this%N * this%CS_Factor
        this%CS_A        = X(1     )
        this%CS_B        = X(this%N)
!
        this%DX   = dble ( this%CS_B - this%CS_A ) / dble ( this%CS_N - 1_ikind )
!
        Allocate ( this%X   (this%N   ), source=X         )
        Allocate ( this%F   (this%N   ), source=F         )
        Allocate ( this%CS_X(this%CS_N), source=0.0_rkind )
        Allocate ( this%CS_F(this%CS_N), source=0.0_rkind )
!
        If ( ID%set_algorithm ( ID%Lagrange )  .and.  ID%set_function ( this%X, this%F )  .and.  ID%set_order ( 1 ) ) Then
           Do i = 1, this%CS_N
              this%CS_X(i) = this%CS_A + ( (i-1) * this%DX )
              this%CS_F(i) = ID%Interpolate ( this%CS_X(i) )
           End Do
        Else
           Write ( *, '(a)' ) 'Differentiate_2_Table: set_algorithm and set_function failed'
           Success = .false.
           Return
        End If
!
        Allocate ( this%Df_dx(this%CS_N), source=-1.0_rkind )
        this%Df_dx(1)           = ( + 2.0_rkind*this%CS_F(1) - 5.0_rkind*this%CS_F(2) + 4.0_rkind*this%CS_F(3) - this%CS_F(4) )                                      / ( this%DX*this%DX )
        this%Df_dx(2)           = ( + this%CS_F(1) - 2.0_rkind*this%CS_F(2) + this%CS_F(3) )                                                                         / ( this%DX*this%DX )
        Do i = 3, this%CS_N-2
           this%Df_dx(i)        = ( - this%CS_F(i+2) + 16.0_rkind*this%CS_F(i+1) - 30.0_rkind*this%CS_F(i) + 16.0_rkind*this%CS_F(i-1) - this%CS_F(i-2) )            / ( 12.0_rkind*this%DX*this%DX )
        End Do
        this%Df_dx(this%CS_N-1) = ( + this%CS_F(this%CS_N-2) - 2.0_rkind*this%CS_F(this%CS_N-1) + this%CS_F(this%CS_N))                                              / ( this%DX*this%DX )
        this%Df_dx(this%CS_N  ) = ( + 2.0_rkind*this%CS_F(this%CS_N) - 5.0_rkind*this%CS_F(this%CS_N-1) + 4.0_rkind*this%CS_F(this%CS_N-2) - this%CS_F(this%CS_N-3)) / ( this%DX*this%DX )
!
        Success = .true.
!
     Else
!
        Write ( *, '(a)' ) 'Differential_2_Table: The size of X and F are not the same'
        Success = .false.
!
     End If
!
  End    Procedure Differentiate_2_Table
!
  Module Procedure Differentiate_2_Function
!
     Integer(KIND=ikind) :: i
!
     this%First_Order = .false.
     this%N           = N
     this%CS_Factor   = 1.0_rkind
     this%CS_N        = this%N * this%CS_Factor
     this%CS_A        = A
     this%CS_B        = B
!
     this%DX   = dble ( this%CS_B - this%CS_A ) / dble ( this%CS_N - 1_ikind )
!
     Allocate ( this%CS_X(this%CS_N), source=0.0_rkind )
     Allocate ( this%CS_F(this%CS_N), source=0.0_rkind )
!
     Do i = 1, this%CS_N
        this%CS_X(i) = this%CS_A + ( (i-1) * this%DX )
        this%CS_F(i) = Func ( this%CS_X(i) )
     End Do
!
     Allocate ( this%Df_dx(this%CS_N), source=-1.0_rkind )
        this%Df_dx(1)           = ( + 2.0_rkind*this%CS_F(1) - 5.0_rkind*this%CS_F(2) + 4.0_rkind*this%CS_F(3) - this%CS_F(4) )                                      / ( this%DX*this%DX )
        this%Df_dx(2)           = ( + this%CS_F(1) - 2.0_rkind*this%CS_F(2) + this%CS_F(3) )                                                                         / ( this%DX*this%DX )
        Do i = 3, this%CS_N-2
           this%Df_dx(i)        = ( - this%CS_F(i+2) + 16.0_rkind*this%CS_F(i+1) - 30.0_rkind*this%CS_F(i) + 16.0_rkind*this%CS_F(i-1) - this%CS_F(i-2) )            / ( 12.0_rkind*this%DX*this%DX )
        End Do
        this%Df_dx(this%CS_N-1) = ( + this%CS_F(this%CS_N-2) - 2.0_rkind*this%CS_F(this%CS_N-1) + this%CS_F(this%CS_N))                                              / ( this%DX*this%DX )
        this%Df_dx(this%CS_N  ) = ( + 2.0_rkind*this%CS_F(this%CS_N) - 5.0_rkind*this%CS_F(this%CS_N-1) + 4.0_rkind*this%CS_F(this%CS_N-2) - this%CS_F(this%CS_N-3)) / ( this%DX*this%DX )
!
     Success = .true.
!
  End    Procedure Differentiate_2_Function
!
End Submodule differentiation_data_smod
