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
        this%Df_dx(1)           = ( Yp1(1)*this%CS_F(1) + Yp1(2)*this%CS_F(2) + Yp1(3)*this%CS_F(3) + Yp1(4)*this%CS_F(4) + Yp1(5)*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
        this%Df_dx(2)           = ( Yp2(1)*this%CS_F(1) + Yp2(2)*this%CS_F(2) + Yp2(3)*this%CS_F(3) + Yp2(4)*this%CS_F(4) + Yp2(5)*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
        Do i = 3, this%CS_N-2
           this%Df_dx(i)        = ( Ypf(1)*this%CS_F(i+2) + Ypf(2)*this%CS_F(i+1) + Ypf(3)*this%CS_F(i-1) + Ypf(4)*this%CS_F(i-2)               ) / ( 12.0_rkind*this%DX )
        End Do
        this%Df_dx(this%CS_N-1) = ( YpN1(1)*this%CS_F(this%CS_N-4) + YpN1(2)*this%CS_F(this%CS_N-3) + YpN1(3)*this%CS_F(this%CS_N-2) + YpN1(4)*this%CS_F(this%CS_N-1) + YpN1(5)*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
        this%Df_dx(this%CS_N  ) = ( YpN0(1)*this%CS_F(this%CS_N-4) + YpN0(2)*this%CS_F(this%CS_N-3) + YpN0(3)*this%CS_F(this%CS_N-2) + YpN0(4)*this%CS_F(this%CS_N-1) + YpN0(5)*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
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
     this%Df_dx(1)           = ( Yp1(1)*this%CS_F(1) + Yp1(2)*this%CS_F(2) + Yp1(3)*this%CS_F(3) + Yp1(4)*this%CS_F(4) + Yp1(5)*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
     this%Df_dx(2)           = ( Yp2(1)*this%CS_F(1) + Yp2(2)*this%CS_F(2) + Yp2(3)*this%CS_F(3) + Yp2(4)*this%CS_F(4) + Yp2(5)*this%CS_F(5) ) / ( 12.0_rkind*this%DX )
     Do i = 3, this%CS_N-2
        this%Df_dx(i)        = ( Ypf(1)*this%CS_F(i+2) + Ypf(2)*this%CS_F(i+1) + Ypf(3)*this%CS_F(i-1) + Ypf(4)*this%CS_F(i-2) ) / ( 12.0_rkind*this%DX )
     End Do
     this%Df_dx(this%CS_N-1) = ( YpN1(1)*this%CS_F(this%CS_N-4) + YpN1(2)*this%CS_F(this%CS_N-3) + YpN1(3)*this%CS_F(this%CS_N-2) + YpN1(4)*this%CS_F(this%CS_N-1) + YpN1(5)*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
     this%Df_dx(this%CS_N  ) = ( YpN0(1)*this%CS_F(this%CS_N-4) + YpN0(2)*this%CS_F(this%CS_N-3) + YpN0(3)*this%CS_F(this%CS_N-2) + YpN0(4)*this%CS_F(this%CS_N-1) + YpN0(5)*this%CS_F(this%CS_N)) / ( 12.0_rkind*this%DX )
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
        this%CS_N        = this%N * this%CS_Factor - 1_ikind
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
           Write ( *, '(a)' ) 'Differentiate_2_Table: set_algorithm and set_function failed'
           Success = .false.
           Return
        End If
!
        Allocate ( this%Df_dx(this%CS_N), source=-1.0_rkind )
        this%Df_dx(1)           = ( Ypp1(1)*this%CS_F(1) + Ypp1(2)*this%CS_F(2) + Ypp1(3)*this%CS_F(3) + Ypp1(4)*this%CS_F(4) + Ypp1(5)*this%CS_F(5) + Ypp1(6)*this%CS_F(6) ) / ( 12.0_rkind*this%DX*this%DX )
        this%Df_dx(2)           = ( Ypp2(1)*this%CS_F(1) + Ypp2(2)*this%CS_F(2) + Ypp2(3)*this%CS_F(3) + Ypp2(4)*this%CS_F(4) + Ypp2(5)*this%CS_F(5) + Ypp2(6)*this%CS_F(6) ) / ( 12.0_rkind*this%DX*this%DX )
        Do i = 3, this%CS_N-2
           this%Df_dx(i)        = ( Yppf(1)*this%CS_F(i+2) + Yppf(2)*this%CS_F(i+1) + Yppf(3)*this%CS_F(i) + Yppf(4)*this%CS_F(i-1) + Yppf(5)*this%CS_F(i-2) ) / ( 12.0_rkind*this%DX*this%DX )
        End Do
        this%Df_dx(this%CS_N-1) = ( YppN1(1)*this%CS_F(this%CS_N-5) + YppN1(2)*this%CS_F(this%CS_N-4) + YppN1(3)*this%CS_F(this%CS_N-3) + YppN1(4)*this%CS_F(this%CS_N-2) + YppN1(5)*this%CS_F(this%CS_N-1) + YppN1(6)*this%CS_F(this%CS_N) ) / ( 12.0_rkind*this%DX*this%DX )
        this%Df_dx(this%CS_N  ) = ( YppN0(1)*this%CS_F(this%CS_N-5) + YppN0(2)*this%CS_F(this%CS_N-4) + YppN0(3)*this%CS_F(this%CS_N-3) + YppN0(4)*this%CS_F(this%CS_N-2) + YppN0(5)*this%CS_F(this%CS_N-1) + YppN0(6)*this%CS_F(this%CS_N) ) / ( 12.0_rkind*this%DX*this%DX )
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
     this%Df_dx(1)           = ( Ypp1(1)*this%CS_F(1) + Ypp1(2)*this%CS_F(2) + Ypp1(3)*this%CS_F(3) + Ypp1(4)*this%CS_F(4) + Ypp1(5)*this%CS_F(5) + Ypp1(6)*this%CS_F(6) ) / ( 12.0_rkind*this%DX*this%DX )
     this%Df_dx(2)           = ( Ypp2(1)*this%CS_F(1) + Ypp2(2)*this%CS_F(2) + Ypp2(3)*this%CS_F(3) + Ypp2(4)*this%CS_F(4) + Ypp2(5)*this%CS_F(5) + Ypp2(6)*this%CS_F(6) ) / ( 12.0_rkind*this%DX*this%DX )
     Do i = 3, this%CS_N-2
        this%Df_dx(i)        = ( Yppf(1)*this%CS_F(i+2) + Yppf(2)*this%CS_F(i+1) + Yppf(3)*this%CS_F(i) + Yppf(4)*this%CS_F(i-1) + Yppf(5)*this%CS_F(i-2) ) / ( 12.0_rkind*this%DX*this%DX )
     End Do
     this%Df_dx(this%CS_N-1) = ( YppN1(1)*this%CS_F(this%CS_N-5) + YppN1(2)*this%CS_F(this%CS_N-4) + YppN1(3)*this%CS_F(this%CS_N-3) + YppN1(4)*this%CS_F(this%CS_N-2) + YppN1(5)*this%CS_F(this%CS_N-1) + YppN1(6)*this%CS_F(this%CS_N) ) / ( 12.0_rkind*this%DX*this%DX )
     this%Df_dx(this%CS_N  ) = ( YppN0(1)*this%CS_F(this%CS_N-5) + YppN0(2)*this%CS_F(this%CS_N-4) + YppN0(3)*this%CS_F(this%CS_N-3) + YppN0(4)*this%CS_F(this%CS_N-2) + YppN0(5)*this%CS_F(this%CS_N-1) + YppN0(6)*this%CS_F(this%CS_N) ) / ( 12.0_rkind*this%DX*this%DX )
!
     Success = .true.
!
  End    Procedure Differentiate_2_Function
!
End Submodule differentiation_data_smod
