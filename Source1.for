! -------------------------------------------------------------------------------    
! Copyright (c)  2023  Dechun Lu, Xin Zhou, Anyu Shi
! Licensed under the MIT License. See LICENSE for details.
! This source code aims to illustrate the implementation details of 
! different numerical differentiation methods 
! -------------------------------------------------------------------------------    
! Module for operator overloading of HDNs
      module hyper_dual_module 
      implicit none 
! definition of structure of HDNs
      type HyperDualNum 
! a + b*e_1 + c*e_2 + d*e_1*e_2
      real*8 :: a = 0,b = 0,c = 0,d = 0
      end type HyperDualNum
! operator loading
      interface assignment(=);module procedure equal;end interface  ! HDNs = (real,0,0,0)
      interface operator(+);module procedure add_dd; end interface  ! HDNs + HDNs
      interface operator(*);module procedure mul_dd; end interface  ! HDNs * HDNs
      interface operator(/);module procedure div_dd; end interface  ! HDNs / HDNs
      interface operator(**);module procedure pow; end interface    ! HDNs ** real Number
! function loading     
      interface dcos;module procedure dcos; end interface           ! cosine function
      interface dsin;module procedure dsin; end interface           ! sine function
      interface dexp;module procedure dexp; end interface           ! exponential function     
      contains
! subroutine of assignment 
      subroutine equal(lhs,rhs)
          real*8, intent(in)::rhs;type(HyperDualNum),intent(out)::lhs
          lhs%a=rhs;lhs%b=0.0d0;lhs%c=0.0d0;lhs%d=0.0d0
      end subroutine equal
      
! function of addition 
      function add_dd(u,v)    ! HDN (u) + HDN (v)
          type(HyperDualNum),intent(in)::u,v;type(HyperDualNum)::add_dd
          add_dd%a=u%a+v%a;add_dd%b=u%b+v%b
          add_dd%c=u%c+v%c;add_dd%d=u%d+v%d
      end function add_dd
      
! function of multiplication 
      function mul_dd(u,v)    ! HDN(u)*HDN(v)
         type(HyperDualNum),intent(in)::u,v;type(HyperDualNum)::mul_dd
         mul_dd%a=u%a*v%a           
         mul_dd%b=u%a*v%b+u%b*v%a
         mul_dd%c=u%a*v%c+u%c*v%a
         mul_dd%d=u%a*v%d+u%d*v%a+u%b*v%c+u%c*v%b
      end function mul_dd 
      
! function of division 
      function div_dd(u,v)   ! HDN(u)/HDN(v)
      type(HyperDualNum),intent(in)::u,v;type(HyperDualNum)::div_dd
        div_dd%a=u%a/v%a;  div_dd%b=(u%b*v%a-u%a*v%b)/(v%a*v%a)
        div_dd%c=(u%c*v%a-u%a*v%c)/(v%a*v%a)   
        div_dd%d=(u%a*(2.d0*v%b*v%c-v%a*v%d)+
     & u%d*v%a*v%a-u%b*v%a*v%c-u%c*v%a*v%b)/(v%a*v%a*v%a)
      end function div_dd 
      
! function of power function 
      function pow(y,u)     ! HDN(y)**real number(u)
         real*8,intent(in)::u;type(HyperDualNum),intent(in)::y
         type(HyperDualNum)::pow;double precision deriv, yval, tol1
         yval = y%a;tol1 = 1.d-15  ! y's value, tolerance(e^(-15))
         if (abs(yval) < tol1) then
             if(yval >= 0.d0) then
                 yval = tol1
             end if
             if(yval < 0.d0) then
                 yval = - tol1
             end if
         end if      
         deriv = u * (yval**(u-1.d0)) 
         pow%a = (y%a)**u; pow%b = y%b * deriv; pow%c = y%c * deriv
         pow%d = y%d*deriv+u*(u-1.d0)*y%b*y%c*(yval**(u-2.d0))
      end function pow  
      
! function loading  
      function dcos(x)    ! cosine function
         type(HyperDualNum),intent(in)::x;type(HyperDualNum)::dcos
         dcos%a = dcos(x%a);dcos%b=-x%b*dsin(x%a);dcos%c=-x%c*dsin(x%a)
         dcos%d = -x%d*dsin(x%a)-x%b*x%c*dcos(x%a)
      end function dcos
      function dsin(x)    ! sine function
         type(HyperDualNum),intent(in)::x;type(HyperDualNum)::dsin
         dsin%a=dsin(x%a);dsin%b=x%b*dcos(x%a);dsin%c = x%c*dcos(x%a)
         dsin%d = x%d*dcos(x%a)-x%b*x%c*dsin(x%a)
      end function dsin     
      function dexp(x)    ! exponential function
         type(HyperDualNum),intent(in)::x;type(HyperDualNum)::dexp
         dexp%a = dexp(x%a);           dexp%b = x%b*dexp(x%a)
         dexp%c = x%c*dexp(x%a);       dexp%d = (x%d+x%b*x%c)*dexp(x%a)
      end function dexp     
      
! coefficient of e_1 
      function dual1(x)
         type(HyperDualNum),intent(in)::x;real*8::dual1;dual1=x%b
      end function dual1
      
! coefficient of e_1*e_2 
      function dual2(x)
         type(HyperDualNum),intent(in)::x;real*8::dual2;dual2=x%d
      end function dual2
      end module hyper_dual_module
!----------------------------------------------------------------------

! Main program --------------------------------------------------------
      program ex01
      implicit none
      double precision pi,x,hsize,af0,af1,af2
      double precision cd1,cd2,fd1,fd2,cs1,cs2,hd1,hd2
      double precision err1(17,4),err2(17,4)
      integer          i
      pi = dacos(-1.d0); x = pi / 12.d0
      call analytic_func(x,pi,af0,af1,af2)       
! af0: the analytic original function; af1, af2: the analytic 1st and 2nd derivatives

      do i = 1,17 
         hsize = 10.d0**(1 - i)              ! perturbation value
         call fd_func(x,hsize,fd1,fd2)       ! calculate 1st and 2nd derivatives using FDM
         call cd_func(x,hsize,cd1,cd2)       ! calculate 1st and 2nd derivatives using CDM
         call cs_func(x,hsize,cs1,cs2)       ! calculate 1st and 2nd derivatives using CSDA
         call hdns_func(x,hsize,hd1,hd2)     ! calculate 1st and 2nd derivatives using HDSDA
! calculate the relative errors for four numerical differentiation methods
         err1(i,1)=abs((fd1-af1)/af1);err2(i,2)=abs((fd2-af2)/af2)
         err1(i,2)=abs((cd1-af1)/af1);err2(i,1)=abs((cd2-af2)/af2)
         err1(i,3)=abs((cs1-af1)/af1);err2(i,3)=abs((cs2-af2)/af2)
         err1(i,4)=abs((hd1-af1)/af1);err2(i,4)=abs((hd2-af2)/af2)
      enddo
      open(12,file="d:\erorr1st.csv")           ! output data to "d:\erorr1st.csv" 
      do i = 1,17
          write(12,"(4(E15.7,','))") err1(i,:)  ! define the output format of data
      enddo
      close(12)
      open(13,file="d:\erorr2nd.csv")           ! output data to "d:\erorr2nd.csv"
      do i = 1,17
          write(13,"(4(E15.7,','))") err2(i,:)  ! define the output format of data
      enddo
      close(13)
      end program ex01
      
      subroutine analytic_func(x,pi,analy_f,analy_1st,analy_2nd)
      implicit none
      double precision x,pi,analy_f,analy_1st,analy_2nd,denom,
     & tem1,tem2
      
      denom = dsqrt( ( dsin(x) )**3.d0 +dcos(x)**3.d0 )
      ! analy_f is the value of the original function
      analy_f = x * dexp(x) / denom   
      
      ! analy_1st denotes the analytical 1st derivative
      analy_1st = -x*dexp(x)*(-3.d0*(dcos(x)**2.d0)*dsin(x)+3.d0
     & *dcos(x)*(dsin(x)**2.d0))/(2.d0*denom**3.d0)+ 
     & dexp(x) / denom + x*dexp(x) / denom 
      
      tem1 = 3.d0*((-3.d0*(dcos(x)**2.d0)*dsin(x)+3.d0*dcos(x)*(dsin(x) 
     &  **2.d0))**2.d0)/(4.d0*(denom**5.d0))
      
      tem2 = ( -3.d0*(dcos(x)**3.d0) + 6.d0*(dcos(x)**2.d0)*dsin(x) +
     & 6.d0*(dsin(x)**2.d0)*dcos(x) - 3.d0*(dsin(x)**3.d0)) / 
     & (2.d0*(denom**3.d0))
      
      ! analy_2nd denotes the analytical 2nd derivative
      analy_2nd = -(x*dexp(x) + dexp(x))*(-3.d0*(dcos(x)**2.d0)*dsin(x)
     & +3.d0*dcos(x)*(dsin(x)**2.d0))/(denom**3.d0)+(x*dexp(x)
     & +2.d0*dexp(x))/(denom)+ x*dexp(x)* (tem1 - tem2)
      end

! The original function
      subroutine func_fx(x,fun)
      implicit none
      double precision x,fun
      fun = x * dexp(x) / ( ( dsin(x)**3.d0+dcos(x)**3.d0 )**0.5d0)
      end
      
! Central difference method
      subroutine cd_func(x,hsize,cd_1st,cd_2nd)
      implicit none
      double precision x,cd_1st,cd_2nd,hsize,fa,fb,f_self
      call func_fx(x+hsize,fa); call func_fx(x-hsize,fb);
      call func_fx(x,f_self)                            ! the original function
      cd_1st = (fa - fb) / 2.d0 / hsize                 ! the 1st derivative
      cd_2nd = (fa - 2.d0*f_self + fb) / (hsize**2.d0)  ! the 2nd derivative
      end
      
! Forward difference method
      subroutine fd_func(x,hsize,fd_1st,fd_2nd)
      implicit none
      double precision x,fd_1st,fd_2nd,hsize,fa,fb,f_self
      call func_fx(x+hsize,fa); call func_fx(x+2.d0*hsize,fb)
      call func_fx(x,f_self)                            ! the original function
      fd_1st = (fa - f_self) / hsize                    ! the 1st derivative
      fd_2nd = (fb - 2.d0*fa + f_self) / (hsize**2.d0)  ! the 2nd derivative
      end
      
! Complex step derivative appoximation
      subroutine cs_func(x,hsize,cs_1st,cs_2nd)
      implicit none
      double precision x,cs_1st,cs_2nd,hsize,fa,fb,f_self
      Complex(16)      cs_x,cs_f
      cs_x = cmplx(x,hsize,kind=8)
      cs_f = cs_x*exp(cs_x) / 
     & ( ( sin(cs_x)**3.d0+cos(cs_x)**3.d0 )**0.5d0)      ! the original function
      cs_1st = imag(cs_f) / hsize                         ! the 1st derivative
      call func_fx(x,f_self)
      cs_2nd = 2.d0*(f_self - imag(cs_f)) / (hsize**2.d0) ! the 2nd derivative
      end
      
! Hyper dual step derivative appoximation
      subroutine hdns_func(x,hsize,hd_1st,hd_2nd)
      use hyper_dual_module
      implicit none
      double precision x,hd_1st,hd_2nd,hsize
      type(HyperDualNum)  hd_x,hd_f
      hd_x = 0.d0; hd_x = x
      ! assign the perturbation value to the 1st and 2nd imaginary parts 
      hd_x%b = hsize;      hd_x%c = hsize                    
      hd_f=hd_x*dexp(hd_x)/((dsin(hd_x)**3.d0+dcos(hd_x)**3.d0)**0.5d0) 
      ! hd_f denote HDN version of original function
      hd_1st = dual1(hd_f)/hsize                    ! the 1st derivative
      hd_2nd = dual2(hd_f)/(hsize**2.d0)            ! the 2nd derivative
      end 
