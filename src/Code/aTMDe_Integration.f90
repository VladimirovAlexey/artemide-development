!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!			arTeMiDe 3.06
!
!	The module that contains standard integration routines (mainly used for bin integration)
!       the main difference from library routines is the absence of checks (boundaries, etc.), 
!           the checks are done in the artemide main code.
!
!   Currently it incorporates:
!       S5: 5-point Simpsons
!       SN: N-point Simpsons (N=even)
!       SA: Adaptive Simpsons
!       Integrate_Periodic: midpoint trapezoid with N points (N>1)
!       G3: 3-point Gauss (only for estimations)
!       G7: 7-point Gauss
!       G20: 20-point Gauss
!       K15: 15-point Kronrod
!       GK: Adaptive Gauss Kronrod 7/15
!
!   ver.3.06 : Updated treatment of zero and tolerance (AV, 23.12.2026)
!   ver.3.06 : Added Integrate_G20 and Integrate_Periodic (AV, 30.12.2026)
!
!				A.Vladimirov (17.04.2020)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module aTMDe_Integration
use aTMDe_numerics
use aTMDe_interfaces
implicit none

private
INCLUDE 'Tables/G7K15.f90'
INCLUDE 'Tables/G20K41.f90'
INCLUDE 'Tables/K21.f90'

public::Integrate_S5,Integrate_SN,Integrate_SA,Integrate_SA_2D,Integrate_Periodic
public::Integrate_G3,Integrate_G7,Integrate_G20,Integrate_K15,Integrate_K21,Integrate_K41,Integrate_GK,Integrate_GK2041
public::Integrate_GK_array5
public::Integrate2D_Stroud35_55,Integrate2D_Stroud35_56


real(dp),dimension(1:3,1:3),parameter::SA3_2D_w=reshape((/1._dp,4._dp,1._dp,&
                                                  4._dp,16._dp,4._dp,&
                                                  1._dp,4._dp,1._dp/)/36._dp,shape(SA3_2D_w))

real(dp),dimension(1:5,1:5),parameter::SA5_2D_w=reshape((/1._dp,4._dp,2._dp,4._dp,1._dp,&
                                                  4._dp,16._dp,8._dp,16._dp,4._dp,&
                                                  2._dp,8._dp,4._dp,8._dp,2._dp,&
                                                  4._dp,16._dp,8._dp,16._dp,4._dp,&
                                                  1._dp,4._dp,2._dp,4._dp,1._dp/)/144._dp,shape(SA5_2D_w))

!!! parameters for Gauss quadrature with 3 points
real(dp), parameter, dimension(1:3) :: Xi_g3 = (/-sqrt(0.6_dp),0._dp,sqrt(0.6_dp)/)
real(dp), parameter, dimension(1:3) :: Wi_g3 = (/5._dp/9._dp,8._dp/9._dp,5._dp/9._dp/)

!!!  module level parameters, hard coded.
!!! This is parameter to which the integral is compared.
!!! For some integrals, if absolute value of integral <zero. Its returned (otherwise, there could be infinite loop of precision)
real(dp),parameter:: zero=10.d-8
!!! GK integrals needs extra protection from noise
real(dp),parameter:: zeroGK=10.d-12
!!! maximum depth of the recursion for adaptive integrals.
!!! Once reached, the integral stops
integer,parameter:: maxDepthAdaptive=30

contains


!------------------------------------------- S5 --------------------------------------------

!!! Simpson by 5 points
!!! Use it for estimations only!
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_S5(f,xMin,xMax)
    real(dp)::Integrate_S5
    procedure(func_1D)::f
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,x2,x3,x4,f1,f2,f3,f4,f5

    delta=xMax-xMin
    x2=xMin+delta/4._dp
    x3=xMin+delta/2._dp
    x4=xMax-delta/4._dp

    f1=f(xMin)
    f2=f(x2)
    f3=f(x3)
    f4=f(x4)
    f5=f(xMax)
        
    Integrate_S5=delta*(f1+4._dp*f2+2._dp*f3+4._dp*f4+f5)/12._dp
    
end function Integrate_S5

!------------------------------------------- SN --------------------------------------------

!!! Simpson by N points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! N is an even integer N>2
function Integrate_SN(f,xMin,xMax,N)
    real(dp)::Integrate_SN
    procedure(func_1D)::f
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,inter,xCur
    integer::N,i

    !!!!!!!!!!!!!!!!!!!fixed number Simpsons
    delta=(xMax-xMin)/N
    inter=f(xMin)   !!!! first term
    
    !!!! odd terms
    do i=1,N-1,2
        xCur=xMin+i*delta
        inter=inter+4._dp*f(xCur)    
    end do
    !!!! even term
    do i=2,N-2,2
        xCur=xMin+i*delta
        inter=inter+2._dp*f(xCur)    
    end do
    
    inter=inter+f(xMax)!!!! last term
        
    Integrate_SN=delta/3._dp*inter
    
end function Integrate_SN

!------------------------------------------- Midpoint --------------------------------------------
!!! Midpoint rule with N equally spaced points
!!! ATTENTION: it is accurate only for periodic functions integrated over the period
!!! (or over half of the period, if the function is symmetric), e.g. for functions of cos(x) at (0,pi)
!!! Basically, it is a midpoint trapezoid rule, but for integral with cos(x) error drops better than h^2
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! N>1 always
function Integrate_Periodic(f,xMin,xMax,N)
    procedure(func_1D)::f
    real(dp)::Integrate_Periodic
    real(dp),intent(in)::xMin,xMax
    integer,intent(in)::N
    real(dp)::delta,inter
    integer::i

    delta=(xMax-xMin)/N

    inter=0._dp
    do i=1,N
        inter=inter+f(xMin+(i-0.5_dp)*delta)
    end do

    Integrate_Periodic=delta*inter

end function Integrate_Periodic

!------------------------------------------- SA --------------------------------------------

!!! Simpson adaptive
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! tolerance is relative (it is weighted by approximate value of integral)
function Integrate_SA(f,xMin,xMax,tolerance)
    real(dp)::Integrate_SA
    procedure(func_1D)::f
    real(dp),intent(in)::xMin,xMax,tolerance
    real(dp)::delta,x2,x3,x4,f1,f2,f3,f4,f5,eps

    
    delta=xMax-xMin
    x2=xMin+delta/4._dp
    x3=xMin+delta/2._dp
    x4=xMax-delta/4._dp

    f1=f(xMin)
    f2=f(x2)
    f3=f(x3)
    f4=f(x4)
    f5=f(xMax)
    
    !!! the error parameter is weighted with the approximate integral size
    eps=tolerance*abs(delta)*(abs(f1)+4._dp*abs(f2)+2._dp*abs(f3)+4._dp*abs(f4)+abs(f5))/12._dp
        
    Integrate_SA=SA_Rec(f,xMin,x2,x3,f1,f2,f3,eps,tolerance,1)+SA_Rec(f,x3,x4,xMax,f3,f4,f5,eps,tolerance,1)
    
end function Integrate_SA

recursive function SA_Rec(f,x1,x3,x5,f1,f3,f5,eps,tolerance,depth) result(res)
    procedure(func_1D)::f
    real(dp),intent(in)::x1,x3,x5,f1,f3,f5,eps,tolerance
    integer,intent(in)::depth
    real(dp)::x2,x4,f2,f4,res,value15,value135
    
    x2=(x1+x3)/2._dp
    f2=f(x2)
    x4=(x3+x5)/2._dp
    f4=f(x4)
    
    value15=(x5-x1)*(f1+4._dp*f3+f5)/6._dp
    value135=(x5-x1)*(f1+4._dp*f2+2._dp*f3+4._dp*f4+f5)/12._dp
        
    If(ABS(value135-value15)>max(eps,tolerance*abs(value135)) .and. depth<=maxDepthAdaptive) then
        res=SA_Rec(f,x1,x2,x3,f1,f2,f3,eps,tolerance,depth+1)+SA_Rec(f,x3,x4,x5,f3,f4,f5,eps,tolerance,depth+1)
    else
        res=value135
    end if
    
end function SA_Rec

!------------------------------------------- SA 2D--------------------------------------------

!!! Simpson adaptive for 2D integral
!!! f::  function of 2 variables
!!! (xMin,xMax) and (yMin,yMax( are boundaries of the integral. xMax>xMin, yMax>yMin !!
!!! tolerance is relative (it is weighted by approximate value of integral)
function Integrate_SA_2D(f,xMin,xMax,yMin,yMax,tolerance)
    procedure(func_2D)::f
    real(dp)::Integrate_SA_2D,eps
    real(dp),intent(in)::xMin,xMax,yMin,yMax,tolerance
    real(dp)::deltaX,deltaY,x2,x3,x4,y2,y3,y4,rInt
    real(dp),dimension(1:5,1:5)::ff

    deltaX=(xMax-xMin)/4._dp
    x2=xMin+deltaX
    x3=xMin+deltaX*2._dp
    x4=xMax-deltaX

    deltaY=(yMax-yMin)/4._dp
    y2=yMin+deltaY
    y3=yMin+deltaY*2._dp
    y4=yMax-deltaY

    ff=reshape((/&
    f(xMin,yMin),f(xMin,y2),f(xMin,y3),f(xMin,y4),f(xMin,yMax),&
    f(x2,yMin),f(x2,y2),f(x2,y3),f(x2,y4),f(x2,yMax),&
    f(x3,yMin),f(x3,y2),f(x3,y3),f(x3,y4),f(x3,yMax),&
    f(x4,yMin),f(x4,y2),f(x4,y3),f(x4,y4),f(x4,yMax),&
    f(xMax,yMin),f(xMax,y2),f(xMax,y3),f(xMax,y4),f(xMax,yMax)/),shape(SA5_2D_w))

    rInt=sum(ff*SA5_2D_w)

    !!! the error parameter is weighted with the approximate integral size
    eps=tolerance*abs(16*deltaX*deltaY*rInt)
    if(eps<zero) eps=zero

    Integrate_SA_2D=SA2D_Rec(f,xMin,x2,x3,yMin,y2,y3,ff(1:3,1:3),eps,1)&
                    +SA2D_Rec(f,x3,x4,xMax,yMin,y2,y3,ff(3:5,1:3),eps,1)&
                    +SA2D_Rec(f,xMin,x2,x3,y3,y4,yMax,ff(1:3,3:5),eps,1)&
                    +SA2D_Rec(f,x3,x4,xMax,y3,y4,yMax,ff(3:5,3:5),eps,1)

end function Integrate_SA_2D

recursive function SA2D_Rec(f,x1,x3,x5,y1,y3,y5,fIn,eps,depth) result(res)
    procedure(func_2D)::f
    real(dp),dimension(1:3,1:3),intent(in)::fIn
    real(dp),intent(in)::x1,x3,x5,y1,y3,y5,eps
    real(dp)::res,x2,x4,y2,y4,value3,value5
    real(dp),dimension(1:5,1:5)::ff
    integer,intent(in)::depth

    x2=(x1+x3)/2._dp
    x4=(x3+x5)/2._dp
    y2=(y1+y3)/2._dp
    y4=(y3+y5)/2._dp

    ff=reshape((/&
    fIn(1,1),f(x1,y2),fIn(1,2),f(x1,y4),fIn(1,3),&
    f(x2,y1),f(x2,y2),f(x2,y3),f(x2,y4),f(x2,y5),&
    fIn(2,1),f(x3,y2),fIn(2,2),f(x3,y4),fIn(2,3),&
    f(x4,y1),f(x4,y2),f(x4,y3),f(x4,y4),f(x4,y5),&
    fIn(3,1),f(x5,y2),fIn(3,2),f(x5,y4),fIn(3,3)/),shape(SA5_2D_w))

    value3=(x5-x1)*(y5-y1)*sum(fIn*SA3_2D_w)
    value5=(x5-x1)*(y5-y1)*sum(ff*SA5_2D_w)

    If(ABS(value5-value3)>eps .and. depth<=maxDepthAdaptive) then
        res=SA2D_Rec(f,x1,x2,x3,y1,y2,y3,ff(1:3,1:3),eps,depth+1)&
                    +SA2D_Rec(f,x3,x4,x5,y1,y2,y3,ff(3:5,1:3),eps,depth+1)&
                    +SA2D_Rec(f,x1,x2,x3,y3,y4,y5,ff(1:3,3:5),eps,depth+1)&
                    +SA2D_Rec(f,x3,x4,x5,y3,y4,y5,ff(3:5,3:5),eps,depth+1)
    else
        res=value5
    end if

end function SA2D_Rec

!------------------------------------------- G3 --------------------------------------------

!!! Gauss 3-points (very inaccurate only for estimations)
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_G3(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_G3
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    Integrate_G3=delta*(Wi_g3(1)*f(Xi_g3(1)*delta+av)&
                        +Wi_g3(2)*f(Xi_g3(2)*delta+av)&
                        +Wi_g3(3)*f(Xi_g3(3)*delta+av))

end function Integrate_G3

!------------------------------------------- G7 --------------------------------------------

!!! Gauss 7-points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_G7(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_G7
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av,inter
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp
    
    inter=0._dp
    do i=1,7
        inter=inter+Wi_g77(i)*f(Xi_g7(i)*delta+av)
    end do
        
    Integrate_G7=delta*inter
    
end function Integrate_G7

!------------------------------------------- G20 --------------------------------------------

!!! Gauss-Legendre 20-points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_G20(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_G20
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av,inter
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    inter=0._dp
    do i=1,20
        !!! Wi_g20 is given at the nodes of K41, the even ones are the nodes of G20
        inter=inter+Wi_g20(2*i)*f(Xi_g20(i)*delta+av)
    end do

    Integrate_G20=delta*inter

end function Integrate_G20

!------------------------------------------- K15 --------------------------------------------

!!! Kronrod 15-points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_K15(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_K15
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av,inter
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp
    
    inter=0._dp
    do i=1,15
        inter=inter+Wi_k15(i)*f(Xi_k15(i)*delta+av)
    end do
        
    Integrate_K15=delta*inter
    
end function Integrate_K15

!------------------------------------------- K21 --------------------------------------------

!!! Kronrod 21-points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_K21(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_K21
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av,inter
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    inter=0._dp
    do i=1,21
        inter=inter+Wi_k21(i)*f(Xi_k21(i)*delta+av)
    end do

    Integrate_K21=delta*inter

end function Integrate_K21


!------------------------------------------- K41 --------------------------------------------

!!! Kronrod 41-points
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
function Integrate_K41(f,xMin,xMax)
    procedure(func_1D)::f
    real(dp)::Integrate_K41
    real(dp),intent(in)::xMin,xMax
    real(dp)::delta,av,inter
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    inter=0._dp
    do i=1,41
        inter=inter+Wi_k41(i)*f(Xi_k41(i)*delta+av)
    end do

    Integrate_K41=delta*inter

end function Integrate_K41

!------------------------------------------- GK7/15 --------------------------------------------

!!! Gauss-Kronrod 7/15 adaptive
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! tolerance is relative (it is wieghted by approximate value of integral)
function Integrate_GK(f,xMin,xMax,tolerance)
    procedure(func_1D)::f
    real(dp)::Integrate_GK
    real(dp),intent(in)::xMin,xMax,tolerance
    real(dp)::delta,av,g7,k15,kAbs,eps,fI
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp
    
    g7=0._dp
    k15=0._dp
    kAbs=0._dp
    do i=1,15
        fI=f(Xi_k15(i)*delta+av)
        g7=g7+Wi_g7(i)*fI
        k15=k15+Wi_k15(i)*fI
        kAbs=kAbs+Wi_k15(i)*abs(fI)
    end do
    
    eps=delta*kAbs*tolerance
    if(eps<zeroGK) eps=zeroGK
    
    if(delta*abs(k15-g7)>eps) then
        Integrate_GK=GK_Rec(f,xMin,av,eps,tolerance,1)+GK_Rec(f,av,xMax,eps,tolerance,1)
    else
        Integrate_GK=delta*k15
    end if
end function Integrate_GK

recursive function GK_Rec(f,xMin,xMax,eps,tolerance,depth) result(res)
    procedure(func_1D)::f
    real(dp)::res
    real(dp),intent(in)::xMin,xMax,eps,tolerance
    integer,intent(in)::depth
    real(dp)::delta,av,g7,k15,fI
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp
    
    g7=0._dp
    k15=0._dp
    do i=1,15
        fI=f(Xi_k15(i)*delta+av)
        g7=g7+Wi_g7(i)*fI
        k15=k15+Wi_k15(i)*fI
    end do

    if(delta*abs(k15-g7)>max(eps,tolerance*delta*abs(k15)) .and. depth<=maxDepthAdaptive) then
        res=GK_Rec(f,xMin,av,eps,tolerance,depth+1)+GK_Rec(f,av,xMax,eps,tolerance,depth+1)
    else
        res=delta*k15
    end if
    
end function GK_Rec

!------------------------------------------- GK7/15 (-5:5) --------------------------------------------

!!! Gauss-Kronrod 7/15 adaptive for array
!!! f::  array(-5:5) function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! tolerance is relative (it is wieghted by approximate value of integral)
!!! the integral is considered convergent once all components are convergent
function Integrate_GK_array5(f,xMin,xMax,tolerance)
    real(dp),dimension(-5:5)::Integrate_GK_array5
    procedure(func_1D_array5)::f
    real(dp),intent(in)::xMin,xMax,tolerance
    real(dp)::delta,av
    real(dp), dimension(-5:5)::fI,g7,k15,eps
    integer::i
    logical::ISconvergent

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp
    g7=0._dp
    k15=0._dp
    do i=1,15
        fI=f(Xi_k15(i)*delta+av)
        g7=g7+Wi_g7(i)*fI
        k15=k15+Wi_k15(i)*fI
    end do
    
    !!! check convergence
    eps=delta*abs(k15)*tolerance
    !!! if integral is almost zero, I compare to "zero"
    do i=-5,5
        if(abs(eps(i))<zero) eps(i)=zero
    end do
    
    ISconvergent=.true.
    do i=-5,5
       if(delta*abs(k15(i)-g7(i))>eps(i)) then
        ISconvergent=.false.
        exit
       end if
    end do
    
    if(ISconvergent) then
        Integrate_GK_array5=delta*k15                
    else
        Integrate_GK_array5=GK_array5_Rec(f,xMin,av,eps,1)+GK_array5_Rec(f,av,xMax,eps,1)
    end if
    
end function Integrate_GK_array5

recursive function GK_array5_Rec(f,xMin,xMax,eps,depth) result(res)
    real(dp),dimension(-5:5)::res
    procedure(func_1D_array5)::f
    real(dp),intent(in)::xMin,xMax
    real(dp),dimension(-5:5),intent(in)::eps
    integer,intent(in)::depth
    real(dp)::delta,av
    real(dp),dimension(-5:5)::g7,k15,fI
    integer::i
    logical::ISconvergent
    
    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    g7=0._dp
    k15=0._dp
    do i=1,15
        fI=f(Xi_k15(i)*delta+av)
        g7=g7+Wi_g7(i)*fI
        k15=k15+Wi_k15(i)*fI
    end do
    
    !!! check convergence
    ISconvergent=.true.
    do i=-5,5
       if(delta*abs(k15(i)-g7(i))>eps(i)) then
        ISconvergent=.false.
        exit
       end if
    end do
    
    if(ISconvergent .or. depth>maxDepthAdaptive) then
        res=delta*k15                
    else
        res=GK_array5_Rec(f,xMin,av,eps,depth+1)+GK_array5_Rec(f,av,xMax,eps,depth+1)
    end if
    
end function GK_array5_Rec



!------------------------------------------- GK20/41 adaptive --------------------------------------------
!!! Gauss-Kronrod 20/41 adaptive
!!! f::  function of 1 variable
!!! xMin, and xMax boundaries of the integral. xMax>xMin !!
!!! tolerance is relative (it is wieghted by approximate value of integral)
function Integrate_GK2041(f,xMin,xMax,tolerance)
    procedure(func_1D)::f
    real(dp)::Integrate_GK2041
    real(dp),intent(in)::xMin,xMax,tolerance
    real(dp)::delta,av,g20,k41,kAbs,eps,fI
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    if(delta<zero) then
        Integrate_GK2041=0._dp
        return
    end if

    g20=0._dp
    k41=0._dp
    kAbs=0._dp
    do i=1,41
        fI=f(Xi_k41(i)*delta+av)
        g20=g20+Wi_g20(i)*fI
        k41=k41+Wi_k41(i)*fI
        kAbs=kAbs+Wi_k41(i)*abs(fI)
    end do

    eps=delta*kAbs*tolerance
    if(eps<zeroGK) eps=zeroGK

    if(abs(delta*k41)<zeroGK) then
        Integrate_GK2041=delta*k41
    else if(delta*abs(k41-g20)>eps) then
        Integrate_GK2041=GK2041_Rec(f,xMin,av,eps,1)+GK2041_Rec(f,av,xMax,eps,1)
    else
        Integrate_GK2041=delta*k41
    end if

end function Integrate_GK2041

recursive function GK2041_Rec(f,xMin,xMax,eps,depth) result(res)
    procedure(func_1D)::f
    real(dp)::res
    real(dp),intent(in)::xMin,xMax,eps
    integer,intent(in)::depth
    real(dp)::delta,av,g20,k41,fI
    integer::i

    delta=(xMax-xMin)/2._dp
    av=(xMax+xMin)/2._dp

    if(delta<zero) then
        res=0._dp
        return
    end if

    g20=0._dp
    k41=0._dp
    do i=1,41
        fI=f(Xi_k41(i)*delta+av)
        g20=g20+Wi_g20(i)*fI
        k41=k41+Wi_k41(i)*fI
    end do

    if(abs(delta*k41)<zeroGK .or. depth>maxDepthAdaptive) then
        res=delta*k41
    else if(delta*abs(k41-g20)>eps) then
        res=GK2041_Rec(f,xMin,av,eps,depth+1)+GK2041_Rec(f,av,xMax,eps,depth+1)
    else
        res=delta*k41
    end if

end function GK2041_Rec
!!!!-------------------------------------------------------------------------------------------------------------

!------------------------------------------- Stroud3-5/5-5 adaptive --------------------------------------------
!!! The 2D integration using Stroud 3-5 (5pt) and Stroud 5-5 (+4pt); adaptive by split into sub-regions (each time +6pt)
!!! f::  function of 2 variable
!!! (x1,x2) (y1,y2) are boundaries of the integral. x2>x1 and y2>y1 !!
!!! tolerance is relative (it is wieghted by approximate value of integral)
!!!
!!! The points are set as following (x-horizontal, y-vertical)
!!! f2 --- f11 --- f3
!!! |       |       |
!!! |       f7      |
!!! f10--f6 f0 f5 -f12
!!! |       f8      |
!!! |       |       |
!!! f1 --- f13 --- f4
!!!  Here point in the coners and in center are common for both cubatures, points f6--f8 are for cubature c55
function Integrate2D_Stroud35_55(f,x1,x2,y1,y2,tolerance)
    procedure(func_2D)::f
    real(dp)::Integrate2D_Stroud35_55
    real(dp),intent(in)::x1,x2,y1,y2,tolerance

    real(dp)::x0,y0,dx,dy
    real(dp)::f0,f1,f2,f3,f4,ff,f10,f11,f12,f13
    real(dp),parameter::r=Sqrt(0.1_dp)

    real(dp)::c35,c55,eps

    x0=(x1+x2)*0.5_dp
    y0=(y1+y2)*0.5_dp
    dx=(x2-x1)
    dy=(y2-y1)

    !!!! check of the proper ordering of limits
    if(dx<zero .or. dy<zero) then
        Integrate2D_Stroud35_55=0._dp
        return
    end if

    !!!!! corners and center
    f1=f(x1,y1)
    f2=f(x1,y2)
    f3=f(x2,y2)
    f4=f(x2,y1)
    f0=f(x0,y0)

    !!!!! additional contribution from C55 (+4pt)
    ff=f(x0+r*dx,y0)+f(x0-r*dx,y0)+f(x0,y0+r*dy)+f(x0,y0-r*dy)

    !!!! integrals by
    c35=(8*f0+f1+f2+f3+f4)*dx*dy/12
    c55=(-8*f0+f1+f2+f3+f4+10*ff)*dx*dy/36

    eps=abs(c55)*tolerance

    if(abs(c55)<zero) then
        Integrate2D_Stroud35_55=c55
    else if(abs(c55-c35)>eps) then
        !!!! these are extra point twhich are common for following integrals
        f10=f(x1,y0)
        f11=f(x0,y2)
        f12=f(x2,y0)
        f13=f(x0,y1)

        Integrate2D_Stroud35_55= Integrate2D_Stroud35_55_Rec(f,x1,x0,y1,y0,f1 ,f10,f0 ,f13,eps,1) &
                                +Integrate2D_Stroud35_55_Rec(f,x1,x0,y0,y2,f10,f2 ,f11,f0 ,eps,1) &
                                +Integrate2D_Stroud35_55_Rec(f,x0,x2,y0,y2,f0 ,f11,f3 ,f12,eps,1) &
                                +Integrate2D_Stroud35_55_Rec(f,x0,x2,y1,y0,f13,f0 ,f12,f4 ,eps,1)
    else
        Integrate2D_Stroud35_55=c55
    end if

end function Integrate2D_Stroud35_55

recursive function Integrate2D_Stroud35_55_Rec(f,x1,x2,y1,y2,f1,f2,f3,f4,eps,depth) result(res)
    procedure(func_2D)::f
    real(dp)::res
    real(dp),intent(in)::x1,x2,y1,y2,eps,f1,f2,f3,f4
    integer,intent(in)::depth

    real(dp)::x0,y0,dx,dy,f0,ff,f10,f11,f12,f13
    real(dp),parameter::r=Sqrt(0.1_dp)
    real(dp)::c35,c55

    x0=(x1+x2)*0.5_dp
    y0=(y1+y2)*0.5_dp
    dx=(x2-x1)
    dy=(y2-y1)

    !!!!! center
    f0=f(x0,y0)

    !!!!! additional contribution from C55 (+4pt)
    ff=f(x0+r*dx,y0)+f(x0-r*dx,y0)+f(x0,y0+r*dy)+f(x0,y0-r*dy)

    !!!! integrals by
    c35=(8*f0+f1+f2+f3+f4)*dx*dy/12
    c55=(-8*f0+f1+f2+f3+f4+10*ff)*dx*dy/36

    if(abs(c55)<zero .or. depth>maxDepthAdaptive) then
        res=c55
    else if(abs(c55-c35)>eps) then
        !!!! these are extra point twhich are common for following integrals
        f10=f(x1,y0)
        f11=f(x0,y2)
        f12=f(x2,y0)
        f13=f(x0,y1)

        res= Integrate2D_Stroud35_55_Rec(f,x1,x0,y1,y0,f1 ,f10,f0 ,f13,eps,depth+1) &
                                +Integrate2D_Stroud35_55_Rec(f,x1,x0,y0,y2,f10,f2 ,f11,f0 ,eps,depth+1) &
                                +Integrate2D_Stroud35_55_Rec(f,x0,x2,y0,y2,f0 ,f11,f3 ,f12,eps,depth+1) &
                                +Integrate2D_Stroud35_55_Rec(f,x0,x2,y1,y0,f13,f0 ,f12,f4,eps,depth+1)
    else
        res=c55
    end if

end function Integrate2D_Stroud35_55_Rec

!------------------------------------------- Stroud5-6 adaptive --------------------------------------------
!!! The 2D integration using Stroud 5-6 (13 pt) vs. Stroud 3-5; adaptive by split into sub-regions (each time +8pt)
!!! f::  function of 2 variable
!!! (x1,x2) (y1,y2) are boundaries of the integral. x2>x1 and y2>y1 !!
!!! tolerance is relative (it is wieghted by approximate value of integral)
!!!
!!! The points are set as following (x-horizontal, y-vertical)
!!! f2 --- g2 --- f3
!!! |   h2  |   h3 |
!!! g1 --- f0 --- g3
!!! |   h1  |   h4 |
!!! f1 --- g4 --- f4
!!!  All points are re-utilized in the next cubature
function Integrate2D_Stroud35_56(f,x1,x2,y1,y2,tolerance)
    procedure(func_2D)::f
    real(dp)::Integrate2D_Stroud35_56
    real(dp),intent(in)::x1,x2,y1,y2,tolerance

    real(dp)::x0,y0,dx,dy,dx4,dy4
    real(dp)::f0,f1,f2,f3,f4,g1,g2,g3,g4,h1,h2,h3,h4
    real(dp)::c56,c35,eps

    x0=(x1+x2)*0.5_dp
    y0=(y1+y2)*0.5_dp
    dx=(x2-x1)
    dy=(y2-y1)
    dx4=dx/4
    dy4=dy/4

    !!!! check of the proper ordering of limits
    if(dx<zero .or. dy<zero) then
        Integrate2D_Stroud35_56=0._dp
        return
    end if

    !!!!! corners and center
    f1=f(x1,y1)
    f2=f(x1,y2)
    f3=f(x2,y2)
    f4=f(x2,y1)
    f0=f(x0,y0)

    !!!!! middlesides
    g1=f(x1,y0)
    g2=f(x0,y2)
    g3=f(x2,y0)
    g4=f(x0,y1)

    !!!!! middleboxes
    h1=f(x0-dx4,y0-dy4)
    h2=f(x0-dx4,y0+dy4)
    h3=f(x0+dx4,y0+dy4)
    h4=f(x0+dx4,y0-dy4)

    !!!! integral central
    c56=(2*(f0+g1+g2+g3+g4)+0.75_dp*(f1+f2+f3+f4)+8*(h1+h2+h3+h4))*dx*dy/45
    c35=(8*f0+f1+f2+f3+f4)*dx*dy/12

    eps=abs(c56)*tolerance

    if(abs(c56)<zero) then
        Integrate2D_Stroud35_56=c56
    else if(abs(c56-c35)>eps) then

        Integrate2D_Stroud35_56=    Integrate2D_Stroud35_56_Rec(f,x1,x0,y1,y0,f1,g1,f0,g4,h1,eps,1) &
                                +Integrate2D_Stroud35_56_Rec(f,x1,x0,y0,y2,g1,f2,g2,f0,h2,eps,1) &
                                +Integrate2D_Stroud35_56_Rec(f,x0,x2,y0,y2,f0,g2,f3,g3,h3,eps,1) &
                                +Integrate2D_Stroud35_56_Rec(f,x0,x2,y1,y0,g4,f0,g3,f4,h4,eps,1)
    else
        Integrate2D_Stroud35_56=c56
    end if

end function Integrate2D_Stroud35_56

recursive function Integrate2D_Stroud35_56_Rec(f,x1,x2,y1,y2,f1,f2,f3,f4,f0,eps,depth) result(res)
    procedure(func_2D)::f
    real(dp)::res
    real(dp),intent(in)::x1,x2,y1,y2,eps,f1,f2,f3,f4,f0
    integer,intent(in)::depth

    real(dp)::x0,y0,dx,dy,dx4,dy4,g1,g2,g3,g4,h1,h2,h3,h4
    real(dp)::c56,c35

    x0=(x1+x2)*0.5_dp
    y0=(y1+y2)*0.5_dp
    dx=(x2-x1)
    dy=(y2-y1)
    dx4=dx/4
    dy4=dy/4

     !!!!! middlesides
    g1=f(x1,y0)
    g2=f(x0,y2)
    g3=f(x2,y0)
    g4=f(x0,y1)

    !!!!! middleboxes
    h1=f(x0-dx4,y0-dy4)
    h2=f(x0-dx4,y0+dy4)
    h3=f(x0+dx4,y0+dy4)
    h4=f(x0+dx4,y0-dy4)

    !!!! integral central
    c56=(2*(f0+g1+g2+g3+g4)+0.75_dp*(f1+f2+f3+f4)+8*(h1+h2+h3+h4))*dx*dy/45
    c35=(8*f0+f1+f2+f3+f4)*dx*dy/12

    if(abs(c56)<zero .or. depth>maxDepthAdaptive) then
        res=c56
    else if(abs(c56-c35)>eps) then
        res=    Integrate2D_Stroud35_56_Rec(f,x1,x0,y1,y0,f1,g1,f0,g4,h1,eps,depth+1) &
                +Integrate2D_Stroud35_56_Rec(f,x1,x0,y0,y2,g1,f2,g2,f0,h2,eps,depth+1) &
                +Integrate2D_Stroud35_56_Rec(f,x0,x2,y0,y2,f0,g2,f3,g3,h3,eps,depth+1) &
                +Integrate2D_Stroud35_56_Rec(f,x0,x2,y1,y0,g4,f0,g3,f4,h4,eps,depth+1)
    else
        res=c56
    end if

end function Integrate2D_Stroud35_56_Rec

end module aTMDe_Integration
