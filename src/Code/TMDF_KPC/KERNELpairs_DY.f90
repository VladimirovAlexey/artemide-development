!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! List of functions to substitute into the cross-section
!!! These functions contain kernels that multiply the TMD distributions in the convolution
!!!
!!! Q2, tau2, qT2 external variables
!!! S, Lambda -- integration variables
!!! sA=sin(alpha)
!!! cT=cos(theta)
!!! process -- integer that specifies process
function DY_KERNEL(Q2,tau2,qT2,S,Lam,sA,cT,alpha,theta,process)
real(dp),intent(in)::Q2,tau2,qT2,S,Lam,sA,cT,alpha,theta
integer,intent(in)::process
real(dp)::DY_KERNEL
real(dp)::s2,cT2,u !!!for hh-kernels


SELECT CASE(process)

  CASE (1,2,3,4,5,6,101,102,103) !unpol. DY, EW-procces

    DY_KERNEL=1._dp

  !---------------------------------
  CASE (20,40,50,60) !A_0 ff-part

    !!! DY_KERNEL=1-tau2*Lam/Q2
    DY_KERNEL=sA*sA

  CASE (21,41,51,61) !A_1 ff-part

    !!! DY_KERNEL=tau2*S*sqrt(Lam/Q2/qT2)
    DY_KERNEL=sA*sqrt(1-sA*sA)*cT

  CASE (22,42,52,62) !A_2 ff-part

    !!! DY_KERNEL=(Q2**2+Lam*tau2**2-Q2*tau2*(1-2*S**2+Lam))/Q2/qT2
    DY_KERNEL=sA*sA*(2*cT*cT-1)

  CASE (23,43,53,63) !A_3 ff-part

    !!! DY_KERNEL=2*S*sqrt(tau2/qT2)
    DY_KERNEL=2*sA*cT

  CASE (24,44,54,64) !A_4 ff-part

    !!! DY_KERNEL=2*sqrt(Lam*tau2/Q2)
    DY_KERNEL=2*sqrt(1-sA*sA)

  !---------------------------------
  CASE (29) !Sigma_UU+Sigma_0/2 ff-part (for normalization of nu)

    !!! DY_KERNEL=1.5_dp-tau2*Lam/Q2/2
    DY_KERNEL=1+sA*sA/2

  !!!! Note that there no double-BM effect for W-boson because it it porpotional to gRgL

  CASE (30) !A_0 hh-part

    !!! DY_KERNEL=tau2/(4*M2*Q2)*(Q2*(1-S**2-Lam)-(1+S**2-Lam)*Lam*tau2)
    s2=sA*sA
    cT2=cT*cT
    DY_KERNEL=s2*(s2*(Q2+qT2*cT2)-qT2*(2*cT2-1))/(4*M2)

  CASE (31) !A_1 hh-part

    !!! DY_KERNEL=tau2*S*sqrt(Lam)*(2*Q2-(1-S**2+Lam)*tau2)/(4*M2*sqrt(Q2*qT2))
    s2=sA*sA
    cT2=cT*cT
    DY_KERNEL=sA*sqrt(1-s2)*cT*(s2*(Q2+qT2*cT*cT)-qT2)/(4*M2)

  CASE (32) !A_2 hh-part

    !!! DY_KERNEL=tau2/(4*M2*Q2*qT2)*(Q2**2*(-1+S**2+Lam)+tau2**2*Lam*(1+S**2-Lam)+Q2*tau2*(2*S**4+(Lam-1)**2-3*S**2*(1+Lam)))
    s2=sA*sA
    u=s2*cT*cT
    DY_KERNEL=(qT2*(2*(u*u-u+1)-s2*(1+u))-Q2*s2*(2-s2)*(2*cT*cT-1))/(4*M2)

  CASE (35) !A_5 hh-part

    !!! DY_KERNEL=-tau2/(4*M2*qT2)*sqrt(Lam*tau2/Q2)*(Q2*(1+S**2-Lam)-(1-S**2-Lam)*tau2)
    s2=sA*sA
    cT2=cT*cT
    DY_KERNEL=sqrt(1-s2)*(qT2*(1-s2*cT2)-Q2*s2*(2*cT2-1))/(4*M2)

  CASE (36) !A_6 hh-part

    !!! DY_KERNEL=-tau2*S/(4*M2*Q2)*sqrt(tau2/qT2)*(Q2*(-1+S**2-Lam)+2*Lam*tau2)
    DY_KERNEL=sA*cT*(sA*sA*(Q2+qT2*(2-cT*cT))-qT2)/(4*M2)

  CASE DEFAULT
    error stop ErrorString('undefined process 2d variables: '//numToStr(process),moduleName)
 END SELECT


end function DY_KERNEL
