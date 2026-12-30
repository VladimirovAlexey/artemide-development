!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! List of functions to substitute into the cross-section
!!! These functions contain kernels that multiply the TMD distributions in the convolution
!!!
!!! Q2, qT2 external variables
!!! sA2, sAcT -- integration variables. In elliptic coordinates (p,nu) they are
!!!     sA2  = (p^2+qT^2)cos^2(nu)/tau2 + p^2 sin^2(nu)/Q2
!!!     sAcT = sqrt((p^2+qT^2)/tau2) cos(nu)
!!! process -- integer that specifies process
!!!
!!! The commented formulas are the original expressions in terms of S and Lam, where
!!!     tau2=Q2+qT2,    S=sqrt(qT2/tau2)*sAcT,    Lam=Q2/tau2*(1-sA2)
!!! (in terms of the angles of 2307.13054: sA=sin(alpha), cT=cos(theta), sA2=sA^2, sAcT=sA*cT)
function DY_KERNEL(Q2,qT2,sA2,sAcT,process)
real(dp),intent(in)::Q2,qT2,sA2,sAcT
integer,intent(in)::process
real(dp)::DY_KERNEL

SELECT CASE(process)

  CASE (1,2,3,4,5,6,101,102,103) !unpol. DY, EW-procces

    DY_KERNEL=1._dp

  !---------------------------------
  CASE (20,40,50,60) !A_0 ff-part

    !!! DY_KERNEL=1-tau2*Lam/Q2
    DY_KERNEL=sA2

  CASE (21,41,51,61) !A_1 ff-part

    !!! DY_KERNEL=tau2*S*sqrt(Lam/Q2/qT2)
    DY_KERNEL=sAcT*sqrt(1-sA2)

  CASE (22,42,52,62) !A_2 ff-part

    !!! DY_KERNEL=(Q2**2+Lam*tau2**2-Q2*tau2*(1-2*S**2+Lam))/Q2/qT2
    !!! DY_KERNEL=sA*sA*(2*cT*cT-1)
    DY_KERNEL=2*sAcT**2-sA2

  CASE (23,43,53,63) !A_3 ff-part

    !!! DY_KERNEL=2*S*sqrt(tau2/qT2)
    DY_KERNEL=2*sAcT

  CASE (24,44,54,64) !A_4 ff-part

    !!! DY_KERNEL=2*sqrt(Lam*tau2/Q2)
    DY_KERNEL=2*sqrt(1-sA2)

  !---------------------------------
  CASE (29) !Sigma_UU+Sigma_0/2 ff-part (for normalization of nu)

    !!! DY_KERNEL=1.5_dp-tau2*Lam/Q2/2
    DY_KERNEL=1+sA2/2

  !!!! Note that there no double-BM effect for W-boson because it it porpotional to gRgL

  CASE (30) !A_0 hh-part

    !!! DY_KERNEL=tau2/(4*M2*Q2)*(Q2*(1-S**2-Lam)-(1+S**2-Lam)*Lam*tau2)
    DY_KERNEL=(Q2*sA2**2+qT2*(sA2-2*sAcT**2+sA2*sAcT**2))/(4*M2)

  CASE (31) !A_1 hh-part

    !!! DY_KERNEL=tau2*S*sqrt(Lam)*(2*Q2-(1-S**2+Lam)*tau2)/(4*M2*sqrt(Q2*qT2))
    DY_KERNEL=sqrt(1-sA2)*sAcT*(Q2*sA2+qT2*(sAcT**2-1))/(4*M2)

  CASE (32) !A_2 hh-part

    !!! DY_KERNEL=tau2/(4*M2*Q2*qT2)*(Q2**2*(-1+S**2+Lam)+tau2**2*Lam*(1+S**2-Lam)+Q2*tau2*(2*S**4+(Lam-1)**2-3*S**2*(1+Lam)))
    DY_KERNEL=(Q2*(2-sA2)*(sA2-2*sAcT**2)+qT2*(2-sA2-(2+sA2)*sAcT**2+2*sAcT**4))/(4*M2)

  CASE (35) !A_5 hh-part

    !!! DY_KERNEL=-tau2/(4*M2*qT2)*sqrt(Lam*tau2/Q2)*(Q2*(1+S**2-Lam)-(1-S**2-Lam)*tau2)
    DY_KERNEL=sqrt(1-sA2)*(qT2-qT2*sAcT**2+Q2*(sA2-2*sAcT**2))/(4*M2)

  CASE (36) !A_6 hh-part

    !!! DY_KERNEL=-tau2*S/(4*M2*Q2)*sqrt(tau2/qT2)*(Q2*(-1+S**2-Lam)+2*Lam*tau2)
    DY_KERNEL=sAcT*(Q2*sA2-qT2*(1-2*sA2+sAcT**2))/(4*M2)

  CASE DEFAULT
    error stop ErrorString('undefined process 2d variables: '//numToStr(process),moduleName)
 END SELECT


end function DY_KERNEL
