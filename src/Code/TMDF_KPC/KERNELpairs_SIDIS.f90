!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! List of functions to substitute into the cross-section
!!! These functions contain kernels that multiply the TMD distributions in the convolution
!!!
!!! Q2, qT, vareps -- external variables
!!! sH2, sHcP -- integration variables, sH2=sinh(chi)^2, sHcP=sinh(chi)cos(phi), where (in the photon frame)
!!! They play the same role as sA2 and sAcT in DY_KERNEL (but the kernels are different)
!!!     Q/2*cosh(chi) and Q/2*sinh(chi) are the energy and the transverse momentum of the quark,
!!!     and phi is its azimuthal angle with respect to the produced hadron.
!!! In elliptic coordinates (p,nu) they are (with a=z/zeta-1=(x1/xi)*k1^2/tau2)
!!!     sH2  = 4a(1+a),    sHcP = [sqrt(p^2+qT^2)cos(nu)+qT(1+2a)]/Q
!!! It is analogous to DY_KERNEL, with sA2->sH2, sAcT->sHcP
!!! The commented formulas are the original expressions in terms of S and Lam, where
!!!     tau2=Q2-qT2,    S=(k1^2-k2^2)/tau2,    Lam=lambda(k1^2,k2^2,-tau2)/tau2^2
!!! They are related to the present variables as  S+sqrt(Lam)=1+2a,  Q2*S+sqrt(Lam)*qT2=Q*qT*sHcP
!!! Also, some expressions use: kk=(k1.k2)=(p^2-qT^2 sin^2(nu))/4,    cPhi=sHcP
function SIDIS_KERNEL(Q2,qT,vareps,sH2,sHcP,process)
real(dp),intent(in)::Q2,qT,vareps,sH2,sHcP
integer,intent(in)::process
real(dp)::SIDIS_KERNEL

SELECT CASE(process)

    CASE (2001,2002,2003,2101,2102,2103,2104,2105,2106,2107,2108,2109) !F_UU,T f D-part

        !!! SIDIS_KERNEL = 1+((S+sqrt(Lam))**2-1)/2
        !!! SIDIS_KERNEL=1+2*a*(1+a)
        SIDIS_KERNEL=1+sH2/2

    CASE (2011,2012,2013,2111,2112,2113,2114,2115,2116,2117,2118,2119) !F_UU,L f D-part

        !!! SIDIS_KERNEL = ((S+sqrt(Lam))**2-1)
        !!! SIDIS_KERNEL=4*a*(1+a)
        SIDIS_KERNEL=sH2

    CASE (2021,2022,2023,2121,2122,2123,2124,2125,2126,2127,2128,2129) !F_UU^cos(phi_h) f D-part

        !!! SIDIS_KERNEL = -(S+sqrt(Lam))*(Q2*S+sqrt(Lam)*qT2)/sqrt(Q2)/sqrt(qT2)
        !!! SIDIS_KERNEL=-(1+2*a)*cPhi
        SIDIS_KERNEL=-sqrt(1+sH2)*sHcP

    CASE (2031,2032,2033,2131,2132,2133,2134,2135,2136,2137,2138,2139) !F_UU^cos(2phi_h) f D-part

        !!! SIDIS_KERNEL = -((S+sqrt(Lam))**2-1)/2+(Q2*S+sqrt(Lam)*qT2)**2/qT2/Q2
        !!! SIDIS_KERNEL=cPhi**2-2*a*(1+a)
        SIDIS_KERNEL=sHcP**2-sH2/2

    CASE (2041,2042,2043,2141,2142,2143,2144,2145,2146,2147,2148,2149) !F_{UU,T}+\vareps F_{UU,L} f D-part

        !!! SIDIS_KERNEL = 1+(1+2*vareps)*((S+sqrt(Lam))**2-1)/2
        !!! SIDIS_KERNEL=1+2*(1+2*vareps)*a*(1+a)
        SIDIS_KERNEL=1+(0.5_dp+vareps)*sH2

    !------------------------------------------------
    CASE (3001,3002,3003,3101,3102,3103,3104,3105,3106,3107,3108,3109) !F_UU,T h H-part

        !!! SIDIS_KERNEL = ((S+sqrt(Lam))**2-1)*(2*qT2+tau2*(1-Lam+S**2))/8/M2
        !!! SIDIS_KERNEL=-2*a*(1+a)*kk/M2
        SIDIS_KERNEL=-sH2*(sH2*(Q2+qT**2)-2*sqrt(Q2*(1+sH2))*qT*sHcP)/(8*M2)

    CASE (3011,3012,3013,3111,3112,3113,3114,3115,3116,3117,3118,3119) !F_UU,L h H-part

        !!! SIDIS_KERNEL = ((S+sqrt(Lam))**2-1)*(2*qT2+tau2*(1-Lam+S**2))/4/M2
        !!! SIDIS_KERNEL=-4*a*(1+a)*kk/M2
        SIDIS_KERNEL=-sH2*(sH2*(Q2+qT**2)-2*sqrt(Q2*(1+sH2))*qT*sHcP)/(4*M2)

    CASE (3021,3022,3023,3121,3122,3123,3124,3125,3126,3127,3128,3129) !F_UU^cos(phi_h) h H-part

        !!! SIDIS_KERNEL = -((S+sqrt(Lam))**2-1)*(-Lam*qT2*tau2+Q2*(S**2*tau2+2*qT2)&
        !!!                -sqrt(Lam)*S*tau2**2)/4/M2/sqrt(Q2)/sqrt(qT2)
        !!! SIDIS_KERNEL=a*(1+a)*(cPhi*(Q2+qT2+4*kk)/(1+2*a)-2*sqrt(Q2*qT2))/M2
        SIDIS_KERNEL=sH2*(sqrt(1+sH2)*sHcP*(Q2+qT**2)-2*sqrt(Q2)*qT*(1+sHcP**2))/(4*M2)

    CASE (3031,3032,3033,3131,3132,3133,3134,3135,3136,3137,3138,3139) !F_UU^cos(2phi_h) h H-part
        !!! see eq.(3.51) in 2510.14496
        !!!SIDIS_KERNEL=((kk*(Q2+2*qT2+4*kk)&
        !!!    -((sqrt(Q2)*cPhi-sqrt(qT2)*(1+2*a))**2-qT2)*(Q2+qT2+2*kk)/2)/Q2 -2*a*(1+a)*kk)/M2
        SIDIS_KERNEL=((2+sH2)*(sH2-2*sHcP**2)*(Q2+qT**2)/2+sqrt(Q2*(1+sH2))*qT*sHcP*(2-sH2+2*sHcP**2))/(4*M2)

    CASE (3041,3042,3043,3141,3142,3143,3144,3145,3146,3147,3148,3149) !F_{UU,T}+\vareps F_{UU,L} h H-part

        !!! SIDIS_KERNEL = (1+2*vareps)*((S+sqrt(Lam))**2-1)*(2*qT2+tau2*(1-Lam+S**2))/8/M2
        !!! SIDIS_KERNEL=-2*(1+2*vareps)*a*(1+a)*kk/M2
        SIDIS_KERNEL=-(1+2*vareps)*sH2*(sH2*(Q2+qT**2)-2*sqrt(Q2*(1+sH2))*qT*sHcP)/(8*M2)

    CASE DEFAULT
        error stop ErrorString('undefined process 2d variables: '//numToStr(process),moduleName)
END SELECT

end function SIDIS_KERNEL


