!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!            arTeMiDe 3.06
!
!    Evaluation of the convolution integral for DY and SIDIS TMD cross-section with KPC
!
!    if you use this module please, quote 2307.13054, 2510.14496
!
!    ver 3.0: created (AV, 07.09.2023)
!    ver 3.03: optimization of integration algorithms (Sara&Oscar, 14.01.2026)
!    ver 3.04: fixing various issues (AV, 26.06.2026)
!    ver 3.06: Update to use of side=1,2 in TMDpairs (AV: 14.12.2026)
!    ver 3.06: DY & SIDIS convolutions are rewritten in elliptic coordinates (AV: 30.12.2026)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module TMDF_KPC
use aTMDe_Numerics
use aTMDe_Integration
use aTMDe_IO
use EWinput
use uTMDPDF
use uTMDFF
use lpTMDPDF
use SiversTMDPDF
use wgtTMDPDF
use BoerMuldersTMDPDF
use wglTMDPDF
use CollinsTMDFF

implicit none

private

!!!!!! 1=adaptive integration, accurate but slow (for reference computations)
!!!!!! 2=fixed number of points, fast but less accurate (for fits)
#define INTEGRATION_MODE 2

character (len=8),parameter :: moduleName="TMDF-KPC"
character (len=5),parameter :: version="v3.06"
!Last appropriate version of constants-file
integer,parameter::inputver=37

integer::outputLevel=2
type(Warning_OBJ)::Warning_Handler

logical::started=.false.
!! flag for loss of convergence
logical:: convergenceLost=.false.

logical::include_uTMDPDF
logical::include_uTMDFF
logical::include_lpTMDPDF
logical::include_SiversTMDPDF
logical::include_wgtTMDPDF
logical::include_BoerMuldersTMDPDF
logical::include_wglTMDPDF
logical::include_CollinsTMDFF

!------------------------------------------Working variables------------------------------------------------------------
!! tolerances for integration and general
real(dp)::toleranceGEN
real(dp)::toleranceINT
real(dp)::qTMIN

!increment counters
!!!counter of calls of TMD pairs within the current integrand (reset each integral call)
!!!It is used for tests (it is thread-private)
integer::LocalCounter=0
!$OMP THREADPRIVATE(LocalCounter)

! parameter of TMD proportionality
real(dp)::M2=1._dp
real(dp)::Mh=1._dp
!!! typical width of TMD [GeV], used only to distribute integration points in KPC_DY/SIDISconv
real(dp),parameter::Mwidth=1._dp


!!!!!!!!!!!!!!!!!!!!!!!!!!!!! Public declarations
public::TMDF_KPC_IsInitialized,TMDF_KPC_Initialize,TMDF_KPC_IsconvergenceLost,TMDF_KPC_ResetCounters
public::KPC_DYconv,KPC_SIDISconv

contains

INCLUDE 'Code/TMDF_KPC/TMDpairs.f90'
INCLUDE 'Code/TMDF_KPC/KERNELpairs_DY.f90'
INCLUDE 'Code/TMDF_KPC/KERNELpairs_SIDIS.f90'

function TMDF_KPC_IsInitialized()
    logical::TMDF_KPC_IsInitialized
    TMDF_KPC_IsInitialized=started
end function TMDF_KPC_IsInitialized

   !! Initialization of the package
subroutine TMDF_KPC_Initialize(file,prefix)
    character(len=*)::file
    character(len=*),optional::prefix
    character(len=:),allocatable::path
    logical::initRequired
    integer::FILEver,messageTrigger

    if(started) return

    if(present(prefix)) then
        path=trim(adjustl(prefix))//trim(adjustl(file))
    else
        path=trim(adjustl(file))
    end if

    OPEN(UNIT=51, FILE=path, ACTION="read", STATUS="old")

    call MoveTO(51,'*0   ')
    call MoveTO(51,'*A   ')
    call MoveTO(51,'*p1  ')
    read(51,*) FILEver
    if(FILEver<inputver) then
        write(*,*) 'artemide.'//trim(moduleName)//': const-file version is too old.'
        write(*,*) '             Update the const-file with artemide.setup'
        write(*,*) '  '
        CLOSE (51, STATUS='KEEP')
        error stop
    end if
    call MoveTO(51,'*p2  ')
    read(51,*) outputLevel
    if(outputLevel>2) write(*,*) '--------------------------------------------- '
    if(outputLevel>2) write(*,*) 'artemide.',moduleName,version,': initialization started ... '
    call MoveTO(51,'*p3  ')
    read(51,*) messageTrigger

    !!! mass parameter
    call MoveTO(51,'*B   ')
    call MoveTO(51,'*p2  ')
    read(51,*) Mh
    M2=Mh**2

    call MoveTO(51,'*15  ')
    call MoveTO(51,'*p1  ')
    read(51,*) initRequired
    if(.not.initRequired) then
        if(outputLevel>2) write(*,*)'artemide.',moduleName,': initialization is not required. '
        started=.false.
        CLOSE (51, STATUS='KEEP')
        return
    end if
    call MoveTO(51,'*B   ')
    call MoveTO(51,'*p1  ')
    read(51,*) toleranceGEN
    call MoveTO(51,'*p2  ')
    read(51,*) toleranceINT
    call MoveTO(51,'*p3  ')
    read(51,*) qTMIN

    if(outputLevel>2) write(*,'(A,ES8.2)') ' | tolerance general    : ',toleranceGEN
    if(outputLevel>2) write(*,'(A,ES8.2)') ' | tolerance integral   : ',toleranceINT

    CLOSE (51, STATUS='KEEP')

    !!! then we read it again from the beginning to fill parameters of other modules
    OPEN(UNIT=51, FILE=path, ACTION="read", STATUS="old")

    !! uTMDPDF
    call MoveTO(51,'*4   ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_uTMDPDF

    !! uTMDFF
    call MoveTO(51,'*5   ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_uTMDFF

    !! lpTMDPDF
    call MoveTO(51,'*11  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_lpTMDPDF

    !! SiversTMDPDF
    call MoveTO(51,'*12  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_SiversTMDPDF

    !! wgtTMDPDF
    call MoveTO(51,'*13  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_wgtTMDPDF

    !! BoerMuldersTMDPDF
    call MoveTO(51,'*14  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_BoerMuldersTMDPDF

    !! wglTMDPDF
    call MoveTO(51,'*16  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_wglTMDPDF

    !! CollinsTMDFF
    call MoveTO(51,'*18  ')
    call MoveTO(51,'*p1  ')
    read(51,*) include_CollinsTMDFF

    CLOSE (51, STATUS='KEEP')
    Warning_Handler=Warning_OBJ(moduleName=moduleName,messageCounter=0,messageTrigger=messageTrigger)

    convergenceLost=.false.
    LocalCounter=0

    if(.not.EWinput_IsInitialized()) then
        if(outputLevel>1) write(*,*) '.. initializing EWinput (from ',moduleName,')'
        if(present(prefix)) then
            call EWinput_Initialize(file,prefix)
        else
            call EWinput_Initialize(file)
        end if
    end if

    if(include_uTMDPDF .and. (.not.uTMDPDF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing uTMDPDF (from ',moduleName,')'
        if(present(prefix)) then
            call uTMDPDF_Initialize(file,prefix)
        else
            call uTMDPDF_Initialize(file)
        end if
    end if

    if(include_uTMDFF .and. (.not.uTMDFF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing uTMDFF (from ',moduleName,')'
        if(present(prefix)) then
            call uTMDFF_Initialize(file,prefix)
        else
            call uTMDFF_Initialize(file)
        end if
    end if

    if(include_lpTMDPDF .and. (.not.lpTMDPDF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing lpTMDPDF (from ',moduleName,')'
        if(present(prefix)) then
            call lpTMDPDF_Initialize(file,prefix)
        else
            call lpTMDPDF_Initialize(file)
        end if
    end if

    if(include_SiversTMDPDF .and. (.not.SiversTMDPDF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing SiversTMDPDF (from ',moduleName,')'
        if(present(prefix)) then
            call SiversTMDPDF_Initialize(file,prefix)
        else
            call SiversTMDPDF_Initialize(file)
        end if
    end if

    if(include_wgtTMDPDF .and. (.not.wgtTMDPDF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing wgtTMDPDF (from ',moduleName,')'
        if(present(prefix)) then
            call wgtTMDPDF_Initialize(file,prefix)
        else
            call wgtTMDPDF_Initialize(file)
        end if
    end if

    if(include_BoerMuldersTMDPDF .and. (.not.BoerMuldersTMDPDF_IsInitialized())) then
        if(outputLevel>1) write(*,*) '.. initializing BoerMuldersTMDPDF (from ',moduleName,')'
        if(present(prefix)) then
            call BoerMuldersTMDPDF_Initialize(file,prefix)
        else
            call BoerMuldersTMDPDF_Initialize(file)
        end if
    end if

    if(include_wglTMDPDF .and. (.not.wglTMDPDF_IsInitialized())) then
    if(outputLevel>1) write(*,*) '.. initializing wglTMDPDF (from ',moduleName,')'
    if(present(prefix)) then
        call wglTMDPDF_Initialize(file,prefix)
    else
        call wglTMDPDF_Initialize(file)
    end if
    end if

    if(include_CollinsTMDFF .and. (.not.CollinsTMDFF_IsInitialized())) then
    if(outputLevel>1) write(*,*) '.. initializing CollinsTMDFF (from ',moduleName,')'
    if(present(prefix)) then
        call CollinsTMDFF_Initialize(file,prefix)
    else
        call CollinsTMDFF_Initialize(file)
    end if
    end if

    started=.true.

#if INTEGRATION_MODE==2
    write(*,*)  color('--------------------------------------------------------',c_red)
    write(*,*)  color('----------------------  WARNING!  ----------------------',c_red)
    write(*,*)  color('--   TMDF_KPC is in the approximate integration mode  --',c_red)
    write(*,*)  color('--            Faster, but lower precision.            --',c_red)
    write(*,*)  color('--    Switch to default version by changing flag      --',c_red)
    write(*,*)  color('--   INTEGRATION_MODE in TMDF_KPC.f90, and recompile  --',c_red)
    write(*,*)  color('--------------------------------------------------------',c_red)
#endif

    if(outputLevel>0) write(*,*) color('----- arTeMiDe.TMDF-KPC '//trim(version)//': .... initialized',c_green)
    if(outputLevel>1) write(*,*) ' '


end subroutine TMDF_KPC_Initialize


!!!--------------------------------------------------------------------------------------------------
!!!!!!!Functions which carry the trigger on convergences.... Its used in xSec, and probably in other places.
function TMDF_KPC_IsconvergenceLost()
    logical::TMDF_KPC_IsconvergenceLost
    !!! checks TMDs trigger
    TMDF_KPC_IsconvergenceLost=convergenceLost
end function TMDF_KPC_IsconvergenceLost

subroutine TMDF_KPC_convergenceISlost()
    convergenceLost=.true.
    if(outputLevel>1) call Warning_Handler%WarningRaise('convergenceLOST trigger ON')
end subroutine TMDF_KPC_convergenceISlost

!Resets the counters
subroutine TMDF_KPC_ResetCounters()
    convergenceLost=.false.
    call Warning_Handler%Reset()
end subroutine TMDF_KPC_ResetCounters

!!!--------------------------------------------------------------------------------------------------
!!!-----------------------------------DY PART -------------------------------------------------------
!!!--------------------------------------------------------------------------------------------------


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Function that computes the integral for KPC convolution in DY
!!! proc1 = (int,int,int) is the process def for TMD*TMD, and for the integral kernel
!!! Q2, qT, x1,x2, mu are usual DY variables
!!! NOTE: that Q2 is DY kinematic variable, and mu is the factorization scale
!!! THIS IS A SYMMETRIC VERSION (i.e. the integrand should depend only on cos(nu))
!!!-----
!!! The integral is 2D, over Delta=k1-k2 (the difference of transverse momenta of partons).
!!! It is computed in the elliptic coordinates (p,nu), with foci at k1=0 and k2=0
!!!     Delta_parallel = sqrt(p^2+qT^2) cos(nu),    Delta_perp = p sin(nu),
!!! where parallel/perp is with respect to qT, and p in (0,Q), nu in (0,2pi).
!!! In these coordinates |k1|,|k2| = (sqrt(p^2+qT^2) +/- qT cos(nu))/2, and the boundary is just p=Q.
!!! The integrand is symmetric in nu, so the integral is over (0,pi) and doubled.
!!!
!!! First evaluate over nu, then over p.
!!! The integrand is peaked at small p, so p is replaced by u in (0,pi/2) (see Integrand_forU)
!!!
!!! MODE 1: adaptive Gauss-Kronrod for both integrals
!!! MODE 2: 20-point Gauss for u, and 11 equally spaced points for nu (220 calls of TMD_pair).
!!!         Typical precision is ~0.1% for bins at Q~MZ.
!!!         ATTENTION: it is not reliable at Q<50 GeV for LHC energies (3% at Q=25, 15% at Q=10),
!!!         because of oscillations of s,c,b TMDs in kT. (to be fixed)
!!!-----
function KPC_DYconv(Q2,qT_in,x1,x2,mu,proc1)
    real(dp),intent(in)::Q2,qT_in,x1,x2,mu
    integer,intent(in),dimension(1:3)::proc1
    real(dp)::KPC_DYconv

    real(dp)::tau2,qT,qT2

    real(dp)::cc,vm

    if(.not.started) error stop ErrorString('KPC_DYconv is called but TMDF_KPC is not initialized.',moduleName)

    !!!!! elementary checks
    if(x1>=1d0 .or. x2>=1d0) then
        KPC_DYconv=0d0
        return
    else if(convergenceLost) then
        !!!in the case of lost convergence we return huge number (divergent xSec)
        KPC_DYconv=1d10
        return
    end if

    if(qT_in<qTMIN) then
        qT=qTMIN
    else
        qT=qT_in
    end if

    LocalCounter=0

    qT2=qT**2
    tau2=Q2+qT2

    !!! parameters of the change of variables p=cc*sinh(vm*sin(u)).
    !!! cc is the typical position of the peak in p (it influences only the precision, not the result)
    cc=sqrt(Mwidth*(Mwidth+qT))
    vm=asinh(sqrt(Q2)/cc)

#if INTEGRATION_MODE==1
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Adaptive implementations of the integral for computing observables
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KPC_DYconv=Integrate_GK(Integrand_forU,0._dp,piHalf,toleranceINT)

#elif INTEGRATION_MODE==2
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Fixed-number of points implementations of the integral for fitting KPCs
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KPC_DYconv=Integrate_G20(Integrand_forU,0._dp,piHalf)
#endif

   if(ISNAN(KPC_DYconv) .or. abs(KPC_DYconv)>1d32) then
   write(*,*) ErrorString('DY structure function evaluated to '//numToStr(KPC_DYconv),moduleName)
   write(*,*) 'x1,x2=',x1,x2,' process=',proc1
   write(*,*) 'Q2=',Q2,'qT_in=',qT_in,'mu=',mu

   call TMDF_KPC_convergenceISlost()
   KPC_DYconv=1d10
   end if


contains

!!! The integral over p in (0,Q) is peaked at small p, and has (integrable) singularity 1/sqrt(Q2-p2) at p=Q.
!!! Both are cured by the change of variables
!!!     p=cc*sinh(vm*sin(u)),  u in (0,pi/2),  cc=sqrt(M(M+qT)),  vm=arcsinh(Q/cc)
!!! where M~1GeV is the typical width of TMD. sinh resolves the small-p region, and
!!! sin(u) removes the singularity: cos(u)/sqrt(Q2-p2) is finite at u->pi/2
function Integrand_forU(u)
    real(dp)::Integrand_forU
    real(dp),intent(in)::u

    real(dp)::p,p2,v,rootPQ !!!! convenient variables

    v=vm*sin(u)
    p=cc*sinh(v)
    p2=p**2
    rootPQ=sqrt(qT2+p2)

    Integrand_forU=vm*sqrt(cc**2+p2)*cos(u)/rootPQ/sqrt(Q2-p2)*INT_overNU(Q2,tau2,qT,qT2,x1,x2,mu,proc1,p2,rootPQ)

end function Integrand_forU

end function KPC_DYconv


!!! the integral over nu in (0,pi) at given p
!!! p2=p^2, rootPQ=sqrt(p^2+qT^2)
function INT_overNU(Q2,tau2,qT,qT2,x1,x2,mu,proc1,p2,rootPQ)
    real(dp),intent(in)::Q2,tau2,qT,qT2,x1,x2,mu,p2,rootPQ
    integer,intent(in),dimension(1:3)::proc1
    real(dp)::INT_overNU

#if INTEGRATION_MODE==1
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Adaptive/Recommended for computing observables
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !!!! the tolerance is smaller than for the outer integral,
    !!!! otherwise the error of the inner integral can spoil the convergence of the outer one.
    INT_overNU=Integrate_GK(Integrand_forNU,0._dp,pi,toleranceINT/10)

#elif INTEGRATION_MODE==2
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Recommended implementations of the integral for fitting KPCs
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !!!! the integrand depends only on cos(nu), i.e. it is periodic and symmetric.
    !!!! For such functions equally spaced points converge exponentially (better than Gauss or Simpson).
    !!!! With less than ~10 points the angular structure functions lose precision
    INT_overNU=Integrate_Periodic(Integrand_forNU,0._dp,pi,11)
#endif

contains

function Integrand_forNU(nu)
    real(dp)::Integrand_forNU
    real(dp),intent(in)::nu
    real(dp)::xi1,xi2,K1,K2,cNU,sqrtLam,qT2Sin,sA2,sAcT

    cNU=cos(nu)
    qT2Sin=qT2*(1-cNU**2)
    sqrtLam=sqrt((Q2-p2)*(Q2+qT2Sin))/tau2

    !!!! momentum fractions of TMDs
    xi1=x1/2*(1+qT*rootPQ*cNU/tau2+sqrtLam)
    xi2=x2/2*(1-qT*rootPQ*cNU/tau2+sqrtLam)
    !!!! K1 and K2 are k1^2 and k2^2. K1 and K2 are protected from being too close to zero
    K1=(rootPQ+qT*cNU)**2/4
    K2=(rootPQ-qT*cNU)**2/4

    !!! variables for the kernel, see DY_KERNEL
    !!! sA2=sin(\alpha)^2
    sA2=(rootPQ*cNU)**2/tau2+p2*(1-cNU**2)/Q2
    !!! sAcT=sin(\alpha)\cos(theta)
    sAcT=rootPQ*cNU/sqrt(tau2)

    !!!! Some times K1 and K2 became too close to zero... and turns negative
    if(K1<toleranceGEN) K1=toleranceGEN
    if(K2<toleranceGEN) K2=toleranceGEN

    !!! the common factor 1/2 is cancelled, because the integral over nu is over (0,pi) instead of (0,2pi).
    Integrand_forNU=(p2+qT2Sin)/sqrt(Q2+qT2Sin)&
        *TMD_pair(Q2,xi1,xi2,K1,K2,mu,proc1)&
        *DY_KERNEL(Q2,qT2,sA2,sAcT,proc1(3))

end function Integrand_forNU

end function INT_overNU


!!!--------------------------------------------------------------------------------------------------
!!!----------------------------------- SIDIS PART ---------------------------------------------------
!!!--------------------------------------------------------------------------------------------------

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Function that computes the integral for KPC convolution in SIDIS
!!! proc1 = (int,int,int) is the process def for TMD*TMD, and for the integral kernel
!!! Q2, qT, x1, z1, vareps and mu are the usual SIDIS variables
!!! NOTE: that Q2 is SIDIS kinematic variable, and mu is the factorization scale
!!! THIS IS A SYMMETRIC VERSION (i.e. the integrand should depend only on cos(nu))
!!!-----
!!! The integral is 2D, over Delta=k1+k2 (k1 and k2 are transverse momenta of partons, k2-k1=qT).
!!! It is computed in the elliptic coordinates (p,nu), with foci at k1=0 and k2=0 (same as for DY)
!!!     Delta_parallel = -sqrt(p^2+qT^2) cos(nu),    Delta_perp = p sin(nu),
!!! where parallel/perp is with respect to qT.
!!! In these coordinates |k1|,|k2| = (sqrt(p^2+qT^2) +/- qT cos(nu))/2.
!!! The boundary is xi=1, which gives p in (0,pMax(nu)), see Integrand_forNU. There TMDPDF vanishes.
!!! The integrand is symmetric in nu, so the integral is over (0,pi) and doubled.
!!!
!!! First evaluate over p, then over nu (because pMax depends on nu).
!!!
!!! MODE 1: adaptive Gauss-Kronrod for both integrals
!!! MODE 2: 11 equally spaced points for nu, and for p 41-point Kronrod at x1<0.1, or 20-point Gauss at x1>0.1
!!!         (451 or 220 calls of TMD_pair).
!!!         Typical precision is ~0.1%, in the worst cases ~1% at qT/Q<0.25, and ~2% at qT/Q=0.7.
!!!         At small x and low Q it is limited by oscillations of s,c,b TMDs in kT (to be fixed).
!!!         After it is fixed, check if 20-point Gauss is sufficient everywhere.
!!!-----

function KPC_SIDISconv(Q2, qT_in, x1, z1, vareps, mu, proc1)
    real(dp) :: KPC_SIDISconv
    real(dp), intent(in) :: Q2, x1, z1, mu, qT_in, vareps
    integer, intent(in), dimension(1:3) :: proc1
    real(dp) :: tau2,qT,qT2,cc,hC,hS

    if(.not.started) error stop ErrorString('KPC_SIDISconv is called but TMDF_KPC is not initialized.',moduleName)

    !!!!! elementary checks
    if(x1>=1d0 .or. z1>=1d0) then
        KPC_SIDISconv=0d0
        return
    else if(convergenceLost) then
        !!!in the case of lost convergence we return huge number (divergent xSec)
        KPC_SIDISconv=1d10
        return
    end if

    if(qT_in<qTMIN) then
        qT=qTMIN
    else
        qT=qT_in
    end if

    LocalCounter = 0

    qT2=qT**2
    tau2=Q2-qT2

    !!! parameter of the change of variables p=cc*sinh(v).
    !!! cc is the typical position of the peak in p (it influences only the precision, not the result)
    cc=sqrt(Mwidth*(Mwidth+qT))
    !!! parameters of the boundary xi=1 (see pMax in Integrand_forNU)
    hC=2/x1-1
    hS=2*sqrt(1-x1)/x1      !!! =sqrt(hC^2-1)

#if INTEGRATION_MODE==1
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Adaptive implementations of the integral for computing observables
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KPC_SIDISconv=Integrate_GK(Integrand_forNU,0._dp,pi,toleranceINT)

#elif INTEGRATION_MODE==2
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Fixed-number of points implementations of the integral for fitting KPCs
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !!!! the integrand depends only on cos(nu), i.e. it is periodic and symmetric.
    !!!! For such functions equally spaced points converge exponentially (better than Gauss or Simpson).
    !!!! With less than ~10 points the angular structure functions lose precision
    KPC_SIDISconv=Integrate_Periodic(Integrand_forNU,0._dp,pi,11)

#endif

   if(ISNAN(KPC_SIDISconv) .or. abs(KPC_SIDISconv)>1d32) then
    write(*,*) ErrorString('SIDIS structure function evaluated to '//numToStr(KPC_SIDISconv),moduleName)
    write(*,*) 'x1,z1=',x1,z1,' process=',proc1, 'eps=',vareps
    write(*,*) 'Q2=',Q2,'qT_in=',qT_in,'mu=',mu

    call TMDF_KPC_convergenceISlost()
    KPC_SIDISconv=1d10
   end if

contains

!!! The integrand over nu. The boundary xi=1 corresponds to p=pMax(nu)
!!!     sqrt(pMax^2+qT^2) = h qT cos(nu) + sqrt[(h^2-1)(tau^2+qT^2cos^2(nu))],    h=2/x1-1.
function Integrand_forNU(nu)
    real(dp)::Integrand_forNU
    real(dp),intent(in)::nu

    real(dp)::cNU,rootNU,rootMax,pMax

    cNU=cos(nu)
    rootNU=sqrt(tau2+qT2*cNU**2)
    rootMax=hC*qT*cNU+hS*rootNU
    pMax=sqrt((rootMax-qT)*(rootMax+qT))

    Integrand_forNU=INT_overP_SIDIS(Q2,tau2,qT,qT2,x1,z1,vareps,mu,proc1,cNU,rootNU,cc,asinh(pMax/cc))

end function Integrand_forNU

end function KPC_SIDISconv

!!! The integral over p in (0,pMax) at given nu
!!! cNU=cos(nu), rootNU=sqrt(tau2+qT2*cos(nu)^2)
!!! The integrand is peaked at small p, and pMax could be very large (~2Q/x). It is resolved by the change of variables
!!!     p=cc*sinh(v),  v in (0,vm),  cc=sqrt(M(M+qT)),  vm=arcsinh(pMax/cc)
!!! where M~1GeV is the typical width of TMD.
function INT_overP_SIDIS(Q2,tau2,qT,qT2,x1,z1,vareps,mu,proc1,cNU,rootNU,cc,vm)
    real(dp),intent(in)::Q2,tau2,qT,qT2,x1,z1,vareps,mu,cNU,rootNU,cc,vm
    integer,intent(in),dimension(1:3)::proc1
    real(dp)::INT_overP_SIDIS

    real(dp)::qT2Sin

    qT2Sin=qT2*(1-cNU**2)

#if INTEGRATION_MODE==1
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Adaptive/Recommended for computing observables
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !!!! the tolerance is smaller than for the outer integral,
    !!!! otherwise the error of the inner integral can spoil the convergence of the outer one.
    INT_overP_SIDIS=Integrate_GK(Integrand_forV,0._dp,vm,toleranceINT/10)

#elif INTEGRATION_MODE==2
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!!!   Recommended implementations of the integral for fitting KPCs
!!! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !!! at small x the range of p is larger (pMax~2Q/x), and TMDs oscillate in kT. It requires more points
    if(x1<0.1_dp) then
        INT_overP_SIDIS=Integrate_K41(Integrand_forV,0._dp,vm)
    else
        INT_overP_SIDIS=Integrate_G20(Integrand_forV,0._dp,vm)
    end if
#endif

contains

function Integrand_forV(v)
    real(dp)::Integrand_forV
    real(dp),intent(in)::v
    real(dp)::p2,rootPQ,rootLam,rC,xiX,K1,K2,a,sH2,sHcP

    p2=(cc*sinh(v))**2
    rootPQ=sqrt(p2+qT2)
    rC=rootPQ*cNU               !!! =(k1^2-k2^2)/qT
    rootLam=sqrt(Q2+p2)*rootNU  !!! =sqrt(lambda(k1^2,k2^2,-tau2))

    !!!! xiX=xi/x1. At the boundary xi=1 TMDPDF is zero (xi could exceed 1 due to the rounding)
    xiX=(1+(rootLam-qT*rC)/tau2)/2
    if(x1*xiX>=1._dp) then
        Integrand_forV=0._dp
        return
    end if

    !!!! K1 and K2 are k1^2 and k2^2.
    K1=(rootPQ+qT*cNU)**2/4
    K2=(rootPQ-qT*cNU)**2/4

    !!! variables for the kernel, see SIDIS_KERNEL
    a=K1/(tau2*xiX)             !!! =z1/zeta-1
    sH2=4*a*(1+a)
    sHcP=(rC+qT*(1+2*a))/sqrt(Q2)

    !!!! K1 and K2 are protected from being too close to zero
    if(K1<toleranceGEN) K1=toleranceGEN
    if(K2<toleranceGEN) K2=toleranceGEN

    !!! sqrt(cc^2+p2) is the Jacobian dp/dv, z1/(1+a)=zeta
    !!! the common factor 1/2 is cancelled, because the integral over nu is over (0,pi) instead of (0,2pi).
    Integrand_forV=sqrt(cc**2+p2)*(p2+qT2Sin)/(rootPQ*rootLam)*z1/(1+a)&
        *TMD_pair(Q2,x1*xiX,z1/(1+a),K1,K2,mu,proc1)&
        *SIDIS_KERNEL(Q2,qT,vareps,sH2,sHcP,proc1(3))

end function Integrand_forV

end function INT_overP_SIDIS


end module TMDF_KPC
