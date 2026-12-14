!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   diag_KPC_E288.f90
!
!   Diagnostic of the KPC convolution at E288-like kinematics (sqrt(s)=39 GeV, large x),
!   where test_KPC_xSec_DY shows KPC values far below LP and a negative bin.
!
!   For each point (Q,qT,y) it computes the Sigma_U convolution for pp->gamma* (kernel 1):
!     [K]  KPC_DYconv as implemented (INTEGRATION_MODE of TMDF_KPC, kT-grid TMDs)
!     [G]  independent high-precision integral (nested adaptive GK in alpha and theta,
!          no omega-mapping), with kT-grid TMDs            uTMDPDF_inKT(x,kT,mu,h)
!     [D]  the same integral with direct TMDs (Levin transform at each point, no grid)
!                                                           uTMDPDF_inKT(x,kT,mu,mu^2,h)
!   Interpretation:
!     K vs G  -> error of the integration rule of KPC_DYconv
!     G vs D  -> error of the kT-grid
!     D       -> the "true" KPC value for the given TMDs
!
!   Part 2: table of u and ubar TMDs in kT-space at mu=15 GeV, grid vs direct, at large x.
!
!   Integral (same normalization as KPC_DYconv):
!     I = int_0^{pi/2} dalpha sin(alpha) int_0^pi dtheta  sum_q e_q^2 f_q(xi1,k1) f_qbar(xi2,k2)
!     S = sqrt(qT^2/tau^2) sin(alpha) cos(theta),  Lam = (1-qT^2/tau^2) cos^2(alpha)
!     k1^2 = tau^2/4((1+S)^2-Lam),  k2^2 = tau^2/4((1-S)^2-Lam)
!     xi1 = x1/2 (1+S+sqrt(Lam)),   xi2 = x2/2 (1-S+sqrt(Lam))
!
!   Points: Q = 11.5, 13, 15 GeV;  qT = 0.2, 1.0, 1.8 GeV;  y = 0, 0.3, 0.6 (xF ~ 0, 0.24, 0.49)
!
!   INI file: Tests/TMDF_KPC/test_KPC.atmde (kT-grid on, TMDF_KPC on).
!
!   Compile and run from the artemide root directory:
!     make program TARGET=Tests/TMDF_KPC/diag_KPC_E288.f90
!     ./a.out
!   Results are written to Tests/TMDF_KPC/diag_KPC_E288.out
!   NOTE: column [D] uses direct Levin transforms and is slow (expect minutes).
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
program diag_KPC_E288
use aTMDe_Numerics
use aTMDe_Integration
use aTMDe_control
use uTMDPDF
use TMDF_KPC
implicit none

character(*), parameter :: inifile = 'test_KPC.atmde'
character(*), parameter :: prefix  = 'Tests/TMDF_KPC/'
character(*), parameter :: outfile = 'Tests/TMDF_KPC/diag_KPC_E288.out'

!---- NP parameters (uTMDPDF SV19 replica 0; same as Tests/TMDX_DY) ----
real(dp), parameter :: NP(12) = [ &
    0.874245_dp, 0.913883_dp, 0.991563_dp, 6.05412_dp,  &
    0.353908_dp, 46.6064_dp,  0.115161_dp, 1.53235_dp,  &
    1.31966_dp,  0.434833_dp, 0.0_dp,      0.0_dp       ]

real(dp), parameter :: s_val = 39._dp**2
integer,  parameter :: H1 = 1, H2 = 1

integer,  parameter :: NQ = 3, NQT = 3, NY = 3
real(dp), parameter :: Q_LIST(NQ)   = [11.5_dp, 13._dp, 15._dp]
real(dp), parameter :: QT_LIST(NQT) = [0.2_dp, 1.0_dp, 1.8_dp]
real(dp), parameter :: Y_LIST(NY)   = [0._dp, 0.3_dp, 0.6_dp]

!---- tolerances of the independent integration ----
real(dp), parameter :: TOL_GRID   = 1.e-7_dp
real(dp), parameter :: TOL_DIRECT = 1.e-4_dp
!---- the same protection as in KPC_DYconv (toleranceGEN of the INI file) ----
real(dp), parameter :: KMIN2 = 1.e-6_dp

!---- quark charges e_q^2 for |q|=1..5 (d,u,s,c,b) ----
real(dp), parameter :: E2(5) = [1._dp/9, 4._dp/9, 1._dp/9, 4._dp/9, 1._dp/9]

!---- part 2: TMD table ----
real(dp), parameter :: MU_TAB = 15._dp
integer,  parameter :: NXT = 6, NKT = 7
real(dp), parameter :: X_TAB(NXT)  = [0.3_dp, 0.5_dp, 0.6_dp, 0.7_dp, 0.8_dp, 0.9_dp]
real(dp), parameter :: KT_TAB(NKT) = [0.05_dp, 0.3_dp, 1._dp, 2._dp, 3._dp, 5._dp, 7._dp]

!---- state shared by the nested integrands ----
real(dp) :: cTau2, cDeltaT, cX1, cX2, cMu, cSA, cLam
logical  :: cUseGrid
integer  :: nEval

real(dp) :: Q, qT, y, tau, x1, x2, vK, vG, vD, tK, tG, tD, t0, t1
integer  :: iQ, iqt, iy, ix, ik, fu_out, nG, nD
real(dp) :: Fg(-5:5), Fd(-5:5)
character(len=300) :: ln

call artemide_Initialize(inifile, prefix=prefix)
if(.not. TMDF_KPC_IsInitialized()) &
    error stop 'diag_KPC_E288: TMDF_KPC not initialized. Check INI file (need *15 *p1 = T).'
call artemide_SetNPparameters_uTMDPDF(NP)

open(newunit=fu_out, file=outfile, status='replace', action='write')

call OutLine(repeat('=',150))
call OutLine('  diag_KPC_E288: Sigma_U KPC convolution (kernel 1, pp->gamma*) at sqrt(s)=39 GeV')
call OutLine('  [K] KPC_DYconv as implemented   [G] high-precision integral, grid TMDs   '// &
             '[D] high-precision integral, direct TMDs')
write(ln,'(2X,"tolerances: G ",ES8.1,"   D ",ES8.1)') TOL_GRID, TOL_DIRECT
call OutLine(trim(ln))
call OutLine(repeat('=',150))
write(ln,'(2X,A6,1X,A5,1X,A5,1X,A6,1X,A6,3(1X,A14),3(1X,A10),2(1X,A7),3(1X,A8))') &
    'Q','qT','y','x1','x2','[K]','[G]','[D]','(K-G)/G','(G-D)/D','(K-D)/D','nEv G','nEv D','t K[s]','t G[s]','t D[s]'
call OutLine(trim(ln))
call OutLine('  '//repeat('-',146))

do iQ = 1, NQ
do iqt = 1, NQT
do iy = 1, NY
    Q  = Q_LIST(iQ)
    qT = QT_LIST(iqt)
    y  = Y_LIST(iy)
    tau = sqrt((Q**2+qT**2)/s_val)
    x1  = tau*exp( y)
    x2  = tau*exp(-y)

    call Clock(t0)
    vK = KPC_DYconv(Q**2, qT, x1, x2, Q, [H1, H2, 1])
    call Clock(t1);  tK = t1-t0

    call Clock(t0)
    vG = Convolution(Q, qT, x1, x2, .true., TOL_GRID, nG)
    call Clock(t1);  tG = t1-t0

    call Clock(t0)
    vD = Convolution(Q, qT, x1, x2, .false., TOL_DIRECT, nD)
    call Clock(t1);  tD = t1-t0

    write(ln,'(2X,F6.2,1X,F5.2,1X,F5.2,1X,F6.4,1X,F6.4,3(1X,ES14.6),3(1X,ES10.2),2(1X,I7),3(1X,F8.3))') &
        Q, qT, y, x1, x2, vK, vG, vD, RelDiff(vK,vG), RelDiff(vG,vD), RelDiff(vK,vD), nG, nD, tK, tG, tD
    call OutLine(trim(ln))
end do
end do
end do

!---- Part 2: TMD table ----
call OutLine('')
call OutLine(repeat('=',150))
write(ln,'(2X,"Part 2: x*f(x,kT) in kT-space at mu=zeta^(1/2)=",F6.2," GeV, hadron 1: grid vs direct")') MU_TAB
call OutLine(trim(ln))
call OutLine(repeat('=',150))
write(ln,'(2X,A5,1X,A6,4(1X,A14),2(1X,A10))') 'x','kT','u grid','u direct','ubar grid','ubar direct','rd u','rd ubar'
call OutLine(trim(ln))
call OutLine('  '//repeat('-',100))
do ix = 1, NXT
    do ik = 1, NKT
        Fg = uTMDPDF_inKT(X_TAB(ix), KT_TAB(ik), MU_TAB, H1)
        Fd = uTMDPDF_inKT(X_TAB(ix), KT_TAB(ik), MU_TAB, MU_TAB**2, H1)
        write(ln,'(2X,F5.2,1X,F6.2,4(1X,ES14.6),2(1X,ES10.2))') X_TAB(ix), KT_TAB(ik), &
            X_TAB(ix)*Fg(2), X_TAB(ix)*Fd(2), X_TAB(ix)*Fg(-2), X_TAB(ix)*Fd(-2), &
            RelDiff(Fg(2),Fd(2)), RelDiff(Fg(-2),Fd(-2))
        call OutLine(trim(ln))
    end do
    call OutLine('')
end do

close(fu_out)

!=======================================================================
contains
!=======================================================================

!!! wall-clock time in seconds
subroutine Clock(t)
    real(dp), intent(out) :: t
    integer(8) :: cnt, rate
    call system_clock(cnt, rate)
    t = real(cnt,dp)/real(max(rate,1_8),dp)
end subroutine Clock

subroutine OutLine(str)
    character(len=*), intent(in) :: str
    write(*,'(A)') str
    write(fu_out,'(A)') str
end subroutine OutLine

pure function RelDiff(a, b)
    real(dp), intent(in) :: a, b
    real(dp) :: RelDiff
    RelDiff = (a-b)/max(abs(b), tiny(1._dp))
end function RelDiff

!!! independent evaluation of the KPC convolution (kernel 1)
function Convolution(Qv, qTv, x1v, x2v, useGrid, tol, nEv)
    real(dp), intent(in) :: Qv, qTv, x1v, x2v, tol
    logical,  intent(in) :: useGrid
    integer,  intent(out) :: nEv
    real(dp) :: Convolution

    cTau2    = Qv**2 + qTv**2
    cDeltaT  = qTv**2/cTau2
    cX1      = x1v
    cX2      = x2v
    cMu      = Qv
    cUseGrid = useGrid
    nEval    = 0

    Convolution = Integrate_GK(IntegrandAlpha, 0._dp, piHalf, tol)
    nEv = nEval
end function Convolution

!!! outer integrand: sin(alpha) * int_0^pi dtheta (...)
function IntegrandAlpha(alpha)
    real(dp), intent(in) :: alpha
    real(dp) :: IntegrandAlpha
    real(dp) :: tol

    cSA  = sin(alpha)
    cLam = (1._dp-cDeltaT)*cos(alpha)**2
    if(cUseGrid) then
        tol = TOL_GRID
    else
        tol = TOL_DIRECT
    end if
    IntegrandAlpha = cSA*Integrate_GK(IntegrandTheta, 0._dp, pi, tol)
end function IntegrandAlpha

!!! inner integrand: TMD pair at given (alpha, theta)
function IntegrandTheta(theta)
    real(dp), intent(in) :: theta
    real(dp) :: IntegrandTheta
    real(dp) :: S, xi1, xi2, k1, k2, sqLam
    real(dp) :: FA(-5:5), FB(-5:5)
    integer :: f

    sqLam = sqrt(cLam)
    S   = sqrt(cDeltaT)*cSA*cos(theta)
    xi1 = cX1/2*(1+S+sqLam)
    xi2 = cX2/2*(1-S+sqLam)
    k1  = cTau2/4*((1+S)**2-cLam)
    k2  = cTau2/4*((1-S)**2-cLam)
    if(k1 < KMIN2) k1 = KMIN2
    if(k2 < KMIN2) k2 = KMIN2

    nEval = nEval + 1

    if(cUseGrid) then
        FA = uTMDPDF_inKT(xi1, sqrt(k1), cMu, H1)
        FB = uTMDPDF_inKT(xi2, sqrt(k2), cMu, -H2)
    else
        FA = uTMDPDF_inKT(xi1, sqrt(k1), cMu, cMu**2, H1)
        FB = uTMDPDF_inKT(xi2, sqrt(k2), cMu, cMu**2, -H2)
    end if

    IntegrandTheta = 0._dp
    do f = 1, 5
        IntegrandTheta = IntegrandTheta + E2(f)*(FA(f)*FB(f) + FA(-f)*FB(-f))
    end do
end function IntegrandTheta

end program diag_KPC_E288
