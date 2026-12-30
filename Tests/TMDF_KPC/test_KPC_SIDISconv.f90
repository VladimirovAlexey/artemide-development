!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   test_KPC_SIDISconv.f90
!
!   Benchmark / regression test for the SIDIS KPC convolution KPC_SIDISconv (TMDF_KPC).
!   KPC_SIDISconv is called directly (no TMDX_SIDIS bin integration, no prefactors, no cuts),
!   so the timing measures only the convolution and the TMD-grid lookups.
!
!   Kernels tested (f1*D1 only, no Boer-Mulders x Collins), p -> pi+:
!     2001 = F_UU,T,  2011 = F_UU,L,  2021 = F_UU^cos(phi),  2031 = F_UU^cos(2phi),
!     2041 = F_UU,T + eps F_UU,L
!   Kinematics (mu=Q):
!     (sqrt(s),Q,x) : 10 points, HERMES-like (7.26 GeV), COMPASS-like (17.3 GeV), EIC-like (140 GeV),
!                     see S_LIST, Q_LIST, X_LIST
!     z             : 0.3, 0.6
!     qT/Q          : 0.05, 0.25, 0.7  (0.05, 0.15, 0.25 for the points with x<=0.01), see QTFRAC_LIST
!     Total: 60 kinematic points x 5 kernels = 300 values
!   x1=x(1-qT^2/Q^2), z1=z as in ComputeX1Z1qT (aTMDe_ptSpec) for massless hadrons
!   eps=(1-y)/(1-y+y^2/2), y=Q^2/(x s)
!   NOTE: the convolution integral reaches zeta << z, and the minimal zeta decreases with x and with increase of qT/Q.
!         The FF sets start at zeta=0.001 (artemide stops below it), so the points are selected such that zeta>0.001.
!         It is checked before the computation (see ZETA_MIN).
!
!   NP parameters: ART25-like set for TMDR, uTMDPDF and uTMDFF (see NP_TMDR, NP_uTMDPDF, NP_uTMDFF below).
!
!   INI file Tests/TMDF_KPC/test_KPC_SIDIS.atmde must have:
!     *1  *C         : at least 1 uFF set (pi+ is the first one)
!     *4  *p1 = T, *F *p1 = T    (uTMDPDF is initialized, and its kT-grid is prepared)
!     *5  *p1 = T, *F *p1 = T    (uTMDFF  is initialized, and its kT-grid is prepared)
!     *4,*5 *C *p1 = 12          (length of lambdaNP)
!     *15 *p1     = T            (TMDF_KPC is initialized)
!
!   Modes:
!     - if the reference file does not exist, it is created from the current run;
!     - otherwise the current run is compared with the reference;
!     - command-line argument "ref" forces overwriting the reference.
!   The reference is valid only for the model, NP parameters and INI file it was computed with.
!   After changing them, regenerate it with INTEGRATION_MODE=1 (adaptive) in src/TMDF_KPC.f90,
!   and then compare the other integration modes with it.
!
!   Compile and run from the artemide root directory:
!     make program TARGET=Tests/TMDF_KPC/test_KPC_SIDISconv.f90
!     ./a.out          (compare with reference)
!     ./a.out ref      (overwrite reference)
!
!   Results are written to Tests/TMDF_KPC/test_KPC_SIDISconv.out
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
program test_KPC_SIDISconv
use aTMDe_Numerics
use aTMDe_control
use TMDF_KPC
implicit none

character(*), parameter :: inifile = 'test_KPC_SIDIS.atmde'
character(*), parameter :: prefix  = 'Tests/TMDF_KPC/'
character(*), parameter :: reffile = 'Tests/TMDF_KPC/test_KPC_SIDISconv_ref.dat'
character(*), parameter :: outfile = 'Tests/TMDF_KPC/test_KPC_SIDISconv.out'

!---- NP parameters (ART25-like models of TMDR, uTMDPDF, uTMDFF; must be updated if src/Model changes) ----
real(dp), parameter :: NP_TMDR(4) = [ &
    1.2_dp, 0.0774868_dp, 0.0282233_dp, 0.236881_dp ]
real(dp), parameter :: NP_uTMDPDF(12) = [ &
    0.655258_dp, 0.330587_dp, 0.614791_dp,  5.53932_dp, &
    44.5678_dp,  0.83603_dp,  0.0383789_dp, 7.37422_dp, &
    0.0_dp,      1.0_dp,      0.0_dp,       0.04_dp     ]
real(dp), parameter :: NP_uTMDFF(12) = [ &
    0.0_dp,      0.1998_dp,   0.0_dp,       0.0_dp,     &
    0.0_dp,      0.0906_dp,   0.1999_dp,    0.0_dp,     &
    0.0_dp,      0.0_dp,      0.0_dp,       0.0_dp      ]

!---- Kinematics ----
integer,  parameter :: H1 = 1, H2 = 1           ! p -> pi+

!---- list of points (sqrt(s),Q,x). All have y<1 ----
integer,  parameter :: NQ = 10
real(dp), parameter :: S_LIST(NQ) = [7.26_dp, 7.26_dp, 17.3_dp, 17.3_dp, 17.3_dp, 17.3_dp, &
                                     140._dp, 140._dp, 140._dp, 140._dp]
real(dp), parameter :: Q_LIST(NQ) = [1.5_dp,  2.5_dp,  1.5_dp,  3._dp,   3._dp,   5._dp,   &
                                     5._dp,   10._dp,  30._dp,  50._dp ]
real(dp), parameter :: X_LIST(NQ) = [0.05_dp, 0.2_dp,  0.01_dp, 0.05_dp, 0.5_dp,  0.2_dp,  &
                                     0.007_dp,0.05_dp, 0.1_dp,  0.4_dp ]

integer,  parameter :: NZ = 2
real(dp), parameter :: Z_LIST(NZ) = [0.3_dp, 0.6_dp]

integer,  parameter :: NF = 3
!---- values of qT/Q for each point (sqrt(s),Q,x). At small x qT/Q is smaller to have zeta>ZETA_MIN ----
real(dp), parameter :: QTFRAC_LIST(NF,NQ) = reshape([ &
    0.05_dp, 0.25_dp, 0.7_dp,   0.05_dp, 0.25_dp, 0.7_dp,   0.05_dp, 0.15_dp, 0.25_dp, &
    0.05_dp, 0.25_dp, 0.7_dp,   0.05_dp, 0.25_dp, 0.7_dp,   0.05_dp, 0.25_dp, 0.7_dp,  &
    0.05_dp, 0.15_dp, 0.25_dp,  0.05_dp, 0.25_dp, 0.7_dp,   0.05_dp, 0.25_dp, 0.7_dp,  &
    0.05_dp, 0.25_dp, 0.7_dp ], [NF,NQ])

!---- the minimal zeta in the FF sets and in the grids of uTMDFF (*5 *E *p2, *5 *F *p4 in the INI file) ----
real(dp), parameter :: ZETA_MIN = 0.001_dp

integer,  parameter :: NK = 5
integer,  parameter :: KERNEL_LIST(NK) = [2001, 2011, 2021, 2031, 2041]
character(len=8), parameter :: KERNEL_NAME(NK) = &
    [character(len=8) :: 'UU,T', 'UU,L', 'cos(phi)', 'cos(2ph)', 'T+eps*L']

integer,  parameter :: NPT  = NQ*NZ*NF          ! 60 kinematic points
integer,  parameter :: NTOT = NPT*NK            ! 300 values

!---- number of repetitions of the full loop (for stable timing) ----
integer,  parameter :: NREP = 3

!---- threshold to list individual deviations (relative to Fmax, the largest |F| at the same point) ----
real(dp), parameter :: TOL_LIST = 1.e-3_dp
!---- below this fraction of Fmax the plain relative difference is not meaningful ----
real(dp), parameter :: SMALL_FRAC = 1.e-3_dp

real(dp) :: sv(NPT), Qv(NPT), xv(NPT), zv(NPT), qTv(NPT), epsv(NPT)
real(dp) :: val(NPT,NK), ref(NPT,NK)
real(dp) :: rdRel(NPT,NK), rdF(NPT,NK)
real(dp) :: t_grid, t_conv, t_tmp
real(dp) :: x1, y
integer  :: iQ, iz, iF, ik, ip, irep
integer  :: fu_out
logical  :: iniExists, refExists, forceRef, doCompare
character(len=32) :: arg

!---- command-line ----
forceRef = .false.
if(command_argument_count() >= 1) then
    call get_command_argument(1, arg)
    if(trim(arg) == 'ref') then
        forceRef = .true.
    else
        error stop 'test_KPC_SIDISconv: unknown argument. The only possible argument is "ref".'
    end if
end if

!---- Initialize ----
inquire(file=prefix//inifile, exist=iniExists)
if(.not. iniExists) error stop 'test_KPC_SIDISconv: INI file Tests/TMDF_KPC/test_KPC_SIDIS.atmde is not found.'

call artemide_Initialize(inifile, prefix=prefix)

if(.not. TMDF_KPC_IsInitialized()) then
    error stop 'test_KPC_SIDISconv: TMDF_KPC not initialized. Check INI file (need *15 *p1 = T).'
end if

!---- setting NP parameters (this also builds the TMD grids) ----
call Clock(t_tmp)
call artemide_SetNPparameters_TMDR(NP_TMDR)
call artemide_SetNPparameters_uTMDPDF(NP_uTMDPDF)
call artemide_SetNPparameters_uTMDFF(NP_uTMDFF)
call Clock(t_grid)
t_grid = t_grid - t_tmp

!---- kinematic points ----
ip = 0
do iQ = 1, NQ
    y = Q_LIST(iQ)**2/(X_LIST(iQ)*S_LIST(iQ)**2)
    if(y >= 1._dp) error stop 'test_KPC_SIDISconv: point with y>=1 in the list.'
    do iz = 1, NZ
        do iF = 1, NF
            ip = ip + 1
            sv(ip)   = S_LIST(iQ)
            Qv(ip)   = Q_LIST(iQ)
            xv(ip)   = X_LIST(iQ)
            zv(ip)   = Z_LIST(iz)
            qTv(ip)  = QTFRAC_LIST(iF,iQ)*Q_LIST(iQ)
            epsv(ip) = (1._dp-y)/(1._dp-y+0.5_dp*y**2)
            if(MinZeta(xv(ip), zv(ip), QTFRAC_LIST(iF,iQ)) <= ZETA_MIN) then
                error stop 'test_KPC_SIDISconv: the point with zeta<ZETA_MIN in the list.'
            end if
        end do
    end do
end do

!---- main loop (repeated NREP times for timing; values are taken from the last pass) ----
call TMDF_KPC_ResetCounters()
call Clock(t_tmp)
do irep = 1, NREP
    do ip = 1, NPT
        x1 = xv(ip)*(1._dp-(qTv(ip)/Qv(ip))**2)
        do ik = 1, NK
            val(ip,ik) = KPC_SIDISconv(Qv(ip)**2, qTv(ip), x1, zv(ip), epsv(ip), Qv(ip), [H1, H2, KERNEL_LIST(ik)])
        end do
    end do
end do
call Clock(t_conv)
t_conv = (t_conv - t_tmp)/real(NREP,dp)

!---- reference handling ----
inquire(file=reffile, exist=refExists)
doCompare = refExists .and. (.not. forceRef)

if(TMDF_KPC_IsconvergenceLost()) then
    write(*,'(A)') 'WARNING: TMDF_KPC reports lost convergence during the run.'
    if(.not. doCompare) error stop 'test_KPC_SIDISconv: convergence is lost, the reference is not written.'
end if

if(doCompare) then
    call ReadReference()
else
    call WriteReference()
end if

!---- output ----
open(newunit=fu_out, file=outfile, status='replace', action='write')
call PrintHeader()

if(doCompare) then
    call ComputeDeviations()
    call PrintComparison()
else
    call PrintValues()
end if

call PrintTiming()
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

!!! the minimal value of zeta in the convolution integral at given x, z, and f=qT/Q (massless hadrons)
!!! it is reached at the point of the boundary xi=1 with the largest |k1|
function MinZeta(x, z, f)
    real(dp), intent(in) :: x, z, f
    real(dp) :: MinZeta, x1loc, k1max
    x1loc   = x*(1._dp-f**2)
    k1max   = (f + sqrt(1._dp-x1loc))/x1loc      !!! |k1|/Q
    MinZeta = z/(1._dp + x*k1max**2)
end function MinZeta

subroutine OutLine(str)
    character(len=*), intent(in) :: str
    write(*,'(A)') str
    write(fu_out,'(A)') str
end subroutine OutLine

!!! reference file: one line per (point,kernel), full precision
subroutine WriteReference()
    integer :: fu
    open(newunit=fu, file=reffile, status='replace', action='write')
    write(fu,'(A)') '# Reference values for test_KPC_SIDISconv'
    write(fu,'(A)') '# ip  kernel   sqrt(s)   Q   x   z   qT   KPC_SIDISconv'
    do ip = 1, NPT
        do ik = 1, NK
            write(fu,'(I4,1X,I4,5(1X,ES24.16),1X,ES24.16)') &
                ip, KERNEL_LIST(ik), sv(ip), Qv(ip), xv(ip), zv(ip), qTv(ip), val(ip,ik)
        end do
    end do
    close(fu)
    write(*,'(A)') 'Reference written to '//reffile
end subroutine WriteReference

!!! reads the reference and checks that the kinematics coincide
subroutine ReadReference()
    integer :: fu, nread, ip_r, k_r, ios
    real(dp) :: s_r, Q_r, x_r, z_r, qT_r, v_r
    character(len=300) :: line

    open(newunit=fu, file=reffile, status='old', action='read')
    nread = 0
    do
        read(fu,'(A)', iostat=ios) line
        if(ios /= 0) exit
        if(len_trim(line) == 0) cycle
        if(line(1:1) == '#') cycle
        read(line,*) ip_r, k_r, s_r, Q_r, x_r, z_r, qT_r, v_r
        nread = nread + 1
        if(nread > NTOT) exit

        if(ip_r < 1 .or. ip_r > NPT) error stop 'test_KPC_SIDISconv: reference point index out of range.'
        ik = findloc(KERNEL_LIST, k_r, dim=1)
        if(ik == 0) error stop 'test_KPC_SIDISconv: reference contains unknown kernel.'
        if(abs(s_r-sv(ip_r)) > 1.e-10_dp*sv(ip_r) .or. abs(Q_r-Qv(ip_r)) > 1.e-10_dp*Qv(ip_r) &
           .or. abs(x_r-xv(ip_r)) > 1.e-10_dp*xv(ip_r) .or. abs(z_r-zv(ip_r)) > 1.e-10_dp*zv(ip_r) &
           .or. abs(qT_r-qTv(ip_r)) > 1.e-10_dp*qTv(ip_r)) then
            error stop 'test_KPC_SIDISconv: reference kinematics differ from the test. Regenerate with "ref".'
        end if
        ref(ip_r,ik) = v_r
    end do
    close(fu)

    if(nread /= NTOT) error stop 'test_KPC_SIDISconv: wrong number of lines in the reference file. Regenerate with "ref".'
end subroutine ReadReference

!!! rdRel = |val-ref|/|ref|   (only meaningful when |ref| is not tiny w.r.t. Fmax)
!!! rdF   = |val-ref|/Fmax, Fmax=max|ref| over all kernels at the same kinematic point (always meaningful)
!!!         F_UU,T is not used for normalization, because it changes sign at large qT/Q and can be accidentally small
subroutine ComputeDeviations()
    real(dp) :: Fmax
    do ip = 1, NPT
        Fmax = max(maxval(abs(ref(ip,:))), tiny(1._dp))
        do ik = 1, NK
            rdF(ip,ik) = abs(val(ip,ik)-ref(ip,ik))/Fmax
            if(abs(ref(ip,ik)) > SMALL_FRAC*Fmax) then
                rdRel(ip,ik) = abs(val(ip,ik)-ref(ip,ik))/abs(ref(ip,ik))
            else
                rdRel(ip,ik) = -1._dp   !!! marker: not meaningful
            end if
        end do
    end do
end subroutine ComputeDeviations

!!! median of the array (insertion sort of a local copy; arrays here are short)
function Median(a)
    real(dp), intent(in) :: a(:)
    real(dp) :: Median, b(size(a)), t
    integer  :: i, j, n
    n = size(a)
    if(n == 0) error stop 'test_KPC_SIDISconv: median of an empty array.'
    b = a
    do i = 2, n
        t = b(i)
        j = i-1
        do while(j >= 1)
            if(b(j) <= t) exit
            b(j+1) = b(j)
            j = j-1
        end do
        b(j+1) = t
    end do
    Median = 0.5_dp*(b((n+1)/2) + b(n/2+1))
end function Median

subroutine PrintHeader()
    character(len=200) :: ln
    call OutLine(repeat('=',100))
    call OutLine('  test_KPC_SIDISconv: direct benchmark of KPC_SIDISconv (TMDF_KPC), f1*D1 kernels')
    call OutLine('  p -> pi+  mu=Q   NP: ART25-like')
    write(ln,'(2X,"points: ",I0," kinematic x ",I0," kernels = ",I0," values;  repetitions: ",I0)') &
        NPT, NK, NTOT, NREP
    call OutLine(trim(ln))
    if(doCompare) then
        call OutLine('  MODE: comparison with reference '//reffile)
    else
        call OutLine('  MODE: reference written to '//reffile)
    end if
    call OutLine(repeat('=',100))
end subroutine PrintHeader

subroutine PrintValues()
    character(len=300) :: ln
    call OutLine('')
    write(ln,'(2X,A7,1X,A7,1X,A6,1X,A5,1X,A7,5(1X,A13))') 'sqrt(s)', 'Q', 'x', 'z', 'qT', (KERNEL_NAME(ik), ik=1,NK)
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',110))
    do ip = 1, NPT
        write(ln,'(2X,F7.2,1X,F7.3,1X,F6.3,1X,F5.2,1X,F7.3,5(1X,ES13.5))') &
            sv(ip), Qv(ip), xv(ip), zv(ip), qTv(ip), (val(ip,ik), ik=1,NK)
        call OutLine(trim(ln))
    end do
end subroutine PrintValues

subroutine PrintComparison()
    character(len=300) :: ln
    real(dp) :: maxF_k, maxRel, maxF(NF)
    integer :: nList

    !---- list of individual deviations above TOL_LIST ----
    call OutLine('')
    write(ln,'(2X,"Deviations with rdF > ",ES8.1,"  (rdF=|new-ref|/Fmax, Fmax=max|ref| over kernels, rdRel=|new-ref|/|ref|)")') &
        TOL_LIST
    call OutLine(trim(ln))
    write(ln,'(2X,A7,1X,A7,1X,A6,1X,A5,1X,A7,1X,A8,3(1X,A15),2(1X,A10))') &
        'sqrt(s)','Q','x','z','qT','kernel','ref','new','new-ref','rdF','rdRel'
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',110))
    nList = 0
    do ip = 1, NPT
        do ik = 1, NK
            if(rdF(ip,ik) > TOL_LIST) then
                nList = nList + 1
                if(rdRel(ip,ik) >= 0._dp) then
                    write(ln,'(2X,F7.2,1X,F7.3,1X,F6.3,1X,F5.2,1X,F7.3,1X,A8,3(1X,ES15.7),2(1X,ES10.3))') &
                        sv(ip), Qv(ip), xv(ip), zv(ip), qTv(ip), KERNEL_NAME(ik), ref(ip,ik), val(ip,ik), &
                        val(ip,ik)-ref(ip,ik), rdF(ip,ik), rdRel(ip,ik)
                else
                    write(ln,'(2X,F7.2,1X,F7.3,1X,F6.3,1X,F5.2,1X,F7.3,1X,A8,3(1X,ES15.7),1X,ES10.3,1X,A10)') &
                        sv(ip), Qv(ip), xv(ip), zv(ip), qTv(ip), KERNEL_NAME(ik), ref(ip,ik), val(ip,ik), &
                        val(ip,ik)-ref(ip,ik), rdF(ip,ik), '     (n/a)'
                end if
                call OutLine(trim(ln))
            end if
        end do
    end do
    if(nList == 0) call OutLine('  none')

    !---- summary per kernel ----
    call OutLine('')
    call OutLine('  Summary per kernel:')
    write(ln,'(2X,A8,3(1X,A14))') 'kernel', 'max rdF', 'median rdF', 'max rdRel'
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',55))
    do ik = 1, NK
        maxF_k   = maxval(rdF(:,ik))
        maxRel = maxval(rdRel(:,ik))
        if(maxRel >= 0._dp) then
            write(ln,'(2X,A8,3(1X,ES14.4))') KERNEL_NAME(ik), maxF_k, Median(rdF(:,ik)), maxRel
        else
            write(ln,'(2X,A8,2(1X,ES14.4),1X,A14)') KERNEL_NAME(ik), maxF_k, Median(rdF(:,ik)), '(n/a)'
        end if
        call OutLine(trim(ln))
    end do

    !---- summary per (sqrt(s),Q,x) and qT/Q ----
    call OutLine('')
    call OutLine('  max rdF (over kernels and z) at given (sqrt(s),Q,x) and qT/Q:')
    write(ln,'(2X,A7,1X,A7,1X,A6,3(2X,A5,1X,A10))') 'sqrt(s)', 'Q', 'x', ('qT/Q', 'max rdF', iF=1,NF)
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',80))
    do iQ = 1, NQ
        !!! points are ordered as (iF,iz,iQ), with iF being the fastest
        do iF = 1, NF
            ip = (iQ-1)*NZ*NF + iF
            maxF(iF) = maxval(rdF(ip:ip+(NZ-1)*NF:NF,:))
        end do
        write(ln,'(2X,F7.2,1X,F7.3,1X,F6.3,3(2X,F5.2,1X,ES10.3))') &
            S_LIST(iQ), Q_LIST(iQ), X_LIST(iQ), (QTFRAC_LIST(iF,iQ), maxF(iF), iF=1,NF)
        call OutLine(trim(ln))
    end do
    call OutLine('')
    write(ln,'(2X,"Overall max rdF   = ",ES10.3)') maxval(rdF)
    call OutLine(trim(ln))
    write(ln,'(2X,"Overall max rdRel = ",ES10.3,"   (points with |ref| < ",ES8.1,"*Fmax excluded)")') &
        maxval(rdRel), SMALL_FRAC
    call OutLine(trim(ln))
end subroutine PrintComparison

subroutine PrintTiming()
    character(len=200) :: ln
    call OutLine('')
    call OutLine(repeat('=',100))
    write(ln,'(2X,"Time of SetNPparameters (grid preparation) : ",F10.4," s")') t_grid
    call OutLine(trim(ln))
    write(ln,'(2X,"Time of all ",I0," KPC_SIDISconv calls (avg. of ",I0," passes): ",F10.4," s")') NTOT, NREP, t_conv
    call OutLine(trim(ln))
    write(ln,'(2X,"Time per KPC_SIDISconv call                 : ",F10.4," ms")') 1000._dp*t_conv/real(NTOT,dp)
    call OutLine(trim(ln))
    call OutLine(repeat('=',100))
end subroutine PrintTiming

end program test_KPC_SIDISconv
