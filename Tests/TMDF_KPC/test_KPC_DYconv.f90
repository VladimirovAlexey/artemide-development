!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   test_KPC_DYconv.f90
!
!   Benchmark / regression test for the DY KPC convolution KPC_DYconv (TMDF_KPC).
!   KPC_DYconv is called directly (no TMDX_DY bin integration, no prefactors, no cuts),
!   so the timing measures only the convolution and the TMD-grid lookups.
!
!   Kernels tested (f1*f1 only, no Boer-Mulders):
!     3  = Sigma_U (EW Z+gamma),  20 = A0,  21 = A1,  22 = A2,  23 = A3,  24 = A4
!   Kinematics (sqrt(s)=13 TeV, hadrons p+p, mu=Q):
!     Q    : 10, 25, 50, 91.1876, 150 GeV       (Q < QMAX=200 of the kT-grid)
!     y    : 0.0, 1.2, 2.5
!     qT/Q : 0.02, 0.1, 0.3
!     Total: 45 kinematic points x 6 kernels = 270 values
!   x1,x2 as in TMDX_DY_point: x1,2 = sqrt((Q^2+qT^2)/s) exp(+-y)
!
!   NP parameters: ART25-like set for TMDR and uTMDPDF (see NP_TMDR, NP_uTMDPDF below).
!
!   INI file Tests/TMDF_KPC/test_KPC.atmde must have:
!     *4  *F  *p1 = T    (uTMDPDF kT-grid is prepared; the grid path is what we benchmark)
!     *15 *p1     = T    (TMDF_KPC is initialized)
!
!   Modes:
!     - if the reference file does not exist, it is created from the current run;
!     - otherwise the current run is compared with the reference;
!     - command-line argument "ref" forces overwriting the reference.
!   The reference is valid only for the model and NP parameters it was computed with.
!   After changing them, regenerate it with INTEGRATION_MODE=1 (adaptive) in src/TMDF_KPC.f90,
!   and then compare the other integration modes with it.
!
!   Compile and run from the artemide root directory:
!     make program TARGET=Tests/TMDF_KPC/test_KPC_DYconv.f90
!     ./a.out          (compare with reference)
!     ./a.out ref      (overwrite reference)
!
!   Results are written to Tests/TMDF_KPC/test_KPC_DYconv.out
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
program test_KPC_DYconv
use aTMDe_Numerics
use aTMDe_control
use TMDF_KPC
implicit none

character(*), parameter :: inifile = 'test_KPC.atmde'
character(*), parameter :: prefix  = 'Tests/TMDF_KPC/'
character(*), parameter :: reffile = 'Tests/TMDF_KPC/test_KPC_DYconv_ref.dat'
character(*), parameter :: outfile = 'Tests/TMDF_KPC/test_KPC_DYconv.out'

!---- NP parameters (ART25-like models of TMDR and uTMDPDF; must be updated if src/Model changes) ----
real(dp), parameter :: NP_TMDR(4) = [ &
    1.2_dp, 0.0774868_dp, 0.0282233_dp, 0.236881_dp ]
real(dp), parameter :: NP_uTMDPDF(12) = [ &
    0.655258_dp, 0.330587_dp, 0.614791_dp,  5.53932_dp, &
    44.5678_dp,  0.83603_dp,  0.0383789_dp, 7.37422_dp, &
    0.0_dp,      1.0_dp,      0.0_dp,       0.04_dp     ]

!---- Kinematics ----
real(dp), parameter :: s_val = 13000._dp**2
integer,  parameter :: H1 = 1, H2 = 1

integer,  parameter :: NQ = 5
real(dp), parameter :: Q_LIST(NQ) = [10._dp, 25._dp, 50._dp, 91.1876_dp, 150._dp]

integer,  parameter :: NY = 3
real(dp), parameter :: Y_LIST(NY) = [0._dp, 1.2_dp, 2.5_dp]

integer,  parameter :: NF = 3
real(dp), parameter :: QTFRAC_LIST(NF) = [0.02_dp, 0.1_dp, 0.3_dp]

integer,  parameter :: NK = 6
integer,  parameter :: KERNEL_LIST(NK) = [3, 20, 21, 22, 23, 24]
character(len=8), parameter :: KERNEL_NAME(NK) = &
    [character(len=8) :: 'SigmaU', 'A0 ff', 'A1 ff', 'A2 ff', 'A3 ff', 'A4 ff']

integer,  parameter :: NPT  = NQ*NY*NF          ! 45 kinematic points
integer,  parameter :: NTOT = NPT*NK            ! 270 values

!---- number of repetitions of the full loop (for stable timing) ----
integer,  parameter :: NREP = 3

!---- threshold to list individual deviations (relative to Sigma_U at the same point) ----
real(dp), parameter :: TOL_LIST = 1.e-3_dp
!---- below this fraction of |Sigma_U| the plain relative difference is not meaningful ----
real(dp), parameter :: SMALL_FRAC = 1.e-3_dp

real(dp) :: Qv(NPT), yv(NPT), qTv(NPT)
real(dp) :: val(NPT,NK), ref(NPT,NK)
real(dp) :: rdRel(NPT,NK), rdU(NPT,NK)
real(dp) :: t_grid, t_conv, t_tmp
real(dp) :: x1, x2, tau
integer  :: iQ, iy, iF, ik, ip, irep
integer  :: fu_out
logical  :: refExists, forceRef, doCompare
character(len=32) :: arg

!---- command-line ----
forceRef = .false.
if(command_argument_count() >= 1) then
    call get_command_argument(1, arg)
    if(trim(arg) == 'ref') forceRef = .true.
end if

!---- Initialize ----
call artemide_Initialize(inifile, prefix=prefix)

if(.not. TMDF_KPC_IsInitialized()) then
    error stop 'test_KPC_DYconv: TMDF_KPC not initialized. Check INI file (need *15 *p1 = T).'
end if

!---- setting NP parameters (this also builds the TMD grids) ----
call Clock(t_tmp)
call artemide_SetNPparameters_TMDR(NP_TMDR)
call artemide_SetNPparameters_uTMDPDF(NP_uTMDPDF)
call Clock(t_grid)
t_grid = t_grid - t_tmp

!---- kinematic points ----
ip = 0
do iQ = 1, NQ
    do iy = 1, NY
        do iF = 1, NF
            ip = ip + 1
            Qv(ip)  = Q_LIST(iQ)
            yv(ip)  = Y_LIST(iy)
            qTv(ip) = QTFRAC_LIST(iF)*Q_LIST(iQ)
        end do
    end do
end do

!---- main loop (repeated NREP times for timing; values are taken from the last pass) ----
call TMDF_KPC_ResetCounters()
call Clock(t_tmp)
do irep = 1, NREP
    do ip = 1, NPT
        tau = sqrt((Qv(ip)**2 + qTv(ip)**2)/s_val)
        x1  = tau*exp( yv(ip))
        x2  = tau*exp(-yv(ip))
        do ik = 1, NK
            val(ip,ik) = KPC_DYconv(Qv(ip)**2, qTv(ip), x1, x2, Qv(ip), [H1, H2, KERNEL_LIST(ik)])
        end do
    end do
end do
call Clock(t_conv)
t_conv = (t_conv - t_tmp)/real(NREP,dp)

if(TMDF_KPC_IsconvergenceLost()) then
    write(*,'(A)') 'WARNING: TMDF_KPC reports lost convergence during the run.'
end if

!---- reference handling ----
inquire(file=reffile, exist=refExists)
doCompare = refExists .and. (.not. forceRef)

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

subroutine OutLine(str)
    character(len=*), intent(in) :: str
    write(*,'(A)') str
    write(fu_out,'(A)') str
end subroutine OutLine

!!! reference file: one line per (point,kernel), full precision
subroutine WriteReference()
    integer :: fu
    open(newunit=fu, file=reffile, status='replace', action='write')
    write(fu,'(A)') '# Reference values for test_KPC_DYconv'
    write(fu,'(A)') '# ip  kernel   Q   y   qT   KPC_DYconv'
    do ip = 1, NPT
        do ik = 1, NK
            write(fu,'(I4,1X,I4,3(1X,ES24.16),1X,ES24.16)') &
                ip, KERNEL_LIST(ik), Qv(ip), yv(ip), qTv(ip), val(ip,ik)
        end do
    end do
    close(fu)
    write(*,'(A)') 'Reference written to '//reffile
end subroutine WriteReference

!!! reads the reference and checks that the kinematics coincide
subroutine ReadReference()
    integer :: fu, nread, ip_r, k_r, ios
    real(dp) :: Q_r, y_r, qT_r, v_r
    character(len=300) :: line

    open(newunit=fu, file=reffile, status='old', action='read')
    nread = 0
    do
        read(fu,'(A)', iostat=ios) line
        if(ios /= 0) exit
        if(len_trim(line) == 0) cycle
        if(line(1:1) == '#') cycle
        read(line,*) ip_r, k_r, Q_r, y_r, qT_r, v_r
        nread = nread + 1
        if(nread > NTOT) exit

        if(ip_r < 1 .or. ip_r > NPT) error stop 'test_KPC_DYconv: reference point index out of range.'
        ik = findloc(KERNEL_LIST, k_r, dim=1)
        if(ik == 0) error stop 'test_KPC_DYconv: reference contains unknown kernel.'
        if(abs(Q_r-Qv(ip_r)) > 1.e-10_dp*Qv(ip_r) .or. abs(y_r-yv(ip_r)) > 1.e-10_dp &
           .or. abs(qT_r-qTv(ip_r)) > 1.e-10_dp*qTv(ip_r)) then
            error stop 'test_KPC_DYconv: reference kinematics differ from the test. Regenerate with "ref".'
        end if
        ref(ip_r,ik) = v_r
    end do
    close(fu)

    if(nread /= NTOT) error stop 'test_KPC_DYconv: wrong number of lines in the reference file. Regenerate with "ref".'
end subroutine ReadReference

!!! rdRel = |val-ref|/|ref|   (only meaningful when |ref| is not tiny w.r.t. Sigma_U)
!!! rdU   = |val-ref|/|ref(Sigma_U)| at the same kinematic point (always meaningful)
subroutine ComputeDeviations()
    real(dp) :: normU
    do ip = 1, NPT
        normU = max(abs(ref(ip,1)), tiny(1._dp))
        do ik = 1, NK
            rdU(ip,ik) = abs(val(ip,ik)-ref(ip,ik))/normU
            if(abs(ref(ip,ik)) > SMALL_FRAC*normU) then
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
    if(n == 0) error stop 'test_KPC_DYconv: median of an empty array.'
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
    call OutLine('  test_KPC_DYconv: direct benchmark of KPC_DYconv (TMDF_KPC), f1*f1 kernels')
    call OutLine('  sqrt(s)=13 TeV  p+p  mu=Q   NP: ART25-like')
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
    write(ln,'(2X,A8,1X,A6,1X,A7,6(1X,A13))') 'Q', 'y', 'qT', (KERNEL_NAME(ik), ik=1,NK)
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',110))
    do ip = 1, NPT
        write(ln,'(2X,F8.3,1X,F6.2,1X,F7.3,6(1X,ES13.5))') Qv(ip), yv(ip), qTv(ip), (val(ip,ik), ik=1,NK)
        call OutLine(trim(ln))
    end do
end subroutine PrintValues

subroutine PrintComparison()
    character(len=300) :: ln
    real(dp) :: maxU, maxRel
    integer :: nList

    !---- list of individual deviations above TOL_LIST ----
    call OutLine('')
    write(ln,'(2X,"Deviations with rdU > ",ES8.1,"  (rdU=|new-ref|/|ref SigmaU|, rdRel=|new-ref|/|ref|)")') TOL_LIST
    call OutLine(trim(ln))
    write(ln,'(2X,A8,1X,A6,1X,A7,1X,A8,3(1X,A15),2(1X,A10))') 'Q','y','qT','kernel','ref','new','new-ref','rdU','rdRel'
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',110))
    nList = 0
    do ip = 1, NPT
        do ik = 1, NK
            if(rdU(ip,ik) > TOL_LIST) then
                nList = nList + 1
                if(rdRel(ip,ik) >= 0._dp) then
                    write(ln,'(2X,F8.3,1X,F6.2,1X,F7.3,1X,A8,3(1X,ES15.7),2(1X,ES10.3))') &
                        Qv(ip), yv(ip), qTv(ip), KERNEL_NAME(ik), ref(ip,ik), val(ip,ik), &
                        val(ip,ik)-ref(ip,ik), rdU(ip,ik), rdRel(ip,ik)
                else
                    write(ln,'(2X,F8.3,1X,F6.2,1X,F7.3,1X,A8,3(1X,ES15.7),1X,ES10.3,1X,A10)') &
                        Qv(ip), yv(ip), qTv(ip), KERNEL_NAME(ik), ref(ip,ik), val(ip,ik), &
                        val(ip,ik)-ref(ip,ik), rdU(ip,ik), '     (n/a)'
                end if
                call OutLine(trim(ln))
            end if
        end do
    end do
    if(nList == 0) call OutLine('  none')

    !---- summary per kernel ----
    call OutLine('')
    call OutLine('  Summary per kernel:')
    write(ln,'(2X,A8,3(1X,A14))') 'kernel', 'max rdU', 'median rdU', 'max rdRel'
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',55))
    do ik = 1, NK
        maxU   = maxval(rdU(:,ik))
        maxRel = maxval(rdRel(:,ik))
        if(maxRel >= 0._dp) then
            write(ln,'(2X,A8,3(1X,ES14.4))') KERNEL_NAME(ik), maxU, Median(rdU(:,ik)), maxRel
        else
            write(ln,'(2X,A8,2(1X,ES14.4),1X,A14)') KERNEL_NAME(ik), maxU, Median(rdU(:,ik)), '(n/a)'
        end if
        call OutLine(trim(ln))
    end do
    call OutLine('')
    write(ln,'(2X,"Overall max rdU   = ",ES10.3)') maxval(rdU)
    call OutLine(trim(ln))
    write(ln,'(2X,"Overall max rdRel = ",ES10.3,"   (points with |ref| < ",ES8.1,"*|ref SigmaU| excluded)")') &
        maxval(rdRel), SMALL_FRAC
    call OutLine(trim(ln))
end subroutine PrintComparison

subroutine PrintTiming()
    character(len=200) :: ln
    call OutLine('')
    call OutLine(repeat('=',100))
    write(ln,'(2X,"Time of SetNPparameters (grid preparation) : ",F10.4," s")') t_grid
    call OutLine(trim(ln))
    write(ln,'(2X,"Time of all ",I0," KPC_DYconv calls (avg. of ",I0," passes): ",F10.4," s")') NTOT, NREP, t_conv
    call OutLine(trim(ln))
    write(ln,'(2X,"Time per KPC_DYconv call                    : ",F10.4," ms")') 1000._dp*t_conv/real(NTOT,dp)
    call OutLine(trim(ln))
    call OutLine(repeat('=',100))
end subroutine PrintTiming

end program test_KPC_DYconv
