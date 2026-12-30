!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   test_KPC_xSec_DY.f90
!
!   Realistic-timing benchmark / regression test for DY cross-sections with KPC,
!   including the full bin integration (qT, Q, y/xF) of TMDX_DY_bin and lepton cuts.
!   All bins are sent in one xSec_DY_List call (as in a fit; OpenMP-parallel if enabled).
!
!   Set A: ATLAS-8TeV-like Z,  pp, sqrt(s)=8 TeV, process=[1,1,1,3], Q in [66,116]
!          y bins [0,0.4], [0.8,1.2], [1.6,2.0];  qT edges 0,2,4,6,8,10,13,17,22
!          lepton cuts: pT>20 GeV, -2.4<eta<2.4                                  (24 bins)
!   Set B: LHCb-13TeV-like Z,  pp, sqrt(s)=13 TeV, process=[1,1,1,3], Q in [60,120]
!          y bin [2.0,4.5];  qT edges 0,2.2,3.4,4.6,6.3,9.4,12.6,16.8,22
!          lepton cuts: pT>20 GeV, 2.0<eta<4.5                                    (8 bins)
!   Set C: E288-like low energy, sqrt(s)=39 GeV, process=[2,1,1,1] (xF in [-0.1,0.5])
!          Q bins [11,12], [12,14], [14,16];  qT edges 0,0.4,0.8,1.2,1.6,2.0
!          no cuts  (p+p used instead of p+Cu: only timing/regression matters)   (15 bins)
!   Total: 47 bins
!
!   NP parameters: ART25-like set for TMDR and uTMDPDF (see NP_TMDR, NP_uTMDPDF below).
!
!   INI file Tests/TMDF_KPC/test_KPC.atmde must have:
!     *4  *F  *p1 = T    (uTMDPDF kT-grid)
!     *9  *p2     = T    (KPC formula in TMDX_DY)
!     *15 *p1     = T    (TMDF_KPC)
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
!     make program TARGET=Tests/TMDF_KPC/test_KPC_xSec_DY.f90
!     ./a.out          (compare with reference)
!     ./a.out ref      (overwrite reference)
!
!   Results are written to Tests/TMDF_KPC/test_KPC_xSec_DY.out
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
program test_KPC_xSec_DY
use aTMDe_Numerics
use aTMDe_control
use TMDX_DY
use TMDF_KPC
!$ use omp_lib
implicit none

character(*), parameter :: inifile = 'test_KPC.atmde'
character(*), parameter :: prefix  = 'Tests/TMDF_KPC/'
character(*), parameter :: reffile = 'Tests/TMDF_KPC/test_KPC_xSec_DY_ref.dat'
character(*), parameter :: outfile = 'Tests/TMDF_KPC/test_KPC_xSec_DY.out'

!---- NP parameters (ART25-like models of TMDR and uTMDPDF; must be updated if src/Model changes) ----
real(dp), parameter :: NP_TMDR(4) = [ &
    1.2_dp, 0.0774868_dp, 0.0282233_dp, 0.236881_dp ]
real(dp), parameter :: NP_uTMDPDF(12) = [ &
    0.655258_dp, 0.330587_dp, 0.614791_dp,  5.53932_dp, &
    44.5678_dp,  0.83603_dp,  0.0383789_dp, 7.37422_dp, &
    0.0_dp,      1.0_dp,      0.0_dp,       0.04_dp     ]

!=======================================================================
! Set A: ATLAS-8TeV-like
!=======================================================================
integer,  parameter :: PROC_A(4) = [1, 1, 1, 3]
real(dp), parameter :: s_A       = 8000._dp**2
real(dp), parameter :: Q_A(2)    = [66._dp, 116._dp]
real(dp), parameter :: CUT_A(4)  = [20._dp, 20._dp, -2.4_dp, 2.4_dp]
integer,  parameter :: NY_A = 3
real(dp), parameter :: YBINS_A(NY_A,2) = reshape( &
    [0._dp, 0.8_dp, 1.6_dp,   0.4_dp, 1.2_dp, 2.0_dp], [NY_A,2])
integer,  parameter :: NQT_A = 8
real(dp), parameter :: QTEDGE_A(0:NQT_A) = &
    [0._dp, 2._dp, 4._dp, 6._dp, 8._dp, 10._dp, 13._dp, 17._dp, 22._dp]

!=======================================================================
! Set B: LHCb-13TeV-like
!=======================================================================
integer,  parameter :: PROC_B(4) = [1, 1, 1, 3]
real(dp), parameter :: s_B       = 13000._dp**2
real(dp), parameter :: Q_B(2)    = [60._dp, 120._dp]
real(dp), parameter :: Y_B(2)    = [2.0_dp, 4.5_dp]
real(dp), parameter :: CUT_B(4)  = [20._dp, 20._dp, 2.0_dp, 4.5_dp]
integer,  parameter :: NQT_B = 8
real(dp), parameter :: QTEDGE_B(0:NQT_B) = &
    [0._dp, 2.2_dp, 3.4_dp, 4.6_dp, 6.3_dp, 9.4_dp, 12.6_dp, 16.8_dp, 22._dp]

!=======================================================================
! Set C: E288-like (for proc1=2 the y-array carries the xF limits)
!=======================================================================
integer,  parameter :: PROC_C(4) = [2, 1, 1, 1]
real(dp), parameter :: s_C       = 39._dp**2
real(dp), parameter :: XF_C(2)   = [-0.1_dp, 0.5_dp]
integer,  parameter :: NQ_C = 3
real(dp), parameter :: QBINS_C(NQ_C,2) = reshape( &
    [11._dp, 12._dp, 14._dp,   12._dp, 14._dp, 16._dp], [NQ_C,2])
integer,  parameter :: NQT_C = 5
real(dp), parameter :: QTEDGE_C(0:NQT_C) = [0._dp, 0.4_dp, 0.8_dp, 1.2_dp, 1.6_dp, 2.0_dp]

!=======================================================================
integer,  parameter :: NA = NY_A*NQT_A          ! 24
integer,  parameter :: NB = NQT_B               !  8
integer,  parameter :: NC = NQ_C*NQT_C          ! 15
integer,  parameter :: NTOT = NA + NB + NC      ! 47
character(len=1), parameter :: SETNAME(3) = ['A', 'B', 'C']

real(dp) :: qTl(NTOT,2), Ql(NTOT,2), yl(NTOT,2), sl(NTOT), cutl(NTOT,4)
integer  :: procl(NTOT,4), setl(NTOT)
logical  :: incCutl(NTOT)

real(dp) :: X(NTOT), Xref(NTOT), rd(NTOT)
real(dp) :: t_grid, t_xsec, t_tmp
integer  :: i, iy, iq, iqt, fu_out, nThreads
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

if(.not. TMDX_DY_IsInitialized()) &
    error stop 'test_KPC_xSec_DY: TMDX_DY not initialized. Check INI file (need *9 *p1 = T).'
if(.not. TMDF_KPC_IsInitialized()) &
    error stop 'test_KPC_xSec_DY: TMDF_KPC not initialized. Check INI file (need *9 *p2 = T and *15 *p1 = T).'

nThreads = 1
!$ nThreads = omp_get_max_threads()

!---- setting NP parameters (this also builds the TMD grids) ----
call Clock(t_tmp)
call artemide_SetNPparameters_TMDR(NP_TMDR)
call artemide_SetNPparameters_uTMDPDF(NP_uTMDPDF)
call Clock(t_grid)
t_grid = t_grid - t_tmp

!---- build the bin list ----
i = 0
do iy = 1, NY_A
    do iqt = 1, NQT_A
        i = i + 1
        call SetBin(i, 1, PROC_A, s_A, QTEDGE_A(iqt-1), QTEDGE_A(iqt), Q_A, YBINS_A(iy,:), .true., CUT_A)
    end do
end do
do iqt = 1, NQT_B
    i = i + 1
    call SetBin(i, 2, PROC_B, s_B, QTEDGE_B(iqt-1), QTEDGE_B(iqt), Q_B, Y_B, .true., CUT_B)
end do
do iq = 1, NQ_C
    do iqt = 1, NQT_C
        i = i + 1
        call SetBin(i, 3, PROC_C, s_C, QTEDGE_C(iqt-1), QTEDGE_C(iqt), QBINS_C(iq,:), XF_C, .false., &
                    [0._dp, 0._dp, 0._dp, 0._dp])
    end do
end do
if(i /= NTOT) error stop 'test_KPC_xSec_DY: internal error in the bin-list construction.'

!---- main computation: one list call, as in a fit ----
call Clock(t_tmp)
call xSec_DY_List(X, procl, sl, qTl, Ql, yl, incCutl, cutl)
call Clock(t_xsec)
t_xsec = t_xsec - t_tmp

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
call PrintTable()
call PrintTiming()
close(fu_out)

!=======================================================================
contains
!=======================================================================

subroutine SetBin(j, iset, proc, s, qTmin, qTmax, Qb, yb, inc, cut)
    integer,  intent(in) :: j, iset
    integer,  intent(in) :: proc(4)
    real(dp), intent(in) :: s, qTmin, qTmax, Qb(2), yb(2), cut(4)
    logical,  intent(in) :: inc
    setl(j)      = iset
    procl(j,:)   = proc
    sl(j)        = s
    qTl(j,:)     = [qTmin, qTmax]
    Ql(j,:)      = Qb
    yl(j,:)      = yb
    incCutl(j)   = inc
    cutl(j,:)    = cut
end subroutine SetBin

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

subroutine WriteReference()
    integer :: fu
    open(newunit=fu, file=reffile, status='replace', action='write')
    write(fu,'(A)') '# Reference values for test_KPC_xSec_DY'
    write(fu,'(A)') '# i  set  qTmin qTmax  Qmin Qmax  ymin ymax  xSec'
    do i = 1, NTOT
        write(fu,'(I4,1X,I2,6(1X,ES24.16),1X,ES24.16)') &
            i, setl(i), qTl(i,1), qTl(i,2), Ql(i,1), Ql(i,2), yl(i,1), yl(i,2), X(i)
    end do
    close(fu)
    write(*,'(A)') 'Reference written to '//reffile
end subroutine WriteReference

!!! reads the reference and checks that the bins coincide
subroutine ReadReference()
    integer :: fu, nread, i_r, set_r, ios
    real(dp) :: b_r(6), v_r
    character(len=400) :: line

    open(newunit=fu, file=reffile, status='old', action='read')
    nread = 0
    do
        read(fu,'(A)', iostat=ios) line
        if(ios /= 0) exit
        if(len_trim(line) == 0) cycle
        if(line(1:1) == '#') cycle
        read(line,*) i_r, set_r, b_r, v_r
        nread = nread + 1
        if(nread > NTOT) exit
        if(i_r < 1 .or. i_r > NTOT) error stop 'test_KPC_xSec_DY: reference bin index out of range.'
        if(set_r /= setl(i_r) .or. &
           any(abs(b_r - [qTl(i_r,:), Ql(i_r,:), yl(i_r,:)]) > 1.e-10_dp*(1._dp+abs(b_r)))) then
            error stop 'test_KPC_xSec_DY: reference bins differ from the test. Regenerate with "ref".'
        end if
        Xref(i_r) = v_r
    end do
    close(fu)
    if(nread /= NTOT) error stop 'test_KPC_xSec_DY: wrong number of lines in the reference file. Regenerate with "ref".'

    do i = 1, NTOT
        rd(i) = abs(X(i)-Xref(i))/max(abs(Xref(i)), tiny(1._dp))
    end do
end subroutine ReadReference

subroutine PrintHeader()
    character(len=200) :: ln
    call OutLine(repeat('=',110))
    call OutLine('  test_KPC_xSec_DY: DY cross-sections with KPC, full bin integration, one xSec_DY_List call')
    call OutLine('  A: ATLAS-8TeV-like Z (cuts)   B: LHCb-13TeV-like Z (cuts)   C: E288-like 39 GeV (no cuts)')
    call OutLine('  NP: ART25-like')
    write(ln,'(2X,"bins: ",I0,"   OpenMP threads: ",I0)') NTOT, nThreads
    call OutLine(trim(ln))
    if(doCompare) then
        call OutLine('  MODE: comparison with reference '//reffile)
    else
        call OutLine('  MODE: reference written to '//reffile)
    end if
    call OutLine(repeat('=',110))
end subroutine PrintHeader

subroutine PrintTable()
    character(len=300) :: ln
    integer :: iset
    call OutLine('')
    if(doCompare) then
        write(ln,'(2X,A3,1X,A15,1X,A15,1X,A15,1X,A18,1X,A18,1X,A10)') &
            'set','qT [GeV]','Q [GeV]','y (xF for C)','ref','new','rd'
    else
        write(ln,'(2X,A3,1X,A15,1X,A15,1X,A15,1X,A18)') 'set','qT [GeV]','Q [GeV]','y (xF for C)','xSec'
    end if
    call OutLine(trim(ln))
    call OutLine('  '//repeat('-',106))
    do i = 1, NTOT
        if(doCompare) then
            write(ln,'(4X,A1,1X,"[",F5.1,",",F5.1,"]",2X,"[",F5.1,",",F5.1,"]",2X,"[",F5.2,",",F5.2,"]",2X,' // &
                     'ES18.9,1X,ES18.9,1X,ES10.3)') &
                SETNAME(setl(i)), qTl(i,1), qTl(i,2), Ql(i,1), Ql(i,2), yl(i,1), yl(i,2), Xref(i), X(i), rd(i)
        else
            write(ln,'(4X,A1,1X,"[",F5.1,",",F5.1,"]",2X,"[",F5.1,",",F5.1,"]",2X,"[",F5.2,",",F5.2,"]",2X,ES18.9)') &
                SETNAME(setl(i)), qTl(i,1), qTl(i,2), Ql(i,1), Ql(i,2), yl(i,1), yl(i,2), X(i)
        end if
        call OutLine(trim(ln))
    end do

    if(doCompare) then
        call OutLine('')
        do iset = 1, 3
            write(ln,'(2X,"Set ",A1,": max rd = ",ES10.3)') SETNAME(iset), maxval(rd, mask=(setl==iset))
            call OutLine(trim(ln))
        end do
        write(ln,'(2X,"Overall max rd = ",ES10.3)') maxval(rd)
        call OutLine(trim(ln))
    end if
end subroutine PrintTable

subroutine PrintTiming()
    character(len=200) :: ln
    call OutLine('')
    call OutLine(repeat('=',110))
    write(ln,'(2X,"Time of SetNPparameters (grid preparation) : ",F10.3," s")') t_grid
    call OutLine(trim(ln))
    write(ln,'(2X,"Time of xSec_DY_List (",I0," bins, ",I0," threads)   : ",F10.3," s")') NTOT, nThreads, t_xsec
    call OutLine(trim(ln))
    write(ln,'(2X,"Wall time per bin                            : ",F10.3," s")') t_xsec/real(NTOT,dp)
    call OutLine(trim(ln))
    write(ln,'(2X,"CPU-equivalent time per bin (x threads)      : ",F10.3," s")') &
        t_xsec*real(nThreads,dp)/real(NTOT,dp)
    call OutLine(trim(ln))
    call OutLine(repeat('=',110))
end subroutine PrintTiming

end program test_KPC_xSec_DY
