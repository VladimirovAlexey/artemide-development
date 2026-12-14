!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   test_ktGrid_fixedQ.f90
!
!   Test of ktGrid_fixedQ (the (x,kT)-layer of a ktGrid at fixed Q, summed over a list of hadrons).
!
!   The layer is created once by grid%CreateFixedQsubGrid() (allocated, not ready), and filled by
!   layer%Update(Q,hList), which contracts the Q-interpolation once (and sums the hadrons in hList).
!   Then layer%Extract(x,kT) with hList=[1] must reproduce grid%Extract(x,kT,Q,1) up to rounding,
!   because both interpolate the same stored numbers (only the order of the sums differs).
!
!   Part 1 (equivalence):
!     Q  : first Q-interval (nQ clamped up), exact Q-nodes, generic values,
!          last Q-interval (nQ clamped down)
!     x  : xMIN, x-subgrid boundaries, 0.999, x=1 (must give exactly 0), quasi-random log-uniform
!     kT : 0, below kMIN (frozen branch), kMIN, kT-subgrid boundaries, kMAX and above
!          (frozen branch with 1/kT^2 tail), quasi-random log-uniform
!     error = max_f |layer-grid| / max_f |grid|   (per point), flagged if > threshold
!     threshold=1e-10: near x->1 the TMD is a small remainder of large node values, so
!     rounding (~1e-16 of the nodes) is amplified to ~1e-12 of the result (seen at x=0.999).
!   Sum path: the test grid has one hadron, so the layer with hList=[1,1] must equal
!     2 x (layer with hList=[1]). Update adds each further hadron as S+(w1A1+...+w4A4), so the
!     result is S+S=2S exactly (observed 0). The threshold 1e-10 is kept as a loose bound.
!   The same two layers are reused for all Q (as the cache in the TMD modules will do).
!
!   Part 2 (timing, Q=10 GeV, interior points only):
!     time per grid%Extract, per layer%Extract, per layer%Update,
!     and the break-even number of lookups per layer.
!
!   The grid is filled exactly as in test_ktGrid.f90 (Fourier_Levin_array of uTMDPDF_inB),
!   so it has a realistic shape. Building it takes ~20 s.
!
!   The special points use the grid parameters of test.atmde (*4 / *F):
!     x-ranges 1e-5 1e-3 0.1 0.7 1,  kT-ranges 0.01 1 5 15 50 100 200,  Q in [1,200] with 40 nodes.
!   If the config changes, the special points become ordinary points (still valid tests),
!   except that x must stay >= xMIN and Q inside (QMIN,QMAX).
!
!   Run from the artemide root directory. Output: Tests/aTMDe_ktGrid/test_fixedQ.out
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
program test_ktGrid_fixedQ
use aTMDe_IO
use aTMDe_ktGrid
use aTMDe_Levin
use aTMDe_numerics
use aTMDe_control
use uTMDPDF
implicit none

!! ---- configuration ----
character(*), parameter :: inifile   = 'test.atmde'
character(*), parameter :: prefix    = 'Tests/aTMDe_ktGrid/'
real(dp),     parameter :: threshold = 1.e-10_dp  !! see the header (x->1 cancellation)
real(dp),     parameter :: thresholdSum = 1.e-10_dp  !! [1,1] vs 2x[1], see the header
integer,      parameter :: maxPrint  = 40     !! maximal number of printed flagged points

!! ---- grid parameters of test.atmde (used only to place special points) ----
real(dp), parameter :: xMIN_cfg  = 1.e-5_dp
real(dp), parameter :: kMIN_cfg  = 0.01_dp
real(dp), parameter :: kMAX_cfg  = 200._dp
real(dp), parameter :: QMIN_cfg  = 1._dp
real(dp), parameter :: QMAX_cfg  = 200._dp
integer,  parameter :: QGrid_cfg = 40

!! ---- test points ----
integer, parameter :: NxS = 6,  NxR = 24, Nx = NxS+NxR
integer, parameter :: NkS = 12, NkR = 28, Nk = NkS+NkR
integer, parameter :: NQ  = 9
real(dp) :: xT(Nx), kT(Nk), QT(NQ)
character(len=14) :: Qlabel(NQ)
real(dp), parameter :: phi = 0.6180339887498949_dp   !! golden ratio - 1 (quasi-random sequence)

!! ---- timing ----
integer, parameter :: Nrep   = 100   !! repetitions of the lookup loop
integer, parameter :: Nbuild = 500   !! number of layer builds
real(dp), parameter :: Qtime = 10._dp

!! ---- working variables ----
type(ktGrid), target  :: grid
type(ktGrid_fixedQ)   :: layer, layerSum
type(LevinIntegrator) :: levin_obj

real(dp), dimension(-5:5) :: fromGrid, fromLayer, fromSum
real(dp) :: scale, err, errQ, errMax, errFrozenLow, errFrozenHigh, errInner, errSum, errSumMax
real(dp) :: time1, time2, tGrid, tLayer, tBuild, Qstep, checksum
integer  :: fu, iq, ix, ik, irep, nBad, nPrinted, nPoints, nX1fail, nBadSum
character(len=200) :: buf

!! shared state for toGrid_test / toFourier_inner (host association)
real(dp) :: x_cur, Q_cur
integer  :: h_cur

!! ============================================================
!! Test points
!! ============================================================
!! x: special points, then quasi-random log-uniform in [xMIN, 0.99]
xT(1:NxS) = [xMIN_cfg, 1.e-3_dp, 0.1_dp, 0.7_dp, 0.999_dp, 1._dp]
do ix = 1, NxR
    xT(NxS+ix) = exp(log(xMIN_cfg) + frac(ix*phi)*(log(0.99_dp)-log(xMIN_cfg)))
end do

!! kT: special points, then quasi-random log-uniform in [kMIN, kMAX]
kT(1:NkS) = [0._dp, 0.001_dp, 0.005_dp, kMIN_cfg, 1._dp, 5._dp, 15._dp, 50._dp, 100._dp, &
             kMAX_cfg, 250._dp, 1000._dp]
do ik = 1, NkR
    kT(NkS+ik) = exp(log(kMIN_cfg) + frac(ik*phi+0.3_dp)*(log(kMAX_cfg)-log(kMIN_cfg)))
end do

!! Q: same formula for the nodes as in the ktGrid constructor
Qstep = (log(QMAX_cfg)-log(QMIN_cfg))/QGrid_cfg
QT(1) = 1.02_dp;                               Qlabel(1) = 'first interval'
QT(2) = exp(log(QMIN_cfg)+1*Qstep);            Qlabel(2) = 'node 1'
QT(3) = 2.7_dp;                                Qlabel(3) = 'generic'
QT(4) = exp(log(QMIN_cfg)+17*Qstep);           Qlabel(4) = 'node 17'
QT(5) = 10._dp;                                Qlabel(5) = 'generic'
QT(6) = 25.7_dp;                               Qlabel(6) = 'generic'
QT(7) = 91.1876_dp;                            Qlabel(7) = 'generic'
QT(8) = exp(log(QMIN_cfg)+(QGrid_cfg-1)*Qstep); Qlabel(8) = 'node N-1'
QT(9) = 197._dp;                               Qlabel(9) = 'last interval'

open(newunit=fu, file=trim(prefix)//'test_fixedQ.out', status='replace', action='write')

!! ============================================================
!! Initialization and grid construction (same as test_ktGrid.f90)
!! ============================================================
call artemide_Initialize(inifile, prefix=prefix)
levin_obj = LevinIntegrator(trim(prefix)//trim(inifile), '*4   ', '*F   ', 'test_ktGrid', 1, 0)
call artemide_SetNPparameters_uTMDPDF([&
    0.874245_dp, 0.913883_dp, 0.991563_dp, 6.05412_dp, &
    0.353908_dp, 46.6064_dp,  0.115161_dp, 1.53235_dp, &
    1.31966_dp,  0.434833_dp, 0.0_dp,      0.0_dp])

call cpu_time(time1)
grid = ktGrid(trim(prefix)//trim(inifile), '*4   ', '*F   ', 1, .false., 'test_ktGrid', 1)
call grid%MakeGrid(toGrid_test)
call cpu_time(time2)

call PutLine(repeat('=', 99))
call PutLine('  ktGrid_fixedQ test:  layer%Extract(x,kT)  vs.  grid%Extract(x,kT,Q,h)')
call PutLine('  error = max_f |layer-grid| / max_f |grid|  per point;  flagged if > '//trim(numToStr(threshold)))
write(buf, '("  MakeGrid time: ",F8.2," s")') time2-time1
call PutLine(trim(buf))
call PutLine(repeat('=', 99))

!! ============================================================
!! Part 1: equivalence
!! ============================================================
nBad          = 0
nPrinted      = 0
nPoints       = 0
nX1fail       = 0
errMax        = 0._dp
errFrozenLow  = 0._dp
errFrozenHigh = 0._dp
errInner      = 0._dp
errSumMax     = 0._dp
nBadSum       = 0

call PutLine('')
call PutLine('  Q              type             worst error   sum [1,1] vs 2x[1]')
call PutLine('  '//repeat('-', 70))

!!! layers are created once, and then only updated
layer    = grid%CreateFixedQsubGrid()
layerSum = grid%CreateFixedQsubGrid()
if(layer%gridReady)    error stop 'test_ktGrid_fixedQ: layer is ready right after CreateFixedQsubGrid'
if(layerSum%gridReady) error stop 'test_ktGrid_fixedQ: layerSum is ready right after CreateFixedQsubGrid'

do iq = 1, NQ
    call layer%Update(QT(iq), [1])
    call layerSum%Update(QT(iq), [1,1])

    if(.not.layer%gridReady)    error stop 'test_ktGrid_fixedQ: layer is not ready after Update'
    if(.not.layerSum%gridReady) error stop 'test_ktGrid_fixedQ: layerSum is not ready after Update'
    if(layer%Q /= QT(iq))       error stop 'test_ktGrid_fixedQ: layer%Q is wrong'
    if(size(layer%hList) /= 1)  error stop 'test_ktGrid_fixedQ: size(layer%hList) is wrong'
    if(layer%hList(1) /= 1)     error stop 'test_ktGrid_fixedQ: layer%hList is wrong'
    if(size(layerSum%hList) /= 2) error stop 'test_ktGrid_fixedQ: size(layerSum%hList) is wrong'

    errQ   = 0._dp
    errSum = 0._dp
    do ix = 1, Nx
    do ik = 1, Nk
        fromGrid  = grid%Extract(xT(ix), kT(ik), QT(iq), 1)
        fromLayer = layer%Extract(xT(ix), kT(ik))
        fromSum   = layerSum%Extract(xT(ix), kT(ik))
        nPoints = nPoints + 1

        !!! sum path: [1,1] must be 2x[1]
        if(maxval(abs(fromLayer)) > 0._dp) then
            err = maxval(abs(fromSum-2._dp*fromLayer))/maxval(abs(fromLayer))
        else if(any(fromSum /= 0._dp)) then
            err = 1._dp
        else
            err = 0._dp
        end if
        errSum = max(errSum, err)
        if(err > thresholdSum) then
            nBadSum = nBadSum + 1
            if(nPrinted < maxPrint) then
                nPrinted = nPrinted + 1
                write(buf, '("  FLAG SUM  Q=",ES12.5,"  x=",ES12.5,"  kT=",ES12.5,"  err=",ES10.3)') &
                    QT(iq), xT(ix), kT(ik), err
                call PutLine(trim(buf))
            end if
        end if

        scale = maxval(abs(fromGrid))
        if(scale == 0._dp) then
            !!! only x=1 gives identically zero; both must be exactly zero
            if(any(fromLayer /= 0._dp)) then
                nX1fail = nX1fail + 1
                err = 1._dp
            else
                err = 0._dp
            end if
        else
            err = maxval(abs(fromLayer-fromGrid))/scale
        end if

        errQ = max(errQ, err)
        if(kT(ik) < kMIN_cfg) then
            errFrozenLow = max(errFrozenLow, err)
        else if(kT(ik) >= kMAX_cfg) then
            errFrozenHigh = max(errFrozenHigh, err)
        else
            errInner = max(errInner, err)
        end if

        if(err > threshold) then
            nBad = nBad + 1
            if(nPrinted < maxPrint) then
                nPrinted = nPrinted + 1
                write(buf, '("  FLAG  Q=",ES12.5,"  x=",ES12.5,"  kT=",ES12.5,"  err=",ES10.3)') &
                    QT(iq), xT(ix), kT(ik), err
                call PutLine(trim(buf))
            end if
        end if
    end do
    end do

    errMax    = max(errMax, errQ)
    errSumMax = max(errSumMax, errSum)
    write(buf, '(2X,F12.6,3X,A14,3X,ES10.3,3X,ES10.3)') QT(iq), Qlabel(iq), errQ, errSum
    call PutLine(trim(buf))
end do

!! ============================================================
!! Part 2: timing at Q=Qtime (interior points only)
!! ============================================================
call layer%Update(Qtime, [1])
checksum = 0._dp

call cpu_time(time1)
do irep = 1, Nrep
do ix = NxS+1, Nx
do ik = NkS+1, Nk
    fromGrid = grid%Extract(xT(ix), kT(ik), Qtime, 1)
    checksum = checksum + fromGrid(1)
end do
end do
end do
call cpu_time(time2)
tGrid = (time2-time1)/real(Nrep*NxR*NkR, dp)

call cpu_time(time1)
do irep = 1, Nrep
do ix = NxS+1, Nx
do ik = NkS+1, Nk
    fromLayer = layer%Extract(xT(ix), kT(ik))
    checksum = checksum - fromLayer(1)
end do
end do
end do
call cpu_time(time2)
tLayer = (time2-time1)/real(Nrep*NxR*NkR, dp)

call cpu_time(time1)
do irep = 1, Nbuild
    call layer%Update(Qtime*(1._dp+1.e-3_dp*irep), [1])
    checksum = checksum + layer%Q
end do
call cpu_time(time2)
tBuild = (time2-time1)/real(Nbuild, dp)

!! ============================================================
!! Summary
!! ============================================================
call PutLine('')
call PutLine(repeat('=', 99))
call PutLine('  Summary')
call PutLine(repeat('=', 99))
write(buf, '("  Points tested (Q x x x kT):      ",I2," x ",I2," x ",I2," = ",I6)') NQ, Nx, Nk, nPoints
call PutLine(trim(buf))
write(buf, '("  Worst error, all points:         ",ES10.3)') errMax
call PutLine(trim(buf))
write(buf, '("  Worst error, kT < kMIN (frozen): ",ES10.3)') errFrozenLow
call PutLine(trim(buf))
write(buf, '("  Worst error, kT >= kMAX (frozen):",ES10.3)') errFrozenHigh
call PutLine(trim(buf))
write(buf, '("  Worst error, kMIN <= kT < kMAX:  ",ES10.3)') errInner
call PutLine(trim(buf))
write(buf, '("  x=1 points not exactly zero:     ",I6)') nX1fail
call PutLine(trim(buf))
write(buf, '("  Flagged points (err > ",ES8.1,"): ",I6)') threshold, nBad
call PutLine(trim(buf))
write(buf, '("  Worst error, sum [1,1] vs 2x[1]: ",ES10.3)') errSumMax
call PutLine(trim(buf))
write(buf, '("  Flagged sum points (> ",ES8.1,"):",I6)') thresholdSum, nBadSum
call PutLine(trim(buf))
if(nBad == 0 .and. nX1fail == 0 .and. nBadSum == 0) then
    call PutLine('  RESULT: PASSED')
else
    call PutLine('  RESULT: FAILED')
end if
call PutLine('')
write(buf, '("  Timing at Q =",F6.2," GeV  (",I7," lookups, ",I4," updates)")') Qtime, Nrep*NxR*NkR, Nbuild
call PutLine(trim(buf))
write(buf, '("  grid%Extract:              ",F10.3," us/call")') tGrid*1.e6_dp
call PutLine(trim(buf))
write(buf, '("  layer%Extract:             ",F10.3," us/call")') tLayer*1.e6_dp
call PutLine(trim(buf))
write(buf, '("  layer%Update:              ",F10.3," us/update")') tBuild*1.e6_dp
call PutLine(trim(buf))
if(tLayer > 0._dp) then
    write(buf, '("  Lookup speedup:            ",F10.2,"x")') tGrid/tLayer
    call PutLine(trim(buf))
end if
if(tGrid > tLayer) then
    write(buf, '("  Break-even lookups/layer:  ",F10.1)') tBuild/(tGrid-tLayer)
    call PutLine(trim(buf))
end if
write(buf, '("  (checksum, ignore: ",ES12.4,")")') checksum
call PutLine(trim(buf))

close(fu)

contains

!! fractional part, for the quasi-random sequence
pure function frac(a)
    real(dp), intent(in) :: a
    real(dp) :: frac
    frac = a - floor(a)
end function frac

!! Fill ktGrid with Fourier_Levin_array of the uTMDPDF b-space TMD at (x_in, Q_in).
!! Matches the TMDgrid_inKT interface required by ktGrid%MakeGrid.
function toGrid_test(x_in, Q_in, h_in, s1, s2)
    integer,  intent(in) :: s1, s2
    real(dp), intent(in) :: x_in, Q_in
    integer,  intent(in) :: h_in
    real(dp), dimension(1:s1, 0:s2, -5:5) :: toGrid_test
    x_cur = x_in
    Q_cur = Q_in
    h_cur = h_in
    toGrid_test = levin_obj%Fourier_array(toFourier_inner)
end function toGrid_test

!! b-space TMD at fixed (x_cur, Q_cur, Q_cur^2, h_cur).
function toFourier_inner(b)
    real(dp), intent(in) :: b
    real(dp), dimension(-5:5) :: toFourier_inner
    toFourier_inner = uTMDPDF_inB(x_cur, b, Q_cur, Q_cur**2, h_cur)
end function toFourier_inner

subroutine PutLine(str)
    character(len=*), intent(in) :: str
    write(*,  '(A)') str
    write(fu, '(A)') str
end subroutine PutLine

end program test_ktGrid_fixedQ
