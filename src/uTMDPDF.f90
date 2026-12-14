!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!			arTeMiDe 3.06
!
!	Evaluation of the unpolarized TMD PDF at low normalization point in zeta-prescription.
!	
!	if you use this module, please, quote 1706.01473
!
!	18.08.2023  Implementation in ver.3.0
!	13.10.2025  Update of class system
!	23.06.2026  Removed old INCLUDE-dependencies
!   06.07.2026  Changing to a new h-enumeration scheme
!   14.12.2026  Update to mainKTGrid_Qlayer usage
!
!				A.Vladimirov (18.08.2023)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module uTMDPDF
use aTMDe_Numerics
use aTMDe_IO
use aTMDe_Ogata
use aTMDe_Levin
use aTMDe_ktGrid
use aTMDe_hDef
use QCDinput
use TMDR
use uTMDPDF_OPE
use uTMDPDF_model

implicit none
!------------------------LOCALs -----------------------------------------------

private 

!Current version of module
character (len=5),parameter :: version="v3.05"
character (len=7),parameter :: moduleName="uTMDPDF"
!Last appropriate version of constants-file
integer,parameter::inputver=30

!--------------------------------Working variables-----------------------------------------------
!--- general
logical:: started=.false.
!! Level of output
!! 0=only critical
!! 1=initialization details
!! 2=WARNINGS
!! 3=FULL output
integer::outputLevel=2

type(Warning_OBJ)::Warning_Handler

!!! the length and array of NP parameters
integer::lambdaNPlength
real(dp),dimension(:),allocatable::lambdaNP
real(dp)::BMAX_ABS=100._dp !!! for large values of b returns 0
real(dp)::toleranceGEN !!! tolerance general

!!!------------------------------ General parameters----------------------------------------------
logical::includeGluon=.false.   !! gluons included/excluded
integer::numOfHadrons=1         !! total number of hadrons to compute
real(dp)::TMDmass=1._dp         !! mass parameter used as a mass-scale

!!!------------------------------ Parameters of transform to KT-space -------------------------------------------

integer,parameter::TMDtypeN=0 !!!!! this is the order of Bessel-transform (IT IS STRICT FOR TMD)

type(OgataIntegrator)::HankelbyOGATA
real(dp),parameter::kT_FREEZE=0.0001_dp  !!!!! parameter of freezing the low-kT-value in OGATA (it is not dynamic in current implementation)
!!!------------------------------ Parameters of transform in KT space and KT-grid ------------------------------
logical::makeGrid_inKT
type(ktGrid), target::mainKTGrid
type(LevinIntegrator)::HankelbyLEVIN
!!!!! this is a helper subgrid derivative from the main grid at fixed h and Q (used to speed up computation with repeated (h,Q))
!!!!! it MUST be declared for each processor, in order to avoid mixed-reading
!!!!! There are 2 such grid because there are 2 possible TMDs in convolution
type(ktGrid_fixedQ)::mainKTGrid_Qlayer(1:2)
!$OMP THREADPRIVATE(mainKTGrid_Qlayer)

!!!------------------------------ Parameters of transform to TMM -------------------------------------------

real(dp)::muTMM_min=0.8_dp  !!!!! minimal mu

!!-----------------------------------------------Public interface---------------------------------------------------

public::uTMDPDF_Initialize,uTMDPDF_IsInitialized,uTMDPDF_SetScaleVariation,uTMDPDF_SetPDFreplica
public::uTMDPDF_SetLambdaNP,uTMDPDF_CurrentLambdaNP
public::uTMDPDF_inB,uTMDPDF_TMM_G,uTMDPDF_TMM_X,uPDF_uPDF,uTMDPDF_inKT

interface uTMDPDF_inB
    module procedure TMD_opt,TMD_ev
end interface

interface uTMDPDF_inKT
    module procedure TMD_opt_inKT,TMD_ev_inKT, TMD_grid_inKT
end interface

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Interface subroutines!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function uTMDPDF_IsInitialized()
    logical::uTMDPDF_IsInitialized
    uTMDPDF_IsInitialized=started
end function uTMDPDF_IsInitialized

!! Initialization of the package
subroutine uTMDPDF_Initialize(file,prefix)
    character(len=*)::file
    character(len=*),optional::prefix
    character(len=:),allocatable::path
    logical::initRequired
    integer::FILEver,messageTrigger
    real(dp)::hOGATA_TMM,toleranceOGATA_TMM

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
        write(*,*) '		     Update the const-file with artemide.setup'
        write(*,*) '  '
        CLOSE (51, STATUS='KEEP')
        error stop
    end if

    call MoveTO(51,'*p2  ')
    read(51,*) outputLevel    
    if(outputLevel>1) write(*,*) '--------------------------------------------- '
    if(outputLevel>1) write(*,*) 'artemide.',moduleName,version,': initialization started ... '

    call MoveTO(51,'*p3  ')
    read(51,*) messageTrigger

    call MoveTO(51,'*B   ')
    call MoveTO(51,'*p2  ')
    read(51,*) TMDmass

    !! TMDR
    call MoveTO(51,'*3   ')
    call MoveTO(51,'*p1  ')
    read(51,*) initRequired
    if(.not.initRequired) then
        write(*,*) ErrorString('TMDR module MUST be included.',moduleName)
        write(*,*) ErrorString('Check initialization-file. Evaluation stop.',moduleName)
        CLOSE (51, STATUS='KEEP')
        error stop
    end if

    call MoveTO(51,'*4   ')
    call MoveTO(51,'*p1  ')
    read(51,*) initRequired
    if(.not.initRequired) then
        if(outputLevel>1) write(*,*)'artemide.',moduleName,': initialization is not required. '
        started=.false.
        CLOSE (51, STATUS='KEEP')
        return
    end if

    !-------------general parameters
    call MoveTO(51,'*A   ')
    call MoveTO(51,'*p1  ')
    read(51,*) includeGluon

    call MoveTO(51,'*p2  ')
    read(51,*) numOfHadrons

    !-------------parameters of NP model
    call MoveTO(51,'*C   ')
    call MoveTO(51,'*p1  ')
    read(51,*) lambdaNPlength

    call MoveTO(51,'*p2  ')
    read(51,*) BMAX_ABS


    if(lambdaNPlength<=0) then
        write(*,*) ErrorString(&
        'Initialize: number of non-perturbative parameters should be >=1. Check the constants-file. Evaluation STOP',moduleName)
            CLOSE (51, STATUS='KEEP')
        error stop
    end if

    !!!!! ---- parameters of numerical evaluation
    call MoveTO(51,'*D   ')
    call MoveTO(51,'*p2  ')
    read(51,*) toleranceGEN

    !!!!! ---- parameters of kT-transform and grid
    call MoveTO(51,'*F   ')
    call MoveTO(51,'*p1  ')
    read(51,*) makeGrid_inKT

    !!!!! ---- parameters of TMM-transformation
    call MoveTO(51,'*G   ')
    call MoveTO(51,'*p1  ')
    read(51,*) toleranceOGATA_TMM
    call MoveTO(51,'*p2  ')
    read(51,*) hOGATA_TMM
    call MoveTO(51,'*p3  ')
    read(51,*) muTMM_min

    CLOSE (51, STATUS='KEEP') 

    Warning_Handler=Warning_OBJ(moduleName=moduleName,messageCounter=0,messageTrigger=messageTrigger)

    if(outputLevel>2 .and. includeGluon) write(*,'(A)') ' ... gluons are included'
    if(outputLevel>2 .and. .not.includeGluon) write(*,'(A)') ' ... gluons are not included'
    if(outputLevel>2) write(*,'(A,I3)') ' Number of hadrons to be considered =',numOfHadrons
    if(outputLevel>2) write(*,'(A,I3)') ' Number of NP parameters =',lambdaNPlength
    if(outputLevel>2) write(*,'(A,F12.2)') ' Absolute maximum b      =',BMAX_ABS

    allocate(lambdaNP(1:lambdaNPlength))

    HankelbyLEVIN=LevinIntegrator(path,'*4   ','*F   ',moduleName,outputLevel,TMDtypeN)
    if(makeGrid_inKT) then
        mainKTGrid=ktGrid(path,'*4   ','*F   ',numOfHadrons,includeGluon,moduleName,outputLevel)
    end if

    call ModelInitialization(lambdaNPlength)
    if(outputLevel>0) write(*,*) color('----- arTeMiDe.uTMDPDF_model : .... initialized',c_green)

    !!!!!! TODO: fix the minimal value of KT
    HankelbyOGATA=OgataIntegrator(moduleName,outputLevel,TMDtypeN, toleranceOGATA_TMM,hOGATA_TMM,TMDmass,kT_FREEZE)

    if(.not.TMDR_IsInitialized()) then
        if(outputLevel>2) write(*,*) '.. initializing TMDR (from ',moduleName,')'
        if(present(prefix)) then
            call TMDR_Initialize(file,prefix)
        else
            call TMDR_Initialize(file)
        end if
    end if

    if(.not.uTMDPDF_OPE_IsInitialized()) then
        if(outputLevel>2) write(*,*) '.. initializing uTMDPDF_OPE (from ',moduleName,')'
        if(present(prefix)) then
            call uTMDPDF_OPE_Initialize(file,prefix)
        else
            call uTMDPDF_OPE_Initialize(file)
        end if
    end if

    started=.true.

    if(outputLevel>0) write(*,*) color('----- arTeMiDe.uTMDPDF '//trim(version)//': .... initialized',c_green)
    if(outputLevel>1) write(*,*) ' '

end subroutine uTMDPDF_Initialize

!!!!!!!!!! ------------------------ SUPPORTING ROUTINES --------------------------------------
!!! update PDF replica
subroutine uTMDPDF_SetPDFreplica(rep,hadron)
    integer,intent(in):: rep,hadron

    call uTMDPDF_OPE_SetPDFreplica(rep,hadron)
end subroutine uTMDPDF_SetPDFreplica

!!!! this routine sets the variations of scales
subroutine uTMDPDF_SetScaleVariation(c4_in)
    real(dp),intent(in)::c4_in
    call uTMDPDF_OPE_SetScaleVariation(c4_in)
end subroutine uTMDPDF_SetScaleVariation

!!!Sets the non-perturbative parameters lambda
subroutine uTMDPDF_SetLambdaNP(lambdaIN)
    real(dp),intent(in)::lambdaIN(:)
    integer::ll
    call Warning_Handler%Reset()

    ll=size(lambdaIN)
    if(ll/=lambdaNPlength) then
        if(outputLevel>0) write(*,"(A,I3,A,I3,')')")&
                WarningString('SetLambdaNP:length of lambdaNP(',moduleName),&
            ll,color(') does not match the required (',c_red),lambdaNPlength
        if(outputLevel>0) write(*,*)color('                NOTHING IS DONE!',c_red)
        return
    end if

    lambdaNP=lambdaIN
    call ModelUpdate(lambdaNP)

    if(makeGrid_inKT) then
        call updateGrid_inKT()
    end if

    if(outputLevel>2) write(*,*) 'arTeMiDe.',moduleName,': NPparameters reset = (',lambdaNP,')'

end subroutine uTMDPDF_SetLambdaNP

!!! returns current value of NP parameters
function uTMDPDF_CurrentLambdaNP()
    real(dp),dimension(1:lambdaNPlength)::uTMDPDF_CurrentLambdaNP
    uTMDPDF_CurrentLambdaNP=lambdaNP
end function uTMDPDF_CurrentLambdaNP

!!!!! subroutine that constructs the grid in KT-space
!!!!! I take the TMD and send it to Fourier, and then resend it to the grid...
subroutine updateGrid_inKT()
real(dp)::Q,x
integer::h

call mainKTGrid%MakeGrid(toGrid)

contains

function toFourier(b)
    real(dp),dimension(-5:5) :: toFourier
    real(dp), intent(in) ::b

    toFourier=TMD_ev(x,b,Q,Q**2,abs(h))
end function toFourier

function toGrid(x_in,Q_in,h_in,arraySize1,arraySize2)
    integer,intent(in)::arraySize1,arraySize2
    real(dp),dimension(1:arraySize1,0:arraySize2,-5:5) :: toGrid
    real(dp), intent(in) ::x_in,Q_in
    integer,intent(in)::h_in

    x=x_in
    Q=Q_in
    h=h_in

    toGrid=HankelbyLEVIN%Fourier_array(toFourier)
end function toGrid

end subroutine updateGrid_inKT

!!!!!!!--------------------------- DEFINING ROUTINES ------------------------------------------
!!!!! the names are neutral because these procedures are fed to Fourier transform and other universal subprograms.

!!!!!!! the function that actually returns the uTMDPDF optimal value
function TMD_opt(x,bT,hadron)
  real(dp),dimension(-5:5)::TMD_opt
  real(dp),intent(in) :: x, bT
  integer,intent(in)::hadron

  !!! test boundaries
    if(x>1d0) then
        call Warning_Handler%WarningRaise('Called x>1 (return 0). x='//numToStr(x))
        TMD_opt=0._dp
        return
     else if(x==1.d0) then !!! funny but sometimes FORTRAN can compare real numbers exactly
        TMD_opt=0._dp
        return
    else if(bT>BMAX_ABS) then
        TMD_opt=0._dp
        return
    else if(x<=0) then
        error stop ErrorString('Called x<0. x='//numToStr(x)//' . Evaluation STOP',moduleName)
    else if(bT<0d0) then
        error stop ErrorString('Called b<0. b='//numToStr(bT)//' . Evaluation STOP',moduleName)
    end if

    if(abs(hadron)<10) then
        !!! This is usual hadron
        TMD_opt=uTMDPDF_OPE_convolution(x,bT,abs(hadron))*FNP(x,bT,abs(hadron),lambdaNP)
        if(hadron<0) TMD_opt=TMD_opt(5:-5:-1)
    else
        !!! This is an unusual hadron (all unusual hadrons are derived from hadron 1)
        TMD_opt=uTMDPDF_OPE_convolution(x,bT,1)*FNP(x,bT,1,lambdaNP)
        TMD_opt=PDFforH(TMD_opt,hadron)
    end if

end function TMD_opt
!
!!!!!!!! the function that actually returns the uTMDPDF evolved to (mu,zeta) value
function TMD_ev(x,bt,muf,zetaf,hadron)
    real(dp)::TMD_ev(-5:5)
    real(dp),intent(in):: x,bt,muf,zetaf
    integer,intent(in)::hadron
    real(dp):: Rkernel,RkernelG

    !!!! for an early exit (in this case do not compute evolution factor)
    if(bT>BMAX_ABS) then
      TMD_ev=0._dp
      return
    end if

    if(includeGluon) then
        Rkernel=TMDR_Rzeta(bt,muf,zetaf,1)
        RkernelG=TMDR_Rzeta(bt,muf,zetaf,0)

        TMD_ev=TMD_opt(x,bT,hadron)*&
            (/Rkernel,Rkernel,Rkernel,Rkernel,Rkernel,RkernelG,Rkernel,Rkernel,Rkernel,Rkernel,Rkernel/)

    else
        Rkernel=TMDR_Rzeta(bt,muf,zetaf,1)
        TMD_ev=Rkernel*TMD_opt(x,bT,hadron)
    end if


    !!! forcefully set =0 below threshold
    if(muf<mBOTTOM) then
    TMD_ev(5)=0._dp
    TMD_ev(-5)=0._dp
    end if
    if(muf<mCHARM) then
    TMD_ev(4)=0._dp
    TMD_ev(-4)=0._dp
    end if

end function TMD_ev


!!!!!!! the function that actually returns the uTMDPDF optimal value
function TMD_opt_inKT(x,kT,hadron)
  real(dp),dimension(-5:5)::TMD_opt_inKT
  real(dp),intent(in) :: x, kT
  integer,intent(in)::hadron

  !!! test boundaries
    if(x>1d0) then
        call Warning_Handler%WarningRaise('Called x>1 (return 0). x='//numToStr(x))
        TMD_opt_inKT=0._dp
        return
     else if(x==1.d0) then !!! funny but sometimes FORTRAN can compare real numbers exactly
        TMD_opt_inKT=0._dp
        return
    else if(x<=0) then
        error stop ErrorString('Called x<0. x='//numToStr(x)//' . Evaluation STOP',moduleName)
    else if(kT<0d0) then
        error stop ErrorString('Called kT<0. kT='//numToStr(kT)//' . Evaluation STOP',moduleName)
    end if

    TMD_opt_inKT=HankelbyLEVIN%Fourier_atPoint(toFourier,kT)

    if(hadron<0) TMD_opt_inKT=TMD_opt_inKT(5:-5:-1)

    contains

    function toFourier(b)
        real(dp),dimension(-5:5) :: toFourier
        real(dp), intent(in) ::b
        toFourier=TMD_opt(x,b,abs(hadron))
    end function toFourier

end function TMD_opt_inKT
!
!!!!!!!! the function that actually returns the uTMDPDF evolved to (mu,zeta) value
function TMD_ev_inKT(x,kT,muf,zetaf,hadron)
    real(dp)::TMD_ev_inKT(-5:5)
    real(dp),intent(in):: x,kT,muf,zetaf
    integer,intent(in)::hadron

    !!!! for an early exit
    if(x>=1._dp) then
      TMD_ev_inKT=0._dp
      return
    end if

    TMD_ev_inKT=HankelbyLEVIN%Fourier_atPoint(toFourier,kT)

    if(hadron<0) TMD_ev_inKT=TMD_ev_inKT(5:-5:-1)

    !!! forcefully set =0 below threshold
    if(muf<mBOTTOM) then
    TMD_ev_inKT(5)=0._dp
    TMD_ev_inKT(-5)=0._dp
    end if
    if(muf<mCHARM) then
    TMD_ev_inKT(4)=0._dp
    TMD_ev_inKT(-4)=0._dp
    end if

contains

function toFourier(b)
    real(dp),dimension(-5:5) :: toFourier
    real(dp), intent(in) ::b
    toFourier=TMD_ev(x,b,muf,zetaf,abs(hadron))
end function toFourier

end function TMD_ev_inKT


!!!!!!! the function that actually returns the uTMDPDF evolved to (mu,mu^2) value
!!!!!!! This is exactly what is stored in the grid. So if the grid is built, extract from it.
!!!!!!! The flag "side" (def=none) is used to indicate that the TMD should be taken from a subgrid "side" (for FA or FB in convolution).
!!!!!!! It compares Q and h and if they are the same extract from it. If not, it updates the grid to it.
function TMD_grid_inKT(x,kT,mu,hadron,side)
    real(dp)::TMD_grid_inKT(-5:5)
    real(dp),intent(in):: x,kT,mu
    integer,intent(in)::hadron
    integer,intent(in),optional::side
    logical::fromSubGrid_loc
    integer::hList(1:1),sideToUse

    !!!! check: is the sub-grid extraction needed
    if(present(side) .and. makeGrid_inKT) then
        if(side>2 .or. side<1) error stop ErrorString('Called side/=1,2. side='//numToStr(side)//' . Evaluation STOP',moduleName)
        fromSubGrid_loc=.true.
        !!!!! check that the instance of the grid actually exists in this processor
        !!!!! I do it by checking is the internal variable hList is allocated (since it is allocated upon the creation)
        if(.not.allocated(mainKTGrid_Qlayer(1)%hList)) mainKTGrid_Qlayer(1)=mainKTGrid%CreateFixedQsubGrid()
        if(.not.allocated(mainKTGrid_Qlayer(2)%hList)) mainKTGrid_Qlayer(2)=mainKTGrid%CreateFixedQsubGrid()
    else
        fromSubGrid_loc=.false.
    end if

    !!!!! The case then the extraction is requested from the subgrid:
    !!!!! check if it exists, and correct and fresh. In this case do extraction. Else create first, and then extract
    if(fromSubGrid_loc) then
        !!!! prepare hList
        if(abs(hadron)<10) then
            hList=[abs(hadron)]
        else
            hList=[1]
        end if
        !!!!! here is a trick (to save more time), check is another grid has this data (because for e.g.LHC FA and FB are the same)
        !!!!! check "may be 1 is the same?"
        if((abs(mainKTGrid_Qlayer(1)%Q-mu)<toleranceGEN) .and. any(hList==mainKTGrid_Qlayer(1)%hList) &
            .and. mainKTGrid_Qlayer(1)%version==mainKTGrid%version .and. mainKTGrid_Qlayer(1)%gridReady) then
                sideToUse=1
        !!!!! check "may be 2 is the same?"
        else if ((abs(mainKTGrid_Qlayer(2)%Q-mu)<toleranceGEN) .and. any(hList==mainKTGrid_Qlayer(2)%hList) &
            .and. mainKTGrid_Qlayer(2)%version==mainKTGrid%version .and. mainKTGrid_Qlayer(2)%gridReady) then
                sideToUse=2
        !!!!! if both fail, prepare the grid for requested side and use it
        else
            call mainKTGrid_Qlayer(side)%Update(mu,hList)
            sideToUse=side
        end if

        !!!!! so, at this point, the extraction from grid can be done
        TMD_grid_inKT=PDFforH(mainKTGrid_Qlayer(sideToUse)%Extract(x,kT),hadron)
    !!!! the case of direct extraction from the grid
    else if(makeGrid_inKT) then
        if(abs(hadron)<10) then
            !!!! this is usual hadron
            TMD_grid_inKT=mainKTGrid%Extract(x,kT,mu,abs(hadron))
            if(hadron<0) TMD_grid_inKT=TMD_grid_inKT(5:-5:-1)
        else
            !!!! This is unusual hadron (all unusual hadrons are made from hadron 1)
            TMD_grid_inKT=mainKTGrid%Extract(x,kT,mu,1)
            TMD_grid_inKT=PDFforH(TMD_grid_inKT,hadron)
        end if
    !!!! the default case, with no grid
    else
        TMD_grid_inKT=TMD_ev_inKT(x,kT,mu,mu**2,hadron)
    end if

end function TMD_grid_inKT

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! PRODUCTS FOR DY!!!!!!!!!!!!!!!!!!!!!!
!!! Product of quark*antiquark uTMDPDFs. Slightly faster than just product
! vector (bbar,cbar,sbar,ubar,dbar,g,d,u,s,c,b)
function uPDF_uPDF(x1,x2,bt,muf,zetaf,hadron1,hadron2)
    real(dp),dimension(-5:5)::uPDF_uPDF
    real(dp),intent(in):: x1,x2,bt,muf,zetaf
    integer,intent(in)::hadron1,hadron2
    real(dp):: Rkernel, RkernelG
    real(dp),dimension(-5:5)::tmd1,tmd2

    !!!! for an early exit (in this case do not compute evolution factor)
    if(bT>BMAX_ABS) then
      uPDF_uPDF=0._dp
      return
    end if

    tmd1=TMD_opt(x1,bT,hadron1)
    tmd2=TMD_opt(x2,bT,hadron2)

    ! tmd2 reversed so quark i (hadron1) pairs with antiquark -i (hadron2).
    uPDF_uPDF=tmd1*(tmd2(5:-5:-1))

    !!! the evolution factor is squared because it is a product of two TMDs
    if(includeGluon) then
        Rkernel=TMDR_Rzeta(bt,muf,zetaf,1)**2
        RkernelG=TMDR_Rzeta(bt,muf,zetaf,0)**2

        uPDF_uPDF=uPDF_uPDF*&
            (/Rkernel,Rkernel,Rkernel,Rkernel,Rkernel,RkernelG,Rkernel,Rkernel,Rkernel,Rkernel,Rkernel/)

    else
        Rkernel=TMDR_Rzeta(bt,muf,zetaf,1)**2
        uPDF_uPDF=Rkernel*uPDF_uPDF
    end if

    !!! forcefully set =0 below threshold
    if(muf<mBOTTOM) then
        uPDF_uPDF(5)=0._dp
        uPDF_uPDF(-5)=0._dp
    end if
    if(muf<mCHARM) then
        uPDF_uPDF(4)=0._dp
        uPDF_uPDF(-4)=0._dp
    end if
end function uPDF_uPDF

!!!!!!!! TMM G_{n,n} at (x,mu)
function uTMDPDF_TMM_G(x,mu,hadron)
    real(dp)::uTMDPDF_TMM_G(-5:5)
    real(dp),intent(in):: x,mu
    integer,intent(in)::hadron

    if(mu<muTMM_min) then
        write(*,*) ErrorString("ERROR in KT-moment computation. mu<mu_min:",moduleName),muTMM_min
        error stop
    end if

    uTMDPDF_TMM_G=HankelbyOGATA%Moment_G(F,mu)

    !!! forcefully set =0 below threshold
    if(mu<mBOTTOM) then
    uTMDPDF_TMM_G(5)=0._dp
    uTMDPDF_TMM_G(-5)=0._dp
    end if
    if(mu<mCHARM) then
    uTMDPDF_TMM_G(4)=0._dp
    uTMDPDF_TMM_G(-4)=0._dp
    end if
contains
    function F(b)
    real(dp),dimension(-5:5)::F
    real(dp),intent(in)::b
    F=TMD_opt(x,b,hadron)
    end function F

end function uTMDPDF_TMM_G

!!!!!!!! TMM G_{n+1,n} at (x,mu)
function uTMDPDF_TMM_X(x,mu,hadron)
    real(dp)::uTMDPDF_TMM_X(-5:5)
    real(dp),intent(in):: x,mu
    integer,intent(in)::hadron

    if(mu<muTMM_min) then
        write(*,*) ErrorString("ERROR in KT-moment computation. mu<mu_min:",moduleName),muTMM_min
        error stop
    end if

    uTMDPDF_TMM_X=HankelbyOGATA%Moment_X(F,mu)

    !!! forcefully set =0 below threshold
    if(mu<mBOTTOM) then
    uTMDPDF_TMM_X(5)=0._dp
    uTMDPDF_TMM_X(-5)=0._dp
    end if
    if(mu<mCHARM) then
    uTMDPDF_TMM_X(4)=0._dp
    uTMDPDF_TMM_X(-4)=0._dp
    end if
contains
    function F(b)
    real(dp),dimension(-5:5)::F
    real(dp),intent(in)::b
    F=TMD_opt(x,b,hadron)
    end function F

end function uTMDPDF_TMM_X

end module uTMDPDF
