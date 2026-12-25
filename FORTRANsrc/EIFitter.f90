!=================================
Subroutine EI_Fitter(X, Time_width, Space_Spread)
!   Use method of steepest descent by calling routine PRAXIS
    !use constants, only : dp
!  v13: Introduce a dynamic search window based on the covariance matrix 'SpaceCov'
!        - Window is implemented as a parabolic multiplier normalized to unity and is zero
!           at a certain multiple of the search window. This factor is named 'SearchRangeFallOff',
!           implemented in 'ReImAtMax'.
!  v13: 'SpaceCov' is updated after each fit, either by the new covariance matrix, or by reducing the old one.
    ! v17 : offset in Nr_TimeOffset reduced by 1 in nvar
!
    use constants, only : dp
    use FitParams, only : FitParam, N_FitPar, N_FitStatTim, N_FitStatTim, Fit_PeakNrTotal, Nr_TimeOffset, N_FitPar_max
    use FitParams, only : X_Offset, WriteCalib, FitQual
    use DataConstants, only : RunMode
    use Interferom_Pars, only :  N_Smth, N_fit, Nr_IntFerMx, Nr_IntferCh ! the latter gives # per chunk
    !use DataConstants, only : ChunkNr_dim, Production
    use Interferom_Pars, only : Cnu_p0, Cnu_t0, Cnu_p1, Cnu_t1, IntfNuDim, AntPeak_OffSt
    use ThisSource, only :  PeakNr, PeakNrTotal, ChunkNr, PeakPos, sourcepos, PeakChiSQ
    Implicit none
    real ( kind = 8 ), intent(inout) :: X(N_FitPar_max)
    Real(dp), intent(in) :: Time_width
    Real(dp), intent(inout) :: Space_Spread(1:3)
    integer ( kind = 4 ) :: i, j, k
    integer :: v_dim, i_chunk, error
    integer ( kind = 4 ) :: nvar    ! number of parameters
    integer ( kind = 4 ) :: meqn  ! Number of data points to fit
    integer ( kind = 4 ) iv(60+N_FitPar_max)
    external CompareEI  ! subroutine that compares FitFunction to Data
    external ufparm  ! Dummy external routine
    integer ( kind = 4 ) :: uiparm(1)    ! Not really used
    real ( kind = 8 ) :: urparm(1)    ! Not really used
    real ( kind = 8 ),allocatable :: v(:) !  in NL@SOL: real ( kind = 8 ) v(93 + n*p + 3*n + (p*(3*p+33))/2)
    integer ( kind = 4 ) :: prin, NF
    Integer :: i_peak, IntfBase
    Real(dp) :: Chi2_start, Chi2StopRatio=1.0
    !
    !
    !  Nr_TimeOffset = the number of antenna/station timings that are to be fitted
    !  PeakNrTotal   = number of pulses to be fitted
    !  N_FitPar      =  ??
    !write(2,*) 'N_FitPar', N_FitPar,X_Offset(N_FitPar)
    nvar=X_Offset(N_FitPar)-1  ! total number of parameters that are fitted
    !Call RFTransform_su(2*IntfNuDim)          !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    !
    Meqn=0          ! total number of data-points that enter in the chi^2 search
    N_fit=N_Smth/2+1   ! number of samples on each side of pulse to be included in fitting
    !
    Do i_Peak=1,PeakNrTotal
      i_chunk=ChunkNr(i_Peak)
      IntfBase= Peakpos(i_Peak) - IntfNuDim
      Meqn = Meqn + Nr_IntFerCh(i_chunk)*2*(1+2*N_fit)     ! number of equations
      !Write(2,*) 'i_Peak:',i_Peak
      Call EI_PolSetUp(Nr_IntFerCh(i_chunk), IntfBase, i_chunk, SourcePos(:,i_Peak), AntPeak_OffSt(1,i_Peak), &
         Cnu_p0(0,1,i_peak), Cnu_t0(0,1,i_peak), Cnu_p1(0,1,i_peak), Cnu_t1(0,1,i_peak) )
    EndDo
    !
    v_dim=93 + Meqn*nvar + 3*Meqn + nvar*(3*nvar+33)/2
    !write(*,*) 'Meqn=',Meqn,nvar,Nr_Corr(0,1),Nr_Corr(1,1),i,k
    !write(2,*) 'Nr_TimeOffset:',Nr_TimeOffset,N_FitPar,N_FitStatTim,Fit_PeakNrTotal,k
    write(2,*) 'Fitting statistics: nvar=',nvar,', Meqn=',Meqn,', buffer size=',v_dim
    allocate( v(v_dim) )
    NF=-1
    call CompareEI ( meqn, nvar, x, NF, v, uiparm, urparm, ufparm )
    !
    Chi2_start=SUM(PeakChiSQ(1:PeakNrTotal))/PeakNrTotal
    write(2,*) 'mean chi^2=',Chi2_start
    !Time_width=2.  ! [samples]
    !Space_Spread(1:3)=0. ! Time_width*(/ 1.d0,1.d0,3.d0 /)     ![m]
1   Continue
    If(Time_width.gt.0.) Then
      Call EISource2X_Stoch(X,Time_width, Space_Spread)  ! Zeros FitTimeOffsetsndIf
    EndIf
    !
    call dfault( iv, v)
    iv(1) = 12 ! 12= do not call dfault again
    iv(14) = 0 ! 1: means print a covariance matrix at the solution.
    iv(15) = 0 ! if = 1 or 2, then a finite difference hessian approximation h is obtained.
               ! if =0 nothing is done
               ! if positive: with step sizes determined using v(delta0=44), a multiplicative factor)
               ! If negative: then only function values are used with step sizes determined using v(dltfdc=40)
    iv(19) = 0 ! controls the number and length of iteration summary lines printed
    iv(21) = 0 !2 ! is the output unit number on which all printing is done.
    iv(22) = 0!1 ! print out the value of x returned (as well as the corresponding gradient and scale vector d).
    iv(23) = 1 ! print summary statistics upon returning.
    iv(24) = 0 ! print the initial x and scale vector d
    v(32) =1.d-4 ! is the relative function convergence tolerance
    v(40) =1.40d-3 ! the step size used when computing the covariance matrix when iv(covreq=15) = -1 or -2, step size = v(dltfdc=40) * max(abs(x(i)), 1/d(i))
   ! v(44) =1.d-3 ! the factor used in choosing the finite difference step size used in computing the covariance matrix when
                !    iv(covreq=15) = 1 or 2, step size = v(delta0=44) * max(abs(x(i)), 1/d(i)) * sign(x(i))
    !
    ! iv(nfcall)... iv(6) is the number of calls so far made on calcr (i.e.,
    !             function evaluations, including those used in computing
    !             the covariance).
    ! iv(mxfcal)... iv(17) gives the maximum number of function evaluations
    !             (calls on calcr, excluding those used to compute the co-
    !             variance matrix) allowed.  if this number does not suf-
    !             fice, then nl2sol returns with iv(1) = 9.  default = 200.
    ! iv(mxiter)... iv(18) gives the maximum number of iterations allowed.
    !             it also indirectly limits the number of gradient evalua-
    !             tions (calls on calcj, excluding those used to compute
    !             the covariance matrix) to iv(mxiter) + 1.  if iv(mxiter)
    !             iterations do not suffice, then nl2sol returns with
    !             iv(1) = 10.  default = 150.
   iv(18)=120
   !  iv(26) if (iv(covmat) is positive, then the lower triangle of the covariance matrix is stored rowwise in v starting at
   !             v(iv(covmat)).  if iv(covmat) = 0, then no attempt was made.
    ! iv(nfcov).... iv(40) is the number of calls made on calcr when
    !             trying to compute covariance matrices.
    ! iv(ngcall)... iv(30) is the number of gradient evaluations (calls on
    !             calcj) so far done (including those used for computing
    !             the covariance).
    ! iv(ngcov).... iv(41) is the number of calls made on calcj when
    !             trying to compute covariance matrices.
    ! iv(niter).... iv(31) is the number of iterations performed.
    !
   if((nvar .gt. 0) .and. (meqn .gt. nvar)) then   ! otherwise the system is underdetermined
         !NF=-1
         !call CompareCorrTime ( meqn, nvar, x, NF, v, uiparm, Jacobian, ufparm )
         ! subroutine nl2sno ( n, p, x, calcr, iv, v, uiparm, urparm, ufparm, error )
         !    CALCR must be declared external in the calling program.
         !    It is invoked by
         !      call calcr ( n, p, x, nf, r, uiparm, urparm, ufparm )
         !    When CALCR is called, NF is the invocation count for CALCR.  It is
         ! uiparm... (input) user integer ( kind = 4 ) parameter array passed without
         ! change to calcr and calcj.
         !
         ! urparm... (input) user floating-point parameter array passed without
         !                  change to calcr and calcj.
         !
         ! ufparm... (input) user external subroutine or function passed without
         !                  change to calcr and calcj.
         error=0
         call nl2sno ( meqn, nvar, X, CompareEI, iv, v, uiparm, urparm, ufparm, error )
         !
         If(error.ge.10) then
            write(2,*) 'parameter in "nl2itr" is NaN, error=', error,X(1)
            error=10
            goto 9
         endif
         If(error.gt.0) then
            write(2,*) 'endless loop in NL2SOL truncated'
            goto 9
         endif
         !
         !Write(*,*) 'end nl2sol'
         FitQual=2*v(10)/(meqn-nvar)
          write(2,"('Result, chi^2/ndf=',F9.2)", ADVANCE='NO') FitQual
          write(*,"('chi^2/ndf=',F9.2)") FitQual
          write(2,"(', # of fie calls=',i3,' and # of iterations=',i3)") iv(6),iv(31)
   endif
   NF=-1
   call CompareEI ( meqn, nvar, x, NF, v, uiparm, urparm, ufparm )
   Call EI_PrntFitPars(X)
   !N_fit=-1
9  Continue
    !
    If(error.gt.0) Then
      WriteCalib=.false.
      goto 8
    EndIf
    If(Time_width.gt.0.) Then
      write(2,*) 'mean chi^2 start and after=',Chi2_start, SUM(PeakChiSQ(1:PeakNrTotal))/PeakNrTotal
      If(SUM(PeakChiSQ(1:PeakNrTotal))/PeakNrTotal .gt. Chi2StopRatio*Chi2_start ) Then
      !If(.not. any(X( 1:X_Offset(N_FitStatTim)-1 ) .gt. Time_width/2.)) Then
         !WriteCalib=.false.
         Space_Spread(1:3)=0.0
         write(2,"(50(' ='))")
         Flush(unit=2)
         Goto 1  ! for a continuous loop to try to improve the fit using stochastic deviations
      EndIf
    EndIf
    Do i_Peak=1,PeakNrTotal
      Call EI_PolarizPeak(i_Peak)
      !If(RunMode.eq.8) Then   ! Interferometric Peakfitting mode
      !   Call WriteInterfRslts(i_Peak)
      !EndIf
    Enddo
8  Continue
    Deallocate( v )
    N_fit=-1
    !Call DAssignFFT
    !
    !Call EI_PrntFitPars(X)
    Return
    !
End Subroutine EI_Fitter
!=================================================
!=================================================
Subroutine CompareEI( meqn, nvar, X, nf, R, uiparm, urparm, ufparm )
    use constants, only : dp,sample,c_mps
    use DataConstants, only : Ant_nrMax  !Station_nrMax,
    use ThisSource, only :  SourcePos, PeakNrTotal, PeakPos, ChunkNr, PeakChiSQ, ExclStatNr
    use Interferom_Pars, only : Cnu_p0, Cnu_t0, Cnu_p1, Cnu_t1,  N_fit, AntPeak_OffSt, Chi2pDF
    Use Interferom_Pars, only : IntfNuDim, IntFer_ant, Nr_IntFerMx, Nr_IntferCh ! the latter gives # per chunk
    use Chunk_AntInfo, only : Ant_Stations, Ant_pos
    use Chunk_AntInfo, only : Unique_StatID, Nr_UniqueStat, Ant_IDs, Unique_SAI, Tot_UniqueAnt
    use FitParams, only : N_FitPar, N_FitStatTim, FitParam, X_Offset
    use FitParams, only : Fit_TimeOffsetStat, Fit_TimeOffsetAnt, Fit_AntOffset, FullAntFitPrn
    use StationMnemonics, only : Station_ID2Mnem
!*****************************************************************************80
!
!  Discussion:
!    Given the value of the vector X, this routine computes the value of the residues R=(t_measured-t_X) used for
!     chi^2 fitting of source positions and antenna timing calibration for LOFAR Lightning Imaging
!  Modified:
!    August 2019
!  Author:
!    Olaf Scholten
!
!  Parameters:
!    Input, integer ( kind = 4 ) MEQN, the number of functions.
!    Input, integer ( kind = 4 ) NVAR, the number of variables.
!    Input, real ( kind = 8 ) X(NVAR), the current value of the variables.
!    Input, integer ( kind = 4 ) NF, the number of times the residual routine
!       has been called so far.
!    Output, real ( kind = 8 ) R(MEQN), the residual vector, that is, the
!       value of the functions for the given input value of the variables.
!    Input, integer ( kind = 4 ) UIPARM(*), a user array.
!    Input, real ( kind = 8 ) URPARM(*), a user array.
!    Input, external UFPARM, an external reference to a user subroutine
!       or function.
!   v6: account for noise-error in the pulse of the reference antenna by a constant offset
!   v7: account for timing off-set to be fitted per antenna
!
  implicit none
    real ( kind = 8 ), intent(in) :: X(1:nvar)
  integer ( kind = 4 ), intent(in) :: meqn
  integer ( kind = 4 ), intent(in) :: nvar
  integer ( kind = 4 ), intent(in) :: nf
  real ( kind = 8 ), intent(out) :: R(meqn)
  external ufparm
  integer ( kind = 4 ), intent(in) :: uiparm(*)
  real ( kind = 8 ), intent(out) :: urparm(*)
  !real ( kind = 8 ) :: D1,D2,Rns
  Real(dp) :: FitDelay(1:Ant_nrMax)
  Real(dp) :: DelChi(-N_fit:+N_fit,1:2*Nr_IntFerMx)
    !
    integer :: j, i_SAI, i_eqn, i_stat, i_ant, i_Peak, i_chunk, Station_ID, j_IntFer, Antenna_SAI, Outpt
    !Character(len=6) :: Station_Mnem
    Character(len=9) :: Label
    !
    Outpt=0
    if(NF.lt.0) Outpt=1
    !
    Call EIX2Source(X)
    !write(2,*) 'X', X(1:5)
    !
    i_eqn=0
    !if(nvar.eq.1) write(*,*) 'X_p',X_p
    Do i_Peak=1,PeakNrTotal
        i_chunk=ChunkNr(i_peak)
        !
         Do j_IntFer=1,Nr_IntferCh(i_chunk)
            i_ant=IntFer_ant(j_IntFer,i_chunk)
            Station_ID = Ant_Stations(i_ant,i_chunk)
            Antenna_SAI= 1000*Ant_Stations(i_ant,i_chunk) + Ant_IDs(i_ant,i_chunk)
            !write(*,*) 'j_corr=',j_corr,Antenna_SAI
            Do i_stat=1, Nr_UniqueStat      ! Get station number from the Unique_StatID list
                If(Unique_StatID(i_stat).eq. Station_ID) exit
            enddo
            !if(nvar.eq.1) write(*,*) j_corr,i_ant, Station_ID, Antenna_SAI
            !if(prn) write(2,*) 'Unique_StatID(i_stat):',Unique_StatID(i_stat),Station_ID,i_stat
            FitDelay(i_ant)=Fit_TimeOffsetStat(i_stat)
            FitDelay(i_ant+1)=Fit_TimeOffsetStat(i_stat)
            If(Fit_AntOffset) then
               Do i_SAI=Tot_UniqueAnt(i_stat-1)+1,Tot_UniqueAnt(i_stat)      ! Get antenna number from the Unique_Antennas list
                   If(Unique_SAI(i_SAI).eq. Antenna_SAI) exit
               enddo
               !If(FullAntFitPrn) write(2,*) 'StatFineOff',i_SAI,Antenna_SAI,StatFineOff,Fit_TimeOffsetAnt(i_SAI)
               FitDelay(i_ant)=FitDelay(i_ant) + Fit_TimeOffsetAnt(i_SAI)
               FitDelay(i_ant+1)=FitDelay(i_ant+1) + Fit_TimeOffsetAnt(i_SAI+1)
            endif
         Enddo
         write(Label,"(' Peak',i3)") i_Peak
         Call EI_PolGridDel(Nr_IntFerCh(i_chunk), FitDelay, IntfNuDim, i_chunk, SourcePos(1,i_peak), AntPeak_OffSt(1,i_Peak), &
               Cnu_p0(0,1,i_peak), Cnu_t0(0,1,i_peak), Cnu_p1(0,1,i_peak), Cnu_t1(0,1,i_peak), &
               Outpt, DelChi, Label, ExclStatNr(:,i_peak) )
         PeakChiSQ(i_peak) = Chi2pDF
           !
         Do j=-N_fit,N_fit
            Do j_IntFer=1,Nr_IntFerCh(i_Chunk)   ! Loop over selected antennas
               i_eqn=i_eqn+2
               R(i_eqn-1)=DelChi(j,2*j_IntFer-1)
               R(i_eqn)=DelChi(j,2*j_IntFer)
            Enddo
         Enddo
   EndDo
   !write(2,"(I4,A,20F10.4)") nf, ', chi^2:', PeakChiSQ(1:PeakNrTotal)
    !val=sum(ChiSq)
    !If(prn) Write(2,*) ' total chisq ',sum(ChiSq),(sum(ChiSq(:,i_Peak)),i_Peak=1,PeakNrTotal)
    !stop  'CompareCorrTime'
    !
    ! If(N_FitStatTim .gt. 0) stop
    !OPEN(UNIT=4,STATUS='unknown',FILE=trim(FileFitResult)//'.dat' ) !'plot/FitResult.dat')
    !write(4,"('!CoreDist[m], phi[rad]',3x,'I',11x,'I_calc',8x,'sigma_I',7x,&
    !    'Q',9x,'Q_calc',4x,'sigma_Q',3x,'U',9x,'U_calc',4x,'sigma_U',3x,'V',9x,'V_calc',4x,'sigma_V')")
    !close(unit=4)
    return
End Subroutine CompareEI
!==================================================
!-----------------------------------------------
Subroutine EI_PolGridDel(Nr_IntFer, FitDelay, i_sample, i_chunk , VoxLoc, AntPeak_OffSt, &
            Cnu_p0, Cnu_t0, Cnu_p1, Cnu_t1, Outpt, DelChi, Label, ExclStat)
   ! Needs: Ant_RawSourceDist as used when reading in data (when fitted time-shifts = 0)
   !alculates: 1) trace in frequency space for even and odd antennas symmetrically around
   !  calculated pulse time (based on suggested source time and position) for each antenna pair
   !           2) noise background level for each antenna, needed for chi^2 calculation
   !Purpose: to be used in interferometry calculation for a voxel in the vicinity of the
   !  guessed source and with fitted antenna timings
   ! i_s=i_sample=IntfLead + 1+i_slice*N_smth
   ! i_sample is the central sample for wrapping the smooth window, counten for the time-subtrace of length=2*IntfNuDim.
   !--------------------------------------------
   use constants, only : dp, pi, ci
   use DataConstants, only : DataFolder, OutFileLabel
   use Chunk_AntInfo, only : Ant_Stations, Ant_IDs, Ant_nr, Ant_pos
   use Interferom_Pars, only :  Nr_IntFerMx, Nr_IntferCh ! the latter gives # per chunk
   Use Interferom_Pars, only : IntFer_ant, N_fit, N_smth, smooth, TIntens_pol
   Use Interferom_Pars, only : StI, StI12, StQ, StU, StV, StI3, StU1, StV1, StU2, StV2, P_un, P_lin, P_circ
   Use Interferom_Pars, only : dStI, dStI12, dStQ, dStU, dStV, dStI3, dStU1, dStV1, dStU2, dStV2, Chi2pDF
!   use ThisSource, only : ExclStatNr
   ! use AntFunCconst, only : Freq_min, Freq_max,Ji_p0,Ji_t0,Ji_p1,Ji_t1 , Gain  !J_0p,J_0t,J_1p,J_1t,
   use GLEplots, only : GLEplotControl
   use Interferom_Pars, only :IntfNuDim, dnu, inu1, inu2, MakeCurtainPlot
   use FFT, only : RFTransform_CF, RFTransform_CF2CT
   use StationMnemonics, only : Statn_ID2Mnem !, Station_ID2Mnem
   Use Interferom_Pars, only : Power3, Power5, Chi2Mean
   Use Interferom_Pars, only : SetBeamingWeight

   Implicit none
   Integer, intent(in) :: Nr_IntFer, i_sample,i_chunk, ExclStat(1:30)
   Real(dp), intent(in) :: VoxLoc(1:3)
   Real(dp), intent(in) :: FitDelay(*), AntPeak_OffSt(*)
   Complex(dp), intent(in) :: Cnu_p0(0:IntfNuDim,Nr_IntFer), Cnu_p1(0:IntfNuDim,Nr_IntFer)
   Complex(dp), intent(in) :: Cnu_t0(0:IntfNuDim,Nr_IntFer), Cnu_t1(0:IntfNuDim,Nr_IntFer)
   Integer, intent(in) :: Outpt ! <=0: minimal ; =1: 1line ; =2: chi^2 info to files
   Character(len=8), intent(in) :: Label
   Real(dp), intent(out) :: DelChi(-N_fit:N_fit,*)
   Real(dp) :: Power_p(1:Nr_IntFer), Power_t(1:Nr_IntFer)
   complex(dp), parameter :: ipi=ci*pi
   integer :: i_ant, j_IntFer, i, j, i_freq, i_nu, m, n, i_s, n_s, N_chi
   Real(dp) :: Vec_p(1:3), Vec_t(1:3), Ras(1:3),  p_CR(1:3), t_CR(1:3)
   Real(dp) :: NEh2CR(1:3,1:3) ! NEh to Core-Radial Basis; NEh2VHR(NEh,VHR)
   Real(dp) :: HorDist, Thet_r ,Phi_r, dfreq, D, W, W_p, W_t, nu
   Real(dp) :: thet_d, Phi_d  ! AntSourceD(1:Nr_IntFer),
   Complex(dp) :: Sp, St
   Complex(dp) :: FTime_CR(1:2*IntfNuDim,1:3), Fnu_CR(0:IntfNuDim,1:3)
   Complex(dp) :: Phase_0, dPhase_0, Phase_1, dPhase_1, nu_p(0:IntfNuDim), nu_t(0:IntfNuDim)
   Real(dp) :: RDist, dt_AntPix_0, dt_AntPix_1, sw, sw1, swD, swD1
   Real(dp) :: AMat(1:3,1:3), Ai(1:3,1:3), Cur2E(1:3,1:3)
   Complex :: Stk(3,3), AiF(1:3)
   Real(dp) :: Esq_ak, FdotI
   Real(dp) :: St8
   logical :: TestCh2
   !Real(dp) :: D_a(1:Nr_IntFer), Ph_a(1:Nr_IntFer)   ! just for printing & plotting
   !Real(dp) :: TestW_p(1:Nr_IntFer), TestW_t(1:Nr_IntFer)   ! just for printing & plotting
   Real(dp) :: wap_CR(1:3,1:Nr_IntFer), wat_CR(1:3,1:Nr_IntFer)  ! weighted p and t directions in polarization basis (_CR)
   Complex(dp) :: wEnu_p(0:IntfNuDim), wEnu_t(0:IntfNuDim)
   Complex(dp) :: wETime_p(1:2*IntfNuDim), wETime_t(1:2*IntfNuDim),Mod_p,Mod_t
   Complex(dp) :: wEtime_ap(-N_smth:N_smth,1:Nr_IntFer), wEtime_at(-N_smth:N_smth,1:Nr_IntFer) ! weighted E fields, time dependent
   Complex(dp) :: wEtime_Mp(-N_smth:N_smth,1:Nr_IntFer), wEtime_Mt(-N_smth:N_smth,1:Nr_IntFer) ! weighted E fields, time dependent, model
   Real(dp) :: dChi_ap(1:Nr_IntFer), dChi_at(1:Nr_IntFer)
   Real(dp) :: AveAmp_ap(1:Nr_IntFer), AveAmp_at(1:Nr_IntFer)
   !Complex(dp) :: SumDiff, SumSq, Del_p, Del_t
   Real(dp) :: SumDiff, SumSq, Del_p, Del_t
   character(len=8) :: txt
   CHARACTER(LEN=60) :: GLE_file

!   Real(dp) :: QPulse_s(1:Nr_UniqueStat,1:2)
!   Real(dp) :: AvMS_s(1:Nr_UniqueStat,1:2), ApS ! average antennas per station
!   Integer :: Nr_s(1:Nr_UniqueStat)


   !
   TestCh2=.false.
   If(Outpt.ge.2) Then
      TestCh2=.true.
   EndIf
   !write(2,*) '!EI_PolGridDel:Outpt', Outpt, TestCh2
   ! Basis for Stokes parameters
   Call CoreRadCoordinates(VoxLoc,NEh2CR)
   !
   wEnu_p(:)=0.
   wEnu_t(:)=0.
   i_s=i_sample
   Fnu_CR(:,:)=0.
   AMat(:,:)=0.
   Cur2E(:,:)=0.
   SumSq=0.
   SumDiff=0.
   Do j_IntFer=1,Nr_IntFer   ! Loop over selected antennas
      !  Get interferometry phase shifts
      i_ant=IntFer_ant(j_IntFer,i_chunk)
      Call RelDist(VoxLoc(1),Ant_pos(1,i_ant,i_chunk),RDist)
      dt_AntPix_0 =Rdist - AntPeak_OffSt(i_ant) + FitDelay(i_ant)
      dt_AntPix_1 =Rdist - AntPeak_OffSt(i_ant+1) + FitDelay(i_ant+1)
      dphase_0 = exp(-ipi*dt_AntPix_0 /IntfNuDim)
      dphase_1 = exp(-ipi*dt_AntPix_1 /IntfNuDim)
      Phase_0 =exp(-ipi*dt_AntPix_0 *inu1/IntfNuDim)
      Phase_1 =exp(-ipi*dt_AntPix_1 *inu1/IntfNuDim)
      !
      Call SetBeamingWeight(j_IntFer,i_chunk, VoxLoc, sw, swD, Thet_d, Phi_d, Vec_p, Vec_t, Cur2E)
      !
      If(ANY(ExclStat(:)==Ant_Stations(i_ant,i_chunk))) then
         Do i=1,3  ! convert t&p orientations from (NEh) to polar base
            wap_CR(i,j_IntFer)=0.
            wat_CR(i,j_IntFer)=0.
         Enddo
         Do j=-N_smth,N_smth
            wEtime_ap(j,j_IntFer)=0.
            wEtime_at(j,j_IntFer)=0.
         Enddo
         write(2,*) '!!ExclStat:',Ant_Stations(i_ant,i_chunk),j_IntFer
         cycle
      EndIf
      !
      !First index in NEh2CR is the old (NEh) basis, second the Core-Radial (N.B. Not the new (alpha_i) one)
      Do i=1,3  ! convert t&p orientations from (NEh) to Core-Radial
         wap_CR(i,j_IntFer)=SUM( NEh2CR(:,i)*Vec_p(:) )*sw     ! sw=swD/D
         wat_CR(i,j_IntFer)=SUM( NEh2CR(:,i)*Vec_t(:) )*sw
      Enddo
      !
      Do i_nu=inu1,inu2   ! Increment frequency spectrum with the spectrum from this antenna
         wEnu_p(i_nu) = (Cnu_p0(i_nu,j_IntFer) *phase_0 + Cnu_p1(i_nu,j_IntFer)*phase_1) * swD
         wEnu_t(i_nu) = (Cnu_t0(i_nu,j_IntFer) *phase_0 + Cnu_t1(i_nu,j_IntFer)*phase_1) * swD  ! contains gain
         Fnu_CR(i_nu,:)=Fnu_CR(i_nu,:) + ( wap_CR(:,j_IntFer)* wEnu_p(i_nu) + wat_CR(:,j_IntFer)* wEnu_t(i_nu) )
         phase_0 =phase_0 *dphase_0
         phase_1 =phase_1 *dphase_1
      Enddo
      !
      Do i=1,3
         Do j=1,3  ! a single factor "distance" since the other is already included in W (as in W_p & W_t)
            AMat(i,j)=AMat(i,j)+ wap_CR(i,j_IntFer)*wap_CR(j,j_IntFer) + wat_CR(i,j_IntFer)*wat_CR(j,j_IntFer)
         Enddo
      Enddo
      !
      Call RFTransform_CF2CT(wEnu_p(0),wETime_p(1) ) !time trace measured E-field for antenna pair
      Call RFTransform_CF2CT(wEnu_t(0),wETime_t(1) )
      Do j=-N_smth,N_smth ! copy for later use
         wEtime_ap(j,j_IntFer)=wETime_P(i_s+j)  !time trace measured E-field for antenna pair
         wEtime_at(j,j_IntFer)=wETime_t(i_s+j)
      Enddo
      !
   Enddo     ! j_IntFer=1,Nr_IntFer   ! Loop over selected antennas
   !
 !  write(2,*) '!Cur2E:', Cur2E   ! In NEh basis
 !  write(2,*) '!AMAT :', AMAT    ! In Core-Radial cartesian basis
 !  Do i=1,3
 !  Do j=1,3
 !     Ai(i,j)=SUM( NEh2CR(:,i)*Cur2E(:,j) )
 !     EndDo
 !  EndDo
 !  Do i=1,3
 !  Do j=1,3
 !     Cur2E(i,j)=SUM( NEh2CR(:,j)*Ai(i,:) )
 !     EndDo
 !  EndDo
 !  write(2,*) '!Cur2E:', Cur2E   ! Transformed to Core-Radial basis now
 !    !verified that the two way of calculating give identical results.
   !
   Call matinv3(AMat, Ai)
   Do m=1,3  ! convert to time
      Call RFTransform_CF2CT(Fnu_CR(0,m),FTime_CR(1,m) )  ! in PolarBase, summed over all antennas
   Enddo
   !
   Stk(:,:)=0.
   FdotI=0.
   SumSq=0.
   If(TestCh2) then
      !  needed for making refined chi^2 analysis
      Power_p(:)=0.
      Power_t(:)=0.
      AveAmp_ap(:)=0.
      AveAmp_at(:)=0.
      !write(2,*) '!EI_PolGridDel:N_fit, N_smth', N_fit, N_smth
   EndIf    ! If(TestCh2)
   !
   If(N_fit.gt.0) then
      N_s=N_fit
      DelChi(-N_s:N_s,1:2*Nr_IntFer) = 0.
   Else
      N_s=N_smth
      Do j=-N_s,-1 ! fold time-dependence with smoothing function
         If(smooth(j).gt. 0.) exit
      EndDo
      N_s=-j
   EndIf
   !
   dChi_ap(:)=0.  ;     dChi_at(:)=0.  ; N_chi=0
   Do j=-N_s,N_s ! fold time-dependence with smoothing function
      Do m=1,3  ! convert to time
         AiF(m)=SUM( Ai(m,:)*FTime_CR(i_s+j,:) )
         TIntens_pol(m,j)=Abs(AiF(m))**2  !  Intensity trace for different pol directions as seen at the core, For use in "ATRID_Option"
      Enddo
      If(smooth(j).le. 0.) cycle
      N_chi=N_chi+1
      !write(2,*) 'FTime_CR(i_s+j,:)',i_s,j,FTime_CR(i_s+j,:), Ai(1,1),'aif:', aif(:)
      !flush(unit=2)
      FdotI=FdotI + smooth(j)*Real( SUM( FTime_CR(i_s+j,:)*Conjg(AiF) ) )  ! Imag is zero
      Do m=1,3
         Do n=1,3
            Stk(m,n)= Stk(m,n) + smooth(j)*AiF(m)*Conjg(AiF(n))
         Enddo
      Enddo
      W=smooth(j)*N_smth  ! to compensate the averaging in the smoothing fie and to get the value per degr-of-freedm
      Do j_IntFer=1,Nr_IntFer   ! Loop over selected antennas
      !   Del_p = ABS( wEtime_ap(j,j_IntFer) -SUM( wap_CR(:,j_IntFer)*AiF(:) ) ) ! true difference (measured-calculated)for this antenna
      !   Del_t = ABS( wEtime_at(j,j_IntFer) -SUM( wat_CR(:,j_IntFer)*AiF(:) ) )
      ! NB should absolute difference be fitted or the real part?
         Mod_p=SUM( wap_CR(:,j_IntFer)*AiF(:) ) ! weighted model E-field !Check with simulation
         Mod_t=SUM( wat_CR(:,j_IntFer)*AiF(:) )
         Del_p = Real( wEtime_ap(j,j_IntFer) - Mod_p ) ! true difference (measured-calculated)for this antenna
         Del_t = Real( wEtime_at(j,j_IntFer) - Mod_t )
         W_p=Mod_p*conjg(Mod_p) + wEtime_ap(j,j_IntFer)*conjg(wEtime_ap(j,j_IntFer))
         W_t=Mod_t*conjg(Mod_t) + wEtime_at(j,j_IntFer)*conjg(wEtime_at(j,j_IntFer))
         If(W_p .le. 0.0 .or. W_t.le.0.) Then
            W_p=0.
            W_t=0.
         Else
            W_P=W*14./sqrt(W_p)   ! Assuming noise is at an amplitude of 100, sqrt(200)=~ 14.
            W_t=W*14./sqrt(W_t)
            !write(2,*) 'sqrt(SumSq) .le.0.0:', j, j_IntFer,Del_p, Del_t,Mod_p, Mod_t
         EndIf
         !dChi_ap(j_IntFer)=dChi_ap(j_IntFer) + W* Del_p**2 ! wEtime_ap(j,j_IntFer) * Conjg( Del_p  ) ! Imag is zero ??
         !dChi_at(j_IntFer)=dChi_at(j_IntFer) + W* Del_t**2 ! wEtime_at(j,j_IntFer) * Conjg( Del_t  ) ! Imag is zero ??
         dChi_ap(j_IntFer)=dChi_ap(j_IntFer) + W_p* Del_p**2 ! wEtime_ap(j,j_IntFer) * Conjg( Del_p  ) ! Imag is zero ??
         dChi_at(j_IntFer)=dChi_at(j_IntFer) + W_t* Del_t**2 ! wEtime_at(j,j_IntFer) * Conjg( Del_t  ) ! Imag is zero ??
         ! SumDiff=SumDiff+ sqrt(W)*(Del_p + Del_t)
         If(N_fit.gt.0) Then
            DelChi(j,2*j_IntFer-1)=sqrt(W_p)*Del_p  ! Quantity used in NL2SOL to find optimum
            DelChi(j,2*j_IntFer)  =sqrt(W_t)*Del_t  ! Quantity used in NL2SOL to find optimum
         EndIf
         If(TestCh2) then
            Power_p(j_IntFer)=Power_p(j_IntFer) + W_p*ABS(wEtime_ap(j,j_IntFer))**2
            Power_t(j_IntFer)=Power_t(j_IntFer) + W_t*ABS(wEtime_at(j,j_IntFer))**2
            AveAmp_ap(j_IntFer)=AveAmp_ap(j_IntFer) + W_p*ABS(Mod_p)**2 ! sqrt(W)*ABS(wEtime_ap(j,j_IntFer))
            AveAmp_at(j_IntFer)=AveAmp_at(j_IntFer) + W_t*ABS(Mod_t)**2 ! sqrt(W)*ABS(wEtime_at(j,j_IntFer))
            wEtime_Mp(j,j_IntFer)=SUM( wap_CR(:,j_IntFer)*AiF(:) )
            wEtime_Mt(j,j_IntFer)=SUM( wat_CR(:,j_IntFer)*AiF(:) )
            !write(2,*) '!EI_PolGridDel, power', j_IntFer, Power_p(j_IntFer), W_p, wEtime_ap(j,j_IntFer)
         EndIf
      Enddo ! j_IntFer=1,Nr_IntFer   ! Loop over selected antennas
      !write(2,*) 'j',j,smooth(j), Del_p, Del_t,AiF(1), FdotI
      !write(2,*) 'EI_PolGridDel: Outpt', Outpt,  TestCh2
      !flush(unit=2)
   Enddo  ! j=-N_s,N_s ! fold time-dependence with smoothing function
   dChi_ap(1:Nr_IntFer)=dChi_ap(1:Nr_IntFer)/N_chi  ! (2*N_s+1.)
   dChi_at(1:Nr_IntFer)=dChi_at(1:Nr_IntFer)/N_chi  ! (2*N_s+1.)
   SumSq=SUM(dChi_ap(1:Nr_IntFer)) +SUM(dChi_at(1:Nr_IntFer)) ! smooth(j)* (Del_p**2 + Del_t**2) ! True contribution to chi^2 from this antenna
   Chi2pDF=SumSq/(2.*Nr_IntFer)
!
!   write(2,*) '!TestCh2:',TestCh2
   If(TestCh2) then ! do refined chi^2 analysis
      !write(2,*) '!wEtime_Mp;N_s', N_s, Nr_IntFer, wEtime_Mp(-N_s:N_s,10)
      Call RefinedChi2Analysis(Power_p, Power_t, wEtime_ap, wEtime_at, wEtime_Mp, wEtime_Mt, &
         N_s, Nr_IntFer, i_chunk)
      If(MakeCurtainPlot) Then  ! needed for making curtain plot
         !Power_p(:)=Power_p(:)/(2*N_s+1.)
         !Power_t(:)=Power_t(:)/(2*N_s+1.)
         !AveAmp_ap(:)=AveAmp_ap(:)/(2*N_s+1.)
         !AveAmp_at(:)=AveAmp_at(:)/(2*N_s+1.)
         !write(2,"(10A)")  'j_Int, i_ant, Ant_IDs', &
         !   'Statn_ID, Weight^2', ';',&
         !   'dChi_ap, sqrt(Power_p), sqrt(mod)',';',&
         !   ' dChi_at, sqrt(Power_t), sqrt(mod),'
         !Do j_IntFer=1,Nr_IntFer   ! Loop over selected antennas
         !   i_ant=IntFer_ant(j_IntFer,i_chunk)
         !   write(2,"(I4,I5,I6,A, F7.2,A,3F9.3,A,3F9.3)")  j_IntFer, i_ant, Ant_IDs(I_ant,i_chunk), &
         !      Statn_ID2Mnem(Ant_Stations(I_ant,i_chunk)), SUM(wap_CR(:,j_IntFer)*wap_CR(:,j_IntFer))*1.e3, ';',&
         !       dChi_ap(j_IntFer), sqrt(Power_p(j_IntFer)), sqrt(AveAmp_ap(j_IntFer)),';',&
         !       dChi_at(j_IntFer), sqrt(Power_t(j_IntFer)), sqrt(AveAmp_at(j_IntFer))
         !Enddo
         !Close(UNIT=30)
         !
         Do i=1,8
            If( Label(i:i).eq.' ') then
               txt(i:i)='-'
            Else
               txt(i:i)=Label(i:i)
            EndIf
         EndDo
         !
         Write(GLE_file,"('CuP-',A,A)") TRIM(OutFileLabel),trim(txt)
         Call GLEscript_EFieldCurtain(30, GLE_file, N_s, Nr_IntFer, i_chunk, trim(DataFolder)//TRIM(OutFileLabel), TRIM(txt), &
                  wEtime_ap, wEtime_at, wEtime_Mp, wEtime_Mt,dChi_ap, dChi_at, Power_p, Power_t, Chi2pDF, VoxLoc(:))
         !Write(2,"(16x,A,5x,A,5x,A,6x,A,2x,A,4x,A)") 'D', 'Power','weight','delta_chi^2'!,'Power','d_chi/sqrt(P)'
         write(2,*) 'Make CurtainPlot ',TRIM(OutFileLabel),trim(txt)
      EndIf
   EndIf
   !
   !Chi2pDF=(Esq_ak-FdotI)/(2.*Nr_IntFer)    !  Reasonable approximation to chi^2
   ! Note that Stk is averaged over the window, i.e. summed and divided by the window length
   StI = Real(Stk(1,1) + Stk(2,2) + Stk(3,3))  ! =\Lambda_0  from  PHYSICAL REVIEW E 66, 016615 ~2002!
   StI12=Real(Stk(1,1) + Stk(2,2))             ! =
   StI3 =  Real(Stk(3,3))                      ! =>\Lambda_8 = StI12 *sq(3)/2 - StI3 *sq(3)
   StQ = Real(Stk(1,1)-Stk(2,2))               ! =\Lambda_3 *2/3
   StU = 2*Real(Stk(1,2))                      ! =\Lambda_1 *2/3
   StV =  2*Imag(Stk(1,2))                     ! =\Lambda_2 *2/3
   StU2 = 2*Real(Stk(3,1))                     ! =\Lambda_4 *2/3
   StV2 =  2*Imag(Stk(3,1))                    ! =\Lambda_5 *2/3
   StU1 = 2*Real(Stk(2,3))                     ! =\Lambda_6 *2/3
   StV1 =  2*Imag(Stk(2,3))                    ! =\Lambda_7 *2/3
   St8 = (StI12  - 2* StI3)/sqrt(3.)           ! =\Lambda_8 *2/3
   P_un = 1.- (3./4.)*(StQ**2+StU**2+StV**2+StU1**2+StV1**2+StU2**2+StV2**2+St8**2)/(StI**2)
   P_lin = (3./4.)*(StQ**2+StU**2+StU1**2+StU2**2+St8**2)/(StI**2)
   P_circ= (3./4.)*(StV**2+StV1**2+StV2**2)/(StI**2)
   !
   ! testing linear polarisation
   !write(2,*) 'EI_PolGridDel:PolTestCath(NEh2CR, Stk)', StI, STI12
   !Call PolTestCath(NEh2CR, Stk)   ! moved to later, 18 Aug 2024
   !Call PolTestCath(NEh2CR, Stk, VoxLoc)
   !
   Do m=1,3
      Do n=1,3
         AMat(m,n)=SUM( Ai(m,:)*Ai(:,n) )*Chi2pDF**2  /4. ! this should correspond to the square of the error
         ! arbitrary factor 100 included to stretch error bars and make them visible
      EndDo
    !  write(2,*) 'Correlation matrix(m,:)=',AMat(m,:)
   EndDo
   dStI = SQRT(SUM(AMat(:,:) ))
   dStI12=SQRT(AMat(1,1) + AMat(2,2))
   dStI3 =  SQRT( AMat(3,3) )
   dStQ = dStI12
   dStU = 2*SQRT( ABS(AMat(1,2)) )
   dStV =  dStU
   dStU2 = 2*SQRT( ABS(AMat(3,1)) )
   dStV2 =  dStU2
   dStU1 = 2*SQRT( ABS(AMat(2,3)) )
   dStV1 =  dStU1
   !
   If(Outpt.ge.1) Then
      !
      ! testing linear polarisation
      !write(2,*) 'EI_PolGridDel:PolTestCath(NEh2CR, Stk)', StI, STI12
      Call PolTestCath(NEh2CR, Stk)
      !W=ATAN2(StU,StQ)/2.*180./pi
      !If(W.lt.-90.) W=W+180.
      j_IntFer=Nr_IntFer-12
      !write(2,*) 'dChi_ap(1:Nr_IntFer):', dChi_ap(1:Nr_IntFer)
      !write(2,*) 'p, DelChi(j,2*j_IntFer-1):', dChi_ap(J_IntFer), DelChi(-N_fit:N_fit,2*j_IntFer-1)
      !write(2,*) 'dChi_at(1:Nr_IntFer):', dChi_at(1:Nr_IntFer)
      !write(2,*) 't, DelChi(j,2*j_IntFer):', dChi_at(J_IntFer), DelChi(-N_fit:N_fit,2*j_IntFer)
      write(2,"(A,2(A,G12.4),10(A,F7.2))") Label,': I123=',StI,', I12=',StI12, ', I3/I=',StI3/StI,', chi^2=',Chi2pDF &
            ,', P_unpol=',P_un*100, '%, P_lin=',P_lin*100, '%, P_circ=',P_circ*100, '%'  ! , dStI3/StI,',', dStI/StI
   EndIf
   !
   Return
End Subroutine EI_PolGridDel
!-----------------------------------------------
Subroutine PolTestCath(NEh2CR, Stk)
   ! testing linear polarisation in cartesian coordinates.
   use constants, only : dp
   Use Interferom_Pars, only : PolZen, PolAzi, PolMag, PoldOm, Stk_NEh
   Implicit none
   Real(dp), intent(in) :: NEh2CR(1:3,1:3)
   Complex, intent(in) :: Stk(3,3)
   Integer :: i
   logical :: prin=.true.
   !logical :: prin=.false.
   !
   !
   !Bmat(:,:)=Stk(:,:)
   !Bmat(3,:)=Bmat(3,:)/sqrt(2.)
   !Bmat(:,3)=Bmat(:,3)/sqrt(2.)
   !If(prin) Write(2,*) 'Polarization angle analysis in (1=(Rxz)xR, 2=Rx(h=vertical up), 3=R=Radial-out); 3 reduced'
   !If(prin) Call PolPCACath(Bmat, PolZen, PolAzi, PolMag, PoldOm, prin)
   !
   !  Transform Polarization tensor form PB (polarisation base=core radial) to Cartesian (N,E,h) frame
   Call rRotcTensor(Stk_NEh, NEh2CR, Stk)
   !
   If(prin) Write(2,*) 'Polarization angle analysis in (1=North, 2=East, 3=height)'
   Call PolPCACath(Stk_NEh, PolZen, PolAzi, PolMag, PoldOm, prin)
   !
   Return
End Subroutine PolTestCath
!-----------------------------------------------
Subroutine PolPCACathCon(Stk_NEh_Con, PolZen, PolAzi, PolMag, PoldOm, prin)
   !Perform PolPCACath on the stokes matrix given in condensed form
   !NOTE: The Stokes matrix is single precision complex
   use constants, only : dp,pi
   Implicit none
   Complex, intent(in) :: Stk_NEh_Con(1:6)
   Real(dp), intent(out) :: PolZen(1:3), PolAzi(1:3), PolMag(1:3), PoldOm(1:3)
   Logical, intent(in) :: prin
   complex  :: Stk_NEh(1:3,1:3) !  ,TrackLenMax)
   !
   Stk_NEh(1,1:3)=Stk_NEh_Con(1:3)
   Stk_NEh(2,2:3)=Stk_NEh_Con(4:5)
   Stk_NEh(3,3)=Stk_NEh_Con(6)
   Stk_NEh(2:3,1)=conjg(Stk_NEh(1,2:3))
   Stk_NEh(3,2)=conjg(Stk_NEh(2,3))
   Call PolPCACath(Stk_NEh, PolZen, PolAzi, PolMag, PoldOm, prin)
   Return
End Subroutine PolPCACathCon
!-----------------------------------------------
Subroutine PolPCACath(Stk_NEh, PolZen, PolAzi, PolMag, PoldOm, prin)
   ! Here we use the full complex Stokes matrix, however one expects that for
   !  averaging over long slices, or over many slices (the same thing) the
   !  Real part of the Stokes matrix will dominate because it is assumed that
   !  the imaginary part will average to zero for a large enough ensemble
   !  i.e. assumes there is no preferred circular polarization direction.
   ! In Pricipal Component Analysis one maximizes
   !  sum_i( p_i . P)^2  for (th) and (ph) where
   !  P=[cos(ph) cos(yh) , sin(ph) cos(th) , sin(th)]
   !  and where Stk_NEh(x,y)= sum_i( p^x_i p^y_i)
   ! Note that performing a  Pricipal Component Analysis on the polarization vector is
   !  identical to finding the eigenvector for the largest eigenvalue of the Stokes matrix.
   use constants, only : dp,pi
   Implicit none
   Complex, intent(in) :: Stk_NEh(1:3,1:3)
   Real(dp), intent(out) :: PolZen(1:3), PolAzi(1:3), PolMag(1:3), PoldOm(1:3)
   Logical, intent(in) :: prin
!   Real(dp), intent(in) :: VoxLoc(1:3)
   Real(dp) :: A, theta, phi, N, E, h, dOmg, cPolVec(1:3), I_circ, I_lin
   Complex :: C, EigVec(3,3)
   Integer :: i ,j,k,m
   Character(len=1) :: JOBZ= 'V'   !  Compute eigenvalues and eigenvectors.,
   Character(len=1) :: UPLO= 'L'   !  Lower triangle of A is stored., a(1,1),(2,1),(3,1)
   Integer :: Adim=3   ! = 'L':  Lower triangle of A is stored.,
   Complex :: Amat(3,3), Rmat(3,3)
   Integer :: LDA=3
   Real :: WW(3) ! is REAL array, dimension (N),          If INFO = 0, the eigenvalues in ascending order.,
   Complex :: WORK(99)  ! is COMPLEX array, dimension (MAX(1,LWORK))  On exit, if INFO = 0, WORK(1) returns the optimal
   Integer :: LWORK=99 !The length of the array WORK.  LWORK >= max(1,2*N-1).
   !       For optimal efficiency, LWORK >= (NB+1)*N,   where NB is the blocksize for CHETRD returned by ILAENV.
   !       If LWORK = -1, then a workspace query is assumed;.,
   Real :: RWORK(7) ! is REAL array, dimension (max(1, 3*N-2)),
   Integer :: INFO
   !
   !  CHEEV computes all eigenvalues and, optionally, eigenvectors of a complex Hermitian matrix A.
   Amat(:,:)=Stk_NEh(:,:) !  A is COMPLEX array, dimension (LDA, N)
   !       On entry, the Hermitian matrix A.  If UPLO = 'U', the          leading N-by-N upper triangular part of A contains the
   !       upper triangular part of the matrix A.  If UPLO = 'L',          the leading N-by-N lower triangular part of A contains
   !       the lower triangular part of the matrix A.
   !       On exit, if JOBZ = 'V', then if INFO = 0, A contains the          orthonormal eigenvectors of the matrix A.
   Call cheev (JOBZ, UPLO, Adim, Amat, LDA, WW, WORK, LWORK, RWORK, INFO) ! from LAPACK library
   !write(2,*) 'Work(1)',Work(1), WW
   !Amat(:,:)=NEh2PB(:,:)
   !Call RotTensor(Stk_NEh, Amat, Stk_ev) ! just a test
   I_circ=0.
   I_lin=0.
   Do i=1,3
      !j=MAXLOC(ABS(Amat(:,i)),1)
      !C=CONJG(Amat(j,i))/ABS(Amat(j,i))  ! make the largest component real
      !EigVec(:,i)=Amat(:,i)*C
      !! get angle mean polarization direction
      !N=Real(EigVec(1,i))  ; E=Real(EigVec(2,i))  ; h=Real(EigVec(3,i))
      !A=N*N + E*E
      !Theta=atan2(sqrt(A),h)*180./pi  ; Phi=atan2(E,N)*180./pi
      !dOmg=acos(sqrt(A+h*h))*180./pi
      !write(2,*) 'Eig Vec(i)', WW(i), ' ; ', EigVec(:,i), ' ; th,ph,dO=', theta, Phi, dOmg
      !
      ! Different approach, maximize the real component of EigVec(:,i) by zeroing Im(EigVec(:,i)*EigVec(:,i)*e^i\phi)
      ! Find the phase that maximizes the length of the real part
      C=sqrt(SUM(Amat(:,i)*Amat(:,i)))  ! not conjugated here!!!!
      C=CONJG(C)/ABS(C)
      EigVec(:,i)=Amat(:,i)*C
      ! get angle mean polarization direction
      N=Real(EigVec(1,i))  ; E=Real(EigVec(2,i))  ; h=Real(EigVec(3,i))
      Call Carth2Angle(N,E,h,Theta, Phi, dOmg)
      PolZen(4-i)=Theta  ; PolAzi(4-i)=Phi  ; PolMag(4-i)=WW(i)  ; PoldOm(4-i)=dOmg
      !
      If(prin) Then
         A=cos(2*dOmg*pi/180.)
         I_circ=I_circ+(WW(i)*sin(2*dOmg*pi/180.))**2
         I_lin=I_lin + (WW(i)*A)**2
         write(2,"(A,F10.2,A,F10.2, A, 3F7.1)") 'Vec: I_lin=', abs(WW(i)*A), ' ; I_circ=', &
            abs(WW(i)*sin(2*dOmg*pi/180.)), ' ; th(3),ph(1),dO=', theta, Phi, dOmg
      EndIf
   EndDo !i=1,3
   If(prin) Then


!   StI = Real(Stk(1,1) + Stk(2,2) + Stk(3,3))  ! =\Lambda_0  from  PHYSICAL REVIEW E 66, 016615 ~2002!
!   StI12=Real(Stk(1,1) + Stk(2,2))             ! =
!   StI3 =  Real(Stk(3,3))                      ! =>\Lambda_8 = StI12 *sq(3)/2 - StI3 *sq(3)
!   StQ = Real(Stk(1,1)-Stk(2,2))               ! =\Lambda_3 *2/3
!   StU = 2*Real(Stk(1,2))                      ! =\Lambda_1 *2/3
!   StV =  2*Imag(Stk(1,2))                     ! =\Lambda_2 *2/3
!   StU2 = 2*Real(Stk(3,1))                     ! =\Lambda_4 *2/3
!   StV2 =  2*Imag(Stk(3,1))                    ! =\Lambda_5 *2/3
!   StU1 = 2*Real(Stk(2,3))                     ! =\Lambda_6 *2/3
!   StV1 =  2*Imag(Stk(2,3))                    ! =\Lambda_7 *2/3
!   St8 = (StI12  - 2* StI3)/sqrt(3.)           ! =\Lambda_8 *2/3
!   P_un = 1.- (3./4.)*(StQ**2+StU**2+StV**2+StU1**2+StV1**2+StU2**2+StV2**2+St8**2)/(StI**2)
!   P_lin = (3./4.)*(StQ**2+StU**2+StU1**2+StU2**2+St8**2)/(StI**2)
!      write(2,*) Stk_NEh(1,1), Stk_NEh(1,2), Stk_NEh(1,3), Stk_NEh(2,2), Stk_NEh(2,3), Stk_NEh(3,3)


      I_Circ=3.*( (IMAG(Stk_NEh(1,2)))**2 +(IMAG(Stk_NEh(1,3)))**2 + (IMAG(Stk_NEh(2,3)))**2 )
      I_Lin =3.*( (REAL(Stk_NEh(1,2)))**2 +(REAL(Stk_NEh(1,3)))**2 + (REAL(Stk_NEh(2,3)))**2 ) &
         + (3.*(Real(Stk_NEh(1,1)-Stk_NEh(2,2)) )**2 + (Real(Stk_NEh(1,1) + Stk_NEh(2,2) -2*Stk_NEh(3,3)))**2)/4.
      A=( Real( Stk_NEh(1,1) + Stk_NEh(2,2) + Stk_NEh(3,3) ) )**2
      !SourceUn(i_Peak)=1.-SourceLin(i_Peak)-SourceCirc(i_Peak)
      write(2,"(A,G12.4,2(A,F6.2))") 'total intensity_PCA=',sqrt(A), ', % lin=', 100.*I_lin/A, ', % circ=', 100.*I_circ/A
   EndIf
   !
   Return
End Subroutine PolPCACath
!--------------------------------
Subroutine Carth2Angle(N,E,h,Theta, Phi, dOmg)
   use constants, only : dp,pi
   Implicit none
   Real(dp), intent(in) :: N, E, h
   Real(dp), intent(out) :: Theta, Phi, dOmg
   Real(dp) :: A
   A=N*N + E*E
   If(h.lt.0) Then
      Theta=atan2(sqrt(A),-h)*180./pi  ;
      Phi=atan2(-E,-N)*180./pi ! The real part corresponds to lin polarized
   Else
      Theta=atan2(sqrt(A),h)*180./pi  ;
      Phi=atan2(E,N)*180./pi ! The real part corresponds to lin polarized
   EndIf
   dOmg=acos(sqrt(A+h*h))*180./pi  ! the angle between the real and the complex vector
End Subroutine Carth2Angle
! ----------------------------------
! ----------------------------------
Subroutine RRotCTensor(Stk_NEh, NEh2CR, Stk_CR)
   ! Stk_NEh=NEh2CR^T Stk_CR NEh2CR
   !First index in NEh2CR is the old (NEh) basis, second the new PB one
   use constants, only : dp
   Implicit none
   Complex, intent(in) :: Stk_CR(3,3)
   Real(dp), intent(in) :: NEh2CR(3,3)
   Complex, intent(out) :: Stk_NEh(3,3)
   Complex :: C
   Integer :: i,j,k !,m
   Stk_NEh(:,:)=0
   Do i=1,3
      Do j=1,3
         Do k=1,3
            Stk_NEh(i,j)=Stk_NEh(i,j)+ Sum(NEh2CR(i,:)*Stk_CR(:,k))*NEh2CR(j,k)
         EndDo !k=1,3
      EndDo !j=1,3
   EndDo !i=1,3
End Subroutine RRotCTensor
!-----------------------------------------------
Subroutine EI_PolSetUp(Nr_IntFer, IntfBase, i_chunk, VoxLoc, AntPeak_OffSt, Cnu_p0, Cnu_t0, Cnu_p1, Cnu_t1)
   !--------------------------------------------
   use constants, only : dp, pi, ci
   use DataConstants, only : Time_dim, Ant_nrMax  ! , DataFolder, OutFileLabel
   use Chunk_AntInfo, only : CTime_spectr, Ant_Stations, Ant_IDs, Ant_nr, Ant_pos, Ant_RawSourceDist
   use Chunk_AntInfo, only : NormOdd, NormEven
   !Use Interferom_Pars, only :  SumWindw, N_smth, smooth
   Use Interferom_Pars, only : IntFer_ant, Nr_IntFerMx !, Nr_IntFerCh
   !Use Interferom_Pars, only : CTime_p, CTime_t, Noise_p, Noise_t  !PixLoc, CenLoc,
   use AntFunCconst, only : Freq_min, Freq_max,Ji_p0,Ji_t0,Ji_p1,Ji_t1, Gain  !J_0p,J_0t,J_1p,J_1t,
   use Interferom_Pars, only :IntfNuDim, dnu, inu1, inu2
   !use GLEplots, only : GLEplotControl
   use FFT, only : RFTransform_CF, RFTransform_CF2CT
   Implicit none
   Integer, intent(in) :: Nr_IntFer, IntfBase, i_chunk  ! IntfLead
   Real(dp), intent(in) :: VoxLoc(1:3)
   Real(dp), intent(out) :: AntPeak_OffSt(1:Ant_nrMax)
   Complex(dp), intent(out) :: Cnu_p0(0:IntfNuDim,Nr_IntFerMx), Cnu_p1(0:IntfNuDim,Nr_IntFerMx)
   Complex(dp), intent(out) :: Cnu_t0(0:IntfNuDim,Nr_IntFerMx), Cnu_t1(0:IntfNuDim,Nr_IntFerMx)
   complex(dp), parameter :: ipi=ci*pi
   integer :: i_ant, j_IntFer, i, j, i_freq, i_nu, IntfDim, i_s, m, n, SamplOff_0, SamplOff_1
   Real(dp) :: Ras(1:3), HorDist, Thet_r ,Phi_r, dfreq, D, W,  nu
   Real(dp) :: thet_d, Phi_d  ! AntSourceD(1:Nr_IntFer),
   Real(dp) :: Rtime(1:2*IntfNuDim)
   Complex(dp) :: Cnu0(0:IntfNuDim), Cnu1(0:IntfNuDim)
   Real(dp) :: RDist !, dt_AntPix
   Complex(dp) :: Phase_0, dPhase_0, Phase_1, dPhase_1
   !
   IntfDim=2*IntfNuDim  !  should be about =512
   Cnu_p0(:,:)=0.
   Cnu_p1(:,:)=0.
   Cnu_t0(:,:)=0.
   Cnu_t1(:,:)=0.
   !
   Do j_IntFer=1,Nr_IntFer   ! Loop over selected antennas to detremine t- and p- polarized trace for central pixel; needed for noise estimate
      i_ant=IntFer_ant(j_IntFer,i_chunk)
      !write(2,*) i_ant, j_IntFer, Ant_pos(:,i_ant,i_chunk)
      Ras(1)=(VoxLoc(1)-Ant_pos(1,i_ant,i_chunk))/1000.
      Ras(2)=(VoxLoc(2)-Ant_pos(2,i_ant,i_chunk))/1000.
      Ras(3)=(VoxLoc(3)-Ant_pos(3,i_ant,i_chunk))/1000.
      HorDist=sqrt(  Ras(1)*Ras(1) + Ras(2)*Ras(2)  )
      Thet_r=atan(HorDist,Ras(3))  ! Zenith angle
      Phi_r=atan2( Ras(2) , Ras(1) )  ! \phi=0 = north
      Thet_d =Thet_r*180/pi
      Phi_d =Phi_r*180/pi
      !
      Call AntFun_Inv(thet_d ,Phi_d ) ! sets ,Ji_p0,Ji_t0,Ji_p1,Ji_t1; Inverse Jones; gives _p & _t polarized fields when contracted with (0.1) voltages
      !
      Call RelDist(VoxLoc(1),Ant_pos(1,i_ant,i_chunk),RDist) ! same for even and odd antenna
      !
      SamplOff_0=Int(Rdist - Ant_RawSourceDist(i_ant,i_chunk))
      AntPeak_OffSt(i_ant)= SamplOff_0 + Ant_RawSourceDist(i_ant,i_chunk)
      SamplOff_0=IntfBase + SamplOff_0
      !
      SamplOff_1=Int(Rdist - Ant_RawSourceDist(i_ant+1,i_chunk))
      AntPeak_OffSt(i_ant+1)= SamplOff_1 + Ant_RawSourceDist(i_ant+1,i_chunk)
      SamplOff_1=IntfBase + SamplOff_1
      !
      If(SamplOff_0.lt.0 .or. SamplOff_1.lt.0) Then
         write(2,*) 'EI_PolSetUp,SamplOff_01:', SamplOff_0, SamplOff_1, IntfBase, &
               Ant_RawSourceDist(i_ant,i_chunk), i_ant, i_chunk, Rdist, VoxLoc(1:3)
         Write(2,*) 'Position in reference antenna too close to beginning of time-trace for source @',VoxLoc,' in chunk#',i_chunk
         Stop 'EI_PolSetUp: too small leading buffer'
      EndIf
      If(SamplOff_0.gt.(Time_dim-IntfDim) .or. SamplOff_1.gt.(Time_dim-IntfDim)) Then
         Write(2,*) 'Position in reference antenna too close to end of time-trace for source @',VoxLoc,' in chunk#',i_chunk
         Stop 'EI_PolSetUp: too small trailing buffer'
      EndIf
      RTime(:)=REAL(CTime_spectr(SamplOff_0+1:SamplOff_0+IntfDim,i_ant,i_chunk))*NormEven
      Call RFTransform_CF(RTime,Cnu0(0))
      RTime(:)=REAL(CTime_spectr(SamplOff_1+1:SamplOff_1+IntfDim,i_ant+1,i_chunk))*NormOdd
      Call RFTransform_CF(RTime,Cnu1(0))
      !
      Do i_nu=inu1,inu2   ! Increment frequency spectrum with this antenna
         nu=i_nu*dnu
         i_freq=Int(nu)
         dfreq=nu-i_freq ! phase-shifts are zero for centran pixel, no timeshift!!
         Cnu_p0(i_nu,j_IntFer)= ((1.-dfreq)*Ji_p0(i_freq)*Gain(i_freq) + dfreq*Ji_p0(i_freq+1)*Gain(i_freq+1))* Cnu0(i_nu)
         Cnu_p1(i_nu,j_IntFer)= ((1.-dfreq)*Ji_p1(i_freq)*Gain(i_freq) + dfreq*Ji_p1(i_freq+1)*Gain(i_freq+1))* Cnu1(i_nu)
         Cnu_t0(i_nu,j_IntFer)= ((1.-dfreq)*Ji_t0(i_freq)*Gain(i_freq) + dfreq*Ji_t0(i_freq+1)*Gain(i_freq+1))* Cnu0(i_nu)
         Cnu_t1(i_nu,j_IntFer)= ((1.-dfreq)*Ji_t1(i_freq)*Gain(i_freq) + dfreq*Ji_t1(i_freq+1)*Gain(i_freq+1))* Cnu1(i_nu)
         ! Gain(i_freq)=sqrt( SUM(J^2) )/(Freq_max-Freq_min) ; to neutralize effect Ji on frequency, calculated in antenna_function
      Enddo
      !
   EndDo
   !Write(2,*) 'EI_PolSetUp:CTime_p(1:10_IntFer)=',CTime_p(1:10,1)
   !Write(2,*) 'EI_PolSetUp:NormOdd', IntfBase, NormOdd
   !Write(2,*) 'EI_PolSetUp:Noise_p(1:10)', Noise_p(1:10)
   !
   Return
End Subroutine EI_PolSetUp
!--------------------
! ------------------------
Pure Subroutine GetInterfFitDelay(i_chunk, FitDelay)
    use constants, only : dp
    use DataConstants, only : Ant_nrMax  ! Station_nrMax,
    use ThisSource, only :  PeakNrTotal, PeakPos,  ChunkNr
    Use Interferom_Pars, only : IntfNuDim, IntFer_ant, Nr_IntFerMx, Nr_IntferCh ! the latter gives # per chunk
    use Chunk_AntInfo, only : Ant_Stations, Ant_pos
    use Chunk_AntInfo, only : Unique_StatID, Nr_UniqueStat, Ant_IDs, Unique_SAI, Tot_UniqueAnt
    !use FitParams, only : N_FitPar, N_FitStatTim, FitParam, X_Offset
    use FitParams, only : Fit_TimeOffsetStat, Fit_TimeOffsetAnt, Fit_AntOffset
    use StationMnemonics, only : Station_ID2Mnem
  implicit none
  real(dp), intent(out) :: FitDelay(*)
  integer, intent(in) :: i_chunk
    !
    integer :: i_SAI, i_stat, i_ant, Station_ID,j_IntFer, Antenna_SAI
    !
   Do j_IntFer=1,Nr_IntferCh(i_chunk)
      i_ant=IntFer_ant(j_IntFer,i_chunk)
      Station_ID = Ant_Stations(i_ant,i_chunk)
      Antenna_SAI= 1000*Ant_Stations(i_ant,i_chunk) + Ant_IDs(i_ant,i_chunk)
      Do i_stat=1, Nr_UniqueStat      ! Get station number from the Unique_StatID list
          If(Unique_StatID(i_stat).eq. Station_ID) exit
      enddo
      FitDelay(i_ant)=Fit_TimeOffsetStat(i_stat)
      FitDelay(i_ant+1)=Fit_TimeOffsetStat(i_stat)
      If(Fit_AntOffset) then
         Do i_SAI=Tot_UniqueAnt(i_stat-1)+1,Tot_UniqueAnt(i_stat)      ! Get antenna number from the Unique_Antennas list
             If(Unique_SAI(i_SAI).eq. Antenna_SAI) exit
         enddo
         FitDelay(i_ant)=FitDelay(i_ant) + Fit_TimeOffsetAnt(i_SAI)
         FitDelay(i_ant+1)=FitDelay(i_ant+1) + Fit_TimeOffsetAnt(i_SAI+1)
      endif
   Enddo
End Subroutine GetInterfFitDelay
! ------------------------
Subroutine WriteDelChiPeak(i_chunk, DelChi,PartChiSq,PartChi2Int)
   use constants, only : dp
   use DataConstants, only : Ant_nrMax
   use ThisSource, only :  PeakNrTotal, PeakPos, ChunkNr
   Use Interferom_Pars, only : IntfNuDim, IntFer_ant, Nr_IntFerMx, Nr_IntferCh, N_fit, smooth
   use Chunk_AntInfo, only : Ant_Stations, Ant_pos
   use Chunk_AntInfo, only : Unique_StatID, Nr_UniqueStat, Ant_IDs, Unique_SAI, Nr_UniqueAnt
   !use FitParams, only : N_FitPar, N_FitStatTim, FitParam, X_Offset
   !use FitParams, only : Fit_TimeOffsetStat, Fit_TimeOffsetAnt, Fit_AntOffset
   use StationMnemonics, only : Statn_ID2Mnem ! , Station_ID2Mnem
   use unque,only : Double_RI_sort
   implicit none
   real(dp), intent(in) :: DelChi(-N_fit:+N_fit,1:2*Nr_IntFerMx)
   integer, intent(in) :: i_chunk
   real(dp), intent(out) :: PartChiSq(1:Nr_IntFerMx)
   integer, intent(out) :: PartChi2Int(1:Nr_IntFerMx)
   Real(dp) :: ChiSq
   real(dp) :: PartChiSq_p(1:Nr_IntFerMx), PartChiSq_t(1:Nr_IntFerMx)
   !
   integer :: i, i_SAI, i_stat, i_ant, Station_ID,j_IntFer, Antenna_SAI
   Real(dp), save :: AntChiSq(1:501)
   Integer, save :: AntN(1:501)
   Logical, save :: First=.true.
   !
   If(first) Then
      AntN(1:501)=0
      AntChiSq(1:501)=0.
      First=.false.
   EndIf
   ChiSq=0.
   PartChiSq(:)=0
   PartChiSq_p(:)=0. ; PartChiSq_t(:)=0.
   Do j_IntFer=1,Nr_IntferCh(i_chunk)
      Do i=-N_fit, +N_fit
         PartChiSq_p(j_IntFer)=PartChiSq_p(j_IntFer) + DelChi(i,2*j_IntFer-1)*DelChi(i,2*j_IntFer-1)
         PartChiSq_t(j_IntFer)=PartChiSq_t(j_IntFer) + DelChi(i,2*j_IntFer)*DelChi(i,2*j_IntFer)
      EndDo
      PartChiSq_p(j_IntFer)=PartChiSq_p(j_IntFer)/(2*N_fit+1.)
      PartChiSq_t(j_IntFer)=PartChiSq_t(j_IntFer)/(2*N_fit+1.)
      PartChiSq(j_IntFer)=(PartChiSq_p(j_IntFer)+PartChiSq_t(j_IntFer))/2.
      PartChi2Int(j_IntFer)=j_IntFer  ! just for sorting
      ChiSq=ChiSq + PartChiSq(j_IntFer)
   Enddo
   ChiSq=ChiSq/Nr_IntferCh(i_chunk)
      !
   Do j_IntFer=1,Nr_IntferCh(i_chunk) ! do the printing
      i_ant=IntFer_ant(j_IntFer,i_chunk)
      Station_ID = Ant_Stations(i_ant,i_chunk)
      Antenna_SAI= 1000*Ant_Stations(i_ant,i_chunk) + Ant_IDs(i_ant,i_chunk)
      !Do i_stat=1, Nr_UniqueStat      ! Get station number from the Unique_StatID list
      !    If(Unique_StatID(i_stat).eq. Station_ID) exit
      !enddo
      Do i=1, Nr_UniqueAnt     ! Get station number from the Unique_StatID list
          If(Unique_SAI(i).eq. Antenna_SAI) exit
      enddo
      If(i.gt.500) i=500
      AntChiSq(i)=AntChiSq(i)+PartChiSq_p(j_IntFer)
      AntN(i)=AntN(i)+1
      AntChiSq(i+1)=AntChiSq(i+1)+PartChiSq_t(j_IntFer)
      If(PartChiSq(j_IntFer).gt. (2*ChiSq)) Then
         Write(2,"(I5,A6,I7, 3(A,F7.2), A, 2F9.3, I4, I5)") j_IntFer, Statn_ID2Mnem(Station_ID), Antenna_SAI, &
            ', chi^2_tot=', PartChiSq(j_IntFer),&
            ', _phi=', PartChiSq_p(j_IntFer), ', _th=', PartChiSq_t(j_IntFer), &
            ', _RunningAve=', AntChiSq(i)/AntN(i), AntChiSq(i+1)/AntN(i), AntN(i), i
         !Write(2,*) 'p: DelChi(i,2*j_IntFer-1)', N_fit, DelChi(-N_fit:N_fit,2*j_IntFer-1)
         !Write(2,*) 't: DelChi(i,2*j_IntFer)', j_IntFer, DelChi(-N_fit:N_fit,2*j_IntFer)
      EndIf
   Enddo
   Call Double_RI_sort(Nr_IntferCh(i_chunk),PartChiSq,PartChi2Int)
   write(2,"(A,F8.2)") 'chi^2/ndf=',ChiSq
   Return
End Subroutine WriteDelChiPeak
! ============================================
Subroutine RefinedChi2Analysis(Power_p, Power_t, wEtime_ap, wEtime_at, wEtime_Mp, wEtime_Mt, Ns, Nr_IntFer, i_chunk)
!(WWidth, i_chunk, FileA, file, Label, Nr_s, QPulse_s, AvMS_s, Chi2Mean)
!  To determine the RMS amplitude difference of antennas per station, Sigma_stat
!  This Sigma_stat can be compared with the RMS-difference between average and fit.
!  Notation: N_a=number of antennas for a station and one polarization
!  $ M_s(t)= \sum_{a=1}^{N_a} Ampl_a(t) /N_a $
!  $ MS_s(t)= \( \sum_{a=1}^{N_a} Ampl_a^2(t)\) /N_a - M_s^2(t) $
!  $ \sigma_s^2 = \( \sum_{t=1}^{N_t} MS_s(t)\) /N_t \times N_a/(N_a-1) $ and $(\sigma_s^2=1 if  N_a=1)$
!  $ Q_s = frac{1}{N_t \, \sigma_s^2} \sum_{t=1}^{N_t} \(M_s(t)-Mod_s(t)\)^2 $
!  verified that $(N_a-1)=frac{1}{N_t \, \sigma_s^2} \sum_{t=1}^{N_t} \sum_{a=1}^{N_a} \(Ampl_a(t)-M_s(t)\)^2 $

   use constants, only : dp
   use Chunk_AntInfo, only : Ant_Stations, Nr_UniqueStat, Unique_StatID,  Ant_IDs ! , Ant_pos
   Use Interferom_Pars, only :  IntFer_ant,  Nr_IntferCh, N_smth
   Use Interferom_Pars, only : Power3, Power5, Chi2Mean
   Use Interferom_Pars, only : QPulse_s  !  needed for curtainplot,  QPulse_s(1:Nr_UniqueStat,1:2)
   use StationMnemonics, only : Statn_ID2Mnem
   use unque, only : GenSort
   Implicit none
   Integer, intent(in) :: Ns, Nr_IntFer, i_chunk
   Real(dp), intent(in) :: Power_p(1:Nr_IntFer), Power_t(1:Nr_IntFer)
   Complex(dp), intent(in) :: wEtime_ap(-N_smth:N_smth,1:Nr_IntFer), wEtime_at(-N_smth:N_smth,1:Nr_IntFer)
   Complex(dp), intent(in) :: wEtime_Mp(-N_smth:N_smth,1:Nr_IntFer), wEtime_Mt(-N_smth:N_smth,1:Nr_IntFer)
!   Real(dp), intent(in) :: dChi_sp(*), dChi_st(*), StPower_p(*), StPower_t(*), Chi2pDF, VoxLoc(1:3)
   Integer :: Nr_s(1:Nr_UniqueStat)
!   Real(dp):: QPulse_s(1:Nr_UniqueStat,1:2)
!   Real(dp) :: AvMS_s(1:Nr_UniqueStat,1:2)
   !
   Complex(dp) :: Mean_s(-Ns:Ns,1:2), Mdl_s(-Ns:Ns,1:2)
   Real(dp) :: MS_s(-Ns:Ns,1:2), StPowr(1:Nr_UniqueStat), ModErr(-Ns:Ns), AveModErr, DatErr
   Real(dp) :: Devp, Devt, ApS, Pow, Pow3, Pow5, Med_dChis(1:2), ForSorting(1:Nr_UniqueStat)
   Integer :: i_stat, i_ant, Stat_ID, i_pol, j_IntFer
   Integer :: TNr
   !
   !   write(2,*) '!wEtime_ap',Ns, wEtime_ap(-Ns:Ns,10)
   !   write(2,*) '!wEtime_at',Ns, wEtime_at(-Ns:Ns,10)
   !   write(2,*) '!wEtime_Mp',Ns, wEtime_Mp(-Ns:Ns,10)
   !   write(2,*) '!wEtime_Mt',Ns, wEtime_Mt(-Ns:Ns,10)
   !
   Nr_s(:)=0
   QPulse_s(:,:)=1.
   !AvMS_s(:,:)=1.
   Chi2Mean=0
   StPowr(:)=0.
   TNr=0 ! total number of antennas contributing to chi^2
   !write(2,*) '!Analyze_AmpScat; width', WWidth, Nr_UniqueStat, Nr_IntFerCh(i_chunk)
   Do i_stat=1, Nr_UniqueStat
      Mean_s(:,:)=0.
      MS_s(:,:)=0.
      Mdl_s(:,:)=0.
      Stat_ID=Unique_StatID(i_stat)
      Do j_IntFer=1,Nr_IntFer
         i_ant=IntFer_ant(j_IntFer,i_chunk)
         If(Ant_Stations(I_ant,i_chunk).ne.Stat_ID) cycle
         Nr_s(i_stat)=Nr_s(i_stat)+1
         !write(2,*) '!Nr_s', Nr_s(i_stat), Stat_ID
         StPowr(i_stat)=StPowr(i_stat) + Power_p(j_IntFer) + Power_t(j_IntFer) ! sum two polarizations
         Mean_s(-Ns:Ns,1)=Mean_s(-Ns:Ns,1) + wEtime_ap(-Ns:Ns,j_IntFer) ! the data
     !    write(2,*) '!wEtime_ap',Ns, j_IntFer, wEtime_ap(-Ns:Ns,j_IntFer)
         Mean_s(-Ns:Ns,2)=Mean_s(-Ns:Ns,2) + wEtime_at(-Ns:Ns,j_IntFer)
         MS_s(-Ns:Ns,1)=MS_s(-Ns:Ns,1) + ABS(wEtime_ap(-Ns:Ns,j_IntFer))**2
         MS_s(-Ns:Ns,2)=MS_s(-Ns:Ns,2) + ABS(wEtime_at(-Ns:Ns,j_IntFer))**2
         Mdl_s(-Ns:Ns,1)=Mdl_s(-Ns:Ns,1) + wEtime_Mp(-Ns:Ns,j_IntFer)   ! the model
         Mdl_s(-Ns:Ns,2)=Mdl_s(-Ns:Ns,2) + wEtime_Mt(-Ns:Ns,j_IntFer)
      EndDo
      If(Nr_s(i_stat).gt.1) Then
         StPowr(i_stat)=StPowr(i_stat) ! ???????????????????
         Do i_pol=1,2
            Mdl_s(-Ns:Ns,i_pol)=Mdl_s(-Ns:Ns,i_pol)/Nr_s(i_stat)
            Mean_s(-Ns:Ns,i_pol)=Mean_s(-Ns:Ns,i_pol)/Nr_s(i_stat)
            MS_s(-Ns:Ns,i_pol)=(MS_s(-Ns:Ns,i_pol)/Nr_s(i_stat) - ABS(Mean_s(-Ns:Ns,i_pol))**2)
            ModErr(-Ns:Ns)=(0.1*abs(Mdl_s(-Ns:Ns,i_pol)))**2 + (0.1*abs(Mean_s(-Ns:Ns,i_pol)))**2
            AveModErr=sum(ModErr(-Ns:Ns))/(2*Ns+1)
            DatErr=Sum(MS_s(-Ns:Ns,i_pol))*Nr_s(i_stat)/((2*Ns+1)*(Nr_s(i_stat)-1)) ! have this per degree of freedom
            !AvMS_s(i_stat,i_pol)=AvMS_s(i_stat,i_pol)+ (0.05**2)*Sum(abs(MS_s(-Ns:Ns,i_pol))**2)/(2*Ns+1) ! Add 5% modelling error (estimate)
      !      AvMS_s(i_stat,i_pol)=DatErr
     !       write(2,"(A,99F7.2)") '!Analyze_AmpScat; Mdl_s', Mdl_s(-Ns:Ns,i_pol)
      !      write(2,"(A,99F7.2)") '!Analyze_AmpScat; Mean_s', Mean_s(-Ns:Ns,i_pol)
      !      write(2,"(A,99F7.2)") '!Analyze_AmpScat; diff', (ABS(Mdl_s(:,i_pol)-Mean_s(:,i_pol))**2)/AvMS_s(i_stat,i_pol)
            !average RMS
            QPulse_s(i_stat,i_pol)=sum(ABS(Mdl_s(:,i_pol)-Mean_s(:,i_pol))**2/(DatErr+AveModErr+ModErr(:))) /(2*Ns+1)
               !write(2,*) '!', DatErr, AveModErr, Statn_ID2Mnem(Unique_StatID(i_stat)),i_pol,QPulse_s(i_stat,i_pol)
               !write(2,"(A,T9,20(10F6.1,';'))") 'Mod',  abs(Mdl_s(-Ns:Ns,i_pol))
               !write(2,"(A,T9,20(10F6.1,';'))") 'Dat',  abs(Mean_s(-Ns:Ns,i_pol))
               !write(2,"(A,T9,20(10F6.1,';'))") 'dif',  abs(Mdl_s(:,i_pol)-Mean_s(:,i_pol))
               !write(2,"(A,T9,20(10F6.1,';'))") 'ModErr',  ModErr(:)
               !write(2,"(A,T9,20(10F6.1,';'))") 'dX^2', ABS(Mdl_s(:,i_pol)-Mean_s(:,i_pol))**2/(DatErr+AveModErr+ModErr(:))
            Chi2Mean=Chi2Mean+ QPulse_s(i_stat,i_pol)
            TNr=TNr+1
         EndDo
      EndIf
 !     If(QPulse_s(i_stat,1).gt.3 .or. QPulse_s(i_stat,2).gt.3) &
 !     Write(2,"(A,A,I2,A,2F7.2,A,2F7.4)") ' sigma:', Statn_ID2Mnem(Unique_StatID(i_stat)), Nr_s(i_stat),', chi^2 ' &
 !           , QPulse_s(i_stat,1:2), ', Standard deviations=',AvMS(:)
      !Stop
   EndDo ! i_stat=1,Nr_UniqueStat
   !
   ApS=Nr_IntFerCh(i_chunk)/Nr_UniqueStat    ! Mean # Antennas per station
   Chi2Mean=Chi2Mean*ApS/TNr     ! effectively, divide by nr of stations
   !write(2,"(A,F7.2,A,I4)") 'Quality of fit to mean amplitude of stations, Chi^2/DoF=',Chi2Mean,', DoF=',TNr
   !
   ! Mark the power in the poorest stations, first find criterium for 'poorness' of a station
   ! Find Median of the differential chi^2
   ForSorting(1:Nr_UniqueStat)=QPulse_s(1:Nr_UniqueStat,1)
   Call GenSort(Nr_UniqueStat,ForSorting)
   Med_dChis(1)=ForSorting((Nr_UniqueStat+1)/2)
   ForSorting(1:Nr_UniqueStat)=QPulse_s(1:Nr_UniqueStat,2)
   Call GenSort(Nr_UniqueStat,ForSorting)
   Med_dChis(2)=ForSorting((Nr_UniqueStat+1)/2)
   !write(2,"(T4,A,F7.2,A,F7.2,F6.2)") '!NewChi2pDF, median_p=',Med_dChis(1),', _t=',Med_dChis(2), 1/ApS
   write(2,"(A,F7.2,A,I4,A,F7.2,A,F7.2,F6.2)") 'Quality of fit to mean amplitude of stations, Chi^2/DoF=',Chi2Mean, &
      ', DoF=',TNr, ', median_p=',Med_dChis(1),', _t=',Med_dChis(2)
   !
   ! Mark the power in the poorest stations
   Pow=0.
   Pow3=0.
   Pow5=0.
   Do i_stat=1,Nr_UniqueStat  ! put labels
      Devp=QPulse_s(i_stat,1)!*ApS
      Devt=QPulse_s(i_stat,2)!*ApS
      !
      If(Devp.gt. 5 .or. Devt.gt. 5) Then
         Pow5=Pow5+ StPowr(i_stat)
         Write(2,"(T3,3A,2F7.2,A, g12.3,2F7.1)") ' 5 sigma:', Statn_ID2Mnem(Unique_StatID(i_stat)), &
            ', diff chi^2=', QPulse_s(i_stat,1), QPulse_s(i_stat,2), ', Power=', StPowr(i_stat) !, 1./AvMS_s(i_stat,1), 1./AvMS_s(i_stat,2)
      Else If(Devp.gt. 3 .or. Devt.gt. 3) Then
         Pow3=Pow3+ StPowr(i_stat)
         Write(2,"(T3,3A,2F7.2,A,g12.3,2F7.1)") '3 sigma:', Statn_ID2Mnem(Unique_StatID(i_stat)), &
            ', diff chi^2=', QPulse_s(i_stat,1), QPulse_s(i_stat,2), ', power=', StPowr(i_stat) !, 1./AvMS_s(i_stat,1), 1./AvMS_s(i_stat,2)
      Else
         Pow =Pow + StPowr(i_stat)
         !Write(2,"(T3,3A,2F7.2,A,2g12.3,2F7.1)") '  !QPulse:<3 sigma:', Statn_ID2Mnem(Unique_StatID(i_stat)), &
         !   ', chi^2 Standard deviations=', QPulse_s(i_stat,1), QPulse_s(i_stat,2), ', weight=', &
         !   pp, pt, 1./AvMS_s(i_stat,1), 1./AvMS_s(i_stat,2)
      EndIf
   Enddo
   Pow=Pow+Pow3+Pow5
   Power3=100.*(Pow3+Pow5)/pow
   Power5=100.*Pow5/pow
   write(2,"(T4,A,F8.0,A,F5.1,A,F5.1,A)") 'Received power=',Pow,', beyond 3 sigma=', Power3,'%, >5 =', Power5,'%'
   !
   !stop 'RefinedChi2Analysis'
   !
   Return
End Subroutine RefinedChi2Analysis
