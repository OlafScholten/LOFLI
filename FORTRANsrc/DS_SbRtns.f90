Module DS_Select
!   Use Tracks, only : PreDefTrack(0:3,tNr,1:PreDefTrackNr), tNrS_max(i_Pre), PreDefTrackNr
   Use constants, only : dp, CI, pi, c_l
   use DataConstants, only : ProgramFolder, UtilitiesFolder, FlashFolder, DataFolder, FlashName, Windows, RunMode
   !
   !Character*130 :: datfile
   Character*100, save :: WriDir
   !
   integer :: maxd=123000
   real(dp), Allocatable :: RA(:,:)  ! 1=t [ms]  2-4= E,N,h in [km]
   Integer, Allocatable :: Label(:,:)  ! Unique source label and amplitude and widths
   real, Allocatable :: QualIndic(:,:)  ! Quality indicators
   Complex, Allocatable :: Stk_NEh(:,:)  ! order: (1,1:3), (2,2:3), (3,3)
   Logical :: PolarAna
   Integer, save :: SourcTotNr  ! number of sources stored in RA, passing the selection criteria
   Integer, Allocatable :: SrcWidth(:), Iperm(:)  ! Unique source label and amplitude and widths
   real, Allocatable :: SrcChi2(:), SrcI20(:), SrcI3(:), SrcUn(:), SrcLin(:), SrcCirc(:), SrcPZen(:), SrcPAzi(:)
   real, Allocatable :: SrcI20_r(:), SrcISpr(:)   ! Resorted
   !
   Integer, parameter :: Nmax_Ampl=5000
   Real(dp) :: MaxAmplFitPercent=100.
   Integer :: FitFunc=0  ! Fitfunftion=0 : exp ; =1 powerlaw
   Real(dp) :: Ampl_Hist(Nmax_Ampl)  ! Amplitude histogram filled out in "AmplitudeFitTracks"
   Real(dp) :: Ampl_Hist_W(Nmax_Ampl)  ! Amplitude histogram filled out in "AmplitudeFitTracks"
   Real(dp) :: Ampl(Nmax_Ampl)  ! Amplitude histogram filled out in "AmplitudeFitTracks"
   Integer :: i_AmplTh  ! Calculated in "AmplitudeFitTracks" to the index of the first amplitude for which the probability spectrum is fitted
   Real(dp) :: Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   !Real*8 :: AmplScale=1.d3 ! Scaling factor for amplitude to convert from integer to unity-normalized real
   !Real*8 :: d_AmplScale
   !
   Real(dp), save :: xMin,xMax,yMin,yMax,zMin,zMax,tMin,tMax, SMPowCut, I_ImgCut ! RatMax=ratio (Max rim)/peak
   Real(dp), save :: xyztBB(8), NEhtBB(8)
   Real(dp), save :: SpeedNEht(4)  ! wind (or airplane) speed to determine time-dependent shifting of all sources
   Real(dp), save :: VelDist_NEht(4)   ! calculate velocities of the various points while taking this location-time as the source
   Real(dp), save :: MaxSpeed
   Logical, save :: VelDist
   Real(dp), save :: Tiny=epsilon(Tiny), Small
   Integer, parameter :: NDataFil=50
   character*20 :: datafile(NDataFil)
   Character(len=20) :: RunOption
   character*100 :: PlotName, ZoomBox !, Image
   Character(len=180) :: BckgrFile
   Real(dp), save :: TimeBase, t_offset, AmplitudePlot
   Real(dp), save :: tCutl, tCutu, CutSigmaH, LinCutH, RMS_ns, IntensSpread
   Real(dp), save ::  Corr_dD, Corr_dtau
   Integer :: Corr_Dnr
   Integer, save :: FileStatN, DelNEff
   Integer, save :: DS_Mode
   Logical, save :: QualPlot
   Logical, save :: StatNCut
   Logical, save :: RefineSelection
contains
!===========================================================
Subroutine DS_ReadCntrl(Fini)
   Use constants, only : dp, CI, pi, c_l
   use DataConstants, only : DataFolder !, ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows, RunMode
   Use TrackConstruct, only : PreDefTrackNr, PreDefTrackFile, SrcDensTimeResol
   Use TrackConstruct, only : TrackNr, LongTrackNr, LongTrack_Min, TrackNrMax, NLongTracksMax, TrackLenMax, LongTrack_Min
   Use TrackConstruct, only : Wtr, Aweight, MaxTrackDist, TimeWin, HeightFact, dt_MTL, TrackENr, TrackE
   use LOFLI_Input
   IMPLICIT none
   Integer, intent(out) :: Fini
   Integer :: j, nxx
!   Character(len=120) :: PlotFile
   logical :: ExistDataFile
   Real(dp) :: Fl_out
   NAMELIST /Parameters/ datafile, BckgrFile, PlotName, TimeBase, RefineSelection, &
      SMPowCut, I_ImgCut, MaxAmplFitPercent, FileStatN, StatNCut, SrcDensTimeResol, AmplitudePlot, &
      tCutl, tCutu, RunOption , xyztBB, NEhtBB, CutSigmaH, LinCutH, RMS_ns, IntensSpread, DelNEff, ZoomBox &
   , MaxTrackDist, Wtr, Aweight, TimeWin, PreDefTrackFile, dt_MTL, HeightFact, NLongTracksMax, LongTrack_Min &
   , Corr_dD, Corr_Dnr, Corr_dtau, QualPlot &
   , SpeedNEht, VelDist_NEht, MaxSpeed
   !
   OPEN(UNIT=2,STATUS='unknown',ACTION='WRITE',FILE='DataSelect.out')
   !
      !  Read additional options
      !  Corr (=correlate sources following Frankfurt AI paper)
      !  Qual (=analysis of quality factors, make 2D scatter plots)
      !  Bckg (=make plot including data from indicated file in grey, in folder 'files')
   AmplitudePlot=Tiny ! set it to some strange value, just to determine if it has been set on input
   xMin=Tiny; xMax=Tiny; yMin=Tiny; yMax=Tiny; zMin=Tiny; zMax=Tiny; tMin=Tiny; tMax=Tiny
   xyztBB(:)=Tiny
   NEhtBB(:)=Tiny
   SpeedNEht(:)=0.
   MaxSpeed=-1.
   VelDist_NEht(:)=0.
   TimeBase=tiny  ! to initialize it to a value that will not be put on input, to be able to check if set at all
   tCutl=0.; tCutu=0.
   RunOption=''
   MaxAmplFitPercent=0.1
   SrcDensTimeResol=tiny ! [ms]
   BckgrFile=''
   datafile(:)=''
   PreDefTrackFile=''
   PlotName=''
   SMPowCut=0.
   I_ImgCut=0.
   CutSigmaH=-1.  !  No cut of sigma(h)
   LinCutH = 0.
   RMS_ns = 10.
   StatNCut=.false.
   MaxTrackDist= -0.1 ! [km]
   Wtr= 0.5      ! Weight for next point on track
   dt_MTL=tiny
   DelNEff=5
   HeightFact=3.
   NLongTracksMax=0
   Aweight=tiny
   ZoomBox='NoBox'
   IntensSpread=40.
   PolarAna=.false.
   RefineSelection=.false.
   TimeWin=-0.1
   !
   Fini=0
   Read(*,"(A100)",IOSTAT=nxx) BckgrFile
   Write(2,*) 'first line: "', TRIM(BckgrFile),'"'
   Backspace(Unit=5,IOSTAT=nxx)  !   (unit = 5, file = 'stdin')
   BckgrFile=""
   read(*,NML = Parameters,IOSTAT=nxx)
   If(nxx.ne.0) Then
      Backspace(Unit=5,IOSTAT=nxx)  !   (unit = 5, file = 'stdin')
      If(nxx.ne.0) stop 'input'
      Read(*,"(A100)",IOSTAT=nxx) BckgrFile
      Write(2,*) 'last line: "', TRIM(BckgrFile),'"'
      If(nxx.eq.0) Then
         If((BckgrFile(1:4).eq.'&end') .or. (BckgrFile(1:4).eq.'&End')) Then
            Write(2,*) '======================  A fatal error in namelist "Parameters" occurred, '
            Write(2,NML = Parameters)
         Else
            Write(2,*) '======================  the end of intended input was reached.'
         EndIf
      Else
         Write(2,*) '======================  error',nxx,' at the end of intended input.'
      EndIf
      !write(2,NML = Parameters,IOSTAT=nxx)
      Fini=1
      return
   EndIf
   VelDist=.false.
   If(Sum(VelDist_NEht(:)**2).gt.0.0001) VelDist=.true.
   !
   If(NEhtBB(1).ne.Tiny) Then
      xyztBB(1:2)=NEhtBB(3:4)
      xyztBB(3:4)=NEhtBB(1:2)
      xyztBB(5:8)=NEhtBB(5:8)
      write(2,*) 'equivalent xyztBB=', xyztBB(:)
   Else
      NEhtBB(3:4)=xyztBB(1:2)
      NEhtBB(1:2)=xyztBB(3:4)
      NEhtBB(5:8)=xyztBB(5:8)
   EndIf
   If(NEhtBB(1) .gt. NEhtBB(2)) Then ! interchange
      NEhtBB(1)=xyztBB(4)
      NEhtBB(2)=xyztBB(3)
      xyztBB(3:4)=NEhtBB(1:2)
   EndIf
   If(NEhtBB(3) .gt. NEhtBB(4)) Then ! interchange
      NEhtBB(3)=xyztBB(2)
      NEhtBB(4)=xyztBB(1)
      xyztBB(1:2)=NEhtBB(3:4)
   EndIf
   If(NEhtBB(5) .gt. NEhtBB(6)) Then ! interchange
      NEhtBB(5)=xyztBB(6)
      NEhtBB(6)=xyztBB(5)
      xyztBB(5:6)=NEhtBB(5:6)
   EndIf
   If(NEhtBB(7) .gt. NEhtBB(8)) Then ! interchange
      NEhtBB(7)=xyztBB(8)
      NEhtBB(8)=xyztBB(7)
      xyztBB(7:8)=NEhtBB(7:8)
   EndIf
   !
   If(TimeWin.le.0) Then
      TimeWin=(NEhtBB(8)-NEhtBB(7))/20.
      Call SetSignDig(3,-1,TimeWin,Fl_out)  ! N_sign,Rnd_up, Fl_in,Fl_out)
      TimeWin=Fl_out
   EndIf
   If(MaxTrackDist.le.0) Then
      MaxTrackDist=sqrt( (NEhtBB(2)-NEhtBB(1))**2+(NEhtBB(4)-NEhtBB(3))**2+(NEhtBB(6)-NEhtBB(5))**2 )/100.
      Call SetSignDig(3,-1,MaxTrackDist,Fl_out)  ! N_sign,Rnd_up, Fl_in,Fl_out)
      MaxTrackDist=Fl_out
   EndIf
   !
   ! Automatic RunOption setting when not specified in input
   If(RunOption.eq. '') Then
      INQUIRE(FILE = trim(datafile(1))//'.csv', exist=ExistDataFile)  ! in the main Fsash directory
      If(.not. ExistDataFile) Then
         INQUIRE(FILE = TRIM(DataFolder)//trim(datafile(1))//'.csv', exist=ExistDataFile)
         If(ExistDataFile) datafile(1)=TRIM(DataFolder)//datafile(1)
      EndIf
      If(ExistDataFile) Then
         RunOption='Impulsive'
      Else
         RunOption='TRI-D'
         Do j=1,NDataFil  ! select one particular file (may be sequence)
            If(datafile(j).eq."") exit
            INQUIRE(FILE = TRIM(DataFolder)//trim(datafile(j))//'ATRID.csv', exist=ExistDataFile)
            If(ExistDataFile) Then
               RunOption='ATRID'
               exit
            EndIf
         EndDo
      EndIf
      write(2,*) 'RunOption set to "', TRIM(RunOption), '"'
   EndIf
   !
   j = iachar(RunOption(1:1))  ! convert to upper case if not already
   if (j>= iachar("a") .and. j<=iachar("z") ) then
      RunOption(1:1) = achar(j-32)
   end if
   !
   If(SrcDensTimeResol.eq.tiny) SrcDensTimeResol=TimeWin
   If(dt_MTL.le.tiny)  dt_MTL=TimeWin
   !
   write(2,*) 'RunOption:', RunOption
   If(RunOption(1:1).eq.'P') RunOption(1:1)='A'
   !
   Call PrintValues(RefineSelection,'RefineSelection', 'Interactively refine selection criteria')  !
   !
   SELECT CASE (RunOption(1:1))
   CASE("I")  ! Impulsive Imager
      Write(2,*) 'Image data from Impulsive Imager, PlotName=',TRIM(PlotName)
      DS_Mode=1
      If(AmplitudePlot.eq.tiny) AmplitudePlot=-1.
      write(2,*) 'Source selection criteria:'
      Call PrintValues(datafile,'datafile', 'Raw Imager data-file label (Impulsive).')  ! width of plot?
      If(CutSigmaH.gt. 0.) Then
         Call PrintValues(CutSigmaH,'CutSigmaH', 'Condition: [Sigma(h) < CutSigmaH], unit [m].')  !
         Call PrintValues(LinCutH,'LinCutH', 'Condition: [Sigma(h) * h/LinCutH < CutSigmaH] when [h < LinCutH], unit [km].')  !
      Else
         write(2,*) 'Cut of sigma(h) requires positive value for "CutSigmaH"'
      EndIf
      Call PrintValues(RMS_ns,'RMS_ns', 'Condition: [sqrt(Chi^2) < RMS_ns], unit [ns].')  !
      Call PrintValues(DelNEff,'DelNEff', 'Condition: [(Max_EffAnt - N_EffAnt) <= DelNEff], hard when [DelNEff > 0]'//&
         'otherwise soft: [(sqrt(Chi^2)-RMS_ns*(Max_EffAnt-N_EffAnt)/DelNEff) < RMS_ns] ')
      Call PrintValues(tCutl,'tCutl', 'Lower end of block filter in time.')  !
      Call PrintValues(tCutu,'tCutu', 'Upper end of block filter in time.')  !
      write(2,*) 'Image control:'
      Call PrintValues(PlotName,'PlotName', 'Added to flash name to label plots')  !
      Call PrintValues(BckgrFile,'BckgrFile', 'Name of file that is displayed as a grey background plot.')  !
      !Call PrintValues(SpeedNEht,'SpeedNEht', 'Wind speed [m/s] and reference time (from timebase) .')  !
      Call PrintValues(ZoomBox,'ZoomBox', 'Name of zoom-in plot.')  !
      Call PrintValues(AmplitudePlot,'AmplitudePlot', 'Base-size for source-dots in plots.')  !
      Call PrintValues(NLongTracksMax,'NLongTracksMax', 'Maximum number of long tracks to be plotted.')  !
      If(NLongTracksMax.gt.0) Then
         Call PrintValues(MaxTrackDist,'MaxTrackDist', '[km] Max. distance between sources to include on a track.')  !
         Call PrintValues(Wtr,'Wtr', 'Weight of newest source for track centroid.')  !
         Call PrintValues(Aweight,'Aweight', 'Importance of intensity in weight of newest source for track centroid.')  !
         Call PrintValues(TimeWin,'TimeWin', '[ms]. Width of gaussian in time to weigh the sources for mean track position.')  !
         Call PrintValues(LongTrack_Min,'LongTrack_Min', 'Minimum number of sources on a long track.')  !
         Call PrintValues(PreDefTrackFile,'PreDefTrackFile', 'Label of file that contains a track to be included.')  !
         Call PrintValues(dt_MTL,'dt_MTL', '[ms]. Time-step for constructing tracks.')  !
         Call PrintValues(HeightFact,'HeightFact', 'Relative height scale for calculating distances.')  !
         Call PrintValues(SrcDensTimeResol,'SrcDensTimeResol', '[ms]. Source Density Time Resolution.')  !
      EndIf!(NLongTracksMax.gt.0)
      If((Corr_dD.gt.0) .and. (Corr_Dnr .gt. 0)) Then
         Call PrintValues(Corr_dD,'Corr_dD', 'Distance step size for time-distance correlator.')  !
         Call PrintValues(Corr_Dnr,'Corr_Dnr', 'max. number of distance bins for time-distance correlator.')  !
         Call PrintValues(Corr_dtau,'Corr_dtau', 'Time step size for time-distance correlator.')  !
      Else
         Write(2,*) 'TD correlators require positive values for "Corr_dD" and "Corr_Dnr"'
      EndIf
      Call PrintValues(QualPlot,'QualPlot', 'make scatter plot of different quality indicators.')  !
   CASE("T")  ! TRI-D Imager
      Write(2,*) 'Image data from TRI-D Imager, PlotName extension=',TRIM(PlotName)
      DS_Mode=2
      If(AmplitudePlot.eq.tiny) AmplitudePlot=10.
      If(Aweight.eq. tiny .and. AmplitudePlot.gt.0.) Aweight=1.
      write(2,*) 'Source selection criteria:'
      Call PrintValues(datafile,'datafile', 'Raw Imager data-file label (TRI_D).')  !
      Call PrintValues(TimeBase,'TimeBase', 'Time offset.')  !
      Call PrintValues(SMPowCut,'SMPowCut', 'Threshold Intensity.')  !
      !Call PrintValues(RatMaxCut,'RatMaxCut', 'ratio (Max rim)/peak.')  !
      Call PrintValues(StatNCut,'StatNCut', 'Keep only the "FileStatN" strongest sources per TRI-D image.')  !
      Call PrintValues(tCutl,'tCutl', 'Lower end of block filter in time.')  !
      Call PrintValues(tCutu,'tCutu', 'Upper end of block filter in time.')  !
      write(2,*) 'Image control:'
      Call PrintValues(PlotName,'PlotName', 'Added to data name to label plots')  !
      Call PrintValues(BckgrFile,'BckgrFile', 'Name of file that is displayed as a grey background plot.')  !
      !Call PrintValues(SpeedNEht,'SpeedNEht', 'Wind speed [m/s] and reference time (from timebase) .')  !
      Call PrintValues(ZoomBox,'ZoomBox', 'Name of zoom-in plot.')  !
      Call PrintValues(AmplitudePlot,'AmplitudePlot', 'Base-size for source-dots in plots.')  !
      Call PrintValues(MaxAmplFitPercent,'MaxAmplFitPercent', 'Max amplitude fitted with modifies power law.')  !
      Call PrintValues(FileStatN,'FileStatN', 'Print the strength of the N^th strongest source.')  !
      Call PrintValues(NLongTracksMax,'NLongTracksMax', 'Maximum number of long tracks to be plotted.')  !
      If(NLongTracksMax.gt.0) Then
         Call PrintValues(MaxTrackDist,'MaxTrackDist', '[km] Max. distance between sources to include on a track.')  !
         Call PrintValues(Wtr,'Wtr', 'Weight of newest source for track centroid.')  !
         Call PrintValues(Aweight,'Aweight', 'Importance of amplitude in weight of newest source for track centroid.')  !
         Call PrintValues(TimeWin,'TimeWin', '[ms]. Width of gaussian in time to weigh the sources for mean track position.')  !
         Call PrintValues(LongTrack_Min,'LongTrack_Min', 'Minimum number of sources on a long track.')  !
         Call PrintValues(PreDefTrackFile,'PreDefTrackFile', 'Label of file that contains a track to be included.')  !
         Call PrintValues(dt_MTL,'dt_MTL', '[ms]. Time-step for constructing tracks.')  !
         Call PrintValues(HeightFact,'HeightFact', 'Relative height scale for calculating distances.')  !
         Call PrintValues(SrcDensTimeResol,'SrcDensTimeResol', '[ms]. Source Density Time Resolution.')  !
      EndIf!(NLongTracksMax.gt.0)
      If((Corr_dD.gt.0) .and. (Corr_Dnr .gt. 0)) Then
         Call PrintValues(Corr_dD,'Corr_dD', '[km]. Distance step size for time-distance correlator.')  !
         Call PrintValues(Corr_Dnr,'Corr_Dnr', 'max. number of distance bins for time-distance correlator.')  !
         Call PrintValues(Corr_dtau,'Corr_dtau', '[ms]. Time step size for time-distance correlator.')  !
      Else
         Write(2,*) 'TD correlators require positive values for "Corr_dD" and "Corr_Dnr"'
      EndIf
   CASE("A")  ! Peak Interferometer, or TRI-D afterburner
      Write(2,*) 'Image data from ATRID (Single Source Beamformer), PlotName extension=',TRIM(PlotName)
      DS_Mode=3
      If(AmplitudePlot.eq.tiny) AmplitudePlot=10.
      If(Aweight.eq. tiny .and. AmplitudePlot.gt.0.) Aweight=1.
      write(2,*) 'Source selection criteria:'
      Call PrintValues(datafile,'datafile', 'Raw Imager data-file label (ATRID).')  !
      Call PrintValues(TimeBase,'TimeBase', 'Time offset.')  !
      Call PrintValues(RMS_ns,'RMS_ns', 'Condition: [Q < RMS_ns], unit [ns].')  !
      Call PrintValues(IntensSpread,'IntensSpread', 'Maximum for normalized Intensity Spread.')  !
      Call PrintValues(SMPowCut,'SMPowCut', 'Threshold Intensity.')  !
      !Call PrintValues(RatMaxCut,'RatMaxCut', 'ratio (Max rim)/peak.')  !
      !Call PrintValues(StatNCut,'StatNCut', 'Keep only the "FileStatN" strongest sources per TRI-D image.')  !
      Call PrintValues(tCutl,'tCutl', 'Lower end of block filter in time.')  !
      Call PrintValues(tCutu,'tCutu', 'Upper end of block filter in time.')  !
      write(2,*) 'Image control:'
      Call PrintValues(PlotName,'PlotName', 'Added to data name to label plots')  !
      Call PrintValues(BckgrFile,'BckgrFile', 'Name of file that is displayed as a grey background plot.')  !
      Call PrintValues(ZoomBox,'ZoomBox', 'Name of zoom-in plot.')  !
      Call PrintValues(AmplitudePlot,'AmplitudePlot', 'Base-size for source-dots in plots.')  !
      Call PrintValues(MaxAmplFitPercent,'MaxAmplFitPercent', 'Max amplitude fitted with modifies power law.')  !
      Call PrintValues(FileStatN,'FileStatN', 'Print the strength of the N^th strongest source.')  !
      Call PrintValues(NLongTracksMax,'NLongTracksMax', 'Maximum number of long tracks to be plotted.')  !
      If(NLongTracksMax.gt.0) Then
         Call PrintValues(MaxTrackDist,'MaxTrackDist', '[km] Max. distance between sources to include on a track.')  !
         Call PrintValues(Wtr,'Wtr', 'Weight of newest source for track centroid.')  !
         Call PrintValues(Aweight,'Aweight', 'Importance of amplitude in weight of newest source for track centroid.')  !
         Call PrintValues(TimeWin,'TimeWin', '[ms]. Width of gaussian in time to weigh the sources for mean track position.')  !
         Call PrintValues(LongTrack_Min,'LongTrack_Min', 'Minimum number of sources on a long track.')  !
         Call PrintValues(PreDefTrackFile,'PreDefTrackFile', 'Label of file that contains a track to be included.')  !
         Call PrintValues(dt_MTL,'dt_MTL', '[ms]. Time-step for constructing tracks.')  !
         Call PrintValues(HeightFact,'HeightFact', 'Relative height scale for calculating distances.')  !
         Call PrintValues(SrcDensTimeResol,'SrcDensTimeResol', '[ms]. Source Density Time Resolution.')  !
      EndIf!(NLongTracksMax.gt.0)
      If((Corr_dD.gt.0) .and. (Corr_Dnr .gt. 0)) Then
         Call PrintValues(Corr_dD,'Corr_dD', '[km]. Distance step size for time-distance correlator.')  !
         Call PrintValues(Corr_Dnr,'Corr_Dnr', 'max. number of distance bins for time-distance correlator.')  !
         Call PrintValues(Corr_dtau,'Corr_dtau', '[ms]. Time step size for time-distance correlator.')  !
      Else
         Write(2,*) 'TD correlators require positive values for "Corr_dD" and "Corr_Dnr"'
      EndIf
   CASE DEFAULT  ! Help
      Write(*,*) 'specified RunOption: "',Trim(RunOption),'", however the possibilities are:'
      Write(*,*) '- "Impulsive" for the impulsive Imager'
      Write(*,*) '- "TRI-D" for the TRI-D imager with polarization observables, accounting for antenna function'
      Write(*,*) '- "ATRID" for the Adaptive TRI-D imager with polarization observables'
      Stop 'No valid RunOption specified in namelist input'
   End SELECT
   write(2,"(A,3(2F9.3,2x),A,2F10.4,A)") 'used NEhtBB=', NEhtBB(1:6),'[km]', xyztBB(7:8),' [ms]'
   Write(2,"(A,3F9.3,A,F8.1,A)")  'Wind speed correction=', SpeedNEht(1:3),' [m/s] and reference time=', SpeedNEht(4), &
         ' [ms] from timebase.'  !
   !
   If(ZoomBox.ne.'NoBox')  ZoomBox=TRIM(DataFolder)//ZoomBox
   !Write(2,"(A,F7.2,A,F7.2,A,F7.2)") 'quality cuts: sigma(z)=', ICVal,'[m] @', Height_1,'[km]'
   !Write(2,"(A,I2,A)") 'Effective antenna cut=',DelNEff,' less than the maximum'
   Do j=1,4
      If(xyztBB(2*j-1).gt.xyztBB(2*j)) Then
         write(2,*) 'Min & Max given in wrong order:',xyztBB(2*j-1),xyztBB(2*j)
         stop "wrong limits"
      EndIf
   EndDo
   !
   Return
End Subroutine DS_ReadCntrl
!===========================================================
End Module DS_Select
!===========================================================
Subroutine SetSignDig(N_sign,Rnd_up, Fl_in,Fl_out)
   Use constants, only : dp
   Implicit none
   Real(dp), intent(in) :: Fl_in
   Real(dp), intent(out) :: Fl_out
   Integer, intent(In) :: N_sign, Rnd_up
   Real(dp) :: fact
   Integer :: i, Isig
   ! find significant digit
   fact=1.d0
   Do i=1,6
      Isig=ABS(NINT(Fl_in*fact + Rnd_up*0.499))
      If(Isig.ge.10) Then
         Fact=fact/10.d0
      ElseIf(Isig.le.0) Then
         Fact=fact*10.d0
      Else
         exit
      EndIf
      !write(2,*) '!SetSignDig, i', i,Isig,fact, Fl_in
   EndDo
   !
   Fact=Fact*(10.d0**(N_sign-1))
   Isig=NINT(Fl_in*Fact + Rnd_up*0.499)
   Fl_out=Isig/fact
   !write(2,*) '!SetSignDig, fact', Isig,fact, Fl_in, Fl_out, N_sign, Rnd_up
   Return
End Subroutine SetSignDig
!===============================================
Subroutine SelectBB(xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR)
!     Possibly overwrite the BB (xyztRBB) read from file
   Use constants, only : dp
   Use DS_Select, only : xyztBB, tiny
   implicit none
   Real(dp), intent(in) :: xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR
   !write(2,*) tiny,'xyztBB before:', xyztBB(:)
   !write(2,*) 'BB:', xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR
   If(xyztBB(1).eq.Tiny) xyztBB(1)=xMinR
   If(xyztBB(2).eq.Tiny) xyztBB(2)=xMaxR
   If(xyztBB(3).eq.Tiny) xyztBB(3)=yMinR
   If(xyztBB(4).eq.Tiny) xyztBB(4)=yMaxR
   If(xyztBB(5).eq.Tiny) xyztBB(5)=zMinR
   If(xyztBB(6).eq.Tiny) xyztBB(6)=zMaxR
   If(xyztBB(7).eq.Tiny) xyztBB(7)=tMinR
   If(xyztBB(8).eq.Tiny) Then
      xyztBB(8)=tMaxR
      write(2,*) 'new xyztBB=', xyztBB(:)
   EndIf
End Subroutine SelectBB
!===========================================================
Subroutine DS_ReadSelData(Image)
!  Read Selected Data
   ! Apply quality criteria to select sources
   ! On return:   Selected sources in RA
   Use DS_Select, only : DS_Mode, datafile, PlotName!, Image
   Use constants, only : dp
   use DataConstants, only : FlashFolder, FlashName
   IMPLICIT none
   Character(len=*), intent(out) :: Image
   If(DS_Mode .eq. 1) Then  ! Impulsive imager data
      Call DS_ReadSelData_Imp
      Image='I-'//TRIM(FlashName)//TRIM(PlotName)
   ElseIf(DS_Mode .eq. 2) Then ! TRI-D Imager
      Call DS_ReadSelData_TRID
      Image='T-'//TRIM(datafile(1))//TRIM(PlotName)
   ElseIf(DS_Mode .eq. 3) Then ! ATRID
      Call DS_ReadSelData_ATRID
      Image='A-'//TRIM(datafile(1))//TRIM(PlotName)
   Else
      write(2,*) 'Using an unknown file-read option, DS_Mode=',DS_Mode
      Stop 'unknown DS_Mode'
   EndIf
   !write(2,*) 'basis Images naming:',TRIM(Image)
   Return
   !
End Subroutine DS_ReadSelData
!===========================================================
Subroutine DS_ReadSelData_Imp
!  Read Selected Data
!   integer, parameter :: maxd=123000
!   real*8, save :: RA(4,maxd)  ! 1=t [ms]  2-4= E,N,h in [km]
!   Integer, save :: Label(4,maxd)  ! Unique source label and amplitude and widths
!   real, save :: QualIndic(4,maxd)  ! Quality indicators
!   Complex, save :: Stk_NEh(1:6,maxd)    ! order: (1,1:3), (2,2:3), (3,3)
!   Logical :: PolarAna
!   Integer, save :: SourcTotNr  ! number of sources stored in RA, passing the selection criteria
   Use constants, only : dp
   use DataConstants, only : DataFolder !, ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows, RunMode
   Use DS_Select, only : tiny, ZoomBox, tCutl, tCutu, CutSigmaH, LinCutH, RMS_ns,  DelNEff ! , SpeedNEht
   Use DS_Select, only : QualIndic, RA, Maxd, Label, Iperm, SrcI20, SourcTotNr, xyztBB, t_offset, datafile
   !Use DS_Select, only : Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   IMPLICIT none
   !Real(dp) ::
   !Integer ::
   Logical :: ExistDataFile
   Character(len=180) :: lineTXT
   Character(len=100) :: txt
   Integer :: i,j, Nxx
   real*8 :: x,y,z,t, val, sigma(1:3), Q, t_start
   integer :: N_EffAnt, Max_EffAnt, Ampl, Wl, Wu
   !
   Maxd=123000
   Allocate( RA(1:4,1:maxd), Label(1,1:maxd), QualIndic(4,1:maxd), Iperm(1:maxd), SrcI20(1:maxd))
   SourcTotNr=0
      !If(.not. Windows) call system_mem_usage(valueRSS)
   OPEN(unit=28,FILE=trim(datafile(1))//'.csv', FORM='FORMATTED',STATUS='OLD',ACTION='READ', IOSTAT=nxx) ! space separated values
   If(nxx.ne.0) then   ! check weather this particular file can be opened
      Write(2,*) 'Problems opening file:"',trim(datafile(1))//'.csv','"'
      Close(Unit=28)
      return
   endif
   !
   Do
      Read(28,"(A180)",IOSTAT=nxx) lineTXT
      If(nxx.ne.0) stop 'DS_ReadSelData_Imp-readingC'
      If(lineTXT(1:1).ne.'!') exit
      !Write(2,"(A)") TRIM(lineTXT)
   Enddo
   !write(2,*) 'from data file, lineTXT:', lineTXT
   read(lineTXT,*,end=998) t_start,txt     ! from the first line that does not start with !
   write(2,*) 'time offset=',t_start,'[s]'
   !
   ! Start actual reading
   j=0
   do    ! loop over all source points in this file
      NXX=0
      read(28,"(A180)",end=998)  lineTXT
      read(lineTXT,*,iostat=nxx)  i,y,x,z,t,val,sigma, N_EffAnt, Max_EffAnt, Ampl, Wl, Wu
      If(nxx.ne.0) then
         !write(2,*) lineTXT
         !flush(unit=2)
         read(lineTXT,*,iostat=nxx)  i,y,x,z,t,val,sigma, N_EffAnt, Max_EffAnt
         !write(2,*) Nxx,lineTXT
         If(nxx.ne.0) Then
            read(28,*,end=998,iostat=nxx)  i,y,x,z,t,val,sigma
         EndIf
         Ampl=100+mod(i,10) ; Wl=1 ; Wu=1
         !write(2,*) 'Read error:',nxx,i,y,x,z,t,val,sigma, N_EffAnt, Max_EffAnt, Ampl, Wl, Wu
      Endif
      x=x/1000.d0                   ! convert to [km]
      y=y/1000.d0                   ! convert to [km]
      z=z/1000.d0                   ! convert to [km]
      t = (t-t_start)*1000.  ! convert to [ms]
      z=abs(z)
      if(x.le.xyztBB(1) .or. x.ge.xyztBB(2)) cycle
      if(y.le.xyztBB(3) .or. y.ge.xyztBB(4)) cycle   ! [km]
      if(z.le.xyztBB(5) .or. z.ge.xyztBB(6)) cycle
      if(t.le.xyztBB(7) .or. t.ge.xyztBB(8)) cycle   ! [ms]
      if(t.gt.tCutl .and. t.lt.tCutu) cycle  ![ms]
      !
      !write(2,"(/,A,I0,1x,A)") 'pass box cuts:',Nxx,lineTXT
!     CutSigma_h  <-- ICVal
!     LinCutH <-- Height_1
!     RMS_ns <-- Chi_max
      If(CutSigmaH.gt.0.) Then
         If(z.gt. LinCutH) then
            Q=sigma(3)
         Else
            Q=sigma(3)*z/LinCutH
         Endif
         If(Q.gt. CutSigmaH) cycle !  .and. val.gt.CutSigmaH) cycle
      EndIf
      !write(2,*) 'pass sigma cuts:',Q
      !
      Q=sqrt(val)
      If(DelNEff .lt. 0) then
         Q=Q - RMS_ns*(Max_EffAnt-N_EffAnt)/DelNEff
      else
         If( (Max_EffAnt - N_EffAnt) .gt. DelNEff) cycle
      Endif
      !write(2,*) 'RMS cuts:',Q,RMS_ns, j
      If(Q.gt. RMS_ns) cycle
      !
      j=j+1
      ! Jan '25' chnged to NEh notatiom
      RA(1,j)=t ;  RA(2,j)=y ;  RA(3,j)=x ;  RA(4,j)=z   ! units [ms], [km], [km], [km]
      Label(1,j)=i !;Label(2,j)=Ampl ; Label(3,j)=Wl ; Label(4,j)=Wu
      SrcI20(j)=Ampl
      QualIndic(1,j)=sqrt(val) ; QualIndic(2:4,j)=sigma(1:3)
      if(j.eq.maxd) then
         write(*,*) 'Max. dimension reached of', maxd,' at',i
         write(2,*) 'Max. dimension reached of', maxd,' at',i
         exit
      EndIf
   enddo     ! loop over all source points in this file
998 continue
   Close(Unit=28)  ! following is mainly important for multiple files-reads for TRI-D
   !For Impulsive:
    write(2,*) 'Last event read:',i,' @ t=',t,'[s]'
    !Qual=RMS_ns
    SourcTotNr=j
    t_offset=t_start*1000.
    Return
End Subroutine DS_ReadSelData_Imp
!===========================================================
Subroutine DS_ReadSelData_TRID
!  Read Selected Data
!   real*8, save :: RA(4,maxd)  ! 1=t [ms]  2-4= N,Eh in [km]
!   Integer, save :: Label(1,maxd)  ! Unique source label
!   Complex, save :: Stk_NEh(1:6,maxd)   ! order: (1,1:3), (2,2:3), (3,3)
!   Logical :: PolarAna
!   Integer, save :: SourcTotNr  ! number of sources stored in RA, passing the selection criteria
   Use constants, only : dp, CI, pi, c_l
   use DataConstants, only : DataFolder !, ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows, RunMode
   Use DS_Select, only : tiny
   Use DS_Select, only : PolarAna, Stk_NEh
   Use DS_Select, only : NDataFil, datafile,  TimeBase, t_offset, AmplitudePlot, SMPowCut, I_ImgCut
   Use DS_Select, only : tCutl, tCutu, SourcTotNr, FileStatN, StatNCut
   Use DS_Select, only : QualIndic, RA, Maxd, Label, Iperm, SrcI20, NEhtBB, SpeedNEht
   Use DS_Select, only : Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   Use unque, only : sort
   IMPLICIT none
   Character*20 :: BoxOption, txt !, Utility, release
   character*100 ::  FileMain, datfile
   character*25 ::  extension!, OutFileLabel, SelFileName, PlotName, shellin
   Character(len=320) :: lineTXT !, OS
   integer ::  i,j, nxx, i_datfil, PrevSourcTotNr
   Real(dp) :: t,No,Ea,hi,SMPow
   Real(dp) :: Q, AmpltPlotRead
   Real(dp) :: xMinR,xMaxR,yMinR,yMaxR,zMinR,zMaxR,tMinR,tMaxR
   integer :: i_sequence, LastChar
!   Logical :: ZoomClip=.false.
   Logical :: First28, First29, RepackData, RefinePolarizObs
   Integer :: SourceNrIncr, ReadI12
   real :: ScalAmpl(1:4000), AmplMax, AmplStatN !, FileStatNp, AmplStatNp ! , FileStatNm, AmplStatNm
   Real :: Chi2pDF, StI, MaxSmPowQ, MaxSmPowU, MaxSmPowV, MaxSmPowI3 ,sx,Xx, I_img ! just for rewriting
   integer :: n_repack, PixPowOpt
   Real(dp) :: tp
   Integer :: i_src
   Complex :: Stks(1:6)    ! order: (1,1:3), (2,2:3), (3,3)
   !
   Maxd=23000
   Allocate( RA(1:4,1:maxd), Label(1,1:maxd), Iperm(1:maxd), SrcI20(1:maxd), Stk_NEh(1:6,1:maxd) )
   extension='TRIDx.csv' ! For TRI-D (beamformed) source position data file
   PolarAna = .true.
   First29=.true.
   SourcTotNr=0
   PrevSourcTotNr=0
   n_repack=0
   RepackData=.false.
   If(NDataFil.gt.1) RepackData=.true.
            !If(.not. Windows) call system_mem_usage(valueRSS)
   Do i_datfil=1,NDataFil  ! select one particular file (may be sequence)
      If((i_datfil.gt.1).and. (datafile(i_datfil).eq."")) exit
      nxx=0
      i_sequence=0
      LastChar=LEN_TRIM(datafile(i_datfil))
      !   write(2,*) 'RepackData-1', RepackData, First29
      Do While (i_sequence.lt.100)  ! run over the full sequnce of files for this name
         !write(2,*) trim(datafile(i_datfil)), LastChar, datafile(i_datfil)(LastChar:LastChar)
         datfile=datafile(i_datfil)
         If(LastChar.ge.2) Then
            If(datafile(i_datfil)(LastChar-1:LastChar-1).eq.'#') then
               If(i_sequence.eq.0) Then
                  datfile=datafile(i_datfil)(1:LastChar-2)
                  RepackData=.true.
               Else
                  write(datfile,"(A,i2.2)") datafile(i_datfil)(1:LastChar), i_sequence
               EndIf
               i_sequence=i_sequence+1 ! exit when =0
               !write(2,*) datfile
            Elseif (i_datfil .eq. 1) Then
               RepackData=.false.
            EndIf
         EndIf
         !write(2,*) 'RepackData-2', RepackData, First29
         FileMain=datfile  ! Base for output file
         datfile=TRIM(DataFolder)//trim(datfile)
         OPEN(unit=28,FILE=trim(datfile)//TRIM(extension), FORM='FORMATTED',STATUS='OLD',ACTION='READ', IOSTAT=nxx) ! space separated values
         If(nxx.ne.0) then   ! check weather this particular file can be opened
            Write(2,*) 'Problems opening file:"',trim(datfile)//TRIM(extension),'"'
            Close(Unit=28)
            If(First29) Then
               write(2,*) 'Calling the old data reader for TRI-D'
               Call DS_OldReadSelData_TRID
               Return
            EndIf
            exit
         endif
         !
         Read(28,"(A180)",IOSTAT=nxx) lineTXT
         If(nxx.ne.0) stop 'reading problem'
         n_repack=   n_repack + 10000
         If(First29 .and. RepackData) Then
            write(2,*) 'raw source data will be re-packed into file: "',trim(datfile)//'-R-'//TRIM(extension),'"'
            OPEN(unit=29,FILE=trim(datfile)//'-R-'//TRIM(extension), FORM='FORMATTED',STATUS='unknown',ACTION='write')
            write(29,"(A180)") lineTXT
         EndIf
         !
         !write(2,*) 'from data file, lineTXT:', lineTXT
         read(lineTXT,*,IOSTAT=nxx) tMinR, tMaxR,  TimeBase,  xMinR,xMaxR,yMinR,txt, PixPowOpt, RefinePolarizObs   !     Call SelectBB(xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR)
!      0.059      0.160   1153.00   9110.00 -15840.00   3750.00 17A-1:k  0 T 20  999   0.10 0
         !
         Read(28,"(A300)",IOSTAT=nxx) lineTXT   ! comment line
         If(First29) Then
            If(RepackData) write(29,"(A180)") lineTXT
            t_offset=TimeBase
            PolarAna=RefinePolarizObs
            First29=.false.  ! for repack option
         EndIf
         !write(2,*) 'RefinePolarizObs=',RefinePolarizObs,', PolarAna=',PolarAna
         If(AmplitudePlot.eq.Tiny) AmplitudePlot=10
         !
         ! Start actual reading
         j=0
         Chi2pDF=0.
         StI=0.
         ReadI12=0
         I_img=1.e9
         write(2,*) '!readAtrid, options',ReadI12, RefinePolarizObs, nxx, PolarAna
         do    ! loop over all source points in this file
            j=SourcTotNr+1
            If(RefinePolarizObs) Then
               If(ReadI12 .gt. 0) Then
                  read(28,*,iostat=nxx) i, RA(1:4,j), SrcI20(j), Chi2pDF, StI, Stk_NEh(1:6,j), I_img
               ElseIf(ReadI12 .lt. 0) Then
                  read(28,*,iostat=nxx) i, RA(1:4,j), SrcI20(j), Chi2pDF, StI, Stk_NEh(1:6,j)
               Else
                  Read(28,"(A320)",IOSTAT=nxx) lineTXT   ! comment line
                  read(lineTXT,*,iostat=nxx) i, RA(1:4,j), SrcI20(j), Chi2pDF, StI, Stk_NEh(1:6,j), I_img
                  ReadI12=1
                  If(nxx.ne.0) then
                     read(lineTXT,*,iostat=nxx) i, RA(1:4,j), SrcI20(j), Chi2pDF, StI, Stk_NEh(1:6,j)
                     I_img=1.e8
                     ReadI12=-1
                  Endif
                  write(2,*) '!readAtrid, ReadI12',ReadI12,I_img
               EndIf
            Else
               read(28,*,iostat=nxx) i, RA(1:4,j), SrcI20(j)
               Stk_NEh(1:6,j)=0.
            EndIf
            If(nxx.gt.0) then
               write(2,*) 'Read error:',j, Label(1,j), RA(1:4,j)
            ElseIf (nxx.lt.0) Then          !Write(2,*) 'EOF reached'
               exit
            Endif
            !
            Label(1,j)=n_repack+i
            If(RepackData) Then
               If(PolarAna) Then
                  write(29,"(i8,','4(f11.5,','),g13.6','f6.2,',',f12.6, 6(' , (',g12.4,',',g12.4,')'),g13.4)") Label(1,j), &
                     RA(1:4,j), SrcI20(j), Chi2pDF, StI, Stk_NEh(1:6,j), I_img
               Else
                  write(29,"(i8,','4(f11.5,','),g13.6','f6.2,',',f12.6, 6(' , (',g12.4,',',g12.4,')'))") Label(1,j), &
                     RA(1:4,j), SrcI20(j)
               EndIf
            EndIf
            !
            if(RA(2,j).le.NEhtBB(1) .or. RA(2,j).ge.NEhtBB(2)) cycle
            if(RA(3,j).le.NEhtBB(3) .or. RA(3,j).ge.NEhtBB(4)) cycle   ! [km]
            if(RA(4,j).le.NEhtBB(5) .or. RA(4,j).ge.NEhtBB(6)) cycle
            if(RA(1,j).le.NEhtBB(7) .or. RA(1,j).ge.NEhtBB(8)) cycle   ! [ms]
            if(RA(1,j).gt.tCutl .and. RA(1,j).lt.tCutu) cycle  ![ms]
            If( SrcI20(j) .lt. SMPowCut) cycle
            If( I_img .lt. I_ImgCut) cycle
            !
            !write(2,*)  'DS_ReadSelData_TRID', i,t,x,y,z,SMPow, SMPowCut  ! already in proper units for plotting
            SourcTotNr=SourcTotNr+1
            if(SourcTotNr.eq.maxd) then
               write(*,*) 'Max. dimension reached of', maxd,' at',Label(1,j)
               write(2,*) 'Max. dimension reached of', maxd,' at',Label(1,j),RA(1:4,j)
               exit
            EndIf
         enddo     ! loop over all source points in this file
         Close(Unit=28)  ! following is mainly important for multiple files-reads for TRI-D
         SourceNrIncr=SourcTotNr-PrevSourcTotNr
         AmplMax=-1
         !AmplStatNm=-1
         !AmplStatNp=-1
         AmplStatN =-1
         !If((FileStatN.gt.1) .and. (SourceNrIncr.ge.1)) then ! determine max amplitude and cuts
         ! This option appears problematic and needs thorough checking!!!!!!!!!!!!!!!!
         !  !   SourceNrIncr=SourcTotNr-PrevSourcTotNr
            !ScalAmpl(1:SourceNrIncr)=SrcI20(PrevSourcTotNr+1:SourcTotNr)
            !Call sort(SourceNrIncr, ScalAmpl(1:SourceNrIncr))  ! sort(n, a)
            !AmplMax=ScalAmpl(SourceNrIncr)
            !!If(FileStatNm.lt.SourceNrIncr) AmplStatNm=ScalAmpl(SourceNrIncr-FileStatNm)
            !!If(FileStatNp.lt.SourceNrIncr) AmplStatNp=ScalAmpl(SourceNrIncr-FileStatNp)
            !If(FileStatN.lt.SourceNrIncr)  AmplStatN =ScalAmpl(SourceNrIncr-FileStatN)
            !If(StatNCut) Then
            !   j=PrevSourcTotNr
            !   Do i=PrevSourcTotNr+1,SourcTotNr
            !      If(SrcI20(i) .gt. AmplStatN) Then
            !      j=j+1
            !      RA(1:4,j)=RA(1:4,i)
            !      Label(1,j)=Label(1,i)
            !      EndIf
            !   EndDo
            !   SourcTotNr=j
            !EndIf
         !EndIf
         Write(2,"(A, A15,A,I6,A,I6, 4(1pg11.3))") 'After file: ',trim(FileMain), ', SourcTotNr=',SourcTotNr, &
               ', increment=',SourceNrIncr, AmplStatN, AmplMax
               !, AmplStatNp, AmplStatN, AmplStatNm, AmplMax
         PrevSourcTotNr=SourcTotNr
         If(i_sequence.eq.0) exit ! to exit sequence loop
      EndDo ! i_sequence loop
   Enddo
   write(2,*) 'Last event read:',Label(1,j),' @ t=',RA(1,j),'[s]'
   If(RepackData) Then
      Close(Unit=29)
   EndIf
   !
   !
    Return
End Subroutine DS_ReadSelData_TRID
!===========================================================
Subroutine DS_OldReadSelData_TRID
!  Read Selected Data
!   integer, parameter :: maxd=123000
!   real*8, save :: RA(4,maxd)  ! 1=t [ms]  2-4= N,E,h in [km]
!   Integer, save :: Label(4,maxd)  ! Unique source label and amplitude and widths
!   real, save :: QualIndic(4,maxd)  ! Quality indicators
!   Complex, save :: Stk_NEh(1:6,maxd)   ! order: (1,1:3), (2,2:3), (3,3)
!   Logical :: PolarAna
!   Integer, save :: SourcTotNr  ! number of sources stored in RA, passing the selection criteria
   Use constants, only : dp, CI, pi, c_l
   use DataConstants, only : DataFolder !, ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows, RunMode
   Use DS_Select, only : tiny
   Use DS_Select, only : PolarAna, Stk_NEh
   Use DS_Select, only : NDataFil, datafile,  TimeBase, t_offset, AmplitudePlot, SMPowCut
   Use DS_Select, only : tCutl, tCutu, SourcTotNr, FileStatN, StatNCut
   Use DS_Select, only : QualIndic, RA, Maxd, Label, Iperm, SrcI20, xyztBB
   Use DS_Select, only : Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   Use unque, only : sort
   IMPLICIT none
   Character*20 :: BoxOption !, Utility, release
   character*100 ::  FileMain, datfile
   character*25 ::  extension, PolExten !, OutFileLabel, SelFileName, PlotName, shellin
   Character(len=180) :: lineTXT !, OS
   integer :: i,j, nxx, i_datfil, PrevSourcTotNr
   Real*8 :: t_start
   Real(dp) :: t,x,y,z,SMPow
   Real(dp) :: Q, AmpltPlotRead
   Real(dp) :: xMinR,xMaxR,yMinR,yMaxR,zMinR,zMaxR,tMinR,tMaxR
   integer :: i_sequence, LastChar
!   Logical :: ZoomClip=.false.
   Logical :: First28, First29, RepackData
   Integer :: SourceNrIncr
   real :: ScalAmpl(1:4000), AmplMax, AmplStatN !, FileStatNp, AmplStatNp ! , FileStatNm, AmplStatNm
   Real :: NoiseLevel,MaxSmPowQ, MaxSmPowU, MaxSmPowV, MaxSmPowI3 ,sx,Xx ! just for rewriting
   integer :: n_repack, PixPowOpt
   Real(dp) :: tp
   Integer :: i_src , i_slice
   Complex :: Stks(1:6)    ! order: (1,1:3), (2,2:3), (3,3)
   !
   Maxd=23000
   !Allocate( RA(1:4,1:maxd), Label(1,1:maxd), Iperm(1:maxd), SrcI20(1:maxd), Stk_NEh(1:6,1:maxd) )
   extension='IntfSpecPowMx_d.dat' ! For TRI-D (beamformed) source position data file
   PolExten ='IntfSpecCartStokes_d.dat' ! For TRI-D (beamformed) polarization data file
   PolarAna = .true.
   First28=.true.  ! Read timebase from sources file
   First29=.true.
   RepackData=.false.
   SourcTotNr=0
   PrevSourcTotNr=0
   n_repack=0
   If(NDataFil.gt.1) RepackData=.true.
            !If(.not. Windows) call system_mem_usage(valueRSS)
   Do i_datfil=1,NDataFil  ! select one particular file (may be sequence)
      If((i_datfil.gt.1).and. (datafile(i_datfil).eq."")) exit
      nxx=0
      i_sequence=0
      LastChar=LEN_TRIM(datafile(i_datfil))
      !   write(2,*) 'RepackData-1', RepackData, First29
      Do While (i_sequence.lt.100)  ! run over the full sequnce of files for this name
         !write(2,*) trim(datafile(i_datfil)), LastChar, datafile(i_datfil)(LastChar:LastChar)
         datfile=datafile(i_datfil)
         If(LastChar.ge.2) Then
            If(datafile(i_datfil)(LastChar-1:LastChar-1).eq.'#') then
               If(i_sequence.eq.0) Then
                  datfile=datafile(i_datfil)(1:LastChar-2)
                  RepackData=.true.
               Else
                  write(datfile,"(A,i2.2)") datafile(i_datfil)(1:LastChar), i_sequence
               EndIf
               i_sequence=i_sequence+1 ! exit when =0
               !write(2,*) datfile
            Elseif (i_datfil .eq. 1) Then
               RepackData=.false.
            EndIf
         EndIf
         !write(2,*) 'RepackData-2', RepackData, First29
         FileMain=datfile  ! Base for output file
         datfile=TRIM(DataFolder)//trim(datfile)
         OPEN(unit=28,FILE=trim(datfile)//TRIM(extension), FORM='FORMATTED',STATUS='OLD',ACTION='READ', IOSTAT=nxx) ! space separated values
         If(nxx.ne.0) then   ! check weather this particular file can be opened
            Write(2,*) 'Problems opening file:"',trim(datfile)//TRIM(extension),'"'
            Close(Unit=28)
            exit
         endif
         If(PolarAna) Then
            OPEN(unit=27,FILE=trim(datfile)//TRIM(PolExten), FORM='FORMATTED',STATUS='OLD',ACTION='READ', IOSTAT=nxx) ! space separated values
            If(nxx.ne.0) then   ! check weather this particular file can be opened
               Write(2,*) 'Problems opening file:"',trim(datfile)//TRIM(PolExten),'"'
               PolarAna=.false.
            Else
               Read(27,"(A180)") lineTXT
            endif
         EndIf
         n_repack=   n_repack + 10000
         If(First29 .and. RepackData) Then
            write(2,*) 'raw source data will be re-packed into file: "',trim(datfile)//'Repack'//TRIM(extension),'"'
            OPEN(unit=29,FILE=trim(datfile)//'-R-'//TRIM(extension), FORM='FORMATTED',STATUS='unknown',ACTION='write') ! space separated values
            If(PolarAna) Then
               write(2,*) 'raw source data will be re-packed into file: "',trim(datfile)//'Repack'//TRIM(PolExten),'"'
               OPEN(unit=30,FILE=trim(datfile)//'-R-'//TRIM(PolExten), FORM='FORMATTED',STATUS='unknown',ACTION='write') ! space separated values
               Write(30,*) lineTXT, ' Repacked'
            EndIf
         EndIf
         !
         Do
            Read(28,"(A180)",IOSTAT=nxx) lineTXT
            If(nxx.ne.0) stop 'InterfSrcSel-readingC'
            If(lineTXT(1:1).ne.'!') exit
            If(First29 .and. RepackData) write(29,"(A180)") lineTXT
            !Write(2,"(A)") TRIM(lineTXT)
         Enddo
         !write(2,*) 'from data file, lineTXT:', lineTXT
         read(lineTXT,*,IOSTAT=nxx) xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR, BoxOption, t_start, PixPowOpt     ! from the first line that does not start with !
         If(First29 .and. RepackData) Then
            write(29,"(6F8.2,2F9.3,A,F7.1,i3,' 0')") &
               xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR, ' NoBox ', t_start, PixPowOpt
         EndIf
         Call SelectBB(xMinR, xMaxR, yMinR, yMaxR, zMinR, zMaxR, tMinR, tMaxR)
         !
         Read(28,*) i, j, Q, SMPow, lineTXT, AmpltPlotRead, a1, b1, c1, a2, b2, c2, d2,NoiseLevel
         If(First29 .and. RepackData) Then
            write(29,*) &
                '0 ',j,' 0 0 ',Trim(lineTXT),AmpltPlotRead,' 0 0 0 0 0 0 0 ',NoiseLevel,  '1.0 !'
         EndIf
         !
         If(First28) Then
            If(TimeBase.eq.tiny) then
               t_offset=t_start
            Else
               t_offset=TimeBase
            EndIf
            First28=.false.
         EndIf
         If(AmplitudePlot.eq.Tiny) AmplitudePlot=AmpltPlotRead
         !Write(2,*)  Q, SMPow, TRIM(FileLabel), AmplitudePlot, a1, b1, c1, a2, b2, c2, d2
         !write(2,*) TRIM(BoxOption)
         If(TRIM(BoxOption).eq.'IntfBox') then
            !write(2,*) TRIM(BoxOption)
            Do i=1,8 ! skip 8 records
               Read(28,"(A180)",IOSTAT=nxx) lineTXT
            Enddo
         EndIf
         !
         t_start = t_start-t_offset
         !
         ! Start actual reading
         j=0
         do    ! loop over all source points in this file
            NXX=0
!         s=sqrt(MaxSmPowQ(i_slice)*MaxSmPowQ(i_slice)+MaxSmPowU(i_slice)*MaxSmPowU(i_slice))
!         X=(ATAN2(MaxSmPowU(i_slice),MaxSmPowQ(i_slice))/2.+AngOff)*180./pi
!         MaxSmPowI3  = I3/SMPowMx  where  SMPowMx depends on  PixPowOpt
            read(28,*,iostat=nxx)  i,t,x,y,z,SMPow, MaxSmPowQ, MaxSmPowU, MaxSmPowV, MaxSmPowI3 ,sx,Xx  ! already in proper units for plotting
            If(nxx.gt.0) then
               write(2,*) 'Read error:',i,t,x,y,z,SMPow, MaxSmPowQ, MaxSmPowU, MaxSmPowV, MaxSmPowI3 ,sx,Xx
            ElseIf (nxx.lt.0) Then
               !Write(2,*) 'EOF reached'
               exit
            Endif
            If(PolarAna) Then
               read(27,*,iostat=nxx)  i_slice, i_src,  tp, Stks(1:6)
               If(nxx.ne.0) then
                  write(2,*) '*******Read error polar data:', nxx,i,t,i_slice, i_src,  tp

                  write(2,*) Stks(1:6)
                  PolarAna=.false.
                  Close(unit=27)
                  If(RepackData) Close(unit=30)
               ElseIf( ABS(t-tp) .gt. 5.d-6) Then
                  write(2,*) '*******times in source and polar data not equal:',t, tp
                  PolarAna=.false.
                  Close(unit=27)
                  If(RepackData) Close(unit=30)
               EndIf
            Endif
            If(RepackData) Then
               write(29,"(i8,',',4(f11.5,','),g13.6,',',3f6.2,',',5g13.3)") n_repack+i,t,x,y,z,SMPow &
                  ,MaxSmPowQ, MaxSmPowU, MaxSmPowV, MaxSmPowI3 ,sx,Xx
               If(PolarAna) Then
                  write(30,"(i8,',',i6,',',f12.6, 6(' , (',g12.4,',',g12.4,')') )") n_repack+i_slice, i_src,  tp, Stks(1:6)
               EndIf
            EndIf
            !
            t=t+t_start  ! Same t-scale now as for first file
            if(x.le.xyztBB(1) .or. x.ge.xyztBB(2)) cycle
            if(y.le.xyztBB(3) .or. y.ge.xyztBB(4)) cycle   ! [km]
            if(z.le.xyztBB(5) .or. z.ge.xyztBB(6)) cycle
            if(t.le.xyztBB(7) .or. t.ge.xyztBB(8)) cycle   ! [ms]
            if(t.gt.tCutl .and. t.lt.tCutu) cycle  ![ms]
            !
            !write(2,*)  'DS_ReadSelData_TRID', i,t,x,y,z,SMPow, SMPowCut  ! already in proper units for plotting
            If( SMPow .lt. SMPowCut) cycle
            SourcTotNr=SourcTotNr+1
      ! Jan '25' chnged to NEh notatiom
            RA(1,SourcTotNr)=t ;  RA(2,SourcTotNr)=y ;  RA(3,SourcTotNr)=x ;  RA(4,SourcTotNr)=z   ! units [ms], [km], [km], [km]
            Label(1,SourcTotNr)=i
            !Label(2,SourcTotNr)=SMPow*AmplScale
            SrcI20(SourcTotNr)=SMPow
            !Label(3,SourcTotNr)=SourcTotNr  !  to keep track of the polorization observables after re-sorting
            If(PolarAna) Stk_NEh(1:6,SourcTotNr) = Stks(1:6)
            if(SourcTotNr.eq.maxd) then
               write(*,*) 'Max. dimension reached of', maxd,' at',i
               write(2,*) 'Max. dimension reached of', maxd,' at',i,t
               exit
            EndIf
         enddo     ! loop over all source points in this file
         Close(Unit=28)  ! following is mainly important for multiple files-reads for TRI-D
         If(PolarAna) Close(Unit=27)
         SourceNrIncr=SourcTotNr-PrevSourcTotNr
         AmplMax=-1
         !AmplStatNm=-1
         !AmplStatNp=-1
         AmplStatN =-1
         If((FileStatN.gt.1) .and. (SourceNrIncr.ge.1)) then ! determine max amplitude and cuts
            SourceNrIncr=SourcTotNr-PrevSourcTotNr
            ScalAmpl(1:SourceNrIncr)=SrcI20(PrevSourcTotNr+1:SourcTotNr)
            Call sort(SourceNrIncr, ScalAmpl(1:SourceNrIncr))  ! sort(n, a)
            AmplMax=ScalAmpl(SourceNrIncr)
            !If(FileStatNm.lt.SourceNrIncr) AmplStatNm=ScalAmpl(SourceNrIncr-FileStatNm)
            !If(FileStatNp.lt.SourceNrIncr) AmplStatNp=ScalAmpl(SourceNrIncr-FileStatNp)
            If(FileStatN.lt.SourceNrIncr)  AmplStatN =ScalAmpl(SourceNrIncr-FileStatN)
            If(StatNCut) Then
               j=PrevSourcTotNr
               Do i=PrevSourcTotNr+1,SourcTotNr
                  If(SrcI20(i) .gt. AmplStatN) Then
                  j=j+1
                  RA(1:4,j)=RA(1:4,i)
                  Label(1,j)=Label(1,i)
                  EndIf
               EndDo
               SourcTotNr=j
            EndIf
         EndIf
         Write(2,"(A, A15,A,I6,A,I6, 4(1pg11.3))") 'After file: ',trim(FileMain), ', SourcTotNr=',SourcTotNr, &
               ', increment=',SourceNrIncr, AmplStatN, AmplMax
               !, AmplStatNp, AmplStatN, AmplStatNm, AmplMax
         PrevSourcTotNr=SourcTotNr
         First29=.false.  ! for repack option
         If(i_sequence.eq.0) exit ! to exit sequence loop
      EndDo ! i_sequence loop
   Enddo
   write(2,*) 'Last event read:',i,' @ t=',t,'[s]'
   If(RepackData) Then
      Close(Unit=29)
      If(PolarAna) Close(Unit=30)
   EndIf
   !
   !
    Return
End Subroutine DS_OldReadSelData_TRID
!===========================================================
Subroutine DS_ReadSelData_ATRID
!  Read Selected Data
!   integer, parameter :: maxd=123000
!   real*8, save :: RA(4,maxd)  ! 1=t [ms]  2-4= E,N,h in [km]
!   Integer, save :: Label(4,maxd)  ! Unique source label and amplitude and widths
!   real, save :: QualIndic(4,maxd)  ! Quality indicators
!   Complex, save :: Stk_NEh(1:6,maxd)    ! order: (1,1:3), (2,2:3), (3,3)
!   Logical :: PolarAna
!   Integer, save :: SourcTotNr  ! number of sources stored in RA, passing the selection criteria
   Use constants, only : dp, sample_ms
   use DataConstants, only : DataFolder !, ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows, RunMode
   Use DS_Select, only : tiny, ZoomBox, tCutl, tCutu, RMS_ns, SMPowCut, I_ImgCut,  TimeBase, t_offset, IntensSpread
   Use DS_Select, only : RA, Label, Maxd, SourcTotNr, xyztBB, t_offset, NDataFil, datafile, PolarAna, SrcISpr, SpeedNEht
   Use DS_Select, only : SrcWidth, Iperm, SrcChi2, SrcI20, SrcI3, SrcUn, SrcLin, SrcCirc, SrcPZen, SrcPAzi, Stk_NEh
!   Use DS_Select, only : Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   IMPLICIT none
   Character*1 :: Marker !
   character*100 ::  FileMain, datfile
   character*25 ::  extension, PolExten !, OutFileLabel, SelFileName, PlotName, shellin
   Character(len=350) :: lineTXT !, OS
   integer :: i,j,k, nxx, i_datfil, PrevSourcTotNr
   Real*8 :: t_start
   Real(dp) :: t,x,y,z, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi
   !Real(dp) :: Q, AmpltPlotRead
   Real(dp) :: xMinR,xMaxR,yMinR,yMaxR,zMinR,zMaxR,tMinR,tMaxR, chi2cut
!   Logical :: ZoomClip=.false.
   Integer :: SourceNrIncr
   !integer :: PixPowOpt
   Real(dp) :: tp, velcty(3)
   Real :: Re_Stks(1:6),Im_Stks(1:6)
   Integer :: Width, i_sequence, LastChar, NullRead, n_repack
   Complex :: Stks(1:6)    ! order: (1,1:3), (2,2:3), (3,3)
   Logical :: RepackData, First29, nonBracket=.false., Sequence
   Integer :: iRed, iSrc, NrFilesRed, FileFirstSrc(0:NDataFil), ReadI12
   Real(dp) :: FileMin(1:NDataFil), FileMax(1:NDataFil), dist, I_img
   !
!         i_peak, SourceTime_ms(i_Peak), SourcePos(1:3,i_Peak)/1000.,  PeakWidth(i_Peak), &
!         Chi2(i_Peak), I20, I3(i_Peak)*100., SourceUn(i_Peak)*100., SourceLin(i_Peak)*100., SourceCirc(i_Peak)*100., &
!         SourcePolZen(1,i_Peak), SourcePolAzi(1,i_Peak),  Stk_NEh(1,1:3,i_Peak), Stk_NEh(2,2:3,i_Peak), Stk_NEh(3,3,i_Peak)
   maxd=13000
   Allocate( RA(1:4,1:maxd), Label(1,1:maxd), SrcWidth(1:maxd), Iperm(1:maxd), SrcChi2(1:maxd), SrcI20(1:maxd), SrcI3(1:maxd), &
      SrcUn(1:maxd), SrcLin(1:maxd), SrcCirc(1:maxd), SrcPZen(1:maxd), SrcPAzi(1:maxd), Stk_NEh(1:6,1:maxd), SrcISpr(1:maxd) )
   !
   PolarAna = .true.
   chi2cut=RMS_ns
   extension='ATRID.csv' ! For ATRID (beamformed) source position data file
   SourcTotNr=0
   PrevSourcTotNr=0
   FileFirstSrc(0)=0
   NrFilesRed=0
   n_repack=0
   RepackData=.false.
   First29=.true.
   velcty(1:3)=SpeedNEht(1:3)/1.e6 ! [km/ms]
   Do i_datfil=1,NDataFil  ! select one particular file (may be sequence)
      If((i_datfil.gt.1).and. (datafile(i_datfil).eq."")) exit
      nxx=0
      i_sequence=0
      NullRead=0
      LastChar=LEN_TRIM(datafile(i_datfil))
      !   write(2,*) '!RepackData-1', RepackData, First29
      Do While (i_sequence.lt.100)  ! run over the full sequnce of files for this name
      !   write(2,*) "!"//trim(datafile(i_datfil)), LastChar, datafile(i_datfil)(LastChar:LastChar)
         datfile=datafile(i_datfil)
         If(LastChar.ge.2) Then
            If(datafile(i_datfil)(LastChar-1:LastChar-1).eq.'#') then
               Sequence=.true.
               If(i_sequence.eq.0) Then
                  datfile=datafile(i_datfil)(1:LastChar-2)
!                  RepackData=.true.
               Else
                  write(datfile,"(A,i2.2)") datafile(i_datfil)(1:LastChar), i_sequence
               EndIf
               i_sequence=i_sequence+1 ! exit when =0
               !write(2,*) datfile
            Elseif (i_datfil .eq. 1) Then
               Sequence=.false.
               RepackData=.false.
               !i_sequence=101  ! do not cycle
            EndIf
         EndIf
         !   write(2,*) 'RepackData-1', RepackData, First29
         !write(2,*) trim(datafile(i_datfil)), LastChar, datafile(i_datfil)(LastChar:LastChar), i_sequence, datfile
         !datfile=datafile(i_datfil)
         FileMain=datfile  ! Base for output file
         datfile=TRIM(DataFolder)//trim(datfile)
         OPEN(unit=28,FILE=trim(datfile)//TRIM(extension), FORM='FORMATTED',STATUS='OLD',ACTION='READ', IOSTAT=nxx) ! space separated values
         If(nxx.ne.0) then   ! check wether this particular file can be opened
            Write(2,*) 'Problems opening file:"',trim(datfile)//TRIM(extension),'"',i_sequence,i_datfil,NullRead,NDataFil
            Close(Unit=28)
            NullRead=NullRead+1
            If(Sequence .and. NullRead.lt.10) Then  ! stop after 10 files that do not exist
               cycle
            Else
               exit
            EndIf
         Else
            NullRead=0
         endif
         !
         ! Start actual reading
         j=0
         read(28,*,iostat=nxx) t_start
         If(TimeBase.eq.tiny) then
            TimeBase=t_start
         EndIf
         t_offset=TimeBase
         read(28,*,iostat=nxx) lineTxT  ! skip first comment line
         n_repack=   n_repack + 10000
!         If(First29 .and. RepackData) Then
!            write(2,*) 'raw source data will be re-packed into file: "',trim(datfile)//'-R-'//TRIM(extension),'"'
!            OPEN(unit=29,FILE=trim(datfile)//'-R-'//TRIM(extension), FORM='FORMATTED',STATUS='unknown',ACTION='write')
!            write(29,*) t_start
!            write(29,"(A)") Trim(lineTXT)
!            First29=.false.  ! for repack option
!         EndIf
         nonBracket=.false.
         ReadI12=0
         I_img=1.e8
         do    ! loop over all source points in this file
            nxx=0
            Read(28,"(A1,A350)",IOSTAT=nxx) Marker, lineTXT
            If (nxx.lt.0) Then    ! Write(2,*) 'EOF reached'
               exit
            Endif
            If(marker.eq.'!') Then
               cycle
            ElseIf(marker.ne.'S') Then
               nonBracket=.true.
            !   write(2,*) 'problem: ',Marker, i,t,x,y,z,width, chi2
            !   cycle
            EndIf
            If(nonBracket) Then
               If(ReadI12 .eq. 0) Then
                  read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  &
                     (Re_Stks(k),Im_Stks(k), k=1,6), I_img
                  ReadI12=1
                  If(nxx.ne.0) then
                     read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  &
                        (Re_Stks(k),Im_Stks(k), k=1,6)
                     I_img=1.e8
                     ReadI12=-1
                  Endif
                  !write(2,*) '!readAtrid, ReadI12',ReadI12,I_img
               ElseIf(ReadI12 .lt. 0) Then
                     read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  &
                        (Re_Stks(k),Im_Stks(k), k=1,6)
               Else
                  read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  &
                     (Re_Stks(k),Im_Stks(k), k=1,6), I_img
               EndIf


               !read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  &
               !   (Re_Stks(k),Im_Stks(k), k=1,6)
               Stks(1:6)=CMPLX(Re_Stks(1:6),Im_Stks(1:6))
            Else
               read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, ISpr, I20, I3, Un, Lin, Circ,  Zen, Azi,  Stks(1:6)
            EndIf
            If(nxx.gt.0) then
               read(lineTXT,*,iostat=nxx) i,t,y,x,z,width, chi2, I20, I3, Un, Lin, Circ,  Zen, Azi,  Stks(1:6)
               ISpr=0.
               If(nxx.gt.0) then
                  write(2,*) 'ATRI-D Read error: nonBracket=',nonBracket,i,t,x,y,z, Re_Stks(:)
                  write(2,*) 'line:',Marker, lineTXT
                  cycle
               EndIf
            Endif
            !      write(2,*) 'line:',Marker, lineTXT
            !write(2,*) 'no problem yet(1): ',Marker, i,t,x,y,z,width, chi2,  Stks(1:6)
            !
            y=y + (SpeedNEht(4)-t)*velcty(1)
            x=x + (SpeedNEht(4)-t)*velcty(2)
            z=z + (SpeedNEht(4)-t)*velcty(3)   ! units [ms], [km], [km], [km]
            if(x.le.xyztBB(1) .or. x.ge.xyztBB(2)) cycle
            if(y.le.xyztBB(3) .or. y.ge.xyztBB(4)) cycle   ! [km]
            !write(2,*) '! yet(y): ',Marker, i,t,x,y,z,width, chi2,  Stks(1:6)
            if(z.le.xyztBB(5) .or. z.ge.xyztBB(6)) cycle
            !write(2,*) '! yet(z): ',Marker, i,t,x,y,z,xyztBB(7) , xyztBB(8)
            if(t.le.xyztBB(7) .or. t.ge.xyztBB(8)) cycle   ! [ms]
            !write(2,*) '! yet(c): ',Marker, i,t,x,y,z,  I_img , I_ImgCut
            if(t.gt.tCutl .and. t.lt.tCutu) cycle  ![ms]
            !write(2,*) '! yet(i): ',Marker, i,t,x,y,z,  I_img , I_ImgCut
            If( I_img .lt. I_ImgCut) cycle
            !
            !write(2,*)  'DS_ReadSelData_TRID', i,t,x,y,z,I20, SMPowCut,ISpr  ! already in proper units for plotting
            If( I20 .lt. SMPowCut) cycle
            If( chi2 .gt. chi2Cut) cycle
            If( ISpr .gt. IntensSpread) cycle
            !write(2,*) 'Passed: ',Marker, i,ISpr, SMPowCut,chi2, chi2Cut
            !
            SourcTotNr=SourcTotNr+1
         ! Jan '25' chnged to NEh notatiom, SpeedNEht
            RA(1,SourcTotNr)=t ;
            RA(2,SourcTotNr)=y
            RA(3,SourcTotNr)=x
            RA(4,SourcTotNr)=z  ! units [ms], [km], [km], [km]
            Label(1,SourcTotNr)=i
            SrcWidth(SourcTotNr)= Width
            SrcChi2(SourcTotNr)= Chi2
            SrcISpr(SourcTotNr)= ISpr
            SrcI20(SourcTotNr)= I20
            SrcI3(SourcTotNr)= I3
            SrcUn(SourcTotNr)= Un
            SrcLin(SourcTotNr)= Lin
            SrcCirc(SourcTotNr)= Circ
            SrcPZen(SourcTotNr)= Zen
            SrcPAzi(SourcTotNr)= Azi
            Stk_NEh(1:6,SourcTotNr)= Stks(1:6)
            !
            !write(2,*) 'line:',SourcTotNr, Marker, lineTXT
            !  Check if close (in time&space) to another source, disqualify the worst chi^2
            !  Difficulty is that this should be done using time at the core, since otherwise biases are inflicted, ignore this as this will be timeconsuming.
            ! 10 m distance corresponds to 30 ns=6 samples, Usual width in ATRID gt 20, so forget
            Do iRed=1,NrFilesRed
               If(FileMin(iRed) .gt. t) cycle
               If(FileMax(iRed) .lt. t) cycle
               !write(2,*) '!DS_ReadSelData_ATRID,',ired,FileMin(iRed), FileMax(iRed),NrFilesRed
               Do iSrc=FileFirstSrc(iRed-1)+1,FileFirstSrc(iRed)
                  If((RA(1,SourcTotNr)-RA(1,iSrc)) .gt. sample_ms*(SrcWidth(SourcTotNr)+SrcWidth(iSrc))/4 ) cycle ! sources are far enough in time
                  Dist=sqrt(sum((RA(2:4,SourcTotNr)-RA(2:4,iSrc))**2))
                  If(dist .gt. 0.005) cycle
                  ! keep the one with the best chi^2
                  !write(2,*) '!DS_ReadSelData_ATRID, double source',iSrc, SourcTotNr, Label(1,iSrc),Label(1,SourcTotNr),iRed
                  If(SrcChi2(SourcTotNr).lt.SrcChi2(iSrc)) Then ! replace the old one with the new
                     RA(1:4,iSrc)=RA(1:4,SourcTotNr)
                     Label(1,iSrc)=Label(1,SourcTotNr)
                     SrcWidth(iSrc)=SrcWidth(SourcTotNr)
                     SrcChi2(iSrc)=SrcChi2(SourcTotNr)
                     SrcISpr(iSrc)=SrcISpr(SourcTotNr)
                     SrcI20(iSrc)=SrcI20(SourcTotNr)
                     SrcI3(iSrc)=SrcI3(SourcTotNr)
                     SrcUn(iSrc)=SrcUn(SourcTotNr)
                     SrcLin(iSrc)=SrcLin(SourcTotNr)
                     SrcCirc(iSrc)=SrcCirc(SourcTotNr)
                     SrcPZen(iSrc)=SrcPZen(SourcTotNr)
                     SrcPAzi(iSrc)=SrcPAzi(SourcTotNr)
                     Stk_NEh(1:6,iSrc)=Stk_NEh(1:6,SourcTotNr)
                  EndIf
                  SourcTotNr=SourcTotNr-1
                  If(FileFirstSrc(iRed).ge.SourcTotNr) exit
               EndDo
            EndDo
!            If(RepackData) Then
!               write(29,"(A,A)") Marker, TRIM(lineTXT)
!            EndIf
            if(SourcTotNr.eq.maxd) then
               write(*,*) 'Max. dimension reached of', maxd,' at',i
               write(2,*) 'Max. dimension reached of', maxd,' at',i,t
               exit
            EndIf
         enddo     ! loop over all source points in this file
         Close(Unit=28)  ! following is mainly important for multiple files-reads
         SourceNrIncr=SourcTotNr-PrevSourcTotNr
         If(SourceNrIncr.gt.0 .and. (NrFilesRed .lt. NDataFil)) Then
            NrFilesRed=NrFilesRed+1
            FileMin(NrFilesRed)=RA(1,PrevSourcTotNr+1) ! =tmin of this dataset
            FileMax(NrFilesRed)=RA(1,SourcTotNr) ! =tmax of this dataset
            FileFirstSrc(NrFilesRed)= SourcTotNr
         EndIf
         Write(2,"(A, A15,A,I6,A,I6, 4(1pg11.3))") 'After file: ',trim(FileMain), ', SourcTotNr=',SourcTotNr, &
               ', increment=',SourceNrIncr
         PrevSourcTotNr=SourcTotNr
         If(i_sequence.eq.0) exit ! to exit sequence loop
      EndDo ! i_sequence loop
   Enddo
   write(2,*) 'Last event read:',i,' @ t=',t,'[s]'
!   If(RepackData) Then
!      Close(Unit=29)
!   EndIf
   !
    Return
End Subroutine DS_ReadSelData_ATRID
!=========================================
Module AmpFit
contains
!===============================================
Subroutine AmplitudeFitTracks(TrackNr,TrackLenMax,TrackNrMax,TrackENR,TrackE)
   ! Make Source amplitude histogram and fit this with exp or power law
   IMPLICIT none
   Integer, intent(in) :: TrackNr,TrackLenMax,TrackNrMax
   Integer, intent(in) :: TrackENr(TrackLenMax), TrackE(TrackLenMax,TrackNrMax)
   Integer :: i ! ,k, i_Ampl, Count
   !Character*8 :: extension
   !   write(2,*) 'long track',i_LongTr,' has ',t_MTL,'bins of ',dt_MTL,'[ms]'
   do i=1,TrackNr
      !write(extension,"(A2,i1,A4)") '_s',nxx,'.dat' !,&
      !write(extension,"(i1,A4)") i,'.dat' !,&
      !
      write(2,"(A,2I2)") 'fitting source strengths along track#',i, TrackNr
      Call AmplitudeFit(TrackENr(i), SourceNrs=TrackE(1,i))
      !write(2,*) 'AmplitudeFitTracks: AmplitudeFit(',TrackENr(i), TrackE(1,i),i
      write(2,"(A,2I2)") 'End fitting source strengths along track#',i, TrackNr
      Call Flush(2)
      !close(unit=27)
   enddo
    !
   Return
End Subroutine AmplitudeFitTracks
!===============================================
Subroutine AmplitudeFit(NrSources, SourceNrs, SelFileName)
   ! Make Source amplitude histogram and fit this with exp or power law
   ! d_Ampl is stepsize in amplitude, integer
   !      write(29,"(1x,i8,4(2x,g14.8),3x,F7.2,2x,I3,2x,I3)")  Label(1,j),RA(1:4,j), Label(2,j)/100., Label(3:4,j)
   ! Writes files  trim(datfile)//??//'.dat'
   ! When SourceNrs(i) present it contains the list of source numbers that are to be considered
   ! NrSources: number to be considered
   !Use Tracks, only :  Label
   ! contains amplitudes as integers
   !Use Tracks, only : Nmax_Ampl, AmplScale, MaxAmplFitPercent
   ! Nmax_Ampl: Maximum number of bins in histogram, determines max amplitude that can be fitted.
   ! AmplScale: factor (>1) used to convert amplitudes to integers as needed for Label(2,:)
   ! d_AmplScale: bin-size for histogramming the scaled amplitudes before fitting
   ! MaxAmplFitPercent: Maximum percentile of sources in overflow bin
   !Use Tracks, only : a1,b1,c1,d1,a2,b2,c2,d2,a3,b3,c3,d3
   ! extracted parameters of designated fit functions
   ! Presently: 1== (modified) exponential; 2== (modified)powerlaw; 3=not used
   !
   ! internal AmplitudeFit parameters =======================
   !Use Tracks, only : Selection_sort, i_AmplTh, Ampl_Hist, FitFunc
   ! i_AmplTh: Index of first bin in scaled amplitude histogram that is fitted.
   ! Ampl_Hist: actual histogram of amplitudes
   ! FitFunc: Function that is used
   Use DS_Select, only : Label, Iperm, SrcI20_r, MaxAmplFitPercent, Nmax_Ampl, Ampl_Hist, Ampl_Hist_W, FitFunc
   Use DS_Select, only : Nrm, a1,b1,c1,d1,ChiSq1,Nrm1, a2,b2,c2,d2,ChiSq2,Nrm2, a3,b3,c3,d3,ChiSq3 ! parameters for describing the amplitude distribution
   Use DS_Select, only : i_AmplTh, Ampl
   Use unque, only : sort
   IMPLICIT none
   Integer, intent(in) :: NrSources
   Integer, intent(in), optional :: SourceNrs(1:NrSources)
   character(len=*), intent(inout), optional :: SelFileName
   !Integer :: SourceAmp(1:NrSources)  !  Amplitudes of sources in the i^th track
   real :: SourceAmp(1:NrSources)  !  Amplitudes of sources in the i^th track
   !
   Integer :: i,k, i_Ampl, i_AmplMax, i_cut, i_MaxFit,N_bins
   Integer ( kind = 4 ) :: meqn, nvar  ! Number of data points to fit & number of parameters
   Character*8 :: extension
   Real*8 :: Max_Ampl, Ampl10, X(4),ChiSQDF, AmplBin, Counts2BinValue, ZeroErr=1., HistNrm ! 0.25
   Real*8 :: Fit_exp(Nmax_Ampl), Fit_pow(Nmax_Ampl),a,b,c, d_AmplScale
   Real*8, save :: Tiny=epsilon(Tiny)
   !
   !write(extension,"(A2,i1,A4)") '_s',nxx,'.dat' !,&
   !write(extension,"(i1,A4)") i,'.dat' !,&
   !OPEN(unit=27,FILE='files/'//trim(datfile)//'_??_'//trim(extension),FORM='FORMATTED',STATUS='unknown')
   !write(27,"('! nr', 4(1x,A14),3x,3(1x,A12),2x,A10)") 't [ms]','E [km]','N','h','v_E','v_N','v_h','v [10^6m/s]'
   !
   !If(present(SelFileName)) write(2,*) 'A; SelFileName:"',SelFileName,'"'
   If(NrSources.lt.20) Then
      Write(2,*) 'this track has too few sources for amplitude analysis, #=',NrSources
      If(present(SelFileName)) SelFileName=""
      Return
   EndIf
   If(present(SourceNrs)) Then
      Do i=1,NrSources
         SourceAmp(i)=SrcI20_r(SourceNrs(i))
      Enddo
   Else
      SourceAmp(1:NrSources)=SrcI20_r(1:NrSources)
      write(2,"(A,I6,A)") 'Fit amplitude spectrum of all',NrSources,' sources'
   EndIf
   !CALL Selection_sort(SourceAmp)  ! Re-order  sources according to pulse amplitude
   CALL sort(NrSources, SourceAmp)  ! Re-order  sources according to pulse amplitude
   !
   Fit_exp(:)=0.0
   Fit_pow(:)=0.0
   N_bins=-1
   !
   If(MaxAmplFitPercent.lt.0.) MaxAmplFitPercent=0.1
   Max_Ampl=SourceAmp(NrSources)
   Ampl10=SourceAmp(NrSources*9/10) ! 10 percentile amplitude
   write(2,"(A,I8,A,F9.1,A,F10.2,A,F9.2,A,I4)") 'Amplitudes (#=',NrSources,'), max@', Max_Ampl, &
      ', 5-pctile@', SourceAmp(NrSources*95/100), ', 10-pctile@', Ampl10
   i_cut=NrSources*(1.-MaxAmplFitPercent/100)
   If(i_cut.ge.0) then
      If(i_cut.eq.0) i_cut=1
      write(2,"(A,F7.3,A,F10.2,A,I4,F8.2)") 'Amplitude with ', MaxAmplFitPercent, &
         'pctile as included in fit @', SourceAmp(i_cut),', i_cut=', i_cut, SourceAmp(1)
   Else
      i_cut=NrSources  !  No sources in fit
   Endif
   !
   d_AmplScale=1.1  ! factor for log bins
   ! Automatic scaling
   If(NrSources.gt.50) Then
      N_bins=Nmax_Ampl-2  ! -2 for a stable fit with analytic function
      If(NrSources.lt.N_bins) N_bins=NrSources/10
      d_AmplScale=log(1.d0*SourceAmp(NrSources)/SourceAmp(1))/N_bins
      d_AmplScale=exp(d_AmplScale)
      !write(2,*) 'Automatic amplitude histogram scaling;', d_AmplScale, N_bins, &
      !      SourceAmp(1)/AmplScale, SourceAmp(NrSources)/AmplScale
      !write(2,*) ';', d_AmplScale**N_bins, 1.* SourceAmp(NrSources)/SourceAmp(1)
   EndIf
   !
   AmplBin=SourceAmp(1)/d_AmplScale  ! scaled up by factor 1/AmplScale, always start in the first bin
   i_Ampl=1
   i_MaxFit=0
   Ampl_Hist(:)=0
   HistNrm=0.  ! =\int I N(I) dI
   !Ampl10=0.
   !write(2,*) 'AmplitudeFit: SourceAmp(1)', SourceAmp(1), AmplBin, i_cut
   Do k=1,NrSources
      Do While( SourceAmp(k) .gt. AmplBin)  ! start from the smallest amplitude and fill up bins
         Counts2BinValue=(AmplBin*(d_AmplScale-1.))
         Ampl_Hist_W(i_Ampl)= Counts2BinValue/sqrt(Ampl_Hist(i_Ampl)+ZeroErr)   ! Calculate fitting weight for previous bin
         Ampl(i_Ampl)=AmplBin*(1.+d_AmplScale)/2.  ! In true units
         Ampl_Hist(i_Ampl)=Ampl_Hist(i_Ampl)/Counts2BinValue
         HistNrm=HistNrm + Ampl_Hist(i_Ampl)*Ampl(i_Ampl)*AmplBin*(d_AmplScale-1.)
         !Ampl10=Ampl10 + Ampl_Hist(i_Ampl)/AmplScale*AmplBin*(d_AmplScale-1.)  ! equals tot nr of sources, as it should
         ! chi^2 = sum_i (Ampl_Hist(i) - model) * Ampl_Hist_W(i)
         !write(2,*) k, i_Ampl, AmplBin,Ampl(i_Ampl), Ampl_Hist(i_Ampl)*Counts2BinValue, Ampl_Hist_W(i_Ampl)/Counts2BinValue
         AmplBin=AmplBin*d_AmplScale
         !write(2,*) 'AmplitudeFit: SourceAmp(k)',k, SourceAmp(k),i_Ampl, AmplBin
         If(i_cut .gt. k) i_MaxFit=i_Ampl+1   !  Still include this bin in fitting
         i_Ampl=i_Ampl+1  ! start to fill next bin
         If(i_Ampl .ge. Nmax_Ampl) goto 9
      Enddo
      Ampl_Hist(i_Ampl)=Ampl_Hist(i_Ampl)+1.
   EndDo
9  Continue
   !write(2,*) NrSources, SourceAmp(NrSources) , AmplBin, Ampl_Hist(i_Ampl), i_Ampl, Ampl10, HistNrm
   Counts2BinValue=(AmplBin*(d_AmplScale-1.))
   Ampl_Hist_W(i_Ampl)= Counts2BinValue/sqrt(Ampl_Hist(i_Ampl)+ZeroErr)   ! Calculate fitting weight for previous bin
   Ampl(i_Ampl)=AmplBin*(1.+d_AmplScale)/2.  ! In true units
   Ampl_Hist(i_Ampl)=Ampl_Hist(i_Ampl)/Counts2BinValue
   !write(2,*) N_bins, i_Ampl, Ampl(i_Ampl), Ampl_Hist(i_Ampl), Ampl_Hist_W(i_Ampl)
   i_AmplMax=i_Ampl
   If(i_Ampl .ge. Nmax_Ampl) Then
      Ampl_Hist(i_Ampl)=Ampl_Hist(i_Ampl)+NrSources-k  !  Fill out the highest bin with remainder, when necessary
      i_AmplMax=Nmax_Ampl-1
      write(2,*) 'i_Ampl .ge. Nmax_Ampl', i_Ampl,Nmax_Ampl, AmplBin,Ampl(i_Ampl)
   EndIf
   Flush(unit=2)
   If(i_MaxFit.eq.0) i_MaxFit=i_AmplMax
   !write(2,*) i_AmplMax, NrSources, ', i_MaxFit:',i_MaxFit
   !write(2,*) Ampl(i_AmplMax), SourceAmp(NrSources), AmplBin
   !
   !If(present(SelFileName)) write(2,*) '(B,SelFileName:"',SelFileName,'"'
   !flush(unit=2)
   !
   !write(2,*) 'Ampl_Hist',Ampl_Hist(1:20)
   !write(2,*) 'bins of max etc:',Max_Ampl, i_AmplZero, i_AmplMax, d_Ampl,Ampl_Hist(11)
   !write(2,*) d_Ampl,AmplScale,d_AmplScale
   a1=0.; b1=0.; c1=0.
   !goto 5
   !
   i_AmplTh=1 ! first index for fitting in histogram
   Fit_exp(1:i_AmplTh)=0.
   Meqn = i_MaxFit-i_AmplTh+1      ! number of equations
   !FitFunc=0  ! b*exp(-a*Ampl)  a=x(1)/d_Ampl
   !FitFunc=2 ; nvar= 3 ! b*exp(-a*A-c/A)  a=x(1)/d_Ampl
   FitFunc=3 ; nvar= 3 ! b*exp(-a*A-c/A^2)  a=x(1)/d_Ampl
   x(1)=1/20.   ! CalcN = exp(-X_p(1)*Ampl+X_p(2))
   X(2)=log(Ampl_Hist(i_AmplTh))+ X(1)*ampl(i_AmplTh)
   X(3)=0.
   Call FitAmpl(Meqn, nvar, X,ChiSq1, Fit_exp(i_AmplTh) )
   a1=X(1)
   b1=(x(2))
   c1=x(3)
   d1=0.
   If(Meqn.lt.0) Then ! no fitting possible
      write(2,*) 'no fitting possible of a1--d1'
      flush(unit=2)
      goto 5
   EndIf
   b1=exp(x(2))
   !goto 8
   If(c1.lt.0.) then
      i_AmplTh=4 ! first index for fitting in histogram
      Fit_exp(1:i_AmplTh)=0.
      Meqn = i_MaxFit-i_AmplTh+1      ! number of equations
      FitFunc=0 ; nvar= 2 ! exp(b-a*A)  a=x(1)/d_Ampl
      x(1)=1/20.   ! CalcN = exp(-X_p(1)*Ampl+X_p(2))
      X(2)=log(Ampl_Hist(i_AmplTh))+ X(1)*ampl(i_AmplTh)
      X(3)=0.
      Call FitAmpl(Meqn, nvar, X,ChiSq1, Fit_exp(i_AmplTh) )
      a1=X(1)
      b1=exp(x(2))
      c1=0
   Endif
   !Goto 1 ! --------------------
   !
5   FitFunc=5 ; nvar= 3  ! F(A)=b (A)^(-a)*exp(-c/A)
   !In GLE: d8 = d_bin*b2*(x)^(-a2)*exp(-c2/x-d2/x^2) with x is the amplitude
   i_AmplTh=1 ! first index for fitting in histogram
   Fit_pow(1:i_AmplTh)=0.
   Meqn = i_MaxFit-i_AmplTh+1      ! number of equations
   X(1)=2.
   X(2)=Ampl_Hist(i_AmplTh) * (ampl(i_AmplTh)**X(1))
   X(3)=0.
   Call FitAmpl(Meqn, nvar, X,ChiSq2, Fit_pow(i_AmplTh) )
   a2=X(1)
   b2=x(2)!*d_Ampl**(X(1)-1)
   c2=x(3)!*d_Ampl
   d2=0.
   If(Meqn.lt.0) Then ! no fitting possible
      write(2,*) 'no fitting possible of a2--d2'
      flush(unit=2)
      goto 8
   EndIf
   If(c2.lt.0.) then
1     FitFunc=1 ; nvar=2 ! F(A)=b (A)^(-a) with   where A is true amplitude
      !      CalcN = -X(2) * (i_Ampl)**(-X(1))
      !In GLE: d8  = d_bin*b2 * (x)^(-a2)        with x is the amplitude
      i_AmplTh=4  ! first index for fitting in histogram
      Fit_pow(1:i_AmplTh)=0.
      Meqn = i_MaxFit-i_AmplTh+1      ! number of equations
      X(1)=4.
      X(2)=Ampl_Hist(i_AmplTh) * (ampl(i_AmplTh)**X(1))
      x(3)=0.
      !write(2,*) ' initial guess: ',X(1),X(2), Meqn
      Call FitAmpl(Meqn, nvar, X,ChiSq2, Fit_pow(i_AmplTh) )
      a2=X(1)
      b2=x(2)
      c2=0.
      d2=0.
      !write(2,*) X(1),X(2), a2, b2
   EndIf
   !
8  continue
      !write(2,*) 'entering SelFileName', present(SelFileName), TRIM(SelFileName), N_bins
      !flush(unit=2)
   If(present(SelFileName) .and. (SelFileName.ne."")) Then
      If(N_bins.gt.1) then
         ! write obtained results to file for plotting
         !write(2,*) (d_AmplScale-1.),Ampl(1)
         !write(2,*) 'entering pre-logscaling', N_bins
         !flush(unit=2)
         a=Ampl(1) ; b=Ampl(N_bins)  ! set scale for plots to cover at least factor 10
         !write(2,*) 'AmplFit: entering logscaling', a,b, N_bins
         !flush(unit=2)
         If(b/a.lt.10.) Then
            c=sqrt(10.*a/b)
            a=a/c ; b=b*c
         EndIf
   !      write(2,*) '!A',i,a, b, c
   !   flush(unit=2)
         c=log(a)/log(10.)
         !write(2,*) 'c=log(a)/log(10.):',c,a
         If(c.lt.0) Then
            i=int(c)-1 ;
         Else
            i=int(c)
         EndIf
         c=10.**i  ! next lower power of 10
         If(a.gt.5.*c) Then
            a=5.*c
         ElseIf(a.gt.3.*c) Then
            a=3.*c
         ElseIf(a.gt.2.*c) Then
            a=2.*c
         Else
            a=c
         EndIf
     !    write(2,*) i,a, b, c
     ! flush(unit=2)
         If(a.lt.0.01) a=0.01
         c=log(b)/log(10.)
         !write(2,*) 'c=log(b)/log(10.):',c,b
         If(c.lt.0) Then
            i=int(c)-1 ;
         Else
            i=int(c)
         EndIf
         c=10.**i  ! next lower power of 10
         If(b.lt.2.*c) Then
            b=2.*c
         ElseIf(b.lt.3.*c) Then
            b=3.*c
         ElseIf(b.lt.5.*c) Then
            b=5.*c
         Else
            b=10.*c
         EndIf
         !write(2,*) 'AmplFit: end logscaling', a,b, c, i, 'SelFileName="',TRIM(SelFileName), '"'
         !  End log amplitude scale
         Nrm1=0.  ; Nrm2=0.
         !write(2,*) 'N_bins:',N_bins
         OPEN(unit=28,FILE=TRIM(SelFileName)//'.plt', FORM='FORMATTED',STATUS='unknown',ACTION='write') ! space separated values
         write(28,"(1x,F8.2,2F12.2, 6(1x,g10.4),f7.3,1x,A,A)") a, Ampl(i_MaxFit), b, &
            a1,b1,c1,a2,b2,c2,d2, TRIM(SelFileName),' ! by AmplitudeFit' ! gleRead:  NTracks SourcTotNr Q t_start label$ AmplitudePlot a1 b1 c1 a2 b2 c2 d2
         Do i_Ampl=1,i_AmplMax !N_bins ! i_MaxFit ! i_AmplMax  !  finally write all accepted source to file
            !Ampl10=(Ampl(1)/NrSources*(d_AmplScale-1.))*Ampl(i_Ampl)*Ampl(i_Ampl)
            Ampl10= Ampl(i_Ampl)*Ampl(i_Ampl)/HistNrm  ! norm changed 18 Lan 2023
            !Ampl10=1./(NrSources*Ampl(1)) * Ampl(i_Ampl)*Ampl(i_Ampl)
            !write(2,"(1x,I5,7(1x,g14.6))") i_Ampl, Ampl(i_Ampl), Ampl10*Ampl_Hist(i_Ampl), Ampl10, Ampl_Hist(i_Ampl)
            write(28,"(1x,I5,7(1x,g14.6))") i_Ampl, Ampl(i_Ampl), Ampl10*Ampl_Hist(i_Ampl),Ampl10/Ampl_Hist_W(i_Ampl), &
                  Ampl10*Fit_exp(i_Ampl)+Tiny, Ampl10*Fit_pow(i_Ampl)+Tiny, Fit_pow(i_Ampl)
            Nrm1=Nrm1+Fit_exp(i_Ampl)*(Ampl(i_Ampl+1)-Ampl(i_Ampl))
            Nrm2=Nrm2+Fit_pow(i_Ampl)*(Ampl(i_Ampl+1)-Ampl(i_Ampl))
         enddo
         close(unit=28)
         Write(2,*) 'File written:',TRIM(SelFileName)//'.plt',' with ',i_AmplMax, ' lines'
      Else
         If(present(SelFileName)) SelFileName=""
      EndIf
   EndIf
   Nrm=NrSources*Ampl(1)
   write(2,"(1x,A, f6.2, A, f7.4, g10.3, g11.3, A,2g11.3)") '$b *exp(-a*A-c/A^2); \chi^2=$',ChiSq1, &
                                    ',with  a,b,c= ',a1,b1/Nrm,c1,'; nrm=', Nrm ! , HistNrm
   write(2,"(1x,A, f6.2, A, f7.3, g10.3, g11.3, A,2g11.3)") '$b *A^-a *exp(-c/A); \chi^2=$',ChiSq2, &
                                    ',with  a,b,c= ',a2,b2/Nrm,c2,'; nrm=', Nrm
   Return
   !
4   FitFunc=4 ; nvar= 3  ! F(A)=b A^(-a)*exp(-c/A^2) with i_Ampl=A/d_Ampl  where A is plotted
   i_AmplTh=3 !SourceAmp(NrSources*1/10)*d_AmplScale  ! Threshold for fitting in histogram index
   Meqn = Max_Ampl-i_AmplTh-1      ! number of equations
   X(1)=4.
   X(2)=Ampl_Hist(i_AmplTh)*(i_AmplTh/10.)**X(1)
   !Call FitAmpl(Meqn, nvar, X,ChiSQDF)
   a2=X(1)
   b2=x(2)
   d2=x(3)
   c2=0.
   Return
   !
3   FitFunc=3 ; nvar= 3 ! b*exp(-a*A-c/A^1.5)  a=x(1)/d_Ampl
   !Call FitAmpl(Meqn, nvar, X,ChiSQDF)
   a2=X(1)
   b2=exp(x(2))
   c2=x(3)
   d2=0.
   !
!   Return
   !Call Flush(2)
   !close(unit=27)
    !
   Return
End Subroutine AmplitudeFit
!===============================================
Subroutine FitAmpl(Meqn, nvar, X,ChiSQDF, BestFit)
   !Use AmpFit, only :  jacobianampl
   Use DS_Select,  only : i_AmplTh, Nmax_Ampl, Ampl_Hist, FitFunc
   ! i_AmplTh=first entry that will be included in the fit
    Implicit none
    Integer( kind = 4 ), intent(inout) :: Meqn
    integer ( kind = 4 ),intent(in) :: nvar    ! number of parameters
    real ( kind = 8 ), intent(inout) :: X(4)
    real ( kind = 8 ), intent(out) :: ChiSQDF
    integer ( kind = 4 ) :: i, j, k
    integer :: v_dim, error
    !integer ( kind = 4 ) :: meqn  ! Number of data points to fit
    integer ( kind = 4 ) iv(60+nvar)
    !External CompareAmpl  ! subroutine that compares FitFunction to Data
    !External JacobianAmpl
    external ufparm  ! Dummy external routine
    integer ( kind = 4 ) uiparm(1)    ! Not really used
    real ( kind = 8 ) :: Jacobian(Meqn,nvar), BestFit(Meqn)
    !real ( kind = 8 ) v(v_dim) ! dim=93 + n*p + 3*n + p*(3*p+33)/2 ,n-meqn, p=nvar
    real ( kind = 8 ),allocatable :: v(:) !  in NL@SOL: real ( kind = 8 ) v(93 + n*p + 3*n + (p*(3*p+33))/2)
    integer ( kind = 4 ) :: NF
    !
    !     write(2,*) 'entering fitting', nvar, Meqn
    !      flush(unit=2)
    If(nvar.ge.Meqn) then
      Write(2,*) '****** too few values to fit, ',Meqn, FitFunc
      Meqn=-1
      !    flush(unit=2)
      Return
    EndIf
    v_dim=93 + Meqn*nvar + 3*Meqn + nvar*(3*nvar+33)/2
    !allocate( Jacobian(Meqn,nvar) )
    allocate( v(v_dim) )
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
    !If(CalcHessian) then
    !  iv(14) = 1
    !  iv(15) = 2
    !  v(32) =1.d-8 ! is the relative function convergence tolerance
    !endif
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
    !    iv(18)=1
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
   !call nl2sno ( meqn, nvar, x, CompareAmpl, iv, v, uiparm, Jacobian, ufparm )
   flush(unit=2)
   Call nl2sol ( meqn, nvar, x, CompareAmpl, JacobianAmpl, iv, v, uiparm, Jacobian, ufparm, error )
   If(error.gt.0) then
      write(2,*) 'endless loop in NL2SOL truncated'
      goto 9
   endif
   !
   ChiSQDF=2*v(10)/(meqn-nvar)
   NF=-1  ! Store fitted function in R
   call CompareAmpl ( meqn, nvar, X, NF, BestFit, uiparm, Jacobian, ufparm )
9  Continue
    !
    !Deallocate( Jacobian)
    Deallocate( v )
    !
    ! write(2,"(A,I2,A,I2,A,F7.2,A,4G12.5)") 'Final result fit function=', FitFunc, &
    !  ', First amplitude=', i_AmplTh,', Chi^2=', ChiSQDF,', Parameters=', X(1:nvar)
    Return
    !
End Subroutine FitAmpl
!=================================================
Subroutine JacobianAmpl ( meqn, nvar, X_p, nf, Jacobian, uiparm, urparm, ufparm )
  implicit none
  real ( kind = 8 ), intent(in) :: X_p(1:nvar)
  integer ( kind = 4 ), intent(in) :: meqn
  integer ( kind = 4 ), intent(in) :: nvar
  integer ( kind = 4 ), intent(in) :: nf
  external ufparm
  integer ( kind = 4 ), intent(in) :: uiparm(*)
  real ( kind = 8 ), intent(in) :: urparm(*)
  real ( kind = 8 ), intent(out) :: Jacobian(meqn,nvar) ! in calling this routine this space has been reserved as part of v
  real ( kind = 8 ) :: R(meqn), Jacob(meqn,nvar)
  !
  !write(2,*) 'X_p',X_p(1:3)
  !write(*,*) 'calc Jac'
  Call CompareAmpl ( meqn, nvar, X_p, nf, R, uiparm, Jacob, ufparm )
  !write(*,*) 'JacobN',meqn,Jacob(meqn,:)
  Jacobian(:,:)=Jacob(:,:)
  Return
  End Subroutine JacobianAmpl
!=================================================
Subroutine CompareAmpl ( meqn, nvar, X_p, nf, R, uiparm, Jacobian, ufparm )
!*****************************************************************************80
!
!  Discussion:
!    Given the value of the vector X, this routine computes the value of the residues R=(t_measured-t_X) used for chi^2 fitting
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
!    Input, real ( kind = 8 ) URPARM(*)==Jacobian, a user array.
!    Input, external UFPARM, an external reference to a user subroutine
!       or function.
!
   Use DS_Select,  only : i_AmplTh, Ampl, Ampl_Hist, Ampl_Hist_W, FitFunc
!
  implicit none
    real ( kind = 8 ), intent(in) :: X_p(1:nvar)
  integer ( kind = 4 ), intent(in) :: meqn
  integer ( kind = 4 ), intent(in) :: nvar
  integer ( kind = 4 ), intent(in) :: nf
  real ( kind = 8 ), intent(out) :: R(meqn)
  external ufparm
  integer ( kind = 4 ), intent(in) :: uiparm(*)
  real ( kind = 8 ), intent(out) :: Jacobian(meqn,nvar)  ! derivative of R w.r.t. parameters
  real ( kind = 8 ) :: X(nvar), A, CalcN, Weight, chisq
  real ( kind = 8 ), parameter :: ZeroErr=0.5
   !
   integer :: i,j,k, i_eqn
   !
   ChiSq=0.
   Select Case(FitFunc)
      Case (5)   ! F(A)=b A^(-a)*exp(-c/A) = exp(-a ln(A) +b' -c/A)
         Do i_eqn=1,meqn
            k=i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A= Ampl(k)
            CalcN = A**(-X_p(1)) * exp(-X_p(3)/A)
            R(i_eqn)= (Ampl_Hist(k) -X_p(2)* CalcN)*Weight
            ChiSq = ChiSq + R(i_eqn)*R(i_eqn)
            !
            Jacobian(i_eqn,1) =  +X_p(2)*CalcN *Weight*log(A)
            Jacobian(i_eqn,2) =  - CalcN *Weight
            Jacobian(i_eqn,3) =  + X_p(2)*CalcN *Weight/A
            !If(nf.lt.0) write(2,*) i_eqn,k, A, Ampl_Hist(k), X_p(2)* CalcN, R(i_eqn)*Weight, Weight
            If(nf.lt.0) R(i_eqn)=X_p(2)* CalcN
         Enddo  ! i_eqn=1,meqn
      Case (4)   ! F(A)=b (A+1)^(-a)*exp(-c/A^2)
         Do i_eqn=1,meqn
            k = i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A = Ampl(k)
            CalcN = A**(-X_p(1)) * exp(-X_p(3)/(A*A))
            R(i_eqn)= (Ampl_Hist(k) -X_p(2)* CalcN)*Weight
            ChiSq = ChiSq + R(i_eqn)*R(i_eqn)
            !
            Jacobian(i_eqn,1) =  +X_p(2)*CalcN *Weight*log(A)
            Jacobian(i_eqn,2) =  - CalcN *Weight
            Jacobian(i_eqn,3) =  + X_p(2)*CalcN *Weight/(A*A)
            If(nf.lt.0) R(i_eqn)=X_p(2)* CalcN
         Enddo  ! i_eqn=1,meqn
      Case (3)     !  exp(-x(1)*A+b-x(3)/A^1.5)
         Do i_eqn=1,meqn
            k = i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A = Ampl(k)
            CalcN = exp(-X_p(1)*A+X_p(2)-X_p(3)/(A*A))
            R(i_eqn)= (Ampl_Hist(k) -CalcN)*Weight
            !ChiSq = ChiSq + R(i_eqn)*R(i_eqn)
            !
            Jacobian(i_eqn,1) =  +A*CalcN *Weight  ! =dR/da
            Jacobian(i_eqn,2) =  - CalcN *Weight      ! =dR/db
            Jacobian(i_eqn,3) =  + CalcN *Weight/(A*A)      ! =dR/dc
            !If(nf.lt.0) write(2,*) i_eqn,k, A, Ampl_Hist(k), CalcN, R(i_eqn)*Weight, Weight
            If(nf.lt.0) R(i_eqn)= CalcN
         Enddo  ! i_eqn=1,meqn
      Case (2)
         Do i_eqn=1,meqn !  exp(-x(1)*A+b-x(3)/A)
            k = i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A = Ampl(k)
            CalcN = exp(-X_p(1)*A+X_p(2)-X_p(3)/A)
            R(i_eqn)= (Ampl_Hist(k) -CalcN)*Weight
            !
            Jacobian(i_eqn,1) =  +A*CalcN *Weight  ! =dR/da
            Jacobian(i_eqn,2) =  - CalcN *Weight      ! =dR/db
            Jacobian(i_eqn,3) =  + CalcN *Weight/A      ! =dR/dc
            If(nf.lt.0) R(i_eqn)= CalcN
         Enddo  ! i_eqn=1,meqn
      Case (1)  ! powerlaw
         Do i_eqn=1,meqn
            k = i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A = Ampl(k)
            CalcN = A**(-X_p(1))
            R(i_eqn)= (Ampl_Hist(k) -X_p(2)* CalcN)*Weight
            ChiSq = ChiSq + R(i_eqn)*R(i_eqn)
            !
            Jacobian(i_eqn,1) =  +X_p(2)*CalcN *Weight*log(A)
            Jacobian(i_eqn,2) =  - CalcN *Weight
            If(nf.lt.0) R(i_eqn)=X_p(2)* CalcN
         Enddo  ! i_eqn=1,meqn
      Case Default          !  exp(-x(1)*A+b)
         Do i_eqn=1,meqn !  exp
            k = i_AmplTh-1+i_eqn
            Weight = Ampl_Hist_W(k)
            A = Ampl(k)
            CalcN = exp(-X_p(1)*A+X_p(2))
            R(i_eqn)= (Ampl_Hist(k) -CalcN)*Weight
            !ChiSq(i_stat,i_Peak) = ChiSq(i_stat,i_Peak) + R(i_eqn)*R(i_eqn)
            !
            Jacobian(i_eqn,1) =  +A*CalcN *Weight
            Jacobian(i_eqn,2) =  - CalcN *Weight
            !If(nf.lt.0) write(2,*) i_eqn,k, A, Ampl_Hist(k), CalcN, R(i_eqn)*Weight, Weight
            If(nf.lt.0) R(i_eqn)= CalcN
         Enddo  ! i_eqn=1,meqn
   End Select
   !write(2,*) 'ChiSq:',ChiSq/(meqn-nvar),nf,X_P(1:nvar)
   !stop
   return
End Subroutine CompareAmpl
!==================================================
Subroutine ufparm ( meqn, nvar, x )
!*****************************************************************************80
!! UFPARM is a user-supplied external routine.
!
!  Discussion:
!    The name of the routine, the argument list, and even whether
!       it is a function or subroutine, are left to the user.
!    NL2SOL simply passes the external reference from the calling
!       program through to the residual and jacobian routines.
!    If the user has no need for this facility, then a dummy
!       routine like this one may be used.
!
!  Modified:
!    07 February 2003
!
!  Parameters:
!    Input, integer ( kind = 4 ) MEQN, the number of functions.
!    Input, integer ( kind = 4 ) NVAR, the number of variables.
!    Input, real ( kind = 8 ) X(NVAR), the current value of the variables.
!
  implicit none
  integer ( kind = 4 ) meqn
  integer ( kind = 4 ) nvar
  real ( kind = 8 ) x(nvar)
  return
End Subroutine ufparm
End Module AmpFit
