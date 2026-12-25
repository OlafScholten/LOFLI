
SUBROUTINE MyTracks (ID)
   USE DISLIN
   USE DS_Screens, only : ID_BUT_Tracks, ID_BUT_Zoom, ID_BUT_RePlt, IW_Tr, TrackDetail
   USE DS_Screens, only : ID_SizeTbl, ID_SizeScl, ID_ColorTbl, ID_ColorScl, ID_BUT_Delete
   USE DS_Screens, only : RA_Res, SourcTotNr_Res, IPerm_Res, SrcI20_Res
   USE DS_Screens, only : SourcTotNr_Z, RA_Z, SrcI20_Z, IPerm_Z
   !Use TrackConstruct, only : NLongTracksMax
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer :: i_Track  , Nw,Nh, IWINID
   !
   Call GWGLIS(ID_BUT_Tracks, i_Track)
   i_Track=i_Track-1
   IF(ID.eq. ID_BUT_RePlt) Then
      i_Track=0
      Call SWGLIS(ID_BUT_Tracks, i_Track+1)
   EndIf
   !
   If(i_Track.le.0) Then ! All-track option or no track option
      !Call MyTrackFind ! should be called aftwr sources have been selected
      Call ReApplySSC(SourcTotNr_Res, RA_Res, IPerm_Res, SrcI20_Res, &
               SourcTotNr_Z, RA_Z, IPerm_Z, SrcI20_Z)
      Call MyFig()
      !write(2,*) '!MyTracks; after MyFig', i_Track
      !Flush(2)
      CALL SWGATT (ID_BUT_Delete, 'INVISIBLE', 'STATUS')
      CALL SWGTXT (ID_BUT_Zoom, '   Zoom   ')
      CALL HIDWIN(IW_Tr, 'YES')
      TrackDetail=.False.
   Else        !  Display details for specific track
      !Call MyTrackFind ! (ID)
      !write(2,*) '!MyTracks; after MyTrackFind'
      !Flush(2)
      Call PlotTrackDetail(i_Track)
      !write(2,*) '!MyTracks; after PlotTrackDetail'
      !Flush(2)
      Call TrackFig(i_Track)
      !write(2,*) '!MyTracks; after TrackFig(i_Track)', i_Track
      !Flush(2)
      CALL SWGTXT (ID_BUT_Zoom, 'Add Pnt')
      CALL SWGFGD (ID_BUT_Zoom, 0.d0, 1.d0, 0.d0)  ! Make Add button Green again. ! CALL SWGFGD (ID, XR, XG, XB)
      CALL SWGATT (ID_BUT_Delete, 'ACTIVE', 'STATUS')
      CALL SWGFGD (ID_BUT_Delete, 0.d0, 1.d0, 0.d0)  ! Make delete button Green again. ! CALL SWGFGD (ID, XR, XG, XB)
      !CALL SWGTXT (ID_BUT_Delete, 'Del Pnt')
      TrackDetail=.true.
      !write(2,*) '!MyTracks; after Widget settings'
      !Flush(2)
   EndIf
   !write(2,*) '!MyTracks; return, ID', ID
   !Flush(2)
   !
   Return
End SUBROUTINE MyTracks


SUBROUTINE MyTrackFind() ! (ID)
   Use constants, only : dp
   Use DS_Select, only : DS_Mode, PolarAna
   Use TrackConstruct, only : PreDefTrackFile
   Use TrackConstruct, only : LongTrackNr, LongTrack_Min, TrackNrMax, NLongTracksMax, TrackLenMax
   ! PreDefTrackNr_Max  serves also as the max value for NLongTracksMax
   ! NLongTracksMax     serves as the max number of Longtracks that can be found, # = LongTrackNr
   ! LongTrack_Min   denotes the minimal number of sources on a track to be called a Longtrack
   ! TrackNrMax   is the max number of tracks that cen be deald with, including short ones
   Use TrackConstruct, only : MaxTrackDist, TimeWin, Wtr, Aweight, TrackENr, TrackE, HeightFact
   USE DS_Screens, only : id_I20, RA_Z, SourcTotNr_Z, IPerm_Z, SrcI20_Z, SrcChi2_Z, SrcISpr_Z
   USE DS_Screens, only : SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, Stk_NEh_Z
   Use DS_Screens, only : id_TrMD, id_TrW, id_TrAW, id_TrTW, id_TrMN, CLIS_Tracks, ID_BUT_Tracks,ID_TrConstr, id_Trdt
   Use TrackConstruct, only : tNrS_max, ReadPreDefTrFile, PreDefTrackNr_max, PreDefTrackNr, PreDefTrack, dt_mtl
   Use TrackConstruct, only : Assign2Tracks, ConstructTracks, BinTracks
   IMPLICIT NONE
   !INTEGER, INTENT (IN) :: ID
   Integer :: k,i_Track, Recalc_option
   Real(dp) :: PltScale
   Character(LEN=20) :: PlotFile, txt
   Character(LEN=100) :: MyTrackFile
   !
   !write(2,*) '!MyTrackFind-A: LongTrackNr', LongTrackNr
   !Flush(2)
   !   CLIS_Reconstruct='Use present|Recalculate|No recalculate'
   If(NLongTracksMax.le.0) Return  ! no tracks need to be searched for
   Call GWGLIS(ID_TrConstr, Recalc_option)
   If(Recalc_option.eq.3) Then   ! Skip calculating tracks again
      Return
   ElseIf(Recalc_option.eq.2) Then   ! Recalculate tracks from scratch
      PreDefTrackNr=0
   ElseIf(Recalc_option.eq.1) Then   ! Re-sort predefined tracks
      k=0
      Do i_track=1,PreDefTrackNr
         If(tNrS_max(i_Track).le.0 ) cycle ! take care of deleted tracks
         k=k+1
         tNrS_max(k)=tNrS_max(i_Track)
         PreDefTrack(0:3,1:tNrS_max(k),k)= PreDefTrack(0:3,1:tNrS_max(k),i_Track)
      EndDo
      PreDefTrackNr= k
   EndIf
   !
   !write(2,*) '!MyTrackFind: Recalc_option', Recalc_option, LongTrackNr, SourcTotNr_Z
   !Flush(2)
   CALL GWGFLT ( id_TrMD, MaxTrackDist)
   MaxTrackDist=MaxTrackDist/1000.
   !CALL GWGFLT ( id_TrW, Wtr)
   !CALL GWGFLT ( id_TrAW, Aweight)
   CALL GWGFLT ( id_TrTW, TimeWin)
   CALL GWGINT ( id_TrMN, LongTrack_Min)
   !CALL GWGFLT ( id_Trdt, dt_MTL)
   dt_MTL=TimeWin
   !  second calculate tracks using the presently active setting for selecting sources
   If(TimeWin .lt. 0.) TimeWin = ((RA_Z(1,SourcTotNr_Z)-RA_Z(1,1))*10./SourcTotNr_Z) ! *((RA(1,SourcTotNr)-RA(1,1))*10./SourcTotNr)
   If(NLongTracksMax.gt.PreDefTrackNr_max) NLongTracksMax=PreDefTrackNr_max
   !TrackNrLim=NLongTracksMax
   !write(2,"(A,F7.4,A,F4.1,A,F5.2,A,F11.8,A,i2)") 'MaxTrackDist=',MaxTrackDist,'[km], HeightFact=',HeightFact, &
   !   '; Weight new event=', Wtr, ', TimeWin=', TimeWin,'[ms], Max Nr Long Tracks=', NLongTracksMax
   !Flush(2)
   !
   !-- Get predefined tracks (if any)
   !write(2,*) '!MyTrackFind-B: LongTrackNr', LongTrackNr, tNrS_max(1:3)
   !Flush(2)
   If(PreDefTrackNr.le.0) then  ! Previous round found no tracks, or this is the first try
      !If(TrackNrLim.lt.TrackNrMax) TrackNrLim=TrackNrMax
      Call ReadPreDefTrFile(PreDefTrackFile)
   Else
      Do i_track=1,PreDefTrackNr
         write(2,"(A,I2,A,I5,A,2F11.4 ,2F11.7)") 'Predef track',i_track,' has ',tNrS_max(i_Track), &
            ' points, t-span=', PreDefTrack(0,tNrS_max(i_Track),i_Track), PreDefTrack(0,1,i_Track), &
            PreDefTrack(0,tNrS_max(i_Track)-1,i_Track)-PreDefTrack(0,tNrS_max(i_Track),i_Track), &
            PreDefTrack(0,1,i_Track)-PreDefTrack(0,2,i_Track)
      EndDo
   EndIf
   Call Assign2Tracks(RA_Z, SrcI20_Z, SourcTotNr_Z)
   !write(2,*) '!MyTrackFind-C: LongTrackNr', LongTrackNr, tNrS_max(1:3)
   !Flush(2)
   !
   If(LongTrackNr.gt.0) then
      ! TrackE(k,i)=j :  Source TrackE(k,i) is the k^th source assigned to track i
      ! TrackENr(i) : Total number of sources assigned to track i
   ! for ReCalc : use reading option, possibly a defined file
   ! for PreDef   : use existing (possibly updated) .trc file
   ! This implies that .trc needs to be calculated
      PlotFile=''    ! runs in 'silent' mode; TRIM(DataFolder)//trim(Image)
      ! TimeWin = width of gaussian in time to weigh the sources to obtain mean position of track
      Call ConstructTracks(DS_Mode, RA_Z, SrcI20_Z, SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, IPerm_Z, &
            SourcTotNr_Z, PlotFile, PolarAna, Stk_NEh_Z)
   !write(2,*) '!MyTrackFind-D: after Call ConstructTrack', LongTrackNr, tNrS_max(1:3)
   !Flush(2)
      If (dt_MTL.gt.0.) then
         Call BinTracks(dt_MTL, RA_Z, SourcTotNr_Z, PlotFile)  ! t_Mean Track Location; fills out the predefined tracks for a possible next trackfind
      EndIf
   EndIf
   !
   ! Update pull-down menu
   CLIS_Tracks='All Tracks'
   If(LongTrackNr.ge.1) then
      Do i_Track=1,LongTrackNr
         write(txt,"(A,I2)") '|Track',i_Track
         CLIS_Tracks=TRIM(CLIS_Tracks)//TRIM(txt)
      EndDo
   EndIf
   If(LongTrackNr .lt. PreDefTrackNr_max) Then
      CLIS_Tracks=TRIM(CLIS_Tracks)//'|New track'
   EndIf
   CALL SWGATT (ID_BUT_Tracks, CLIS_Tracks,  'LIST')  ! Re-adjust the list widget
   !
   Return
End SUBROUTINE MyTrackFind


SUBROUTINE PlotTrackDetail(i_Track)
! Make side figure of detailed track analysis like width & velocity.
   Use constants, only : dp
   Use TrackConstruct, only : LongTrackNr, LeaderPos, TrackLenMax, MaxTrackDist
   Use TrackConstruct, only : TrackENr, TrackE, TimeWin, HeightFact
   USE DS_Screens, only : RA_Z
   Use DS_Screens, only : tNEhBB, PageTrX, PageTrY, IW_Tr, ID_BUT_Tracks
   IMPLICIT NONE
   Integer, intent(in) :: i_Track
   Real(dp) :: PltScale
   Character(LEN=20) :: txt
   Integer, Parameter :: NMRK=-1, LTYP=0, LWIDTH=4, NSYM=4
   INTEGER :: XOffset,YOffset,Ix,Iy, AxisLn, xAxisLn
   INTEGER :: I, j,  k
   Real(dp) :: Xmax,Xmin, YMax, YMin, tmin, tmax
   Real(dp) :: Xlow,Xstep,Xhi,Ylow,Ystep,Yhi
   Real(dp) :: time(1:TrackLenMax), dist(1:TrackLenMax)
   Real(dp), parameter :: Unit=1000. ! convert to [m]
   Integer :: NXdec, NYdec, N
   !
   If(i_Track.le. 0) return ! Using the 'All track' option
   !write(2,*) '!PlotTrackDetail, entry:', i_Track, LongTrackNr
   !Flush(2)
   If(i_Track.gt. LongTrackNr) Then
      CALL HIDWIN(IW_Tr, 'YES')
      return ! Using the 'New track' option
   EndIF
   !
   CALL SELWIN(IW_Tr)
   CALL ERASE()   ! clean the screen
   CALL PAGERA()  ! plots a border around the page.
   CALL HWFONT()
   CALL HEIGHT(70)
   CALL NAMDIS (10, 'XYZ')    ! distance between axis names and labels
   CALL HIDWIN(IW_Tr, 'NO')
   !
   !Do i=1,9
   !   Call SetDiscrColorPastel(i)
   !   k=i*100+50
   !   CALL MESSAG ('Number of color=', 500, k)
   !   CALL NUMBER (i*1.d0, 0, 1000, k)
   !Enddo
   Call SetDiscrColorPastel(i_Track)
   ! ----------------------------------------------
   ! Make Northing Scatter plot
   Do k=1,TrackENr(i_track)
      dist(k)=(LeaderPos(2,k,i_track)- RA_Z(2,TrackE(k,i_track)))* Unit
      time(k)=LeaderPos(1,k,i_track)
      If( abs(dist(k)) .gt. MaxTrackDist*Unit) Then
         write(2,*) '!PlotTrackDetail, too large distance in N ', dist(k), LeaderPos(1,k,i_track)
      EndIf
   EndDo
   XOffset=200
   YOffset=200
   CALL AXSPOS(XOffset,PageTrY-YOffset) ! Higher second number puts graph lower
   AxisLn=(PageTrY-400)/4 ! to allow for 4 plots vertically
   xAxisLn=2.6*AxisLn
   CALL AXSLEN(xAxisLn,AxisLn)   ! defines the size of an axis system.
   CALL TICKS(2,'X') ! define the number of ticks between axis labels, Default: (2, 'XYZ').
   !
   tmax=tNEhBB(2,1)
   tmin=tNEhBB(1,1)
   CALL NAME ('time', 'X')  ! defines axis titles
   Call SetMyTicks(tmin,tmax,Xlow,Xstep,Xhi,NXdec)
   CALL LABTYP ('HORI', 'X')
   CALL LABDIG (NXdec, 'X') ! number of digits after the decimal point
   !
   CALL NUMBER (i_Track*1.d0, 0, 50, 50)
   CALL MESSAG (', source#=', 150, 50)
   CALL NUMBER (TrackENr(i_track)*1.d0, 0, 900, 50)
   CALL MESSAG ('/N_t=', 1150, 50)
   CALL NUMBER (TrackENr(i_track)*TimeWin/abs(time(TrackENr(i_track))-time(1)), 1, 1400, 50)
   write(txt,"(A,I2)")	'track #',i_Track
   CALL WINTIT (txt)
   !
   CALL HEIGHT(40)
   YMin=-MaxTrackDist * Unit
   YMax= MaxTrackDist * Unit
   CALL NAME ('D_N', 'Y')  ! defines axis titles
   Call SetMyTicks(YMin,YMax,Ylow,Ystep,Yhi,NYdec)
   CALL LABTYP ('VERT', 'Y')
   CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   !
   !write(2,*) '!PlotTrackDetail:', tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep
   !Flush(2)
   CALL GRAF(tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      CALL INCMRK (NMRK) 	! NMRK = -1 	means only plots points.
      CALL MARKER (NSYM) 	
      N=TrackENr(i_track)
      !write(2,*) '!PlotTrackDetail, Before curve-N ', i_track
      CALL CURVE (time(1:N), dist(1:N), N)
      CALL RLINE (tmin,0.d0, tmax, 0.d0)
   CALL ENDGRF()
   !
   ! ----------------------------------------------
   ! Make Easting Scatter plot
   Do k=1,TrackENr(i_track)
      dist(k)=(LeaderPos(3,k,i_track)- RA_Z(3,TrackE(k,i_track)) )* Unit
      If( abs(dist(k)) .gt. MaxTrackDist*Unit) Then
         write(2,*) '!PlotTrackDetail',i_track,', too large distance in E ', dist(k), LeaderPos(1,k,i_track)
      EndIf
   EndDo
   !XOffset=200
   YOffset=200+ AXisLn
   CALL AXSPOS(XOffset,PageTrY-YOffset) ! Higher second number puts graph lower
   !CALL AXSLEN(AxisLength,AxisLength/2)   ! defines the size of an axis system.
   !CALL TICKS(2,'X') ! define the number of ticks between axis labels, Default: (2, 'XYZ').
   !
   !CALL NAME ('time', 'X')  ! defines axis titles
   !Call SetMyTicks(tmin,tmax,Xlow,Xstep,Xhi,NXdec)
   !CALL LABTYP ('HORI', 'X')
   !CALL LABDIG (NXdec, 'X') ! number of digits after the decimal point
   !
   CALL NAME ('D_E', 'Y')  ! defines axis titles
   !Call SetMyTicks(YMin,YMax,Ylow,Ystep,Yhi,NYdec)
   !CALL LABTYP ('VERT', 'Y')
   !CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   !
   !write(2,*) '!PlotTrackDetail:', tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep
   CALL GRAF(tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      CALL INCMRK (NMRK) 	! NMRK = -1 	means only plots points.
      CALL MARKER (NSYM) 	
      !write(*,*) '!PlotTrackDetail, Before curve-E ', i_track
      CALL CURVE (time, dist, TrackENr(i_track))
      CALL RLINE (tmin,0.d0, tmax, 0.d0)
   CALL ENDGRF()
   !
   ! ----------------------------------------------
   ! Make height Scatter plot
   Do k=1,TrackENr(i_track)
      dist(k)=( LeaderPos(4,k,i_track)- RA_Z(4,TrackE(k,i_track)) )* Unit
      If( abs(dist(k)) .gt. HeightFact*MaxTrackDist*Unit) Then
         write(2,*) '!PlotTrackDetail, too large distance in h ', dist(k), LeaderPos(1,k,i_track)
      EndIf
   EndDo
   YOffset=200+ 2*AXisLn
   CALL AXSPOS(XOffset,PageTrY-YOffset) ! Higher second number puts graph lower
   !
   YMin=-HeightFact*MaxTrackDist * Unit
   YMax= HeightFact*MaxTrackDist * Unit
   CALL NAME ('D_h', 'Y')  ! defines axis titles
   Call SetMyTicks(YMin,YMax,Ylow,Ystep,Yhi,NYdec)
   CALL LABTYP ('VERT', 'Y')
   CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   !
   !write(2,*) '!PlotTrackDetail:', tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep
   CALL GRAF(tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      CALL INCMRK (NMRK) 	! NMRK = -1 	means only plots points.
      CALL MARKER (NSYM) 	
      !write(*,*) '!PlotTrackDetail, Before curve-h ', i_track
      CALL CURVE (time, dist, TrackENr(i_track))
      CALL RLINE (tmin,0.d0, tmax, 0.d0)
   CALL ENDGRF()
   ! ----------------------------------------------
   ! Make velocity Scatter plot
   Do k=2,TrackENr(i_track)-1
      dist(k)=ABS(SQRT(SUM((LeaderPos(2:4,k+1,i_track)-LeaderPos(2:4,k-1,i_track))**2))/ &
            (LeaderPos(1,k+1,i_track)-LeaderPos(1,k-1,i_track)) ) ! units: 10^6 m/s
   EndDo
   dist(1)=0.
   dist(TrackENr(i_track))=0.
   YOffset=200+ 3*AXisLn
   CALL AXSPOS(XOffset,PageTrY-YOffset) ! Higher second number puts graph lower
   !
   YMin=MINVAl( dist(2:TrackENr(i_track)-1) )
   YMax=MAXVAl( dist(2:TrackENr(i_track)-1) )
   CALL NAME ('Velocity [10^6 m/s]', 'Y')  ! defines axis titles
   Call SetMyTicks(YMin,YMax,Ylow,Ystep,Yhi,NYdec)
   CALL LABTYP ('VERT', 'Y')
   CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   !
   !write(2,*) '!PlotTrackDetail:', tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep
   CALL GRAF(tmin,tmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      CALL INCMRK (1) 	! NMRK = -1 	means only plots points.
      CALL MARKER (NSYM) 	
      CALL CURVE (time(2), dist(2), TrackENr(i_track)-2)
      !CALL RLINE (tmin,0.d0, tmax, 0.d0)
   CALL ENDGRF()
   ! ----------------------------------------------
   !
   CALL COLOR ('FORE')
   !CALL CLSWIN (2)
   Return
End SUBROUTINE PlotTrackDetail


SUBROUTINE TrackSubFig(IPane, j_track)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : RA_Z, SourcTotNr_Z, tNEhBB, AxisLength, NyDraw
   USE DS_Screens, only : Variables, Panes, N_panes, MyCol, MySz !, PlotTracks
   Use DS_Select, only : t_offset
   Use TrackConstruct, only : LeaderPos, PreDefTrack, tNrS_max
   Use TrackConstruct, only : LongTrackNr, TrackENr, TrackE, TrackLenMax ! , LongTrack_Min, TrackNrMax, NLongTracksMax, TrackLenMax
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: IPane, j_track
   Integer, Parameter :: NMRK=0, LTYP=0, LWIDTH=40
   INTEGER :: XOffset,YOffset,Ix,Iy
   INTEGER :: I, j, i_track, k
   Real(dp) :: Xmax,Xmin, YMax, YMin, XL(TrackLenMax), YL(TrackLenMax)
   Real(dp) :: Xlow,Xstep,Xhi,Ylow,Ystep,Yhi
   Integer :: NXdec, NYdec,NUnit, NHSYM
   Real(dp) :: UnitVecX(2),UnitVecy(2), SizeFactor=2.d0
   !
   Ix=Panes(1,IPane)
   XOffset=Panes(2,IPane)
   Iy=Panes(3,IPane)
   YOffset=Panes(4,IPane)
   !
   Xmax=tNEhBB(2,Ix)
   Xmin=tNEhBB(1,Ix)
   YMax=tNEhBB(2,Iy)
   YMin=tNEhBB(1,Iy)
   Call SetMyTicks(Xmin,Xmax,Xlow,Xstep,Xhi,NXdec)
   Call SetMyTicks(Ymin,Ymax,Ylow,Ystep,Yhi,NYdec)
   !write(2,*) '!TrackSubFig, X:',IPane,Xmin,Xmax,Xlow,Xstep,Xhi,NXdec
   !Flush(2)
   !
   !  Construct unit vector when axis have same label
   i=len_trim(Variables(Ix))
   j=len_trim(Variables(Iy))
   NUnit=0
   If(Variables(Ix)(i-4:i) .eq. Variables(Iy)(j-4:j)) Then
      NUnit=2
      UnitVecy(2)=min(Xstep,Ystep)
      UnitVecX(1)=Xmin
      UnitVecy(1)=Ymin
      UnitVecX(2)=UnitVecX(1)+UnitVecy(2)
      UnitVecy(2)=UnitVecy(1)+UnitVecy(2)
   EndIf
   !write(2,*) '!unitvectortest',NUnit,i,j,'"',Variables(Ix)(i-4:i),'"',Variables(Iy)(j-4:j),'"'
   !Flush(2)
   !
   CALL HEIGHT(30)
   CALL LABELS ('FLOAT', 'XYZ')
   CALL AXSPOS(XOffset,NyDraw-YOffset) ! Higher second number puts graph lower
   !Write(*,*) '!Offsets:', XOffset,NyDraw-YOffset
   ! screen low left=(0,NyDraw) up right=(NxDraw,0)
   CALL AXSLEN(AxisLength,AxisLength)   ! defines the size of an axis system.
   CALL TICKS(2,'X') ! define the number of ticks between axis labels, Default: (2, 'XYZ').
   CALL NAME (Variables(Ix), 'X')  ! defines axis titles
   CALL NAMDIS (10, 'XYZ')    ! distance between axis names and labels
   CALL LABTYP ('HORI', 'X')
   CALL LABDIG (NXdec, 'X') ! number of digits after the decimal point
   CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   CALL NAME (Variables(Iy), 'Y')  ! defines axis titles
   CALL LABTYP ('VERT', 'Y')
   CALL GRAF(Xmin,Xmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      !Write(2,*) '!TrackSubFig: LongTrackNr=',LongTrackNr
      !   Flush(2)
      If( (LongTrackNr.gt.0) ) Then
         CALL INCMRK (NMRK) 	! NMRK = 0 	means that CURVE connects points with lines.
         Call LINTYP (LTYP) ! =0 solid lines
         CALL LINWID (10) 	
         Do i_Track=1,LongTrackNr
            !Write(2,*) '!TrackSubFig: i_Trackr=',i_Track,TrackENr(i_track)
            !Flush(2)
            Call SetDiscrColorPastel(i_Track)
            Do k=1,TrackENr(i_track)
               xL(k) = LeaderPos(Ix,k,i_track)
               yL(k) = LeaderPos(Iy,k,i_track)
            EndDo
            CALL CURVE (xL, yL, TrackENr(i_track))
         EndDo
         CALL LINWID (5) 	
         CALL COLOR ('FORE')
      EndIf
      !
      If(NUnit.eq.2) CALL CURVE (UnitVecX, UnitVecY, NUnit)
      !
      Do j=1,SourcTotNr_Z ! RA(1,j) ! Plot all sources.
         If( Any( TrackE(1:TrackENr(j_track),j_track).eq.j ) ) Then
            CALL LINWID (15) 	
            Call SetMyColor( MyCol(j) )
            NHSYM=2*NINT( 20*(1+ SizeFactor*MySz(j)) )
            CALL HSYMBL (NHSYM) 	!  size of symbols in plot coordinates. Default: NHSYM = 35
            CALL RLSYMB (21, RA_Z(Ix,j), RA_Z(Iy,j))   ! plots a symbol where the centre is specified by user coordinates.
            !15= open circle; 21 closed
            CALL LINWID (5) 	
         Else
            Call SetMyColor( MyCol(j) )
            NHSYM=NINT( 20*(1+ SizeFactor*MySz(j)) )
            CALL HSYMBL (NHSYM) 	!  size of symbols in plot coordinates. Default: NHSYM = 35
            CALL RLSYMB (15, RA_Z(Ix,j), RA_Z(Iy,j))   ! plots a symbol where the centre is specified by user coordinates.
         EndIf
      EndDo
      !
      If(tNrS_max(j_track).gt.0) Then
         !Write(2,*) '!TrackSubFig: j_Track=',j_Track,TrackENr(j_track),tNrS_max(j_track)
         !Write(2,*) '!TrackSubFig: Ipane=',Ipane,PreDefTrack(Ix-1,1,j_track),PreDefTrack(Iy-1,1,j_track)
         !Flush(2)
         CALL INCMRK (-1) 	! NMRK = 0 	means that CURVE connects points with lines.
         Call LINTYP (1) ! =0 solid lines
         CALL LINWID (15) 	
         Call SetDiscrColorPastel(j_Track)
         Do k=1,tNrS_max(j_track)
            xL(k) = PreDefTrack(Ix-1,k,j_track)
            yL(k) = PreDefTrack(Iy-1,k,j_track)
         EndDo
         CALL CURVE (xL, yL, tNrS_max(j_track) )
      EndIf
      CALL LINWID (5) 	
      CALL COLOR('FORE')  ! reset color
   CALL ENDGRF()
   RETURN
END SUBROUTINE TrackSubFig


SUBROUTINE TrackFig(i_Track)
! main figure where the detailed track for #=i_Track is shown
   Use constants, only : dp!, CI, pi, c_l
   USE DISLIN
   USE DS_Screens, only : TrackDetail, ID_BUT_Tracks
   Use TrackConstruct, only : TrackENr, TimeWin, LeaderPos
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: i_Track
   Real(dp) :: Del_t
   !
   !write(2,*) '!TrackFig, entered'
   !Flush(2)
   CALL SELWIN(1)
   CALL ERASE()   ! clean the screen
   CALL PAGERA()  ! plots a border around the page.
   CALL HWFONT()
   !
   Del_t=abs( LeaderPos(1,1,i_track)-LeaderPos(1,TrackENr(i_track),i_track) )
   !write(2,*) '!TrackFig, Del_t', Del_t, TrackENr(i_track)
   !Flush(2)
   !
   CALL MESSAG ('# sources=', 200, 50)
   CALL NUMBER (TrackENr(i_track)*1.d0, 0, 700, 50)
   CALL NUMBER (i_Track*1.d0, 0, 900, 50)
   If(TrackENr(i_track).gt.5) Then
      CALL MESSAG ('N/dt=', 1100, 50)
      CALL NUMBER (TrackENr(i_track)*TimeWin/Del_t, 1, 1300, 50)
   EndIf
   !
   !write(2,*) '!TrackFig, calling TrackSubFigs',i_track
   !Flush(2)
   Call TrackSubFig(1, i_track) !   (3, 'Easting [km]',200, 2,'Northing [km]',200)
   Call TrackSubFig(2, i_track) !   (3, 'Easting [km]',200, 4,'Altitude [km]',1300)
   Call TrackSubFig(3, i_track) !   (4,'Altitude [km]',1300, 2,'Northing [km]',200)
   Call TrackSubFig(4, i_track) !   (1,'time [ms]',1300, 4,'Altitude [km]',1300)
   !--
   TrackDetail=.true.
   !CALL SWGFGD (ID, 1.d0, 0.d0, 0.d0)  ! CALL SWGFGD (ID, XR, XG, XB)
   RETURN
END SUBROUTINE TrackFig

Subroutine TrackDef(ID) ! TrackAdd(ID)
   Use constants, only : dp!, CI, pi, c_l
   USE DISLIN
   USE DS_Screens, only : NyDraw, Panes, AxisLength, tNEhBB, ID_BUT_Tracks, ID_TrConstr, ID_BUT_Delete
   Use TrackConstruct, only :  PreDefTrack, tNrS_max, Torder, PreDefTrackNr, PreDefTrackNr_max, NLongTracksMax
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: ID
   Integer :: Nx, Ny, Pan, i, counterMax, i_track, iKey
   Logical :: Fail
   Real(dp) :: X, Y, New_tNEh(1:4)
   !
   CALL SELWIN(1)
   New_tNEh(1:4)=0.
   counterMax=8
   Fail=.true.
   Call GWGLIS(ID_BUT_Tracks, i_Track)
   i_Track=i_Track-1
   !
   Call SWGLIS(ID_TrConstr, 1) ! Set reconstruct widget to 're-use' option
   !CALL SWGATT (ID_BUT_Delete, 'INACTIVE', 'STATUS')
   Call Activate(ID,.false.)
   !CALL SWGATT (ID, 'ACTIVE', 'STATUS')
   !   CALL SWGTXT (ID_BUT_Zoom, 'Add Point')
   CALL SWGFGD (ID, 1.d0, 0.d0, 0.d0)  ! CALL SWGFGD (ID, XR, XG, XB)
   Do i=1,counterMax
      CALL CSRPOS (NX, NY, IKEY) ! waits until key is pressed, and then proceeds
      !write(2,*) '!TrackDef: N',NX, NY, IKEY	
      If(ikey.ne. 5) exit
      Call FindPane(Nx, Ny, Pan, X, Y)
      If(pan.le.0) cycle
      New_tNEh( Panes(1,Pan) ) = X
      New_tNEh( Panes(3,Pan) ) = Y
      !write(2,*) '!TrackDef:i',i,pan,x,y, New_tNEh(1:4)
      !Flush(2)
      Call TrackPlotPoint(i, i_track, New_tNEh, 1)
      If(ANY(New_tNEh(1:4) .eq.0.)) cycle
      Fail=.false.
      exit
   EndDo
   If(Fail) Then
      Write(2,*) 'Error ***: Starting cursor not in a window pane!!'
      CALL HEIGHT(60)
      write(2,*) 'no Trackpoint added', NX, NyDraw-NY
      Flush(2)
      CALL MESSAG ('no Trackpoint added', NX, NyDraw-NY)
      CALL HEIGHT(30)
   Else
      !torder=+1 when tracks are ordered in increasing time, usually reverse is used.
      !If( PreDefTrack(0,1,i_track).gt.PreDefTrack(0,tNrS_max(i_track),i_track) ) torder=-1
      If(i_track.gt.PreDefTrackNr) Then
         If(i_track.eq.PreDefTrackNr+1 .and. i_track.lt.PreDefTrackNr_Max) Then ! add new predef track
            PreDefTrackNr=PreDefTrackNr+1
            tNrS_max(i_track)=0
         Else
            Write(2,*) '***** Error detected in TrackDef, program should never encounter this'
            Write(2,*) i_track, PreDefTrackNr, PreDefTrackNr_Max
            Write(2,*) tNrS_max(1:PreDefTrackNr_Max)
            stop 'Error in TrackDef'
         EndIf
      EndIf
      Do i=tNrS_max(i_track)+1,1,-1
         If(i.eq.1) Then
            PreDefTrack(0:3,i,i_track)= New_tNEh(1:4) ! append to the beginning
            Exit
         EndIf
         If( torder*New_tNEh(1).gt. torder* PreDefTrack(0,i-1,i_track)) Then
            PreDefTrack(0:3,i,i_track)= New_tNEh(1:4) ! Fit in order
            Exit
         Else
            PreDefTrack(0:3,i,i_track)= PreDefTrack(0:3,i-1,i_track) ! Move up
         EndIf
      EndDo
      tNrS_max(i_track)=tNrS_max(i_track)+1
      !Write(2,*) '!TrackDef:',i_track,tNrS_max(i_track),New_tNEh(1:4)
      !flush(2)
   EndIf
   !
   Call Activate(ID,.true.)
   If(PreDefTrackNr .gt. NLongTracksMax) NLongTracksMax=PreDefTrackNr
   Call TrackFig(i_Track)
!   CALL SWGATT (ID_BUT_Delete, 'ACTIVE', 'STATUS')
   CALL SWGFGD (ID, 0.d0, 1.d0, 0.d0)  ! CALL SWGFGD (ID, XR, XG, XB)
   Return
End Subroutine TrackDef ! TrackAdd


SUBROUTINE TrackPlotPoint(I_try, j_track, New_tNEh, mode)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : RA_Z, SourcTotNr_Z, tNEhBB, AxisLength, NyDraw
   USE DS_Screens, only : Variables, Panes, N_panes, MyCol, MySz !, PlotTracks
   Use DS_Select, only : t_offset
   Use TrackConstruct, only : LongTrackNr, TrackENr, TrackE, TrackLenMax ! , LongTrack_Min, TrackNrMax, NLongTracksMax, TrackLenMax
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: I_try, j_track, mode
   ! mode=+1: add point
   ! mode=-1: delete point
   Real(dp), Intent(In) :: New_tNEh(1:4)
   Integer, Parameter :: NMRK=0, LTYP=0, LWIDTH=40
   INTEGER :: XOffset,YOffset,Ix,Iy
   INTEGER :: I, j, k, IPane  ! , i_track
   Real(dp) :: Xmax,Xmin, YMax, YMin, X, Y
   Real(dp) :: Xlow,Xstep,Xhi,Ylow,Ystep,Yhi
   Integer :: NXdec, NYdec
   !
   Do IPane=1, N_panes
      Ix=Panes(1,IPane)
      XOffset=Panes(2,IPane)
      Iy=Panes(3,IPane)
      YOffset=Panes(4,IPane)
      !
      Xmax=tNEhBB(2,Ix)
      Xmin=tNEhBB(1,Ix)
      YMax=tNEhBB(2,Iy)
      YMin=tNEhBB(1,Iy)
      Call SetMyTicks(Xmin,Xmax,Xlow,Xstep,Xhi,NXdec)
      Call SetMyTicks(Ymin,Ymax,Ylow,Ystep,Yhi,NYdec)
      !write(2,*) '!TrackPlotPoint, X:',IPane,Xmin,Xmax,Xlow,Xstep,Xhi,NXdec, New_tNEh(Ix)
      !
      CALL HEIGHT(30)
      CALL AXSPOS(XOffset,NyDraw-YOffset) ! Higher second number puts graph lower
      CALL AXSLEN(AxisLength,AxisLength)   ! defines the size of an axis system.
      CALL LABELS ('NONE', 'XYZ')
      CALL NAME ('', 'X')  ! defines axis titles
      CALL NAME ('', 'Y')  ! defines axis titles
      CALL GRAF(Xmin,Xmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
         !
         CALL LINWID (15) 	
         If(mode.gt.0) then  ! new point to be added
            X=(I_try-0.5)/10.
            Call SetMyColor( X )
            X=New_tNEh(Ix)
            If(Xmin.lt.X .and. Xmax.gt.X) CALL RLINE (X, Ymin, X,Ymax)
            Y=New_tNEh(Iy)
            If(Ymin.lt.Y .and. Ymax.gt.Y) CALL RLINE (Xmin,Y, Xmax, Y)
            !
            !CALL LINWID (30) 	
            !Call SetDiscrColorPastel(j_Track)
            !CALL RLSYMB (5, New_tNEh(Ix), New_tNEh(Iy))   ! plots a symbol where the centre is specified by user coordinates.
            CALL COLOR('FORE')  ! reset color
         Else  ! point labelled for delete
            CALL HSYMBL (50) 	!  size of symbols in plot coordinates. Default: NHSYM = 35
            CALL RLSYMB (15, New_tNEh(Ix), New_tNEh(Iy))   ! plots a symbol where the centre is specified by user coordinates.
         EndIf
         CALL LINWID (5) 	
      CALL ENDGRF()
   EndDo
   RETURN
END SUBROUTINE TrackPlotPoint

SUBROUTINE MyDelete(ID) !
! Deletes points on track
   Use constants, only : dp!, CI, pi, c_l
   USE DISLIN
   USE DS_Screens, only : NyDraw, Panes, AxisLength, tNEhBB, ID_BUT_Tracks, ID_TrConstr!, ID_BUT_Zoom
   Use TrackConstruct, only :  PreDefTrackNr, PreDefTrack, tNrS_max
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: ID
   Integer :: Nx, Ny, Pan, i, k, iX, iY, i_track, iKey
   Logical :: Fail
   Real(dp) :: X, Y, D, D_min
   !
   CALL SELWIN(1)
   Fail=.true.
   Call GWGLIS(ID_BUT_Tracks, i_Track)
   i_Track=i_Track-1
   !
   Call SWGLIS(ID_TrConstr, 1) ! Set reconstruct widget to 're-use' option
   Call Activate(ID,.false.)
   !CALL SWGATT (ID_BUT_Zoom, 'INACTIVE', 'STATUS')
   CALL SWGFGD (ID, 1.d0, 0.d0, 0.d0)  ! Make delete button Red ! CALL SWGFGD (ID, XR, XG, XB) set color widget
   Do
      CALL CSRPOS (NX, NY, IKEY) ! waits until key is pressed, and then proceeds
      !IKEY is the returned ASCII code for the pressed key.
      !  = 1 for cursor left; = 2 for cursor up; = 3 for cursor right, 4 for cursor down.
      !  = 5 for left mouse button; = 6 for the right mouse button.
      ! The value -1 is returned if an error occured.
      !write(2,*) '!MyDelete: N',NX, NY, IKEY	
      If(ikey.ne. 5) exit
      Call FindPane(Nx, Ny, Pan, X, Y)
      If(pan.le.0) cycle
      iX=Panes(1,Pan)
      iY=Panes(3,Pan)
      ! find closest point for this pane
      D_min=999999999.
      If(tNrS_max(i_Track).le.0) exit
      Do k=1, tNrS_max(i_Track)
         D=(PreDefTrack(iX-1,k,i_track)-X)**2 + (PreDefTrack(iY-1,k,i_track)-Y)**2
         If(D.lt.D_min) Then
            D_min=D
            i=k
         EndIf
      EndDo
      Call TrackPlotPoint(i, i_track, PreDefTrack(0:3,i,i_track), -1)
      Do k=i, tNrS_max(i_Track)-1   ! actually remove point
         PreDefTrack(0:3,k,i_track)= PreDefTrack(0:3,k+1,i_track)
      EndDo
      tNrS_max(i_Track)=tNrS_max(i_Track)-1
      !write(2,*) '!MyDelete: i_Track',i_Track, tNrS_max(i_Track)
      !write(2,*) '!MyDelete:i',i,pan,x,y
      !Flush(2)
   EndDo
   !
   CALL SWGFGD (ID, 0.d0, 1.d0, 0.d0)  ! Make delete button Green again. ! CALL SWGFGD (ID, XR, XG, XB)
   Call Activate(ID,.true.)
   !CALL SWGATT (ID_BUT_Zoom, 'ACTIVE', 'STATUS')
   Call TrackFig(i_Track)
   !
   Return
End SUBROUTINE MyDelete
