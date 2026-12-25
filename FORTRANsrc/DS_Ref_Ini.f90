
SUBROUTINE MyInit(ID)
   Use constants, only : dp
   Use DS_Select, only : NEhtBB, SourcTotNr, SMPowCut, RMS_ns, IntensSpread
   USE DS_Screens, only : tNEhBB, CLIS_Restore, CLIS_Tracks
   Use TrackConstruct, only : Wtr, MaxTrackDist, TimeWin, Aweight, LongTrack_Min, dt_MTL, PreDefTrackFile
   Use DS_SavedConf, only : N_SavConf, Wtr_Sav, MaxTrackDist_Sav, TimeWin_Sav, Aweight_Sav, LongTrack_Min_Sav
   Use DS_SavedConf, only : SourcTotNr_Sav, SMPowCut_Sav, RMS_ns_Sav, IntensSpread_Sav, tNEhBB_Sav
   Use DS_SavedConf, only : dt_MTL_SAV, PreDefTrackFile_SAV
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer :: i_SavConf
   !
   tNEhBB(1,2)=NEhtBB(1)
   tNEhBB(2,2)=NEhtBB(2)
   tNEhBB(1,3)=NEhtBB(3)
   tNEhBB(2,3)=NEhtBB(4)
   tNEhBB(1,4)=NEhtBB(5)
   tNEhBB(2,4)=NEhtBB(6)
   tNEhBB(1,1)=NEhtBB(7)
   tNEhBB(2,1)=NEhtBB(8)
   !
   i_SavConf=0
   tNEhBB_Sav(:,:,i_SavConf)=tNEhBB(:,:)
   SMPowCut_Sav(i_SavConf)=SMPowCut
   RMS_ns_Sav(i_SavConf)=RMS_ns
   IntensSpread_Sav(i_SavConf)=IntensSpread
   MaxTrackDist_Sav(0)=MaxTrackDist
   Wtr_Sav(0)=Wtr
   Aweight_Sav(0)=Aweight
   TimeWin_Sav(0)=TimeWin
   LongTrack_Min_Sav(0)=LongTrack_Min
   dt_MTL_SAV(i_SavConf)=dt_MTL
   PreDefTrackFile_SAV(i_SavConf)=PreDefTrackFile
   SourcTotNr_Sav(i_SavConf)=SourcTotNr
   N_SavConf=0
   CLIS_Restore='Restore 0'
   CLIS_Tracks='No Tracks|Track 1'
   Return
EndSUBROUTINE MyInit

SUBROUTINE MySave (ID)
   Use constants, only : dp
   use DataConstants, only : DataFolder
   Use DS_Select, only : SMPowCut, RMS_ns, IntensSpread, DS_Mode
   USE DS_Screens, only : tNEhBB
   Use DS_Screens, only : id_Save, PlotImage
   USE DS_Screens, only : ID_Restore, CLIS_Restore, SourcTotNr_Z, RA_Z, IPerm_Z, SrcI20_Z
   Use DS_SavedConf, only : N_SavConf, Wtr_Sav, MaxTrackDist_Sav, TimeWin_Sav, Aweight_Sav, LongTrack_Min_Sav, SavConf_Max
   Use DS_SavedConf, only : dt_MTL_SAV, PreDefTrackFile_SAV
   Use DS_SavedConf, only : SourcTotNr_Sav, SMPowCut_Sav, RMS_ns_Sav, IntensSpread_Sav, tNEhBB_Sav
   Use TrackConstruct, only : Wtr, MaxTrackDist, TimeWin, Aweight, LongTrack_Min, NLongTracksMax, dt_MTL
   Use TrackConstruct, only : LongTrackNr, tNrS_max, PreDefTrack
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer :: i_SavConf, k, i_track
   Character(len=10) :: txt, extension
   Character(len=150) :: Configuration
   !write(2,*) '!Save config called',N_SavConf
   !Flush(2)
   !
   i_SavConf=N_SavConf+1
   If(i_SavConf.gt.SavConf_Max) i_SavConf=SavConf_Max
   !
   tNEhBB_Sav(:,:,i_SavConf)=tNEhBB(:,:)
   SMPowCut_Sav(i_SavConf)=SMPowCut
   RMS_ns_Sav(i_SavConf)=RMS_ns
   IntensSpread_Sav(i_SavConf)=IntensSpread
   SourcTotNr_Sav(i_SavConf)=SourcTotNr_Z
   !
   MaxTrackDist_Sav(i_SavConf)=MaxTrackDist
   Wtr_Sav(i_SavConf)=Wtr
   Aweight_Sav(i_SavConf)=Aweight
   TimeWin_Sav(i_SavConf)=TimeWin
   LongTrack_Min_Sav(i_SavConf)=LongTrack_Min
   dt_MTL_SAV(i_SavConf)=dt_MTL
   write(extension,"('-Save',I1)") i_SavConf !,&
   Configuration=TRIM(DataFolder)//TRIM(PlotImage)//trim(extension)
   PreDefTrackFile_SAV(i_SavConf)=TRIM(Configuration)//'-tr'
   N_SavConf=i_SavConf
   !CALL SWGINT ( id_Save, i_SavConf)
   write(txt,"(A,I2)") 'Restore',N_SavConf
   CLIS_Restore=TRIM(CLIS_Restore)//'|'//txt
   CALL SWGATT (ID_restore, CLIS_Restore,  'LIST')
   !
   Call PrintDataSelPars(Configuration, .true.)
   !
!   Flush(2)
   Return
End SUBROUTINE MySave

Subroutine PrintDataSelPars(Configuration, WriteFil)
   Use constants, only : dp
   use DataConstants, only : DataFolder
   Use DS_Select, only : SMPowCut, RMS_ns, IntensSpread, DS_Mode, datafile, NDataFil, RunOption
   USE DS_Screens, only : tNEhBB
   Use DS_Screens, only : id_Save
   USE DS_Screens, only : ID_Restore, CLIS_Restore, SourcTotNr_Z, RA_Z
   Use DS_SavedConf, only : N_SavConf, Wtr_Sav, MaxTrackDist_Sav, TimeWin_Sav, Aweight_Sav, LongTrack_Min_Sav, SavConf_Max
   Use DS_SavedConf, only : dt_MTL_SAV, PreDefTrackFile_SAV
   Use DS_SavedConf, only : SourcTotNr_Sav, SMPowCut_Sav, RMS_ns_Sav, IntensSpread_Sav, tNEhBB_Sav
   Use TrackConstruct, only : Wtr, MaxTrackDist, TimeWin, Aweight, LongTrack_Min, NLongTracksMax, dt_MTL
   Use TrackConstruct, only : LongTrackNr, tNrS_max, PreDefTrack,  HeightFact
   IMPLICIT NONE
   Character(len=*), intent(in) :: Configuration
   Logical, intent(in) :: WriteFil
   Integer :: i_track, k
   Character(len=5) :: extension
   !
   If(LongTrackNr.gt.0) Then
      do i_track=1,LongTrackNr
         write(extension,"('-tr',i1)") i_track !,&
            OPEN(unit=27,FILE=TRIM(Configuration)//trim(extension)//'.trc',FORM='FORMATTED',STATUS='unknown')
            Do k=1,tNrS_max(i_track)  ! set in bintracks
               write(27,"( 4(1x,g14.8) )") PreDefTrack(0:3,k,i_track)
            Enddo
            close(unit=27)
            !Write(2,*) '!PrintDataSelPars Save Tracks File:',TRIM(Configuration)//'-tr.trc', &
            !      ' with',tNrS_max(i_track),' data lines'
      EndDo
   EndIf
   !
   ! Write to output
   Write(2,*) '! Saved configuration: "', TRIM(Configuration),'" ------------------------'
   write(2,"(A,3(2F9.3,2x),2F10.4,A, I6,A)") ' NEhtBB=', tNEhBB(1:2,2:4), tNEhBB(1:2,1),&
         '! [km^3,ms], with ', SourcTotNr_Z, 'sources '
   write(2,"(A,3(F9.3,2x),';',2F10.4,A)") '! Center location & time range=', (tNEhBB(1,2:4)+tNEhBB(2,2:4))/2., &
         RA_Z(1,1), RA_Z(1,SourcTotNr_Z), ' [km^3,ms] '
   Write(2,"(A,F8.2,A,F7.2,A,F7.1)") ' SMPowCut=',SMPowCut,', RMS_ns=',RMS_ns,', IntensSpread=',IntensSpread
   If(LongTrackNr.gt.0) Then
      Write(2,"(A,I2,A,I3,A,F7.1,A,F7.2)") ' NLongTracksMax=',NLongTracksMax,', LongTrack_Min=',LongTrack_Min,', Wtr=',Wtr, &
            ', Aweight=',Aweight
      Write(2,"(A,F8.4,A,F8.4,A,F8.4)") ' MaxTrackDist=',MaxTrackDist,', TimeWin=',TimeWin, ', HeightFact', HeightFact
      Write(2,"(A,A,A)") ' PreDefTrackFile="',TRIM(Configuration),'-tr"'
   EndIf
   !
   If(WriteFil) Then
      Write(2,*) '! parameters also written to', &
            ' file "'//TRIM(Configuration)//'.in" ------------------------'
      OPEN(unit=27,FILE=TRIM(Configuration)//'.in',FORM='FORMATTED',STATUS='unknown')
      Write(27,"(3A)") '&Parameters, RunOption="', trim(RunOption),'",  RefineSelection=.true.,'
      Write(27,"(A)", ADVANCE='NO') ' datafile='
      Do k=1, NDataFil
         If(datafile(k).eq.'') exit
         Write(27,"(A)", ADVANCE='NO') ' "'//trim(datafile(k))//'",'
      EndDo
      Write(27,"(A)") ' '
      k=len_trim(Configuration)
      Write(27,"(3A)") ' PlotName="',Configuration(k-5:k),'",'
      write(27,"(A,3(2F9.3,2x),2F10.4,A, I6,A)") ' NEhtBB=', tNEhBB(1:2,2:4), tNEhBB(1:2,1),&
            '! [km^3,ms], with ', SourcTotNr_Z, 'sources '
      write(27,"(A,3(F9.3,2x),';',2F10.4,A)") '! Center location & time range=', (tNEhBB(1,2:4)+tNEhBB(2,2:4))/2., &
            RA_Z(1,1), RA_Z(1,SourcTotNr_Z), ' [km^3,ms] '
      If( DS_Mode.eq. 1) Then
         Write(27,"(A,F8.2,A,F7.2,A,F7.1)") ' SMPowCut=',SMPowCut,', RMS_ns=',RMS_ns
      Else
         Write(27,"(A,F8.2,A,F7.2,A,F7.1)") ' SMPowCut=',SMPowCut,', RMS_ns=',RMS_ns,', IntensSpread=',IntensSpread
      EndIf
      If(LongTrackNr.gt.0) Then
         Write(27,"(A,I2,A,I3,A,F7.1)") ' NLongTracksMax=',NLongTracksMax,', LongTrack_Min=',LongTrack_Min,', Wtr=',Wtr
         Write(27,"(A,F8.4,A,F7.2,A,F8.4)") ' MaxTrackDist=',MaxTrackDist,', Aweight=',Aweight,', TimeWin=',TimeWin
         Write(27,"(A,A,A)") ' PreDefTrackFile="',TRIM(Configuration)//'-tr','"'
      EndIf
      Write(27,"(A)") '&end '
      close(unit=27)
   EndIf
   Write(2,*) '! End saved configuration --------------------------------------------------'
   Flush(2)
   Return
End Subroutine PrintDataSelPars

SUBROUTINE MyGLEPlots(ID)
   Use constants, only : dp
   use DataConstants, only : DataFolder
   Use DS_Screens, only : PlotImage
   Use DS_Select, only : RA, NEhtBB, xyztBB
   USE DS_Screens, only : SourcTotNr_Z, RA_Z, tNEhBB, SrcI20_Z, IPerm_Z
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer, save :: i_GLE=0
   Character(len=10) :: extension
   Character(len=150) :: Configuration
   !
   i_GLE=i_GLE+1
   write(extension,"('-',I2.2)") i_GLE !,&
   Configuration=TRIM(DataFolder)//TRIM(PlotImage)//trim(extension)
   Call PrintDataSelPars( Configuration, .false.)
   !
   ! Store zoom-window used in the last plot
   NEhtBB(1)=tNEhBB(1,2)
   NEhtBB(2)=tNEhBB(2,2)
   NEhtBB(3)=tNEhBB(1,3)
   NEhtBB(4)=tNEhBB(2,3)
   NEhtBB(5)=tNEhBB(1,4)
   NEhtBB(6)=tNEhBB(2,4)
   NEhtBB(7)=tNEhBB(1,1)
   NEhtBB(8)=tNEhBB(2,1)
   xyztBB(1:2)=NEhtBB(3:4)
   xyztBB(3:4)=NEhtBB(1:2)
   xyztBB(5:8)=NEhtBB(5:8)
   !
   Call DS_GLEfigures(TRIM(PlotImage)//trim(extension), SourcTotNr_Z, &
      RA_Z(1:4,1:SourcTotNr_Z), SrcI20_Z(1:SourcTotNr_Z), IPerm_Z(1:SourcTotNr_Z))
!   Flush(2)
   Return
End SUBROUTINE MyGLEPlots

SUBROUTINE MyRestore (ID)
   !     _R : from the most recent restore or initiation
   !     _Z : as used in the most recent plot
   !           Derived from _R by applying Zoom (and cuts) to _R
   Use constants, only : dp
   USE DS_Screens, only : ID_restore
   Use DS_SavedConf, only : N_SavConf
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer :: i_SavConf
   !
   CALL GWGLIS( ID_restore, i_SavConf)
   i_SavConf=i_SavConf-1
   write(2,*) '!Restore configuration #',i_SavConf
   If(i_SavConf.lt.0) i_SavConf=0
   If(i_SavConf.gt.N_SavConf) i_SavConf=N_SavConf
   !
   Call RestoreConf(i_SavConf)
   !
   CALL SWGLIS ( ID, i_SavConf+1)
   Return
End SUBROUTINE MyRestore

SUBROUTINE RestoreConf(i_SavConf)
   !     _R : from the most recent restore or initiation for sources
   !     _Z : as used in the most recent plot
   !           Derived from _R by applying Zoom (and cuts) to _R
   Use constants, only : dp
   Use DS_Select, only : NEhtBB, RA, SourcTotNr, IPerm, SrcI20_r,      QualIndic ! (1,j)=Chi ; QualIndic(2:4,j)=sigma(1:3)
   Use DS_Select, only : DS_Mode, SrcWidth, SrcChi2, SrcISpr
   Use DS_Select, only : PolarAna, SrcPZen, SrcPAzi, SrcWidth, Stk_NEh
   Use DS_Select, only : SMPowCut, RMS_ns, IntensSpread
   USE DS_Screens, only : id_I20, ID_tbl, id_chi, id_IVol, ID_restore
   USE DS_Screens, only : id_TrMD, id_TrW, id_TrAW, id_TrTW, id_TrMN, id_Trdt
   USE DS_Screens, only : ID_color, ID_ColorScl, ID_ColorTbl, ClrMin, ClrMax, I_color, LowerLimColor, MyCol
   USE DS_Screens, only : ID_Size, ID_SizeScl, ID_SizeTbl, SzMin, SzMax, I_Size, MySz  ! LowerLimSize,
   USE DS_Screens, only : RA_Res, SourcTotNr_Res, IPerm_Res, SrcI20_Res !, SrcChi2_Res, SrcISpr_Res
   USE DS_Screens, only : tNEhBB, RA_Z, SourcTotNr_Z, IPerm_Z, SrcI20_Z, SrcChi2_Z, SrcISpr_Z
   USE DS_Screens, only : SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, Stk_NEh_Z
   !USE DS_Screens, only : SMPowCut_Max, RMS_ns_Min, IntensSpread_Min
   !Use DS_Screens, only : id_Save
   Use DS_SavedConf, only : Wtr_Sav, MaxTrackDist_Sav, TimeWin_Sav, Aweight_Sav, LongTrack_Min_Sav, SavConf_Max
   Use DS_SavedConf, only : SourcTotNr_Sav, N_SavConf
   Use DS_SavedConf, only : SMPowCut_Sav, RMS_ns_Sav, IntensSpread_Sav, tNEhBB_Sav, dt_MTL_SAV, PreDefTrackFile_SAV
   Use TrackConstruct, only : Wtr, MaxTrackDist, TimeWin, Aweight, LongTrack_Min, dt_MTL, PreDefTrackFile
   Use TrackConstruct, only : LongTrackNr, NLongTracksMax
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: i_SavConf
   Real(dp) :: Fl_out
   Integer :: SourcTotNr_R
   !
   !  Restore Source-selection parameters
   tNEhBB(:,:)=tNEhBB_Sav(:,:,i_SavConf)
   SMPowCut=SMPowCut_Sav(i_SavConf)
   RMS_ns=RMS_ns_Sav(i_SavConf)
   IntensSpread=IntensSpread_Sav(i_SavConf)
   ! Just to avoid issues:
   !SMPowCut_Max=SMPowCut ; RMS_ns_Min=RMS_ns ; IntensSpread_Min= IntensSpread
   !
   !  Restore track parameters
   MaxTrackDist=MaxTrackDist_Sav(i_SavConf)
   Wtr=Wtr_Sav(i_SavConf)
   Aweight=Aweight_Sav(i_SavConf)
   TimeWin=TimeWin_Sav(i_SavConf)
   LongTrack_Min=LongTrack_Min_Sav(i_SavConf)
   !dt_MTL=   dt_MTL_SAV(i_SavConf)
   dt_MTL=TimeWin
   PreDefTrackFile=   PreDefTrackFile_SAV(i_SavConf)
   LongTrackNr=0 ! re-calculate tracks
   !
   !  Apply restored source selection criteria
   If( Allocated(RA_Res) ) Then
      DeAllocate(RA_Res, SrcI20_Res, IPerm_Res) !
      DeAllocate(RA_Z, SrcI20_Z, IPerm_Z, SrcChi2_Z, SrcISpr_Z)
      DeAllocate(MyCol, MySz)
      If(PolarAna) Then
            DeAllocate( SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, Stk_NEh_Z )
      EndIf
   EndIf
   SourcTotNr_Res=SourcTotNr_Sav(i_SavConf)
   Allocate( RA_Res(1:4,1:SourcTotNr_Res), RA_Z(1:4,1:SourcTotNr_Res) )
   Allocate( SrcI20_Res(1:SourcTotNr_Res), SrcI20_Z(1:SourcTotNr_Res) )
   Allocate( IPerm_Res(1:SourcTotNr_Res), IPerm_Z(1:SourcTotNr_Res) )
   Allocate(  SrcChi2_Z(1:SourcTotNr_Res) )
   Allocate( SrcISpr_Z(1:SourcTotNr_Res) )
   Allocate( MyCol(1:SourcTotNr_Res) )
   Allocate( MySz(1:SourcTotNr_Res) )
   If(PolarAna) Then
         Allocate( SrcPZen_Z(1:SourcTotNr_Res) )
         Allocate( SrcPAzi_Z(1:SourcTotNr_Res) )
         Allocate( SrcWidth_Z(1:SourcTotNr_Res) )
         Allocate( Stk_NEh_Z(1:6,1:SourcTotNr_Res) )
   EndIf
   !
   CALL SWGTBL (ID_tbl, tNEhBB(1,1:4), 4, 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL SWGTBL (ID_tbl, tNEhBB(2,1:4), 4, 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL SWGFLT (id_I20, SMPowCut, 7)
   CALL SWGFLT (id_chi, RMS_ns, 7)
   CALL SWGFLT (id_IVol, IntensSpread, 7)
   CALL SWGFLT ( id_TrMD, MaxTrackDist_Sav(i_SavConf)*1000.d0, 7)
   !CALL SWGFLT ( id_TrW, Wtr_Sav(i_SavConf), 7)
   !CALL SWGFLT ( id_TrAW, Aweight_Sav(i_SavConf), 7)
   CALL SWGFLT ( id_TrTW, TimeWin_Sav(i_SavConf), 7)
   CALL SWGINT ( id_TrMN, LongTrack_Min_Sav(i_SavConf))
   !CALL SWGFLT ( id_Trdt, dt_MTL,7)
   !
   ! Re_apply cuts
   Call ReApplySSC(SourcTotNr, RA(1:4,1:SourcTotNr), IPerm(1:SourcTotNr), SrcI20_r(1:SourcTotNr), &
               SourcTotNr_R, RA_Res, IPerm_Res, SrcI20_Res)
   If(SourcTotNr_R.gt.SourcTotNr_Res) Then
      Write(2,*) '**** more sources restored then expected:', SourcTotNr_R, SourcTotNr_Res
      Write(2,*) '**** Number reduced!!!!!!!!!!!!'
   EndIf
   SourcTotNr_Res= SourcTotNr_R
   !
   ! make plots
   SourcTotNr_Z=SourcTotNr_Res
   RA_Z(1:4,1:SourcTotNr_Z)=RA_Res(1:4,1:SourcTotNr_Z)
   IPerm_Z(1:SourcTotNr_Z)=IPerm_Res(1:SourcTotNr_Z)
   SrcI20_Z(1:SourcTotNr_Z)=SrcI20_Res(1:SourcTotNr_Z)
   Call  MyFig()
   Return
   !
End SUBROUTINE RestoreConf


SUBROUTINE ReApplySSC(SourcTotNr, RA, IPerm, SrcI20, &
               SourcTotNr_Sel, RA_Sel, IPerm_Sel, SrcI20_Sel)
   ! Source Selection Criteria
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : id_I20, ID_tbl, id_chi, id_IVol
   USE DS_Screens, only : tNEhBB !,  SMPowCut_Max, RMS_ns_Min, IntensSpread_Min
   Use DS_Select, only : SMPowCut, RMS_ns, IntensSpread
   Use DS_Select, only : PolarAna, SrcPZen, SrcPAzi, SrcWidth, Stk_NEh, QualIndic, DS_Mode, SrcChi2, SrcISpr
   USE DS_Screens, only : SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, Stk_NEh_Z, SrcChi2_Z, SrcISpr_Z
   !USE DS_Screens, only : SMPowCut_Max, RMS_ns_Min, IntensSpread_Min
   IMPLICIT NONE
   Integer, intent(in) :: SourcTotNr, IPerm(*)
   Real(dp), intent(in) :: RA(1:4,*)
   Real, intent(in) :: SrcI20(*) !, SrcChi2_0(*), SrcISpr_0(*)
   Integer, intent(out) :: SourcTotNr_Sel, IPerm_Sel(*)
   Real(dp), intent(out) :: RA_Sel(1:4,*)
   Real, intent(out) :: SrcI20_Sel(*) !, SrcChi2_Sel(*), SrcISpr_Sel(*)
   Real(dp) :: ColFrac, SzFrac, X
   Real :: SrcChi2_i, SrcISpr_i
   INTEGER :: I,j,k
   !
   ! Get the latest selection settings from the widgets
   CALL GWGFLT (id_I20, SMPowCut)
   CALL GWGFLT (id_chi, RMS_ns)
   CALL GWGFLT (id_IVol, IntensSpread)
   !write(2,*) '!ReApplySSC, cuts:',SMPowCut,SMPowCut_Max, RMS_ns,RMS_ns_Min, IntensSpread,IntensSpread_Min
   CALL GWGTBL (ID_tbl, tNEhBB(1,1:4), 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL GWGTBL (ID_tbl, tNEhBB(2,1:4), 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   write(2,*) '!ReApplySSC, cuts:',SMPowCut, RMS_ns, IntensSpread
   write(2,*) '!ReApplySSC, tNEhBB:',tNEhBB(:,:)
   flush(2)
   !
   k=0      ! apply selection criteria
   Do i=1,SourcTotNr
      If( Any( RA(1:4,i).lt.tNEhBB(1,1:4) .or. RA(1:4,i).gt.tNEhBB(2,1:4) ) ) cycle
      If(SrcI20(i) .lt. SMPowCut)  cycle
      If(DS_Mode .eq. 3) Then ! ATRID
         SrcChi2_i= SrcChi2( IPerm(i) )
         SrcISpr_i= SrcISpr( IPerm(i) )
      Else
         SrcChi2_i= QualIndic(1, IPerm(i) )
         SrcISpr_i= QualIndic(3, IPerm(i) )
      EndIf
      If(SrcChi2_i .gt. RMS_ns)  cycle
      If(SrcISpr_i .gt. IntensSpread)  cycle
      !
      k=k+1
      RA_sel(:,k)=RA(:,i)
      IPerm_sel(k)=IPerm(i)
      SrcI20_sel(k)=SrcI20(i)
      SrcChi2_Z(k)= SrcChi2_i
      SrcISpr_Z(k)= SrcISpr_i
   EndDo
   SourcTotNr_sel=k
   !
   ! Fill out the polarization observables, directly for the plot window
   If(PolarAna) Then
      SrcPZen_Z(1:SourcTotNr_sel)= SrcPZen( IPerm(1:SourcTotNr_sel) )
      SrcPAzi_Z(1:SourcTotNr_sel)= SrcPAzi( IPerm(1:SourcTotNr_sel) )
      SrcWidth_Z(1:SourcTotNr_sel)= SrcWidth( IPerm(1:SourcTotNr_sel) )
      Do i=1,6
         Stk_NEh_Z(i,1:SourcTotNr_sel)= Stk_NEh(i, IPerm(1:SourcTotNr_sel) )
      EndDo
   EndIf
   !write(2,*) '!ReApplySSC, SourcTotNr:',SourcTotNr, SourcTotNr_sel
   !flush(2)
   !
   write(2,"(A,3(2F9.3,2x),A,2F10.4,A, I6,A)") '!ReApplySSC, new NEhtBB=', tNEhBB(1:2,2:4),'[km]', tNEhBB(1:2,1),&
         ' [ms], with ', SourcTotNr_sel, 'sources '
   flush(2)
   If(SourcTotNr_sel.gt.0) Then
      CALL SWGTBL (ID_tbl, tNEhBB(1,1:4), 4, 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
      CALL SWGTBL (ID_tbl, tNEhBB(2,1:4), 4, 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   Else
   write(2,"(A,3(2F9.3,2x),A,2F10.4,A, I6,A)") '!ReApplySSC, try NEhtBB=', tNEhBB(1:2,2:4),'[km]', tNEhBB(1:2,1),&
         ' [ms], with ', SourcTotNr_sel, 'sources '
   flush(2)
      CALL GWGTBL (ID_tbl, tNEhBB(1,1:4), 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
      CALL GWGTBL (ID_tbl, tNEhBB(2,1:4), 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   write(2,"(A,3(2F9.3,2x),A,2F10.4,A, I6,A)") '!ReApplySSC, retrieved NEhtBB=', tNEhBB(1:2,2:4),'[km]', tNEhBB(1:2,1),&
         ' [ms], with ', SourcTotNr_sel, 'sources '
   flush(2)
   EndIf
   Return
End SUBROUTINE ReApplySSC
