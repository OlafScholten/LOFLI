#if defined(WINDOWS)
Include 'dislin_64.f90'
Include 'DS_Ref_Mod.f90'   ! Modules
Include 'DS_Ref_Ini.f90'   ! Initiation, restore and Save routines
Include 'DS_Ref_Aux.f90'   ! Auxillary routines
Include 'DS_Ref_Trc.f90'   ! Auxillary routines
!#elif   ! defined(LINUX)
!Include 'C:linux\dislin\gf\real64\dislin.f90'
#endif


Subroutine ReFineSlct(Image)
! set the structure of the windows
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens
   Use DS_Select, only : RA, NEhtBB, xyztBB, SourcTotNr, IPerm, SrcI20_r, PolarAna
   Use TrackConstruct, only : LongTrackNr, LongTrack_Min, NLongTracksMax, TrackLenMax, PreDefTrackNr_Max
   ! PreDefTrackNr_Max  serves also as the max value for NLongTracksMax
   ! NLongTracksMax     serves as the max number of Longtracks that can be found, # = LongTrackNr
   ! LongTrack_Min   denotes the minimal number of sources on a track to be called a Longtrack
   Use DS_Select, only : SMPowCut, RMS_ns, IntensSpread
   Use DS_SavedConf, only : Wtr_Sav, MaxTrackDist_Sav, TimeWin_Sav, Aweight_Sav, LongTrack_Min_Sav, N_SavConf, dt_MTL_Sav
   IMPLICIT NONE
   character(len=*), intent(in) :: Image

   INTERFACE

      SUBROUTINE MyZoom (ID) ! depending on setting, may also function as 'TrackDef'; ID_BUT_Zoom
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MyZoom

      SUBROUTINE MyDelete (ID) ! Deletes points on track; ID_BUT_Delete
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MyDelete

      SUBROUTINE MyTracks (ID) ! ID_BUT_Tracks, ID_BUT_RePlt,
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MyTracks

      SUBROUTINE MySave (ID)  ! id_Save
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MySave

      SUBROUTINE MyGLEPlots(ID)  ! id_Save
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MyGLEPlots

      SUBROUTINE MyRestore (ID)  ! id_Restore
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: ID
      END SUBROUTINE MyRestore

   END INTERFACE

   INTEGER :: I,N,IP, IP1,IP1b,IP1a,IP2, I_win  ! , ID_BUT_map, ID_BUT_select
   Integer :: IP3, IP11, IP12,id_xmin,id_ymin,id_xmax,id_ymax, Idefix
   Integer :: Win2X, Win2Y
   Real(dp) :: Aspect, TabWidth(3),Fl_out
   CHARACTER (LEN=512) :: CLIS_col, CLIS_Sz, CLIS_Reconstruct
   !
   plotImage=trim(Image)
   !
   Call MyInit(I)
   !
   CLIS_col=CL1(1)
   DO I=2,NMrkOpt
     N=TRMLEN(CLIS_col)
     If(len_trim(CL1(I)).le.0) exit
     CLIS_col(N+1:N+1)='|'
     CLIS_col(N+2:)=CL1(I)
   END DO
   Sz1(2:NMrkOpt)=CL1(2:NMrkOpt)
   Sz1(1)='-----'
   CLIS_Sz=Sz1(1)
   DO I=2,NMrkOpt
     N=TRMLEN(CLIS_Sz)
     If(len_trim(Sz1(I)).le.0) exit
     CLIS_Sz(N+1:N+1)='|'
     CLIS_Sz(N+2:)=Sz1(I)
   END DO
   !CALL SETPAG('DA4L') !   = 'DA4L'     DIN A4,          landscape,  2970 *  2100 points.
   !CALL SETPAG('DA4L') !   = 'DA4P'     DIN A4,          portrait,   2100 *  2970 points.
   !                   !   = 'DA3L'     DIN A3,          landscape,  4200 *  2970 points.
   !                   !   = 'DA3P'     DIN A3,          portrait,   2970 *  4200 points.
   !------------------------------------------------------------------------
   CALL METAFL('XWIN')   ! Configureer DISLIN voor scherm-vensters
 !  CALL SCRMOD('REVERS') ! Witte achtergrond met zwarte lijnen
   CALL SWGSPC (-1.d0, -0.2d0)  ! defines horizontal and vertical space between widgets.
   CALL SWGTIT('Refine Selection Criteria')
   ! Routines for creating single widgets begin with the characters 'WG',
   !  parameter setting routines with the characters 'SWG',
   !  requesting routines with the characters 'GWG' and
   !  dialog routines with the characters 'DWG'.
   !
   !------------------------------------------------------------------------
   !Normally, creating widget and parameter setting routines should be used between the routines WGINI and WGFIN while
   !  requesting routines can be called after WGFIN.
   !  Dialog routines can be used independently from the routines WGINI and WGFIN.
   CALL WGINI('HORI',IP)   ! divide the window in horizontally ordered panels
   CALL SWGWTH(-15)        ! set width of widget (-: % scale)
   CALL WGBAS(IP,'VERT',IP1)   ! divide the sub-window "IP" in vertically ordered rows, label=IP1
   CALL SWGWTH(-65) !85
   CALL WGBAS(IP,'VERT',IP2)
   !
   !------------------------------------------------------------------------
   ! Define the main image window
   Aspect=1.
   CALL SWGDRW(Aspect)   !aspect ratio for next sub-window;  height of a draw widget is set to XF * NW where NW is the widget width
   NxDraw=NLong
   NyDraw=Aspect*NxDraw
   CALL WGLAB(IP2,'Central figures', Idefix)
   CALL WGDRAW(IP2,ID_DRAW)   ! creates a draw widget that can be used for graphics
   !
   ! Define the different widgets for the control panel
   !------------------------------------------------------------------------
   !  Setting the coloring convention and cutting control on the color variable
   call wglab (ip1, 'Coloring:', Idefix)
   CALL WGDLIS (IP1,CLIS_col,1,ID_color) ! Drop-down list
   !CALL SWGCBK(ID_color,routine)  !
   TabWidth(:)=(/8., 10., 8./)
   CALL SWGRAY (TabWidth, 3, 'TABLE')
   CALL WGTBL (IP1, 1, 3, ID_ColorTbl)   ! creates a table widget that can be used for data input and output.
   !CALL WGSCL (IP1, 'trim fraction', 0.d0, 1.d0, 0.5d0, 2, ID_ColorScl) ! creates a scale widget. The widget can be displayed in horizontal or vertical direction.
   !  CALL SWGSCL (ID_ColorScl, XVAL) changes the value of a scale widget, and the value of scrollbars at draw widgets.
   !  GWGSCL(ID_ColorScl, XVAL) returns the value of a scale widget, or the value of a scrollbar at draw widgets.
   !
   !------------------------------------------------------------------------
   !  Setting the sizeing convention and cutting control on the size variable
   call wglab (ip1, 'Sizeing:', Idefix)
   CALL WGDLIS (IP1,CLIS_Sz,1,ID_size) ! Drop-down list
   CALL SWGRAY (TabWidth, 3, 'TABLE')
   CALL WGTBL (IP1, 1, 3, ID_SizeTbl)   ! creates a table widget that can be used for data input and output.
   !CALL WGSCL (IP1, 'trim fraction', 0.d0, 1.d0, 0.5d0, 2, ID_SizeScl) ! creates a scale widget. The widget can be displayed in horizontal or vertical direction.
   !
   !------------------------------------------------------------------------
   CALL SWGWTH(-7)        ! set width of widget (-: % scale)
   CALL WGBAS(IP1,'HORI',IP1A)   ! divide the sub-window "IP" in vertically ordered rows, label=IP1
   CALL WGPBUT(IP1A,'Zoom',ID_BUT_Zoom)
   CALL SWGCBK(ID_BUT_Zoom, MyZoom)  ! action started when pushbutton is used, input defined through "SWGCB2"
   CALL WGPBUT(IP1A,'Del Pnt',ID_BUT_Delete)
   CALL SWGCBK(ID_BUT_Delete, MyDelete)  ! action started when pushbutton is used, input defined through "SWGCB2"
   CALL SWGATT (ID_BUT_Delete, 'INVISIBLE', 'STATUS')
   !
   ! Make 'Save configuration' ------------------------------------------------------------------------
   !call wgltxt (ip1, 'Save Config', '0', 8, id_Save)
   CALL WGPBUT(IP1,'Save Config',id_Save)   !
   CALL SWGCBK(id_Save, MySave)  ! action started when pushbutton is used, input defined through "SWGCB2"
   !
   ! Make 'restore' ------------------------------------------------------------------------
   CALL WGDLIS (IP1,CLIS_Restore,1,id_restore)
   CALL SWGCBK(id_restore, MyRestore)  ! action started when pushbutton is used, input defined through "SWGCB2"
   !
   !------------------------------------------------------------------------
   CALL WGSEP (IP1, Idefix)
   call wglab (ip1, 'Bounding Boxes:', Idefix)
   TabWidth(:)=(/6., 10., 10./)
   CALL SWGRAY (TabWidth, 3, 'TABLE')
   CALL WGTBL (IP1, 4, 3, ID_tbl)   ! creates a table widget that can be used for data input and output.
   !CALL SWGTBL (ID_tbl, XRAY, 4, 4, 1,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL SWGTBS (ID_tbl, 'time', 1, 1, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBS (ID_tbl, 'ON', 1, 2, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'ON', 1, 3, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'North', 2, 1, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBS (ID_tbl, 'ON', 2, 2, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'ON', 2, 3, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'East', 3, 1, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBS (ID_tbl, 'ON', 3, 2, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'ON', 3, 3, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'height', 4, 1, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBS (ID_tbl, 'ON', 4, 2, 'EDIT')   ! makes this cell editable
   CALL SWGTBS (ID_tbl, 'ON', 4, 3, 'EDIT')   ! makes this cell editable
! Additional notes:
!    The values of the table cells can be defined with the routines SWGTBL, SWGTBF, SWGTBI and SWGTBS for setting float, integer and character values. CELL values can be requested with the routines GWGTBL, GWGTBF, GWGTBI and GWGTBS.
!    Table cells can be editable if this mode is enabled with the routines SWGOPT or SWGTBS.
!  The set of possible input characters for editable table cells may be restricted with the 'VERIFY' option in SWGOPT and SWGTBS.
!    The width of table columns can be modified with the routine SWGRAY.
!    Fore- and background colours of table cells can be defined with SWGTBI.
!    The routine SWGCB2 defines callback routines for table and main widgets.
   call wgltxt (ip1, 'I20>', '-2.000000', 70, id_I20)
   call wgltxt (ip1, 'chi^2<', '-2.000000', 70, id_chi)
   call wgltxt (ip1, 'IVol<', '-2.000000', 70, id_IVol)
   !CALL SWGFLT (id_I20, SMPowCut, 7)
   !CALL SWGFLT (id_chi, RMS_ns, 7)
   !CALL SWGFLT (id_IVol, IntensSpread, 7)
   !------------------------------------------------------------------------
   !If(NLongTracksMax.Gt.0) Then
      call wgltxt (ip1, 'TrDst [m]', '-2.000000', 60, id_TrMD)
      CALL SWGFLT ( id_TrMD, MaxTrackDist_Sav(0)*1000.d0, 7)
      !CALL SWGCBK(id_TrMD,MyInit)  ! action started when pushbutton is used, input defined through "SWGCB2"
      !
      call wgltxt (ip1, 'T_Win [ms]', '-2.000000', 60, id_TrTW)
      CALL SWGFLT ( id_TrTW, TimeWin_Sav(0), 7)
      !
      !call wgltxt (ip1, 'dt_MTL [ms]', '-2.000000', 60, id_Trdt)
      !CALL SWGFLT ( id_Trdt, dt_MTL_Sav(0),7)
      !
      !call wgltxt (ip1, 'WeightTR', '-2.000000', 60, id_TrW)
      !CALL SWGFLT ( id_TrW, Wtr_Sav(0), 7)
      !
      !call wgltxt (ip1, 'Aweight', '-2.000000', 60, id_TrAW)
      !CALL SWGFLT ( id_TrAW, Aweight_Sav(0), 7)
      !
      call wgltxt (ip1, 'TrNrMin', '-2.000000', 60, id_TrMN)
      CALL SWGINT ( id_TrMN, LongTrack_Min_Sav(0))
   !EndIf
   !
   !------------------------------------------------------------------------
   !If(NLongTracksMax.Gt.0) Then
      !      !CALL WGBUT (IP1, 'Draw Tracks', PlotTracks, ID_BUT_Tracks) ! a radio button
      CLIS_Tracks='All Tracks'//'|New track'
      CALL WGDLIS (IP1,CLIS_Tracks,1,ID_BUT_Tracks)
      CALL SWGCBK(ID_BUT_Tracks, MyTracks)  ! action started when pushbutton is used,
      !      !
      CLIS_Reconstruct='Re-use binned track|Track from scratch|Keep tracks as is'
      CALL WGDLIS (IP1,CLIS_Reconstruct,1,ID_TrConstr)
   !EndIf
   !
   !------------------------------------------------------------------------
   CALL WGPBUT(IP1,'Re-Plot',ID_BUT_RePlt)
   CALL SWGCBK(ID_BUT_RePlt,MyTracks) !  action started when pushbutton is used, input defined through "SWGCB2"
   !
   !------------------------------------------------------------------------
   CALL WGPBUT(IP1,'GLE plots',ID_GLE)
   CALL SWGCBK(ID_GLE,MyGLEPlots) !  action started when pushbutton is used, input defined through "SWGCB2"
   !
   !------------------------------------------------------------------------
   CALL WGOK (IP1, Id_Okay)  ! Okay button; Continue with program (jump to to 'WGFIN')
   CALL SWGTXT (ID_Okay, 'Leave')
   CALL WGQUIT(IP1,ID_Quit)  ! Quit button program control (full stop)
   CALL SWGTXT (ID_Quit, 'STOP')
   !
   !------------------------------------------------------------------------
   CALL SETXID(ID_DRAW,'WIDGET') ! sets the active draw window
      CALL PAGE (NxDraw, NyDraw)
      CALL METAFL('XWIN')  ! type of window
      CALL DISINI()
      !Call RestoreConf(0)  ! Restores, initiates values widgets, snd makes plot
      !
   CALL SETXID(0,'NONE') ! releases the draw window
   !
   !If(NLongTracksMax.Gt.0) Then
      IW_Tr=2
      Win2Y=850   !=19 cm; If value exceeds a screen height of 19cm, it is cut to this size
      PageTrY=3000. ! About the minimum to cover the maximal window height, larger valeus scale down plots
      Aspect=6./4. ! height/width
      Win2X=Win2Y/Aspect   ! If value exceeds a screen height of 19cm, it is cut to this size
      call window(100, 000, Win2X, Win2Y) ! winsiz(width, height) sets the internal resolution/canvas size
      !CALL WINDOW (NX, NY, NW, NH)
      !  NX, NY 	are the screen coordinates of the upper left corner.
      !  NW, NH 	are the width and height of the client area of the graphics window in screen coordinates. The client area defines the size of the plot.
      PageTrX=PageTrY/Aspect
      CALL pagwin(PageTrX, PageTrY)
      CALL OPNWIN(IW_Tr)
      CALL PAGERA()
      CALL MESSAG('This is Window IW_Tr', 100, 100)
      ! Just for testing:
      CALL HIDWIN(IW_Tr, 'YES')
   !EndIf
   !
   Call RestoreConf(0)  ! Restores, initiates values widgets, snd makes plot
   !
   !   CALL DISFIN()
   CALL WGFIN()
   !
   ! If(NLongTracksMax.Gt.0) &
      CALL CLSWIN (IW_Tr) 	
   !
   write(*,*) 'Before calling DISFIN'
   CALL WINMOD ('NONE')
   CALL DISFIN()
   write(*,*) 'After calling DISFIN'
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
   SourcTotNr=SourcTotNr_Z
   RA(1:4,1:SourcTotNr) = RA_Z(1:4,1:SourcTotNr)
   IPerm(1:SourcTotNr)=IPerm_Z(1:SourcTotNr)
   SrcI20_r(1:SourcTotNr)=SrcI20_Z(1:SourcTotNr)
   !write(2,"(A,3(2F9.3,2x),A,2F10.4,A)") 'RefineSelect, final NEhtBB=', NEhtBB(1:6),'[km]', xyztBB(7:8),' [ms]'
   !flush(2)
   If( Allocated(RA_Res) ) Then
      DeAllocate(RA_Res, SrcI20_Res, IPerm_Res)
      DeAllocate(RA_Z, SrcI20_Z, IPerm_Z, SrcChi2_Z, SrcISpr_Z)
      DeAllocate(MyCol, MySz)
      If(PolarAna) Then
            DeAllocate( SrcPZen_Z, SrcPAzi_Z, SrcWidth_Z, Stk_NEh_Z )
      EndIf
   EndIf
   !
   write(2,*) '=================== End of ReFineSlct ==============='
   !
   Return
END Subroutine ReFineSlct

SUBROUTINE MyFig()
! All cuts are applied and main display is redrawn
   Use constants, only : dp!, CI, pi, c_l
   USE DISLIN
   USE DS_Screens, only : ID_DRAW, NxDraw, NyDraw
   USE DS_Screens, only : Variables, N_Varibl, Panes, N_panes, AxisLength
   USE DS_Screens, only : ID_color, ID_ColorScl, CL1, ID_ColorTbl, ClrMin, ClrMax, I_color, LowerLimColor, MyCol
   USE DS_Screens, only : ID_Size, ID_SizeScl, Sz1, ID_SizeTbl, SzMin, SzMax, I_Size, LowerLimSize, MySz
   USE DS_Screens, only : tNEhBB, RA_Res, SourcTotNr_Res, IPerm_Res, SrcI20_Res
   USE DS_Screens, only : RA_Z, SourcTotNr_Z, SrcI20_Z, SrcChi2_Z, SrcISpr_Z, IPerm_Z
   IMPLICIT NONE
   INTEGER :: ID
   Real(dp) :: Range
   Integer :: BorderX, BorderY, I_win
   !
!   Call ReApplySSC(SourcTotNr_Res, RA_Res, IPerm_Res, SrcI20_Res, &
!               SourcTotNr_Z, RA_Z, IPerm_Z, SrcI20_Z)
   If(SourcTotNr_Z.lt.1) Then
      CALL SELWIN(1)
      CALL HEIGHT(100)
      CALL MESSAG ('No sources pass selection', NxDraw/4, NyDraw/2)
      CALL HEIGHT(30)
      CALL SELWIN(1)
      return
   EndIf
   !
   !   CALL DISINI()
   CALL SELWIN(1)
   CALL ERASE()   ! clean the screen
   CALL PAGERA()  ! plots a border around the page.
   CALL HWFONT()
   !
   !If(PlotTracks.ge.1) Then
   !Write(2,*) '!MyFig, after Call ReApplySSC'
   !Flush(2)
   Call MyTrackFind!(ID)
   !
   CALL SELWIN(1)
   !EndIf
   !Write(2,*) '!MyFig, after Call MyTrackFind'
   !Flush(2)
   !
   !Now update the necessary widgets for the newly cut values
   CALL GWGLIS(ID_color,I_color)   ! 'ID_LIS' is the ID of a particular list widget, and 'ISEL' is the selected item
   !
!2            'Intensity(I20)         ', &
!2            'Intensity:log(I20)         ', &
!3            'Chi^2                  ', &
!4            'Ivol                   ', &
   select case (I_color)
   case (2) ! time
      MyCol(1:SourcTotNr_Z)=SrcI20_Z(1:SourcTotNr_Z)
      ! Slide bar sets lower limit on color values
      !LowerLimColor=+1
      !CALL SWGSCL(ID_ColorScl, 0.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (3) ! time
      MyCol(1:SourcTotNr_Z)=log10( SrcI20_Z(1:SourcTotNr_Z) )
      !LowerLimColor=+1
      !CALL SWGSCL (ID_ColorScl, 0.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (4) ! chi^2
      MyCol(1:SourcTotNr_Z)=SrcChi2_Z(1:SourcTotNr_Z)
      !LowerLimColor=-1  ! sets upper limit
      !CALL SWGSCL (ID_ColorScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (5) ! I_vol or sigma_h
      MyCol(1:SourcTotNr_Z)=SrcISpr_Z(1:SourcTotNr_Z)
      !LowerLimColor=-1  ! sets upper limit
      !CALL SWGSCL (ID_ColorScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (6) ! 1/chi^2
      MyCol(1:SourcTotNr_Z)=1/SrcChi2_Z(1:SourcTotNr_Z)
      !LowerLimColor=-1  ! sets upper limit
      !CALL SWGSCL (ID_ColorScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (7) ! 1/I_vol or sigma_h
      MyCol(1:SourcTotNr_Z)=1/SrcISpr_Z(1:SourcTotNr_Z)
      !LowerLimColor=-1  ! sets upper limit
      !CALL SWGSCL (ID_ColorScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case default
      MyCol(1:SourcTotNr_Z)=RA_Z(1,1:SourcTotNr_Z)
      !ClrMin=RA_Z(1,1)
      !ClrMax=RA_Z(1,SourcTotNr_Z)  ! assume timeordering of the sources
      !LowerLimColor=0
      !CALL SWGSCL (ID_ColorScl, 0.5d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   end select
   ClrMin=MINVAL( MyCol(1:SourcTotNr_Z) )
   ClrMax=MAXVAL( MyCol(1:SourcTotNr_Z) )
   Range=ClrMax-ClrMin + 1.e-6
   !write(2,*) '!I_color:', I_color, ClrMin, ClrMax
   CALL SWGTBS (ID_ColorTbl, trim(CL1(I_color)), 1, 2, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBF (ID_ColorTbl, ClrMin, 3, 1, 1, 'VALUE')  !  CALL SWGTBF (ID, XVAL, NDIG, IROW, ICOL, COPT)
   CALL SWGTBF (ID_ColorTbl, ClrMax, 3, 1, 3, 'VALUE')  !  CALL SWGTBF (ID, XVAL, NDIG, IROW, ICOL, COPT)
   MyCol(1:SourcTotNr_Z)=(MyCol(1:SourcTotNr_Z)-ClrMin)/Range
   !
   ! Select item for sizing
   CALL GWGLIS(ID_Size,I_Size)   ! Select item for sizing !'ID_LIS' is the ID of a particular list widget, and 'ISEL' is the selected item
   select case (I_Size)
   case (2) ! time
      MySz(1:SourcTotNr_Z)=SrcI20_Z(1:SourcTotNr_Z)
      ! Slide bar sets lower limit on Size values
      !LowerLimSize=+1
      !CALL SWGSCL (ID_SizeScl, 0.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (3) ! time
      MySz(1:SourcTotNr_Z)=log10( SrcI20_Z(1:SourcTotNr_Z) )
      !LowerLimSize=+1
      !CALL SWGSCL (ID_SizeScl, 0.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (4) ! chi^2
      MySz(1:SourcTotNr_Z)=SrcChi2_Z(1:SourcTotNr_Z)
      !LowerLimSize=-1  ! sets upper limit
      !CALL SWGSCL (ID_SizeScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (5) ! I_vol or sigma_h
      MySz(1:SourcTotNr_Z)=SrcISpr_Z(1:SourcTotNr_Z)
      !LowerLimSize=-1  ! sets upper limit
      !CALL SWGSCL (ID_SizeScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (6) ! 1/chi^2
      MySz(1:SourcTotNr_Z)=1/SrcChi2_Z(1:SourcTotNr_Z)
      !LowerLimSize=-1  ! sets upper limit
      !CALL SWGSCL (ID_SizeScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case (7) ! 1/I_vol or sigma_h
      MySz(1:SourcTotNr_Z)=1/SrcISpr_Z(1:SourcTotNr_Z)
      !LowerLimSize=-1  ! sets upper limit
      !CALL SWGSCL (ID_SizeScl, 1.d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
   case default
      MySz(1:SourcTotNr_Z)=0.2   ! fixed size
      SzMin=0.
      SzMax=1.
      !CALL SWGSCL (ID_SizeScl, 0.5d0) ! changes the value of a scale widget, and the value of scrollbars at draw widgets.
      !LowerLimSize=0    ! No cut when =0
   end select
   SzMin=MINVAL( MySz(1:SourcTotNr_Z) )
   SzMax=MAXVAL( MySz(1:SourcTotNr_Z) )
   Range=SzMax-SzMin + 1.e-6
   CALL SWGTBS (ID_SizeTbl, trim(Sz1(I_Size)), 1, 2, 'VALUE')  ! sets character values and options for single table cells.
   CALL SWGTBF (ID_SizeTbl, SzMin, 3, 1, 1, 'VALUE')  !  CALL SWGTBF (ID, XVAL, NDIG, IROW, ICOL, COPT)
   CALL SWGTBF (ID_SizeTbl, SzMax, 3, 1, 3, 'VALUE')  !  CALL SWGTBF (ID, XVAL, NDIG, IROW, ICOL, COPT)
   MySz(1:SourcTotNr_Z)=(MySz(1:SourcTotNr_Z)-SzMin)/Range
   !
   CALL MESSAG ('Number of sources=', 200, 50)
   CALL NUMBER (SourcTotNr_Z*1.d0, 0, 700, 50)
   Variables(1)='time [ms]'
   Variables(2)='Northing [km]'
   Variables(3)='Easting [km]'
   Variables(4)='Altitude [km]'
   N_Varibl=4
   !
   !AxisLength=1200
   borderX=(NxDraw- 2*AxisLength)/3
   borderY=(NyDraw- 2*AxisLength)/3
   Panes(1:4,1)=(/3,borderX,2,borderY/)
   Call MySubFig(1) !   (3, 'Easting [km]',200, 2,'Northing [km]',200)
   Panes(1:4,2)=(/3,borderX,4,2*borderY+AxisLength/)
   Call MySubFig(2) !   (3, 'Easting [km]',200, 4,'Altitude [km]',1300)
   Panes(1:4,3)=(/4,2*borderX+AxisLength,2,borderY/)
   Call MySubFig(3) !   (4,'Altitude [km]',1300, 2,'Northing [km]',200)
   Panes(1:4,4)=(/1,2*borderX+AxisLength,4,2*borderY+AxisLength/)
   Call MySubFig(4) !   (1,'time [ms]',1300, 4,'Altitude [km]',1300)
   N_panes=4
   !   CALL DISFIN()
   !--
   RETURN
END SUBROUTINE MyFig

SUBROUTINE MySubFig(IPane)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : RA_Z, SourcTotNr_Z, tNEhBB, AxisLength, NyDraw
   USE DS_Screens, only : Variables, Panes, N_panes, MyCol, MySz !, PlotTracks
   Use DS_Select, only : t_offset
   Use TrackConstruct, only : LeaderPos
   Use TrackConstruct, only : LongTrackNr, TrackENr, TrackE, TrackLenMax !
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: IPane
   Integer, Parameter :: NMRK=0, LTYP=0, LWIDTH=40
   INTEGER :: XOffset,YOffset,Ix,Iy
   INTEGER :: I, j, i_track, k
   Real(dp) :: Xmax,Xmin, YMax, YMin, XL(TrackLenMax), YL(TrackLenMax)
   Real(dp) :: Xlow,Xstep,Xhi,Ylow,Ystep,Yhi
   Integer :: NXdec, NYdec,NUnit, NHSYM
   Real(dp) :: UnitVecX(2),UnitVecy(2), SizeFactor=3.d0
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
   !write(2,*) '!MySubFig, unitvectortest',NUnit,i,j,'"',Variables(Ix)(i-4:i),'"',Variables(Iy)(j-4:j),'"'
   !write(2,*) '!MySubFig, UnitVec',UnitVecX(1:2),UnitVecy(1:2)
   !Flush(2)
   !
   !CALL HWFONT()
   !CALL TITLIN('N-E',1) ! up to four lines of text used for axis system titles
   !CALL VKYTIT (-100) 	! space between titles and axis systems ??
   !CALL LINESP (0.1d0) 	! spacing between title and legend lines ??
   CALL HEIGHT(30)
   CALL AXSPOS(XOffset,NyDraw-YOffset) ! Higher second number puts graph lower
   !Write(*,*) '!Offsets:', XOffset,NyDraw-YOffset
   ! screen low left=(0,NyDraw) up right=(NxDraw,0)
   CALL AXSLEN(AxisLength,AxisLength)   ! defines the size of an axis system.
   CALL TICKS(2,'X') ! define the number of ticks between axis labels, Default: (2, 'XYZ').
   !CALL MYLAB ('X-axis', 2, 'X')
   CALL NAME (Variables(Ix), 'X')  ! defines axis titles
   CALL LABELS ('FLOAT', 'XYZ')
   CALL NAMDIS (10, 'XYZ')    ! distance between axis names and labels
   CALL LABTYP ('HORI', 'X')
   !CALL AXENDS ( 'NOLAST', 'X')
   !CALL LABDIG (Ndec, 'XYZ') ! number of digits after the decimal point
   CALL LABDIG (NXdec, 'X') ! number of digits after the decimal point
   CALL LABDIG (NYdec, 'Y') ! number of digits after the decimal point
   !CALL MYLAB ('Northing', 2, 'Y') ! ????????????????
   CALL NAME (Variables(Iy), 'Y')  ! defines axis titles
   CALL LABTYP ('VERT', 'Y')
   CALL GRAF(Xmin,Xmax,Xlow,Xstep,YMin,YMax,Ylow,Ystep)
      !Write(2,*) '!MySubFig: LongTrackNr=',LongTrackNr
      If( (LongTrackNr.gt.0) ) Then
         CALL INCMRK (NMRK) 	! NMRK = 0 	means that CURVE connects points with lines.
         Call LINTYP (LTYP) ! =0 solid lines
         CALL LINWID (LWIDTH) 	
         Do i_Track=1,LongTrackNr
            !Write(2,*) '!MySubFig: i_Trackr=',i_Track,TrackENr(i_track)
            !Flush(2)
            Call SetDiscrColorPastel(i_Track)
            Do k=1,TrackENr(i_track)
               xL(k) = LeaderPos(Ix,k,i_track)
               yL(k) = LeaderPos(Iy,k,i_track)
            EndDo
!  INCMRK determines if CURVE plots lines or symbols.
!  When plotting several curves, attributes such as colour and line style can be changed automatically by DISLIN or directly by the user.
!  The routine CHNCRV defines which attributes are changed automatically.
!  The routines COLOR or SETCLR are used to define colours,
!        SOLID, DOT, DASH, CHNDOT, CHNDSH, DOTL, DASHM and DASHL to define line styles
!        and MARKER to define symbols plotted with the routine CURVE.
!  Different data interpolation methods can be chosen with POLCRV, Default: CPOL = 'LINEAR'.
            !write(*,*) '!MySubFig, Before curve ', i_track, IPane
            CALL CURVE (xL, yL, TrackENr(i_track))
            !write(*,*) '!MySubFig, after curve '
         EndDo
         CALL LINWID (5) 	
         CALL COLOR ('FORE')
      EndIf
      !
      If(NUnit.eq.2) CALL CURVE (UnitVecX, UnitVecY, NUnit)
      !
      Do j=1,SourcTotNr_Z ! RA(1,j)
         Call SetMyColor( MyCol(j) )
         NHSYM=NINT( 20*(1+ SizeFactor*MySz(j)) )
         CALL HSYMBL (NHSYM) 	!  size of symbols in plot coordinates. Default: NHSYM = 35
         CALL RLSYMB (15, RA_Z(Ix,j), RA_Z(Iy,j))   ! plots a symbol where the centre is specified by user coordinates.
      EndDo
      CALL COLOR('FORE')  ! reset color
      !CALL LEGEND(CBUF,7)
      !CALL HEIGHT(50)
      !CALL TITLE()
   CALL ENDGRF()
   RETURN
END SUBROUTINE MySubFig

SUBROUTINE MyZoom (ID)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : ID_DRAW, NyDraw, Panes, N_panes, AxisLength, tNEhBB
   USE DS_Screens, only : TrackDetail
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Integer :: NX1, NY1, NX2, NY2,i, pan1
   Real(dp) :: PltScale,X, Y
   !
   CALL SELWIN(1)
   !CALL SWGATT (ID, 'ACTIVE', 'STATUS')
   CALL SWGFGD (ID, 1.d0, 0.d0, 0.d0)  ! CALL SWGFGD (ID, XR, XG, XB)
   !
   If(TrackDetail) Then
      Call TrackDef(ID)
   Else
      CALL CSRREC (NX1, NY1, NX2, NY2)    ! starts with left mouse, stops when left is released, draws square box
      !write(2,*) '!MyZoom:',NX1, NY1, NX2, NY2
      !flush(2)
      pan1=0
      Call FindPane(Nx1, Ny1, Pan1, X, Y)
      If(Pan1.eq.0) goto 99
      ! get limits in plot frame
      NX1=NX1-Panes(2,Pan1)
      NX2=NX2-Panes(2,Pan1)
      NY1=NyDraw-Ny1-Panes(4,Pan1)
      NY2=NyDraw-Ny2-Panes(4,Pan1)
      If(Nx1.gt.Nx2) then
         i=Nx1
         Nx1=Nx2
         Nx2=i
      EndIf
      If(Ny1.gt.Ny2) then
         i=Ny1
         Ny1=Ny2
         Ny2=i
      EndIf
      !Write(2,*) 'Zoom level for', Pan1,'=',Nx1,Ny1,Nx2,Ny2
      !Set new bounding box
      !Write(2,*) 'Old BBx:',tNEhBB(1,Panes(1,Pan1)),tNEhBB(2,Panes(1,Pan1)),tNEhBB(1,Panes(3,Pan1)),tNEhBB(2,Panes(3,Pan1))
      PltScale=( tNEhBB(2,Panes(1,Pan1)) - tNEhBB(1,Panes(1,Pan1)) )/AxisLength
      tNEhBB(2,Panes(1,Pan1))=tNEhBB(1,Panes(1,Pan1))+ PltScale*Nx2
      tNEhBB(1,Panes(1,Pan1))=tNEhBB(1,Panes(1,Pan1))+ PltScale*Nx1
      PltScale=( tNEhBB(2,Panes(3,Pan1)) - tNEhBB(1,Panes(3,Pan1)) )/AxisLength
      tNEhBB(2,Panes(3,Pan1))=tNEhBB(1,Panes(3,Pan1))+ PltScale*Ny2
      tNEhBB(1,Panes(3,Pan1))=tNEhBB(1,Panes(3,Pan1))+ PltScale*Ny1
      !CALL SWGATT (ID, 'INACTIVE', 'STATUS')
      write(2,*) '!MyZoom calling ZoomCheck'
      Call  ZoomCheck()
      !Call  MyFig()
      !
   EndIf
   !
99 continue
   CALL SWGFGD (ID, 0.d0, 1.d0, 0.d0)  ! CALL SWGFGD (ID, XR, XG, XB)
   !
   return
End SUBROUTINE MyZoom

SUBROUTINE ZoomCheck()
   Use constants, only : dp!, CI, pi, c_l
   USE DISLIN
   USE DS_Screens, only : tNEhBB, ID_tbl, NxDraw, NyDraw
   USE DS_Screens, only : RA_Res, SourcTotNr_Res, IPerm_Res, SrcI20_Res
   USE DS_Screens, only : SourcTotNr_Z, RA_Z, SrcI20_Z, IPerm_Z
   IMPLICIT NONE
   Real(dp) :: tNEhBBold(1:2,1:4)
   !
   CALL GWGTBL (ID_tbl, tNEhBBold(1,1:4), 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL GWGTBL (ID_tbl, tNEhBBold(2,1:4), 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL SWGTBL (ID_tbl, tNEhBB(1,1:4), 4, 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
   CALL SWGTBL (ID_tbl, tNEhBB(2,1:4), 4, 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
   Call ReApplySSC(SourcTotNr_Res, RA_Res, IPerm_Res, SrcI20_Res, &
               SourcTotNr_Z, RA_Z, IPerm_Z, SrcI20_Z)
   If(SourcTotNr_Z.lt.1) Then
      CALL SELWIN(1)
      CALL HEIGHT(100)
      CALL MESSAG ('No sources pass Bounding Box', NxDraw/4, NyDraw/4)
      CALL HEIGHT(30)
      CALL SELWIN(1)
      CALL SWGTBL (ID_tbl, tNEhBBold(1,1:4), 4, 4, 2,  'COLUMN')   !  passes an array of floating point values to a table widget.
      CALL SWGTBL (ID_tbl, tNEhBBold(2,1:4), 4, 4, 3,  'COLUMN')   !  passes an array of floating point values to a table widget.
      Call ReApplySSC(SourcTotNr_Res, RA_Res, IPerm_Res, SrcI20_Res, &
               SourcTotNr_Z, RA_Z, IPerm_Z, SrcI20_Z)
   Else
      write(2,*) '!ZoomCheck calling MyFig'
      Call  MyFig()
   EndIf
   !
   Return
End SUBROUTINE ZoomCheck
