MODULE DS_Screens
   Use constants, only : dp
   IMPLICIT NONE
   INTEGER, PARAMETER :: NLong=2970, NShort=2100
   Integer :: IW_Tr ! Handle to second window
   INTEGER :: ID_LIS,ID_DRAW   ! Handles to widgets (Handle ID=HID)
   INTEGER ::  ID_tbl, id_I20, ID_chi, ID_IVol, ID_BUT_Zoom, ID_BUT_RePlt, ID_BUT_Delete   ! Handles to widgets (Handle ID=HID)
   INTEGER :: ID_Save, ID_Restore, Id_Okay, Id_Quit, Id_GLE
   CHARACTER (LEN=512) :: CLIS_Restore
   !
   Integer :: PageTrX, PageTrY, NxTrDraw
   INTEGER :: id_TrMD, id_TrW, id_TrAW, id_TrTW, id_TrMN, ID_TrDRAW, ID_TrConstr, ID_BUT_Tracks, id_Trdt, id_TrDef
   CHARACTER (LEN=512) :: CLIS_Tracks
   Logical :: TrackDetail=.false.
   !
   Integer :: ID_ColorScl, ID_color, ID_ColorTbl, I_color, LowerLimColor
   Real(dp) :: ClrMin, ClrMax
   Real(dp), Allocatable  :: MyCol(:)
   !
   Integer :: ID_SizeScl, ID_Size, ID_SizeTbl, I_Size, LowerLimSize
   Real(dp) :: SzMin, SzMax
   Real(dp), Allocatable  :: MySz(:)
   !
   Integer :: NxDraw, NyDraw ! size of page for drawings
   INTEGER, PARAMETER :: NPROJ=14
   Integer :: Panes(4,NPROJ), N_panes
   Integer, parameter :: AxisLength=1200
   !
   !     _Res : from the most recent restore or initiation
   !     _Z : as used in the most recent plot
   !           Derived by applying Zoom (and cuts) to _Res
   Real(dp) :: tNEhBB(2,4)
   !Real(dp) :: SMPowCut_max, RMS_ns_MIN, IntensSpread_MIN
   Integer :: SourcTotNr_Res, SourcTotNr_Z, N_varibl
   Real(dp), Allocatable  :: RA_Z(:,:), RA_Res(:,:)
   Real, Allocatable  :: SrcPZen_Z(:), SrcPAzi_Z(:), SrcI20_Z(:), SrcChi2_Z(:), SrcISpr_Z(:)
   Real, Allocatable  :: SrcI20_Res(:)
   Complex, Allocatable  :: Stk_NEh_Z(:,:)
   Integer, Allocatable :: IPerm_Res(:), IPerm_Z(:), SrcWidth_Z(:)
   Character(len=20) :: Variables(NPROJ)  ! axis labels
   Character(Len=150) :: PlotImage
   INTEGER, PARAMETER :: NMrkOpt=8
   CHARACTER (LEN=38), DIMENSION (NMrkOpt) :: Sz1, &
    CL1 = (/'time                 ', &  ! only for color
            'Intnsty:I20          ', &
            'Intnsty:log(I20)     ', &
            'Chi^2                ', &
            'Ivol                 ', &
            '1/Chi^2              ', &
            '1/Ivol               ', &
            '                     '/)
END MODULE DS_Screens

MODULE DS_SavedConf
   ! Saved configurations
   Integer, parameter  :: SavConf_Max=10
   Real*8 :: Wtr_Sav(0:SavConf_Max)  ! weighting of new source location for track definition
   Real*8 :: Aweight_Sav(0:SavConf_Max) ! Determines importance of amplitude in weighting new point for track (=0 is not important)
   Real*8 :: MaxTrackDist_Sav(0:10) ! maximal distance from trackhead
   Real*8 :: TimeWin_Sav(0:10)   !  Time window for track smoothing
   Real*8 :: SMPowCut_Sav(0:SavConf_Max)
   Real*8 :: RMS_ns_Sav(0:SavConf_Max)
   Real*8 :: IntensSpread_Sav(0:SavConf_Max)
   Real*8 :: tNEhBB_Sav(2,4,0:SavConf_Max)
   Real*8 :: dt_MTL_SAV(0:SavConf_Max)
   Character(Len=150) :: PreDefTrackFile_SAV(0:SavConf_Max)
   Integer :: LongTrack_Min_Sav(0:SavConf_Max)
   Integer :: SourcTotNr_Sav(0:SavConf_Max)
   Integer :: N_SavConf
End MODULE DS_SavedConf
