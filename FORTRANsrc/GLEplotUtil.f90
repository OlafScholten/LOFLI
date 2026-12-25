Module GLEplots
   use DataConstants, only : ProgramFolder, UtilitiesFolder, FlashFolder, FlashName, Windows
   use DataConstants, only : OutFileLabel, DataFolder
   use DataConstants, only : RunMode ! 1=Explore; 2=Calibrate; 3=Impulsive imager; 4=Interferometry
   use DataConstants, only : PltF ! Folder where plots are stored
   implicit none
Contains
Subroutine GLEplotControl(PlotType, PlotName, PlotDataFile, SpecialCmnd, Submit, Bckgr, CleanPlotFile)
   character(LEN=*), intent(in), optional :: PlotType, PlotName, PlotDataFile, SpecialCmnd, Bckgr, CleanPlotFile
   Logical, intent(in), optional :: Submit
   Character(len=40), save :: BatchFile=''
   character*100 :: shellin
   Integer :: i,N,nxx
   !Character(len=19), parameter :: CallGLE='call GLE -d pdf -o '  ! space at end is important
   !Character(len=5), parameter :: PJ='.pdf ' ! space at end is important
   !Character(len=12), parameter :: CallGLE='call GLE -o '  ! space at end is important
   Character(len=26), parameter :: CallGLE='call GLE -d jpg -r 300 -o '  ! space at end is important
   Character(len=5), parameter :: PJ='.jpg ' ! space at end is important
   logical :: is_open
   !
   !inquire(unit=10, opened=itsopen)  ; if ( itsopen ) then okay  ; logical itsopen
   If(BatchFile.eq. '' .and. (present(PlotType) .or. present(SpecialCmnd))) Then  ! Open unit 10
      SELECT CASE (MOD(RunMode,10))  ! 1=Explore; 2=Calibrate; 3=Impulsive imager; 4=Interferometry
         CASE(0)  ! RFI-Mitigation
            BatchFile='Afig-RFIM'//trim(OutFileLabel)  ! Automatic Run of GLE -
         CASE(1)  ! Explore
            BatchFile='Afig-Expl'//trim(OutFileLabel)  ! Automatic Run of GLE -
         CASE(2)  ! Calibrate
            BatchFile='Afig-Cal'//trim(OutFileLabel)
         CASE(3)  ! Impulsive Imager
            BatchFile='Afig-ImpIm'//trim(OutFileLabel)
         CASE(4)  ! Interf Imager TRID
            BatchFile='Afig-Intf'//TRIM(OutFileLabel)
         CASE(5)  ! TrackScatter; Impulsive imager
            BatchFile='AImp'//trim(OutFileLabel)
         CASE(6)  ! InterfSelect; TRID imager
            BatchFile='ATRID'//trim(OutFileLabel)
         CASE(7)  ! InterfSelect; TRID imager
            BatchFile='Afig-FldCal'//trim(OutFileLabel)
         CASE(8)  ! PeakInterferometry
            BatchFile='Afig-ATRID'//trim(OutFileLabel)
         CASE(9)  ! PeakInterferometry
            BatchFile='Afig-MDD'//trim(OutFileLabel)
         CASE DEFAULT
            write(2,*) 'not a foreseen plotting RunMode:',RunMode
            write(*,*) 'not a foreseen plotting RunMode:',RunMode
            stop
      End SELECT
      If(windows) then
         OPEN(UNIT=10,STATUS='REPLACE',ACTION='WRITE',FILE='RunGLEplots.bat')
         pltf='plots\'
         Call EXECUTE_COMMAND_LINE("mkdir  "//'plots', WAIT=.true., EXITSTAT=nxx, CMDSTAT=i) ! Check If PlotsFolder exists, otherwise create
         !Write(10,"(7(A,/) )") 'call ../ShortCuts.bat'  ! define the proper shortcuts; not needed here
!set UtilDir=%LL_Base%\GLEsrc\
!set FlashFolder=%cd%
!echo UtilDir= %UtilDir%
!echo FlashFolder= %cd%
!
      Else
         Open(UNIT=10,STATUS='unknown',ACTION='WRITE',FILE=TRIM(BatchFile)//'.sh')   ! It is assumed that this scipt is launched in the FlashFolder
         Call EXECUTE_COMMAND_LINE("mkdir -v  "//'plots', WAIT=.true., EXITSTAT=nxx, CMDSTAT=i)
 !        Write(10,"(7(A,/) )") &
 !           '#!/bin/bash', &
 !           !  '#!/bin/bash -v', &
 !           '#','#' , 'source  ${LL_Base}/ShortCuts.sh', 'set -x'     ! ,  'FlashFolder=$(pwd)',  'ProgramDir="/home/olaf/LMA-fit/LMA2019/program"'
      EndIf
      If(nxx.eq.0 .and. i.eq.0) then
         write(2,*) "Created folder: ",pltf
      Else
         write(2,*) 'folder "',pltf,'" probably existed already'
      EndIf
   EndIf
   !write(2,*) '!GLEplotControl, pltf=',pltf
   !inquire(unit=10, opened=is_open)   !
   !write(2,*) '!GLEplotControl; >BatchFile="',Trim(BatchFile),'" is_open', is_open
   If(BatchFile.eq. '') Return
   !
   If(present(PlotType)) Then  ! PlotName, PlotDataFile
      !PlotDataFile='files/AmplFit'//trim(datafile(1))//TRIM(OutFileLabel)//TRIM(extension)
      !PlotName=trim(datafile(1))//TRIM(extension)//TRIM(OutFileLabel)//'AmplFit'
      If(Windows) Then
         If(present(Bckgr)) Then
            Write(10,"(A)") CallGLE//pltf//trim(PlotName)//PJ//TRIM(UtilitiesFolder)//trim(PlotType)//".gle "&
                  //'"'//TRIM(FlashFolder)//trim(PlotDataFile)//'"'//' "'//TRIM(FlashFolder)//trim(Bckgr)//'"'
         Else
            N=LEN_TRIM(PlotDataFile)
            shellin=' '
            shellin(1:N)=PlotDataFile(1:N)
            Do i=2,N-1
               If(PlotDataFile(i:i).eq.' ') Then
                  shellin(i:i+2)='" "'
                  shellin(i+3:i+2+N-i)=PlotDataFile(i+1:N)
                  exit
               EndIf
            EndDo
            Write(10,"(A)") CallGLE//pltf//trim(PlotName)//PJ//TRIM(UtilitiesFolder)//trim(PlotType)//".gle "&
                  //'"'//TRIM(FlashFolder)//trim(shellin)//'"'
            !write(2,*) 'CallGLE= "',CallGLE,'"'
            !write(2,*) 'PlotName//PJ= "',trim(PlotName)//PJ,'"'
            !"call GLE -d pdf -o "//trim(PlotName)//".pdf "//TRIM(UtilitiesFolder)//trim(PlotType)//".gle "&
            !      //'"'//TRIM(FlashFolder)//trim(PlotDataFile)//'"'
         EndIf
      Else
         If(present(Bckgr)) Then
            Write(10,"(A)") &
            "gle -d pdf -o "//pltf//trim(PlotName)//".pdf "//TRIM(UtilitiesFolder)//trim(PlotType)//".gle "&
                  //TRIM(FlashFolder)//TRIM(PlotDataFile)//' '//TRIM(FlashFolder)//trim(Bckgr) !//'"'
            !write(2,*) '!GLEplotControl; Backgr"',trim(PlotName)//".pdf ",'"'
         Else
            Write(10,"(A)") &
            "gle -d pdf -o "//pltf//trim(PlotName)//".pdf "//TRIM(UtilitiesFolder)//trim(PlotType)//".gle "&
                  //TRIM(FlashFolder)//TRIM(PlotDataFile)
            !write(2,*) '!GLEplotControl; PlotType"',trim(PlotName)//".pdf ",'"'
         EndIf
         !If((PlotType.eq.'InterfContour') .or. (PlotType.eq.'EIContour') ) then
         !   write(10,"('rm ',A,'{*-cvalues.dat,*-clabels.dat,*-cdata.dat}')") TRIM(DataFolder)
         !   !write(10,"('rm ',A,'{*.z}')") TRIM(DataFolder)
         !   !write(10,"('rm ',A,'{*SpecWin_*.csv,*IntfTrack_*.csv,*Interferometer*.csv,*_EISpec*.csv}')") &
         !   !            TRIM(DataFolder)//trim(OutFileLabel)
         !EndIf
      EndIf
   EndIf
   !
   If(present(SpecialCmnd)) Then  ! PlotName, PlotDataFile
      If(.not. Windows) Then
         write(10,"(A)") trim(SpecialCmnd)
      EndIf
      !write(2,*) '!GLEplotControl; Special"',trim(SpecialCmnd),'"'
   EndIf
   !
   If(present(CleanPlotFile)) Then  ! PlotName, PlotDataFile
      If(Windows) Then
        write(10,"('del files\',A)") TRIM(CleanPlotFile)
      Else
        write(10,"('rm files/',A)") TRIM(CleanPlotFile)
      EndIf
      !write(2,*) '!GLEplotControl; Clean"',TRIM(CleanPlotFile),'"'
   EndIf
   !
   Flush(unit=10)
   !
   If(present(Submit)) Then
      If(Submit) Then
         If(windows) then
            If(RunMode.eq.5) Then
              write(10,"('del files\*_STD-*.plt')")
              write(10,"('del files\AmplFit*.plt')")
              !write(10,"('del files\*_bin_1.plt')")
            EndIf
            Close(unit=10)
            shellin = 'RunGLEplots.bat'
            CALL system(shellin)
            !write(2,*) 'system command submitted'
            Write(2,*) 'GLE should be running now'
         Else
            If(RunMode.eq.2) Then
              write(10,"('rm ',A,'{LOFAR_Corr*.dat,CCPeakPhase*.dat}')") TRIM(DataFolder)
              write(10,"('rm ',A,'{LOFAR_Time*.dat,LOFAR_Freq*.dat}')") TRIM(DataFolder)
            !ElseIf(RunMode.eq.5) Then
            !  write(10,"('rm ',A,'*_STD-*.plt')") TRIM(DataFolder)
            !  write(10,"('rm ',A,'AmplFit*.plt')") TRIM(DataFolder)
            !  write(10,"('rm ',A,'*_bin_1.plt')") TRIM(DataFolder)
            EndIf
            Close(unit=10)
            shellin = 'chmod 755 '//TRIM(BatchFile)//'.sh'
            CALL system(shellin)
            !shellin = 'nohup ./'//TRIM(BatchFile)//'.sh  >'//TRIM(BatchFile)//'.log 2>&1  & '
            !stop '@GLEplotControl'
            shellin = 'source ./'//TRIM(BatchFile)//'.sh'
            CALL system(shellin)
            shellin = 'rm  '//TRIM(BatchFile)//'.sh'
            CALL system(shellin)
            Write(2,*) TRIM(BatchFile)//'.sh  is removed and plots have been made'
         EndIf
         BatchFile=''
      EndIf
   EndIf
   !inquire(unit=10, opened=is_open)   !
   !write(2,*) '!GLEplotControl; <BatchFile="',Trim(BatchFile),'" is_open', is_open
!      Call EXECUTE_COMMAND_LINE("mkdir -v  "//'files/'//TRIM(Folder) , WAIT=.true., EXITSTAT=nxx, CMDSTAT=i)
!      If(nxx.eq.0 .and. i.eq.0) then
!         write(2,*) "Created folder: ",'files/'//TRIM(Folder)
!      Else
!         write(2,*) 'folder "files/', TRIM(Folder),'/" probably existed already'
!      EndIf
   !
   Return
End Subroutine GLEplotControl

End Module GLEplots
