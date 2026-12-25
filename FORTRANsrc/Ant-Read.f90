Subroutine AntennaRead(i_chunk,SourceGuess, AntReadErr)
!  v18 : Normalization is changed
    ! Convention for i_ant
    ! i_ant runs from 1 till  Ant_nr(i_chunk), a sequential number for all antennas for which there are data in this chunk
    !
    ! Ant_IDs(i_ant, i_chunk) gives the antenna ID [1,94]
    ! Ant_Stations(i_ant, i_chunk)=Station_ID  is ID number for the stations =10*LOFAR-ID + (0 for LBA .or. 1 for HBA)
    !    This will distinguish HBA and LBA
    !    MODULO(Unique_StatID,10)  Gives the LOFAR-ID of the combined LBA-HBA station
    !    MOD(Unique_StatID,10)  Gives the antenna type; 0 for LBA & 1 for HBA
    ! AntType(i_ant, i_chunk) gives 0 for LBA and 1 for HBA; may not be a necessary parameter
    !
   use constants, only : dp,sample, sample_ms, HeightCorrectIndxRef, ci, pi
   use DataConstants, only : Time_dim, Diagnostics, Production, OutFileLabel, RunMode , ChunkNr_dim
   use DataConstants, only : Ant_nrMax, HAnt_nrMax, LAnt_nrMax, Used_HStationNr
   use Chunk_AntInfo, only : ExcludedStatID, StartT_sam, BadAnt_nr, DataReadError, AntennaNrError
   use Chunk_AntInfo, only : ExcludedStat_max, SignFlp_nr, PolFlp_nr, SAI_SignFlp, SAI_PolFlp, SAI_BadAnt, SaturatedSamplesMax
   use Chunk_AntInfo, only : Ant_Stations, Ant_IDs, Ant_nr, LBA_nr, HBA_nr, Ant_NrMax, Ant_pos, CalibratedOnly
   use Chunk_AntInfo, only : CTime_spectr, CTime_Hspectr, Ant_RawSourceDist, Simulation, WriteSimulation
   use Chunk_AntInfo, only : NormOdd, NormEven, NormHOdd, NormHEven, Data_structure ! Powr_eo,NAnt_eo
   !use StationMnemonics, only : Statn_ID2Mnem, Statn_Mnem2ID
!   use HDF5_LOFAR_Read, only : filename, Group_names, Group_nr ! , Group_max
!   use HDF5_LOFAR_Read, only : DSet_names, DSet_nr, Ant_ID, STATION_ID !, DSet_max, ANTENNA_POSITION
   !use HDF5_LOFAR_Read, only : DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, DIPOLE_CALIBRATION_DELAY
   !use HDF5_LOFAR_Read, only : GetFileName, ListGroups, ListDataAtt, ListGroupStructure
   !
   !use HDF5_LOFAR_Read, only : file_ID, group_id, dset_id ! handles
   use HDF5_LOFAR_Read, only : LOFAR_vers, Fields_max
   !
   use HDF5_DataRead, only : GetDataChunk
   Use StationMnemonics, only : Station_ID2Mnem, Statn_ID2Mnem, Station_IDconvert
   use FFT, only : RFTransform_CF, RFTransform_su, DAssignFFT, RFTransform_CF2CT, RFTransform_CF_Filt,Hann
   Use Calibration, only : Station_ID2Calib, CalFilFound
   Use FitParams, only : Alloc_FitParams
   use ThisSource, only : Alloc_ThisSource
   use GLEplots, only : GLEplotControl
   use CPU_timeUsage, only : CPU_usage
   Implicit none
   Integer, intent(in) :: i_chunk
   Real*8, intent(in) :: SourceGuess(3) ! = (/ 8280.01,  -15120.48,    2618.37 /)     ! 1=North, 2=East, 3=vertical(plumbline)
   Integer, intent(out) :: AntReadErr
   !
   logical :: file14open=.false., file15open=.false.
   Integer :: U_bk, U_flt
   Integer*2 :: Chunk(1:Time_dim)
   Real(dp) :: RTime_s(1:Time_dim)
   Complex(dp) :: CNu_s(0:Time_dim/2), CTime_s(1:2*Time_dim)
   Complex(dp) :: HCNu_s(0:Time_dim), ph_shft
   integer :: Cnu_dim, Dset_offset, Sample_Offset, DataReadErr, NAnt_eo(0:1, 0:1)
   Real*8 :: Powr, Powr_eo(0:1,0:1), NormEvenOdd=1.d2
   Real(dp) :: nu_Fltr(0:Time_dim/2) !, Av, Bv, FiltFact
   !
   Integer :: j,NZero, N_one, ChMax, ChMin,i_file,i_grp,i_dst, ir_file,ir_grp,ir_dst, i_type !, it_min, it_max
   Integer :: i_ant, i_time, i_eo, unt, nxx, StAntID, sgn,  AntNr_lw, AntNr_up, DSet_nr, Group_nr
   Real*8 :: SubSample_Offset, LFRAnt_crdnts(3), RDist, T_Offset,StatAnt_Calib !,StartTime_ms
   Logical :: Dubbel,test, Calibrated, exists
   Logical, save :: FirstPass=.true., HBA, LBA
   character*8 :: Ant_name
   !Logical ::    QuickCurtain=.true.
   Logical ::    QuickCurtain=.false.
   Integer ::   i_sample, i, nu_i, nu_f
   Real(dp) ::   Location(1:3), X, Av,Bv
   Character(len=6) :: Station_Mnem
   Character(len=150) :: Group_names(1:Fields_max)
   Character(len=150) :: filename
   Character(len=150) :: AntDataName
   Character(len=250) :: line
   Character(len=1) :: POLARIZATION
   Real(dp) :: ANTENNA_POSITION(3)
   Integer :: DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, STATION1_ID, STATION_ID, Ant_ID
   Integer, save :: Absolute_TIME_ref =-1
   Real(dp) :: DIPOLE_CALIBRATION_DELAY
   !
   Cnu_dim=Time_dim/2
   ! time recording
   !call cpu_time(CPUstartTime)
   !CALL SYSTEM_CLOCK(WallCount, powr)  !  Wallcount_rate)
   Call CPU_usage(Message='start reading' )
   !
   !Diagnostics=.true.
   !
   !WallstartTime=WallCount/powr
   !If(WallstopTime.lt.0) WallstopTime=WallstartTime
   !If(CPUstopTime.lt.0) CPUstopTime=CPUstartTime
   !WRITE(*,"(A,F9.3,A)") 'Wall clock time:',WallstartTime, '[s]'  ! count_rate, count_max
   !TotCPUFit=TotCPUFit - CPUstopTime + CPUstartTime
   !TotWallFit=TotWallFit - WallstopTime +WallstartTime
   !WRITE(*,"(A,F9.3,F12.6,A)") 'Totals Fit, Wall & CPU:',TotCPUFit, TotWallFit, '[s]'  ! count_rate, count_max
   !
   !Source_Crdnts= (/ 10000 , 16000 , 4000 /)    ! 1=North, 2=East, 3=vertical(plumbline)
   If(FirstPass) Write(2,"(A,F12.6,A,I11,A,3F10.1,A)") 'Start time for this chunk is set at ',StartT_sam(i_chunk)*sample_ms &
      ,' [ms] =',StartT_sam(i_chunk),'Samples, SourceGuess=',SourceGuess,';  1=North, 2=East, 3=vertical(plumbline@core)'
   !Write(2,*) 'SourceGuess=',SourceGuess,';  1=North, 2=East, 3=vertical(plumbline)'
   write(*,"(A,i3,A,f8.2,A)") achar(27)//'[33m',i_chunk,' @',StartT_sam(i_chunk)*sample_ms,'[ms]'//achar(27)//'[0m'  ! [1000D    !  //achar(27)//'[0m.'
   ! In main program, after option selection:
   Inquire(unit=14, opened=file14open)
   Inquire(unit=15, opened=file15open)
   !write(2,*) '!Ant-Read, L_vers, Ant_nrMax:',LOFAR_vers, LAnt_nrMax, HAnt_nrMax, Ant_nrMax
   HBA=.false.
   If(HAnt_nrMax.gt.0) HBA=.true.
   LBA=.false.
   If(LAnt_nrMax.gt.0) LBA=.true.
   If((Simulation.eq."")) WriteSimulation(2)=-1
   !write(2,*) 'Simulation,WriteSimulation(2):', Simulation,';',WriteSimulation(:), 'file14open:',file14open
   If((Simulation.eq."") .or. (WriteSimulation(2).gt.0)) Then  ! imaging on real data (="") or 'SelectData' (.gt.0) options
      If(LBA) Then
         If(file14open) then
            Rewind(unit=14)
            If(Data_structure.ne.3) Rewind(unit=12)
         Else
!            INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v26.dat', exist=exists)  ! use , Data_structure instead
            If(Data_structure.eq.2) Then
!               LOFAR_vers=2
               Open(unit=12,STATUS='unknown',ACTION='read',FORM ="unformatted", FILE = 'Book/RFI_Filters-v26.uft')
               Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v26.dat')
            ElseIf(Data_structure.eq.1) Then
!               LOFAR_vers=1
               Open(unit=12,STATUS='unknown',ACTION='read',FORM ="unformatted", FILE = 'Book/RFI_Filters-v18.uft')
               Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v18.dat')
            ElseIf(Data_structure.eq.3) Then
               Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v2x.dat')
            EndIf
         EndIf
      EndIf
      If(HBA) Then
         If(file15open) then
            Rewind(unit=15)
            Rewind(unit=13)
         Else
!            INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v26.dat', exist=exists)  !
            If(Data_structure.eq.2) Then
!               LOFAR_vers=2
               Open(unit=13,STATUS='unknown',ACTION='read',FORM ="unformatted", FILE = 'Book/HRFI_Filters-v26.uft')
               Open(unit=15,STATUS='old',ACTION='read', FILE = 'Book/HLOFAR_H5files_Structure-v26.dat')
            ElseIf(Data_structure.eq.1) Then
!               LOFAR_vers=1
               Open(unit=13,STATUS='unknown',ACTION='read',FORM ="unformatted", FILE = 'Book/HRFI_Filters-v18.uft')
               Open(unit=15,STATUS='old',ACTION='read', FILE = 'Book/HLOFAR_H5files_Structure-v18.dat')
            EndIf
         EndIf
         !write(2,*) '!File 14 opened:', 'Book/LOFAR_H5files_Structure-v18.dat'
         !flush(unit=2)
      EndIf
   Else  ! simulation ne '' and width <0; run on simulation data
      If(file14open) then
         write(2,*) '****Error in SimulationRead, file 14 already open'
         Stop ' SimulationRead'
      EndIf
      Open(unit=14,STATUS='old',ACTION='read', FILE = 'files/'//TRIM(Simulation)//'_Structure_LBA.dat')
      If(HBA) Then
         If(file15open) then
            write(2,*) '****Error in SimulationRead, file 15 already open'
            Stop ' SimulationRead'
         EndIf
         Open(unit=15,STATUS='old',ACTION='read', FILE = 'files/'//TRIM(Simulation)//'_Structure_HBA.dat')
      EndIf
      Call SimulationRead(SourceGuess)
      Powr_eo(:,:)=1.d0  ! only matters that Powr_eo(0) and Powr_eo(1) are equal
      goto 9
   Endif
   If((Simulation.ne."") .and. (WriteSimulation(2).gt.0)) Then  ! 'SelectData' option
      Call CreateNewFolder(Simulation) ! create new folder when needed
      Open(Unit=30,STATUS='unknown',ACTION='write', FILE = 'files/'//TRIM(Simulation)//'_Structure_LBA.dat')
      write(2,*) 'created simulation file:','files/'//TRIM(Simulation)//'_Structure_LBA.dat'
      write(*,*) 'created simulation file:','files/'//TRIM(Simulation)//'_Structure_LBA.dat'
      If(HBA) Then
         Open(Unit=32,STATUS='unknown',ACTION='write', FILE = 'files/'//TRIM(Simulation)//'_Structure_HBA.dat')
         write(2,*) 'created simulation file:','files/'//TRIM(Simulation)//'_Structure_HBA.dat'
         write(*,*) 'created simulation file:','files/'//TRIM(Simulation)//'_Structure_HBA.dat'
      EndIf
   EndIf
   Ant_nr(i_chunk)=0
   LBA_nr(i_chunk)=0
   HBA_nr(i_chunk)=0
   AntNr_lw=1
   Powr_eo(:,:)=0.  ; NAnt_eo(:,:)=0.
   test=.false.
   !write(*,*) '!AntRead ,Production=', Production
   Do i_type=0,1
      ir_file=0 ; ir_grp=0 ; ir_dst=0
      !write(*,*) '!AntRead ,i_type=', i_type, LBA, HBA
      If(i_type.eq.0) Then
         If(.not. LBA) cycle
         U_bk=14
         U_flt=12
         If(.not. Production) write(*,"(A)", ADVANCE='NO') 'LBA-file#:'  ! [1000D    !  //achar(27)//'[0m.'
      ElseIf(i_type.eq.1) Then
         If(.not. HBA) cycle
         U_bk=15
         U_flt=13
      Endif
      Do i_file=1,130 ! 10 !80
      !i_file=1 ; rewind(unit=14)
         !write(*,*) '!AntRead ,i_file=', i_file, FirstPass
         read(U_bk,*,IOSTAT=nxx)  Group_nr, filename
         If(nxx.ne.0) exit
         If(FirstPass .and. (i_file.eq.1))  write(2,*) 'First data file name=',filename
         !If(Production) write(2,*) 'file #=',i_file,', name=',filename
         !write(2,*) 'file #=',i_file,', name=',filename
         !write(*,*) '!AntRead ,file #=',i_file,', name=',trim(filename), ', prod=', Production
         If(.not. Production) write(*,"(i2)", ADVANCE='NO') i_file  ! [1000D    !  //achar(27)//'[0m.'
         !If(.not. Production) write(*,"(A,i3)", ADVANCE='NO') achar(27)//'[100D'//'file#=',i_file  ! [1000D    !  //achar(27)//'[0m.'
         Do i_grp=1,Group_nr
            read(U_bk,*) DSet_nr, Group_Names(i_grp)
            !write(2,*) DSet_nr, Group_Names(i_grp)
            !Flush(2)
            If(Diagnostics) Write(2,"(A,i0,A,A)") 'Group#',i_grp,' : ',trim(Group_names(i_grp))
            Do i_dst=1,DSet_nr
               !read(U_bk,"(A250)") line
               !write(2,*) i_dst,'line',line
               !Flush(2)
               If(Data_structure.eq.1) Then ! , older v18 structure
                  read(U_bk,*,IOSTAT=nxx) AntDataName, STATION1_ID, Ant_ID
                  AntDataName=TRIM(Group_Names(i_grp))//'/'//TRIM(AntDataName)
                  Call Station_IDconvert(STATION1_ID,Station_ID)
                  STATION_ID=STATION_ID*10 + i_type
               ElseIf(Data_structure.ge.2) Then
                  read(U_bk,*,IOSTAT=nxx) AntDataName, STATION_ID, Ant_ID
                  Read(U_bk,*,IOSTAT=nxx) LFRAnt_crdnts, powr,&
                     DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, DIPOLE_CALIBRATION_DELAY
                  DIPOLE_CALIBRATION_DELAY=DIPOLE_CALIBRATION_DELAY*1.D-9
               EndIf
               StAntID= STATION_ID * 100 + Ant_ID
               !write(2,*) '!i_dst:',i_dst, trim(AntDataName), STATION_ID, Ant_ID, StAntID, powr
               !Flush(2)
               !If(STATION_ID .eq. 150) cycle  !  throuw out RS310  ****************************
               If( COUNT(ExcludedStatID .eq. STATION_ID) .gt. 0) cycle
               !write(2,*) 'Ant-Read:',i_dst,',"', TRIM(Group_Names(i_grp)), '", "', TRIM(AntDataName),'", ',&
               !        STATION_ID, Ant_ID
               i_eo=Mod(Ant_ID,2)
               If( COUNT((SAI_PolFlp(1:PolFlp_nr)+i_eo) .eq. StAntID) .gt. 0) then
                  If(Diagnostics) &
                     write(2,*) '****Pole-Flip antenna:',STATION_ID,Ant_ID
                  ! cycle
                  Ant_ID=Ant_ID+1-2*i_eo
                  StAntID= STATION_ID * 100 + Ant_ID
               endif
               !
               If( COUNT(SAI_BadAnt(1:BadAnt_nr) .eq. StAntID) .gt. 0) then
                  If(Diagnostics) write(2,*) '*****Bad antenna:',STATION_ID,Ant_ID, StAntID
                  cycle
               endif
               !
               Do I_ant=1,Ant_nr(i_chunk)
                  If( (Ant_IDs(I_ant,i_chunk) .eq. Ant_ID) .and. (Ant_Stations(I_ant,i_chunk) .eq. STATION_ID) ) then
                      If(Diagnostics) write(2,*) '*****Double Data',STATION_ID,Ant_ID
                      goto 1  ! get next DSet
                  endif
               enddo
               !
               If(Data_structure.lt.3) Then
                  Do while((i_file .gt. ir_file) .or. (i_grp .gt. ir_grp) .or. (i_dst .gt. ir_dst) )
                     !Write(2,*) 'reading Filter data',i_file,i_grp,i_dst,ir_file,ir_grp,ir_dst, LFRAnt_crdnts
                     !flush(unit=2)
                     If(Data_structure.le.1) Then
                        Read(U_flt,IOSTAT=nxx) ir_file,ir_grp,ir_dst, LFRAnt_crdnts, powr,&
                           DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, DIPOLE_CALIBRATION_DELAY,nu_fltr
                     Else
                        Read(U_flt,IOSTAT=nxx) ir_file,ir_grp,ir_dst, powr, nu_fltr
                     EndIf
                     if(nxx.ne.0) Then  ! stop('EOF reached in directory')
                        Write(2,*) '*** Reading issue with filter data file:',i_file,i_grp,i_dst,ir_file,ir_grp,ir_dst,&
                           STATION_ID,Ant_ID, StAntID
                        flush(unit=2)
                        STOP 'filter data corrupted'
                     EndIf
                  enddo
                  if(powr.lt.1.d-6) Then
                     If(Diagnostics) write(2,*) '*****Bad antenna powr:',STATION_ID,Ant_ID, StAntID, powr
                     cycle
                  EndIf
                  If((i_file .ne. ir_file) .or. (i_grp .ne. ir_grp) .or. (i_dst .ne. ir_dst) ) then
                     Write(2,*) '****Filter data not found',i_file,i_grp,i_dst, ir_file,ir_grp,ir_dst
                     cycle   ! get next DSet
                  Endif
               Else
                  nu_fltr(:)=1.d0
               EndIf
               !write(2,*) '!Dataset: ',TRIM(AntDataName),StAntID,DATA_LENGTH, SAMPLE_NUMBER_first
               !
               Call RelDist(SourceGuess,LFRAnt_crdnts,RDist)
               Ant_RawSourceDist(Ant_nr(i_chunk)+1,i_chunk)=RDist         ! units of samples
               If(WriteSimulation(2).gt.0) Then
                  !write(2,*) 'RDist',RDist,AntNr_lw,Ant_nr(i_chunk)+1
                  RDist=Ant_RawSourceDist(AntNr_lw,i_chunk)
               EndIf
               !
               !Get LOFAR Station calibrations = negative of delays
               Call Station_ID2Calib(STATION_ID,Ant_ID,StatAnt_Calib, Calibrated) ! StatAnt_Calib in units of samples
               If(.not. CalFilFound) CalibratedOnly=.false.
               If(CalibratedOnly .and. (.not. Calibrated) .and. Diagnostics) Then
                  write(2,*) 'STATION_ID,Ant_ID was not calibrated',STATION_ID,Ant_ID,StatAnt_Calib
                  cycle
               EndIf
               StatAnt_Calib=DIPOLE_CALIBRATION_DELAY/Sample + StatAnt_Calib  ! in units of samples
               ! add timing offset
               If(Absolute_TIME_ref.le.0) Absolute_TIME_ref=Absolute_TIME
               !Write(2,*) '!Ant_read, calibration included:', STATION_ID,Ant_ID,StatAnt_Calib, DIPOLE_CALIBRATION_DELAY/Sample
               !
               Powr_eo(i_eo,i_type)=Powr_eo(i_eo,i_type)+Powr
               NAnt_eo(i_eo,i_type)=NAnt_eo(i_eo,i_type)+1
               !
               T_Offset=RDist + StatAnt_Calib  ! in units of samples
               Sample_Offset = INT(T_Offset) ! in units of sample size
               SubSample_Offset = T_Offset - Sample_Offset ! in units of sample size
               Dset_offset=StartT_sam(i_chunk) + &
                     Sample_Offset - (SAMPLE_NUMBER_first + (Absolute_TIME-Absolute_TIME_ref)/sample)
               !write(2,*) 'StartT_sam(i_chunk),:',Dset_offset, Sample_Offset, SAMPLE_NUMBER_first, Absolute_TIME
               !If(Ant_nr(1).eq.0) write(2,*) ', TimeOffset', T_Offset, Dset_Offset,DATA_LENGTH, Sample_Offset - SAMPLE_NUMBER_first
               If((Dset_offset+Time_dim) .gt.DATA_LENGTH) then
                  If(Diagnostics) write(2,*) '****DATA_LENGTH=',Dset_offset+Time_dim, ' greater than ',DATA_LENGTH
                  cycle       ! get next DSet
               endif
               If(Dset_offset .lt.0) then
                  If(Diagnostics) write(2,*) '****Dset_offset=',Dset_offset, ' less than zero'
                  cycle       ! get next DSet
               endif
               !
               ! Retrieve a chunk of data
               DataReadError=0
               Call GetDataChunk(filename,AntDataName, Chunk, Dset_offset, Time_dim, DataReadErr=DataReadErr)
               If(DataReadErr.ne.0) then
                  write(2,*) '************ error in data-read',DataReadErr,', file #=',i_file,', name=',filename
                  DataReadError=-1
                  write(*,*) 'error in data-read'
                  cycle
               endif
               !
               NZero=COUNT(Chunk.eq.0)
               !Ntwo=COUNT(Chunk.eq.2)
               N_one=COUNT(Chunk.eq.1)
               If(N_one*1.0/NZero .lt. .5) then
                  If(Diagnostics) Write(2,"(I6,A,F7.4,A,2i8)") StAntID,' ****Ratio of twos/zeros in this chunk=',N_one*1.0/NZero
                  ! This Dset has too many zeros.
                  cycle       ! get next DSet
               endif
               !
               If( RunMode.eq.7 .or. RunMode.eq.24 .or. Runmode.eq.2) Then
                  N_one=COUNT( Chunk(:).gt.2045 .or. Chunk(:).lt.-2045)  !! saturates at 2047
                  !NZero=COUNT( Chunk(:).lt.-2020)  !! saturates at 2047
                  If(N_one.gt.SaturatedSamplesMax) Then
                     write(2,"(A,I4,', chunk#',I4,A,I4,', @')",ADVANCE='NO') &
                           Statn_ID2Mnem(STATION_ID), Ant_ID, i_chunk, ' excluded, #Saturated Samples=',N_one
                     If(N_one.lt.10) then
                        Do i_time=1,Time_dim
                           If(Chunk(i_time).gt.2020 .or. Chunk(i_time).lt.-2020) Then
                              Write(2,"(1x,I6,':',I5)",ADVANCE='NO') i_time, Chunk(i_time)
                           EndIf
                        EndDo
                        Write(2,*) ' '
                     Else
                        Write(2,*) ' too many to list!'
                     EndIf
                     cycle
                  Else
                     If(N_one .ge. SaturatedSamplesMax/2) Then
                        write(2,"(A,I4,', chunk#',I4,A,I3,', @')",ADVANCE='NO') &
                              Statn_ID2Mnem(STATION_ID), Ant_ID, i_chunk, ' used with #Saturated Samples=',N_one
                        If(N_one.lt.10) then
                           Do i_time=1,Time_dim
                              If(Chunk(i_time).gt.2020 .or. Chunk(i_time).lt.-2020) Then
                                 Write(2,"(1x,I6,':',I5)",ADVANCE='NO') i_time, Chunk(i_time)
                              EndIf
                           EndDo
                           Write(2,*) ' '
                        Else
                           Write(2,*) ' too many to list!'
                        EndIf
                     EndIf
                  EndIf
               EndIf
               If(Diagnostics) Then
                 ChMax=MaxVal(Chunk)
                 ChMin=MinVal(Chunk)
                 write(2,*) StAntID,' min & max=', ChMin, ChMax,', RDist=',RDist, &
                     ', Calibr=', - DIPOLE_CALIBRATION_DELAY/Sample + StatAnt_Calib, &
                     ', SampNrFrst=',SAMPLE_NUMBER_first,', norm=',sqrt(Powr)
               EndIf
               !
               Ant_nr(i_chunk)=Ant_nr(i_chunk)+1
               If(Ant_nr(i_chunk) .gt. (Ant_nrMax+HAnt_nrMax) ) then
                  Write(2,*) '****Max nr of antennas exceeded@ file,grp,dst',i_file,i_grp,i_dst,'Ant_nr',Ant_nr(i_chunk)
                  stop 'Antenna numbers exceeded'
               Endif
               !
               Ant_IDs(Ant_nr(i_chunk),i_chunk)=Ant_ID
               Ant_Stations(Ant_nr(i_chunk),i_chunk)=STATION_ID
               Ant_pos(:,Ant_nr(i_chunk),i_chunk)=LFRAnt_crdnts(:)
               !write(2,*) '!Ant-Read, Ant_nrMax:', Ant_nr(i_chunk),Ant_IDs(1:Ant_nr(i_chunk),i_chunk)
               !write(2,*) Ant_nr(i_chunk), ' ,position: ', LFRAnt_crdnts(:)
               !
               sgn=+1
               If(any(SAI_SignFlp(1:SignFlp_nr) .eq. StAntID,1) ) sgn=-1 ! Take care of sign flips in I*2
               If(WriteSimulation(2).le.0) Then
                 If(RunMode.eq.1) then
                  RTime_s(:)=Chunk(:)*Hann(:)*sgn
                 Else
                  RTime_s(:)=Chunk(:)*Hann(:)*sgn*NormEvenOdd/sqrt(Powr) !  sqrt(power) level is normalized to 100.
                    Endif
                 Else
                    RTime_s(WriteSimulation(1):WriteSimulation(1)+WriteSimulation(2))= &
                        Chunk(WriteSimulation(1):WriteSimulation(1)+WriteSimulation(2))*sgn*NormEvenOdd/sqrt(Powr) ! /Time_dim)
                 EndIf
                 !
                 Call RFTransform_CF_Filt(RTime_s,nu_fltr,SubSample_Offset,Cnu_s)
                 !
                 !
                 If(i_type.eq.0) Then
                    LBA_nr(i_chunk)=LBA_nr(i_chunk)+1
                    Call RFTransform_CF2CT(Cnu_s,CTime_spectr(1,LBA_nr(i_chunk),i_chunk) )
                 !    Av=MaxVal(RTime_s)
                 !    Bv=MinVal(RTime_s)
                 !    write(2,*) 'Normalized: min & max=', Bv, Av
                 ! write(2,*) 'STATION_ID,Ant_ID',STATION_ID,Ant_ID,StatAnt_Calib
                 ElseIf(i_type.eq.1) Then
                    HBA_nr(i_chunk)=HBA_nr(i_chunk)+1
                    !SubSample_Offset=0.5
                    !SubSample_Offset=0.  !  SubSample_Offset may not work properly  here for HBA
        !             Call RFTransform_CF_Filt(RTime_s,nu_fltr,SubSample_Offset,Cnu_s)
                    ! spectrum is shifted in the negative time direction by SubSample_Offset
                    ! =============================== HBA circus
                    ! cnu_dim from 0 -- timedim/2;  Hcnu_dim from 0 -- time_dim
                    !  test
                    !SubSample_Offset=1.
                    !test=.true.
               !     Call RFTransform_CF(RTime_s,Cnu_s)
                !    Cnu_s(0:cnu_dim)=Cnu_s(0:cnu_dim)*nu_fltr(0:cnu_dim)
                    !------end test
                    !
                    HCnu_s(0:cnu_dim)=0.d0  ! zero all frequencies below 100MHz
                    Do i_time=0,cnu_dim
                        HCnu_s(cnu_dim+i_time)=conjg(Cnu_s(cnu_dim-i_time))
                    EndDo
                    !
                    Call DAssignFFT()                      !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
                    Call RFTransform_su(2*Time_dim)          !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                    Call RFTransform_CF2CT(HCnu_s,CTime_Hspectr(1,HBA_nr(i_chunk),i_chunk) )
                    Call DAssignFFT()                      !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
                    Call RFTransform_su(Time_dim)          !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                    !
                    If(test) then  !   Just for testing: --------------------------
                        write(Ant_name,"(I6.6)") StAntID
                        Open(unit=20, STATUS='unknown',ACTION='write', FILE = 'files/Testspectr'//TRIM(Ant_name)//'.dat')
                        Call RFTransform_CF2RT(Cnu_s,RTime_s )
                        write(20,*) SubSample_Offset, Cnu_s(0), Cnu_s(cnu_dim)
                        Do i_time=1,Time_dim
                           write(20,*) i_time, RTime_s(i_time), Real(CTime_Hspectr(2*i_time-1,HBA_nr(i_chunk),i_chunk)), &
                                 Real(CTime_Hspectr(2*i_time,HBA_nr(i_chunk),i_chunk))
                        EndDo
                        Close(unit=20)
                    ! shows that RTime_s(i_time) and  Real(CTime_Hspectr(2*i_time-1,HAnt_nr(i_chunk),i_chunk)) are equal
                    EndIf  ! ---------------------------------------------
                    ! =================================================
                 EndIf
                 !
             1   continue
             EndDo  ! i_dst=1,DSet_nr
             ! re-order neighboring antennas according to increasing antenna ID (assumed in interferometric imaging)
             ! re-order : CTime_spectr(1,i_ant,i_chunk) ; Ant_IDs(i_ant,i_chunk) ; Ant_pos(:,i_ant,i_chunk), only for this STATION_ID
             Do i_ant=2,Ant_nr(i_chunk)
               If(Ant_Stations(i_ant-1,i_chunk).eq.Ant_Stations(i_ant,i_chunk)) Then ! apply to antennas from a single station only
                  If(Ant_IDs(i_ant-1,i_chunk).gt.Ant_IDs(i_ant,i_chunk)) Then  ! flip order
                     !write(2,*) '!change order ',i_ant-1,Ant_IDs(i_ant-1,i_chunk),' and ',i_ant,Ant_IDs(i_ant,i_chunk), &
                     !   ' for station',Ant_Stations(i_ant,i_chunk)
                     If(i_type.eq.0) Then
                        CTime_s(1:Time_dim)=CTime_spectr(1:Time_dim,i_ant,i_chunk)
                        CTime_spectr(1:Time_dim,i_ant,i_chunk)=CTime_spectr(1:Time_dim,i_ant-1,i_chunk)
                        CTime_spectr(1:Time_dim,i_ant-1,i_chunk)=CTime_s(1:Time_dim)
                     ElseIf(i_type.eq.1) Then
                        j=i_ant-LBA_nr(i_chunk)
                        CTime_s(1:2*Time_dim)=CTime_Hspectr(1:2*Time_dim, j,i_chunk)
                        CTime_Hspectr(1:2*Time_dim, j,i_chunk)=CTime_Hspectr(1:2*Time_dim, j-1,i_chunk)
                        CTime_Hspectr(1:2*Time_dim, j-1,i_chunk)=CTime_s(1:2*Time_dim)
                     EndIf
                     Ant_ID=Ant_IDs(i_ant,i_chunk)
                     LFRAnt_crdnts(:)=Ant_pos(:,i_ant,i_chunk)
                     RDist=Ant_RawSourceDist(i_ant,i_chunk)
                     !
                     Ant_IDs(i_ant,i_chunk)=Ant_IDs(i_ant-1,i_chunk)
                     Ant_pos(:,i_ant,i_chunk)=Ant_pos(:,i_ant-1,i_chunk)
                     Ant_RawSourceDist(i_ant,i_chunk)=Ant_RawSourceDist(i_ant-1,i_chunk)
                     !
                     Ant_IDs(i_ant-1,i_chunk)=Ant_ID
                     Ant_pos(:,i_ant-1,i_chunk)=LFRAnt_crdnts(:)
                     Ant_RawSourceDist(i_ant-1,i_chunk)=RDist
                  EndIf
               EndIf
             Enddo
             If((Simulation.ne."") .and. (WriteSimulation(2).gt.0)) Then !  'SelectData' option
               AntNr_up=Ant_nr(i_chunk)
               If((AntNr_up-AntNr_lw+1) .gt.0) Then
                  write(30,*) STATION_ID,TRIM(Statn_ID2Mnem(STATION_ID)),AntNr_up-AntNr_lw+1, WriteSimulation(2)
                  !Call CreateNewFolder(Simulation) ! create new folder when needed
                  OPEN( Unit=31, STATUS='unknown',ACTION='write', Form='unformatted', &
                     FILE = 'files/'//TRIM(Simulation)//'_'//TRIM(Statn_ID2Mnem(STATION_ID))//'.udt')
                  ! Structure of this unformatted file
                  ! rec 1: StatStartTime [ms],  NtSamples, Ant_nr [=number of different antennas (2 for each dipole)]
                  !  followed by 'j_ant=1:ant_nr' data for each antenna
                  ! rec 2..N: ('Dual' or 'Even' or 'Odd'), Ant_IDs(j_ant), Ant_pos(:,j_ant) ! info for dipole 'j_ant'
                  ! rec N+j_ant: time trace antenna 'j_ant' (real*4)
                  ! these records are repeated.
                  ! at present all dipoles are necessarily 'Dual'
                  !
                  !Open(Unit=31,STATUS='unknown',ACTION='write', &
                  !      FILE = 'files/'//TRIM(Simulation)//'_'//TRIM(Statn_ID2Mnem(STATION_ID))//'.dat')
                  !Write(31,*) 'StartTime_ms= ',(StartT_sam(i_chunk)+WriteSimulation(1)+RDist)*sample*1000.d0, &
                  !      ' N_samp= ', WriteSimulation(2), ' noise_power= 1.'
                  Write(31) (StartT_sam(i_chunk)+WriteSimulation(1)+RDist)*sample*1000.d0, &
                        WriteSimulation(2), AntNr_up-AntNr_lw+1
                  Dubbel=.false.
                  Do i_ant=AntNr_lw,AntNr_up
                     i_eo=mod(Ant_IDs(i_ant,i_chunk),2)
                     If((i_ant.eq.AntNr_up) .and. (i_eo.eq.0)) then
                        Write(31) 'Even ', 'NEh= ',Ant_pos(:,i_ant,i_chunk)  !  Ant_IDs(i_ant,i_chunk),
                        cycle
                     ElseIf(i_eo.eq.0) then
                        If(Ant_IDs(i_ant+1,i_chunk).eq.(Ant_IDs(i_ant,i_chunk)+1)) Then
                           Dubbel=.true.
                        Else
                           Write(31) 'Even', Ant_IDs(i_ant,i_chunk),Ant_pos(:,i_ant,i_chunk)  !  Ant_IDs(i_ant,i_chunk),
                           cycle
                        EndIf
                     Else
                        If(Dubbel) Then
                           Write(31) 'Dual', Ant_IDs(i_ant,i_chunk)-1, Ant_pos(:,i_ant,i_chunk)
                           Dubbel=.false.
                        Else
                           Write(31) 'Odd ', Ant_IDs(i_ant,i_chunk), Ant_pos(:,i_ant,i_chunk)
                        EndIf
                     EndIf
                  EndDo
                  !Write(31,*) '===   0 0. 0. 0.'
                  !write(2,*) WriteSimulation(1),(WriteSimulation(1)+WriteSimulation(2)),AntNr_lw,AntNr_up,i_chunk
                  !Do i_time=WriteSimulation(1),(WriteSimulation(1)+WriteSimulation(2))
                  !   write(31,*) Real( CTime_spectr(i_time,AntNr_lw:AntNr_up,i_chunk),4 )
                  Do i_ant=AntNr_lw,AntNr_up
                     write(31) Real( CTime_spectr(WriteSimulation(1):(WriteSimulation(1)+WriteSimulation(2)),i_ant,i_chunk),4 )
                  EndDo
                  Close(Unit=31)
                  AntNr_lw=AntNr_up+1
               EndIf
             EndIf
             !
         Enddo ! i_grp=1,Group_nr
   !   !
   !   Close(unit=22)
   !   !
         !
      Enddo ! i_file=1,....
      !write(2,*) 'End i_type=', i_type
   Enddo ! i_type=1,....
!   Close(unit=24)
   !
   If((Simulation.ne."") .and. (WriteSimulation(2).gt.0)) Then
      Close(Unit=30)
      write(2,*) 'true data written to files to be used in sumulation runs'
      Stop ' Normal end Simulation or SelectData'
   EndIf
   !
   AntReadErr=0
   If(Ant_nr(i_chunk).le.6) then
      write(2,*) Ant_nr(i_chunk),' are too few active LBA-antennas for chunk starting at ',StartT_sam(i_chunk)
      write(*,*) Ant_nr(i_chunk),' are too few active LBA-antennas for chunk starting at ',StartT_sam(i_chunk)
      AntennaNrError=AntennaNrError+1
      If(AntennaNrError.gt.10) then
         write(2,*) 'AntennaNrError:',AntennaNrError
         AntReadErr=1
         !stop 'Too few antennas fo a while'
      Endif
   Else
      AntennaNrError=0
   Endif
   !
   write(*,*) ' '
   Powr_eo(:,:)=Powr_eo(:,:)/NAnt_eo(:,:)
9  Continue  ! entry after simulation read
   NormEven=sqrt(2.*Powr_eo(0,0)/(Powr_eo(0,0)+Powr_eo(1,0)))/NormEvenOdd  ! to undo the factor 100 (and more) that was introduced in antenna-read
   NormOdd=sqrt(2.*Powr_eo(1,0)/(Powr_eo(0,0)+Powr_eo(1,0)))/NormEvenOdd  ! to undo the factor that was introduced in antenna-read
   If(HBA) Then
      NormHEven=sqrt(2.*Powr_eo(0,1)/(Powr_eo(0,1)+Powr_eo(1,1)))/NormEvenOdd  ! to undo the factor 100 (and more) that was introduced in antenna-read
      NormHOdd=sqrt(2.*Powr_eo(1,1)/(Powr_eo(0,1)+Powr_eo(1,1)))/NormEvenOdd  ! to undo the factor that was introduced in antenna-read
   EndIf
   If(FirstPass) Then
      write(2,*) 'ratio of average background amplitude for LBA even/odd antennas',NormEven/NormOdd,&
         (Powr_eo(0,0)+Powr_eo(1,0))/2.
      If(HBA) write(2,*) 'ratio of average background amplitude for HBA even/odd antennas',NormHEven/NormHOdd, &
         (Powr_eo(0,1)+Powr_eo(1,1))/2
      !write(2,*) sum(ABS(CTime_spectr(:,10,1))**2),Time_dim,Powr
      write(2,*) 'Height-Corrected Index of Refraction=', HeightCorrectIndxRef
      !write(2,*) 'NAnt_eo:',NAnt_eo(:)
      FirstPass=.false.
   EndIf
   !
   ! time recording
   !call cpu_time(CPUstopTime)
   !CALL SYSTEM_CLOCK(WallCount, powr)  !  Wallcount_rate)
   Call CPU_usage(Message='finish reading' )
   !WRITE(*,*) 'Wall clock time:',WallCount, ', countrate:', powr  ! count_rate, count_max
   !WallstopTime=WallCount/powr
   !WRITE(*,"(A,F9.3,A)") 'Wall clock time:',WallstartTime, '[s]'  ! count_rate, count_max
   !TotCPURead=TotCPURead + CPUstopTime-CPUstartTime
   !TotWallRead=TotWallRead + WallstopTime-WallstartTime
   !WRITE(*,"(A,F9.3,F12.6,A)") 'Totals Read, Wall & CPU:',TotCPURead, TotWallRead, '[s]'  ! count_rate, count_max
   !WRITE(*,"(A,F9.3,F12.6,A)") 'Totals Fit, Wall & CPU:',TotCPUFit, TotWallFit, '[s]'  ! count_rate, count_max
   !WRITE(*,"(A,F10.3,F13.6,A,F10.3,F13.6,A)") 'TotWall&CPU; Read:', TotWallRead,TotCPURead,'[s], Fit:', TotWallFit,TotCPUFit,'[s]'
   !
   !write(2,*) '!QuickCurtain:', QuickCurtain
   If(QuickCurtain) Then
      i_sample=Time_dim/2
      Location(1:3)=SourceGuess(1:3)
      write(2,*) 'QuickCurtain@loc', Location(1:3)
      Flush(unit=2)
      !Call Alloc_ThisSource
      Call Alloc_FitParams
      write(2,*) 'QuickCurtain@i_sample', i_sample
      Flush(unit=2)
      Call Find_unique_StatAnt
      Flush(unit=2)
      Call GetRefAnt(ChunkNr_dim)
      Flush(unit=2)
      Call PlotsingleCurtainSpectrum(i_sample, Location)
      Call GLEplotControl(Submit=.true.)
      stop 'QuickCurtain'
   EndIf
   !
   Return
   !
End Subroutine AntennaRead
! ========================
Subroutine AntennaCount(N_LAnt, N_LStat, N_HAnt, N_HStat)
!  A primer for finding the number of available antennas for this flash
!  Performs a prelimenary read of data
!  Data_Structure=0  Simulated data is used
!  Data_Structure=1  RFI-mitigated data is taken using -v18 format
!  Data_Structure=2  RFI-mitigated data is taken using -v26 format
!  Data_Structure=3  No RFI-mitigated data is available
   USE HDF5
   USE ISO_C_BINDING
   use Chunk_AntInfo, only : ExcludedStatID, BadAnt_nr, SAI_BadAnt, Data_structure
   use Chunk_AntInfo, only : Simulation, WriteSimulation, Data_structure
   use HDF5_LOFAR_Read, only : LOFAR_vers, Fields_max
   Implicit none
   Integer, intent(out) :: N_LAnt, N_LStat, N_HAnt, N_HStat
   Integer :: i_file,i_grp,i_dst, nxx, status
   Integer :: Group_nr, DSet_nr
   Integer :: Ant_ID, STATION_ID, Nant
   Integer :: Used_STATION_ID(0:50)
   Character(len=50) ::  txt
   Logical :: H_exists=.false.
   Logical :: L_exists, exists
   Real :: X
   Data_structure=-1
   If((Simulation.eq."") .or. (WriteSimulation(2).gt.0)) Then  ! imaging on real data (="") or 'SelectData' (.gt.0) options
      CALL h5open_f(status)
      INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v26.dat', exist=exists)  ! in the main Fsash directory
      If(exists) Then
         Data_structure=2
         L_exists=.true.
         Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v26.dat')
      Else
         INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v2x.dat', exist=exists)  ! in the main Fsash directory
         If(exists) Then
            Data_structure=3
            L_exists=.true.
            Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v2x.dat')
         Else
            INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v18.dat', exist=L_exists)  ! in the main Fsash directory
            If(L_exists) Then
               Data_structure=1
               Open(unit=14,STATUS='old',ACTION='read', FILE = 'Book/LOFAR_H5files_Structure-v18.dat')
            EndIf
         EndIf
      endIf
      INQUIRE(FILE = 'Book/HLOFAR_H5files_Structure-v26.dat', exist=exists)  ! in the main Fsash directory
      If(exists) Then
         Data_structure=2
         H_exists=.true.
         Open(unit=15,STATUS='old',ACTION='read', FILE = 'Book/HLOFAR_H5files_Structure-v26.dat')
      Else
         INQUIRE(FILE = 'Book/HLOFAR_H5files_Structure-v18.dat', exist=H_exists)  ! in the main Fsash directory
         If(H_exists) Then
            Data_structure=1
            Open(unit=15,STATUS='old',ACTION='read', FILE = 'Book/HLOFAR_H5files_Structure-v18.dat')
         EndIf
      endIf
      !If((.not. L_exists) .and. (.not. H_exists)) Data_structure=3
   Else  ! simulation ne '' and width <0; run on simulation data
      Data_structure=0
      INQUIRE(FILE = 'files/'//TRIM(Simulation)//'_Structure_LBA.dat', exist=L_exists)  ! in the main Fsash directory
      If(L_exists) Open(unit=14,STATUS='old',ACTION='read', FILE = 'files/'//TRIM(Simulation)//'_Structure_LBA.dat')
      !INQUIRE(FILE = 'files/'//TRIM(Simulation)//'_Structure_HBA.dat', exist=H_exists)  ! in the main Fsash directory
      !If(H_exists) Open(unit=15,STATUS='old',ACTION='read', FILE = 'files/'//TRIM(Simulation)//'_Structure_HBA.dat')
   Endif
   N_LAnt=0
   N_LStat=0
   Used_STATION_ID(0)=0
   N_HAnt=0
   N_HStat=0
   write(*,*) '!AntennaCount: Data_structure=',Data_structure
   If(Data_structure.eq.0) Then
   ! Simulation is implemented for LBA only!!!
      Do i_file=1,130
         read(14,*,IOSTAT=nxx) STATION_ID, txt,  Nant ! , LOFAR_name(i_file)
         If(nxx.ne.0) exit
         read(14,*,IOSTAT=nxx)  txt
         !LOFAR_number(i_file)=STATION_ID
         !inquire(FILE = 'files/'//TRIM(Simulation)//'_'//LOFAR_name(i_file)//'.udt', exist=UnformattedSimul)
         If( COUNT(ExcludedStatID .eq. STATION_ID) .gt. 0) cycle
         N_LAnt=N_LAnt + Nant
         If( COUNT(Used_STATION_ID(0:N_LStat) .eq. STATION_ID) .gt. 0) cycle
         N_LStat=N_LStat+1
         Used_STATION_ID(N_LStat) = STATION_ID
      EndDo
      Close(Unit=14)
   ElseIf((.not. L_exists) .and. (.not. H_exists)) Then
      Data_structure=3
      Call LOFARQuickData(N_LAnt, N_LStat, N_HAnt, N_HStat)  ! generate a bookkeeping file
   Else
      If(L_exists) Then
         !write(2,*) '!AntennaCount, excluded stat:', ExcludedStatID
         LOFAR_vers=1
         Do i_file=1,130 ! 10 !80
            If(Data_structure.ge.2) Then
               Read(14,*,IOSTAT=nxx) Group_nr, txt, i_dst, LOFAR_vers
            Else
               read(14,*,IOSTAT=nxx) Group_nr, txt
            EndIf
            If(nxx.ne.0) exit
            Do i_grp=1,Group_nr
                read(14,*,IOSTAT=nxx) DSet_nr, txt
                If(nxx.ne.0) exit
                Do i_dst=1,DSet_nr
                    read(14,*) txt, STATION_ID, Ant_ID
                    If(Data_structure.ge.2) read(14,*) txt ! basically: skip this record
                    !write(*,*) DSet_nr, Group_Names(i_grp), DSet_Names(i_dst), STATION_ID, Ant_ID
                    !write(2,*) '!AntennaCount, L_stat:',Station_ID
                    If( COUNT(ExcludedStatID .eq. STATION_ID) .gt. 0) cycle
                    N_LAnt=N_LAnt+1
                    If( COUNT(Used_STATION_ID(0:N_LStat) .eq. STATION_ID) .gt. 0) cycle
                    N_LStat=N_LStat+1
                    Used_STATION_ID(N_LStat) = STATION_ID
                EndDo
            EndDo
         EndDo
         Close(Unit=14)
      EndIf
      !
      If(H_exists) Then
         Used_STATION_ID(0)=0
         Do i_file=1,130 ! 10 !80
            read(15,*,IOSTAT=nxx)  Group_nr, txt
            If(nxx.ne.0) exit
            Do i_grp=1,Group_nr
                read(15,*) DSet_nr, txt
                Do i_dst=1,DSet_nr
                    read(15,*) txt, STATION_ID, Ant_ID
                    !write(2,*) DSet_nr, i_grp, i_dst, STATION_ID, Ant_ID, N_HStat, N_HAnt
                    !If(STATION_ID .eq. 150) cycle  !  throuw out RS310  ****************************
                    If( COUNT(ExcludedStatID .eq. STATION_ID) .gt. 0) cycle
                    N_HAnt=N_HAnt+1
                    If( COUNT(Used_STATION_ID(0:N_HStat) .eq. STATION_ID) .gt. 0) cycle
                    N_HStat=N_HStat+1
                    Used_STATION_ID(N_HStat) = STATION_ID
                EndDo
            EndDo
         EndDo
         Close(Unit=15)
      EndIf
   EndIf
   Return
End Subroutine AntennaCount
! ========================
Subroutine LOFARQuickData(N_LAnt, N_LStat, N_HAnt, N_HStat)  ! light
! Perform a quick read of data, skipping RFI-suppression and data normalization
! Assume LBA data for LOFAR2
   USE HDF5
   USE ISO_C_BINDING
   use constants, only : dp,sample
   use HDF5_LOFAR_Read, only : LOFAR_vers, Fields_max, Fields_nr, Fields_names, FldAnt_max, FldAnt_nr, FldAnt_names
   use datetime, only : time, fromEpoch, toString
   Use StationMnemonics, only : Station_ID2Mnem
   use HDF5_LOFAR_Read, only : ListGroups2
   use Chunk_AntInfo, only : ExcludedStatID
   Implicit none
   Integer, intent(out) :: N_LAnt, N_LStat, N_HAnt, N_HStat
   INTEGER(HID_T) :: File_id, dset_id ! handles
!   Logical     :: closeData=.true.
   Logical  :: exists, v2x_exists
   Character(LEN=1)  :: LH
   Character(len=5) :: LOFAR_Mnem
   Character(len=6) :: Station_Mnem
   Character(len=150) :: filename
   Character(len=150) :: AntDataName
   Character(len=150) :: FieldGroupName
   Integer :: Used_STATION_ID(0:50)
   Integer :: i_fil, i_field, i_antSt, hdferr, Station_ID, Ant_id, AntType, nxx, i_eo
   Integer :: DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, FlashTime
   Real(dp) :: LOFAR_DipoleCal, Powr, LFRAnt_crdnts(1:3), gain
   Logical        :: ListAttAloud=.false., PrintAttList=.true., SetFlashTime=.true.
   type(Time)  :: tTime
   integer     :: iEpoch   ! Unix Epoch, displacement, in seconds, of time from the Local Epoch, that is 01. 01. 1970
   logical     :: lTeeForm=.true. ! optional argumet; .true.: string with a T separator as in 2023-03-08T10:30:00; .false. (default): blank
!   Logical     :: closeData=.false.
   !
   LH=' '
   Used_STATION_ID(:)=0
   INQUIRE(FILE = 'Book/directory.dat', exist=exists)  ! in the main Fsash directory
   If(.not. exists) Then
      Write(2,*) 'No LBA antennas, non existing file "', 'Book/directory.dat','"'
      Return
   EndIf
   Open(Unit=20,STATUS='old',ACTION='READ',FILE='Book/directory.dat',FORM ="formatted")  ! main change is name ************************88
   write(2,*) '============================= LBA ====================================='
   INQUIRE(FILE = 'Book/LOFAR_H5files_Structure-v2x.dat', exist=v2x_exists)  ! in the main Fsash directory
   ! Create a new V2x when old one does not exists, to prevent conflicts with simultaneously running jobs
   If(.not.v2x_exists) Open(unit=14,STATUS='NEW',ACTION='WRITE', FILE = 'Book/LOFAR_H5files_Structure-v2x.dat')
   Do i_fil=1, 140
      read(20,"(A)",IOSTAT=nxx) filename
      if(nxx.ne.0) exit  ! stop('EOF reached in directory')
      INQUIRE(FILE = trim(filename), exist=exists)  ! Data file
      If(exists) Then
         write(2,*) 'Start working on i_file=',i_fil,' ,"',trim(filename), '"'
      Else
         write(2,*) 'Not existing: i_file=',i_fil,' ,"',trim(filename), '"'
         flush(2)
         cycle
      EndIf
      Call ListGroups2(filename, file_ID, hdferr)  ! >>>>>>>>>>>>>>>>>>>> opens HDF5 file & extracts group-structure for LOFAR 1 & 2
      If(hdferr.ne.0) Then
         write(2,*) '**** HDF5 cannot open file: "',trim(filename), '"'
         !Call H5Fclose_f(file_ID, hdferr) ! close file !<<<<<<<<<<<<<<<<<<<<
         !write(2,*) '! HDF5 close-file status: "',status, '"'
         cycle
      EndIf
      !
      If(.not.v2x_exists) write(14,"(i3,1x,3A,2I3)")  Fields_nr, '"',trim(filename),'" ' ,i_fil, LOFAR_vers
      Do i_field=1,Fields_nr  !
         write(2,*) 'Station: "', trim(Fields_names(i_field)), '", List Group structure and attributes'
         FieldGroupName=Fields_names(i_field)
         !
         If(LOFAR_vers.eq.2) Then
            !
            ! Re-order X and Y dipoles
            i_antSt=1
            Do while(i_antSt .lt. FldAnt_nr(i_field)) !!! Ant_used(i_field)
               i_eo=len_trim(FldAnt_names(i_field,i_antSt))
               If(FldAnt_names(i_field,i_antSt)(i_eo:i_eo) .eq.'X') Then
                  If(FldAnt_names(i_field,i_antSt)(1:i_eo-1) .eq. FldAnt_names(i_field,i_antSt+1)(1:i_eo-1)) Then
                     AntDataName=FldAnt_names(i_field,i_antSt)
                     FldAnt_names(i_field,i_antSt)=FldAnt_names(i_field,i_antSt+1)
                     FldAnt_names(i_field,i_antSt+1)=AntDataName
                     i_antSt=i_antSt+2
                     cycle
                  EndIf
                  i_antSt=i_antSt+1
               EndIf
            EndDo
         EndIf
         !
         If(.not.v2x_exists) write(14,"(i3,3A,I3)") FldAnt_nr(i_field), '  "', trim(FieldGroupName), '" ', i_field
         Do i_antSt=1,FldAnt_nr(i_field) !!! Ant_used(i_field)
            !If(i_antSt.eq.1) PrintAttList=.true.
            !
            Call Read_AuxillaryData(File_id, LOFAR_vers,PrintAttList, FieldGroupName, FldAnt_names(i_field,i_antSt), &
               AntType,  STATION_ID,Ant_ID, AntDataName, LFRAnt_crdnts, &
               DATA_LENGTH, LOFAR_DipoleCal, gain, SAMPLE_NUMBER_first, Absolute_TIME, dset_id)
            CALL h5dclose_f(dset_id, hdferr)
            !
            PrintAttList=ListAttAloud
            If(SetFlashTime) then
               FlashTime=Absolute_TIME
               SetFlashTime=.false.
            Else
               If(Absolute_TIME.ne.FlashTime) Then
                  Write(2,*) '************ working with data files with different time-stamps: ', &
                     toString(fromEpoch(Absolute_TIME), lTeeForm), ' and ',toString(fromEpoch(FlashTime), lTeeForm)
               EndIf
            EndIf
            Powr=175. * gain * gain
            Call Station_ID2Mnem(Station_ID,Station_Mnem, LOFAR_Mnem)                       ;
            If(.not.v2x_exists) write(14,"(1x,3A,I8,I6,3A)") '"',trim(AntDataName),'" ',STATION_ID,Ant_ID,'  "',LOFAR_Mnem,'"'
            If(.not.v2x_exists) Write(14,"(3F11.2,2x,F8.3,3I12,F10.3)") LFRAnt_crdnts, powr, &
                  DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME, LOFAR_DipoleCal*1.e9
            If( COUNT(ExcludedStatID .eq. STATION_ID) .gt. 0) cycle
            N_LAnt=N_LAnt+1
            If( COUNT(Used_STATION_ID(0:N_LStat) .eq. STATION_ID) .gt. 0) cycle
            N_LStat=N_LStat+1
            Used_STATION_ID(N_LStat) = STATION_ID
         EndDo
      EndDo
      Call H5Fclose_f(file_ID, hdferr) ! close file !<<<<<<<<<<<<<<<<<<<<
      Flush(unit=2)
   Enddo
   If(.not.v2x_exists) close(unit=14)
   close(unit=20)
   Return
End Subroutine LOFARQuickData
! ========================
Subroutine PlotSpectra(i_chunk)
   use constants, only : dp,sample
   use DataConstants, only : Time_dim, DataFolder, Diagnostics ! , ChunkNr_dim
   use Chunk_AntInfo, only : Ant_nr, CTime_spectr
   Implicit none
   Integer, intent(in) :: i_chunk
   Integer :: unt
   !
   Real(dp) :: B ! ,Freq, Freq_s(0:Cnu_dim),
   !Integer :: j, ChMax, ChMin,i_file,i_grp,i_dst, ir_file,ir_grp,ir_dst
   !character(len=2) :: chj
   !Real(dp) :: Freq, Freq_s(0:Cnu_dim), B
   !
   Integer :: i_ant, i_time !, i_eo, unt, nxx, StAntID !, sgn
   !Real*8 :: SubSample_Offset, LFRAnt_crdnts(3), RDist, T_Offset,StatAnt_Calib !,StartTime_ms
   CHARACTER(LEN=40) :: GLE_file
   CHARACTER(LEN=6) :: txt
      write(*,*) 'MakePlots'
      write(2,*) 'number of antennas=',Ant_nr(i_chunk)
      Do I_ant=1,Ant_nr(i_chunk)
          write(txt,"(i3.3,'-'i2.2)") I_ant,i_chunk
          !write(2,*) txt, Ant_IDs(I_ant,i_chunk), Ant_Stations(I_ant,i_chunk)
          !
          B=maxval(real(CTime_spectr(:,i_Ant,i_chunk)))
          Open(Unit=9,STATUS='unknown',ACTION='WRITE',FILE=trim(DataFolder)//'LOFAR_Time'//txt//'.dat')
          Do i_time=1,Time_dim
              Write(9,*) i_time, Real(CTime_spectr(i_time,i_Ant,i_chunk))/B, Imag(CTime_spectr(i_time,i_Ant,i_chunk))/B
          Enddo
          close(unit=9)
      Enddo
      !unt=9 ; GLE_file='GLE_file'  ! CurtainPlot
      unt=9 ; GLE_file='CurtainPlot'  !
      Call GLE_script(unt, GLE_file, Ant_nr(i_chunk),i_chunk)
      Open(UNIT=10,STATUS='unknown',ACTION='WRITE',FILE='GLE-plots.sh')
      !write(10,"('gle -d pdf GLE_file.gle')")
      Write(10,"(A)") 'gle -d pdf '//trim(GLE_file)//'.gle'
      !write(10,"('gle -d pdf CurtainPlot.gle')") !  Command to produce curtain plots
      Close(unit=10)
      !
      Return
End Subroutine PlotSpectra
! ===========================================================================
Subroutine GLE_script(unt, file, Ant_nr, i_chunk)
    use DataConstants, only : Time_dim, DataFolder
    use Chunk_AntInfo, only : CTime_spectr, Ant_Stations, Ant_IDs, Ant_pos, Ant_RawSourceDist
    use DataConstants, only : Used_StationNr
    use StationMnemonics, only : Station_ID2Mnem
    use ThisSource, only : PeakPos
    Implicit none
    Integer, intent(in) :: unt, Ant_nr, i_chunk
    Character(Len=30), intent(in) :: file
    integer :: I_ant, i_stat, Stat_nr, Stations(1:Used_StationNr), i_time, i_c
    integer :: A(1), Plot_scale,ch1,ch2,VLine
    Character(len=6) :: txt
    Character(len=6) :: Station_Mnem
    real*8 :: plot_offset,b
    !
    !    B=maxval(real(CTime_spectr(:,1))) ! only normalized spectra are written
    Plot_scale= 1. ! int(B) + 2.
    VLine=Time_dim/2
    ch1=100
    ch2= Time_dim-100
    If( (PeakPos(1).gt. ch1) .and. (PeakPos(1).lt. ch2) ) Then
      VLine=PeakPos(1)
      ch1=Vline-500
      ch2=VLine+500
      If( (PeakPos(2).lt. Time_dim/2) ) Then
         ch1=Vline-PeakPos(2)
         ch2=VLine+PeakPos(2)
      EndIf
    EndIf
    !write(2,*) 'B', B!,Ant_Stations
    !
    Open(UNIT=20,STATUS='unknown',ACTION='WRITE',FILE=trim(file)//'-peak_even.dat')
    Open(UNIT=21,STATUS='unknown',ACTION='WRITE',FILE=trim(file)//'-peak_odd.dat')
    Open(UNIT=UNT,STATUS='unknown',ACTION='WRITE',FILE=trim(file)//'.gle')
    Write(unt,"(A)") '! COMMAND:  gle -d pdf '//trim(file)//'.gle'
    Write(unt,"(A,3(/A),3(/A,I0))") 'size 63 82','set font pstr fontlwidth 0.08 hei 1.2 just CC',&
        'include "../DiscreteColor.gle"',&
        'set lwidth 0.1','t_min = ',ch1,'t_max = ',ch2,'scl = ',Plot_scale
!        'set lwidth 0.1','t_min = 13250 !12500 !0','t_max = 13350 !15000 !',Time_dim,'scl = ',Plot_scale
    Write(unt,"(A,12(/A))")  'amove 4 4','begin graph','  size 55 75','  vscale 1','  hscale 1',&
        '   title  "Time Spectra"','   xtitle "time [samples]"','   ytitle "Amplitude"',&
        '   xaxis min t_min max t_max ! nticks 10','   yaxis  min 0 max 2 dticks 5 dsubticks 1', &
        '   x2labels on',' end graph'
    Write(unt,"(A,i5.5,A,1(/A))")  'amove xg(',Vline,') 4','rline 0 75'
    !
    Stat_nr=0
    Stations(:)=0
    write(2,*) 'maximum between channels',ch1,ch2
    Do I_ant=1,Ant_nr
        B=maxval(abs(CTime_spectr(ch1:ch2,I_ant,i_chunk)))
        A=maxloc(abs(CTime_spectr(ch1:ch2,I_ant,i_chunk)))+CH1-1
        !If( (mod(Ant_IDs(I_ant,i_chunk),2).eq.0) ) then
        !    write(2,"(A,i7,F9.1,9x,I4,I4)") 'maxvl-e',A,B,Ant_Stations(I_ant,i_chunk),Ant_IDs(I_ant,i_chunk)
        !else
        !    write(2,"(A,i7,9x,F9.1,I4,I4)") 'maxvl-o',A,B,Ant_Stations(I_ant,i_chunk),Ant_IDs(I_ant,i_chunk)
        !endif
        !
        If(mod(Ant_IDs(I_ant,i_chunk),2) .eq. 1) then
            write(21,"(I3,I3,I7,4(1x,F8.1))") Ant_Stations(I_ant,i_chunk),Ant_IDs(I_ant,i_chunk), A, &
                Ant_RawSourceDist(I_ant,i_chunk), Ant_pos(:,I_ant,i_chunk)
        else
            write(20,"(I3,I3,I7,4(1x,F8.1))") Ant_Stations(I_ant,i_chunk),Ant_IDs(I_ant,i_chunk), A, &
                Ant_RawSourceDist(I_ant,i_chunk), Ant_pos(:,I_ant,i_chunk)
        endif
        A=MinLoc(Ant_Stations(:,i_chunk), mask=Ant_Stations(:,i_chunk).eq.Ant_Stations(I_ant,i_chunk))
        !write(2,*) I_ant,Ant_Stations(I_ant),A(1)
        If(A(1).eq.I_ant) then
            Stat_nr=Stat_nr+1
            Stations(Stat_nr)=Ant_Stations(I_ant,i_chunk)
            i_stat=Stat_nr
            !write(2,*) 'stat_nr=',Stat_nr
        else
            A=MaxLoc(Stations, mask=Stations.eq.Ant_Stations(I_ant,i_chunk))
            i_stat=A(1)
            !write(2,*) 'i_stat=',i_Stat,Stations(1:Stat_nr)
        endif
        write(txt,"(i3.3,'-'i2.2)") I_ant,i_chunk
        plot_offset=2*i_stat + 2 + mod(Ant_IDs(I_ant,i_chunk),2)
        i_c = I_Ant-11*int(I_Ant/11)
        Write(Unt,901) plot_offset,trim(DataFolder), txt,I_Ant,I_Ant,i_c
901     Format('amove 4 ',F5.2,/'begin graph',/'  size 55 2',/'  vscale 1',&
            /'  hscale 1',/'   NoBox',&
            /'   xaxis min t_min max t_max',/'   x1axis off',&
            /'   yaxis  min -scl max scl',/'   y1axis off',&
            /'     data "',A,'LOFAR_Time',A6,'.dat" d',I0,'=c1,c3',&
            /'     d',I0,' line lwidth 0.04 color MyCol',i0,'$',&
            /' end graph')
        !     let d9=0
        !     d9 line lstyle 1 lwidth 0.01 color black
        !set font pstr fontlwidth 0.06 hei 0.8 just CC
        !set lwidth 0.1
        !begin key
        !nobox
        !position tr
        !text "r=0-1 m" line color red lstyle 1 lwidth 0.1
        !end key
    Enddo
    Do i_stat=1,Stat_nr
        Call Station_ID2Mnem(Stations(I_stat),Station_Mnem)
        plot_offset=2*i_stat  + 3
        Write(unt,902) plot_offset,plot_offset,Station_Mnem
902 Format('amove 4 ',F5.2,/'aline 59 ',F5.2,/'rmove 2 0 ',/'write "',A5,'"')
    Enddo
    !
    Close(unit=unt)
    Close(unit=20)
    Close(unit=21)
    return
End Subroutine GLE_script
!=================================
Subroutine SimulationRead(SourceGuess)
!  simulation input, structured like
!   file: 'SOMELABEL_Structure.dat'  containing several lines with "STATION_ID, Station_name" like
!   001  CS001
!   002  CS002
!
!   For each station a file is expected named like: 'SOMELABEL_CS001.dat' with on
!   line 1:
!   StatStartTime, NrSamples, NrAnt, powr
!   with StatStartTime in milisec, NrSamples=length of time trace, NrAnt=nr of antennas for this station, powr=level of noise power
!   line 2 -- (NrAnt+1), each:
!   Ant_ID, LFRAnt_crdnts=antenna position in (N, E, h)
!   The following should give the timetraces for the antennas where each column corresponds to an antenna
!   line (NrAnt+2) -- (NrAnt+2+NrSamples) each having NrAnt (real) numbers
!  The antenna positions are the same for the odd and even antennas, which is why they are not doubled.
!  There are now (for each station) 4 columns giving the time traces,
!  col1: even antenna at location 1
!  col2: odd antenna at location 1
!  col3: even antenna at location 2
!  and so on.
!
   use constants, only : dp,sample
   use DataConstants, only : Time_dim, Used_StationNr
   Use Chunk_AntInfo, only : LOFAR_name, LOFARNrMax, LOFAR_number, Simulation
   use Chunk_AntInfo, only : StartT_sam
   use Chunk_AntInfo, only : Ant_Stations, Ant_IDs, Ant_nr, Ant_pos
   use Chunk_AntInfo, only : CTime_spectr, Ant_RawSourceDist
   use AntFunCconst, only : Freq_min, Freq_max
   use FFT, only : RFTransform_CF, RFTransform_CF2CT, RFTransform_CF_Filt!,Hann
   Implicit none
   Real*8, intent(in) :: SourceGuess(3) ! = (/ 8280.01,  -15120.48,    2618.37 /)     ! 1=North, 2=East, 3=vertical(plumbline)
   !
   Real(dp) :: RTime_s(1:Time_dim)
   Real*4, allocatable :: RTime_read(:)
   Complex(dp) :: CNu_s(0:Time_dim/2)  !,  CTime_s(1:Time_dim),
   Real(dp) :: nu_Fltr(0:Time_dim/2) !, Av, Bv, FiltFact
   Character(len=12) :: Lab1, Lab2, Lab3, Lab4
   Character(len=6) :: Station_name
   Character(len=5) :: LOFAR_St
   Integer :: i_file, i_ant, i_LOFAR, j_ant, i_sample, k,  AntNr_lw, AntNr_up
   Integer,save :: i_chunk=1, EvenOdd=-1
   Integer :: Cnu_dim, inu1, inu2, i_eo, STATION_ID, Ant_ID, Sample_Offset, NrAnt, NrSamples, nxx, NrAntLine
   Real*8 :: dnu, StatStartTime, SubSample_Offset, LFRAnt_crdnts(3), RDist, T_Offset, Powr !,StatAnt_Calib !,StartTime_ms
   Real(dp) :: Spec(64)
   Character(len=4),save :: Signature='----'
   Logical :: DualPosOnly=.false.
   !INTEGER, PARAMETER :: SEEK_SET = 0, SEEK_CUR = 1, SEEK_END = 2
   INTEGER ::  Unt, Start_read, final_read, NrSamples_prev, StatAntNr! , Read_offset, ierr
   !
   Open(unit=14,STATUS='old',ACTION='read', FILE = 'files/'//TRIM(Simulation)//'_Structure_LBA.dat')
   Cnu_dim=Time_dim/2
   dnu=100./Cnu_dim   ! [MHz] Jones matrix is stored on 1MHz grid
   inu1=Int(Freq_min/dnu)+1
   !inu2=Int(Freq_max/dnu-0.5)+1  ! set integration regime to frequencies within filter band
   inu2=Int(Freq_max/dnu)-1
   nu_Fltr(:)=0.
   nu_Fltr(inu1:inu2)=1.
   !
   Ant_nr(i_chunk)=0
   LOFAR_name(:)='CXnnn'
   LOFAR_number(:)=0
   i_LOFAR=0
   LOFAR_name(:)='X'
   LOFAR_number(:)=0
   Do i_file=1,2*LOFARNrMax! 10 !80
      read(14,*,IOSTAT=nxx) STATION_ID, Station_name, StatAntNr, NrSamples !LOFAR_name(i_file)
      If(nxx.ne.0) exit
      If(StatAntNr.eq.0) cycle
      ! To allow for immaginative station names, however still ending with L or H
      LOFAR_St(1:5)=Station_name(1:5)
      If( COUNT(LOFAR_name(1:i_LOFAR) .eq. LOFAR_St) .eq. 0) Then  ! add this station to the list
         i_LOFAR=i_LOFAR+1
         LOFAR_name(i_LOFAR)=LOFAR_St
         LOFAR_number(i_LOFAR)=STATION_ID/10
      EndIf
      !Open(unit=12,STATUS='old',ACTION='read', Form='unformatted', &
      !   FILE = 'files/'//TRIM(Simulation)//'_'//Station_name//'.udt')
      If(i_file.eq.1) Then
         write(2,*) 'Reading simulated data from files like= "', &
               'files/'//TRIM(Simulation)//'_'//Station_name//'.udt','"'
      EndIf
      !
      EvenOdd=1
      Signature='Dual'
      !Read(12)  StatStartTime,  NrSamples,  NrAnt    ![ms],,&  =noise power
      powr=1.
      !write(2,*) '!SimulationRead-1:', STATION_ID, Station_name, StatAntNr, NrSamples
      !Flush(unit=2)
      !
      If( i_file .eq. 1 ) Then
         Allocate( RTime_read(1:NrSamples))
         NrSamples_prev=NrSamples
      ElseIf(NrSamples_prev .ne. NrSamples) Then
         write(2,*) '********** NrSamples should be equal for all traces:', NrSamples, NrSamples_prev
         stop 'NrSamples unequal in Simulation read'
      EndIf
      !
      Unt=12
      OPEN( Unit=Unt, STATUS='unknown',ACTION='read', Form='unformatted', &
         FILE = 'files/'//TRIM(Simulation)//'_'//Station_name//'.udt')
      AntNr_lw=   Ant_nr(i_chunk)+1
      Call ReadSimulStatHead(Unt, SourceGuess, STATION_ID, StatAntNr, StatStartTime, &
         Ant_Stations(AntNr_lw,i_chunk), Ant_IDs(AntNr_lw,i_chunk), Ant_pos(1,AntNr_lw,i_chunk), &
         Ant_RawSourceDist(AntNr_lw,i_chunk), NrAnt, DualPosOnly)
      !
      !write(2,*) '!SimulationRead-2,', AntNr_lw, StatAntNr, NrAnt, i_chunk, STATION_ID, NrSamples
      !write(2,*) '!SimulationRead-3,', Ant_Stations(AntNr_lw:AntNr_lw+StatAntNr-1,i_chunk)
      !write(2,*) '!SimulationRead-4,', Ant_nr(i_chunk), StatStartTime
      !Flush(unit=2)
      !
      Do j_ant=1,StatAntNr  ! read spectra
      i_ant=Ant_nr(i_chunk)+j_ant
         RDist=Ant_RawSourceDist(i_ant,i_chunk)
         T_Offset=-RDist + StatStartTime/(Sample*1000.d0) -StartT_sam(i_chunk)  ! in units of samples
         !write(2,*) 'T_Offset', T_Offset,RDist, StatStartTime/(Sample*1000.d0)-StartT_sam(i_chunk) , i_ant
         !flush(Unit=2)
         Sample_Offset = INT(T_Offset) ! in units of sample size
         SubSample_Offset = T_Offset - Sample_Offset ! in units of sample size
         !write(2,*) 'Sample_Offset',Sample_Offset,j_ant,NrSamples,Time_dim
         If( (1+Sample_Offset).lt.1) Then
            write(2,*) 'For ',TRIM(Station_name),' first sample ',(1+Sample_Offset), &
               ' too low, reading only from 1 till',NrSamples+Sample_Offset
            If(NrSamples.gt.Time_dim/2) write(2,*) 'warning messages are created (but may be ignored)',&
               ' since the simulated trace is of the order of the internal buffer size',NrSamples,Time_dim
            If((NrSamples+Sample_Offset).lt.100) Then
               write(2,*) 'skip this Station completely (less than 100 readable samples)'
               write(*,*) 'Station ',TRIM(Station_name),' dropped'
               NrAnt=0
               exit
            EndIf
         EndIf
         If( (NrSamples+Sample_Offset).gt.Time_dim) Then
            write(2,*)  'For ',TRIM(Station_name),' last sample ',(NrSamples+Sample_Offset), &
               ' too high, reading only from',Sample_Offset,' till',Time_dim
            If(NrSamples.gt.Time_dim/2) write(2,*) 'warning messages are created (but may be ignored)',&
               ' since the simulated trace is of the order of the internal buffer size',NrSamples,Time_dim
            If((Sample_Offset+100).gt.Time_dim) Then
               write(2,*) 'skip this Station completely (less than 100 readable samples)'
               write(*,*) 'Station ',TRIM(Station_name),' dropped'
               NrAnt=0
               exit
            EndIf
         EndIf
         !
         RTime_s(:)=0.
         Start_read = 1-Sample_Offset
         If(Start_read.lt.1) Start_read=1
         final_read = Time_dim-Sample_Offset
         If(final_read .gt. NrSamples) final_read=NrSamples
         If(Start_read .gt. final_read-50) Then
            write(2,*) 'Too few samples to read; Start, final:',Start_read, final_read, Sample_Offset, &
                  j_ant, STATION_ID, Station_name
            stop 'Too few samples in simulation read'
         EndIf
         read(Unt,IOSTAT=nxx) RTime_read(1:NrSamples)
         RTime_s(Start_read+Sample_Offset: final_read+Sample_Offset)=RTime_read(Start_read: final_read)/sqrt(Powr)  ! Since power level is normalized to 100. in rest of code
         !write(2,*) 'total power:', RTime_read(Start_read:Start_read+4)
         !write(2,*) 'total power:', RTime_read(Start_read), RTime_read(final_read), &
         !   sum(RTime_read(Start_read: final_read)**2)/(final_read-Start_read), Powr
         Call RFTransform_CF_Filt(RTime_s,nu_fltr,-SubSample_Offset,Cnu_s)
         Call RFTransform_CF2CT(Cnu_s,CTime_spectr(1,i_ant,i_chunk) )
         !write(2,*) 't-trace:', i_ant,i_chunk, CTime_spectr(Start_read,i_ant,i_chunk), CTime_spectr(final_read,i_ant,i_chunk)
         !
      Enddo ! j_ant=1,NrAnt
      Ant_nr(i_chunk)=Ant_nr(i_chunk) + StatAntNr
      !
   9  Continue
      Close(Unit=Unt)

   Enddo !  i_file=1,StationNrMax
   Close(unit=14)
   DeAllocate( RTime_read )
   If(Ant_nr(i_chunk).lt.8) Then
      write(2,*) 'number of antennas=',Ant_nr(i_chunk),' less than lower limit.'
      stop 'too few antennas'
   EndIf
   !
   ! stop
   !
   Return
   !
End Subroutine SimulationRead
!++++++++++++++++++++++++++++++++++++=
   Subroutine ReadSimulStatHead(Unt, SourceGuess, STATION_ID, StatAntNr,  StatStartTime, &
      Ant_Stations, Ant_IDs, Ant_pos, Ant_RawSourceDist, NrAnt, DualPosOnly)
   use constants, only : dp,sample
   !use DataConstants, only : Time_dim, Used_StationNr
   !Use Chunk_AntInfo, only : LOFAR_name, LOFARNrMax, LOFAR_number, Simulation
   !use Chunk_AntInfo, only : StartT_sam
   Implicit none
   Integer, intent(in) :: Unt, StatAntNr,  STATION_ID
   Real(dp), intent(in) :: SourceGuess(1:3)
   Real(dp), intent(out) :: StatStartTime, Ant_pos(1:3,1:StatAntNr), Ant_RawSourceDist(1:StatAntNr)
   Integer, intent(out) :: Ant_Stations(1:StatAntNr), Ant_IDs(1:StatAntNr), NrAnt
   Logical, intent(in) :: DualPosOnly
   Integer :: NrtSamples, Ant_ID, i_ant, i_eo, nxx
   Character(len=4) :: EvOd
   Real(dp) :: LFRAnt_crdnts(1:3), RDist
   !
   ! Structure of this unformatted file
   ! rec 1: StatStartTime [ms],  NtSamples, Ant_nr [=number of different antennas (2 for each dipole)]
   !  followed by 'j_ant=1:ant_nr' data for each antenna
   ! rec 2..N: ('Dual' or 'Even' or 'Odd'), Ant_IDs(j_ant), Ant_pos(:,j_ant) ! info for dipole 'j_ant'
   ! rec N+j_ant: time trace antenna 'j_ant' (real*4)
   ! these records are repeated.
   ! at present all dipoles are necessarily 'Dual'
   !
   Read(Unt)  StatStartTime,  NrtSamples,  NrAnt    ![ms],,&  =noise power
   !IF(NrAnt.ne.StatAntNr) Then
   !   write(2,*) 'Mismatch in number of antennas',NrAnt,StatAntNr,' for this station: ',STATION_ID
   !   Stop 'ReadSimulStatData'
   !EndIf
   i_ant=0
   Do
      Read (Unt,IOSTAT=nxx) EvOd, Ant_ID, LFRAnt_crdnts
      !write(2,*) i_ant, STATION_ID, EvOd, Ant_ID, LFRAnt_crdnts
      If(DualPosOnly) Then
         If(nxx.ne.0) exit
         If((EvOd.eq."Even") .or. (EvOd.eq."Odd ")) cycle
         If(EvOd.ne."Dual") exit
      EndIf
      Call RelDist(SourceGuess,LFRAnt_crdnts,RDist)
      i_ant=i_ant+1
      Ant_Stations(i_ant)=STATION_ID
      Ant_IDs(i_ant )=Ant_ID
      Ant_pos(:, i_ant )=LFRAnt_crdnts(:)
      Ant_RawSourceDist(i_ant)=RDist         ! units of samples
      i_eo=modulo(Ant_ID,2)
      If( (i_eo.eq.1) .and. (EvOd .ne. 'Odd ')) Then
         Write(2,*) '!ReadSimulStatData: parity problem with antenna', EvOd, Ant_ID
         Stop 'ReadSimulStatData'
      EndIf
      !
      If(EvOd .eq. 'Dual') Then
         i_ant=i_ant+1
         Ant_Stations(i_ant )=STATION_ID
         Ant_IDs(i_ant )=Ant_ID+1
         Ant_pos(:, i_ant )=LFRAnt_crdnts(:)
         Ant_RawSourceDist(i_ant )=RDist         ! units of samples
      EndIf
      NrAnt=i_ant
      If(i_ant.ge.StatAntNr) exit
   EndDo
   return
End Subroutine ReadSimulStatHead
!+++++++++++++++++=======================================
!However, if we only know the size of each item but not the size of the records on a file we can use recl=1 on the OPEN statement to have the I/O list itself determine how many items to read:
!
!Example: Direct-access read, variable-length records, recl=1:
!
!demo% cat Direct3.f
!	integer u, v, w, x, y, z
!	open( 1, access='DIRECT', recl=1 )
!	read( 1, rec=1 ) u, v, w
!	read( 1, rec=13 ) x, y, z
!	write(*,*) u, v, w, x, y, z
!	end
!demo% f77 -silent Direct3.f
!demo% a.out
!------------------
!    open(unit=1, file='bytes.bin', access='stream', status='replace', &
!       & action='write', iostat=status)
!
!    write(1, iostat=status) i8
!    inquire(1, POS=my_pos)
!    print *, "Second byte will be written at the position", my_pos
!    write(1, iostat=status) i8
!    write(1, iostat=status) i8
!    write(1, iostat=status) i8
!
!    inquire(1, POS=final_pos)
!    print *, "Temp final position (unwritten) ", final_pos

!INTEGER :: file_pos
!INQUIRE(UNIT=iu, POS=file_pos)   !  stream access
!READ (iu,"()", ADVANCE='NO', POS=file_pos)
!
! ========================
