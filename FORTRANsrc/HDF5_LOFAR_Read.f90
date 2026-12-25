!************************************************************
!
!  This example shows how to recursively traverse a file
!  using H5Ovisit.  The program prints all of
!  the objects in the file specified in FILE.  The default
!  file used by this example implements the structure described
!  in the User's Guide, chapter 4, figure 26.
!
!  This file is intended for use with HDF5 Library version 1.8
!  with --enable-fortran2003
!
!************************************************************
!===========================
!=======================================================
Module HDF5_LOFAR_Read
   USE HDF5
   USE ISO_C_BINDING
   !use DataConstants, only : Production
   use Constants, only : dp
   IMPLICIT NONE
   !
!   INTEGER(HID_T), save :: file_ID ! File Handle
!   INTEGER(HID_T), save :: group_id, dset_id ! handles
   INTEGER :: hdferr
   Integer :: LOFAR_vers=0
   Integer, parameter   :: Fields_max=3   ! number of fields per file
   Integer              :: Fields_nr   ! number of fields per file
   Character(len=150)   :: Fields_names(Fields_max)
   Integer, parameter   :: FldAnt_max=100 ! Max nr of antennas per field
   Integer              :: FldAnt_nr(Fields_max)
   Character(len=150)   :: FldAnt_names(1:Fields_max, 1:FldAnt_max)
   Logical, save        :: PrintList=.true.
   !Logical, save        :: ListAloud=.false.
   Logical, save        :: ListAloud=.true.
   !
CONTAINS
!------------------------
!=========================================
!=========================================
!================================
!=====================================================
!=======================================================
!=========================================
Subroutine ListGroups2(filename, file_ID, status)
! based on MODULE g_visit from example "h5ex_g_visit_F03.f90" supplied by the HDF-group
! Open the file for future reading &
! obtain a list of Group_Names on this file
!
!   USE HDF5
!   USE ISO_C_BINDING
   IMPLICIT NONE
   !
   CHARACTER(LEN=*), intent(in) :: filename
   INTEGER(HID_T), intent(out) :: file_ID ! File Handle
   INTEGER, intent(out) :: status
   TYPE(C_FUNPTR) :: funptr
   TYPE(C_PTR) :: ptr
   INTEGER :: ret_value
   !
   ! CALL h5open_f(status)
   CALL H5Fopen_f(filename, H5F_ACC_RDONLY_F, file_ID, status)
   If(status.ne.0) Then
      WRITE(2,'(A,a,A)') '**** Problems opening HDF5-file "', trim(filename),'"'
      return
   EndIf
  !
  If(PrintList) WRITE(2,'(A,a,A)') 'Objects HDF5-file "', trim(filename),'":'
  If(PrintList) WRITE(*,'(A,a)') "Objects HDF5-file:", trim(filename)
  !write(2,*) 'ListGroups:Status', status
  !
  funptr = C_FUNLOC(LOFAR2_Structure) ! This is where the fun is
  CALL H5Ovisit_f(file_ID, H5_INDEX_NAME_F, H5_ITER_NATIVE_F, funptr, C_NULL_PTR, ret_value, status)
  If(PrintList) write(2,*) 'Finish table of content,', status
  !If(PrintList) Flush(unit=2)
  PrintList=ListAloud
  !
  Return
End Subroutine ListGroups2
!================================
  INTEGER FUNCTION LOFAR2_Structure(loc_id, name, info, cptr) bind(C)
!************************************************************
!
!  Operator function for H5Ovisit.  This function prints the
!  name and type of the object passed to it.
!
!  Reads the structure of the LOFAR H5 files
! For LOFAR2,0 the expected structure is
!  expected structure is like/  (Group)
!  /lba_fields  (Group)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA  (Group)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles  (Group)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles/DIPOLE_CS004_LBA81X  (Group)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles/DIPOLE_CS004_LBA81Y  (Group)
!  .
!  .
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data  (Group)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data/DIPOLE_CS004_LBA81X  (Dataset)
!  /lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data/DIPOLE_CS004_LBA81Y  (Dataset)
!  ..
!
!  assumes that "lba_fields" is there and may contain several fields
!  assumes that for each field there are two groups, "dipoles" and "dipoles_data"
!  assumes each of these groups contain the same antenna names
!
! Otherwise LOFAR1.0 data structure is expected
!
!
!  For both cases the routine fills out:
!  Integer, save :: Field_used=0
!  CHARACTER(LEN=40),save :: Field_name(1:Field_max)
!  Integer, save :: Ant_used(1:Field_max)
!  CHARACTER(LEN=40),save :: Ant_name(1:Field_max,1:FieldAnt_max)
!************************************************************
!   USE HDF5
!   USE ISO_C_BINDING
   !use LOFAR2_DataFiles, only : Field_max, Field_used, Field_name
   !use LOFAR2_DataFiles, only : FieldAnt_max, Ant_used, Ant_name
   !use HDF5_LOFAR_Read, only : LOFAR_vers
   IMPLICIT NONE
   !
   integer, parameter :: TxtLen=100
   INTEGER(HID_T), VALUE :: loc_id
   CHARACTER(LEN=1), DIMENSION(1:TxtLen) :: name ! We must have LEN=1 for bind(C) strings
                                           ! in order to be standard compliant
   TYPE(H5O_info_t) :: info
   CHARACTER(LEN=TxtLen) :: name_string
   TYPE(C_PTR) :: cptr
   INTEGER   :: i
   Integer :: NameStrt
   Integer :: NameEnd
    !
    name_string = ' '
    NameStrt=1
    DO i = 1, TxtLen
       IF(name(i)(1:1).EQ.C_NULL_CHAR) EXIT ! Read up to the C NULL termination
       name_string(i:i) = name(i)(1:1)
       IF(name(i)(1:1).EQ.'/') NameStrt=i+1 ! Read up to the C NULL termination
    EndDO
    NameEnd=i
    !
    If(PrintList) WRITE(2,"('! LOFAR Data: ')",ADVANCE="NO")  !  Print root group in object path
    !
    ! Check if the current object is the root group, and if not print the full path name and type.
    !
    IF(name(1)(1:1) .EQ. '.')THEN         ! Root group, do not print '.'
        If(PrintList) WRITE(2,"('  (Main)')")
        Fields_nr=0
    ELSE
      If(LOFAR_vers.eq.0) Then
        ! If(PrintList) write(2,*,ADVANCE="NO") ' name:',NameStrt,NameEnd,name_string(NameStrt:NameStrt+14)
         If(name_string(NameStrt:NameEnd).eq."lba_fields") Then
            LOFAR_vers=3
         ElseIf(name_string(NameStrt:NameStrt+13).eq."ANTENNA_FIELD_") Then
            LOFAR_vers=2
         Else
            LOFAR_vers=1
         EndIf
         If(PrintList) write(2,"(A,I2,A)",ADVANCE="NO") 'sets LOFAR_vers=',LOFAR_vers,', name= '
      EndIf
      If(LOFAR_vers.eq.3) Then  ! temporary LOFAR2.0 format, already phased out
         ! LOFAR2.0: lba_fields  (Group)
         ! A list of fields follows:
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA  (Group)
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles  (Group)
         ! A list of dipoles follows:
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles/DIPOLE_CS004_LBA81X  (Group)
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles/DIPOLE_CS004_LBA81Y  (Group)
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles/DIPOLE_CS004_LBA95Y  (Group)
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data  (Group)
         ! A list data for dipoles follows:
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data/DIPOLE_CS004_LBA81X  (Dataset)
         ! LOFAR2.0: lba_fields/ANTENNA_FIELD_CS004_LBA/dipoles_data/DIPOLE_CS004_LBA81Y  (Dataset)
         IF(info%type.EQ.H5O_TYPE_GROUP_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Group)")') TRIM(name_string)
            !Write(2,*) 'LOFAR2: ',name_string(NameStrt:NameEnd)
            If(name_string(NameStrt:NameStrt+13).eq.'ANTENNA_FIELD_') then
               !Write(2,*) 'Open a new antenna field named:',name_string(NameStrt+14:NameEnd)
               Fields_nr=Fields_nr+1
               If(Fields_nr.le.Fields_max) then
                  Fields_names(Fields_nr)=name_string
                  FldAnt_nr(Fields_nr)=0
               Else
                  If(PrintList) write(2,"(A,i0)") 'More groups than expected, Group_nr=',Fields_nr, ', max=', Fields_max
               Endif
               !
               FldAnt_nr(Fields_nr)=0
               !
               !Field_used=Field_used+1
               !Field_name(Field_used)=name_string(NameStrt+14:NameEnd)
               !Ant_used(Field_used)=0
            ElseIf(name_string(NameStrt:NameStrt+6).eq.'DIPOLE_') then
               !Write(2,*) 'A new antenna in this field named:',name_string(NameStrt+13:NameEnd)
               !Ant_used(Field_used)=Ant_used(Field_used)+1
               !Ant_name(Field_used,Ant_used(Field_used))=name_string(NameStrt+16:NameEnd)
               !
               FldAnt_nr(Fields_nr)=FldAnt_nr(Fields_nr)+1
               If(FldAnt_nr(Fields_nr).le.FldAnt_max) Then
                  FldAnt_names(Fields_nr,FldAnt_nr(Fields_nr))=name_string(NameStrt+7:NameEnd)
               Else
                  Write(2,*) '***** Too many antennas for this field, #=', FldAnt_nr(Fields_nr)
               EndIf
            ElseIf(name_string(NameEnd-7:NameEnd).eq.'_fields') then
               If(PrintList) Write(2,*) 'A list of fields follows:'
            ElseIf(name_string(NameStrt:NameEnd).eq.'dipoles') then
               If(PrintList) Write(2,*) 'A list of dipoles follows:'
            ElseIf(name_string(NameStrt:NameEnd).eq.'dipoles_data') then
               If(PrintList) Write(2,*) 'A list data for dipoles follows:'
            ElseIf(name_string(NameEnd-5:NameEnd).eq.'_date') then
               If(PrintList) Write(2,*) 'A new data-group be opened:'
            Else
               If(PrintList) Then
                  write(2,"(A,i0)") 'diff group than expected,'
                  Write(2,*) 'Field= "',name_string(NameStrt:NameStrt+13),'"'
                  Write(2,*) 'Dipole= "',name_string(NameStrt:NameStrt+7),'"'
                  Write(2,*) '_f= "',name_string(NameEnd-7:NameEnd),'"'
               EndIf
            Endif
         !write(2,*)
          !
         ELSE IF(info%type.EQ.H5O_TYPE_DATASET_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Dataset)")') TRIM(name_string)
         ELSE IF(info%type.EQ.H5O_TYPE_NAMED_DATATYPE_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Datatype)")') TRIM(name_string)
         ELSE
            If(PrintList) WRITE(2,'(A,"  (Unknown)")') TRIM(name_string)
         EndIF
      ElseIf(LOFAR_vers.eq.2) Then  !  LOFAR2.0 format, Same structure as for LOFAR1
         ! LOFAR Data: ANTENNA_FIELD_CS001_LBA  (Group)
         ! LOFAR Data: ANTENNA_FIELD_CS001_LBA/DIPOLE_CS001_LBA83X  (Dataset)
         ! LOFAR Data: ANTENNA_FIELD_CS001_LBA/DIPOLE_CS001_LBA83Y  (Dataset)
         IF(info%type.EQ.H5O_TYPE_GROUP_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Group)")') TRIM(name_string)
            Fields_nr=Fields_nr+1
            If(Fields_nr.le.Fields_max) then
               Fields_names(Fields_nr)=name_string
               FldAnt_nr(Fields_nr)=0
            Else
               write(2,"(A,i0)") 'More groups than expected, Group_nr=',Fields_nr, ', max=', Fields_max
            Endif
            !
         ELSE IF(info%type.EQ.H5O_TYPE_DATASET_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Dataset)")') TRIM(name_string)
            FldAnt_nr(Fields_nr)=FldAnt_nr(Fields_nr)+1
            If(FldAnt_nr(Fields_nr).le.FldAnt_max) Then
               FldAnt_names(Fields_nr,FldAnt_nr(Fields_nr))=name_string
            Else
               Write(2,*) '***** Too many antennas for this field, #=', FldAnt_nr(Fields_nr)
            EndIf
         ELSE IF(info%type.EQ.H5O_TYPE_NAMED_DATATYPE_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Datatype)")') TRIM(name_string)
         ELSE
            If(PrintList) WRITE(2,'(A,"  (Unknown)")') TRIM(name_string)
         EndIF
      Else
         ! LOFAR1.0: /Station003  (Group)
         ! LOFAR1.0: /Station003/003006048  (Dataset)
         ! LOFAR1.0: /Station003/003006049  (Dataset)
         ! LOFAR1.0: /Station003/003006054  (Dataset)
         ! LOFAR1.0: /Station003/003006055  (Dataset)
         ! LOFAR1.0: /Station003/003011090  (Dataset)
         ! LOFAR1.0: /Station003/003011091  (Dataset)
         ! LOFAR1.0: Group#1 :Station003
         IF(info%type.EQ.H5O_TYPE_GROUP_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Group)")') TRIM(name_string)
            Fields_nr=Fields_nr+1
            If(Fields_nr.le.Fields_max) then
               Fields_names(Fields_nr)=name_string
               FldAnt_nr(Fields_nr)=0
            Else
               write(2,"(A,i0)") 'More groups than expected, Group_nr=',Fields_nr, ', max=', Fields_max
            Endif
            !
         ELSE IF(info%type.EQ.H5O_TYPE_DATASET_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Dataset)")') TRIM(name_string)
            FldAnt_nr(Fields_nr)=FldAnt_nr(Fields_nr)+1
            If(FldAnt_nr(Fields_nr).le.FldAnt_max) Then
               FldAnt_names(Fields_nr,FldAnt_nr(Fields_nr))=name_string
            Else
               Write(2,*) '***** Too many antennas for this field, #=', FldAnt_nr(Fields_nr)
            EndIf
         ELSE IF(info%type.EQ.H5O_TYPE_NAMED_DATATYPE_F)THEN
            If(PrintList) WRITE(2,'(A,"  (Datatype)")') TRIM(name_string)
         ELSE
            If(PrintList) WRITE(2,'(A,"  (Unknown)")') TRIM(name_string)
         EndIF
      EndIf  !!  end LOFAR options
    EndIF
    !
    LOFAR2_Structure = 0 ! return successful
  End FUNCTION LOFAR2_Structure
!==========================================
End Module HDF5_LOFAR_Read
!=======================================================
! ===============================================
Module HDF5_DataRead
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   Integer, parameter :: List_dim=1500       ! all for quick retrieval of data
   INTEGER(HID_T),save :: file_id_list(List_dim)       ! File identifier
   !INTEGER(HID_T),save :: group_id_list(List_dim) ! handles
   INTEGER(HID_T),save :: dset_id_list(List_dim) ! handles
   !Character(len=150),save ::  Group_name_list(0:List_dim)
   CHARACTER(LEN=140),save :: filename_list(0:List_dim)
   Character(len=150),save ::  DSet_name_list(0:List_dim)
   Integer, save           :: list_max=1
CONTAINS
! ===============================================
Subroutine GetDataChunk(filename, DSetName, Chunk, DSet_offset, DSet_dim, DataReadErr)
!     Stores the handles used previously for more efficient reading in the impulsive imager (or in A-TRID)
!Subroutine GetDataChunk(GroupName,DSetName, Chunk, DSet_offset, DSet_dim, prnt, DataReadErr)
   use DataConstants, only : Production
  IMPLICIT NONE
  CHARACTER(LEN=*), intent(in) :: filename
  CHARACTER(LEN=*), intent(in) :: DSetName     ! Dataset name
  Integer, intent(in) :: DSet_offset, DSet_dim
  Integer*2, intent(out) :: Chunk(:)
  !logical, intent(in), optional :: prnt
  integer, intent(out), optional :: DataReadErr
  !INTEGER(HID_T), intent(in), optional :: file_ID
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
  !
  logical :: Dset_get, prn, CloseH5=.false.
!-----------
  INTEGER     ::   error=0 ! Error flag
  INTEGER     ::   List_nr, hdferr, file_nr
  !
  !prn=.true.
  !If(present(prnt)) then
  !  prn=prnt
  !Endif
   !
   If(list_max.eq.1) filename_list(:)='.'  ! Initialize
   !write(2,*) '-----',list_max,trim(filename),' ; ',trim(GroupName),' ; ',trim(DSetName)
   error=0
   hdferr=0
   DataReadErr=0
   file_nr=0
   Do List_nr=1,List_max ! one beyond the latest used ! Check wether the same dataset has been used before
   ! Note: group name is not needed here !!!!!!!!!!!!!!!!
      !write(2,*) 'GetDataChunk:List_nr1=',List_nr,trim(filename),' ; ',trim(DSetName)
      !flush(unit=2)
 !     If((filename_list(List_nr).eq.trim(filename)) .and. & !(Group_name_list(List_nr).eq.trim(GroupName)) .and. &
 !           (DSet_name_list(List_nr).eq.trim(DSetName))) then
 !        write(2,*) '!GetDataChunk, repeated use of opened file: ',trim(DSetName), List_nr
 !        exit ! The data-file is opend already with this list_nr
!
      If( filename_list(List_nr).eq.trim(filename) ) Then
         file_nr=List_nr
         If( DSet_name_list(List_nr).eq.trim(DSetName) ) then
            !write(2,*) '!GetDataChunk, repeated use of opened file: ',trim(DSetName), List_nr
            goto 1 ! The data-file is opend already with this list_nr
         EndIf
      EndIf
   Enddo
   !
   ! Not found; add a new entry to the list
   List_nr=List_max
   filename_list(List_nr) = trim(filename)
   DSet_name_list(List_nr) = trim(DSetName)
   !write(2,*) 'GetDataChunk:List_nr=',List_nr,trim(filename),' ; ',trim(DSetName)
   !flush(unit=2)
   If( file_nr.eq.0 ) then ! File was not opened before; a new file is opened
      !write(2,*) 'file'
      CALL h5fopen_f (trim(filename), H5F_ACC_RDONLY_F, file_id_list(List_nr), error)
      If(error.ne.0) then
         write(2,*) '****** Error in GetDataChunk: ',trim(filename),' ; ',trim(DSetName)
         write(2,*) 'Non-existing file?'
         write(*,*) 'Non-existing file????'
         Stop 'GetDataChunk: file-open problem'
      endif
   Else ! only a new dataset needs to be opened
      file_id_list(List_nr)=file_id_list(file_nr)
   Endif
   !
   CALL h5dopen_f (file_id_list(List_nr), DSetName, dset_id_list(List_nr), hdferr)
   !write(2,*) '!opend HDF5: #',List_nr,', "',trim(filename),'" "', trim(DSetName),'"'
   If(hdferr.ne.0) then
      write(2,*) '****** Error in GetDataChunk, h5dopen_f: ', trim(DSetName)
      write(2,*) 'Probably due to a broken SSHFS connection to the data repository; retry or restore'
      write(*,*) 'Lost SSHFS connection to data repository???'
      DataReadErr=10
      Return
      !Stop 'GetDataChunk: data-open problem'
   Endif
   list_max=list_max+1
   If(list_max.gt.List_dim) then
      Write(2,*) 'ERROR: list_max .gt. List_dim:',list_max,' .gt.',List_dim
      Stop 'GetDataChunk: data-list exceeded'
   Endif
   !
 1  continue
   !
   !write(2,*) '!Call DataRead from: "',trim(filename),'" "', trim(DSetName),'"',List_nr, List_max, dset_id_list(List_nr)
   Call DataRead(dset_id_list(List_nr), Chunk, DSet_offset, DSet_dim)
   If(hdferr.ne.0) then
     If(.not. Production) write(*,*) '!!HDF5 error captured for antenna ',trim(DSetName),', no problem!!!'
     If(.not. Production) write(2,*) 'error in call to h5dread_f, data for antenna ',trim(DSetName),' are zeroed'
     Chunk=0
     !DataReadErr=-1
     hdferr=0
   endif
   !
   If(CloseH5) then
      Do List_nr=1,list_max-1
         CALL h5dclose_f(dset_id_list(List_nr), error)
         If(hdferr.ne.0) write(2,*) 'dclose err in getdatachunk'
         !CALL h5gclose_f(group_id_list(List_nr), error)
         CALL h5fclose_f(file_id_list(List_nr), error)
      Enddo
      CALL h5close_f(error)
  Endif
  !
  Return
End Subroutine GetDataChunk
! ===============================================
Subroutine CloseDataFiles()
   IMPLICIT NONE
  ! INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER     ::   hdferr=0 ! Error flag
   INTEGER     ::   List_nr
  !CHARACTER(LEN=140) :: filename
   !
   Do List_nr=1,list_max-1  !  list_max-1,2,-1
      CALL h5dclose_f(dset_id_list(List_nr), hdferr)
         If(hdferr.ne.0) write(2,*) 'dclose err in closedatafiles1', List_nr, list_max, dset_id_list(List_nr)
      !write(2,*) 'closing file handle#',List_nr,trim(filename_list(List_nr)), &
      !   '; ',trim(Group_name_list(List_nr)),'; ',trim(DSet_name_list(List_nr))
      If(filename_list(List_nr).ne.filename_list(List_nr+1)) then ! close group and file
         !CALL h5gclose_f(group_id_list(List_nr), error)
         CALL h5fclose_f(file_id_list(List_nr), hdferr)
         !write(2,*) 'closing file and group',error
         !write(2,*) List_nr,trim(filename_list(List_nr))
         !write(2,*) List_nr-1,trim(filename_list(List_nr-1))
      EndIF
      !CALL h5close_f(error)
      If(hdferr.ne.0) then
         write(2,*) 'H5 closing error code=',hdferr, List_nr, dset_id_list(List_nr)
         exit
      EndIf
   Enddo
   list_max=1
!   List_nr=list_max
!   CALL h5dclose_f(dset_id_list(List_nr), hdferr)
!         If(hdferr.ne.0) write(2,*) 'dclose err in closedatafiles2'
!   CALL h5fclose_f(file_id_list(List_nr), hdferr)
   !CALL h5close_f(error)
!   flush(unit=2)
   Return
End Subroutine CloseDataFiles
!==========================================
End Module HDF5_DataRead
!================================

Subroutine Read_AuxillaryData(File_id, LOFAR_vers,PrintAttList, FieldGroupName, FldAnt_name,AntType, STATION_ID, &
            Ant_ID, AntDataName, LFRAnt_crdnts, DATA_LENGTH, LOFAR_DipoleCal, gain, SAMPLE_NUMBER_first, Absolute_TIME, &
            dset_id )
   USE HDF5
   USE ISO_C_BINDING
   Use constants, only : dp,sample, sample_ms
   Use StationMnemonics, only : LOFAR_Mnem2ID !Station_ID2Mnem
   use datetime, only : toString, fromEpoch ! ,time,
   Implicit none
   INTEGER(HID_T), intent(in) :: File_id ! handles
   Integer, intent(in) ::  LOFAR_vers, AntType
   Logical, intent(in) :: PrintAttList
   Character(LEN=*), intent(in) :: FieldGroupName, FldAnt_name
   Integer, intent(out) :: STATION_ID, Ant_ID, DATA_LENGTH, SAMPLE_NUMBER_first, Absolute_TIME
   Character(LEN=*) :: AntDataName
   Real(dp), intent(out) :: LFRAnt_crdnts(1:3), LOFAR_DipoleCal, gain
   INTEGER(HID_T), intent(out) ::  dset_id ! handles
   INTEGER(HID_T) :: group_id ! , dapl_id ! handles
   Integer :: NVal, i_eo
   Character(len=150) :: AntGroupName
   Character(len=5) :: LOFAR_Mnem
   !Character(len=6) :: Station_Mnem
   Character(len=1) :: POLARIZATION
   Real(dp) :: phi0
   !
   Integer :: nxx, LOFAR_ID, attr_num, error, hdferr, Iarg(1) !
   Real(dp) :: Rarg(1), sigma
   !type(Time)  :: tTime
   !integer     :: iEpoch   ! Unix Epoch, displacement, in seconds, of time from the Local Epoch, that is 01. 01. 1970
   logical     :: lTeeForm=.true. ! optional argumet; .true.: string with a T separator as in 2023-03-08T10:30:00; .false. (default): blank
   !
!   write(2,*) '!Read_Aux:',LOFAR_vers, AntType,PrintAttList,TRIM(FieldGroupName), TRIM(FldAnt_name)
!      flush(2)
   If(LOFAR_vers.eq.3) Then
      AntGroupName=trim(FieldGroupName)//'/dipoles/DIPOLE_'//trim(FldAnt_name)
!      write(2,*) 'AntGroupName',AntGroupName
!      flush(2)
      CALL h5gopen_f(file_id, AntGroupName, group_id, hdferr)
      If(PrintAttList) Call AttrList(file_id, group_id, AntGroupName, attr_num)
      !  Read the attributes of interest
!                    1 !AttrRead integer "ANTENNA_ID", =          81
!                    3 !AttrRead float "ANTENNA_POSITION", =   3826677.3731879923        460920.98165824648        5064826.7465038002
!                    4 !AttrRead float "ANTENNA_POSITION_EPOCH", =   2026.0000000000000
!                    5 !AttrRead string "ANTENNA_POSITION_FRAME", = "ITRF2014"
!                    6 !AttrRead string "ANTENNA_POSITION_UNIT", = "m"
!                    8 !AttrRead float "CABLE_DELAY", =   4.6552540000000000E-007
!                    9 !AttrRead string "CABLE_DELAY_UNIT", = "s"
!                   12 !AttrRead float "CLOCK_OFFSET_DELAY", =   0.0000000000000000
!                   13 !AttrRead string "CLOCK_OFFSET_DELAY_UNIT", = "s"
!                   14 !AttrRead float "CLOCK_OFFSET_PHASE_ZERO", =   0.0000000000000000
!                   15 !AttrRead string "CLOCK_OFFSET_PHASE_ZERO_UNIT", = "rad"
!                   16 !AttrRead integer "DATA_LENGTH", =  1384772000
!                   19 !AttrRead string "FILTER_SELECTION", = "LBA_30_90"
!                   20 !AttrRead integer "NYQUIST_ZONE", =           0
!                   21 !AttrRead string "POLARIZATION", = "X"
!                   22 !AttrRead integer "SAMPLES_PER_FRAME", =        2000
!                   23 !AttrRead integer "SAMPLE_NUMBER", =   107614016
!                   25 !AttrRead integer "TIME", =  1780066217
!  \(\text{dB} = 10 \times \log_{10}(P_{\text{out}} / P_{\text{in}})\).
!   PowerNorm should be equal to power when received power in the antenna = 100
    !  NVal= 1  ; Call ReadDblAtt(group_id, "CABLE_LOSS", RArg, NVal) ; PowerNorm=10.**(-RArg(1))
      Call GetPosition(LOFAR_vers, group_id, LFRAnt_crdnts)
      NVal=1  ; Call ReadIntAtt(group_id, "DATA_LENGTH", Iarg, NVal) ; DATA_LENGTH=Iarg(1)
      NVal=1  ; Call ReadIntAtt(group_id, "TIME", Iarg, NVal)        ; Absolute_TIME=Iarg(1)
    !  NVal= 1  ; Call ReadDblAtt(group_id, "CABLE_DELAY", RArg, NVal)
    !     sigma=RArg(1)
      NVal= 1  ; Call ReadDblAtt(group_id, "CLOCK_OFFSET_DELAY", RArg, NVal)
         sigma= RArg(1)
      Call GetAntTiming(group_id, LOFAR_DipoleCal, phi0,gain)
! cable loss %=   1.8197008586099826E-003 , cable delay=   93.105080000000001      [samples], calibr=  0.64169565377933269      [samples]
!      write(2,"(A,F8.5,A,F7.2,A,F6.3,A,F5.2,A,F6.3)") 'cable gain=',PowerNorm*100.,'%, cable delay=',sigma/sample, &
      NVal=1  ; Call ReadIntAtt(group_id, "SAMPLE_NUMBER", Iarg, NVal) ; SAMPLE_NUMBER_first=Iarg(1)
      !
      Call ReadStrAtt(group_id, "POLARIZATION", POLARIZATION, NVal)
!        i_eo=0 (even=Y-dipoles)
      If(POLARIZATION.eq.'X') Then
         i_eo=1
      ElseIf(POLARIZATION.eq.'Y') Then
         i_eo=0
      Else
         write(2,*) '**** a non-valid Antenna polarization is encountered: ',POLARIZATION
         stop 'POLARIZATION'
      EndIf
      Call ReadStrAtt(group_id, "STATION_NAME", LOFAR_Mnem, NVal)
      Call LOFAR_Mnem2ID(LOFAR_Mnem,LOFAR_ID)
      !
      NVal=1  ; Call ReadIntAtt(group_id, "ANTENNA_ID", Iarg, NVal)
         Ant_ID=Iarg(1)
      If(Ant_ID.lt.48) Then  ! LBA-inner in LOFAR1 notation
         Ant_ID=Ant_ID*2+i_eo
         STATION_ID=LOFAR_ID*10 + AntType + 2
      Else    ! LBA-outer in LOFAR1 notation
         Ant_ID=(Ant_ID-48)*2+i_eo
         STATION_ID=LOFAR_ID*10 + AntType
      EndIf
      !
      CALL h5gclose_f(group_id, error)
      write(2,"(4A,I5,I3, A,F6.1,A,F7.1, A,F7.2,A,F6.3,A,F5.2)") '=== ',trim(FldAnt_name), &
         ' @',toString(fromEpoch(Absolute_TIME),lTeeForm), STATION_ID, Ant_ID, &
         ' Start@',SAMPLE_NUMBER_first*sample_ms,'[ms], stop@',(SAMPLE_NUMBER_first+DATA_LENGTH)*sample_ms, &
         '[ms], Station delay=',sigma/sample, '[samples], delta_t=', LOFAR_DipoleCal/sample, '[samples], rel.gain=',gain
      !
      !  Process antenna data:
      !
      AntDataName=trim(FieldGroupName)//'/dipoles_data/DIPOLE_'//trim(FldAnt_name)
      CALL h5dopen_f (file_id, AntDataName, dset_id, hdferr)
      If(PrintAttList) Call ListDataAtt(dset_id, attr_num)      !  Read the attributes of interest & list format
   ElseIf(LOFAR_vers.eq.2) Then
      ! For LOFAR1 HDF5 the group attributes are not interesting.
      ! The interesting values are stored as attributes to the dataset for each antenna.
      AntDataName=trim(FldAnt_name)
      Write(2,"(A,I1,A,A)") 'start working on data attributes for LOFAR',LOFAR_vers,': ',AntDataName
!  ! Create dataset access property list
!  call h5pcreate_f(H5P_DATASET_ACCESS_F, dapl_id, hdferr)
!  ! Set external-file prefix
!  call h5pset_efile_prefix_f(dapl_id, "${ORIGIN}", hdferr)
!  ! Open dataset using the DAPL
!  call h5dopen_f(file_id, "dataset", dset_id, hdferr, dapl_id)  ! raw data is supposed to be in a separate file in the same directory as the principal one
!  call h5pclose_f(dapl_id, hdferr)
      CALL h5dopen_f (file_id, AntDataName, dset_id, hdferr)  ! raw data is supposed to be embedded in file
      If(PrintAttList) Call AttrList(file_id, dset_id, AntDataName, attr_num)
      !  Read the attributes of interest
!                    1 !AttrRead integer "ANTENNA_ID", =          81
!                    3 !AttrRead float "ANTENNA_POSITION", =   3826677.3731879923        460920.98165824648        5064826.7465038002
!                    4 !AttrRead float "ANTENNA_POSITION_EPOCH", =   2026.0000000000000
!                    5 !AttrRead string "ANTENNA_POSITION_FRAME", = "ITRF2014"
!                    6 !AttrRead string "ANTENNA_POSITION_UNIT", = "m"
!                    8 !AttrRead float "CABLE_DELAY", =   4.6552540000000000E-007
!                    9 !AttrRead string "CABLE_DELAY_UNIT", = "s"
!                   12 !AttrRead float "CLOCK_OFFSET_DELAY", =   0.0000000000000000
!                   13 !AttrRead string "CLOCK_OFFSET_DELAY_UNIT", = "s"
!                   14 !AttrRead float "CLOCK_OFFSET_PHASE_ZERO", =   0.0000000000000000
!                   15 !AttrRead string "CLOCK_OFFSET_PHASE_ZERO_UNIT", = "rad"
!                   16 !AttrRead integer "DATA_LENGTH", =  1384772000
!                   19 !AttrRead string "FILTER_SELECTION", = "LBA_30_90"
!                   20 !AttrRead integer "NYQUIST_ZONE", =           0
!                   21 !AttrRead string "POLARIZATION", = "X"
!                   22 !AttrRead integer "SAMPLES_PER_FRAME", =        2000
!                   23 !AttrRead integer "SAMPLE_NUMBER", =   107614016
!                   25 !AttrRead integer "TIME", =  1780066217
!  \(\text{dB} = 10 \times \log_{10}(P_{\text{out}} / P_{\text{in}})\).
!   PowerNorm should be equal to power when received power in the antenna = 100
    !  NVal= 1  ; Call ReadDblAtt(group_id, "CABLE_LOSS", RArg, NVal) ; PowerNorm=10.**(-RArg(1))
      Call GetPosition(LOFAR_vers, dset_id, LFRAnt_crdnts)
      !write(2,*) 'LFRAnt_crdnts',LFRAnt_crdnts
      !Flush(2)
      NVal=1  ; Call ReadIntAtt(dset_id, "DATA_LENGTH", Iarg, NVal) ; DATA_LENGTH=Iarg(1)
      NVal=1  ; Call ReadIntAtt(dset_id, "TIME", Iarg, NVal)        ; Absolute_TIME=Iarg(1)
      !write(2,*) 'Iarg(1)',Iarg(1)
      !Flush(2)
    !  NVal= 1  ; Call ReadDblAtt(group_id, "CABLE_DELAY", RArg, NVal)
    !     sigma=RArg(1)
      NVal= 1  ; Call ReadDblAtt(dset_id, "CLOCK_OFFSET_DELAY", RArg, NVal)
         sigma= RArg(1)
      !write(2,*) 'sigma,sigma'
      !Flush(2)
      Call GetAntTiming(dset_id, LOFAR_DipoleCal, phi0,gain)
! cable loss %=   1.8197008586099826E-003 , cable delay=   93.105080000000001      [samples], calibr=  0.64169565377933269      [samples]
      !write(2,"(A,F8.5,A,F7.2,A,F6.3,A,F5.2,A,F6.3)") 'cable gain=',gain,'%, cable delay=',sigma/sample
      !Flush(2)
      NVal=1  ; Call ReadIntAtt(dset_id, "SAMPLE_NUMBER", Iarg, NVal) ; SAMPLE_NUMBER_first=Iarg(1)
      !
      Call ReadStrAtt(dset_id, "POLARIZATION", POLARIZATION, NVal)
      !write(2,*) 'POLARIZATION',POLARIZATION
      !Flush(2)
!        i_eo=0 (even=Y-dipoles)
      If(POLARIZATION.eq.'X') Then
         i_eo=1
      ElseIf(POLARIZATION.eq.'Y') Then
         i_eo=0
      Else
         write(2,*) '**** a non-valid Antenna polarization is encountered: ',POLARIZATION
         stop 'POLARIZATION'
      EndIf
      Call ReadStrAtt(dset_id, "STATION_NAME", LOFAR_Mnem, NVal)
      Call LOFAR_Mnem2ID(LOFAR_Mnem,LOFAR_ID)
      !
      NVal=1  ; Call ReadIntAtt(dset_id, "ANTENNA_ID", Iarg, NVal)
         Ant_ID=Iarg(1)
      If(Ant_ID.lt.48) Then  ! LBA-inner in LOFAR1 notation
         Ant_ID=Ant_ID*2+i_eo
         STATION_ID=LOFAR_ID*10 + AntType + 2
      Else    ! LBA-outer in LOFAR1 notation
         Ant_ID=(Ant_ID-48)*2+i_eo
         STATION_ID=LOFAR_ID*10 + AntType
      EndIf
      !
      write(2,"(4A,I5,I3, A,F6.1,A,F7.1, A,F7.2,A,F6.3,A,F5.2)") '=== ',trim(FldAnt_name), &
         ' @',toString(fromEpoch(Absolute_TIME),lTeeForm), STATION_ID, Ant_ID, &
         ' Start@',SAMPLE_NUMBER_first*sample_ms,'[ms], stop@',(SAMPLE_NUMBER_first+DATA_LENGTH)*sample_ms, &
         '[ms], Station delay=',sigma/sample, '[samples], delta_t=', LOFAR_DipoleCal/sample, '[samples], rel.gain=',gain
      !
      Call ListDataAtt(dset_id, attr_num)      !  Read the attributes of interest & list format      !
      !write(2,*) '!dset_id:', dset_id
   ElseIf(LOFAR_vers.eq.1) Then
      ! For LOFAR1 HDF5 the group attributes are not interesting.
      ! The interesting values are stored as attributes to the dataset for each antenna.
      AntDataName=trim(FldAnt_name)
      Write(2,*) 'start listing data attributes for LOFAR1: ',AntDataName
      CALL h5dopen_f (file_id, AntDataName, dset_id, hdferr)
      If(PrintAttList) Call AttrList(file_id, dset_id, AntDataName, attr_num)
      !Call ListDataAtt(dset_id, attr_num)      !  Read the attributes of interest & list format
!Number of attributes for object="Station002/002006048":   19  0
!                    0 !AttrRead string "ANTENNA_ORIENTATION_FRAME", = "ITRF"
!                    1 !AttrRead string "ANTENNA_ORIENTATION_UNIT", = "m"
!                    2 !AttrRead float "ANTENNA_ORIENTATION_VALUE", =   0.0000000000000000        0.0000000000000000        0.0000000000000000
!                    3 !AttrRead string "ANTENNA_POSITION_FRAME", = "ITRF"
!                    4 !AttrRead string "ANTENNA_POSITION_UNIT", = "m"
!                    5 !AttrRead float "ANTENNA_POSITION_VALUE", =   3826596.8144999999        460997.28320000001        5064880.2819999997
!                    6 !AttrRead integer "DATA_LENGTH", =   409601024
!                    7 !AttrRead string "DIPOLE_CALIBRATION_DELAY_UNIT", = "s"
!                    8 !AttrRead float "DIPOLE_CALIBRATION_DELAY_VALUE", =   3.8710930000000003E-009
!                    9 !AttrRead string "FEED", = "UNDEFINED"
!                   10 !AttrRead integer "NYQUIST_ZONE", =           1
!                   11 !AttrRead integer "RCU_ID", =          48
!                   12 !AttrRead integer "RSP_ID", =           6
!                   13 !AttrRead integer "SAMPLES_PER_FRAME", =        1024
!                   14 !AttrRead string "SAMPLE_FREQUENCY_UNIT", = "MHz"
!                   15 !AttrRead float "SAMPLE_FREQUENCY_VALUE", =   200.00000000000000
!                   16 !AttrRead integer "SAMPLE_NUMBER", =   100801024
!                   17 !AttrRead integer "STATION_ID", =           2
!                   18 !AttrRead integer "TIME", =  1556135072
!               !  Read the attributes of interest
      NVal=1 ; Call ReadIntAtt(dset_id, "STATION_ID", Iarg, NVal) ; LOFAR_ID=Iarg(1) ; STATION_ID=LOFAR_ID*10 + AntType
      NVal=1  ; Call ReadIntAtt(dset_id, "RCU_ID", Iarg, NVal)                       ; Ant_ID=Iarg(1)
      Call GetAntLofar1AntPos(LFRAnt_crdnts, AntType, Ant_ID, STATION_ID)
      !Write(2,*) 'LOFAR coordinates=',LFRAnt_crdnts
      !Call GetPosition(LOFAR_vers, dset_id, LFRAnt_crdnts)
      !
      NVal=1 ; Call ReadIntAtt(dset_id, "DATA_LENGTH", Iarg, NVal)                    ; DATA_LENGTH=Iarg(1)
      NVal=1 ; Call ReadDblAtt(dset_id, "DIPOLE_CALIBRATION_DELAY_VALUE", RArg, NVal) ; LOFAR_DipoleCal=RArg(1)
      NVal=1 ; Call ReadIntAtt(dset_id, "SAMPLE_NUMBER", Iarg, NVal)                  ; SAMPLE_NUMBER_first=Iarg(1)
      NVal=1 ; Call ReadIntAtt(dset_id, "TIME", Iarg, NVal)                           ; Absolute_TIME=Iarg(1)
   EndIf
   Return
   End Subroutine Read_AuxillaryData
! ===============================================
Subroutine DataRead(dset_id, Chunk, DSet_offset, DSet_dim)
!
   USE HDF5
   USE ISO_C_BINDING
  IMPLICIT NONE
  INTEGER(HID_T), intent(in) :: dset_id       !  identifier
  Integer, intent(in) :: DSet_offset, DSet_dim
  Integer*2, intent(out) :: Chunk(DSet_dim)
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
!  CHARACTER(LEN=140) :: filename
  !
  !INTEGER, PARAMETER :: dim     = 2048
  !INTEGER*2, DIMENSION(1:dim) :: rHyData    ! Read buffer, Hypercubed
  INTEGER(HSIZE_T), DIMENSION(1:1)   :: dims
  INTEGER(HSIZE_T), DIMENSION(1:1)   :: start, count, offset
  INTEGER :: closedferr
  !
  INTEGER(HID_T)  :: dcpl_id, LocalMem_id ! Handles
  !INTEGER*2, DIMENSION(1:S) :: rdata    ! Read buffer
  INTEGER :: i,j,k, hdferr
  !
  !    write(2,*) '!DataRead, dset_id:', dset_id
  ! set similar blocksize in local array:
  dims(1)=DSet_dim
  !write(*,*) 'Call h5screate_simple_f'
  Call h5screate_simple_f(1, dims, LocalMem_id, hdferr)
  If(hdferr.ne.0) write(2,*) 'error in call to h5screate_simple_f'
  start = 0  ! off-set (0 is minimum)
  count = DSet_dim     ! number of blocks
  If(hdferr.ne.0) write(2,*) 'Call h5sselect_hyperslab_f', hdferr
  CALL h5sselect_hyperslab_f (LocalMem_id, H5S_SELECT_SET_F, start, count, hdferr)
  If(hdferr.ne.0) write(2,*) 'error in call to h5sselect_hyperslab_f'
  !
  ! Define and select the hyperslab to use for reading part of the data.
  !
  CALL h5dget_space_f(dset_id, space_id, hdferr)
  !If(hdferr.ne.0) write(2,*) 'error in call to h5dget_space_f'
  offset = DSet_offset  ! off-set (0 is minimum)
  count = DSet_dim     ! number of blocks
  CALL h5sselect_hyperslab_f (space_id, H5S_SELECT_SET_F, offset, count, hdferr)
  !If(hdferr.ne.0) write(2,*) 'error in call to h5sselect_hyperslab_f',DSet_offset, DSet_dim
  !
  ! Read the data using the previously defined hyperslabs.
  !
  CALL h5dread_f(dset_id, H5T_STD_I16LE, Chunk, dims, hdferr, &
         file_space_id=space_id, mem_space_id=LocalMem_id)
  !
  If(hdferr.ne.0) Then
   Write(2, "('Error in reading data with offset=',i0)") offset
   write(2,*) '******* Serious HDF5-read problem'
   stop 'HDF5-read problem'
  EndIf
  CALL h5sclose_f(space_id, closedferr)
  !If(hdferr.ne.0) Write(2,*) 'close space_id error=',hdferr
  CALL h5sclose_f(LocalMem_id, closedferr)
  return
End Subroutine DataRead
! ===============================================
!program read_external
!  use hdf5
!  implicit none
!  integer(HID_T) :: file_id, dset_id, dapl_id, space_id
!  integer :: hdferr
!  integer(HSIZE_T), dimension(1) :: dims
!  integer, dimension(3) :: data
!  ! Initialize HDF5
!  call h5open_f(hdferr)
!  call h5fopen_f("foo.h5", H5F_ACC_RDONLY_F, file_id, hdferr)
!  ! Create dataset access property list
!  call h5pcreate_f(H5P_DATASET_ACCESS_F, dapl_id, hdferr)
!  ! Set external-file prefix
!  call h5pset_efile_prefix_f(dapl_id, "${ORIGIN}", hdferr)
!  ! Open dataset using the DAPL
!  call h5dopen_f(file_id, "dataset", dset_id, hdferr, dapl_id)
!  ! Get dataspace
!  call h5dget_space_f(dset_id, space_id, hdferr)
!  ! Get dimensions
!  call h5sget_simple_extent_dims_f(space_id, dims, dims, hdferr)
!  ! Read data
!  call h5dread_f(dset_id, H5T_NATIVE_INTEGER, data, dims, hdferr)
!  print *, data
!  ! Cleanup
!  call h5sclose_f(space_id, hdferr)
!  call h5dclose_f(dset_id, hdferr)
!  call h5pclose_f(dapl_id, hdferr)
!  call h5fclose_f(file_id, hdferr)
!  call h5close_f(hdferr)
!end program read_external
! ========================================
! ===============================================
Subroutine ListDataAtt(dset_id, attr_num) !, prnt)
   USE HDF5
   USE ISO_C_BINDING
  ! use HDF5_LOFAR_Read, only : dset_id ! handles
  IMPLICIT NONE
  !CHARACTER(LEN=50), intent(in) :: DSetName, groupname     ! Dataset name
!  logical, intent(in), optional :: prnt
  integer, intent(out) :: attr_num
   INTEGER(HID_T), intent(in) :: dset_id ! handle
   INTEGER(HID_T) :: group_id, attr_id ! handle
   Integer :: hdferr
  !
   INTEGER(HSIZE_T)  :: npoints
   INTEGER(HID_T)  :: space_id, type_id
   INTEGER  :: ndims
   INTEGER(HSIZE_T) :: dims(2)
   INTEGER(HSIZE_T) :: maxdims(2)
   INTEGER ::  F_class
   INTEGER(SIZE_T) :: sze, Prec
   !
   !   Logical :: prn
   !-----------
   !
   !  prn=.true.
   !  If(present(prnt)) then
   !    prn=prnt
   !  Endif
   !CALL h5open_f(error)
   !CALL h5fopen_f (trim(filename), H5F_ACC_RDONLY_F, file_id, error)
   !CALL h5gopen_f(file_id, GroupName,group_id,error)
   ! <<<<<<<<<<<<<<<<<<<<<<<<<<<
   !  CALL h5dopen_f (group_id, DSetName, dset_id, hdferr)
   !  Call AttrRead(group_id, dset_id,DSetName,prn, attr_num)
   !Write(*,*) 'data_len=',data_len
   Dims(:)=0
   MaxDims(:)=0
   ! Check the dataset file format
   CALL H5Dget_space_f(dset_id, space_id, hdferr)
      Call H5Sget_select_npoints_f(space_id, npoints, hdferr)
      Call H5Sget_simple_extent_ndims_f(space_id, ndims, hdferr)
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      write(2,*) '!Amount of data:', npoints, ndims, dims(1:ndims), maxdims(1:ndims)
   Call H5Sclose_f(space_id, hdferr)
   !
   CALL H5Dget_type_f(dset_id, type_id, hdferr)
      CALL H5tget_class_f(type_id, F_class, hdferr)
      CALL H5Tget_size_f(type_id, sze, hdferr)
      CALL H5Tget_precision_f(type_id, Prec, hdferr)
      write(2,*) '!Kind of data:', F_class, sze, Prec, hdferr
   Call H5Tclose_f(type_id, hdferr)
   !
   Return
End Subroutine ListDataAtt
! ========================================
! ===============================================
! ===============================================
Subroutine GetAntTiming(group_id, AntDelay,phi0,gain)
! The antenna-level delay can be derived from "DIPOLE_CALIBRATION_GAIN_CURVE".
!   This is an array of 512 complex values as a function of frequency.
!   The lowest frequency is 0 Hz for LBA.
!   The difference between each datapoint is 195312.5 Hz =100/512.
!   All frequencies are positive.
!   I (=Brian) do not know what information the amplitude of these numbers carries.
!   The phase can be fitted to a line to extract the antenna-zero-frequency-phase and the antenna-delay.
!   I (=Brian) have been told that in the past antenna-zero-frequency-phase has been forced to be zero, however in LOFAR2.0 this will not be the case
!     and antenna-zero-frequency-phase will contain information.

!Therefore the time of the first data point  =  TIME + SAMPLE_NUMBER*(5 ns)  +/-  CLOCK_OFFSET_DELAY  +/-  antenna-delay
!The data contains no additional information that would allow for a consistency check.
   USE HDF5
   USE ISO_C_BINDING
   use Constants, only : dp, pi, sample
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: group_id ! handles
   Real(dp), intent(out) :: AntDelay, phi0, gain
   Integer, parameter :: CmxLen=512
   Integer :: i_nu, NVal
   Complex(dp) :: CmxGain(1:CmxLen)
   Real(dp) :: Phase(0:CmxLen), Ampl(0:CmxLen)
   NVal=CmxLen
   Call ReadCmplxAtt(Group_id, "DIPOLE_CALIBRATION_GAIN_CURVE", CmxGain, NVal)
   Phase(0)=0.
   Ampl(0)=0.
   Do i_nu=1,CmxLen
      Ampl(i_nu)=abs(CmxGain(i_nu))
      Phase(i_nu)=atan2(imagpart(CmxGain(i_nu)),realpart(CmxGain(i_nu)))/pi
      !theta=modulo(theta,2.d0) ! needed because 2*pi phase is lost when taking the atan
      If((Phase(i_nu)-Phase(i_nu-1)) .gt. 1.5) Phase(i_nu)=Phase(i_nu)-2.d0
      If((Phase(i_nu)-Phase(i_nu-1)) .lt. -1.5) Phase(i_nu)=Phase(i_nu)+2.d0
   EndDo
   !Do i_nu=1,5
   !   write(2,*) i_nu*100./CmxLen, CmxGain(i_nu), ', ampl=',Ampl(i_nu), ', phase/pi=',Phase(i_nu), &
   !      ', d_ph/pi=',Phase(i_nu)-(Phase(1)+(Phase(CmxLen)-Phase(1))*(i_nu-1)/(CmxLen-1))
   !EndDo
   !write(2,*) '....'
   !Do i_nu=CmxLen-5,CmxLen
   !   write(2,*) i_nu*100./CmxLen, CmxGain(i_nu), ', ampl=',Ampl(i_nu), ', phase/pi=',Phase(i_nu), &
   !      ', d_ph/pi=',Phase(i_nu)-(Phase(1)+(Phase(CmxLen)-Phase(1))*(i_nu-1)/(CmxLen-1))
   !EndDo
   AntDelay=(Phase(CmxLen)-Phase(1))*CmxLen/(CmxLen-1)*sample
   phi0=(Phase(1)-(Phase(CmxLen)-Phase(1))/(CmxLen-1))
   gain=SUM(Ampl(1:CmxLen))/CmxLen
End Subroutine GetAntTiming
! ========================================
!=================================
Subroutine GetPosition(LOFAR_vers, group_id, LFRAnt_crdnts)
!  ETRS (European Terrestrial Reference System) and ITRF (International Terrestrial Reference Frame) are coordinate systems used to map the Earth.
!  ITRF is global and changes over time because tectonic plates move.
!  ETRS89 is fixed to the Eurasian tectonic plate, meaning European coordinates stay stable without shifting yearly.
!# Center of station CS002 in ITRF coordinates, substract this before rotating
!    real(dp) :: center_CS002(3)= (/ 3826577.5, 461021.3125, 5064893.0 /)
   USE HDF5
   USE ISO_C_BINDING
   use Constants, only : dp
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: group_id ! handles
   Integer, intent(in) :: LOFAR_vers
   Real(dp), intent(out) :: LFRAnt_crdnts(3)
   !
   !Real(dp), parameter :: ITRF14_Center(3)=(/ 3826577.5d0, 461021.3125d0, 5064893.0d0 /) ! misplaced a bit
   Real(dp), parameter :: ITRF14_Center(3)= & !(/ 3826654.154d0, 460939.623d0, 5064842.454d0  /)
                                          (/  3826577.023d0, 461022.995d0, 5064892.814d0 /)  ! official position CS002 LBA station
   Real(dp), parameter :: ITRF14_RotMat(1:3,1:3)=reshape((/ -0.1195951054d0,  -0.7919544517d0,  0.5987530018d0, &
                           0.9928227484d0,  -0.09541868d0,  0.0720990002d0,  &
                           3.30969D-005,  0.6030782884d0,  0.7976820024d0   /), (/3,3/))
   !
   Real(dp) :: Crdnts(3)
   Character(len=10) :: Frame
   Character(len=30) :: ANTENNA_POSITION
   Integer :: i, NVal !
   Logical, save :: first=.true.
   Real(dp) :: RotMat(1:3,1:3)   !
   If(First .and. LOFAR_vers.eq.2) then
      !NVal= 3
      !Call ReadDblAtt(group_id, "ANTENNA_POSITION", ITRF14_Center, NVal)
      write(2,*) 'setup ITRF rotation matrix'
      NVal= 3
      Call ReadDblTAtt(group_id, "ANTENNA_ROTATION_MATRIX", RotMat, NVal)
      !Write(2,*) 'rotmat:',RotMat(:,:)
      !RotMat(:,:)=ITRF14_RotMat(:,:)
      First=.false.
   EndIf
   !
   Call ReadStrAtt(group_id, "ANTENNA_POSITION_FRAME", Frame, NVal)
   NVal= 3
   If(LOFAR_vers.eq.2) Then
      ANTENNA_POSITION="ANTENNA_POSITION"
   Else
      ANTENNA_POSITION="ANTENNA_POSITION_VALUE"
   EndIf
   Call ReadDblAtt(group_id, ANTENNA_POSITION, Crdnts, NVal)
   !NVal= 3
   !Call ReadDblTAtt(group_id, "ANTENNA_ROTATION_MATRIX", ITRS_Rot, NVal)
   !Write(2,*) '!Crdnts1=',Crdnts(1:3)
   !flush(2)
   Crdnts(:)=Crdnts(:)-ITRF14_Center(:)
   !Write(2,*) '!Crdnts2=',Crdnts(1:3)
   LFRAnt_crdnts(:)=0.
   LFRAnt_crdnts(1)=sum(ITRF14_RotMat(2,:)*Crdnts(:))
   LFRAnt_crdnts(2)=sum(ITRF14_RotMat(1,:)*Crdnts(:))
   LFRAnt_crdnts(3)=sum(ITRF14_RotMat(3,:)*Crdnts(:))
   !Do i=1,3
   !   LFRAnt_crdnts(i)=sum(ITRF14_RotMat(i,:)*Crdnts(:))
!  !                 ! 2=-North, 1=-East, 3=vertical(plumbline)  ?
   !EndDo
   !Write(2,*) '!LFRAnt_crdnts (N,E,h)=',LFRAnt_crdnts(1:3)
!   LFRAnt_crdnts(:)=0.
!   Do i=1,3
!      LFRAnt_crdnts(i)=sum(ITRF14_RotMat(:,i)*Crdnts(:))
!!                   ! 2=-North, 1=-East, 3=vertical(plumbline)  ?
!   EndDo
!   Write(2,*) '!LFRAnt_crdnts2=',LFRAnt_crdnts(1:3)
  !
  Return
End Subroutine GetPosition
! ===============================================
Subroutine GetCoordCore1Ant()
   use constants, only : dp
   !Use RFI_MitPars, only : HBAtile
   Implicit none
   INTEGER :: i, i_stat, i_Type, i_Ant, Ant_ID, STATION_ID  ! , STATIONtype_ID
   Real(dp) :: LFRAnt_crdnts(3)
   !Character(LEN=100), intent(in) :: AntennaFieldsDir ! ='../AntennaFields'   ! Directory where info on antenna positions
   i_type=1
   Do i_stat=1,7
      STATION_ID=i_stat*10+i_type
      Do i_Ant=0,47
         Ant_ID=2*i_Ant
         Call GetAntLofar1AntPos(LFRAnt_crdnts, i_Type, Ant_ID, STATION_ID)
         !write(2,"(I4,3F8.2,3x,3F8.2)") i_stat*100+Ant_ID, HBAtile(i_stat,i_Ant,1:3), LFRAnt_crdnts(1:3)
         write(2,"(I4,3F8.2,3x,3F8.2)") i_stat*100+Ant_ID, LFRAnt_crdnts(1:3)
      EndDo
   EndDo
   Stop 'GetCoordCoreAnt'
End Subroutine GetCoordCore1Ant
! ---------------------------------------------
Subroutine GetAntLofar1AntPos(LFRAnt_crdnts, AntType, Ant_ID, STATION_ID)
! Base files from https://github.com/lofar-astron/lofar-antenna-positions
   !use StationMnemonics, only : Station_ID2Mnem
   use constants, only : dp
   Use Chunk_AntInfo, only : LOFAR_number, LOFARNrMax
   Implicit none
   Real(dp), intent(out) :: LFRAnt_crdnts(1:3)
   Integer, intent(in) :: AntType, Ant_ID, STATION_ID
   !Character(Len=100), intent(in) :: AntennaFieldsDir
   !Character(len=6) :: Station_Mnem
   !Character(len=5) :: txt, LOFAR_Mnem
   !Character(len=3) :: LBA
   Logical, save :: First=.true.
   !Real(dp), save :: ETRS_RotMat(3,3),Center_CS002(3)
   Real(dp), save :: LBA_crdnts(1:38,0:47,1:3),HBA_crdnts(1:38,0:47,1:3)
   Real(dp), save :: HBAtile(1:7,0:47,1:3)
   !real(dp) :: Rotmatphi(3,3),Rotmatth(3,3)
   !real(dp) :: x,theta, phi
   !Real(dp) :: ETRS(1:3)
   !INTEGER :: i,j,k,nxx,X_ant, Y_ant, i_LOFAR
   INTEGER :: i_LOFAR
   !Real(dp) :: central(3), LFRAnt_crdnts_new(1:3)
   !
   If(First) Then
      Call GetAllLofar1AntPos(LBA_crdnts,HBA_crdnts, HBAtile)
      first=.false.
   EndIf
   !write(*,*) '!GetAntLofar1AntPos:', AntType, Ant_ID, STATION_ID
   !
   Do i_LOFAR=1,LOFARNrMax
      If(STATION_ID/10 .eq. LOFAR_number(i_LOFAR)) exit
   enddo
   !
   If(AntType.eq.0) Then
      LFRAnt_crdnts(1:3)=LBA_crdnts(i_LOFAR,Ant_ID/2,1:3) ! LBA-outer only
   Else
      LFRAnt_crdnts(1:3)=HBA_crdnts(i_LOFAR,Ant_ID/2,1:3) ! HBA-dipole
   EndIf
   !write(2,*) '!GetAntLofar1AntPos, new:', i_LOFAR,Ant_ID,AntType, LFRAnt_crdnts_new(1:3)
   !
   !
   !write(2,*) '!GetAntLofar1AntPos:',STATION_ID,Station_Mnem,' ', LOFAR_Mnem,LFRAnt_crdnts-LFRAnt_crdnts_new
   !
   Return
End Subroutine GetAntLofar1AntPos
!=================================
Subroutine GetAllLofar1AntPos(LBA_crdnts,HBA_crdnts, HBAtile)
! Base files from https://github.com/lofar-astron/lofar-antenna-positions
   use constants, only : dp, pi
   !use HDF5_LOFAR_Read, only : Ant_ID, STATION_ID
   !use StationMnemonics, only : Station_ID2Mnem, LOFAR_Mnem2ID
   Use Chunk_AntInfo, only : LOFAR_name, LOFAR_number, LOFARNrMax
   Implicit none
   Real(dp), intent(out) :: LBA_crdnts(1:38,0:47,1:3),HBA_crdnts(1:38,0:47,1:3)
   Real(dp), intent(out) :: HBAtile(1:7,0:47,1:3)
 !  Integer, intent(in) :: AntType
   Character(Len=100) :: AntennaFieldsDir
 !  Character(len=6) :: Station_Mnem
   Character(len=5) :: txt, LOFAR_Mnem
   Character(len=3) :: LBA
  ! Logical, save :: First=.true.
   Real(dp) :: ETRS_RotMat(3,3),Center(3)
   real(dp) :: Rotmatphi(3,3),Rotmatth(3,3)
   real(dp) :: x,theta, phi
   Real(dp) :: ETRS(1:3),LBA_ETRS(1:38,0:95,1:3),HBA_ETRS(1:38,0:47,1:3)
   INTEGER :: i,j,k,nxx, i_ant, i_LOFAR, Idip(0:3,0:3)
   Real(dp) :: central(3),HDipxy(0:47,0:1), DipoleSpacing(0:1,0:1,1:3)
   !
   CALL get_environment_variable("AntennaFieldsDir", AntennaFieldsDir)
   write(2,*) 'AntennaFieldsDir: "',TRIM(AntennaFieldsDir),'"'
   Open(unit=11, STATUS='old',ACTION='read', FILE = TRIM(AntennaFieldsDir)//'/etrs-antenna-positions.csv')
   !
   !    real(dp), intent(out) :: RotMat(3,3) = reshape( (/ 0.8056597 ,  0.        ,  0.59237863 , &
   !                              -0.05134149, -0.99623707,  0.06982658 , &
   !                              -0.59014956,  0.08667007,  0.80262806 /), (/ 3,3/))
   !# Center of station CS002 in ITRF coordinates, substract this before rotating
   !    real(dp) :: center_CS002(3)= (/ 3826577.5, 461021.3125, 5064893.0 /)
   theta=(52.915141-90.d0)*pi/180.
   phi=6.8698134123520900*pi/180. ! corrects for omegaxomegaxr-->0.19878 deg
   Rotmatphi=0.
   RotMatphi(1,1)=cos(phi)  ; RotMatphi(1,2)=sin(phi)
   RotMatphi(2,1)=-sin(phi) ; RotMatphi(2,2)=cos(phi)
   RotMatphi(3,3)=1
   RotMatTh=0.
   RotMatTh(2,2)=1.
   RotMatTh(1,1)=-cos(theta)  ; RotMatTh(1,3)=-sin(theta)
   RotMatTh(3,1)=-sin(theta) ; RotMatTh(3,3)=cos(theta)
   Do i=1,3
     Do j=1,3
         x=0.
         Do k=1,3
             x=x+RotMatTh(i,k)*RotMatPhi(k,j)
         enddo
         ETRS_RotMat(i,j)=x
     enddo
   enddo
   !    write(2,*) 'phi=',b,(center_CS002(2)/b),asin(center_CS002(2)/b) *180./pi
   !    write(2,*) 'theta=',a,(center_CS002(3)/a),asin(center_CS002(3)/a) *180./pi,asin(b/a)*180./pi
   !    write(2,*) 'RotMat=',RotMat
   txt=' '
   Read(11,*,IOSTAT=nxx) txt
   Read(11,*,IOSTAT=nxx) txt
   LOFAR_Mnem=' '
   Do
      Read(11,*,IOSTAT=nxx) txt,LBA,i_ant,ETRS
      If(nxx.ne.0) exit
      If(txt.ne.LOFAR_Mnem) Then
          LOFAR_Mnem=txt
          Do i_LOFAR=1,LOFARNrMax
              If(LOFAR_Mnem(3:5) .eq. LOFAR_name(i_LOFAR)(3:5)) then
                  exit
              endif
          enddo
      EndIf
      If(LBA.eq.'LBA') Then
         LBA_ETRS(i_LOFAR,i_ant,1:3)=ETRS(1:3)
      ElseIf(LBA.eq.'HBA') Then
         HBA_ETRS(i_LOFAR,i_ant,1:3)=ETRS(1:3)
      Else
         Write(2,*) '!GetAllLofar1AntPos, error??', LBA
      EndIf
   enddo
   Close(unit=11)
   !
   Open(unit=11, STATUS='old',ACTION='read', FILE = TRIM(AntennaFieldsDir)//'/HBAs.txt')
   Do i_ant=0,47
      Read(11,*) Idip !
      Do i=0,3
         Do j=0,3
            If(Idip(i,j).eq.1) goto 1
         EndDo
      EndDo
   1  continue
      HDipxy(i_ant,0)=i-1.5
      HDipxy(i_ant,1)=j-1.5
      Read(11,*) Idip ! skip the even records
   EndDo
   Close(unit=11)
   !
   !
   center(1:3)=LBA_ETRS(2,0,1:3)  ! center CS002-LBA dipole 0&1
   Do i_LOFAR=1,38
      Do i_ant=0,47
         Do i=1,3
           x=0.
           Do j=1,3
               x=x + ETRS_RotMat(i,j) * (LBA_ETRS(i_LOFAR,i_ant+48,j)-center(j))
           enddo
           LBA_crdnts(i_LOFAR,i_ant,i)=x  ! 1=North, 2=East, 3=vertical(plumbline)
         enddo
         !If(i_LOFAR.eq.2) write(2,*) '!GetAllLofar1AntPos, LBA:', i_LOFAR,i_ant, LBA_crdnts(i_LOFAR,i_ant,1:3)
      EndDo
      !
      ! Get HBA-tile centers
      Do i_ant=0,47
         Do i=1,3
           x=0.
           Do j=1,3
               x=x + ETRS_RotMat(i,j) * (HBA_ETRS(i_LOFAR,i_ant,j)-center(j))
           enddo
           HBA_crdnts(i_LOFAR,i_ant,i)=x  ! 1=North, 2=East, 3=vertical(plumbline)
         enddo
      EndDo
      !
      If(i_LOFAR.le.7) HBAtile(i_LOFAR,:,:)=HBA_crdnts(i_LOFAR,:,:)
      !
      !  Get single HBA-dipole positions
      If(i_LOFAR.lt.22) Then ! core stations have two ears
         DipoleSpacing(0,0,1:3)=(HBA_crdnts(i_LOFAR,11,1:3)-HBA_crdnts(i_LOFAR,6,1:3))/20.      ! Ear number 0, x
         DipoleSpacing(0,1,1:3)=(HBA_crdnts(i_LOFAR,22,1:3)-HBA_crdnts(i_LOFAR,0,1:3))/20.      ! Ear number 0, y
         DipoleSpacing(1,0,1:3)=(HBA_crdnts(i_LOFAR,35,1:3)-HBA_crdnts(i_LOFAR,30,1:3))/20.      ! Ear number 1, x
         DipoleSpacing(1,1,1:3)=(HBA_crdnts(i_LOFAR,46,1:3)-HBA_crdnts(i_LOFAR,24,1:3))/20.      ! Ear number 1, y
      Else ! Remote stations have a single ear
         DipoleSpacing(0,0,1:3)=(HBA_crdnts(i_LOFAR,23,1:3)-HBA_crdnts(i_LOFAR,16,1:3))/28.      ! Ear number 0, x
         DipoleSpacing(0,1,1:3)=(HBA_crdnts(i_LOFAR,45,1:3)-HBA_crdnts(i_LOFAR,1,1:3))/28.      ! Ear number 0, y
         DipoleSpacing(1,0,1:3)=DipoleSpacing(0,0,1:3)      ! Ear number 1, x
         DipoleSpacing(1,1,1:3)=DipoleSpacing(0,1,1:3)      ! Ear number 1, y
      Endif
      !
      ! Place the HBA-dipoles at the right position
      Do i_ant=0,47
         k=i_ant/24
         !If(i_LOFAR.eq.2) write(2,*) '!GetAllLofar1AntPos, HBA-tile:', i_ant, HBA_crdnts(i_LOFAR,i_ant,1:3)
         HBA_crdnts(i_LOFAR,i_ant,1:3)=HBA_crdnts(i_LOFAR,i_ant,1:3) + &
            HDipxy(i_ant,0)*DipoleSpacing(k,0,1:3) + HDipxy(i_ant,1)*DipoleSpacing(k,1,1:3)
         !If(i_LOFAR.eq.2) write(2,*) '!GetAllLofar1AntPos, HBA-dipl:', HDipxy(i_ant,0:1), &
         !   HDipxy(i_ant,0)*DipoleSpacing(k,0,1:3) + HDipxy(i_ant,1)*DipoleSpacing(k,1,1:3)
      EndDo
   EndDo
   !
   Return
End Subroutine GetAllLofar1AntPos
!------------------
! ========================================
Subroutine AttrList(file_id, Grp_id, Grp_name, attr_num)
!
   USE HDF5
   Use Constants
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: file_id, Grp_id       ! File identifier
   CHARACTER(LEN=*), intent(in) :: Grp_name   ! Group or Dataset name
   integer, intent(out) :: attr_num
   Character(len=50) :: AttName
   INTEGER(HID_T) :: attr_id, filetype_id !space_id ! handles
   INTEGER(HSIZE_T) :: i     ! Index
   !-----------
   INTEGER :: F_class
   INTEGER     ::   hdferr ! , error ! Error flag
   Integer, parameter :: chLen=100
   Character(len=chLen) :: String
   Integer, parameter :: DblLen=20
   Real(dp) :: DblReal(1:DblLen)
   Integer, parameter :: CmxLen=5
   Complex(dp) :: CmxArr(1:CmxLen)
   Integer, parameter :: IntLen=20
   Integer :: NVal, Intgr(1:IntLen)
   !
   write(2,*) ' =================================, get attributes for object=',trim(Grp_name)
   !flush(Unit=2)
   Call h5aget_num_attrs_f(Grp_id, attr_num, hdferr)
   !
   If(attr_num .le. 0) Then
      Write(2,*) 'No attributes for  object="',trim(Grp_name),'"'
      Return
   Else
      write(2,'(3A,I4,i3)') 'Number of attributes for object="',trim(Grp_name),'": ',attr_num, hdferr
      !If(hdferr .lt. 0 ) Then
      !   write(2,*) 'HDF5 error in AttrList'
      !   stop
      !EndIf
   EndIf
   !Initialize all to zero
   !ANTENNA_POSITION=0.
   !DATA_LENGTH=0; SAMPLE_NUMBER_first=0; Absolute_TIME=0; Ant_ID=0; STATION_ID=0
   !LOFAR_DipoleCal=0.
   DblReal(:)=0.
   !
   !Grp_name=trim(SourceFile)
   DO i = 0, attr_num-1
    !Write(2,*) '==================, attribute #=',i
    Call h5aget_name_by_idx_f(file_id, Grp_name, H5_INDEX_NAME_F, H5_ITER_INC_F, i, AttName, hdferr)
    !Write(2,'("h5aget_name_by_idx,file:",i2)') error
    !Write(2,'("==================, Attribute # ",i2,", Name: ",A)') i, trim(AttName)
   !flush(Unit=2)
    CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
    !Write(2,'("h5aopen:",i2)') hdferr
    !
    ! Get the datatype of attributes and its dimensions.
    !
    CALL H5Aget_type_f(attr_id, filetype_id, hdferr)
    CALL H5tget_class_f(filetype_id, F_class, hdferr)
    !If(F_class .eq. H5T_STRING_F) Then !  Perform dummy read, reason not clear, needs only once for group
    !  tdata(:)='   '
    !  f_ptr = C_LOC(tdata(1)(1:1))
    !  CALL H5Aread_f(attr_id, filetype_id, f_ptr, hdferr)
    !endIf
    CALL H5Aclose_f(attr_id, hdferr)
    ! see https://support.hdfgroup.org/documentation/hdf5/latest/_l_b_datatypes.html
    !write(2,*) '!AttrRead, type',attr_id, filetype_id, hdferr
    !write(2,*) '!AttrRead, class', F_class, error
   !flush(Unit=2)
!        H5T_INTEGER (0)
!        H5T_FLOAT (1)
!        H5T_TIME (2)
!        H5T_STRING (3)
!        H5T_BITFIELD (4)
!        H5T_OPAQUE (5)
!        H5T_COMPOUND (6)
    !
    If(F_class .eq. H5T_STRING_F) Then
      !
      NVal=chLen
      String=''
      Call ReadStrAtt(Grp_id, AttName, String, NVal)
      write(2,*) i,'!AttrRead string "',trim(AttName),'", = "',String(1:NVal),'"'
      Flush(unit=2)
    ElseIf(F_class .eq. H5T_FLOAT_F) then
      NVal=DblLen
      Call ReadDblAtt(Grp_id, AttName, DblReal, NVal)
      write(2,*) i,'!AttrRead float "',trim(AttName),'", =',DblReal(1:NVal)
    ElseIf(F_class .eq. H5T_INTEGER_F) then
      NVal=IntLen
      Call ReadIntAtt(Grp_id, AttName, Intgr, NVal)
      write(2,*) i,'!AttrRead integer "',trim(AttName),'", =',Intgr(1:NVal)
    Else
      !write(2,*) i,'!AttrRead, H5T_??=',F_class
      Write(2,*) i,"!AttrRead, stored datatype is class: ",F_class,', for: "', trim(AttName),'"'
      NVal=CmxLen
      Call ReadCmplxAtt(Grp_id, AttName, CmxArr, NVal)
      write(2,*) i,'!AttrRead complex "',trim(AttName),'", =',CmxArr(1:NVal)
    End if
    !Write(*,'("h5aclose:",i2)') hdferr
    CALL H5Tclose_f(filetype_id, hdferr)
    !Write(*,'("h5tclose:",i2)') hdferr
  Enddo  ! attr_num
End Subroutine AttrList
!=====================================================
!=====================================================
Subroutine ReadDblAtt(Grp_id, AttName, DblReal, NVal)
   Use constants
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: Grp_id ! Group-handle
   character(len=*), intent(in) :: AttName
   Real(dp), intent(out) :: DblReal(*)
   Integer, intent(inout) :: Nval
   INTEGER,         PARAMETER :: dim0 = 5
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER(HSIZE_T) :: dims(1) = (/dim0/)
   INTEGER(HSIZE_T) :: maxdims(1)
   Real(dp), DIMENSION(:), ALLOCATABLE, TARGET :: xdata    ! Read buffer
   INTEGER :: hdferr, k,j, F_class
  ! INTEGER(SIZE_T) :: sizex, Prec
   !
   !Dims(1)=size(DblReal, Dim=1)
   !write(2,*) 'Max dimension of array:',Dims(1)
   CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
   !
   CALL H5Aget_type_f(attr_id, type_id, hdferr)
  !  CALL H5tget_class_f(type_id, F_class, hdferr)
  !  CALL H5Tget_size_f(type_id, sizex, hdferr)
  !  CALL H5Tget_precision_f(type_id, Prec, hdferr)
    !write(*,*) '!ReadDblAtt, Att of file: ', F_class, size, Prec
    ! see for other options: https://user.iiasa.ac.at/~marek/HDF/RM_H5T.html
!        H5T_INTEGER (0)
!        H5T_FLOAT (1)
!        H5T_TIME (2)
!        H5T_STRING (3)
!        H5T_BITFIELD (4)
!        H5T_OPAQUE (5)
!        H5T_COMPOUND (6)
   !write(2,*) '!ReadDblArrAtt, type',attr_id, type_id, hdferr
   !write(2,*) '!AttrRead, class', F_class, error
   !
   CALL H5Aget_space_f(attr_id, space_id, hdferr)
   CALL H5Sget_simple_extent_ndims_f(space_id, k, hdferr)
   !write(2,*) '!ReadDblAtt, extent_ndim',k, hdferr
   If(k.eq.0) then
      Dims=1
   Elseif(k.eq.1) then ! 1 dimensional array
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      !write(2,*) '!ReadDblAtt, extent_dim', dims, maxdims, hdferr
   Else
      write(2,*) '!ReadDblAtt, Do not know how to handle ',k,' dimensional array for', AttName
      NVal=0
      CALL H5Tclose_f(type_id, hdferr)
      CALL H5Aclose_f(attr_id, hdferr)
      return
   Endif
   !CALL H5Sget_simple_extent_npoints_f(space_id, npoints, hdferr)
   !  Write(2,*) 'H5Sget_simple_extent_npoints returns npoints=',npoints, 'total number of elements'
   ALLOCATE(xdata(1:dims(1)) )
   CALL H5Aread_f(attr_id, type_id, xdata, dims, hdferr)
   !DO j=1, dims(1)
   !  Write(2,'(g14.5)', ADVANCE='NO') xdata(j)
   !EndDO
   !write(2,*) ', # data=', dims(1)
   NVal=dims(1)
   DblReal(1:NVal)=xdata(1:NVal)
   DEALLOCATE(xdata)
   CALL H5Sclose_f(space_id, hdferr)
   CALL H5Tclose_f(type_id, hdferr)
   CALL H5Aclose_f(attr_id, hdferr)
   !
   Return
9  continue
End Subroutine ReadDblAtt
!=====================================================
Subroutine ReadDblTAtt(Grp_id, AttName, DblReal, NVal)
   Use constants
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: Grp_id ! Group-handle
   character(len=*), intent(in) :: AttName
   Real(dp), intent(out) :: DblReal(1:NVal,1:NVal)
   Integer, intent(inout) :: Nval
   INTEGER,         PARAMETER :: dim0 = 5
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER(HSIZE_T) :: dims(2)
   INTEGER(HSIZE_T) :: maxdims(2)
   Real(dp), DIMENSION(:,:), ALLOCATABLE, TARGET :: xdata    ! Read buffer
   INTEGER :: hdferr, k,j, F_class, ndims
   !INTEGER(SIZE_T) :: size, Prec
   !
   !Dims(1)=size(DblReal, DIM=1)
   !Dims(2)=size(DblReal, DIM=2)
   !write(2,*) 'Max dimension of array:',Dims(1),Dims(1)
   CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
   !
   CALL H5Aget_type_f(attr_id, type_id, hdferr)
   ! CALL H5tget_class_f(type_id, F_class, hdferr)
   ! CALL H5Tget_size_f(type_id, size, hdferr)
   ! CALL H5Tget_precision_f(type_id, Prec, hdferr)
    !write(*,*) '!ReadDblAtt, Att of file: ', F_class, size, Prec
    ! see for other options: https://user.iiasa.ac.at/~marek/HDF/RM_H5T.html
!        H5T_INTEGER (0)
!        H5T_FLOAT (1)
!        H5T_TIME (2)
!        H5T_STRING (3)
!        H5T_BITFIELD (4)
!        H5T_OPAQUE (5)
!        H5T_COMPOUND (6)
   !write(2,*) '!ReadDblArrAtt, type',attr_id, type_id, hdferr
   !write(2,*) '!AttrRead, class', F_class, error
   !
   CALL H5Aget_space_f(attr_id, space_id, hdferr)
   CALL H5Sget_simple_extent_ndims_f(space_id, ndims, hdferr)
   !write(2,*) '!ReadDblAtt, extent_ndim',ndims, hdferr
   If(ndims.eq.0) then
      Dims=1
   Elseif(ndims.eq.1) then ! 1 dimensional array
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      !write(2,*) '!ReadDblAtt, extent_dim', dims, maxdims, hdferr
   Else
      !write(2,*) '!ReadDblAtt, Do not know how to handle ',ndims,' dimensional array for', AttName
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      !write(2,*) '!ReadDblTAtt, extent_dim', dims, maxdims, hdferr
      !CALL H5Tclose_f(type_id, hdferr)
      !CALL H5Aclose_f(attr_id, hdferr)
      !return
   Endif
   !CALL H5Sget_simple_extent_npoints_f(space_id, npoints, hdferr)
   !  Write(2,*) 'H5Sget_simple_extent_npoints returns npoints=',npoints, 'total number of elements'
   ALLOCATE(xdata(1:dims(1),1:dims(2)) )
   CALL H5Aread_f(attr_id, type_id, xdata, dims, hdferr)
   !DO j=1, dims(2)
   !  Write(2,*) xdata(1:dims(1),j)
   !   DblReal(1:NVal,j)=xdata(1:NVal,j)
   !EndDO
   !write(2,*) ', # data=', dims(1)
   DEALLOCATE(xdata)
   CALL H5Sclose_f(space_id, hdferr)
   CALL H5Tclose_f(type_id, hdferr)
   CALL H5Aclose_f(attr_id, hdferr)
   !
   Return
9  continue
End Subroutine ReadDblTAtt
!=====================================================
!=====================================================
Subroutine ReadCmplxAtt(Grp_id, AttName, CArr, NVal)
   Use constants
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: Grp_id ! Group-handle
   character(len=*), intent(in) :: AttName
   Complex(dp), intent(out) :: CArr(1:NVal)
   Integer, intent(inout) :: Nval
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER(HSIZE_T) :: dims(2)
   INTEGER(HSIZE_T) :: maxdims(2)
   Real(dp), DIMENSION(1:1024), TARGET :: xdata    ! Read buffer
   INTEGER :: hdferr, i, F_class, ndims
   INTEGER(SIZE_T) :: size, Prec
  !INTEGER(HSIZE_T), DIMENSION(1:1)   ::  ndims
   !
  !
   ! Inspired by https://github.com/HDFGroup/hdf5/blob/develop/HDF5Examples/FORTRAN/H5T/h5ex_t_cmpdatt_F03.F90
   ! and  https://support.hdfgroup.org/documentation/hdf5/latest/_l_b_datatypes.html#title6  for the complex part
   !TYPE(C_PTR) :: f_ptr
   !TYPE complex_t
   !   Real(dp) :: re !   /*real part */
   !   Real(dp) :: im !;   /*imaginary part */
   !END TYPE complex_t;
   !TYPE(complex_t), TARGET :: tmp(1:2),rdata(1:512)   ! ;  /*used only to compute offsets */
   !INTEGER(HID_T)  :: complex_id ! Handles
   !Call H5Tcreate_f (H5T_COMPOUND, sizeof tmp, complex_id);
   !Call H5Tinsert_f (complex_id, "real", HOFFSET(tmp,re), H5T_NATIVE_DOUBLE);
   !Call H5Tinsert (complex_id, "imaginary", HOFFSET(tmp,im), H5T_NATIVE_DOUBLE);  !
   !CALL h5tcreate_f(H5T_COMPOUND_F, H5OFFSETOF(C_LOC(tmp(1)),C_LOC(tmp(2))), complex_id, hdferr)
   !CALL h5tinsert_f(complex_id, "real", H5OFFSETOF(C_LOC(tmp(1)),C_LOC(tmp(1)%re)), H5T_NATIVE_DOUBLE, hdferr)
   !CALL h5tinsert_f(complex_id, "imaginary",  H5OFFSETOF(C_LOC(tmp(1)),C_LOC(tmp(1)%im)), H5T_NATIVE_DOUBLE, hdferr)
   !
   CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
   !
   CALL H5Aget_type_f(attr_id, type_id, hdferr)
   !CALL H5tget_class_f(type_id, F_class, hdferr)
   !CALL H5Tget_size_f(type_id, size, hdferr)
   !write(2,*) '!ReadCMPLXAtt, Att of file: ', F_class, size !, Prec
   !Flush(unit=2)
   !
   CALL H5Aget_space_f(attr_id, space_id, hdferr)
   CALL H5Sget_simple_extent_ndims_f(space_id, ndims, hdferr)
   !write(2,*) '!ReadCmplxAtt, extent_ndim',ndims, hdferr
   !Flush(unit=2)
   CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
   !write(2,*) '!ReadCmplxAtt, extent_dim', dims, maxdims, hdferr
   !Flush(unit=2)

!   f_ptr = C_LOC(rdata(1))
!   CALL h5aread_f( attr_ID, complex_id, f_ptr, hdferr)
!   DO i = 1, dims(1)
!      WRITE(2,'(A,2I6,":")') TRIM(AttName), i, hdferr
!      WRITE(2,'("Real & Imag : ", 2f8.2)') rdata(i)%re, rdata(i)%im
!      Flush(unit=2)
!   END DO

   !ALLOCATE(xdata(1:dims(1)) )
   CALL H5Aread_f(attr_id, type_id, xdata, dims, hdferr)
   If(NVAL.lt.dims(1)) Then
      write(2,*) 'More data then allowed for by complex-array length', NVal, dims(1)
   Else
      NVal=dims(1)
   EndIf
   DO i = 1, NVal
      CArr(i)=cmplx( xdata(2*i-1), xdata(2*i) )
      !write(2,*) 'xx:',i, CArr(i)
      !Flush(unit=2)
   enddo
   !DEALLOCATE(xdata)


   CALL H5Sclose_f(space_id, hdferr)
   CALL H5Tclose_f(type_id, hdferr)
!   CALL H5Tclose_f(complex_id, hdferr)
   CALL H5Aclose_f(attr_id, hdferr)
   !
   Return
End Subroutine ReadCmplxAtt
!=====================================================
Subroutine ReadIntAtt(Grp_id, AttName, Intgr, NVal)
   Use constants
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: Grp_id ! Group-handle
   character(len=*), intent(in) :: AttName
   Integer, intent(out) :: Intgr(*)
   Integer, intent(out) :: Nval
   INTEGER,         PARAMETER :: dim0 = 5
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER(HSIZE_T) :: dims(1) = (/dim0/)
   INTEGER(HSIZE_T) :: maxdims(1)
   Integer, DIMENSION(:), ALLOCATABLE, TARGET :: xdata    ! Read buffer
   INTEGER :: hdferr, k,j
   !
   Intgr(1)=0
   CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
   !
   CALL H5Aget_type_f(attr_id, type_id, hdferr)
   !CALL H5tget_class_f(filetype_id, F_class, error)
   !write(2,*) '!AttrRead, class', F_class, error
   !
   CALL H5Aget_space_f(attr_id, space_id, hdferr)
   CALL H5Sget_simple_extent_ndims_f(space_id, k, hdferr)
   !write(2,*) '!ReadIntAtt, extent_ndim',k, hdferr
   If(k.eq.0) then
      Dims(1)=1
   Elseif(k.eq.1) then ! 1 dimensional array
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      !write(2,*) '!ReadIntAtt, extent_dim', dims, maxdims, hdferr
   Else
      write(2,*) '!ReadIntAtt, Do not know how to handle ',k,' dimensional array for', AttName
      NVal=0
      CALL H5Tclose_f(type_id, hdferr)
      CALL H5Aclose_f(attr_id, hdferr)
      return
   Endif
   !CALL H5Sget_simple_extent_npoints_f(space_id, npoints, hdferr)
   !  Write(2,*) 'H5Sget_simple_extent_npoints returns npoints=',npoints, 'total number of elements'
   ALLOCATE(xdata(1:dims(1)) )
   CALL H5Aread_f(attr_id, type_id, xdata, dims, hdferr)
   !DO j=1, dims(1)
   !  Write(2,'(g14.5)', ADVANCE='NO') xdata(j)
   !EndDO
   !write(2,*) ', # data=', dims(1)
   NVal=dims(1)
   Intgr(1:NVal)=xdata(1:NVal)
   DEALLOCATE(xdata)
   CALL H5Tclose_f(type_id, hdferr)
   CALL H5Sclose_f(space_id, hdferr)
   CALL H5Aclose_f(attr_id, hdferr)
   !
   Return
9  continue
End Subroutine ReadIntAtt
!=====================================================
!=====================================================
Subroutine ReadStrAtt(Grp_id, AttName, String, NVal)
!  Inspired by https://github.com/HDFGroup/hdf5/blob/develop/HDF5Examples/FORTRAN/H5T/h5ex_t_vlstring_F03.F90
   Use constants
   USE HDF5
   USE ISO_C_BINDING
   IMPLICIT NONE
   INTEGER(HID_T), intent(in) :: Grp_id ! Group-handle
   character(len=*), intent(in) :: AttName
   Character(Len=*), intent(out) :: String
   Integer, intent(inout) :: Nval     ! Length of string
   INTEGER,         PARAMETER :: dim0 = 1
   INTEGER(HID_T) :: attr_id, space_id, type_id ! handles
   INTEGER(HSIZE_T) :: dims(1) = (/dim0/)
   INTEGER(HSIZE_T) :: maxdims(1)
   TYPE(C_PTR) :: f_ptr
   INTEGER ::  F_class
   INTEGER(SIZE_T) :: size, Prec
   INTEGER :: hdferr, k,j,m
   !
   TYPE(C_PTR), DIMENSION(:), ALLOCATABLE, TARGET :: vlCHdata ! Read buffer
   integer  :: vclen
!   CHARACTER(len = vclen, kind=c_char),  POINTER :: vcdata ! A pointer to a Fortran string
   CHARACTER(len = NVal, kind=c_char),  POINTER :: vcdata ! A pointer to a Fortran string
   CHARACTER(LEN=1), DIMENSION(1), TARGET :: tdata
   Logical :: First=.true.
   !
   vclen=LEN(String)
   !If(LEN(String).lt.vclen) vclen=LEN(String)
   String='  '
   !flush(Unit=2)
   CALL h5aopen_f(Grp_id, AttName, attr_id, hdferr)
   !
   !write(2,*) attr_id, hdferr
   !flush(Unit=2)
   CALL H5Aget_type_f(attr_id, type_id, hdferr)
!       CALL H5tget_class_f(type_id, F_class, hdferr)
!       CALL H5Tget_size_f(type_id, size, hdferr)
!       CALL H5Tget_precision_f(type_id, Prec, hdferr)
!       write(2,*) '!ReadStrAtt, On file: ', F_class, size, Prec
   If(First) Then
      tdata(:)='   '
      f_ptr = C_LOC(tdata(1)(1:1))
      CALL H5Aread_f(attr_id, type_id, f_ptr, hdferr)
   EndIf
   !
   !flush(Unit=2)
   CALL H5Aget_space_f(attr_id, space_id, hdferr)
   CALL H5Sget_simple_extent_ndims_f(space_id, k, hdferr)  ! see https://davis.lbl.gov/Manuals/HDF5-1.6.5/RM_H5S.html
!   write(2,*) '!ReadChAtt, extent_ndim',k, hdferr
   !flush(Unit=2)
   If(k.eq.0) then
      Dims(1)=1
!      write(2,*) '!ReadChAtt, extent_dim, k=', k, dims, maxdims, hdferr
   Elseif(k.eq.1) then ! 1 dimensional array
      CALL H5Sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      !write(2,*) '!ReadChAtt, extent_dim', dims, maxdims, hdferr
   Else
      write(2,*) '!ReadStrAtt, Do not know how to handle ',k,' dimensional array for', AttName
      NVal=0
      CALL H5Tclose_f(type_id, hdferr)
      CALL H5Aclose_f(attr_id, hdferr)
      return
   Endif
   !  Write(2,*) 'H5Sget_simple_extent_npoints returns npoints=',npoints, 'total number of elements'
   !flush(Unit=2)
   ALLOCATE(vlCHdata(1:Dims(1)))
   f_ptr = C_LOC(vlCHdata(1))
   CALL h5Aread_f(attr_id, H5T_STRING, f_ptr, hdferr)
   DO m = 1, Dims(1)
     CALL C_F_POINTER(vlCHdata(m), vcdata)
     j = 0
     DO
         !write(2,*) m,j, vcDATA(j+1:j+1)
         !Flush(unit=2)
         IF(vcDATA(j+1:j+1).EQ.C_NULL_CHAR .OR. j.GE.vclen) EXIT
         j = j + 1
     EndDO
     !Write(2,'(A,i2,2A,"(",I0,"): ",A)') 'length=',j,', ',trim(AttName), m, vcdata(1:j)
     !Write(2,"(A,', ')", ADVANCE='NO') vcdata(1:j)
   End DO
   NVal=j
   String=vcdata(1:j) ! (1:NVal)
   !
   DEALLOCATE(vlCHdata)
   CALL H5Tclose_f(type_id, hdferr)
   CALL H5Sclose_f(space_id, hdferr)
   CALL H5Aclose_f(attr_id, hdferr)
   !
   Return
9  continue
End Subroutine ReadStrAtt
!=====================================================
