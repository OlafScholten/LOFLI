Module TrackConstruct
   Use constants, only : dp
   Character(len=100) :: PreDefTrackFile
   Integer, parameter :: PreDefTrackNr_Max=9  !  Maximum number of Pre-defined Tracks, serves also as the maximal number of long tracks that might be set
   Integer, parameter :: NrPreDefTrackPoints_Max=900   ! Maximum number of defining times per Pre-defined Track
   Real(dp), save :: PreDefTrack(0:3,1:NrPreDefTrackPoints_Max,1:PreDefTrackNr_Max)
   Integer, save :: tNrS_max(1:PreDefTrackNr_Max), PreDefTrackNr ! total number of sources on predefined track
   Integer, save :: tNrS(1:PreDefTrackNr_Max)=1    ! Index of last used point on this track
   Integer :: TrackNr, LongTrackNr, LongTrack_Min=20, NLongTracksMax !12
   ! PreDefTrackNr_Max  serves also as the max value for NLongTracksMax
   ! NLongTracksMax     serves as the max number of Longtracks that can be found, # = LongTrackNr
   ! LongTrackNr is the actual number of LongTracks that have been found, with NLongTracksMax as max
   ! LongTrack_Min   denotes the minimal number of sources on a track to be called a Longtrack
   ! TrackNrMax   is the max number of tracks that cen be deald with, including short ones
   ! TrackNr is the actual number of tracks that have been constructed, including short ones with TrackNrMax as the max
   Integer, parameter :: TrackNrMax=39, TrackLenMax=5000
   Integer :: TrackENr(TrackNrMax), TrackE(TrackLenMax,TrackNrMax)
   Real*8 :: LeaderPos(1:4,0:TrackLenMax,TrackNrMax)
   Real*8 :: Wtr  ! weighting of new source location for track definition
   Real*8 :: Aweight ! Determines importance of amplitude in weighting new point for track (=0 is not important)
   Real*8 :: MaxTrackDist ! maximal distance from trackhead
   Real*8 :: TimeWin   !  Time window for track smoothing
   Real*8 :: HeightFact   !  Factor to increase "MaxTrackDist" for height, used for track smoothing
   Real*8 :: TrackTimeLim=5. ! maximal distance between sources to mark short tracks for deletion
   Real*8 :: SrcDensTimeResol
   !Integer :: TrackNrLim=1
   Integer :: TOrder=-1  ! set to -1 for running tracks backward
   Integer, parameter :: Nmax_MTL=500
   Real*8 :: MeanTrackLoc(1:4,0:Nmax_MTL+1), dt_MTL
contains
!End Module TrackData
!===============================================
!  Contains
!===============================================
Subroutine Assign2Tracks(RA, SrcI20_r, SourcTotNr)
! version 17a, use reverse time order
   !  On return:
   ! TrackE(k,i)=j :  Source TrackE(k,i) is the k^th source assigned to track i
   ! TrackENr(i) : Total number of sources assigned to track i
   ! Used:
   ! MaxTrackDist = maximal distance for a source to be removed from the track-head to be assigned to a track
   ! wtr = weigth for new found source position to determine position update of track-head
    Use constants, only : dp
   !Use PredefinedTracks, only : ReadPreDefTr
   !Use TrackConstruct, only : TrackNr, LongTrackNr, LongTrack_Min, TrackNrMax, TrackLenMax
   !Use TrackConstruct, only : Wtr, MaxTrackDist, HeightFact, NLongTracksMax, TrackENr, TrackE, TrackTimeLim, TrackNrLim
   IMPLICIT none
   Real(dp), Intent(in) :: RA(4,*)
   Real, intent(in) :: SrcI20_r(*)
   Integer, intent(in) :: SourcTotNr ! , Label(4,*)
   !Character(len=*), intent(in) :: PlotFile, MyTrackFile
   Real*8 :: TrackPos(1:3,TrackNrMax)  !  TrackPos(1:3,i): position of the head of the i^th track
   Real*8 :: TrackWeight(TrackNrMax), AmplWeight
   Integer :: i_cls, n_cls, Cls_track(3)
   Real*8 :: Cls_dist(1:3), dist, PWtr
   integer :: j,k,i_track, TotLongTrackEve, j_i, j_f, itst=5
   !
   !-- Get predefined tracks (if any)
   !If(TrackNrLim.lt.TrackNrMax) TrackNrLim=TrackNrMax
   !Call ReadPreDefTrFile(MyTrackFile)
    ! Reconstruct TrackPosition at time of source i
    !
   TrackNr=PreDefTrackNr
   TrackTimeLim=2.* TimeWin ! Important for not getting too many 'stray' tracks that mess-up real track finding
   TrackENr(:)=0
   TrackPos(:,:)= -999. ! basically put them all out-of-reach
   tNrS(:)=1
   TrackWeight(:)=1.
   !Write(2,*) '!Assign2Tracks, Number of predefined tracks=',PreDefTrackNr,',TrackNrMax=', TrackNrMax
   !Write(2,*) '!Assign2Tracks, heads of predefined tracks=',PreDefTrack(0,1,1:PreDefTrackNr)
   !TrackE(TrackENr(TrackNr),TrackNr)=j
   ! TrackPos(1:3,TrackNr)=RA(2:4,j)
   !TOrder=-1
   !TrackTimeLim=2.
   If(TOrder.eq.1) then
      j_i=1
      j_f=SourcTotNr
   Else
      j_f=1
      j_i=SourcTotNr
      TOrder=-1
   EndIf
   !write(2,*) 'Assign2Tracks: SourcTotNr=',SourcTotNr, j_i,j_f, TrackNr
   Do j=j_i,j_f,TOrder ! loop over all sources
      !write(2,*) '!Assign2Tracks-a:',j,TrackPos(1:3,itst)
      Call GetPreDefTrPos(RA(1,j),TrackPos) ! fills positions of all predefined tracks at time RA(1,j)
      n_cls=0  ! number of close-lying tracks
      !write(2,*) 'PreDefTrPos:',j,RA(1,j),TrackPos(1:3,1)
      Do i_track=1,TrackNr
         !dist=0.         ! distance to the next point (in time)
         dist=((TrackPos(3,i_track)-RA(4,j))/HeightFact)**2  ! weigh vertical distance by factor "HeightFact" less
         !dist=dist/25.      ! used to weigh vertical distance by factor 5 less
         dist=dist +(TrackPos(1,i_track)-RA(2,j))**2  ! changed to factor 1 less weight for z
         dist=dist +(TrackPos(2,i_track)-RA(3,j))**2
         Dist=sqrt(dist)       ! distance of track-head(i) to the next (in time) source(j)
         !If(i_track.lt.2) Write(2,*) j,RA(1,j),RA(2,j),Dist,i_track, MaxTrackDist
         If(dist .gt. MaxTrackDist) cycle
         !  Do not update tracks if not active for a while
         !  Not really useful, since later activity at same spot should be assigned to same track
         !If(TrackENr(i_track).gt.0) Then
         !   If(i_track.le. PreDefTrackNr) Then ! predefined track requires special treatment
         !      If((tNrS(i_track).ge. tNrS_max(i_track)) .and. &  !  past the end of this predefined track, keep going
         !         (TOrder*(RA(1,j)-RA(1,TrackE(TrackENr(i_track),i_track))).lt. TrackTimeLim) ) cycle ! track is too old
         !   Else
         !      If(TOrder*(RA(1,j)-RA(1,TrackE(TrackENr(i_track),i_track))).lt. TrackTimeLim) cycle ! track is too old
         !   EndIf
         !EndIf
         ! write(2,*) TrackNr,j,i,dist,TrackPos(1:3,i),n_cls
         ! Add to existing Track
         n_cls=n_cls+1
         Cls_track(n_cls)=i_track
         Cls_dist(n_cls)=Dist ! store distances to track, take closest as selection preference
         !Cls_dist(n_cls)=1./TrackENr(i) ! Use the longest track as preference (Marten's suggestion April 2026)
         If(n_cls.eq.3) exit
         !goto 10
      enddo
      AmplWeight=(SrcI20_r(j)*Aweight+1.)  ! Amplitude determined weight of the new source
      !write(2,*) 'Assign2Tracks: Source=',j,n_cls,dist,TrackNr, TrackNrLim
      !
      If(n_cls.eq.0) then  ! no close-lying track, start a new one
         ! Open new track
         !write(2,*) 'n_cls=0',RA(2:4,j),dist
         If(TrackNr.ge. TrackNrMax) cycle
         TrackNr=TrackNr+1           ! found a new track
         TrackENr(TrackNr)=1        ! number of sources on this track
         TrackE(TrackENr(TrackNr),TrackNr)=j    ! source number
         TrackPos(1:3,TrackNr)=RA(2:4,j)
         TrackWeight(TrackNr)=AmplWeight  !  Intensity
         !write(2,*) 'Assign2Tracks: source,newtrack=',j,TrackNr
      Else
         !write(2,*) 'n_cls=',n_cls,Cls_track(1:n_cls),Cls_dist(1:n_cls)
         i_cls=minloc(Cls_dist(1:n_cls),Dim=1) ! get closest track
         ! i_cls=1  !                        get first track that is close
         i_track=Cls_track(i_cls)           ! Track-number of closest track is i
         If(TrackENr(i_track) .lt. TrackLenMax) then   ! Check if maximal track-length will be exceeded
             TrackENr(i_track)=TrackENr(i_track)+1   ! last index for this track
             TrackE(TrackENr(i_track),i_track)=j     ! store event-number j in top-position of track i
         endif
         !If(i.eq.5) Write(2,*) '!Assign2Tracks-W:',Wtr,AmplWeight,TrackWeight(i)
         PWtr=Wtr*AmplWeight/TrackWeight(i_track)
         TrackWeight(i_track)=(TrackWeight(i_track)+PWtr*AmplWeight)/(1.d0+PWtr)  !  update Intensity trackhead
         TrackPos(1:3,i_track)=(TrackPos(1:3,i_track)+PWtr*RA(2:4,j))/(1.d0+PWtr) ! update track position
         !
         !If(i.eq.5) Write(2,*) '!Assign2Tracks-c:',j,RA(1,j),n_cls,i,TrackNr,Cls_dist(i_cls)*1000., &
         !   TrackENr(i), TrackPos(1:3,i)
         !write(2,*) 'Assign2Tracks: source,track=',j,i, sqrt(sum((TrackPos(1:3,i)-RA(2:4,j))**2 ))
      Endif
      ! Check for long non-active tracks
      Do i_track = 1+PreDefTrackNr, TrackNr
         !If(i.le. PreDefTrackNr) Then ! predefined track requires special treatment
         !   If(tNrS(i).lt. tNrS_max(i)) cycle !  Not yet at the end of this predefined track, keep going
         !EndIf
         k=TrackE(TrackENr(i_track),i_track)  ! event number of last member
         If(TOrder*(RA(1,j)-RA(1,k)).lt. TrackTimeLim) cycle ! track should continue; take care of proper time-order
         If(TrackENr(i_track).lt. LongTrack_Min) then ! delete this track, should not be done for predefined tracks since otherwise their bookkeeping is messed up
            !write(2,*) '!Assign2Tracks, delete track:', i, TrackNr, TrackENr(i), j, RA(1,j)
            If(i_track.lt.TrackNr) then
               Do k=i_track+1,TrackNr  ! move tracks
                  TrackENr(k-1)=TrackENr(k)
                  TrackE(1:TrackENr(k-1),k-1)=TrackE(1:TrackENr(k),k)
                  TrackPos(1:3,k-1)=TrackPos(1:3,k)
                  TrackWeight(k-1)=TrackWeight(k)
               Enddo
            EndIf
            TrackNr=TrackNr-1 ! decrease the number of tracks
            exit
         endif
      Enddo
      !
   enddo ! loop over events
   !
   ! Clean-up short tracks
   LongTrackNr=TrackNr
   TotLongTrackEve=0
 !  Do i = 1, TrackNr
 !     If(TrackENr(i).lt. LongTrack_Min) then ! delete this track
 !        LongTrackNr=LongTrackNr-1
 !        If(TrackENr(i).le.0) cycle
 !     endif
 !     j=TrackE(1,i)  ! source number for first source on this track
 !     k=TrackE(TrackENr(i),i)  ! Source number of last source on this track
 !!     write(2,"(A,i2,A,I4,A,2F7.1,2I5)") 'TrackNr=',i,', has # pixels=',TrackENr(i),'; t_i, t_f =',RA(1,j),RA(1,k)!,j,k
 !     TotLongTrackEve=TotLongTrackEve + TrackENr(i)
   !
   !write(2,*) '!Assign2Tracks, all tracklengths:',TrackNr, TrackENr(1: TrackNr)
   LongTrackNr=0
   Do i_track = 1, TrackNr
      !write(2,*) '!Assign2Tracks, track#',i,TrackENr(i)
      If(TrackENr(i_track).lt. LongTrack_Min) cycle
      If(LongTrackNr.ge.PreDefTrackNr_Max) cycle
      LongTrackNr=LongTrackNr+1
      TotLongTrackEve=TotLongTrackEve + TrackENr(i_track)
      If(LongTrackNr.eq.i_track) cycle
      TrackENr(LongTrackNr)=TrackENr(i_track)
      TrackE(1:TrackENr(LongTrackNr),LongTrackNr)=TrackE(1:TrackENr(i_track),i_track)
   enddo
   !
   write(2,"(A,i5,A,I5)") 'Nr of events=',SourcTotNr,' , total # in long tracks=',TotLongTrackEve
   write(2,"(A,i2,A,I2)") 'Nr of tracks=',TrackNr,'; # of long tracks=', LongTrackNr
   if(LongTrackNr.gt.NLongTracksMax) then
     LongTrackNr=NLongTracksMax
     write(*,*) 'LongTrackNr reduced to', NLongTracksMax
   endif
   Do i_track = LongTrackNr+1, TrackNr
      TrackENr(i_track)=0  ! throw away all other tracks
   EndDo
   !Call Flush(2)
   !
   Return
End Subroutine Assign2Tracks
!===============================================
Subroutine ConstructTracks(DS_Mode, RA, SrcI20_r, SrcPZen, SrcPAzi, SrcWidth, IPerm, SourcTotNr, PlotFile, PolarAna, Stk_NEh)
   ! Construct mean, smooth, tracks from assigned source locations on return in  LeaderPos
   ! Calculate lateral deviations of source locations from mean track
   ! Used:
   ! TimeWin = width of gaussian in time to weigh the sources to obtain mean position of track
   ! Discussion:
   ! The parameter "TimeWin" is essential to smooth out the plotted track. When too small the curve moves back and
   !  forth, following the individual sources, when too big many corners may be cut-off
   !Use TrackConstruct, only : TrackNr, LongTrackNr, LongTrack_Min, TrackENr, TrackE, LeaderPos
   !Use TrackConstruct, only : Wtr, MaxTrackDist, TimeWin, TOrder, TrackLenMax
   Use constants, only : dp, pi
   IMPLICIT none
   Real(dp), Intent(in) :: RA(4,*)
   Real, intent(in) :: SrcI20_r(*), SrcPZen(*), SrcPAzi(*)
   Integer, intent(in) :: DS_Mode, SourcTotNr, SrcWidth(*), IPerm(*) ! , Label(4,*)
   Logical, intent(in) :: PolarAna
   Complex, intent(in) :: Stk_NEh(1:6,*)
   Character(len=*), intent(in) :: PlotFile
   !Real*8 :: TrackPos(1:3,TrackLenMax)  !  TrackPos(1:3,i): position of the head of the i^th track
   !
   Integer :: i_track, j,k,kk,jk
   Character*8 :: extension
   Real*8 :: Xsq, Ysq, Zsq, Xms, Yms, Zms, X5,Y5,Z5, tw, w, Pos(0:3), Post(0:3), vel(1:3), dt
   Real*8 :: RadDev, HorDev, HDist, Velocity, TW2, V_hor, V_th, V_ph
   complex  :: LeaderStks(1:6), AveStks(1:3,1:3) !  ,TrackLenMax)
   Real(dp) :: PolZen(1:3), PolAzi(1:3), PolMag(1:3), PoldOm(1:3), Thet1, Phi1
   Real(dp) :: Polv(1:3), Trv(1:3), distv(1:3), vv(1:3), PdothatV, PprphatV, PdothatTr, PdotTr, PdotD, dist, Trd,PdotR
   Real(dp) :: Vh(1:3), Qv(1:3), Qd, PdotQ, Pdoth, wp,twp  ! polarisation related
   logical :: prin, WrFil=.true., FinDiffVelocity=.false., First
   integer :: srcrs
   !Integer, Parameter :: bin_max=30
   !Integer :: i_bin
   !Real*8 :: Hist1(0:bin_max), Hist2(0:bin_max)
   !Real*8 :: Bin1size=0.0001, Bin2size=0.020
   !
   Write(2,"(A,f7.4,A)") 'Time window for track smoothing=',TimeWin,'[ms]'
   Tw2=TimeWin*TimeWin
   !Call Flush(2)
   !    Hist1=0.000001 ; Hist2=0.000001
   WrFil=.true.
   If( LEN_TRIM(PlotFile) .le. 1) WrFil=.false.
   !Write(2,*) '!ConstructTracks, plotfile "', TRIM(PlotFile),WrFil,LongTrackNr,PolarAna
   prin=.false.   !  Do not print polarization observables
   !prin=.true.   !  Do not print polarization observables
   PolZen(1:3)=0. ; PolAzi(1:3)=0. ; PolMag(1:3)=0. ; PoldOm(1:3)=0.
   do i_track=1,LongTrackNr
      !write(2,*) 'ConstructTracks',i,TrackENr(i), LongTrack_Min, PolarAna
      If(WrFil) Then
         !write(extension,"(A2,i1,A4)") '_s',nxx,'.dat' !,&
         write(extension,"('-tr',i1)") i_track !,&
         !write(extension,"(i1,A4)") i_LongTr,'.plt' !,&
         !Write(2,*) '!ConstructTracks, File29 "', TRIM(PlotFile)//trim(extension)//'.plt'
         OPEN(unit=29,FILE=TRIM(PlotFile)//trim(extension)//'.plt',FORM='FORMATTED',STATUS='unknown')
         write(29,"(' MaxTrackDist=',F6.1,' [m],TimeWin=',F8.4,' [ms],dt_MTL=',F8.4)")  MaxTrackDist*1000., TimeWin, dt_MTL
         write(29,"('!',T22,'Running Average Leader Head position',T73,'Source position',T121,'Derived quantities')")
         write(29,"('!',T7,'time',T22,'North=y',T38,'East=x',T53,'height=z',T73,'North=y',T89,'East=x',T104,'z=height', &
            T121,'Delta_t[ms]',T137,'Delta_Rad[km]',T153,'Delta_Rxz',T169,'Delta_h',T188,'v[km/ms]',T202,'Dist.toTip[m]')")
         If(PolarAna) Then
            !Write(2,*) '!ConstructTracks, File30 "', TRIM(PlotFile)//trim(extension)//'Angls.plt'
            OPEN(unit=30,FILE=TRIM(PlotFile)//trim(extension)//'Angls.plt',FORM='FORMATTED',STATUS='unknown')
            write(30,"('!',T10,'Running Average Leader Head position',T47,'Velocity angle',T77,&
               'Polarization amplitudes & angles')")
            write(30,"('!',T5,'time',T17,'North=y',T28,'East=x',T39,'z=height',T50,'Th(Zen),Azim(N)',T72,'Ampl', &
               T82, 'Th(Zen), Azim(N), d(omga)',T116,'Repeated twice more', &
               T184,'F(P.V), F(P.R),   Dist, P.Dist,   TrDist,  P.Tr,', &
               T239, 'Qd, PdotQ, Pdoth')")
   !!   time        North=y    East=x     z=height   Th(Zen),Azim(N)       Ampl      Th(Zen), Azim(N), d(omga)         Repeated twice more                                                  F(P.V), F(P.R),   Dist,  P.Dist,   TrDist,   P.Tr, Qd, PdotQ, Pdoth
   ! 1154.921114    1.09539  -10.04397    9.27672  ,  38.87,  52.37   ,    8.979    ,  45.56, -18.44,  13.98 ,    1.712    ,  49.73,-165.37,   7.14 ,    1.400    ,  73.84,  88.29,  12.04, 0.565, 0.865,    0.976, 0.600,    0.290, 0.205,    0.290, 0.799, 0.949
         EndIf
      EndIf
      Xsq=0.
      Ysq=0.
      Zsq=0.
      vv(1:3)=0.
      First=.true.
      Do k=1,TrackENr(i_track)
         j=TrackE(k,i_track) ! j= rank-number of k-th source on track i
         !write(2,*) 'ConstructTracks:k,j', k,j
         ! Calculate Estimated Leader position
         tw=0.
         twp=0.
         srcrs=0
         Pos(0:3)=0.
         Post(0:3)=0.
         LeaderStks(1:6)=0.
         Do kk=1,TrackENr(i_track) ! average positions of sources along this track with gaussian-in-time weighting
             jk=TrackE(kk,i_track) ! jk= rank-number of other sources on track i
             dt=(RA(1,j)-RA(1,jk))**2        ! dt has units of t^2 !!!
             If(dt.gt.10.*Tw2) cycle  ! should be more than (TrackTimeLim=3*TimeWin)^2
             w=exp(-dt/Tw2)*(SrcI20_r(j)*Aweight+1.)  ! Include intensity in weight factor
             srcrs=srcrs+1
             tw=tw+w
             dt=(RA(1,jk)-RA(1,j))       ! dt has units of t
             Pos(0:3)=Pos(0:3)+w*(RA(1:4,jk)-RA(1:4,j))
             Post(0:3)=Post(0:3)+w*(RA(1:4,jk)-RA(1:4,j))*dt
             If(PolarAna) Then
               If(DS_Mode .eq. 3) Then
                  wp=w*SrcWidth(Iperm(jk))
               Else
                  wp=w
               EndIf
               twp=twp+wp
               LeaderStks(1:6)=LeaderStks(1:6)+wp*Stk_NEh(1:6,Iperm(jk))
           EndIf
         enddo
         pos(0:3)=pos(0:3)/tw
         post(0:3)=post(0:3)/tw
         If(srcrs.le.1) Then
            vel(1:3)=0.
            pos(1:3)=0.
         Else
         !  These expressions result from fitting a straight line $x_i=x_0 + t_i v_0$ to this particular section,
         !  where x_0 and v_0 are the free parameters, and the subtraction of the central coordinates makes that the
         !  point of interest lies at t_i=0.
            vel(1:3)=(Post(1:3)-pos(0)*Pos(1:3))/(Post(0)-pos(0)*pos(0))
            pos(1:3)=(Post(0)*pos(1:3)-pos(0)*Post(1:3))/(Post(0)-pos(0)*pos(0))
         EndIf
         LeaderPos(1,k,i_track)=RA(1,j)         ! Time of the leader head = the time of the last source
         LeaderPos(2:4,k,i_track)=RA(2:4,j) +Pos(1:3) ! - pos(0)*vel(1:3)  ! position of the leader head
         !write(2,"(A,I4,3F8.3,9x,4F10.5,6x,3F9.6,10x,3F9.6)") '!Velocity=',k, vel(1:3), &
         !      LeaderPos(1:4,k,i_track), Pos(1:3),-pos(0)*vel(1:3)
         !write(2,"(A,3F9.6,10x,3F9.6)") '!correct=', Pos(1:3),-pos(0)*vel(1:3)
         !write(2,"(A,3F10.5,I4,F8.2,3F14.9)") '!src=', RA(2:4,j), srcrs, tw,Post(0),pos(0), (Post(0)-pos(0)*pos(0))
         !
         If(PolarAna) Then
            LeaderStks(1:6)=LeaderStks(1:6)/twp
            Call PolPCACathCon(LeaderStks, PolZen, PolAzi, PolMag, PoldOm, prin)
         EndIf
         !
         RadDev=(RA(4,j)-LeaderPos(4,k,i_track))*RA(4,j)  ! deviation along the axis from souce to reference antenna
         HorDev=0.d0
         HDist=0.d0
         Do kk=2,3
            RadDev=RadDev+(RA(kk,j)-LeaderPos(kk,k,i_track))*RA(kk,j)
            HorDev=HorDev+(RA(kk,j)-LeaderPos(kk,k,i_track))*RA(5-kk,j)*(-1)**kk  ! cross product in horizontal plane
            HDist=HDist+ RA(kk,j)*RA(kk,j)            ! length of vector, distance^2 to reference
         EndDo
         RadDev=RadDev/SQRT(HDist+ RA(4,j)*RA(4,j))
         HorDev=HorDev/SQRT(HDist)
         dist=1000.*sqrt(SUM( (LeaderPos(2:4,k,i_track)-RA(2:4,j))**2 ))  ! distance from tip; in [m]
         !
         Xsq=Xsq+(LeaderPos(2,k,i_track)-RA(2,j))*(LeaderPos(2,k,i_track)-RA(2,j))
         Ysq=Ysq+(LeaderPos(3,k,i_track)-RA(3,j))*(LeaderPos(3,k,i_track)-RA(3,j))
         Zsq=Zsq+(LeaderPos(4,k,i_track)-RA(4,j))*(LeaderPos(4,k,i_track)-RA(4,j))
         !
         If(FinDiffVelocity) then
            If(k.eq.1) cycle   ! otherwise LeaderPos(1,k-1,i) is not defined
            If(abs(LeaderPos(1,k,i_track)-LeaderPos(1,k-1,i_track)).lt. 1.D-7) Then
               If((k.le.3) ) Then
                  Velocity=0.  ! units: 10^6 m/s
               Else
                  If((LeaderPos(1,k,i_track)-LeaderPos(1,k-2,i_track)).ne. 0.) Then
                     Velocity=TOrder*SQRT(SUM((LeaderPos(2:4,k,i_track)-LeaderPos(2:4,k-2,i_track))**2))/ &
                           (LeaderPos(1,k,i_track)-LeaderPos(1,k-2,i_track))  ! units: 10^6 m/s
                  EndIf
                  !write(2,*) 'Mean Velocity',k, Velocity, SQRT(SUM((LeaderPos(2:4,k,i)-LeaderPos(2:4,k-2,i))**2)), &
                  !   (LeaderPos(1,k,i)-LeaderPos(1,k-2,i))
               EndIf
            Else
               Velocity=TOrder*SQRT(SUM((LeaderPos(2:4,k,i_track)-LeaderPos(2:4,k-1,i_track))**2))/ &
                     (LeaderPos(1,k,i_track)-LeaderPos(1,k-1,i_track))  ! units: 10^6 m/s
               Vv(1:3)=(LeaderPos(2:4,k,i_track)-LeaderPos(2:4,k-1,i_track))/(LeaderPos(1,k,i_track)-LeaderPos(1,k-1,i_track))
               !write(2,*) '!Velocity b=',k, vel(1:3),Vv(1:3)
               !write(2,*) 'Velocity',k, Velocity, SQRT(SUM((LeaderPos(2:4,k,i)-LeaderPos(2:4,k-1,i))**2)), &
               !   (LeaderPos(1,k,i)-LeaderPos(1,k-1,i))
            EndIf
         Else
            vv(1:3)=vel(1:3)
            Velocity=sqrt(SUM(vel(1:3)*vel(1:3)))
         EndIf
         V_hor=sqrt(Vv(1)*Vv(1) + Vv(2)*Vv(2))
         V_th=atan2(V_hor,Vv(3))*180./pi  ; V_ph=atan2(Vv(2),Vv(1))*180./pi
         If(PolarAna .and. (DS_Mode .eq. 3)) Then  ! ATRID
            Vh(1:3)=Vv(1:3)/Velocity     ! normalized to unity
            polv(1)=sin(SrcPZen(Iperm(j))*pi/180.) * cos(SrcPAzi(Iperm(j))*pi/180.)
            Polv(2)=sin(SrcPZen(Iperm(j))*pi/180.) * sin(SrcPAzi(Iperm(j))*pi/180.)
            Polv(3)=cos(SrcPZen(Iperm(j))*pi/180.)
            PdothatV=abs(sum(Polv(1:3)*Vh(1:3)) )
            distv(1:3)=1000.*(LeaderPos(2:4,k,i_track)-RA(2:4,j))  ! in [m]
            PdotD=abs(sum(Polv(1:3)*distv(1:3))/(dist+0.0001))    ! Add 0.1 mm to avoid /0.
            Trv(1:3)=distv(1:3)-Vh(1:3) * sum(distv(1:3)*Vh(1:3))   ! transverse distance vector from leader; in [m]
            Trd=sqrt(sum(Trv(1:3)*Trv(1:3)) ) !+ 0.000001)   ! Add 0.001 mm^2 to avoid /0
            Trd=TrD+ 0.000001   ! Add 0.001 mm to avoid /0
            Qv(1) = Trv(2)*Vh(3)-Trv(3)*Vh(2)  ! Q= (Tr x V)
            Qv(2) = Trv(3)*Vh(1)-Trv(1)*Vh(3)
            Qv(3) = Trv(1)*Vh(2)-Trv(2)*Vh(1)
            Qd=sqrt(sum(Qv(1:3)*Qv(1:3)))
            Qd=Qd+ 0.00001   ! Add 0.001 mm to avoid /0; should equal Trd
            PdotTr=abs(sum(Polv(1:3)*Trv(1:3))/Trd )
            PdotQ=abs(sum(Polv(1:3)*Qv(1:3))/Qd )
            PdotR=abs(sum(Polv(1:3)*RA(2:4,j))/sqrt(sum(RA(2:4,j)*RA(2:4,j))) )
            Pdoth=abs(Polv(3))
            If(TrD.lt.0.2) Then
               PdotQ=0.
               PdotTr=0.
            EndIf
            If(First) Then
               Thet1=V_th ;  Phi1=V_ph
               First=.false.
            EndIf
            If( (abs(PolAzi(1)-Phi1) .gt. 90.) .and. (abs(PolAzi(1)-Phi1) .lt. 270.) ) Then
               PolAzi(1)=PolAzi(1)+180.
               If(PolAzi(1) .gt. 180.) PolAzi(1)=PolAzi(1)-360.
               PolZen(1)=180.-PolZen(1)
            EndIf
            Phi1=PolAzi(1)
            If(WrFil) Then
               write(29,"(1x,4(2x,g14.8),3x,3(2x,g14.8),3x,g14.8,3(2x,g14.8),3x,g12.3,1x,F8.2)") &
                    LeaderPos(1:4,k,i_track), RA(2:4,j), LeaderPos(1,k,i_track)-LeaderPos(1,k-1,i_track) &
                    ,RadDev,HorDev,RA(4,j)-LeaderPos(4,k,i_track), Velocity, dist
               If(PolarAna) write(30,"(1x,F11.6,3(F11.5), 2x, 2(',',f7.2) ,2x, 3(' , ',g12.4, 3(',',f7.2)), &
                     2(',',F6.3),3(',',F9.3,',',F6.3),',',F6.3 )") &
                    LeaderPos(1:4,k,i_track), V_th, V_ph, (PolMag(jk), PolZen(jk), PolAzi(jk), PoldOm(jk), jk=1,3), &
                    PdothatV, PdotR, dist, PdotD, Trd, PdotTr, Qd, PdotQ, Pdoth
            EndIf
            !If(PolarAna) write(2,"(1x,F11.6,3(F11.5), 2x, 2(',',f7.2) ,2x, 3(' , ',g12.4, 3(',',f7.2)) )") &
            !     LeaderPos(1:4,k,i), V_th, V_ph, (PolMag(j), PolZen(j), PolAzi(j), PoldOm(j), j=1,3)  !V_hor, V_N, V_E, V_h!
            !write(2,*) 'ConstructTracks', PolMag(:), PolZen(:)
         EndIf
      Enddo  ! k=1,TrackENr(i) loop over sources in track i
      !
      If(PolarAna) Then
            LeaderStks(1:6)=0
            twp=0
            wp=1.
            Do k=1,TrackENr(i_track)
               j=TrackE(k,i_track) ! j= rank-number of k-th source on track i
               If(DS_Mode .eq. 3) Then
                  wp=SrcWidth(Iperm(j))
               EndIf
               !write(2,*) 'ConstructTracks;i,j', i, k, j, Iperm(j)
               !Flush(unit=2)
               LeaderStks(1:6)=LeaderStks(1:6)+Stk_NEh(1:6,Iperm(j))*wp
               twp=twp+wp
               !write(2,"('!',4I4,10F8.3)") k,j,Iperm(j),SrcWidth(Iperm(j)),Real(LeaderStks(1)+LeaderStks(4)+LeaderStks(6))/twp, &
               !   Imag(LeaderStks(2))/twp,Imag(LeaderStks(3))/twp,Imag(LeaderStks(5))/twp
            EndDo
            LeaderStks(1:6)=LeaderStks(1:6)/twp
            prin=WrFil   !  Print polarization observables
            If(prin) write(2,*) 'Track averages integrated Stokes [= Width x (Stokes/sample)]:'
            Call PolPCACathCon(LeaderStks, PolZen, PolAzi, PolMag, PoldOm, prin)
            prin=.false.   !  Do not print polarization observables
      EndIf
      !
      Xms=Xsq/TrackENr(i_track)
      Yms=Ysq/TrackENr(i_track)
      Zms=Zsq/TrackENr(i_track)
      If(WrFil) Write(2,"(A,i2,I5,A,3F8.2)") 'Track#',i_track,TrackENr(i_track),', RMS(N,E,H)[m]:', &
         sqrt(Xms)*1000., sqrt(Yms)*1000., sqrt(Zms)*1000.
      Xsq=0.
      Ysq=0.
      Zsq=0.
      jk=0
      X5=0.
      Y5=0.
      Z5=0.
      kk=0
      Do k=1,TrackENr(i_track)
         j=TrackE(k,i_track) ! j= rank-number of k-th source on track i_track
         If((LeaderPos(2,k,i_track)-RA(2,j))*(LeaderPos(2,k,i_track)-RA(2,j)) .gt. 25*Xms) cycle
         If((LeaderPos(3,k,i_track)-RA(3,j))*(LeaderPos(3,k,i_track)-RA(3,j)) .gt. 25*Yms) cycle
         If((LeaderPos(4,k,i_track)-RA(4,j))*(LeaderPos(4,k,i_track)-RA(4,j)) .gt. 25*Zms) cycle
         X5=X5+(LeaderPos(2,k,i_track)-RA(2,j))*(LeaderPos(2,k,i_track)-RA(2,j))
         Y5=Y5+(LeaderPos(3,k,i_track)-RA(3,j))*(LeaderPos(3,k,i_track)-RA(3,j))
         Z5=Z5+(LeaderPos(4,k,i_track)-RA(4,j))*(LeaderPos(4,k,i_track)-RA(4,j))
         kk=kk+1
         If((LeaderPos(2,k,i_track)-RA(2,j))*(LeaderPos(2,k,i_track)-RA(2,j)) .gt. 9*Xms) cycle
         If((LeaderPos(3,k,i_track)-RA(3,j))*(LeaderPos(3,k,i_track)-RA(3,j)) .gt. 9*Yms) cycle
         If((LeaderPos(4,k,i_track)-RA(4,j))*(LeaderPos(4,k,i_track)-RA(4,j)) .gt. 9*Zms) cycle
         Xsq=Xsq+(LeaderPos(2,k,i_track)-RA(2,j))*(LeaderPos(2,k,i_track)-RA(2,j))
         Ysq=Ysq+(LeaderPos(3,k,i_track)-RA(3,j))*(LeaderPos(3,k,i_track)-RA(3,j))
         Zsq=Zsq+(LeaderPos(4,k,i_track)-RA(4,j))*(LeaderPos(4,k,i_track)-RA(4,j))
         jk=jk+1
         !write(2,*) 'ConstructTracks:Xsq [m]', k,j, sqrt(Xsq)*1000., (LeaderPos(2,k,i_track)-RA(2,j))*1000., RA(1,j)
      EndDo
      If(WrFil) Write(2,"(A,i2,I5,A,3F8.2)") 'Track#',i_track,kk,', RMS(N,E,H)[m](excl 5 sigma):', &
         sqrt(X5/kk)*1000., sqrt(Y5/kk)*1000., sqrt(Z5/kk)*1000.
      If(WrFil) Write(2,"(A,i2,I5,A,3F8.2)") 'Track#',i_track,jk,', RMS(N,E,H)[m](excl 3 sigma):', &
         sqrt(Xsq/jk)*1000., sqrt(Ysq/jk)*1000., sqrt(Zsq/jk)*1000.
      If(WrFil) Then
         Close(unit=29)
         If(PolarAna) Close(unit=30)
         Write(2,*) 'ConstructTracks, File written:',TRIM(PlotFile)//trim(extension),' with ',TrackENr(i_track), ' data lines'
      EndIf
   enddo ! i=1,TrackNr
   If(WrFil) Flush(2)
    !
   Return
End Subroutine ConstructTracks
!===============================================
Subroutine BinTracks(dt_MTL, RA, SourcTotNr, PlotFile)
   ! Construct mean tracks from assigned source locations on return in  LeaderPos
   ! Calculate lateral deviations of source locations from mean track
   Use constants, only : dp
   IMPLICIT none
   Real*8, intent(inout) :: dt_MTL
   Real(dp), Intent(in) :: RA(4,*)
   Integer, intent(in) :: SourcTotNr
   Character(len=*), intent(in) :: PlotFile
   !Real*8 :: TrackPos(1:3,TrackLenMax)  !  TrackPos(1:3,i): position of the head of the i^th track
   !
   !Integer, parameter :: Nmax_MTL=500
   !Real*8 :: MeanTrackLoc(1:4,0:Nmax_MTL+1)   !, dt_MTL=0.2  ! [ms]
   Integer :: N_MTL, i_MTL, t_MTL, t_old, i_track,j, k, count
   Character*8 :: extension
   Real*8 :: dt,dist,t0
   Logical :: WrFil, BinLeaderPos=.true.
   !
   WrFil=.true.
   If( LEN_TRIM(PlotFile) .le. 1) WrFil=.false.
   count=0
   !i_LongTr=0
   do i_track=1,LongTrackNr
    !  If(TrackENr(i).lt. LongTrack_Min) cycle
    !  i_LongTr=i_LongTr+1
    !  if(i_LongTr.ge.10) exit
      !write(extension,"(A2,i1,A4)") '_s',nxx,'.dat' !,&
      If(WrFil) Then
         write(extension,"('-tr',i1)") i_track !,&
         OPEN(unit=27,FILE=TRIM(PlotFile)//trim(extension)//'bin.plt',FORM='FORMATTED',STATUS='unknown')
         write(27,"('!',F5.3,'Binned, t [ms]',T24,'N [km]',T39,'E',T53,'h',T73,'v_N',T86,'v_E',T99,'v_h',T110,'v[km/ms]', &
            T124,'Ave_t[ms]')")   dt_MTL
      EndIf
!1     Continue
      t_old=-99
      i_MTL=0  ! just counter for filled bins
      MeanTrackLoc(1:4,:)=0.
      !Call Flush(2)
      t0=RA(1,TrackE(1,i_track)) ! start time of this track
      Do k=1,TrackENr(i_track)  ! average location over bin with length dt_MTL
         j=TrackE(k,i_track) ! j= rank-number of k-th source on track i_track
         t_MTL=TOrder*(RA(1,j)-t0)/dt_MTL
         !write(2,*) i_old,t_MTL,i_track,j,MeanTrackLoc(1,1:t_MTL)
         !Call Flush(2)
         If(t_MTL.gt.t_old) then
            i_MTL=i_MTL+1
            !If(i_old.gt.0) MeanTrackLoc(1:4,i_old)=MeanTrackLoc(1:4,i_old)/N_MTL
            if(i_MTL.gt.Nmax_MTL) Then
               i_MTL=i_MTL-1
               exit
            Endif
            If(BinLeaderPos) Then
               MeanTrackLoc(1:4,i_MTL)=LeaderPos(1:4,k,i_track)
            Else
               MeanTrackLoc(1:4,i_MTL)=RA(1:4,j)
            EndIf
            t_old=t_MTL
            N_MTL=1
         Else     !  LeaderPos(1:4,k,i_track)
            If(BinLeaderPos) Then
               MeanTrackLoc(1:4,i_MTL)=(N_MTL*MeanTrackLoc(1:4,i_MTL)+LeaderPos(1:4,k,i_track))/(N_MTL+1)  ! running average
            Else
               MeanTrackLoc(1:4,i_MTL)=(N_MTL*MeanTrackLoc(1:4,i_MTL)+RA(1:4,j))/(N_MTL+1)  ! running average
            EndIf
            !write(2,*) '!BinTracks, N_MTL',N_MTL,i_MTL, t_MTL, MeanTrackLoc(1:4,i_MTL), RA(1:4,j)
            N_MTL=N_MTL+1
         Endif
            !write(2,*) '!BinTracks, mean',i_MTL,  MeanTrackLoc(1:4,i_MTL)
            !write(2,*) '!BinTracks, src ',j, RA(1:4,j)
            !write(2,*) '!BinTracks, Lead',k, LeaderPos(1:4,k,i_track)
      Enddo
      !If((i_track.eq.1) .and. (i_MTL.lt.3) .and. (count.lt.5)) Then  ! refine time-binning
      !   Write(2,*) 'Refine binning dt_MTL=',dt_MTL,'[ms] for the first long track'
      !   dt_MTL=dt_MTL/2.
      !   count=count+1
      !   goto 1
      !ElseIf((i_track.eq.1) .and. (i_MTL.lt.3)) Then
      !   Write(2,*) 'Too few bins at dt_MTL=',dt_MTL,'[ms] for the first long track'
      !   dt_MTL=-dt_MTL
      !   If(WrFil) close(unit=27)
      !   return
      !EndIf
      !write(2,*) MeanTrackLoc(1,1:t_MTL)
      !Call Flush(2)
      !i_old=0
      If(BinLeaderPos) Then
         MeanTrackLoc(1:4,0)=LeaderPos(1:4,1,i_track) ! add begin point
         MeanTrackLoc(1:4,i_MTL+1)=LeaderPos(1:4,TrackENr(i_track),i_track)  ! add end point
      Else
         MeanTrackLoc(1:4,0)=RA(1:4,TrackE(1,i_track)) ! add begin point
         MeanTrackLoc(1:4,i_MTL+1)=RA(1:4,TrackE(TrackENr(i_track),i_track))  ! add end point
      EndIf
      ! to capture the case in which the bin has only a single source
      If(MeanTrackLoc(1,0).eq.MeanTrackLoc(1,1)) MeanTrackLoc(1,0)=MeanTrackLoc(1,0)-torder*1.e-6
      If(MeanTrackLoc(1,i_MTL+1).eq.MeanTrackLoc(1,i_MTL)) MeanTrackLoc(1,i_MTL+1)=MeanTrackLoc(1,i_MTL+1)+torder*1.e-6
      !
      write(2,"(A,I2,A,I5,A,I5,A,2F11.4 )", ADVANCE='NO') 'long track',i_track,' has ',i_MTL+1,' bins &', &
            TrackENr(i_track),' sources, t-span=', MeanTrackLoc(1,i_MTL+1), MeanTrackLoc(1,0)
      If(WrFil) Then
         Do k=1,i_MTL+1
         !If(MeanTrackLoc(1,k).gt. 0.) then
            !If(t_old.gt.0) then
               dt=TOrder*(MeanTrackLoc(1,k)-MeanTrackLoc(1,k-1))
               dist=sqrt(SUM((MeanTrackLoc(2:4,k)-MeanTrackLoc(2:4,k-1))**2))
               write(27,"(I4,1x,4(1x,g14.8),3x,3(1x,g12.4),2x,g10.4,2x,g13.7)") k, &
                  MeanTrackLoc(1:4,k),(MeanTrackLoc(2:4,k)-MeanTrackLoc(2:4,k-1))/dt, dist/dt, &
                  (MeanTrackLoc(1,k)+MeanTrackLoc(1,k-1))/2.
            !Endif
            !t_old=k
         !Endif
         Enddo
         close(unit=27)
         !Write(2,*) 'BinTracks; File:',TRIM(PlotFile)//trim(extension)//'bin.plt',' with ',i_MTL, ' data lines'
         !if(i_LongTr.eq.1) Then  ! write track for the first, may be used for interferometric tracing
         OPEN(unit=27,FILE=TRIM(PlotFile)//trim(extension)//'.trc',FORM='FORMATTED',STATUS='unknown')
         ! add earlier and later time-points
         Do k=0,i_MTL+1
            If(TOrder.gt.0) Then  ! order in increasing time in tNEh notation
               write(27,"(4(1x,g14.8),3x,3(1x,g12.4),2x,g10.4,2x,g13.7)") MeanTrackLoc(1,k), &
                  MeanTrackLoc(2:4,k)
            Else
               write(27,"(4(1x,g14.8),3x,3(1x,g12.4),2x,g10.4,2x,g13.7)") MeanTrackLoc(1,i_MTL-k+1), &
                  MeanTrackLoc(2:4,i_MTL-k+1)
            EndIf
         Enddo
         close(unit=27)
         !Write(2,*) 'BinTracks; File:',TRIM(PlotFile)//trim(extension)//'.trc',' with ',i_MTL, ' data lines'
         write(2,"(A)") ', file:"'//TRIM(PlotFile)//trim(extension)//'.trc"'
      Else
         Write(2,*) ' '
      EndIf
      If(i_track.le.PreDefTrackNr_Max) Then
         count=ceiling((i_MTL+2.)/NrPreDefTrackPoints_Max) ! thinning of the number of stored points if needed.
         Do k=1,(i_MTL+2)/count
            PreDefTrack(0:3,k,i_track)=MeanTrackLoc(1:4,(k-1)*count)
         EndDo
         tNrS_max(i_track)=(i_MTL+2)/count
         PreDefTrackNr=i_track
         !write(2,*) '!BinTracks:', i_track, tNrS_max(i_track), count
      EndIf
   enddo    ! do i_track=1,LongTrackNr
   flush(2)
    !
   Return
End Subroutine BinTracks
!===============================================
Subroutine AnalyzeBurst(RA, SrcI20_r, i_track, SourcTotNr, PlotFile)
   ! Make a histogram of the source times in a track where each pulse is smeared with a gaussian
   ! with half width of t_resol, where this resolution changes. The histogram is stored in TBurst_trace(T)
   ! Then check how often >3.5 (N1) or >2.5 (N2) sources are within the t_resol
   Use constants, only : dp
   !Use TrackConstruct, only : TOrder, LongTrack_Min, TrackE, TrackENr
   use FFT, only : RFTransform_su, DAssignFFT, RFTransform_CF
   IMPLICIT none
   Real(dp), Intent(in) :: RA(4,*)
   Integer, intent(in) :: i_track, SourcTotNr !, Label(4,*)  !  SrcI20_r(Label(2,j)*Aweight+1.)  ! Include intensity in weight factor
   real, intent(in) :: SrcI20_r(*)  !  SrcI20_r = (Label(2,j)*Aweight+1.)  ! Include intensity in weight factor
    Character(len=*), intent(in) :: PlotFile
   integer, parameter :: TB_max=131072, N_nu=TB_max/2  ! 65536 ! 65536=2^16 ; 32768=2^15 ! 2048=2^11 ! 262144=2^18 ! 131072=2^17
   real*8 :: t_resol,T_max, T_min, TimeDur, A, B, Norm
   Real*8 :: TBurst_trace(0:TB_max), d_nu, F_Th, nu, BinSize, ResScalFact
   Real*8, allocatable :: TBurst_trace1(:)
   real*8 :: dt1, A1, RT1, d1
   Complex(dp) :: Cnu(0:N_nu)
   integer :: j, k,N_k,NTSampl, T_C, T, T1, T2, N1, N2, NM2, NM3, tr, iT1
   Character*8 :: extension
   !
   !write(2,*) TOrder,RA(1,TrackE(1,i)),TrackE(1,i),RA(1,TrackE(TrackENr(i),i)),TrackE(TrackENr(i),i)
   extension=''
   ResScalFact=5.
   If(TOrder.gt.0) then
      T_min=RA(1,TrackE(1,i_track))                 ! time of first event on track i_track
      T_max=RA(1,TrackE(TrackENr(i_track),i_track))       ! time of last event on track i_track
   Else
      T_max=RA(1,TrackE(1,i_track))                 ! time of first event on track i_track
      T_min=RA(1,TrackE(TrackENr(i_track),i_track))       ! time of last event on track i_track
   EndIf
   TimeDur= (T_max - T_min)
   t_resol= SrcDensTimeResol  ! mili second
   If(t_resol .gt. TimeDur) t_resol=TimeDur
   !write(2,*) 'AnalyzeBurst: t_resol ', t_resol, T_min, T_max
   NTSampl=0
   !
   Do tr=1,5
      t_resol=t_resol/ResScalFact
      NTSampl=int(TimeDur/t_resol)
      if(NTSampl .gt. TB_max) Then
         NTSampl=TB_max
      EndIf
      !write(2,*) '!AnalyzeBurst, tryal', tr, t_resol, ResScalFact, NTSampl, TB_max
      !Flush(unit=2)
      TBurst_trace=0.
      Norm=0.
      Do k=1,TrackENr(i_track) ! loop over all events in track i_track
          j=TrackE(k,i_track)   ! get event number of k-th track member
          T_C=Int((RA(1,j)-T_min)/t_resol)  ! central time for this averaging period
          norm=norm + (SrcI20_r(j)*Aweight+1.) ! Use intensity weighting
          T1=T_C-8
          if(T1.lt.0) T1=0
          T2=T_C+8
          if(T2.gt.NTSampl) T2=NTSampl
          If(T1.ge.T2) exit
          Do T=T1,T2 ! update the +/- 8 time bins around the central
              TBurst_trace(T)=TBurst_trace(T)+ exp(-(T-(RA(1,j)-T_min)/t_resol)**2)*(SrcI20_r(j)*Aweight+1.)
          Enddo
      enddo
      TBurst_trace(:)=TBurst_trace(:)*TrackENr(i_track)/(norm)  !  /(t_resol*norm)
      A=MaxVal(TBurst_trace(:))
      If(tr.eq.1) Then
         dt1=t_resol
         A1=A
         TBurst_trace(:)= TBurst_trace(:)/A
         allocate( TBurst_trace1(0:NTSampl+2) )
         TBurst_trace1(0:NTSampl+2)=TBurst_trace(0:NTSampl+2)
      EndIf
      ! B=MinVal(TBurst_trace(:))
      N1=COUNT(TBurst_trace .gt. 3.5)
      N2=COUNT(TBurst_trace .gt. 2.5)
      NM2=COUNT(TBurst_trace .gt. A/2.)
      NM3=COUNT(TBurst_trace .gt. A/3.)
      !
      write(extension,"(i2.2,A4)") tr,'.plt' !,& SourceTimeDistribution (STD)
      OPEN(unit=27,FILE=TRIM(PlotFile)//'_STD-'//trim(extension),FORM='FORMATTED',STATUS='unknown')
      !Write(2,*) 'AnalyzeBurst; File-time:',TRIM(PlotFile)//'_STD-'//trim(extension)
      write(27,*) t_resol*1000., A1, A
      write(27,"('! ', T8,'time[ms]',T33,'PulseDensity',T49,'resol[ms]=',F9.6)") t_resol
      If(NTSampl.le.1) Then
         NTSampl=1
         TBurst_trace(1)=0.
      EndIf
      Do T=0,NTSampl
         RT1=T*t_resol/dt1
         it1=int(RT1)
         d1=RT1-iT1
         norm=((1.-d1)*TBurst_trace1(it1) + d1*TBurst_trace1(it1+1))*A1
         write(27,*) T_min+T*t_resol, TBurst_trace(T), TBurst_trace(T)/norm
         !TBurst_trace(T)=TBurst_trace(T)/norm
      enddo
      Close(unit=27)
      Write(2,"(A,i2,A,f7.4,A,F7.1,A,i5,A,i5,A,3I6,2A)") 'track #=',i_track,', sample=',t_resol,'[ms], maximum=',A, &
          ', > 3.5:',N1,', > 2.5:',N2,', #samples=',NTSampl,NM2,NM3,'; File:',TRIM(PlotFile)//'_STD-'//trim(extension)
      Flush(unit=2)
   enddo  ! tr
   deallocate( TBurst_trace1)
   !
   Call RFTransform_su(NTSampl+1)          !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
   !
   Call RFTransform_CF(TBurst_trace,Cnu)
   OPEN(unit=27,FILE=TRIM(PlotFile)//'_STD-nu.plt',FORM='FORMATTED',STATUS='unknown')
   write(27,"('! ',T6,'freq[1/ms]',T31,'Ampl',T57,'Not rebinned')")
   d_nu=2./(t_resol*(NTSampl+1))
   F_Th=d_nu/2
   N_k=0
   A=0.
   B=0.
   BinSize=d_nu/128
   BinSize=BinSize/128
   !write(2,*) 'AnalyzeBurst: frequency ', d_nu, d_nu*TB_max/2
   !   Flush(unit=2)
   Do T=0,(NTSampl+1)/2
      nu=T*d_nu
      If(nu.gt.F_th) then
         write(27,*) B/N_k,A/N_k, nu, BinSize, N_k
         F_th=1.05*nu ! to re-bin results
         N_k=1
         A=ABS(Cnu(T))
         B=nu
      Else
         A=A+ABS(Cnu(T))
         B=B+nu
         N_k=N_k+1
      Endif
      !write(27,*) T*d_nu,ABS(Cnu(T))
   enddo
   Close(unit=27)
   !Write(2,*) 'AnalyzeBurst; File-frequency:',TRIM(PlotFile)//'_STD-nu.plt',' with <',(NTSampl+1)/2, ' data lines'
   Call DAssignFFT()         !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
   !
!    enddo ! i, track number
end Subroutine AnalyzeBurst
!===================================================================
Subroutine ReadPreDefTrFile(PreDefTrackFile)
   !Use TrackConstruct, only : PreDefTrack, tNrS_max, PreDefTrackNr, PreDefTrackNr_Max, NrPreDefTrackPoints_Max, tNrS
   ! Somewhat different from the track read in "PredefTrack.f90" most unfortunately
   IMPLICIT none
   Character(len=100), Intent(IN) :: PreDefTrackFile
   Integer :: nxx, i_track, i_t, lab,i,len, indx,kmUnits, NtrcFiles
   Real(dp) :: t_ms, NEh(1:3)
   Character(len=5) :: Extension
   character(len=80) :: line
   Logical :: ENh
   !
   PreDefTrackNr=0
   tNrS(1:PreDefTrackNr_Max)=1  ! needed in GetPreDefTrPos
   tNrS_max(1:PreDefTrackNr_Max)=0
   !!
   i_track=1
   Len=LEN_TRIM(PreDefTrackFile)
   Extension=''
   ENh=.false.
   kmUnits=1
   nxx=1
   If(Len.gt.4) then
      if((PreDefTrackFile(Len-3:Len) .eq. '.dat')) Then  ! use a plot file
         ENh=.true.
         kmUnits=1
!         OPEN(UNIT=22,STATUS='old',ACTION='Read',FILE=trim(PreDefTrackFile),IOSTAT=nxx)
!         read(22,*,iostat=nxx) t_ms
!         read(22,*,iostat=nxx) t_ms
         NtrcFiles=1
      Elseif((PreDefTrackFile(Len-3:Len) .eq. '.trc')) Then ! Use a special track file
!         OPEN(UNIT=22,STATUS='old',ACTION='Read',FILE=trim(PreDefTrackFile),IOSTAT=nxx)
         NtrcFiles=1
      Elseif((PreDefTrackFile(Len-3:Len) .eq. '.plt')) Then ! Use a more modern plot file
!         OPEN(UNIT=22,STATUS='old',ACTION='Read',FILE=trim(PreDefTrackFile),IOSTAT=nxx)
         NtrcFiles=1
      Else
         NtrcFiles=9
      EndIf
   Else
      NtrcFiles=9
   EndIf
   Do i_track=1,NtrcFiles
      If(i_track.gt.PreDefTrackNr_Max) exit
      If(NtrcFiles.gt.1) Then
         write(Extension,"(i1,A4)") i_track,'.trc' !,&
      EndIf
      OPEN(UNIT=22,STATUS='old',ACTION='Read',FILE=trim(PreDefTrackFile)//trim(extension),IOSTAT=nxx)
      If(nxx .ne. 0) then
         write(2,*) 'non existing predefined track file:',trim(PreDefTrackFile)//trim(extension)
         exit
      Endif
      If(ENh) then
         read(22,*,iostat=nxx) t_ms
         read(22,*,iostat=nxx) t_ms
      EndIf
      !write(2,*) '!ReadPreDefTr:',trim(PreDefTrackFile)//trim(extension)
      i_t=0
      Do i=1,NrPreDefTrackPoints_Max
         read(22,"(A80)",iostat=nxx) line
         If(nxx.ne.0) exit
         if(line(1:1).eq.'!') cycle
         i_t=i_t+1
         !write(2,*) '!PreDefTrack:',i_t,i,ENh, TRIM(line)
      If(ENh) Then
         read(line,*,iostat=nxx) indx, t_ms, NEh(:)
         PreDefTrack(0, i_t, i_track)=t_ms
         PreDefTrack(1, i_t, i_track)=NEh(2)*kmUnits
         PreDefTrack(2, i_t, i_track)=NEh(1)*kmUnits
         PreDefTrack(3, i_t, i_track)=NEh(3)*kmUnits
      Else
         read(line,*,iostat=nxx) t_ms, NEh(:)
         Call Convert2m(NEh(:))
         PreDefTrack(0, i_t, i_track)=t_ms
         PreDefTrack(1:3, i_t, i_track)=NEh(1:3)*kmUnits/1000.
      EndIf
         !read(line,*,iostat=nxx) lab, PreDefTrack(0:3, i_t, i_track)
         !write(2,*) PreDefTrack(0:3, i_t, i_track), i_t, i_track
         If(nxx.ne.0) Then
            i_t=i_t-1
            exit
         EndIf
      Enddo
      Close(UNIT=22)
      write(2,*) '!ReadPreDefTr:',trim(PreDefTrackFile)//trim(extension), i_t
      If(TOrder*PreDefTrack(0, 1, i_track) .gt. TOrder*PreDefTrack(0, i_t, i_track)) Then  ! reorder track
         Do i=1,i_t/2
            t_ms=PreDefTrack(0, i, i_track)
            NEh(1:3)=PreDefTrack(1:3, i, i_track)
            indx=i_t-i+1
            PreDefTrack(0, i, i_track)=PreDefTrack(0, indx, i_track)
            PreDefTrack(0, indx, i_track)=t_ms
            PreDefTrack(1:3, i, i_track)=PreDefTrack(1:3, indx, i_track)
            PreDefTrack(1:3, indx, i_track)=NEh(1:3)
         EndDo
      EndIf
      tNrS_max(i_track)=i_t
      PreDefTrackNr=i_track
   Enddo
   !
   Return
End Subroutine ReadPreDefTrFile

!=========================================
Subroutine GetPreDefTrPos(t_source,TrackPos)
   !Use TrackConstruct, only : TOrder, PreDefTrack, tNrS_max, PreDefTrackNr, PreDefTrackNr_Max,tNrS
   IMPLICIT none
   Real*8,intent(IN) :: t_source
   Real*8,intent(INOUT) :: TrackPos(1:3,*)
   !
   Integer :: tNr, i_Pre
   Real*8 ::DtP, DtM, Test(1:10)
   !
   !If(TOrder) less than 0, use reverse t-order
   If(PreDefTrackNr .lt. 1 ) Return
   !test(:)=0.
   !write(2,*) 't_source',t_source,PreDefTrackNr
   Do i_Pre=1,PreDefTrackNr
      !write(2,*) 'tNrS_max(i_Pre), tNrS(i_Pre)',i_pre,tNrS_max(i_Pre), tNrS(i_Pre)
   1  Continue
      tNr=tNrS(i_Pre)  ! Index of last used point on this track
      If(tNr .gt. tNrS_max(i_Pre)) cycle ! Do not update position of this track
      DtM= TOrder*(t_source - PreDefTrack(0,tNr,i_Pre))
      !test(i_Pre)=DtM
      !write(2,*) 'DtM:',DtM,tNr,t_source, PreDefTrack(0,tNr,i_Pre)
      If(DtM .lt. -TimeWin/2.) then ! track not yet near this position in time
!      If(DtM .lt. 0) then ! track not yet near this position in time
         !TrackPos(1:3,i_Pre)=-99.
         cycle
      Endif
      If(tNr .eq. tNrS_max(i_Pre)) Then
         If(DtM .gt. 0.) cycle ! track past this position in time
         ! do not update trackposition
         !TrackPos(1:3,i_Pre)= PreDefTrack(1:3,tNr,i_Pre)
      Else
         DtP=TOrder*(PreDefTrack(0,tNr+1,i_Pre)- t_source)
         !write(2,*) 'tNr',tNr,DtM,DtP
         If(DtP .lt. 0 ) then
            tNrS(i_Pre)=tNrS(i_Pre)+1
            goto 1
         Endif
         !IF(i_Pre.eq.5) write(2,*) '!GetPreDefTrPos-a:', tNr,PreDefTrack(1:3,tNr,i_Pre),PreDefTrack(1:3,tNr+1,i_Pre)
         If(DtM.le.0.) Then
            TrackPos(1:3,i_Pre)= PreDefTrack(1:3,tNr,i_Pre)
         Else
            TrackPos(1:3,i_Pre)= &
               (PreDefTrack(1:3,tNr,i_Pre)*DtP + PreDefTrack(1:3,tNr+1,i_Pre)*DtM)/(DtM+DtP) ! assume linear motion between earlier and later positions
         EndIf
      EndIf
      !IF(i_Pre.eq.5) write(2,*) '!GetPreDefTrPos:', tNr,t_source, DtP, DtM, tNrS_max(i_Pre), TrackPos(1:3,i_Pre)
   EndDo
   !write(2,"(A,I2,F11.6,2x,10F9.4)") '!GetPreDefTrPos, PreDefTrackNr', PreDefTrackNr,t_source, &
   !      test(1:PreDefTrackNr)
   Return
End Subroutine GetPreDefTrPos
End Module TrackConstruct
