
Subroutine SetMyColor(Cscale)
   Use constants, only : dp
   Implicit none
   Real(dp), intent(in) :: Cscale
   Real(dp) :: Red,Green,Blue, Cs
   Cs=0.9+Cscale*0.9
   Red = 0.5+0.5*cos(2*3.14*Cs)
   Green = 0.5+0.5*cos(2*3.14*(Cs+0.25))
   Blue = 0.5+0.5*cos(2*3.14*(Cs+0.5))
   CALL SETRGB (Red,Green,Blue)
End Subroutine SetMyColor

Subroutine SetDiscrColorPastel(Iscale)
   Use constants, only : dp
   Implicit none
   Integer, intent(in) :: Iscale
   Real(dp) :: xR,xG,xB
   !Character(len=10) :: CNAME !  'RED', 'GREEN', 'BLUE', 'CYAN', 'YELLOW', 'ORANGE', 'MAGENTA', 'WHITE', 'GRAY' and 'HALF'. !CALL COLOR ('GREEN')
   select case (Iscale)
   case (1)
      xR=1. ; xG=0.5 ; xB=1. ! 1  ! pink
   case (2)
      xR=1. ; xG=0. ; xB=0.5 ! 2
   case (3)
      xR=1. ; xG=0.5 ; xB=0.5 ! 3
   case (4)
      xR=1. ; xG=0.9 ; xB=0.5  ! 4! pure yellow (=-blue) or pure blue is poorly visible
   case (5)
      xR=0.8 ; xG=1. ; xB=0.5 ! 5
   case (6)
      xR=0.5 ; xG=1. ; xB=0.3 ! 6  ! yellow-green
   case (7)
      xR=0.6 ; xG=0.4 ; xB=1. ! 7
   case (8)
      xR=0.6 ; xG=0.4 ; xB=0.3 ! 8 brown
      ! dark purple rgb(80, 44, 115) https://www.rapidtables.com/convert/color/hex-to-rgb.html?hex=502c73
   case (9)
      xR=0.5 ; xG=0. ; xB=1. ! 9 Purple-blue
   case default
      !CALL COLOR ('HALF')
      xR=0.5 ; xG=0.5 ; xB=0.5 ! Grey
   end select
   CALL SETRGB (XR, XG, XB)
   !  CALL SETCLR(I*25)
   Return
End Subroutine SetDiscrColorPastel

Subroutine SetMyTicks(Xmin,Xmax,Xlow,Xstep,Xhi,Ndec)
   Use constants, only : dp
   Implicit none
   Real(dp), intent(in) :: Xmin,Xmax
   Real(dp), intent(out) :: Xlow,Xstep,Xhi
   Integer, intent(out) :: Ndec
   Real(dp) :: Range, fact
   Integer :: Nticks,i, Istep
   Range=Xmax-Xmin
   Nticks=3
   If(Range.lt.0.) Then
      write(2,*) '!SetMyTicks: Error, values in wrong order:',Range,Xmax,Xlow
      Xlow=Xmin
      Xhi=Xmax
      Xstep=range
      Ndec=7
      return
   EndIf
   Fact=1.d0
   If(nint(Range/Nticks) .eq.0) Then
      Do i=1,6
         Fact=Fact*10.d0
         Istep=nint(Fact*Range/Nticks)
         If(Istep .eq.0) cycle ! try smaller scale
         exit
      EndDo
      Ndec=i
   Else
      Do i=1,5
         Fact=Fact/10.d0
         Istep=nint(Fact*Range/Nticks)
         If(Istep .gt.0) cycle ! try larger scale
         exit
      EndDo
      Fact=Fact*10.d0
      Istep=nint(Fact*Range/Nticks)
      Ndec=0
   EndIf
   If(Istep.gt.5) Istep=5
   If(Istep.eq.4) Istep=5
   If(Istep.eq.3) Istep=2
   Xstep=Istep/fact
!   Xlow=(FLOOR(Fact*Xmin))/Fact
!   Nticks=CEILING(Xmax-Xlow)/Xstep
   Xlow=(CEILING(Fact*Xmin))/Fact
   Nticks=1+FLOOR((Xmax-Xlow)/Xstep)
   XHi=Xlow + Nticks*Xstep
   !Nticks=Nticks+1
   !write(2,*) '!SetMyTicks:',Xmin,Xmax,Xlow,Xstep,Xhi,Ndec,Nticks, IStep
   !write(2,*) '!SetMyTicks2:',Range,Fact
   Return
End Subroutine SetMyTicks

Subroutine FindPane(Nx, Ny1, Pan, X, Y)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : NyDraw, Panes, N_panes, AxisLength !, tNEhBB,
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: Nx, Ny1
   Integer, Intent(out) :: Pan
   Real(dp), intent(out) :: X, Y
   Integer :: i, Ny
   Real(dp) :: PltScale
   !
   pan=0
   NY=NyDraw-Ny1
   Do i=1,N_panes
      If((NX.gt.Panes(2,i)) .and. (NX.lt.(Panes(2,i)+AxisLength))) Then
         If((NY.gt.Panes(4,i)) .and. (NY.lt.(Panes(4,i)+AxisLength))) Then
            pan=i
            exit
         EndIf
      EndIf
   EndDo
   If(Pan.eq.0) Then
      Write(2,*) 'Error ***: Starting cursor not in a window pane!!'
      CALL SELWIN(1)
      CALL HEIGHT(60)
      write(2,*) 'not in graph', NX, NyDraw-NY
      flush(2)
      CALL MESSAG ('not in graph', NX, NyDraw-NY)
      CALL HEIGHT(30)
      CALL HEIGHT(60)
   Else
      Call GetCoordn(Nx, Ny1, Pan, X, Y)
   EndIf
   Return
End Subroutine FindPane


Subroutine GetCoordn(Nx, Ny1, Pan, X, Y)
   Use constants, only : dp
   USE DISLIN
   USE DS_Screens, only : NyDraw, Panes, AxisLength, tNEhBB
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: Nx, Ny1
   Integer, Intent(In) :: Pan
   Real(dp), intent(out) :: X, Y
   Integer :: i, Ny
   Real(dp) :: PltScale
   !
   NY=NyDraw-Ny1
   PltScale=( tNEhBB(2,Panes(1,Pan)) - tNEhBB(1,Panes(1,Pan)) )/AxisLength
   X=tNEhBB(1,Panes(1,Pan)) + PltScale*( Nx-Panes(2,Pan) )
   PltScale=( tNEhBB(2,Panes(3,Pan)) - tNEhBB(1,Panes(3,Pan)) )/AxisLength
   Y=tNEhBB(1,Panes(3,Pan)) + PltScale*( Ny-Panes(4,Pan) )
   Return
End Subroutine GetCoordn

SUBROUTINE MySelect (ID)  ! testing different dislin options
! Obsolete
      USE DISLIN
      USE DS_Screens
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: ID
      INTEGER :: NX, NY, IKEY
      Integer, parameter :: NMAX=20
      INTEGER :: NXRAY(NMAX), NYRAY(NMAX), N, IRET
      Integer :: NX1, NY1, NX2, NY2
      nx=0
      ny=0
      ikey=0
      write(2,*) 'entering MySelect',NX, NY, IKEY
      CALL SETXID(ID_DRAW,'WIDGET') ! sets the active draw window
      CALL DISINI()
      CALL CSRPOS (NX, NY, IKEY) ! waits until key is pressed, and then proceeds
      write(2,*) 'after crpos',NX, NY, IKEY	
      CALL CSRPTS (NXRAY, NYRAY, NMAX, N, IRET)
      write(2,*) 'after CSRPTS',N,ikey,';',NXRAY(1:N),';', NyRAY(1:N)
      CALL CSRPOL (NXRAY, NYRAY, NMAX, N, IRET) ! starts with left, stops with right, draws segmented straght line between left clicks
      write(2,*) 'after CSRPol',N,ikey,';',NXRAY(1:N),';', NyRAY(1:N)
      CALL CSRREC (NX1, NY1, NX2, NY2)    ! starts with left mouse, stops when left is released, draws square box
      write(2,*) 'after CSRRec',NX1, NY1, NX2, NY2
      CALL DISFIN()
      flush(2)
   Return
End SUBROUTINE MySelect

Subroutine Activate(ID,OnOff)
   USE DISLIN
   USE DS_Screens, only :  ID_BUT_Zoom, ID_BUT_Tracks, ID_BUT_RePlt, ID_BUT_Delete, ID_Save, ID_Restore, Id_Okay
   IMPLICIT NONE
   INTEGER, INTENT (IN) :: ID
   Logical, INTENT (IN) :: OnOff
   Character(len=8) :: CMND
   If(OnOff) Then
      CMND='ACTIVE'
   Else
      CMND='INACTIVE'
   EndIf
   If(ID.ne.ID_BUT_Zoom)   CALL SWGATT (ID_BUT_Zoom, CMND, 'STATUS')
   If(ID.ne.ID_BUT_Tracks) CALL SWGATT (ID_BUT_Tracks, CMND, 'STATUS')
   If(ID.ne.ID_BUT_RePlt)  CALL SWGATT (ID_BUT_RePlt, CMND, 'STATUS')
   If(ID.ne.ID_BUT_Delete) CALL SWGATT (ID_BUT_Delete, CMND, 'STATUS')
   If(ID.ne.ID_Save)       CALL SWGATT (ID_Save, CMND, 'STATUS')
   If(ID.ne.ID_Restore)    CALL SWGATT (ID_Restore, CMND, 'STATUS')
   If(ID.ne.Id_Okay)       CALL SWGATT (Id_Okay, CMND, 'STATUS')
   Return
End Subroutine Activate
