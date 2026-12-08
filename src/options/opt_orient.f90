MODULE ORIENT
!
!**********************************************************************************
!*  ORIENT                                                                        *
!**********************************************************************************
!* This module performs a base transformation of an atomic system,                *
!* provided the system is oriented in a starting base Hstart, and the             *
!* user wants it to be oriented in the base Hend.                                 *
!**********************************************************************************
!* (C) July 2010 - Pierre Hirel                                                   *
!*     Université de Lille, Sciences et Technologies                              *
!*     UMR CNRS 8207, UMET - C6, F-59655 Villeneuve D'Ascq, France                *
!*     pierre.hirel@univ-lille.fr                                                 *
!* Last modification: P. Hirel - 08 Dec. 2026                                     *
!**********************************************************************************
!* This program is free software: you can redistribute it and/or modify           *
!* it under the terms of the GNU General Public License as published by           *
!* the Free Software Foundation, either version 3 of the License, or              *
!* (at your option) any later version.                                            *
!*                                                                                *
!* This program is distributed in the hope that it will be useful,                *
!* but WITHOUT ANY WARRANTY; without even the implied warranty of                 *
!* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                  *
!* GNU General Public License for more details.                                   *
!*                                                                                *
!* You should have received a copy of the GNU General Public License              *
!* along with this program.  If not, see <http://www.gnu.org/licenses/>.          *
!**********************************************************************************
!
USE comv
USE constants
USE crystallography
USE elasticity
USE math
USE messages
USE files
USE resize
USE subroutines
!
!
CONTAINS
!
!
SUBROUTINE ORIENT_XYZ(H,P,S,AUXNAMES,AUX,ORIENT,orient_Miller,SELECT,C_tensor)
!
!
IMPLICIT NONE
CHARACTER(LEN=32),DIMENSION(3),INTENT(IN):: orient_Miller !new Miller indices
CHARACTER(LEN=128):: msg
CHARACTER(LEN=128),DIMENSION(:),ALLOCATABLE,INTENT(IN):: AUXNAMES !names of auxiliary properties
LOGICAL:: cubic, hcp
LOGICAL:: doaux, doshells !update auxiliary properties? shells positions?
LOGICAL:: new             !is this a new atom?
LOGICAL,DIMENSION(:),ALLOCATABLE,INTENT(IN):: SELECT  !mask for atom list
INTEGER:: i, j, k, l, lminmax, m
INTEGER:: fx, fy, fz, vx, vy, vz
INTEGER:: NP
REAL(dp):: Halpha, Hbeta, Hgamma !angles of final cell vectors
REAL(dp):: H1, H2, H3            !norms  of final cell vectors
REAL(dp):: u, v, w
REAL(dp),DIMENSION(1,4):: tempP
REAL(dp),DIMENSION(3,3),INTENT(INOUT):: H      !Base vectors of the supercell
REAL(dp),DIMENSION(3,3),INTENT(INOUT):: ORIENT !crystallographic orientation
REAL(dp),DIMENSION(3,3):: newORIENT !newcrystallographic orientation
REAL(dp),DIMENSION(3,3):: G           !inverse of initial H
REAL(dp),DIMENSION(3,3):: rot_matrix  !rotation matrix
REAL(dp),DIMENSION(3,3):: uv          !vectors of new cell
REAL(dp),DIMENSION(9,9):: C_tensor  !elastic tensor
REAL(dp),DIMENSION(:,:),ALLOCATABLE:: Q, T, AUXt  !temporary atom pos., shell pos., aux. prop.
REAL(dp),DIMENSION(:,:),ALLOCATABLE,INTENT(INOUT):: P, S  !atom positions
REAL(dp),DIMENSION(:,:),ALLOCATABLE,INTENT(INOUT):: AUX   !auxiliary properties
!
!
!Initialize variables
cubic=.FALSE.
hcp=.FALSE.
doaux=.FALSE.
doshells=.FALSE.
i=0
NP=0
fx=0
fy=0
fz=0
vx=0
vy=0
vz=0
G(:,:) = 0.d0
uv(:,:) = 0.d0
rot_matrix(:,:) = Id_Matrix(:,:)
!
msg = 'Entering ORIENT_XYZ'
CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
!
CALL ATOMSK_MSG(2071,(/orient_Miller(1),orient_Miller(2),orient_Miller(3)/),(/0.d0/))
!
!
!
100 CONTINUE
!Convert Miller indices (strings) into proper real matrix newORIENT
!First, assume regular [hkl] Miller notation
!If it does not work, assume hexagonal [hkil] notation
!If it still doesn't work, abort everything and quit
cubic = .FALSE.
hcp = .FALSE.
DO i=1,3
  CALL INDEX_MILLER(orient_Miller(i),newORIENT(i,:),j)
  IF(j>0) THEN
    !Failed to read [hkl]: try to read [hkil] indices
    CALL INDEX_MILLER_HCP(orient_Miller(i),newORIENT(i,:),j)
    IF( j>0 ) THEN
      IF( j==2 ) THEN
        !The error was because i is not equal to -h-k
        nerr=nerr+1
        CALL ATOMSK_MSG(815,(/orient_Miller(i)/),(/0.d0/))
        GOTO 1000
      ELSE
        !Other error, unable to convert this string into a proper vector
        CALL ATOMSK_MSG(817,(/TRIM(orient_Miller(i))/),(/0.d0/))
        GOTO 1000
      ENDIF
    ELSE
      !Succeeded reading [hkil]
      hcp = .TRUE.
    ENDIF
  ELSE
    !Succeeded reading [hkl]
    cubic = .TRUE.
  ENDIF
ENDDO  !loop on i
IF( hcp .AND. cubic ) THEN
  !Error: user mixed [hkl] and [hkil] notations
  CALL ATOMSK_MSG(820,(/""/),(/0.d0/))
  nerr=nerr+1
  GOTO 1000
ENDIF
IF(hcp) THEN
  !Convert [hkil] notation into [uvw] in newORIENT
  DO j=1,3
    !Convert [hkil] notation into [uvw]
    CALL HKIL2UVW(newORIENT(j,1),newORIENT(j,2),0.d0,newORIENT(j,3),u,v,w)
    !Set box vectors in newORIENT
    newORIENT(j,:) = u*H(1,:) + v*H(2,:) + w*H(3,:)
  ENDDO
ENDIF
!
IF(verbosity==4) THEN
  !Some debug messages
  msg = 'ORIENT: initial cell'
  CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  DO i=1,3
    WRITE(msg,'(3f16.6)') (H(i,j), j=1,3)
    CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  ENDDO
  msg = 'ORIENT: target orientation (newORIENT)'
  CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  DO i=1,3
    WRITE(msg,'(3f16.6)') (newORIENT(i,j), j=1,3)
    CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  ENDDO
ENDIF
!
!Check that no vector in newORIENT is [000]
IF( VECLENGTH(newORIENT(1,:))<1.d-12 .OR. VECLENGTH(newORIENT(2,:))<1.d-12 .OR. &
  & VECLENGTH(newORIENT(3,:))<1.d-12 ) THEN
  CALL ATOMSK_MSG(814,(/""/),(/0.d0/))
  nerr=nerr+1
  GOTO 1000
ENDIF
!
!Check if shells are present
IF( ALLOCATED(S) .AND. SIZE(S,1)==SIZE(P,1) ) THEN
  doshells = .TRUE.
ENDIF
!Check if auxiliary properties are present
IF( ALLOCATED(AUXNAMES) .AND. ALLOCATED(AUX) .AND. SIZE(AUX,1)==SIZE(P,1) ) THEN
  doaux = .TRUE.
  !Check if some aux.prop. must be rotated (forces, velocities)
  DO i=1,SIZE(AUXNAMES)
    IF( AUXNAMES(i)=="fx" ) fx=i
    IF( AUXNAMES(i)=="fy" ) fy=i
    IF( AUXNAMES(i)=="fz" ) fz=i
    IF( AUXNAMES(i)=="vx" ) vx=i
    IF( AUXNAMES(i)=="vy" ) vy=i
    IF( AUXNAMES(i)=="vz" ) vz=i
  ENDDO
  IF( fx==0 .OR. fy==0 .OR. fz==0 ) THEN
    fx=0
    fy=0
    fz=0
  ENDIF
  IF( vx==0 .OR. vy==0 .OR. vz==0 ) THEN
    vx=0
    vy=0
    vz=0
  ENDIF
ENDIF
!
!Set duplication factor lminmax = 10 * largest value in newORIENT
lminmax = 10 * NINT(MAXVAL(DABS(newORIENT(:,:))))
!
!The oriented cell vectors are defined by the [uvw] Miller indices
DO i=1,3
  uv(i,:) = newORIENT(i,1)*H(1,:) + newORIENT(i,2)*H(2,:) + newORIENT(i,3)*H(3,:)
ENDDO
!
WRITE(msg,*) "ORIENT: Oriented cell vectors:"
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
WRITE(msg,'(3f16.6)') uv(1,:)
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
WRITE(msg,'(3f16.6)') uv(2,:)
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
WRITE(msg,'(3f16.6)') uv(3,:)
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
!
IF( .NOT.ANY(DABS(uv(:,:))>1.d-3) ) THEN
  nerr = nerr+1
  GOTO 1000
ENDIF
!
!Set up rotation matrix to new cell
rot_matrix = BASIS2ROTMAT(H,uv)
!
!For each atom in the cell H(:,:), keep only periodic replica that are inside the uv(:)
!and store it in Q(:,:)
WRITE(msg,*) "ORIENT: Duplicating atoms, lminmax = ", lminmax
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
!Estimate new number of particles NP by comparing volumes of old and new cells
NP = CEILING( SIZE(P,1) * DABS( DABS(uv(1,1)*uv(2,2)*uv(3,3)) / &
    & DABS(VECLENGTH(H(1,:))*VECLENGTH(H(2,:))*VECLENGTH(H(3,:))) ) )
!If NP is odd, make it even
IF( MOD(NP,2).NE.0 ) NP=NP+1
WRITE(msg,*) "ORIENT: Estimated new number of atoms : ", NP
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
IF(ALLOCATED(Q)) DEALLOCATE(Q)
ALLOCATE( Q(NP,4) )
Q(:,:) = 0.d0
IF( doshells ) THEN
  ALLOCATE(T(NP,4))
  T(:,:) = 0.d0
ENDIF
IF( doaux ) THEN
  ALLOCATE(AUXt(NP,SIZE(AUXNAMES)))
  AUXt(:,:) = 0.d0
ENDIF
!
!Loop over all replica in a wide range
NP = 0
DO i=1,SIZE(P,1)
  DO l=-lminmax,lminmax
    DO k=-lminmax,lminmax
      DO j=-lminmax,lminmax
        !Compute Cartesian position of this replica
        tempP(1,1) = P(i,1) + DBLE(j)*H(1,1) + DBLE(k)*H(2,1) + DBLE(l)*H(3,1)
        tempP(1,2) = P(i,2) + DBLE(j)*H(1,2) + DBLE(k)*H(2,2) + DBLE(l)*H(3,2)
        tempP(1,3) = P(i,3) + DBLE(j)*H(1,3) + DBLE(k)*H(2,3) + DBLE(l)*H(3,3)
        tempP(1,4) = P(i,4)
        !Convert it to fractional coordinates
        CALL CART2FRAC(tempP,uv)
        IF( tempP(1,1)>=-1.d-12 .AND. tempP(1,1)<1.d0-1.d-12 .AND.             &
          & tempP(1,2)>=-1.d-12 .AND. tempP(1,2)<1.d0-1.d-12 .AND.             &
          & tempP(1,3)>=-1.d-12 .AND. tempP(1,3)<1.d0-1.d-12       ) THEN
          !This replica is inside the new cell, mark it as new
          new = .TRUE.
          !IF( NP>1 ) THEN
          !  !Verify that its position is different from all previous atoms
          !  DO m=1,NP
          !    IF( DABS( VECLENGTH(tempP(1,1:3)-Q(m,1:3)) )<1.d-3 ) THEN
          !      new = .FALSE.
          !    ENDIF
          !  ENDDO
          !ENDIF
          !
          IF( new ) THEN
            NP = NP+1
            IF(NP>SIZE(Q,1)) THEN
              !Resize array Q
              CALL RESIZE_DBLEARRAY2(Q,SIZE(Q,1)+10,SIZE(Q,2))
            ENDIF
            Q(NP,:) = tempP(1,:)
            !Copy auxiliary properties (if any)
            IF( doaux ) THEN
              IF(NP>SIZE(AUXt,1)) THEN
                !Resize array AUX
                CALL RESIZE_DBLEARRAY2(AUXt,SIZE(AUXt,1)+10,SIZE(AUXt,2))
              ENDIF
              AUXt(NP,:) = AUX(i,:)
            ENDIF
            !Copy shell positions (if any)
            IF( doshells ) THEN
              IF(NP>SIZE(T,1)) THEN
                !Resize array T
                CALL RESIZE_DBLEARRAY2(T,SIZE(T,1)+10,SIZE(T,2))
              ENDIF
              tempP(:,:) = 0.d0
              IF( NINT(S(i,4)) > 0 ) THEN
                tempP(1,1) = S(i,1) + DBLE(j)*H(1,1) + DBLE(k)*H(2,1) + DBLE(l)*H(3,1)
                tempP(1,2) = S(i,2) + DBLE(j)*H(1,2) + DBLE(k)*H(2,2) + DBLE(l)*H(3,2)
                tempP(1,3) = S(i,3) + DBLE(j)*H(1,3) + DBLE(k)*H(2,3) + DBLE(l)*H(3,3)
                tempP(1,4) = S(i,4)
                CALL CART2FRAC(tempP,uv)
              ENDIF
              T(NP,:) = tempP(1,:)
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO
!
!Replace old P with the new Q
WRITE(msg,*) "ORIENT: final new NP in oriented cell =", NP
CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
IF(ALLOCATED(P)) DEALLOCATE(P)
ALLOCATE(P(NP,4))
DO i=1,NP
  P(i,:) = Q(i,:)
ENDDO
IF(ALLOCATED(Q)) DEALLOCATE(Q)
!If auxiliary properties are present, replace old AUX with AUXt
IF( doaux ) THEN
  IF(ALLOCATED(AUX)) DEALLOCATE(AUX)
  ALLOCATE( AUX(NP,SIZE(AUXt,2)) )
  DO i=1,NP
    AUX(i,:) = AUXt(i,:)
  ENDDO
  IF(ALLOCATED(AUXt)) DEALLOCATE(AUXt)
ENDIF
!If shells are present, replace old S with new T
IF( doshells ) THEN
  IF(ALLOCATED(S)) DEALLOCATE(S)
  ALLOCATE(S(NP,4))
  DO i=1,NP
    S(i,:) = T(i,:)
  ENDDO
  IF(ALLOCATED(T)) DEALLOCATE(T)
ENDIF
!
!Replace old H with the new (oriented) cell vectors
!Align 1st box vector with Cartesian X axis
!Place 2nd box vector in the XY plane
H(:,:) = 0.d0
H1 = VECLENGTH(uv(1,:))
H2 = VECLENGTH(uv(2,:))
H3 = VECLENGTH(uv(3,:))
Halpha = ANGVEC(uv(2,:),uv(3,:))
Hbeta  = ANGVEC(uv(3,:),uv(1,:))
Hgamma = ANGVEC(uv(1,:),uv(2,:))
!Then convert this conventional notation into lower-triangular matrix H
CALL CONVMAT(H1,H2,H3,Halpha,Hbeta,Hgamma,H)
!
IF(verbosity==4) THEN
  !Some debug messages
  msg = 'ORIENT: final cell vectors'
  CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  DO i=1,3
    WRITE(msg,'(3f16.6)') (H(i,j), j=1,3)
    CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  ENDDO
ENDIF
!
!Transform atom positions in Cartesian coordinates
CALL FRAC2CART(P,H)
IF( doshells ) THEN
  CALL FRAC2CART(S,H)
ENDIF
!
IF(verbosity==4) THEN
  !Some debug messages
  msg = 'ORIENT: rotation matrix'
  CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  DO i=1,3
    WRITE(msg,'(3f16.6)') (rot_matrix(i,j), j=1,3)
    CALL ATOMSK_MSG(999,(/TRIM(ADJUSTL(msg))/),(/0.d0/))
  ENDDO
ENDIF
!
!If auxiliary properties must be rotated, rotate them
IF( IS_ROTMAT(rot_matrix) ) THEN
  IF( ALLOCATED(AUX) .AND. fx>0 .AND. fy>0 .AND. fz>0 ) THEN
    WRITE(msg,*) "ORIENT: rotating force vectors"
    CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
    DO i=1,SIZE(AUX,1)
      tempP(1,1) = AUX(i,fx)
      tempP(1,2) = AUX(i,fy)
      tempP(1,3) = AUX(i,fz)
      AUX(i,fx) = tempP(1,1)*rot_matrix(1,1) + tempP(1,2)*rot_matrix(1,2) + tempP(1,3)*rot_matrix(1,3)
      AUX(i,fy) = tempP(1,1)*rot_matrix(2,1) + tempP(1,2)*rot_matrix(2,2) + tempP(1,3)*rot_matrix(2,3)
      AUX(i,fz) = tempP(1,1)*rot_matrix(3,1) + tempP(1,2)*rot_matrix(3,2) + tempP(1,3)*rot_matrix(3,3)
    ENDDO
  ENDIF
  IF( ALLOCATED(AUX) .AND. vx>0 .AND. vy>0 .AND. vz>0 ) THEN
    WRITE(msg,*) "ORIENT: rotating velocity vectors"
    CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
    DO i=1,SIZE(AUX,1)
      tempP(1,1) = AUX(i,vx)
      tempP(1,2) = AUX(i,vy)
      tempP(1,3) = AUX(i,vz)
      AUX(i,vx) = tempP(1,1)*rot_matrix(1,1) + tempP(1,2)*rot_matrix(1,2) + tempP(1,3)*rot_matrix(1,3)
      AUX(i,vy) = tempP(1,1)*rot_matrix(2,1) + tempP(1,2)*rot_matrix(2,2) + tempP(1,3)*rot_matrix(2,3)
      AUX(i,vz) = tempP(1,1)*rot_matrix(3,1) + tempP(1,2)*rot_matrix(3,2) + tempP(1,3)*rot_matrix(3,3)
    ENDDO
  ENDIF
  !
  !If elastic tensor is set, rotate it
  IF( C_tensor(1,1).NE.0.d0 ) THEN
    WRITE(msg,*) "ORIENT: rotating elastic tensor"
    CALL ATOMSK_MSG(999,(/msg/),(/0.d0/))
    C_tensor = ROTELAST( C_tensor, rot_matrix )
    CALL ATOMSK_MSG(2099,(/""/),(/0.d0/))
  ENDIF
  !
ENDIF
!
!
!
400 CONTINUE
IF( VECLENGTH(ORIENT(1,:))>1.d-6 ) THEN
  ORIENT(:,:) = newORIENT(:,:)
ENDIF
CALL ATOMSK_MSG(2072,(/""/),(/DBLE(SIZE(P,1))/))
GOTO 1000
!
!
!
800 CONTINUE
CALL ATOMSK_MSG(802,(/''/),(/DBLE(i)/))
nerr = nerr+1
!
!
!
1000 CONTINUE
!
!
!
END SUBROUTINE ORIENT_XYZ
!
!
END MODULE orient
