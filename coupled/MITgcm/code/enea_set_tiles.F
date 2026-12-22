#include "PACKAGES_CONFIG.h"
#include "CPP_EEOPTIONS.h"

CBOP
C     !ROUTINE: ENEA_SET_TILES
C     !INTERFACE:
      SUBROUTINE ENEA_SET_TILES( myThid )
C     !DESCRIPTION: \bv
C     *==========================================================*
C     | SUBROUTINE ENEA_SET_TILES
C     | o Fill ENEA_TILES.h: position of all the tiles (blank ones
C     |   included) and tiles of this process. Called after EEBOOT.
C     *==========================================================*
C     \ev
C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "EESUPPORT.h"
#ifdef ALLOW_EXCH2
#include "W2_EXCH2_SIZE.h"
#include "W2_EXCH2_PARAMS.h"
#include "W2_EXCH2_TOPOLOGY.h"
#endif
#include "ENEA_TILES.h"
C     !INPUT/OUTPUT PARAMETERS:
      INTEGER myThid
C     !LOCAL VARIABLES:
      INTEGER bi, bj, t
#ifndef ALLOW_EXCH2
      INTEGER nbTx
#endif
      CHARACTER*(MAX_LEN_MBUF) msgBuf
CEOP

      _BEGIN_MASTER(myThid)
#ifdef ALLOW_EXCH2
      IF ( nFacets .NE. 1 ) THEN
        WRITE(msgBuf,'(2A,I4)') 'ENEA_SET_TILES: the coupler needs',
     &    ' a single facet with exch2, nFacets = ', nFacets
        CALL PRINT_ERROR( msgBuf, myThid )
        STOP 'ABNORMAL END: S/R ENEA_SET_TILES'
      ENDIF
      enea_fNx    = exch2_mydNx(1)
      enea_fNy    = exch2_mydNy(1)
      enea_nTiles = exch2_nTiles
      DO t = 1, exch2_nTiles
        enea_tBaseX(t) = exch2_tBasex(t)
        enea_tBaseY(t) = exch2_tBasey(t)
      ENDDO
      DO bj = 1, nSy
        DO bi = 1, nSx
          enea_myTile(bi,bj) = W2_myTileList(bi,bj)
        ENDDO
      ENDDO
#else
      enea_fNx    = Nx
      enea_fNy    = Ny
      nbTx         = Nx/sNx
      enea_nTiles = nbTx*(Ny/sNy)
      DO t = 1, enea_nTiles
        enea_tBaseX(t) = MOD(t-1,nbTx)*sNx
        enea_tBaseY(t) = ((t-1)/nbTx)*sNy
      ENDDO
      DO bj = 1, nSy
        DO bi = 1, nSx
          enea_myTile(bi,bj) = ((myYGlobalLo-1)/sNy+bj-1)*nbTx
     &                       + (myXGlobalLo-1)/sNx+bi
        ENDDO
      ENDDO
#endif
      WRITE(msgBuf,'(A,2I6,A,I6,A)') 'ENEA_SET_TILES: domain ',
     &  enea_fNx, enea_fNy, ',', enea_nTiles, ' tiles (blank included)'
      CALL PRINT_MESSAGE( msgBuf, standardMessageUnit,
     &                    SQUEEZE_RIGHT, myThid )
      _END_MASTER(myThid)
      _BARRIER

      RETURN
      END
