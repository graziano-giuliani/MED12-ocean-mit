CBOP
C    !ROUTINE: ENEA_TILES.h
C    !INTERFACE:
C    include ENEA_TILES.h
C    !DESCRIPTION: \bv
C     *==========================================================*
C     | o Position of the tiles in the domain, for the coupler.
C     |   Filled by ENEA_SET_TILES in the same way with and without
C     |   pkg/exch2 (blank tiles are only possible with exch2).
C     *==========================================================*
C     enea_fNx, enea_fNy :: size of the whole domain
C     enea_nTiles        :: number of tiles, blank ones included
C     enea_tBaseX(t),
C     enea_tBaseY(t)     :: offset of tile t: the point (i,j) of the
C                           tile is the point (base+i,base+j) of the
C                           domain. Tiles are numbered by rows from the
C                           south-west corner.
C     enea_myTile(bi,bj) :: number of the tiles of this process
C     \ev
CEOP
      INTEGER ENEA_maxTiles
#ifdef ALLOW_EXCH2
      PARAMETER ( ENEA_maxTiles = W2_maxNbTiles )
#else
      PARAMETER ( ENEA_maxTiles = nSx*nSy*nPx*nPy )
#endif
      INTEGER enea_fNx
      INTEGER enea_fNy
      INTEGER enea_nTiles
      INTEGER enea_tBaseX(ENEA_maxTiles)
      INTEGER enea_tBaseY(ENEA_maxTiles)
      INTEGER enea_myTile(nSx,nSy)
      COMMON /ENEA_TILES_I/ enea_fNx, enea_fNy, enea_nTiles,
     &       enea_tBaseX, enea_tBaseY, enea_myTile
