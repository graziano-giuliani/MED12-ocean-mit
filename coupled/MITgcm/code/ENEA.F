#include "CPP_EEOPTIONS.h"
#include "PACKAGES_CONFIG.h"

#ifdef ENEA_COUPLER
      SUBROUTINE DUMMY
      IMPLICIT NONE
cINITINITINIT
#include "SIZE.h"
#include "GRID.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "EXF_FIELDS.h"
#include "cal.h"
#include "DYNVARS.h"
#ifdef ALLOW_EXCH2
#include "W2_EXCH2_SIZE.h"
#endif
#include "ENEA_TILES.h"
cENDENDEND
      RETURN
      END
#endif
