#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

#ifdef ENEA_COUPLER
CBOP
C     !ROUTINE: THE_MAIN_LOOP_FINALIZE
C     !INTERFACE:
      SUBROUTINE THE_MAIN_LOOP_FINALIZE( myTime, myIter, myThid )

C     !DESCRIPTION: \bv
C     *================================================================*
C     | SUBROUTINE THE_MAIN_LOOP_FINALIZE
C     | o Last part of model/src/the_main_loop.F, after the end of the
C     |   time loop.
C     *================================================================*
C     | Only the forward model is supported in coupled mode, see
C     | THE_MAIN_LOOP_INIT.
C     *================================================================*
C     \ev

C     !USES:
      IMPLICIT NONE
C     == Global variables ==
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"

C     !INPUT/OUTPUT PARAMETERS:
C     myTime :: time counter for this thread
C     myIter :: iteration counter for this thread
C     myThid :: thread number for this instance of the routine.
      _RL     myTime
      INTEGER myIter
      INTEGER myThid
CEOP

      _BARRIER
      CALL TIMER_STOP ('MAIN LOOP           [THE_MAIN_LOOP]', myThid)

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_LEAVE('THE_MAIN_LOOP',myThid)
#endif

      RETURN
      END
#endif /* ENEA_COUPLER */
