#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

#ifdef ENEA_COUPLER
CBOP
C     !ROUTINE: THE_MAIN_LOOP_INIT
C     !INTERFACE:
      SUBROUTINE THE_MAIN_LOOP_INIT( myTime, myIter, myThid )

C     !DESCRIPTION: \bv
C     *================================================================*
C     | SUBROUTINE THE_MAIN_LOOP_INIT
C     | o First part of model/src/the_main_loop.F, up to the start of
C     |   the time loop: set the initial conditions.
C     *================================================================*
C     | The time loop is driven by the coupler (see MIT_RUN), the part
C     | after the loop is in THE_MAIN_LOOP_FINALIZE.
C     | Only the forward model is supported in coupled mode: all the
C     | adjoint, cost function and data assimilation code of the
C     | original routine is left out.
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

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_ENTER('THE_MAIN_LOOP',myThid)
#endif

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_CALL('INITIALISE_VARIA',myThid)
#endif
C--   Set initial conditions (variable arrays)
      CALL TIMER_START('INITIALISE_VARIA    [THE_MAIN_LOOP]', myThid)
      CALL INITIALISE_VARIA( myThid )
      CALL TIMER_STOP ('INITIALISE_VARIA    [THE_MAIN_LOOP]', myThid)

C--   Model integration: stopped in THE_MAIN_LOOP_FINALIZE
      CALL TIMER_START('MAIN LOOP           [THE_MAIN_LOOP]', myThid)

      RETURN
      END
#endif /* ENEA_COUPLER */
