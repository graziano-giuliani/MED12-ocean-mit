#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

#ifdef ENEA_COUPLER
CBOP
C     !ROUTINE: THE_MODEL_MAIN_INIT

C     !INTERFACE:
      SUBROUTINE THE_MODEL_MAIN_INIT( iloop, myTime, myIter, myThid )

C     !DESCRIPTION: \bv
C     *==========================================================*
C     | SUBROUTINE THE_MODEL_MAIN_INIT
C     | o First part of model/src/the_model_main.F: set the model
C     |   configuration and the initial conditions.
C     *==========================================================*
C     | In coupled mode THE_MODEL_MAIN is split in three:
C     |   MIT_INIT     -> THE_MODEL_MAIN_INIT
C     |                     |-INITIALISE_FIXED
C     |                     |-THE_MAIN_LOOP_INIT
C     |                         |-INITIALISE_VARIA
C     |   MIT_RUN      -> MAIN_DO_LOOP, called by the coupler
C     |   MIT_FINALIZE -> THE_MODEL_MAIN_FINALIZE
C     |                     |-THE_MAIN_LOOP_FINALIZE
C     | Only the forward model is supported: all the adjoint,
C     | control and gradient check code of the original routine
C     | is left out.
C     *==========================================================*
C     \ev

C     !USES:
      IMPLICIT NONE

C     == Global variables ===
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"

C     !INPUT/OUTPUT PARAMETERS:
C     iloop  :: Time loop counter, kept by the coupler
C     myTime :: Time counter for this thread
C     myIter :: Iteration counter for this thread
C     myThid :: Thread number for this instance of the routine.
      INTEGER iloop
      _RL     myTime
      INTEGER myIter
      INTEGER myThid
CEOP

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_ENTER('THE_MODEL_MAIN',myThid)
#endif

C--   This timer encompasses the whole code
      CALL TIMER_START('ALL                    [THE_MODEL_MAIN]',myThid)

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_CALL('INITIALISE_FIXED',myThid)
#endif
C--   Set model configuration (fixed arrays)
      CALL TIMER_START('INITIALISE_FIXED       [THE_MODEL_MAIN]',myThid)
      CALL INITIALISE_FIXED( myThid )
      CALL TIMER_STOP ('INITIALISE_FIXED       [THE_MODEL_MAIN]',myThid)

      myTime = startTime
      myIter = nIter0

#ifdef ALLOW_DEBUG
      IF (debugMode) CALL DEBUG_CALL('THE_MAIN_LOOP',myThid)
#endif
C--   Set the initial conditions of the full model
      CALL TIMER_START('THE_MAIN_LOOP          [THE_MODEL_MAIN]',myThid)
      CALL THE_MAIN_LOOP_INIT( myTime, myIter, myThid )
      CALL TIMER_STOP ('THE_MAIN_LOOP          [THE_MODEL_MAIN]',myThid)

      RETURN
      END
#endif /* ENEA_COUPLER */
