#!/bin/bash

MIT=/leonardo_work/ICT26_ESP/MITGCM/MED12-ocean-mit/MITgcm

PRJ=$PWD

source $HOME/modules_new
# SIZEFILE: the SIZE.h to use; EXCH2=1 compiles pkg/exch2, needed for
# blank tiles (data.exch2 made by ../../tools/blank_tiles.py)
SIZEFILE=${SIZEFILE:-SIZE_leonardo.h}
EXTRA=""
if [ "${EXCH2:-0}" = 1 ]; then
  EXTRA="-enable=exch2"
fi
cd $PRJ/code && ln -sf $SIZEFILE SIZE.h && cd $PRJ
mkdir -p $PRJ/build && cd $PRJ/build

$MIT/tools/genmake2 -rootdir=$MIT \
   -of=$PRJ/opt/ictp_leonardo_intel.cfg -mods=$PRJ/code \
   -make=gmake -mpi $EXTRA
make depend
make
