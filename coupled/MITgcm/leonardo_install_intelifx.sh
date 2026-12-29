#!/bin/bash

MIT=/leonardo_work/ICT26_ESP/MITGCM/MED12-ocean-mit/MITgcm

PRJ=$PWD

source $HOME/modules_new
# SIZEFILE: the SIZE.h to use; EXCH2=1 compiles pkg/exch2, needed for
# blank tiles (data.exch2 made by ../../tools/blank_tiles.py).
#   SIZE_leonardo.h        480 processes, all tiles computed
#   SIZE_leonardo_blank.h  212 processes, land tiles left out (EXCH2 is
#                          then on by default); same speed per step
SIZEFILE=${SIZEFILE:-SIZE_leonardo.h}
case $SIZEFILE in
  *_blank.h) EXCH2=${EXCH2:-1} ;;
esac
EXTRA=""
if [ "${EXCH2:-0}" = 1 ]; then
  EXTRA="-enable=exch2"
  echo "pkg/exch2 on: the run directory needs data.exch2 for $SIZEFILE"
fi
cd $PRJ/code && ln -sf $SIZEFILE SIZE.h && cd $PRJ
mkdir -p $PRJ/build
# A file added to code/ after a first build: the build directory still
# links the MITgcm source, and make depend keeps a link that exists. Drop
# the link, and what was made from it, so that the code/ copy is used.
for f in $PRJ/code/*.F $PRJ/code/*.h; do
  b=$PRJ/build/$(basename $f)
  if [ -L $b ] && [ "$(readlink $b)" != "$f" ]; then
    echo "build: $(basename $f) now from code/"
    rm -f $b ${b%.*}.f ${b%.*}.o
  fi
done
cd $PRJ/build

$MIT/tools/genmake2 -rootdir=$MIT \
   -of=$PRJ/opt/ictp_leonardo_intel.cfg -mods=$PRJ/code \
   -make=gmake -mpi $EXTRA
make depend
make
