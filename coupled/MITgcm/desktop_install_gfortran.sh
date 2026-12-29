#!/bin/bash

# MITgcm source tree: by default the one cloned by ../compile_coupled.sh
PRJ=$PWD
MIT=${MIT:-$(cd $PRJ/../../MITgcm && pwd)}

# SIZEFILE: the SIZE.h to use; EXCH2=1 compiles pkg/exch2, needed for
# blank tiles (data.exch2 made by ../../tools/blank_tiles.py)
SIZEFILE=${SIZEFILE:-SIZE_desktop.h}
EXTRA=""
if [ "${EXCH2:-0}" = 1 ]; then
  EXTRA="-enable=exch2"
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

# mpif.h goes through the C preprocessor, which does not know its path
for d in $(mpifort --showme:incdirs 2>/dev/null) /usr/include
do
  if [ -f $d/mpif.h ]; then
    cp $d/mpif.h .
    break
  fi
done

set -e
$MIT/tools/genmake2 -rootdir=$MIT \
   -of=$PRJ/opt/desktop_gfortran.cfg -mods=$PRJ/code \
   -make=make -mpi $EXTRA
make depend
# No main program: the objects are linked by RegESM
make -j ${NJOBS:-4} lib
