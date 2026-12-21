#!/bin/bash

# MITgcm source tree: by default the one cloned by ../compile_coupled.sh
PRJ=$PWD
MIT=${MIT:-$(cd $PRJ/../../MITgcm && pwd)}

cd $PRJ/code && ln -sf SIZE_desktop.h SIZE.h && cd $PRJ
mkdir -p $PRJ/build && cd $PRJ/build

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
   -make=make -mpi
make depend
# No main program: the objects are linked by RegESM
make -j ${NJOBS:-4} lib
