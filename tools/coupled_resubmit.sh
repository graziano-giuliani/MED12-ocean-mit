#!/bin/bash
#
# Run the coupled MED-12 simulation (RegESM: RegCM + MITgcm + CHyM) in
# batches that fit the 24 h walltime of the batch system.
#
# Run in the run directory, or give it with -C. The script
#   1. finds the latest date with a complete restart of all the models,
#      all written at 00 UTC of the first day of each month:
#        RegCM   <dirout>/<domname>_SAV.YYYYMMDDHH.nc
#                <dirout>/<domname>.clm.regcm.r.YYYYMMDDHH.nc
#        MITgcm  pickup.NNNNNNNNNN.data/.meta  (iteration of the date,
#                calendarDumps with pChkptFreq of about one month)
#        CHyM    <dnres>_YYYYMMDDHH.nc
#      and none: a cold start at the start of the experiment;
#   2. sets the time window of this batch in all the namelists:
#        namelist.rc         RestartTime, StopTime (StartTime is kept)
#        MED-12_extended.in  ifrest, mdate1, mdate2
#        data                startTime, endTime
#        chym.namelist       isread, dnini, sdate, edate
#   3. submits the job (with --submit).
#
# A batch ends at a month start, at most --months after its start, and
# at the end of the experiment. If a job dies before its end (walltime,
# node failure) the next batch restarts from the last month written.
#
# First batch, from the run directory:
#   tools/coupled_resubmit.sh --end 1987080100 --months 36 --submit
# Chain the batches: at the end of the job script, after the run,
#   srun ... regesm.x ... || exit 1
#   .../tools/coupled_resubmit.sh --end 1987080100 --months 36 \
#                                 --submit --chain
# (--chain: submit only if this batch reached its StopTime, so that a
# run which did not write its restarts is not repeated in a loop.)
#
# Timing on Leonardo (8 DCGP nodes, PETs 672 212 1, August 1979):
# 57 s per simulated day, so 36 months take about 17.5 h of the 24 h.
#
set -euo pipefail

usage() {
  sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
  cat <<EOF
Options:
  -C DIR             run directory (default: the current one)
  --start DATE       start of the experiment, YYYYMMDDHH (default: the
                     StartTime of namelist.rc)
  --end DATE         end of the experiment, YYYYMMDDHH (required)
  --months N         longest batch in months (default 36)
  --sec-per-day S    model speed for the walltime check (default 60)
  --walltime H       walltime of the job in hours (default 24)
  --job FILE         job script to submit (default model.job)
  --submit           submit the job (default: only set the namelists)
  --chain            with --submit, from inside the job: require that the
                     batch just run reached its StopTime
  --dry-run          show what would be done, change nothing
EOF
  exit "${1:-0}"
}

rundir=.
start=''
end=''
months=36
secday=60
walltime=24
job=model.job
submit=0
chain=0
dryrun=0
while [ $# -gt 0 ]; do
  case $1 in
    -C) rundir=$2; shift ;;
    --start) start=$2; shift ;;
    --end) end=$2; shift ;;
    --months) months=$2; shift ;;
    --sec-per-day) secday=$2; shift ;;
    --walltime) walltime=$2; shift ;;
    --job) job=$2; shift ;;
    --submit) submit=1 ;;
    --chain) chain=1 ;;
    --dry-run) dryrun=1 ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option $1" >&2; usage 1 ;;
  esac
  shift
done
[ -n "$end" ] || { echo "--end is required" >&2; usage 1; }

cd "$rundir"
rc=namelist.rc
atm=MED-12_extended.in
ocn=data
rtm=chym.namelist
for f in $rc $atm $ocn $rtm $job; do
  [ -e "$f" ] || { echo "Missing $f in $(pwd)" >&2; exit 1; }
done

die() { echo "ERROR: $*" >&2; exit 1; }

# YYYYMMDDHH -> seconds since 1970 (UTC)
epoch() { date -u -d "${1:0:4}-${1:4:2}-${1:6:2} ${1:8:2}:00:00" +%s; }
# YYYYMMDDHH plus n months -> YYYYMMDDHH (same day and hour: the
# batches start on the first day of a month)
addmonths() {
  local m=$(( 10#${1:0:4}*12 + 10#${1:4:2} - 1 + $2 ))
  printf '%04d%02d%s\n' $(( m/12 )) $(( m%12 + 1 )) "${1:6:4}"
}
# YYYYMMDDHH -> YYYY MM DD HH 00 00 (namelist.rc)
rctime() { echo "${1:0:4} ${1:4:2} ${1:6:2} ${1:8:2} 00 00"; }
# value of a Fortran namelist entry (first match), quotes removed
nmlget() {
  sed -n "s/^ *$2 *= *\([^,!]*\).*/\1/p" "$1" | head -1 | tr -d "' "
}

if [ -z "$start" ]; then
  start=$(sed -n 's/^StartTime: *//p' $rc | awk '{print $1$2$3$4}')
fi
[[ $start =~ ^[0-9]{10}$ ]] || die "bad start date $start"
[[ $end =~ ^[0-9]{10}$ ]] || die "bad end date $end"
[ "${start:6:4}" = 0100 ] && [ "${end:6:4}" = 0100 ] || \
  die "start and end must be at 00 UTC of the first day of a month"
[ "$(nmlget $atm mdate0)" = "$start" ] || \
  die "mdate0 of $atm is not the start of the experiment $start"

dirout=$(nmlget $atm dirout)
domname=$(nmlget $atm domname)
dnres=$(nmlget $rtm dnres)
dtclock=$(nmlget $ocn deltaTClock)
dtclock=${dtclock%%.*}
[ -n "$dtclock" ] || dtclock=$(nmlget $ocn deltaT | cut -d. -f1)
t0=$(epoch "$start")

mititer() { echo $(( ($(epoch "$1") - t0) / dtclock )); }
complete() {
  local d=$1 it
  it=$(printf '%010d' "$(mititer "$d")")
  [ -f "$dirout/${domname}_SAV.$d.nc" ] &&
  [ -f "$dirout/${domname}.clm.regcm.r.$d.nc" ] &&
  [ -f "pickup.$it.data" ] && [ -f "pickup.$it.meta" ] &&
  [ -f "${dnres}_$d.nc" ]
}

# Latest date with all the restarts, after the start (CHyM names them)
restart=''
for f in $(ls -1 "${dnres}"_??????????.nc 2>/dev/null | sort -r); do
  d=${f%.nc}
  d=${d##*_}
  [ "$d" -gt "$start" ] && [ "$d" -le "$end" ] || continue
  if complete "$d"; then
    restart=$d
    break
  fi
  echo "Incomplete restart at $d, looking earlier"
done

if [ $chain -eq 1 ]; then
  stop=$(sed -n 's/^StopTime: *//p' $rc | awk '{print $1$2$3$4}')
  [ "$restart" = "$stop" ] || \
    die "the last batch did not reach its StopTime $stop" \
        "(latest complete restart: ${restart:-none}): not resubmitted"
fi

first=${restart:-$start}
if [ "$first" -ge "$end" ]; then
  echo "Experiment complete: restart at $first, end $end"
  exit 0
fi
last=$(addmonths "$first" "$months")
[ "$last" -gt "$end" ] && last=$end

days=$(( ($(epoch "$last") - $(epoch "$first")) / 86400 ))
hours=$(awk -v d=$days -v s=$secday 'BEGIN{printf "%.1f", d*s/3600}')
if [ -n "$restart" ]; then
  echo "Restart from $first: batch $first -> $last ($days days)"
else
  echo "Cold start: batch $first -> $last ($days days)"
fi
echo "Estimated $hours h at $secday s/day, walltime $walltime h"
awk -v h=$hours -v w=$walltime 'BEGIN{exit !(h > 0.9*w)}' && \
  die "batch too long for the walltime: reduce --months"

s0=$(( $(epoch "$first") - t0 ))
s1=$(( $(epoch "$last") - t0 ))
if [ -n "$restart" ]; then
  ifrest=.true.
  isread=1
  dnini="${dnres}_$first.nc"
else
  ifrest=.false.
  isread=0
  dnini=$(nmlget $rtm dnini)
fi

run() {
  if [ $dryrun -eq 1 ]; then
    echo "  would run: $*"
  else
    "$@"
  fi
}
# the run directory namelists may be links (to .namelist/): edit the
# files they point to, keeping the links
sedi() { run sed -i --follow-symlinks "$@"; }

sedi -e "s/^RestartTime:.*/RestartTime: $(rctime "$first")/" \
     -e "s/^StopTime:.*/StopTime:    $(rctime "$last")/" $rc
sedi -e "s/^\( *ifrest *= *\)[^,]*,/\1$ifrest,/" \
     -e "s/^\( *mdate1 *= *\)[0-9]*,/\1$first,/" \
     -e "s/^\( *mdate2 *= *\)[0-9]*,/\1$last,/" $atm
sedi -e "s/^\( *startTime *= *\)[-0-9.eE+]*,/\1$s0.,/" \
     -e "s/^\( *endTime *= *\)[-0-9.eE+]*,/\1$s1.,/" $ocn
sedi -e "s/^\( *isread *= *\)[0-9]*,/\1$isread,/" \
     -e "s#^\( *dnini *= *\)'[^']*',#\1'$dnini',#" \
     -e "s/^\( *sdate *= *\)[0-9]*,/\1$first,/" \
     -e "s/^\( *edate *= *\)[0-9]*,/\1$last,/" $rtm

if [ $dryrun -eq 0 ]; then
  # check that every entry was set
  grep -q "^RestartTime: $(rctime "$first")" $rc &&
  grep -q "^StopTime: *$(rctime "$last")" $rc &&
  [ "$(nmlget $atm ifrest)" = "$ifrest" ] &&
  [ "$(nmlget $atm mdate1)" = "$first" ] &&
  [ "$(nmlget $atm mdate2)" = "$last" ] &&
  [ "$(nmlget $ocn startTime)" = "$s0." ] &&
  [ "$(nmlget $ocn endTime)" = "$s1." ] &&
  [ "$(nmlget $rtm isread)" = "$isread" ] &&
  [ "$(nmlget $rtm dnini)" = "$dnini" ] &&
  [ "$(nmlget $rtm sdate)" = "$first" ] &&
  [ "$(nmlget $rtm edate)" = "$last" ] || \
    die "the namelists were not all updated: check their format"
  echo "Namelists set: $first -> $last (MITgcm $s0 -> $s1 s," \
       "pickup $(printf '%010d' "$(mititer "$first")"))"
fi

if [ $submit -eq 1 ]; then
  run sbatch "$job"
fi
