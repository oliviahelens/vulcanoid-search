#!/bin/sh
# Year-2 analysis steps for one machine. Usage: scripts/run_y2_analysis.sh STEP...  (VULCAN_SEASON=2010 is set here)
#   shuffle2      stage 1 + stage 2 of the shuffled-order stacks (false alarms; fixes the threshold)
#   fakesN        truth + stage 1 of fake set N (1-3)
#   fakesN-s2     stage 2 of fake set N in two parts (by fake id), merged
# Each step logs to logs/y2_<step>.log and ends with "<step> exit <code>".
export VULCAN_SEASON=2010
CH=Y01,Y02,Y03,Y04,Y05,Y06,Y07,Y08,Y09,Y10,Y11,Y12,Y13
A="python3 -I scripts/analyse.py"
for step in "$@"; do
  log=logs/y2_$step.log
  case $step in
    shuffle2) { $A stage1 shuffle2 $CH && $A stage2 shuffle2 $CH; } > $log 2>&1 ;;
    fakes[123]) n=${step#fakes}; { $A truth $n $CH && $A stage1 fakes$n $CH; } > $log 2>&1 ;;
    fakes[123]-s2) m=${step%-s2}; { VULCAN_PART=0/2 $A stage2 $m $CH && VULCAN_PART=1/2 $A stage2 $m $CH \
                   && $A merge2 $m 2; } > $log 2>&1 ;;
    *) echo "unknown step $step" > $log; false ;;
  esac
  rc=$?; echo "$step exit $rc" >> $log; [ $rc -eq 0 ] || exit $rc
done
