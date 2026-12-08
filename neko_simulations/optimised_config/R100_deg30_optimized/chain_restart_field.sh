#!/bin/bash
# ---------------------------------------------------------------------------
# chain_restart_field.sh  --  automated Neko restart chaining for SLURM,
#                             restarting from the last FIELD file (.fXXXXX)
#                             instead of a checkpoint (.chkp).
#
# 1. The restart source is the field file with the GREATEST simulation time
#      (read from the fld header, token 8), not the newest checkpoint. This
#      is the correct source for a case that runs with
#      "output_checkpoints": false (as TBL_ZPG.case does).
# 2. The new case file is pointed at that field file and its clock is set:
#        - "initial_condition".file_name  -> <last field file>
#        - "start_time"                   -> simulation time read from the
#                                            field-file header
#      (A "type: field" restart does NOT carry the simulation clock itself,
#       so start_time must be injected from the field header.)
#
# Called at the END of a job (from slurm_chain.sh) once neko has exited.
# It decides whether the simulation is finished; if not, it builds a NEW,
# fully self-contained restart directory (real copies of every input file +
# the last field file) and submits it with sbatch.
#
# Usage (from slurm_chain.sh):  bash ./chain_restart_field.sh "$NEKO_RC" "$JOB_START"
#   $1 = exit code of the neko run
#   $2 = epoch seconds captured just before mpirun started
#
# Requirements on the .case file:
#   - it must use   "initial_condition": { "type": "field", "file_name": "..." }
#   - it must have a numeric  "start_time"  entry
# ---------------------------------------------------------------------------
set -uo pipefail

# ============================ user-tunable knobs ===========================
# Where all restart directories live (restart1, restart2, ... are created here).
# Pinned to an absolute path so every copied instance of this script agrees on
# the same root and the restart dirs stay flat siblings (not nested deeper).
CHAIN_ROOT="${CHAIN_ROOT:-/lustre/b300dc/b300dc14/R100_deg30/optimized/hsmg}"
PREFIX="restart"                        # restart directories are named ${PREFIX}<N>
MAX_RESTARTS=20                         # hard safety cap on the number of restart dirs
FIELD_PREFIX="${FIELD_PREFIX:-field0}"  # restart from ${FIELD_PREFIX}.fXXXXX files
BATCH_SCRIPT="slurm_chain.sh"           # the batch script that gets resubmitted
ORDER_STATE=".chain_order_start"        # state file: sim-time the CURRENT order began
ORDER_STEP_TU="${ORDER_STEP_TU:-800}"   # accumulate this many tu at an order before stepping up
FINAL_ORDER="${FINAL_ORDER:-7}"         # top of the ladder; chain ENDS once this order runs >= ORDER_STEP_TU
# ===========================================================================

NEKO_RC="${1:-0}"
JOB_START="${2:-0}"
HERE="$(pwd)"

log() { echo "[chain_restart_field $(date '+%F %T')] $*"; }

# read the simulation time (8th whitespace token of the ASCII fld header)
fld_time() { head -c 132 "$1" | awk '{print $8}'; }

# --- manual kill switch ----------------------------------------------------
if [ -f "$CHAIN_ROOT/STOP_CHAIN" ]; then
    log "STOP_CHAIN found in $CHAIN_ROOT -> not resubmitting."
    exit 0
fi

# --- locate this run's files ----------------------------------------------
CASE=$(ls -1 *.case 2>/dev/null | head -1)
if [ -z "$CASE" ]; then log "ERROR: no .case file in $HERE"; exit 1; fi

# --- find the last field file (greatest simulation time in its header) -----
# NOTE: we pick by header sim-time, NOT by filename index, so a leftover
# higher-indexed field file from a previous run is ignored correctly.
shopt -s nullglob
LASTFIELD=""; LAST_T=""
for f in ${FIELD_PREFIX}.f?????; do
    [ -f "$f" ] || continue
    t=$(fld_time "$f")
    [ -z "$t" ] && continue
    if [ -z "$LASTFIELD" ] || awk -v a="$t" -v b="$LAST_T" 'BEGIN{exit !(a+0 > b+0)}'; then
        LASTFIELD="$f"; LAST_T="$t"
    fi
done
shopt -u nullglob

if [ -z "$LASTFIELD" ]; then
    log "ERROR: no ${FIELD_PREFIX}.fXXXXX field files in $HERE -> cannot restart. Stopping chain."
    exit 1
fi

# --- did neko write a fresh field this run? (crash guard) ------------------
# (the newest field must be newer than the moment the run started; otherwise
#  the job almost certainly crashed before writing output -> stop, don't loop.)
FIELD_MTIME=$(stat -c %Y "$LASTFIELD")
if [ "$JOB_START" -gt 0 ] && [ "$FIELD_MTIME" -le "$JOB_START" ]; then
    log "No new field file was written during this run (neko_rc=$NEKO_RC)."
    log "Likely a crash -> NOT resubmitting. Newest field: $LASTFIELD (t=$LAST_T)"
    exit 1
fi

# --- completion check: sim-time (from field header) vs end_time -----------
END_TIME=$(sed -nE 's/.*"end_time"[[:space:]]*:[[:space:]]*([0-9.eE+-]+).*/\1/p' "$CASE" | head -1)
log "case=$CASE  end_time=${END_TIME:-?}  last_field=$LASTFIELD  t=$LAST_T"

if [ -n "$END_TIME" ]; then
    done=$(awk -v t="$LAST_T" -v e="$END_TIME" 'BEGIN{print (t+0 >= e+0)?1:0}')
    if [ "$done" = "1" ]; then
        log "Simulation reached end_time ($LAST_T >= $END_TIME). Chain complete."
        exit 0
    fi
else
    log "WARNING: could not parse end_time; proceeding with restart anyway."
fi

# --- decide polynomial / time order for the NEXT run ----------------------
# Rule: step the order up once >= ORDER_STEP_TU (800) time units have been
# accumulated AT THE CURRENT ORDER -- summed ACROSS restarts, not just this one
# segment. So e.g. two 600-tu poly5 runs (=1200 tu) DO trigger the step even
# though neither segment alone reaches 800. Ladder:
#     poly5/time2  ->  poly6/time3  ->  poly7/time3   (then held).
#
# Cumulative bookkeeping uses a tiny state file ($ORDER_STATE) holding the
# sim-time at which the current order began. It is (re)written into every new
# restart dir; when the order steps up the counter is reset to the current time.
CUR_START=$(sed -nE 's/.*"start_time"[[:space:]]*:[[:space:]]*([0-9.eE+-]+).*/\1/p' "$CASE" | head -1)
POLY=$(sed -nE 's/.*"polynomial_order"[[:space:]]*:[[:space:]]*([0-9]+).*/\1/p' "$CASE" | head -1)
TORDER=$(sed -nE 's/.*"time_order"[[:space:]]*:[[:space:]]*([0-9]+).*/\1/p' "$CASE" | head -1)

# sim-time at which the current order began (fallback: this run's start_time)
ORDER_START=""
[ -f "$ORDER_STATE" ] && ORDER_START=$(head -1 "$ORDER_STATE" 2>/dev/null | tr -dc '0-9.eE+-')
[ -z "$ORDER_START" ] && ORDER_START="${CUR_START:-0}"

RUN_TU=$(awk -v a="$LAST_T" -v b="${CUR_START:-0}" 'BEGIN{printf "%.4f", (a+0)-(b+0)}')  # this segment
CUM_TU=$(awk -v a="$LAST_T" -v b="$ORDER_START"    'BEGIN{printf "%.4f", (a+0)-(b+0)}')  # at current order

# --- stop condition: top order reached its target run length --------------
# The order ladder ends at poly${FINAL_ORDER}; once that order has accumulated
# >= ORDER_STEP_TU time units the run is finished -> end the chain (no resubmit).
if [ "$POLY" = "$FINAL_ORDER" ] && awk -v d="$CUM_TU" -v thr="$ORDER_STEP_TU" 'BEGIN{exit !(d+0 >= thr+0)}'; then
    log "Reached target: poly${POLY} accumulated ${CUM_TU} tu (>=${ORDER_STEP_TU}). Order ladder complete -> chain finished, not resubmitting."
    exit 0
fi

NEW_POLY="$POLY"; NEW_TORDER="$TORDER"; NEW_ORDER_START="$ORDER_START"
if awk -v d="$CUM_TU" -v thr="$ORDER_STEP_TU" 'BEGIN{exit !(d+0 >= thr+0)}'; then
    if   [ "$POLY" = "5" ] && [ "$TORDER" = "2" ]; then NEW_POLY=6; NEW_TORDER=3
    elif [ "$POLY" = "6" ] && [ "$TORDER" = "3" ]; then NEW_POLY=7; NEW_TORDER=3
    fi
    if [ "$NEW_POLY" != "$POLY" ] || [ "$NEW_TORDER" != "$TORDER" ]; then
        NEW_ORDER_START="$LAST_T"   # reset the counter for the new order
        log "Accumulated ${CUM_TU} tu at poly${POLY}/time${TORDER} (this segment ${RUN_TU}; >=${ORDER_STEP_TU}) -> raising order: poly ${POLY}->${NEW_POLY}, time_order ${TORDER}->${NEW_TORDER}; counter reset at t=${LAST_T}."
    else
        log "Accumulated ${CUM_TU} tu (>=${ORDER_STEP_TU}) but order (poly=${POLY:-?}, time=${TORDER:-?}) is already at the top -> keeping settings."
    fi
else
    log "Accumulated ${CUM_TU} tu at poly${POLY}/time${TORDER} (this segment ${RUN_TU}; <${ORDER_STEP_TU}) -> repeating with the SAME settings."
fi

# --- determine the next restart directory ---------------------------------
# dirs are named ${PREFIX}<N>_poly<order>; grab the leading <N> (ignore the
# _poly<order> suffix) to find the highest index so far.
last_idx=$(ls -d "$CHAIN_ROOT/${PREFIX}"[0-9]* 2>/dev/null \
        | sed -E "s#.*/${PREFIX}0*([0-9]+).*#\1#" | sort -n | tail -1)
[ -z "$last_idx" ] && last_idx=0
next_idx=$((last_idx + 1))

if [ "$next_idx" -gt "$MAX_RESTARTS" ]; then
    log "Reached MAX_RESTARTS=$MAX_RESTARTS -> stopping chain (edit the cap to continue)."
    exit 0
fi

# name the dir after the order it will actually run at, e.g. restart3_poly6
NEWDIR="$CHAIN_ROOT/${PREFIX}${next_idx}_poly${NEW_POLY}"
if [ -e "$NEWDIR" ]; then
    log "ERROR: $NEWDIR already exists -> refusing to overwrite. Stopping."
    exit 1
fi
mkdir -p "$NEWDIR"
log "Creating self-contained restart dir: $NEWDIR"

# --- copy the full input set (real copies, NOT symlinks) ------------------
# Inputs only; run outputs (all other field0.*, bdry0.*, output_file_*) are
# intentionally NOT copied. The single last field file is copied below.
shopt -s nullglob
for f in *.nmsh *.case *.f90 *.mod *.smod *.txt neko fritz_slurm.sh slurm_chain.sh chain_restart_field.sh streamwise_slice_h24.csv; do
    cp -p "$f" "$NEWDIR/"
done
# copy the restart field file, keeping its .fXXXXX name (Neko's field reader
# dispatches on the .fNNNNN suffix, so the name must be preserved).
cp -p "$LASTFIELD" "$NEWDIR/"
shopt -u nullglob

# --- point the new case file at the field file & set the clock ------------
NEWCASE="$NEWDIR/$CASE"
# 1) initial_condition.file_name -> last field file
sed -i -E "s#(\"file_name\"[[:space:]]*:[[:space:]]*\")[^\"]*#\1${LASTFIELD}#" "$NEWCASE"
# 2) start_time -> simulation time read from the field header.
#    Only the FIRST "start_time" (the one in the "time" block) is edited; a
#    second one may exist inside a fluid_stats simulation_component and must be
#    left untouched. This relies on the "time" block preceding "simulation_components".
sed -i -E "0,/(\"start_time\"[[:space:]]*:[[:space:]]*)[0-9.eE+-]+/ s##\1${LAST_T}#" "$NEWCASE"
# 3) numerics: step polynomial_order / time_order per the cumulative rule above
sed -i -E "s#(\"polynomial_order\"[[:space:]]*:[[:space:]]*)[0-9]+#\1${NEW_POLY}#" "$NEWCASE"
sed -i -E "s#(\"time_order\"[[:space:]]*:[[:space:]]*)[0-9]+#\1${NEW_TORDER}#" "$NEWCASE"
# 4) carry the cumulative-order counter forward (reset above if the order stepped)
printf '%s\n' "$NEW_ORDER_START" > "$NEWDIR/$ORDER_STATE"

# --- give the new job a descriptive SLURM job name ------------------------
sed -i -E "s/^#SBATCH -J .*/#SBATCH -J R100_deg30_p${NEW_POLY}_${PREFIX}${next_idx}/" "$NEWDIR/$BATCH_SCRIPT" 2>/dev/null || true

# --- submit ---------------------------------------------------------------
log "Submitting $NEWDIR/$BATCH_SCRIPT (restart from field=$LASTFIELD, start_time=$LAST_T, poly=$NEW_POLY, time_order=$NEW_TORDER)"
( cd "$NEWDIR" && sbatch "$BATCH_SCRIPT" )
log "Done."
