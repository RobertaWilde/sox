#!/bin/sh
# Regression tests for the transientstretch effect.
#
# Covers the required boundaries: no transient material, transient-dense
# material, factor == 1, and a transient in the first frame.  It also checks
# the required frame/strength/protection-window/method table order and the
# 10-minute, 6-second performance budget.

SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ -z "${SOX:-}" ]; then
  if [ -x "$SCRIPT_DIR/../src/sox" ]; then
    SOX=$SCRIPT_DIR/../src/sox
  elif [ -x "$SCRIPT_DIR/../sox" ]; then
    SOX=$SCRIPT_DIR/../sox
  else
    SOX=sox
  fi
fi
HARNESS=${TRANSIENT_HARNESS:-$SCRIPT_DIR/transientstretch_harness}
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
fail=0

check() {
  if test "$1" = "$2"; then
    echo "ok     $3"
  else
    echo "*FAIL* $3 (got '$1', expected '$2')"
    fail=1
  fi
}

contains() {
  if printf '%s' "$2" | grep -F -q -- "$1"; then
    echo "ok     $3"
  else
    echo "*FAIL* $3 (output missing '$1')"
    fail=1
  fi
}

summary_value() {
  printf '%s\n' "$2" | awk -v key="$1" 'index($0, key) == 1 { print $NF; exit }'
}

count_matches() {
  printf '%s\n' "$2" | grep -E "$1" | wc -l | awk '{print $1}'
}

cd "$workdir" || exit 1

# A 100 ms mono 48 kHz raw file containing one full-scale impulse at
# sample zero and digital silence thereafter.  Wrapping it in WAV gives a
# deterministic first-frame transient fixture.
printf '\377\177' > click100.raw
head -c 9598 /dev/zero >> click100.raw
"$SOX" -r 48000 -e signed -b 16 -c 1 click100.raw click100.wav >/dev/null 2>&1
check "$(stat -c%s click100.wav 2>/dev/null || echo 0)" 9644 \
    "first-frame click fixture is 100 ms WAV"

# No transient material: a steady 440 Hz tone must produce zero event rows,
# while the required four-column plan table is still printed.
"$SOX" -n -r 48000 -c 1 -b 16 none.wav \
    synth 2 sine 440 vol 0.2 >/dev/null 2>&1
none_err=$("$SOX" none.wav -n transientstretch 0.8 2>&1)
contains "Transient protection plan (before stretching)" "$none_err" \
    "plan marker is printed before stretching"
contains "帧 Frame | 瞬态强度 Strength | 保护窗 Protect(ms) | 处理方式 Method" \
    "$none_err" "table has frame/strength/window/method columns"
check "$(summary_value 'Detected transient frames' "$none_err")" 0 \
    "steady tone has no detected transient frames"
contains "no transient frames detected" "$none_err" \
    "no-transient case reports an empty plan"
check "$(summary_value 'Transient retention' "$none_err")" 100.00% \
    "no-transient reference retention is 100%"

# First-frame transient at factor 0.8: output duration is 100 ms / 0.8 =
# 125 ms and the strong 90 ms anchor window is copied sample-for-sample.
"$SOX" -D click100.wav first.out.wav transientstretch 0.8 \
    >/dev/null 2>first.err
first_rc=$?
first_err=$(cat first.err)
check "$first_rc" 0 "first-frame transient stretch succeeds"
if printf '%s' "$first_err" |
    grep -Eq '^[[:space:]]+1[[:space:]]+1\.000[[:space:]]+90\.0[[:space:]]+hard-copy'; then
  echo "ok     first frame row is strength 1.000, 90 ms hard copy"
else
  echo "*FAIL* first frame plan row not found"
  fail=1
fi
check "$(summary_value 'Detected transient frames' "$first_err")" 1 \
    "first-frame fixture detects one transient"
check "$(summary_value 'Output frames' "$first_err")" 6000 \
    "first-frame output has 6000 frames (125 ms)"
check "$(summary_value 'Transient retention' "$first_err")" 100.00% \
    "first-frame attack retention is 100%"
check "$(stat -c%s first.out.wav 2>/dev/null || echo 0)" 12044 \
    "first-frame output WAV size matches 125 ms"
dd if=click100.wav bs=1 skip=44 count=8640 of=in.head 2>/dev/null
dd if=first.out.wav bs=1 skip=44 count=8640 of=out.head 2>/dev/null
if cmp -s in.head out.head; then
  echo "ok     first 90 ms protection window is sample-exact"
else
  echo "*FAIL* first protection window was altered"
  fail=1
fi
plan_line=$(printf '%s\n' "$first_err" |
    grep -n 'Transient protection plan' | head -1 | cut -d: -f1)
eval_line=$(printf '%s\n' "$first_err" |
    grep -n 'Transient retention evaluation' | head -1 | cut -d: -f1)
if test -n "$plan_line" && test -n "$eval_line" && test "$plan_line" -lt "$eval_line"; then
  echo "ok     plan table is emitted before retention/processing report"
else
  echo "*FAIL* plan table ordering is wrong"
  fail=1
fi

# Dense transients: repeat the 100 ms click 39 times in addition to the
# original, yielding 40 clicks at 100 ms intervals over four seconds.
"$SOX" click100.wav dense.wav repeat 39 >/dev/null 2>&1
"$SOX" dense.wav dense.out.wav transientstretch 0.8 \
    >/dev/null 2>dense.err
dense_rc=$?
dense_err=$(cat dense.err)
check "$dense_rc" 0 "dense transient stretch succeeds"
check "$(count_matches 'hard-copy' "$dense_err")" 40 \
    "dense material produces 40 strong protection rows"
check "$(summary_value 'Detected transient frames' "$dense_err")" 40 \
    "dense material detects all 40 clicks"
check "$(summary_value 'Output frames' "$dense_err")" 240000 \
    "dense output has 240000 frames (5 s)"
check "$(stat -c%s dense.out.wav 2>/dev/null || echo 0)" 480044 \
    "dense output WAV size matches five seconds"
check "$(summary_value 'Strong-transient retention' "$dense_err")" 100.00% \
    "dense strong transients retain full attack energy"

# Extreme density with overlapping strength-sized windows: 200 clicks every
# 20 ms.  The planner caps windows to separate 14 ms attack cores instead of
# merging the whole passage, and the stretched click spacing is scaled.
printf '\377\177' > click20.raw
head -c 1918 /dev/zero >> click20.raw
"$SOX" -r 48000 -e signed -b 16 -c 1 click20.raw click20.wav >/dev/null 2>&1
"$SOX" click20.wav dense20.wav repeat 199 >/dev/null 2>&1
"$SOX" -D dense20.wav dense20.out.wav transientstretch 0.8 \
    >/dev/null 2>dense20.err
dense20_rc=$?
dense20_err=$(cat dense20.err)
check "$dense20_rc" 0 "overlapping dense windows stretch succeeds"
check "$(summary_value 'Detected transient frames' "$dense20_err")" 200 \
    "extremely dense material detects 200 clicks"
check "$(count_matches 'hard-copy' "$dense20_err")" 200 \
    "density-capped clicks remain separate hard anchors"
check "$(summary_value 'Merged protected segments' "$dense20_err")" 0 \
    "density-capped windows do not merge"
check "$(summary_value 'Output frames' "$dense20_err")" 240000 \
    "extremely dense output has 240000 frames"
check "$(summary_value 'Transient retention' "$dense20_err")" 100.00% \
    "density-capped attack retention is 100%"
check "$(stat -c%s dense20.out.wav 2>/dev/null || echo 0)" 480044 \
    "extremely dense output WAV size matches five seconds"

# Factor exactly 1: the effect still analyzes and reports the plan, but the
# audio path is a direct sample copy.  With SoX auto-dither disabled the WAV
# is byte-identical.
"$SOX" -D click100.wav ratio1.out.wav transientstretch 1 \
    >/dev/null 2>ratio1.err
ratio_rc=$?
ratio_err=$(cat ratio1.err)
check "$ratio_rc" 0 "factor 1 processing succeeds"
contains "passthrough / 速度比1原样直通" "$ratio_err" \
    "factor 1 table uses passthrough strategy"
check "$(summary_value 'Output frames' "$ratio_err")" 4800 \
    "factor 1 preserves frame count"
check "$(summary_value 'Transient retention' "$ratio_err")" 100.00% \
    "factor 1 retention is 100%"
if cmp -s click100.wav ratio1.out.wav; then
  echo "ok     factor 1 output is byte-identical with -D"
else
  echo "*FAIL* factor 1 output differs from input"
  fail=1
fi

# The same protection engine is available through the established tempo
# effect via -T; the original WSOLA tempo path remains unchanged.
"$SOX" -D click100.wav tempo-t.out.wav tempo -T 0.8 \
    >/dev/null 2>tempoT.err
tempo_t_rc=$?
tempo_t_err=$(cat tempoT.err)
check "$tempo_t_rc" 0 "tempo -T protected stretch succeeds"
contains "帧 Frame | 瞬态强度 Strength | 保护窗 Protect(ms) | 处理方式 Method" \
    "$tempo_t_err" "tempo -T prints the protection table"
check "$(summary_value 'Output frames' "$tempo_t_err")" 6000 \
    "tempo -T output duration matches factor 0.8"
if cmp -s first.out.wav tempo-t.out.wav; then
  echo "ok     tempo -T and transientstretch produce identical audio"
else
  echo "*FAIL* tempo -T output differs from transientstretch"
  fail=1
fi

"$SOX" -D click100.wav tempo-t1.out.wav tempo -T 1 \
    >/dev/null 2>tempoT1.err
check "$?" 0 "tempo -T factor 1 succeeds"
if cmp -s click100.wav tempo-t1.out.wav; then
  echo "ok     tempo -T factor 1 is byte-identical with -D"
else
  echo "*FAIL* tempo -T factor 1 output differs from input"
  fail=1
fi

"$SOX" click100.wav legacy-tempo.wav tempo 0.8 \
    >/dev/null 2>legacy-tempo.err
check "$?" 0 "legacy tempo WSOLA path still runs"
check "$(stat -c%s legacy-tempo.wav 2>/dev/null || echo 0)" 12044 \
    "legacy tempo still stretches 100 ms to 125 ms"

# C API boundary cases rejected or awkward for the file format layer:
# sample rate zero, a single sample, zero samples, and multichannel input.
if test -x "$HARNESS"; then
  "$HARNESS" >harness.out 2>&1
  harness_rc=$?
  check "$harness_rc" 0 "C API boundary harness passes"
  contains "ok   sample rate 0" "$(cat harness.out)" "sample rate 0 handled"
  contains "ok   single sample" "$(cat harness.out)" "single sample handled"
  contains "ok   zero samples" "$(cat harness.out)" "zero samples handled"
  contains "ok   six channels" "$(cat harness.out)" "six-channel frames handled"
else
  echo "skip   transientstretch_harness not built (run make in test/)"
fi

# Performance gate: ten minutes of 44.1 kHz stereo audio must stretch in
# less than six seconds, excluding fixture generation.
"$SOX" -n -r 44100 -c 2 -b 16 perf10.wav \
    synth 600 sine 440 vol 0.5 >/dev/null 2>&1
perf_generate_rc=$?
check "$perf_generate_rc" 0 "ten-minute performance fixture generated"
start_ms=$(date +%s%N)
"$SOX" perf10.wav -n transientstretch 0.8 >perf.stdout 2>perf.err
perf_rc=$?
end_ms=$(date +%s%N)
elapsed_ms=$(( (end_ms - start_ms) / 1000000 ))
check "$perf_rc" 0 "ten-minute stretch succeeds"
if test "$elapsed_ms" -lt 6000; then
  echo "ok     10-minute stretch took ${elapsed_ms}ms (< 6000ms)"
else
  echo "*FAIL* 10-minute stretch took ${elapsed_ms}ms (>= 6000ms)"
  fail=1
fi

exit "$fail"
