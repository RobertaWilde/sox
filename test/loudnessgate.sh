#!/bin/sh
# Regression tests for the loudnessgate effect.
# Covers: all-silence, threshold exactly equal to block loudness, very
# short audio, sample rate 0, absolute/relative/both hit classification,
# and the 1-hour performance budget (2 s for the threshold statistics).

SOX=${SOX:-./sox}
workdir=`mktemp -d`
trap 'rm -rf "$workdir"' EXIT
fail=0

check () {
  if test "$1" = "$2"; then
    echo "ok     $3"
  else
    echo "*FAIL* $3 (got '$1', expected '$2')"
    fail=1
  fi
}

contains () {
  if echo "$2" | grep -F -q -- "$1"; then
    echo "ok     $3"
  else
    echo "*FAIL* $3 (output missing '$1')"
    fail=1
  fi
}

# Match a summary line by its label regardless of field padding.
summary () {
  echo "$2" | awk -v label="$1" '$1 == label {for (i = 2; i < NF; i++) printf "%s ", $i; print $NF; exit}'
}

# Match a summary line by its first two whitespace-separated words.
summary2 () {
  echo "$3" | awk -v a="$1" -v b="$2" '$1 == a && $2 == b {for (i = 3; i < NF; i++) printf "%s ", $i; print $NF; exit}'
}

cd "$workdir" || exit 1

# Very short audio: shorter than one block -> a single partial block.
$SOX -n -r 48000 -c 1 tiny.wav synth 0.05 sine 440 vol 0.5 2>/dev/null
out=`$SOX tiny.wav -n loudnessgate -b 0.1 -t 2>&1`
contains "yes   none (partial)" "$out" "short audio gives one partial block"
check `echo "$out" | grep -c '^ *[0-9]'` 1 "short audio measures one block"

# All-silence (true digital zero): every block is an absolute hit and the
# gated loudness is -inf.
head -c 9600 /dev/zero > zero.raw
out=`$SOX -r 48000 -e signed -b 16 -c 1 zero.raw -n loudnessgate 2>&1`
check "`summary2 "Blocks" "counted" "$out" | awk '{print $NF}'`" 0 "all silence: no counted blocks"
check "`summary "Absolute" "$out" | awk '{print $NF}'`" 1 "all silence: one absolute hit"
contains "-inf" "`summary "Gated" "$out"`" "all silence: gated RMS is -inf"

# Threshold exactly equal to the block loudness counts as a hit (both gates).
$SOX -n -r 48000 -c 1 eq.wav synth 0.1 sine 440 vol 0.1 2>/dev/null
level=`$SOX eq.wav -n loudnessgate -b 0.1 -a -100 -r 0 -t 2>&1 | sed -n 2p | awk '{print $2}'`
out=`$SOX eq.wav -n loudnessgate -b 0.1 -a "$level" -r 0 -t 2>&1`
row=`echo "$out" | sed -n 2p`
check "`echo "$row" | awk '{print $2}'`" "$level" "equal threshold: reported level matches"
check "`echo "$row" | awk '{print $3}'`" "no" "equal threshold: block not counted"
check "`echo "$row" | awk '{print $4}'`" "both" "equal threshold: hits both gates"

# A threshold 1 dB below the block level leaves the block counted.
below=`echo "$level - 1" | bc`
out=`$SOX eq.wav -n loudnessgate -b 0.1 -a "$below" -r -200 2>&1`
check "`summary2 "Blocks" "counted" "$out" | awk '{print $NF}'`" 1 "threshold below loudness leaves block counted"

# Mixed programme: loud blocks counted, quiet blocks silent; gated RMS
# differs from the overall RMS that includes the silence.
$SOX -n -r 48000 -c 2 mix.wav \
  synth 1 sine 440 vol 0.5 : synth 1 sine 440 vol 0.0001 : \
  synth 1 sine 440 vol 0.5 : synth 1 sine 440 vol 0.0001 2>/dev/null
out=`$SOX mix.wav -n loudnessgate -b 1 -t 2>&1`
check `echo "$out" | grep -c 'no   both'` 2 "quiet blocks hit both thresholds"
check `echo "$out" | grep -c 'yes   none'` 2 "loud blocks are counted"
contains "Gated RMS dB                -6.02" "$out" "gated RMS excludes silence"

# Relative-only classification: block above the absolute gate but below the
# gate relative to the loudest block.
$SOX -n -r 48000 -c 1 rel.wav \
  synth 0.3 sine 440 vol 0.5 : synth 0.3 sine 440 vol 0.05 : \
  synth 0.3 sine 440 vol 0.5 2>/dev/null
out=`$SOX rel.wav -n loudnessgate -b 0.3 -a -90 -r -10 2>&1`
contains "Relative hits                   1" "$out" "relative-only hit counted"
contains "Absolute hits                   0" "$out" "relative-only block clears absolute gate"

# Audio passes through unmodified.
$SOX mix.wav copy.wav loudnessgate 2>/dev/null
if cmp -s mix.wav copy.wav; then
  echo "ok     audio is passed through unmodified"
else
  echo "*FAIL* audio modified by loudnessgate"
  fail=1
fi

# Sample rate 0: the effect must not divide by zero.  The WAV format layer
# rejects rate 0, so drive the boundary through the C API instead.
harness=`dirname "$0"`/loudnessgate_harness
if test -x "$harness"; then
  out=`"$harness" 2>&1`
  contains "ok   sample rate 0" "$out" "sample rate 0 handled without crashing"
  contains "ok   single sample" "$out" "very short audio handled via C API"
else
  echo "skip  loudnessgate_harness not built (run make in test/)"
fi

# Performance: one hour of audio must be processed in under 2 seconds.
$SOX -n -r 48000 -c 2 -b 16 hour.wav synth 3600 sine 440 vol 0.5 2>/dev/null
start=`date +%s%N`
$SOX hour.wav -n loudnessgate >/dev/null 2>&1
end=`date +%s%N`
elapsed_ms=`echo "($end - $start) / 1000000" | bc`
if test "$elapsed_ms" -lt 2000; then
  echo "ok     1-hour threshold statistics in ${elapsed_ms}ms (< 2000ms)"
else
  echo "*FAIL* 1-hour run took ${elapsed_ms}ms (>= 2000ms)"
  fail=1
fi

exit $fail
