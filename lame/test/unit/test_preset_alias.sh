#!/bin/sh
# Checks the filters and the output rate that the --preset aliases set, from
# what lame --verbose reports.
#
# Each alias reads the test input as raw PCM at the rate it encodes at, so no
# build has to resample and the bands are the same in every build:
# - the highpass band of every alias that has one;
# - the lowpass band of every alias that sets its own lowpass.
# Then the output rate: lw on the 44.1 kHz input encodes at 16 kHz in a build
# with libsoxr and keeps 44.1 kHz in one without. An 8 kHz input stays at
# 8 kHz, and --resample wins over the alias.
# Controls: tape reports no highpass, and a --lowpass before or after the
# alias takes the place of the alias' lowpass.
#
# The test prints each line it compares. A line that was not found is empty,
# and an empty line fails the comparison.

set -u

: "${abs_top_builddir:?must be set by the test harness}"
: "${abs_top_srcdir:?must be set by the test harness}"
: "${with_soxr:?must be set by the test harness}"

WORK=./test_preset_alias.dir
SRC=$abs_top_srcdir/testcase.wav

rc=0
die()  { echo "FAIL  $1"; exit 1; }

LAME=$abs_top_builddir/frontend/lame
test -x "$LAME" || LAME=$abs_top_builddir/frontend/lame.exe
test -x "$LAME" || die "no built lame frontend at $abs_top_builddir/frontend -
      the binary this test exists to check was not produced. That is a failure
      and not a skip."
test -f "$SRC" || die "no $SRC to work from"

trap 'rm -rf "$WORK"' EXIT HUP INT TERM
rm -rf "$WORK"; mkdir -p "$WORK" || die "cannot create $WORK"

# report <pattern> <lame options...>: the first line of lame --verbose that
# matches the pattern, with runs of blanks squeezed to one
report() {
    pattern=$1
    shift
    "$LAME" --verbose "$@" "$SRC" "$WORK/out.mp3" > "$WORK/report.txt" 2>&1
    grep -E "$pattern" "$WORK/report.txt" | head -n 1 | tr -s ' '
}

# expect <label> <expected line> <actual line>
expect() {
    if test -n "$3" && test "$2" = "$3"; then
        echo "PASS  $1: $3"
    else
        echo "FAIL  $1: expected '$2', got '$3'"
        rc=1
    fi
}

HP='highpass filter, transition band'
LP='lowpass filter, transition band'
RATE='^Encoding as'

# alias; raw input rate (kHz); highpass filter; highpass band; own lowpass
# band (or -)
while IFS=';' read -r alias rate kind hp lp; do
    expect "$alias: highpass" "Using $kind $HP: $hp" \
        "$(report "$HP" -r -s "$rate" -m m --preset "$alias")"
    if test "$lp" != -; then
        expect "$alias: lowpass" "Using polyphase $LP: $lp" \
            "$(report "$LP" -r -s "$rate" -m m --preset "$alias")"
    fi
done <<EOF
phone;8;MDCT;200 Hz - 250 Hz;3387 Hz - 3484 Hz
phon+;16;MDCT;95 Hz - 145 Hz;7032 Hz - 7226 Hz
lw;16;MDCT;18 Hz - 68 Hz;4452 Hz - 4645 Hz
mw-eu;16;MDCT;18 Hz - 68 Hz;6258 Hz - 6452 Hz
sw;16;MDCT;118 Hz - 168 Hz;4452 Hz - 4645 Hz
mw-us;24;MDCT;18 Hz - 68 Hz;9774 Hz - 10065 Hz
voice;32;MDCT;95 Hz - 145 Hz;-
fm;44.1;MDCT;11 Hz - 41 Hz;-
radio;44.1;MDCT;11 Hz - 41 Hz;-
EOF

# the output rate
if test "$with_soxr" = yes; then
    want="Encoding as 16 kHz"
else
    want="Encoding as 44.1 kHz"
fi
got=$(report "$RATE" --preset lw | sed 's/ kHz.*/ kHz/')
expect "lw on the 44.1 kHz input (with_soxr=$with_soxr): rate" "$want" "$got"
got=$(report "$RATE" -r -s 8 -m m --preset lw | sed 's/ kHz.*/ kHz/')
expect "lw on an 8 kHz input: rate" "Encoding as 8 kHz" "$got"
if test "$with_soxr" = yes; then
    got=$(report "$RATE" --preset lw --resample 22.05 | sed 's/ kHz.*/ kHz/')
    expect "lw --resample 22.05: rate" "Encoding as 22.05 kHz" "$got"
fi

# the highpass without a width: half the cutoff, at most a polyphase band
expect "--highpass 0.1: transition" "Using MDCT $HP: 100 Hz - 150 Hz" \
    "$(report "$HP" -r -s 44.1 --highpass 0.1)"
expect "--highpass 3: transition" "Using MDCT $HP: 3000 Hz - 3689 Hz" \
    "$(report "$HP" -r -s 44.1 --highpass 3)"
expect "--highpass 3 --highpass-width 0.05: transition" "Using MDCT $HP: 3000 Hz - 3050 Hz" \
    "$(report "$HP" -r -s 44.1 --highpass 3 --highpass-width 0.05)"

# controls
"$LAME" --verbose -r -s 44.1 --preset tape "$SRC" "$WORK/out.mp3" > "$WORK/report.txt" 2>&1
if grep -E "$HP" "$WORK/report.txt" > /dev/null; then
    echo "FAIL  tape: reports a highpass: $(grep -E "$HP" "$WORK/report.txt")"
    rc=1
else
    echo "PASS  tape: no highpass"
fi
expect "--lowpass 5 --preset lw: lowpass" "Using polyphase $LP: 4968 Hz - 5161 Hz" \
    "$(report "$LP" -r -s 16 -m m --lowpass 5 --preset lw)"
expect "--preset lw --lowpass 5: lowpass" "Using polyphase $LP: 4968 Hz - 5161 Hz" \
    "$(report "$LP" -r -s 16 -m m --preset lw --lowpass 5)"

exit $rc
