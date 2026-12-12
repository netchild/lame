#!/bin/sh
# Checks the sample rate and the length of what lame encodes where the input
# has to be resampled.
#
# The inputs are raw silence, so they need no generator. Each encode is
# decoded again, and the rate and the sample count in the decoded WAVE header
# are compared with the expected values:
# - 8 kHz to 48 kHz, which the frontend resamples, more than 2 times up;
# - 8 kHz to 16 kHz, which the library resamples, exactly 2 times up;
# - 3 kHz with the rate left to lame, which goes to 8 kHz;
# - two 8 kHz files to 48 kHz with --nogap, for the rate only.
# The encodes use 64 kbps. At the lowest bitrates a frame has no room for the
# tag that gives the decoder the encoder's delay and padding, and the decoded
# length is then longer than the input.
# A build without libsoxr does not resample. It must reject each of these
# encodes with a message that says so.
# A build without a decoder cannot read the encodes back. It checks only that
# each encode succeeds, and then reports a skip.
#
# The test prints each value it compares. A value that could not be read is
# empty, and an empty value fails the comparison.

set -u

: "${abs_top_builddir:?must be set by the test harness}"
: "${with_soxr:?must be set by the test harness}"

WORK=./test_resample_rates.dir

rc=0
undecoded=no
ok()   { echo "PASS  $1"; }
bad()  { echo "FAIL  $1"; rc=1; }
die()  { echo "FAIL  $1"; exit 1; }

LAME=$abs_top_builddir/frontend/lame
test -x "$LAME" || LAME=$abs_top_builddir/frontend/lame.exe
test -x "$LAME" || die "no built lame frontend at $abs_top_builddir/frontend -
      the binary this test exists to check was not produced. That is a failure
      and not a skip."

trap 'rm -rf "$WORK"' EXIT HUP INT TERM
rm -rf "$WORK"; mkdir -p "$WORK" || die "cannot create $WORK"

# silence <file> <samples>: writes that many 16 bit mono samples of silence
silence() {
    dd if=/dev/zero of="$1" bs=2 count="$2" 2>/dev/null || die "cannot write $1"
}

# header_u32 <file> <offset>: the little-endian 32 bit value at <offset>
header_u32() {
    od -An -tu1 -j"$2" -N4 "$1" 2>/dev/null \
        | awk '{ print $1 + 256 * ($2 + 256 * ($3 + 256 * $4)) }'
}

# Can this build decode? An 8 kHz encode needs no resampling, so it works
# with and without libsoxr; decoding it needs a decoder compiled in.
with_decoder=no
silence "$WORK/probe.raw" 8000
if "$LAME" --quiet -b 64 -r -s 8 -m m "$WORK/probe.raw" "$WORK/probe.mp3" >/dev/null 2>&1 &&
    "$LAME" --quiet --decode "$WORK/probe.mp3" "$WORK/probe.wav" >/dev/null 2>&1; then
    with_decoder=yes
fi

# check <label> <mp3> <rate> <samples>: decodes <mp3> and compares the rate
# and the number of samples in the decoded WAVE header
check() {
    if test "$with_decoder" = no; then
        ok "$1: lame exited 0"
        undecoded=yes
        return
    fi
    if ! "$LAME" --quiet --decode "$2" "$2.wav" >/dev/null 2>&1; then
        bad "$1: $2 does not decode"
        return
    fi
    got_rate=$(header_u32 "$2.wav" 24)
    got_bytes=$(header_u32 "$2.wav" 40)
    got_samples=
    test -n "$got_bytes" && got_samples=$((got_bytes / 2))
    if test "$got_rate" = "$3"; then
        ok "$1: rate $got_rate"
    else
        bad "$1: rate '$got_rate', expected $3"
    fi
    if test "$got_samples" = "$4"; then
        ok "$1: $got_samples samples"
    else
        bad "$1: '$got_samples' samples, expected $4"
    fi
}

# encode <label> <expected rate> <expected samples> <lame options...>
encode() {
    label=$1; rate=$2; samples=$3; shift 3
    out="$WORK/$(echo "$label" | tr -c 'a-z0-9\n' '_').mp3"
    "$LAME" "$@" "$out" >"$WORK/out.txt" 2>&1
    status=$?
    if test "$with_soxr" = yes; then
        if test "$status" -ne 0; then
            bad "$label: lame exited $status:
$(cat "$WORK/out.txt")"
            return
        fi
        check "$label" "$out" "$rate" "$samples"
    elif test "$status" -ne 0 && grep -q "built without libsoxr" "$WORK/out.txt"; then
        ok "$label: rejected by a build without libsoxr"
    else
        bad "$label: a build without libsoxr exited $status, and printed:
$(cat "$WORK/out.txt")"
    fi
}

silence "$WORK/8k.raw" 8000
silence "$WORK/3k.raw" 3000
silence "$WORK/8k-a.raw" 3000
silence "$WORK/8k-b.raw" 5000

encode "8 kHz to 48 kHz" 48000 48000 -b 64 -r -s 8 -m m --resample 48 "$WORK/8k.raw"
encode "8 kHz to 16 kHz" 16000 16000 -b 64 -r -s 8 -m m --resample 16 "$WORK/8k.raw"
encode "3 kHz to the rate lame chooses" 8000 8000 -b 64 -r -s 3 -m m "$WORK/3k.raw"

# The frontend's message names the rates it resamples between.
if test "$with_soxr" = yes; then
    "$LAME" -b 64 -r -s 8 -m m --resample 48 "$WORK/8k.raw" "$WORK/msg.mp3" >"$WORK/out.txt" 2>&1
    if grep -q "Resampling:  input 8 kHz  output 48 kHz" "$WORK/out.txt"; then
        ok "8 kHz to 48 kHz: lame names the rates"
    else
        bad "8 kHz to 48 kHz: no message with the rates in:
$(cat "$WORK/out.txt")"
    fi
fi

# --nogap: both outputs are at the output rate
"$LAME" --quiet -b 64 -r -s 8 -m m --resample 48 --nogap "$WORK/8k-a.raw" "$WORK/8k-b.raw" \
    >"$WORK/out.txt" 2>&1
status=$?
if test "$with_soxr" = yes; then
    if test "$status" -ne 0; then
        bad "--nogap 8 kHz to 48 kHz: lame exited $status:
$(cat "$WORK/out.txt")"
    elif test "$with_decoder" = no; then
        ok "--nogap 8 kHz to 48 kHz: lame exited 0"
        undecoded=yes
    else
        for f in "$WORK/8k-a.mp3" "$WORK/8k-b.mp3"; do
            if ! "$LAME" --quiet --decode "$f" "$f.wav" >/dev/null 2>&1; then
                bad "--nogap 8 kHz to 48 kHz: $f does not decode"
                continue
            fi
            got_rate=$(header_u32 "$f.wav" 24)
            if test "$got_rate" = 48000; then
                ok "--nogap 8 kHz to 48 kHz: $f at rate $got_rate"
            else
                bad "--nogap 8 kHz to 48 kHz: $f at rate '$got_rate', expected 48000"
            fi
        done
    fi
elif test "$status" -ne 0 && grep -q "built without libsoxr" "$WORK/out.txt"; then
    ok "--nogap 8 kHz to 48 kHz: rejected by a build without libsoxr"
else
    bad "--nogap 8 kHz to 48 kHz: a build without libsoxr exited $status, and printed:
$(cat "$WORK/out.txt")"
fi

if test "$rc" -eq 0 && test "$undecoded" = yes; then
    echo "SKIP  this build has no decoder, so the rate and the length of the
      encodes were not read back"
    exit 77
fi
exit $rc
