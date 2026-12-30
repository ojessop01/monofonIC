#!/bin/bash
#
# White noise file test for monofonIC (generator = FILE)
#
# Writes the white noise of a regression config with WhiteNoiseOnly = yes, reads it back with
# generator = FILE and DoFixing and DoInversion (which are applied when the file is read), and checks
# that the ICs agree with generating the noise directly with the same settings. With MPI the file is
# read on 2 tasks, so that each task has to read its own slab.
#
# Usage:
#   test_white_noise_file.sh <monofonic_exe> <config_file> <compare_script> <python_exe> <use_mpi> [compare options]
#

set -e

if [ $# -lt 5 ]; then
    echo "Usage: $0 <monofonic_exe> <config_file> <compare_script> <python_exe> <use_mpi> [compare options]"
    exit 1
fi

MONOFONIC_EXE="$1"
CONFIG_FILE="$2"
COMPARE_SCRIPT="$3"
PYTHON_EXE="$4"
USE_MPI="$5"
shift 5
COMPARE_ARGS=("$@")   # e.g. --single-precision

OUTPUT_FILE=$(grep "^filename" "$CONFIG_FILE" | awk '{print $3}')

TEMP_DIR=$(mktemp -d)
trap "rm -rf $TEMP_DIR" EXIT
cd "$TEMP_DIR"

READ_LAUNCHER=""
if [ "$USE_MPI" = "ON" ]; then
    READ_LAUNCHER="mpirun --oversubscribe -np 2"
fi

# run <name> <launcher> <settings>: run the config with the settings appended (they override the
# config's values), keep its output as <name>.hdf5
run() {
    { cat "$CONFIG_FILE"; printf "\n$3\n"; } > "$1.conf"
    if ! $2 "$MONOFONIC_EXE" "$1.conf" > "$1.log" 2>&1; then
        echo "Error: monofonIC failed for $1"
        cat "$1.log"
        exit 1
    fi
    if [ -f "$OUTPUT_FILE" ]; then
        mv "$OUTPUT_FILE" "$1.hdf5"
    fi
}

WRITE='[setup]\nWhiteNoiseOnly = yes\n[output]\nWhiteNoiseFile = white_noise.hdf5'
READ='[random]\ngenerator = FILE\nWhiteNoiseFile = white_noise.hdf5'
FIX='[setup]\nDoFixing = yes\nDoInversion = yes'

echo "Writing the white noise (1 task)"
run write "" "$WRITE"

echo "DoFixing and DoInversion: reading the white noise${READ_LAUNCHER:+ (2 tasks)} vs generating it"
run direct_fix "" "$FIX"
run read_fix "$READ_LAUNCHER" "$READ\n$FIX"
"$PYTHON_EXE" "$COMPARE_SCRIPT" "${COMPARE_ARGS[@]}" direct_fix.hdf5 read_fix.hdf5

echo "White noise file test passed"
