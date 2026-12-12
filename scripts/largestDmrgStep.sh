#!/usr/bin/env bash
# Print the DMRG step with the longest elapsed interval in a DMRG++ .cout file.

set -euo pipefail

if (( $# != 1 )); then
    printf 'Usage: %s <runFor*.cout>\n' "$0" >&2
    exit 2
fi

if [[ ! -r $1 ]]; then
    printf 'Cannot read .cout file: %s\n' "$1" >&2
    exit 2
fi

awk '
function timestamp(line, value) {
    value = line
    sub(/.*\[/, "", value)
    sub(/\].*/, "", value)
    return value + 0
}

/^[^ ]+ \[[0-9.]+\]:/ {
    currentTime = timestamp($0)
    haveTimestamp = 1
}

/^LeftRightSuper \[[0-9.]+\]:/ {
    if (haveStep) {
        elapsed = currentTime - stepTime
        if (!haveLargest || elapsed > largest) {
            largest = elapsed
            largestStep = step
            haveLargest = 1
        }
    }

    stepTime = currentTime
    step = $0
    haveStep = 1
}

END {
    if (!haveStep) {
        exit 1
    }

    if (haveTimestamp) {
        elapsed = currentTime - stepTime
        if (!haveLargest || elapsed > largest) {
            largest = elapsed
            largestStep = step
            haveLargest = 1
        }
    }

    if (haveLargest) {
        printf "%.3f seconds: %s\n", largest, largestStep
    }
}
' "$1"
