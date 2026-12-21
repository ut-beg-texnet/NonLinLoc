#!/usr/bin/env bash
#
# Control keyword without arguments, e.g. "GTMODE" alone on its line.
#
# Runs each program with each control keyword it reads (taken from the source
# files) alone on its line, with and without a final newline. The program must
# stop with the error "control statement has no arguments: <keyword>"; before,
# it crashed (segfault).
# Needs no input data and takes a few seconds. See tests/README.md.
#
# Exit status: 0 = every case gives the error; non-zero = failure.
#
# Usage:
#   tests/run_test_keyword_no_args.sh
#   NLL_BIN=/path/to/bin tests/run_test_keyword_no_args.sh
#
set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
SRC="${REPO_ROOT}/src"
BIN_DIR="${NLL_BIN:-${REPO_ROOT}/src/bin}"
EXIT_EXPECTED=156    # EXIT_ERROR_MISC (-100) as seen by the shell

WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT
cd "${WORK}" || exit 1

nrun=0
nfail=0

check() { # program, source files with its keywords
    local prog=$1 keywords key end status
    shift
    if [ ! -x "${BIN_DIR}/${prog}" ]; then
        echo "[keyword-no-args] FAIL: ${BIN_DIR}/${prog} not found"
        nfail=$((nfail + 1))
        return
    fi
    keywords=$(cd "${SRC}" && grep -ohE 'strcmp\(param, *"[A-Z0-9_]+"' "$@" | cut -d'"' -f2 | sort -u)
    if [ -z "${keywords}" ]; then
        echo "[keyword-no-args] FAIL: no keywords found for ${prog}"
        nfail=$((nfail + 1))
    fi
    for key in ${keywords}; do
        for end in '\n' ''; do
            printf "CONTROL 1 54321\n${key}${end}" > test.in
            "${BIN_DIR}/${prog}" test.in > out.log 2>&1 < /dev/null
            status=$?
            nrun=$((nrun + 1))
            if [ ${status} -ne ${EXIT_EXPECTED} ] \
                    || ! grep -q "control statement has no arguments: ${key}\$" out.log; then
                echo "[keyword-no-args] FAIL: ${prog} ${key}: exit status ${status}"
                nfail=$((nfail + 1))
            fi
        done
    done
}

check Vel2Grid Vel2Grid1.c velmod.c
check Vel2Grid3D Vel2Grid3D.c
check Grid2Time Grid2Time1.c
check Time2EQ Time2EQ1.c
check Time2Angles Time2Angles1.c
check NLLoc NLLocInput.c
check Loc2ssst Loc2ssst.c
check loc_combine loc_combine.c
check fmm2grid fmm2grid.c
check interface2fmm interface2fmm.c

if [ ${nfail} -ne 0 ]; then
    echo "[keyword-no-args] FAIL: ${nfail} failure(s) in ${nrun} runs"
    exit 1
fi
echo "[keyword-no-args] PASS: all ${nrun} runs stop with an error message"
