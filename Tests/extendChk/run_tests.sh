#!/usr/bin/env bash
# run_tests.sh — compile and run all extendChk tests (2D serial and MPI)
#
# Usage:  ./run_tests.sh [--no-compile]
#
#   --no-compile   Skip the build step; assume executables already exist in Src/
#
# All test artefacts are written to Tests/extendChk/testrun/. The input is a
# synthetic three-level checkpoint written by make_test_chk.py; check_chk.py
# reads the VisMF data directly and verifies every cell. Python 3 with numpy
# is required. Without mpirun/mpiexec the MPI tests are skipped.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_DIR="$SCRIPT_DIR/../../Src"
RUN_DIR="$SCRIPT_DIR/testrun"
NPROC=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
CHECK="$SCRIPT_DIR/check_chk.py"

COMPILE=true
for arg in "$@"; do
    case "$arg" in
        --no-compile) COMPILE=false ;;
        *) echo "Unknown argument: $arg"; exit 1 ;;
    esac
done

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
BOLD='\033[1m'; NC='\033[0m'
PASS=0; FAIL=0
section() { echo -e "\n${BOLD}=== $* ===${NC}"; }
pass()    { echo -e "  ${GREEN}PASS${NC} $*"; ((PASS++)) || true; }
fail()    { echo -e "  ${RED}FAIL${NC} $*"; ((FAIL++)) || true; }
skip()    { echo -e "  ${YELLOW}SKIP${NC} $*"; }

find_exe() {   # find_exe <glob> [exclude-regex]
    ls "$SRC_DIR"/$1 2>/dev/null | { if [[ -n "${2:-}" ]]; then grep -v "$2"; else cat; fi; } | head -1 || true
}

if command -v mpirun &>/dev/null; then
    MPI_AVAILABLE=true; MPI_CMD=mpirun
elif command -v mpiexec &>/dev/null; then
    MPI_AVAILABLE=true; MPI_CMD=mpiexec
else
    MPI_AVAILABLE=false
fi
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
MPI_FLAGS=""
if $MPI_AVAILABLE && $MPI_CMD --help 2>&1 | grep -q -- "--oversubscribe"; then
    MPI_FLAGS="--oversubscribe"
fi

# ---------------------------------------------------------------------------
# Phase 1 — Build
# ---------------------------------------------------------------------------
section "Phase 1: Build"
BUILD_OPTS="DIM=2 DEBUG=FALSE PRECISION=DOUBLE COMP=gnu -j$NPROC"
build_tool() {   # build_tool <label> <log> <make_args...>
    local label="$1" log="$2"; shift 2
    echo "  Building $label..."
    if make -C "$SRC_DIR" $BUILD_OPTS "$@" > "$SCRIPT_DIR/$log" 2>&1; then
        pass "$label built"
    else
        fail "$label build failed — see $log"
    fi
}
if $COMPILE; then
    build_tool "extendChk (2D serial)" build_serial.log EBASE=extendChk USE_MPI=FALSE USERSuffix=.extendChk
    if $MPI_AVAILABLE; then
        build_tool "extendChk (2D MPI)" build_mpi.log EBASE=extendChk USE_MPI=TRUE USERSuffix=.extendChk
    fi
else
    skip "build (--no-compile)"
fi
EXE=$(find_exe "extendChk2d.gnu*.ex" "MPI")
EXE_MPI=$(find_exe "extendChk2d.gnu.MPI*.ex")
if [[ -z "$EXE" ]]; then
    fail "serial executable not found in $SRC_DIR"
    echo -e "\n${BOLD}Results: $PASS passed, $FAIL failed${NC}"; exit 1
fi

# ---------------------------------------------------------------------------
# Phase 2 — Input checkpoint
# ---------------------------------------------------------------------------
section "Phase 2: Input checkpoint"
rm -rf "$RUN_DIR"; mkdir -p "$RUN_DIR"; cd "$RUN_DIR"
python3 "$SCRIPT_DIR/make_test_chk.py" chk_in > /dev/null && pass "synthetic checkpoint chk_in written"
cp -r chk_in chk_in_ref

# run_case <name> <nadd> <check args> -- <tool args>
run_case() {
    local name="$1" nadd="$2"; shift 2
    local cargs=()
    while [[ "$1" != "--" ]]; do cargs+=("$1"); shift; done; shift
    if "$EXE" infile=chk_in outfile="$name" "$@" > "$name.log" 2>&1; then
        local out
        if out=$(python3 "$CHECK" chk_in "$name" --nadd "$nadd" "${cargs[@]}" 2>&1); then
            pass "$name"
        else
            fail "$name"; echo "$out" | grep FAIL | sed 's/^/        /'
        fi
    else
        fail "$name — tool failed, see testrun/$name.log"
    fi
}

# ---------------------------------------------------------------------------
# Phase 3 — Extensions
# ---------------------------------------------------------------------------
section "Phase 3: Extensions (y: 2.0 = 64 level-0 cells, x: 1.0 = 32 cells)"
run_case t1_hi_extrude_length   32 --dir 1 --side hi --mode extrude   -- new_length=3.0
run_case t2_hi_extrude_fraction 24 --dir 1 --side hi --mode extrude   -- add_fraction=0.3
run_case t3_hi_duplicate_full   64 --dir 1 --side hi --mode duplicate -- mode=duplicate add_fraction=1.0
run_case t4_hi_duplicate_part   32 --dir 1 --side hi --mode duplicate -- mode=duplicate add_fraction=0.5
run_case t5_lo_extrude          16 --dir 1 --side lo --mode extrude   -- side=lo new_length=2.5
run_case t6_lo_duplicate        96 --dir 1 --side lo --mode duplicate -- side=lo mode=duplicate add_fraction=1.5
run_case t7_x_hi_duplicate      32 --dir 0 --side hi --mode duplicate -- dir=0 mode=duplicate add_fraction=1.0 is_per="1 0"
run_case t8_x_lo_extrude         8 --dir 0 --side lo --mode extrude   -- dir=0 side=lo add_fraction=0.25 is_per="0 1"
if diff -r chk_in chk_in_ref > /dev/null; then pass "input checkpoint unchanged"; else fail "input checkpoint modified"; fi

# ---------------------------------------------------------------------------
# Phase 4 — MPI
# ---------------------------------------------------------------------------
section "Phase 4: MPI (4 ranks) equals serial"
if $MPI_AVAILABLE && [[ -n "$EXE_MPI" ]]; then
    for c in "t1_hi_extrude_length:32:1:hi:extrude:new_length=3.0" \
             "t6_lo_duplicate:96:1:lo:duplicate:side=lo mode=duplicate add_fraction=1.5"; do
        IFS=: read -r name nadd dir side mode args <<< "$c"
        # shellcheck disable=SC2086
        if $MPI_CMD $MPI_FLAGS -np 4 "$EXE_MPI" infile=chk_in outfile="${name}_mpi" $args > "${name}_mpi.log" 2>&1 \
           && python3 "$CHECK" chk_in "${name}_mpi" --nadd "$nadd" --dir "$dir" --side "$side" --mode "$mode" --same "$name" > /dev/null 2>&1; then
            pass "${name} with 4 ranks"
        else
            fail "${name} with 4 ranks — see testrun/${name}_mpi.log"
        fi
    done
else
    skip "MPI tests (no mpirun or no MPI executable)"
fi

# ---------------------------------------------------------------------------
# Phase 5 — Invalid input
# ---------------------------------------------------------------------------
section "Phase 5: Invalid input aborts without output"
expect_abort() {   # expect_abort <desc> <outfile> <tool args...>
    local desc="$1" out="$2"; shift 2
    if "$EXE" "$@" > "err_$out.log" 2>&1; then
        fail "$desc — tool did not abort"
    elif [[ -d "$out" ]]; then
        fail "$desc — output written"
    else
        pass "$desc"
    fi
}
expect_abort "new_length and add_fraction"  e1 infile=chk_in outfile=e1 new_length=3 add_fraction=0.5
expect_abort "no size given"                e2 infile=chk_in outfile=e2
expect_abort "new_length shrinks"           e3 infile=chk_in outfile=e3 new_length=1.5
expect_abort "side=mid"                     e4 infile=chk_in outfile=e4 side=mid add_fraction=0.5
expect_abort "mode=copy"                    e5 infile=chk_in outfile=e5 mode=copy add_fraction=0.5
expect_abort "missing infile"               e6 infile=no_such_chk outfile=e6 add_fraction=0.5
python3 "$SCRIPT_DIR/make_test_chk.py" chk_eb --eb > /dev/null
expect_abort "checkpoint of an EB build"    e7 infile=chk_eb outfile=e7 add_fraction=0.5
if "$EXE" infile=chk_in outfile=chk_in add_fraction=0.5 > err_same.log 2>&1; then
    fail "outfile = infile — tool did not abort"
elif diff -r chk_in chk_in_ref > /dev/null; then
    pass "outfile = infile aborts, input unchanged"
else
    fail "outfile = infile modified the input"
fi

echo -e "\n${BOLD}Results: $PASS passed, $FAIL failed${NC}"
[[ $FAIL -eq 0 ]]
