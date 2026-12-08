#!/usr/bin/env bash
# run_tests.sh — compile and run the isosurface tests (2D and 3D, serial and MPI)
#
# Usage:  ./run_tests.sh [--no-compile]
#
#   --no-compile   Skip the build step; assume executables already exist in Src/
#
# Iso lines and surfaces that cross periodic boundaries are measured against a
# reference taken without periodicity, see TESTING.md.  All test artefacts are
# written to Tests/isosurface/testrun/ so the source tree stays clean.  Python 3
# is required (check_mef.py).  ISO2D and ISO3D may be set to test other
# isosurface executables.  The MPI phase is skipped when mpicxx or mpirun is
# missing; MPIRUN may be set to another launcher (default: mpirun, with
# --oversubscribe for Open MPI).

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_DIR="$SCRIPT_DIR/../../Src"
RUN_DIR="$SCRIPT_DIR/testrun"
NPROC=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
CHECK="python3 $SCRIPT_DIR/check_mef.py"

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
COMPILE=true
for arg in "$@"; do
    case "$arg" in
        --no-compile) COMPILE=false ;;
        *) echo "Unknown argument: $arg"; exit 1 ;;
    esac
done

# ---------------------------------------------------------------------------
# Terminal colours
# ---------------------------------------------------------------------------
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
BOLD='\033[1m'; NC='\033[0m'

PASS=0; FAIL=0

section() { echo -e "\n${BOLD}=== $* ===${NC}"; }
pass()    { echo -e "  ${GREEN}PASS${NC} $*"; ((PASS++)) || true; }
fail()    { echo -e "  ${RED}FAIL${NC} $*"; ((FAIL++)) || true; }
skip()    { echo -e "  ${YELLOW}SKIP${NC} $*"; }

# The answers, derived in TESTING.md:
#   L_exact = length of the closed line cos(2 pi x) cos(2 pi y) = 0.5
#   periodic 2D: two lines congruent to the reference line   -> 2 L_ref
#   periodic 3D: the 2D lines extruded over z in [0, 0.25]     -> 0.5 L_ref
L_EXACT=1.0810133978566598
DX=0.015625   # finest cell size in all tests

# ---------------------------------------------------------------------------
# Assertion helpers
# ---------------------------------------------------------------------------
check_file() {   # check_file <desc> <path>
    if [[ -f "$2" ]]; then pass "$1"; else fail "$1 — missing: $2"; fi
}

# measure_ok <desc> <mef> <expected> <rtol> <check_mef.py domain args...>
# Measure, node and edge checks of check_mef.py.
measure_ok() {
    local desc="$1" mef="$2" exp="$3" rtol="$4" out; shift 4
    if [[ ! -f "$mef" ]]; then fail "$desc — missing: $mef"; return; fi
    if out=$($CHECK "$mef" "$@" --dx "$DX" --expect "$exp" --rtol "$rtol"); then
        pass "$desc  ($(echo "$out" | tr '\n' ';' | sed 's/;$//; s/;/; /g'))"
    else
        fail "$desc — $(echo "$out" | tr '\n' ';' | sed 's/;$//; s/;/; /g')"
    fi
}

# area_ok <desc> <log> <expected> <rtol>: the area printed by computeArea
area_ok() {
    local desc="$1" log="$2" exp="$3" rtol="$4" a
    a=$(awk '/^Total area = / { print $4 }' "$log")
    if [[ -n "$a" ]] && awk -v a="$a" -v e="$exp" -v t="$rtol" \
        'BEGIN { d = (a - e) / e; if (d < 0) d = -d; exit !(d <= t) }'; then
        pass "$desc  (Total area = $a)"
    else
        fail "$desc — Total area = ${a:-missing}, expected $exp"
    fi
}

# iso <log/outfile base> <exe> <plotfile> <is_per...>
iso() {
    local base="$1" exe="$2" plt="$3"; shift 3
    "$exe" infile="$plt" isoCompName=c isoVal=0.5 computeArea=1 writeSurf=1 \
        surfFormat=MEF outfile_base="$base" is_per="$*" > "$base.log" 2>&1
}

find_exe() {   # find_exe <glob>
    ls "$SRC_DIR"/$1 2>/dev/null | head -1 || true
}

# ---------------------------------------------------------------------------
# Phase 1 — Build
# ---------------------------------------------------------------------------
section "Phase 1: Build"

BUILD_OPTS="DEBUG=FALSE PRECISION=DOUBLE COMP=gnu -j$NPROC"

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
    build_tool "generateTestPlt 2D" build_genPlt2d.log \
        EBASE=generateTestPlt DIM=2 USE_MPI=FALSE
    build_tool "generateTestPlt 3D" build_genPlt3d.log \
        EBASE=generateTestPlt DIM=3 USE_MPI=FALSE
    build_tool "isosurface 2D" build_iso2d.log \
        EBASE=isosurface DIM=2 USE_MPI=FALSE
    build_tool "isosurface 3D" build_iso3d.log \
        EBASE=isosurface DIM=3 USE_MPI=FALSE
    build_tool "binMEF 2D" build_binMEF2d.log \
        EBASE=binMEF DIM=2 USE_MPI=FALSE
    build_tool "binMEF 3D" build_binMEF3d.log \
        EBASE=binMEF DIM=3 USE_MPI=FALSE
    if command -v mpicxx > /dev/null && command -v mpirun > /dev/null; then
        build_tool "isosurface 2D (MPI)" build_iso2d_mpi.log \
            EBASE=isosurface DIM=2 USE_MPI=TRUE
        build_tool "isosurface 3D (MPI)" build_iso3d_mpi.log \
            EBASE=isosurface DIM=3 USE_MPI=TRUE
    fi
else
    skip "Build skipped (--no-compile)"
fi

GEN2D=$(find_exe "generateTestPlt2d.gnu.ex")
GEN3D=$(find_exe "generateTestPlt3d.gnu.ex")
ISO2D=${ISO2D:-$(find_exe "isosurface2d.gnu.ex")}
ISO3D=${ISO3D:-$(find_exe "isosurface3d.gnu.ex")}
BIN2D=$(find_exe "binMEF2d.gnu.ex")
BIN3D=$(find_exe "binMEF3d.gnu.ex")
ISO2D_MPI=$(find_exe "isosurface2d.gnu.MPI.ex")
ISO3D_MPI=$(find_exe "isosurface3d.gnu.MPI.ex")

check_file "generateTestPlt 2D" "$GEN2D"
check_file "generateTestPlt 3D" "$GEN3D"
check_file "isosurface 2D"      "$ISO2D"
check_file "isosurface 3D"      "$ISO3D"
check_file "binMEF 2D"          "$BIN2D"
check_file "binMEF 3D"          "$BIN3D"

# ---------------------------------------------------------------------------
# Phase 2 — Test plotfiles
# ---------------------------------------------------------------------------
section "Phase 2: Test plotfiles"

rm -rf "$RUN_DIR"
mkdir -p "$RUN_DIR"
cd "$RUN_DIR"

for name in ref_2d per_2d per_amr_2d snap_2d; do
    "$GEN2D" "$SCRIPT_DIR/gen_$name.inp" > "gen_$name.log" 2>&1 || true
    check_file "plt_iso_$name" "plt_iso_$name/Header"
done
for name in per_3d per_amr_3d snap_3d; do
    "$GEN3D" "$SCRIPT_DIR/gen_$name.inp" > "gen_$name.log" 2>&1 || true
    check_file "plt_iso_$name" "plt_iso_$name/Header"
done

# ---------------------------------------------------------------------------
# Phase 3 — Reference line without periodicity
# ---------------------------------------------------------------------------
section "Phase 3: Reference iso line (non-periodic window)"

iso ref_2d "$ISO2D" plt_iso_ref_2d 0 0 || fail "isosurface on plt_iso_ref_2d failed"
L_REF=$($CHECK ref_2d.mef --lo 0.25 0.25 --hi 0.75 0.75 --periodic 0 0 --dx "$DX" \
        | awk '/^measure/ { print $3 }')
echo "  L_ref = $L_REF"
# Marching squares cuts chords: L_ref is slightly shorter than the exact line
measure_ok "Reference line within 0.2% of the exact length" ref_2d.mef \
    "$L_EXACT" 2e-3 --lo 0.25 0.25 --hi 0.75 0.75 --periodic 0 0

TWO_L=$(awk -v l="$L_REF" 'BEGIN { printf "%.17g", 2 * l }')
EXTRUDED=$(awk -v l="$L_REF" 'BEGIN { printf "%.17g", 0.5 * l }')

# ---------------------------------------------------------------------------
# Phase 4 — Periodic iso lines (2D)
# ---------------------------------------------------------------------------
section "Phase 4: Periodic iso lines (2D)"

for name in per_2d per_amr_2d; do
    iso "$name" "$ISO2D" "plt_iso_$name" 1 1 || fail "isosurface on plt_iso_$name failed"
    measure_ok "$name: two lines of length L_ref" "$name.mef" "$TWO_L" 1e-9 \
        --lo 0 0 --hi 1 1 --periodic 1 1
    area_ok "$name: computeArea" "$name.log" "$TWO_L" 1e-8
done

# ---------------------------------------------------------------------------
# Phase 5 — Periodic iso surfaces (3D)
# ---------------------------------------------------------------------------
section "Phase 5: Periodic iso surfaces (3D)"

for name in per_3d per_amr_3d; do
    iso "$name" "$ISO3D" "plt_iso_$name" 1 1 1 || fail "isosurface on plt_iso_$name failed"
    measure_ok "$name: lines of length 2 L_ref times 0.25" "$name.mef" "$EXTRUDED" 1e-9 \
        --lo 0 0 0 --hi 1 1 0.25 --periodic 1 1 1
    area_ok "$name: computeArea" "$name.log" "$EXTRUDED" 1e-8
done

# ---------------------------------------------------------------------------
# Phase 6 — Run-time surface check
# ---------------------------------------------------------------------------
section "Phase 6: isosurface surface check (edge lengths)"

# isosurface warns on stderr when an element edge is longer than a cell
for name in ref_2d per_2d per_amr_2d per_3d per_amr_3d; do
    if [[ ! -f "$name.log" ]]; then
        fail "$name: no isosurface log"
    elif grep -q "WARNING: surface check" "$name.log"; then
        fail "$name: $(grep -A1 'WARNING: surface check' "$name.log" | tr '\n' ' ')"
    else
        pass "$name: no over-long element edges reported"
    fi
done

# ---------------------------------------------------------------------------
# Phase 7 — binMEF on periodic surfaces
# ---------------------------------------------------------------------------
section "Phase 7: binMEF on periodic iso lines and surfaces"

# binmef_ok <desc> <log> <expected> <rtol>: binMEF prints
#   "Total <measure> of this surface: <total> (sum of bins: <sum>)"
# Both must match: the total measures every element in the minimum image, the
# sum checks that the pieces cut at bin and periodic boundaries add up.
binmef_ok() {
    local desc="$1" log="$2" exp="$3" rtol="$4" tot sum
    tot=$(sed -n 's/^Total [a-z]* of this surface: \([^ ]*\) .*/\1/p' "$log")
    sum=$(sed -n 's/.*(sum of bins: \([^)]*\)).*/\1/p' "$log")
    if [[ -n "$tot" && -n "$sum" ]] && awk -v a="$tot" -v b="$sum" -v e="$exp" -v t="$rtol" \
        'BEGIN { d = (a - e) / e; f = (b - e) / e; if (d < 0) d = -d; if (f < 0) f = -f;
                 exit !(d <= t && f <= t) }'; then
        pass "$desc  (total = $tot, sum of bins = $sum)"
    else
        fail "$desc — total = ${tot:-missing}, sum of bins = ${sum:-missing}, expected $exp"
    fi
}

# 7 and 5 bins do not line up with the cells, so elements are cut at bin
# boundaries as well as at the periodic seam
for name in per_2d per_amr_2d; do
    "$BIN2D" infile="$name.mef" binComps="0 1" binMin="0 0" binMax="1 1" nBins="7 5" \
        is_per="1 1" prob_lo="0 0" prob_hi="1 1" > "binMEF_$name.log" 2>&1 \
        || fail "binMEF on $name.mef failed"
    binmef_ok "$name: binned length is 2 L_ref" "binMEF_$name.log" "$TWO_L" 1e-9
done
for name in per_3d per_amr_3d; do
    "$BIN3D" infile="$name.mef" binComps="0 1" binMin="0 0" binMax="1 1" nBins="7 5" \
        is_per="1 1 1" prob_lo="0 0 0" prob_hi="1 1 0.25" > "binMEF_$name.log" 2>&1 \
        || fail "binMEF on $name.mef failed"
    binmef_ok "$name: binned area is 2 L_ref times 0.25" "binMEF_$name.log" "$EXTRUDED" 1e-9
done

# ---------------------------------------------------------------------------
# Phase 8 — MPI: the surface must not depend on the number of ranks
# ---------------------------------------------------------------------------
section "Phase 8: isosurface with MPI (1-4 ranks)"

# counts_of <mef> <check_mef.py domain args...>: "elements = N, nodes = M"
counts_of() {
    local mef="$1"; shift
    $CHECK "$mef" "$@" --dx "$DX" | sed -n 's/^\(elements = [0-9]*, nodes = [0-9]*\).*/\1/p'
}

MPIRUN=${MPIRUN:-mpirun}
if ! command -v "${MPIRUN%% *}" > /dev/null; then
    skip "MPI phase: $MPIRUN not found"
elif [[ -z "$ISO2D_MPI" || -z "$ISO3D_MPI" ]]; then
    skip "MPI phase: MPI isosurface executables not built"
else
    MPI_FLAGS=""
    if $MPIRUN --version 2>&1 | grep -q "Open MPI"; then
        MPI_FLAGS="--oversubscribe"
    fi
    for name in per_2d per_amr_2d per_3d per_amr_3d; do
        if [[ "$name" == *_2d ]]; then
            exe="$ISO2D_MPI"; exp="$TWO_L"; per="1 1"
            dom=(--lo 0 0 --hi 1 1 --periodic 1 1)
        else
            exe="$ISO3D_MPI"; exp="$EXTRUDED"; per="1 1 1"
            dom=(--lo 0 0 0 --hi 1 1 0.25 --periodic 1 1 1)
        fi
        serial=$(counts_of "$name.mef" "${dom[@]}")
        for np in 1 2 3 4; do
            base="${name}_np$np"
            # shellcheck disable=SC2086
            if ! $MPIRUN $MPI_FLAGS -np "$np" "$exe" infile="plt_iso_$name" \
                isoCompName=c isoVal=0.5 computeArea=1 writeSurf=1 surfFormat=MEF \
                outfile_base="$base" is_per="$per" > "$base.log" 2>&1; then
                fail "$name, $np rank(s): isosurface failed — see testrun/$base.log"
                continue
            fi
            measure_ok "$name, $np rank(s): measure" "$base.mef" "$exp" 1e-9 "${dom[@]}"
            area_ok "$name, $np rank(s): computeArea" "$base.log" "$exp" 1e-8
            counts=$(counts_of "$base.mef" "${dom[@]}")
            if [[ -n "$serial" && "$counts" == "$serial" ]]; then
                pass "$name, $np rank(s): same elements and nodes as serial ($counts)"
            else
                fail "$name, $np rank(s): ${counts:-no counts}, serial: ${serial:-no counts}"
            fi
        done
    done
fi

# ---------------------------------------------------------------------------
# Phase 9 — Distance function across periodic boundaries
# ---------------------------------------------------------------------------
section "Phase 9: distance function (build_distance_function, 3D)"

# Next to the surface |distance| is at most a cell diagonal, also at the
# periodic faces (needs numpy)
CELL_DIAG=$(awk -v dx="$DX" 'BEGIN { printf "%.17g", 1.0001 * sqrt(3) * dx }')
if ! python3 -c "import numpy" 2> /dev/null; then
    skip "distance function: numpy not available"
else
    if "$ISO3D" infile=plt_iso_per_3d isoCompName=c isoVal=0.5 is_per="1 1 1" \
        build_distance_function=1 dmax=0.1 writeSurf=0 \
        distance.outfile=sdf_per_3d > sdf_per_3d.log 2>&1; then
        if out=$(python3 "$SCRIPT_DIR/check_sdf.py" sdf_per_3d --tol "$CELL_DIAG"); then
            pass "per_3d: distance next to the surface  ($out)"
        else
            fail "per_3d: distance next to the surface — $out"
        fi
    else
        fail "per_3d: isosurface with build_distance_function failed — see testrun/sdf_per_3d.log"
    fi
fi

# ---------------------------------------------------------------------------
# Phase 10 — Nodes snapped to a cell centre next to the periodic seam
# ---------------------------------------------------------------------------
section "Phase 10: iso value equal to a cell value next to the periodic seam"

# The field peaks at exactly isoVal = 1 in column 0, so every node snaps to a
# cell centre there, from column 1 and across the seam from column 47. Each
# such point must become one node: check_mef.py fails on coincident nodes, on
# nodes outside the domain and on long edges (see TESTING.md).
SNAP_DX=0.0020833333333333333   # 0.1 / 48
for name in snap_2d snap_3d; do
    if [[ "$name" == *_2d ]]; then
        exe="$ISO2D"; per="1 1"; dom=(--lo 0 0 --hi 0.1 0.1 --periodic 1 1)
    else
        exe="$ISO3D"; per="1 1 1"; dom=(--lo 0 0 0 --hi 0.1 0.1 0.025 --periodic 1 1 1)
    fi
    if ! "$exe" infile="plt_iso_$name" isoCompName=c isoVal=1 writeSurf=1 \
        surfFormat=MEF outfile_base="$name" is_per="$per" > "$name.log" 2>&1; then
        fail "$name: isosurface failed — see testrun/$name.log"
        continue
    fi
    if out=$($CHECK "$name.mef" "${dom[@]}" --dx "$SNAP_DX"); then
        pass "$name: one node per snapped cell centre  ($(echo "$out" | tr '\n' ';' | sed 's/;$//; s/;/; /g'))"
    else
        fail "$name: $(echo "$out" | tr '\n' ';' | sed 's/;$//; s/;/; /g')"
    fi
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
TOTAL=$((PASS + FAIL))
echo ""
echo -e "${BOLD}Results: ${GREEN}$PASS${NC}${BOLD}/$TOTAL passed${NC}"
if (( FAIL > 0 )); then
    echo -e "${RED}$FAIL test(s) failed.${NC}"
    exit 1
else
    echo -e "${GREEN}All tests passed.${NC}"
fi
