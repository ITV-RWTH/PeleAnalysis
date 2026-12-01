#!/usr/bin/env bash
# run_tests.sh — compile and run the blendRatio tests
#
# Usage:  ./run_tests.sh [--no-compile]
#
#   --no-compile   Skip the build step; assume executables already exist
#
# blendRatio is built against the PelePhysics grimech30 mechanism (NH3, H2,
# CH4). The constant-composition test plotfiles and their analytical values are
# shared with the computeMixtureFraction suite: its make_inputs.py,
# rename_vars.py and check_plt_value.py are used in place. All artefacts go to
# Tests/blendRatio/testrun/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_DIR="$SCRIPT_DIR/../../Src"
MS_DIR="$SRC_DIR/ModelSpecificAnalysis"
HELPERS="$SCRIPT_DIR/../computeMixtureFraction"
MECH_YAML="$SCRIPT_DIR/../../Submodules/PelePhysics/Mechanisms/grimech30/mechanism.yaml"
RUN_DIR="$SCRIPT_DIR/testrun"
NPROC=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)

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

check_file() { if [[ -f "$2" ]]; then pass "$1"; else fail "$1 — missing: $2"; fi; }
check_dir()  { if [[ -d "$2" ]]; then pass "$1"; else fail "$1 — missing dir: $2"; fi; }
no_dir()     { if [[ ! -d "$2" ]]; then pass "$1"; else fail "$1 — unexpected dir: $2"; fi; }

header_has_var() {   # header_has_var <desc> <plt_dir> <var>
    if grep -qxF "$3" "$2/Header" 2>/dev/null; then pass "$1"
    else fail "$1 — '$3' not found in $2/Header"; fi
}

check_val() {        # check_val <desc> <plt_dir> <var> <expected> [<tol>]
    local out
    if out=$(python3 "$HELPERS/check_plt_value.py" "$2" "$3" "$4" "${5:-1e-10}" 2>&1); then
        pass "$1  ($out)"
    else
        fail "$1 — $out"
    fi
}

expect_abort() {     # expect_abort <desc> <message> <log> <args...>
    local desc="$1" msg="$2" log="$3"; shift 3
    if "$BR" "$@" > "$log" 2>&1; then
        fail "$desc should abort"
    elif grep -q "$msg" "$log"; then
        pass "$desc aborts with message"
    else
        fail "$desc aborted without '$msg'"
    fi
}

# ---------------------------------------------------------------------------
section "Phase 1: Build"
# ---------------------------------------------------------------------------
BUILD_OPTS="DEBUG=FALSE PRECISION=DOUBLE COMP=gnu DIM=3 USE_MPI=FALSE -j$NPROC"
build_tool() {   # build_tool <label> <log> <dir> <make_args...>
    local label="$1" log="$2" dir="$3"; shift 3
    echo "  Building $label..."
    if make -C "$dir" $BUILD_OPTS "$@" > "$SCRIPT_DIR/$log" 2>&1; then
        pass "$label built"
    else
        fail "$label build failed — see $log"
    fi
}
if $COMPILE; then
    build_tool "generateTestPlt 3D" build_genPlt3d.log "$SRC_DIR" EBASE=generateTestPlt
    # The PelePhysics TPL target does not survive "make -C", so cd there.
    echo "  Building SUNDIALS (TPL)..."
    if (cd "$MS_DIR" && make Chemistry_Model=grimech30 TPL) > "$SCRIPT_DIR/build_tpl.log" 2>&1; then
        pass "SUNDIALS (TPL) built"
    else
        fail "SUNDIALS (TPL) build failed — see build_tpl.log"
    fi
    build_tool "blendRatio 3D (grimech30)" build_br3d.log "$MS_DIR" \
        EBASE=blendRatio Chemistry_Model=grimech30
else
    skip "Build skipped (--no-compile)"
fi

GEN3D=$(ls "$SRC_DIR"/generateTestPlt3d.gnu.ex 2>/dev/null | head -1 || true)
BR=$(ls "$MS_DIR"/blendRatio3d.gnu.ex 2>/dev/null | head -1 || true)
check_file "generateTestPlt 3D" "$GEN3D"
check_file "blendRatio 3D" "$BR"
if [[ -z "$GEN3D" || -z "$BR" ]]; then
    echo -e "\n${RED}Executables missing, aborting.${NC}"; exit 1
fi

# ---------------------------------------------------------------------------
section "Phase 2: Generate test plotfiles"
# ---------------------------------------------------------------------------
rm -rf "$RUN_DIR"; mkdir -p "$RUN_DIR"; cd "$RUN_DIR"
python3 "$HELPERS/make_inputs.py" "$MECH_YAML" "$RUN_DIR"
# shellcheck disable=SC1091
source "$RUN_DIR/expected.sh"
for c in nh3h2_fresh nh3h2_burnt blend3_fresh air; do
    "$GEN3D" "gen_$c.inp" > "gen_$c.log" 2>&1
    python3 "$HELPERS/rename_vars.py" "plt_$c" "$MECH_YAML"
    header_has_var "plt_$c has Y(NH3)" "plt_$c" "Y(NH3)"
done

# ---------------------------------------------------------------------------
section "Phase 3: NH3/H2 = 0.6/0.4 in fresh gas"
# ---------------------------------------------------------------------------
"$BR" infile=plt_nh3h2_fresh fuelNames=H2 NH3 > t_nh3h2.log 2>&1 || true
out=plt_nh3h2_fresh_blendRatio
check_dir "output (default suffix)" "$out"
header_has_var "has R_H2"   "$out" R_H2
header_has_var "has R_NH3"  "$out" R_NH3
header_has_var "has X_fuel" "$out" X_fuel
if [[ "$(sed -n '2p' "$out/Header")" == "3" ]]; then
    pass "nComp = 3"
else
    fail "nComp should be 3"
fi
check_val "R_H2 = X_H2/(X_H2+X_NH3)" "$out" R_H2  0.4
check_val "R_NH3"                    "$out" R_NH3 0.6
check_val "X_fuel"                   "$out" X_fuel "$nh3h2_fresh_Xfuel"

"$BR" infile=plt_nh3h2_fresh fuelNames=H2 NH3 Aux_Variables="Y(O2)" \
    outsuffix=_aux > t_aux.log 2>&1 || true
header_has_var "Aux_Variables copied" plt_nh3h2_fresh_aux "Y(O2)"

# ---------------------------------------------------------------------------
section "Phase 4: NH3/H2/CH4 = 0.5/0.3/0.2 in fresh gas"
# ---------------------------------------------------------------------------
"$BR" infile=plt_blend3_fresh fuelNames=NH3 H2 CH4 outsuffix=_out > t_b3.log 2>&1 || true
out=plt_blend3_fresh_out
check_val "R_NH3" "$out" R_NH3 0.5
check_val "R_H2"  "$out" R_H2  0.3
check_val "R_CH4" "$out" R_CH4 0.2
check_val "X_fuel" "$out" X_fuel "$blend3_fresh_Xfuel"

# ---------------------------------------------------------------------------
section "Phase 5: No fuel left — burnt gas and air are masked"
# ---------------------------------------------------------------------------
"$BR" infile=plt_nh3h2_burnt fuelNames=H2 NH3 outsuffix=_out > t_burnt.log 2>&1 || true
check_val "burnt X_fuel = 0"   plt_nh3h2_burnt_out X_fuel 0.0
check_val "burnt R_H2 = fill"  plt_nh3h2_burnt_out R_H2 -1.0
"$BR" infile=plt_air fuelNames=H2 NH3 fillValue=-7 outsuffix=_out > t_air.log 2>&1 || true
check_val "air R_NH3 = custom fill" plt_air_out R_NH3 -7.0
# A threshold above the actual fuel mole fraction masks the fresh gas too
"$BR" infile=plt_nh3h2_fresh fuelNames=H2 NH3 minFuelMoleFrac=0.9 \
    outsuffix=_thr > t_thr.log 2>&1 || true
check_val "minFuelMoleFrac honoured" plt_nh3h2_fresh_thr R_H2 -1.0

# ---------------------------------------------------------------------------
section "Phase 6: Error handling"
# ---------------------------------------------------------------------------
expect_abort "single fuel"      "at least two" t_err1.log infile=plt_air fuelNames=H2 outsuffix=_e1
expect_abort "unknown species"  "not found"    t_err2.log infile=plt_air fuelNames=H2 XYZ outsuffix=_e2
expect_abort "duplicate fuel"   "listed twice" t_err3.log infile=plt_air fuelNames=H2 NH3 H2 outsuffix=_e3
no_dir "no output after abort" plt_air_e1

# ---------------------------------------------------------------------------
section "Summary"
# ---------------------------------------------------------------------------
echo -e "  ${GREEN}$PASS passed${NC}, ${RED}$FAIL failed${NC}"
[[ $FAIL -eq 0 ]]
