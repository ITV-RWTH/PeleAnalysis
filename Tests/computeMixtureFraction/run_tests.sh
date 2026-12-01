#!/usr/bin/env bash
# run_tests.sh — compile and run the computeMixtureFraction tests
#
# Usage:  ./run_tests.sh [--no-compile]
#
#   --no-compile   Skip the build step; assume executables already exist
#
# The tool is built against the PelePhysics grimech30 mechanism, which carries
# NH3, H2 and CH4. Constant-composition plotfiles of fresh and fully burnt
# NH3/H2/air and NH3/H2/CH4/air mixtures are generated with generateTestPlt and
# the Bilger mixture fraction, the equivalence ratio and the fuel blend
# decomposition are checked against their analytical values. All artefacts go
# to Tests/computeMixtureFraction/testrun/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_DIR="$SCRIPT_DIR/../../Src"
MS_DIR="$SRC_DIR/ModelSpecificAnalysis"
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
    if out=$(python3 "$SCRIPT_DIR/check_plt_value.py" "$2" "$3" "$4" "${5:-1e-10}" 2>&1); then
        pass "$1  ($out)"
    else
        fail "$1 — $out"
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
    build_tool "computeMixtureFraction 3D (grimech30)" build_cmf3d.log "$MS_DIR" \
        EBASE=computeMixtureFraction Chemistry_Model=grimech30
else
    skip "Build skipped (--no-compile)"
fi

GEN3D=$(ls "$SRC_DIR"/generateTestPlt3d.gnu.ex 2>/dev/null | head -1 || true)
CMF=$(ls "$MS_DIR"/computeMixtureFraction3d.gnu.ex 2>/dev/null | head -1 || true)
check_file "generateTestPlt 3D" "$GEN3D"
check_file "computeMixtureFraction 3D" "$CMF"
if [[ -z "$GEN3D" || -z "$CMF" ]]; then
    echo -e "\n${RED}Executables missing, aborting.${NC}"; exit 1
fi

# ---------------------------------------------------------------------------
section "Phase 2: Generate test plotfiles"
# ---------------------------------------------------------------------------
rm -rf "$RUN_DIR"; mkdir -p "$RUN_DIR"; cd "$RUN_DIR"
python3 "$SCRIPT_DIR/make_inputs.py" "$MECH_YAML" "$RUN_DIR"
# shellcheck disable=SC1091
source "$RUN_DIR/expected.sh"

for c in nh3h2_fresh nh3h2_burnt blend3_fresh blend3_burnt air fuel; do
    "$GEN3D" "gen_$c.inp" > "gen_$c.log" 2>&1
    python3 "$SCRIPT_DIR/rename_vars.py" "plt_$c" "$MECH_YAML"
    header_has_var "plt_$c has Y(NH3)" "plt_$c" "Y(NH3)"
done

NH3H2="fuelNames=NH3 H2 fuelMoleFracs=0.6 0.4"
BLEND3="fuelNames=NH3 H2 CH4 fuelMoleFracs=0.5 0.3 0.2"

run_cmf() {  # run_cmf <log> <args...>
    local log="$1"; shift
    "$CMF" "$@" > "$log" 2>&1
}

# ---------------------------------------------------------------------------
section "Phase 3: NH3/H2/air, phi = 0.8, X_H2 = 0.4 in the fuel"
# ---------------------------------------------------------------------------
for st in fresh burnt; do
    c=nh3h2_$st
    run_cmf "t_$c.log" infile=plt_$c $NH3H2 equivRatio=1 fuelBlend=1 \
        elementMassFracs=1 outsuffix=_out || true
    out=plt_${c}_out
    check_dir "$c output" "$out"
    for v in Z phi Z_NH3 Z_H2 Z_ox X_NH3_fuel X_H2_fuel blendResidual Z_N; do
        header_has_var "$c has $v" "$out" "$v"
    done
    eZ=${c}_Z; ePhi=${c}_phi; eZox=${c}_Zox
    eZn=${c}_Z_NH3; eZh=${c}_Z_H2; eXn=${c}_X_NH3; eXh=${c}_X_H2
    check_val "$c Z"          "$out" Z          "${!eZ}"
    check_val "$c phi"        "$out" phi        "${!ePhi}"
    check_val "$c Z_NH3"      "$out" Z_NH3      "${!eZn}"
    check_val "$c Z_H2"       "$out" Z_H2       "${!eZh}"
    check_val "$c Z_ox"       "$out" Z_ox       "${!eZox}"
    check_val "$c X_NH3_fuel" "$out" X_NH3_fuel "${!eXn}"
    check_val "$c X_H2_fuel"  "$out" X_H2_fuel  "${!eXh}"
    check_val "$c residual"   "$out" blendResidual 0.0 1e-12
done

# The blend is read from the elements alone, so a different fuel stream
# definition changes Z but must leave phi and X_<fuel>_fuel unchanged.
c=nh3h2_fresh
run_cmf "t_${c}_otherstream.log" infile=plt_$c fuelNames=NH3 H2 \
    fuelMoleFracs=0.2 0.8 equivRatio=1 fuelBlend=1 outsuffix=_os || true
check_val "other fuel stream: phi unchanged" plt_${c}_os phi "$nh3h2_fresh_phi"
check_val "other fuel stream: X_H2_fuel unchanged" plt_${c}_os X_H2_fuel "$nh3h2_fresh_X_H2"

# ---------------------------------------------------------------------------
section "Phase 4: NH3/H2/CH4/air, phi = 0.9"
# ---------------------------------------------------------------------------
for st in fresh burnt; do
    c=blend3_$st
    run_cmf "t_$c.log" infile=plt_$c $BLEND3 equivRatio=1 fuelBlend=1 \
        outsuffix=_out || true
    out=plt_${c}_out
    check_dir "$c output" "$out"
    eZ=${c}_Z; ePhi=${c}_phi
    check_val "$c Z"   "$out" Z   "${!eZ}"
    check_val "$c phi" "$out" phi "${!ePhi}"
    for f in NH3 H2 CH4; do
        eX=${c}_X_$f; eZf=${c}_Z_$f
        check_val "$c Z_$f"      "$out" Z_$f      "${!eZf}"
        check_val "$c X_${f}_fuel" "$out" X_${f}_fuel "${!eX}"
    done
    check_val "$c residual" "$out" blendResidual 0.0 1e-12
done

# ---------------------------------------------------------------------------
section "Phase 5: Limits — pure air and pure fuel"
# ---------------------------------------------------------------------------
run_cmf t_air.log infile=plt_air $NH3H2 equivRatio=1 fuelBlend=1 outsuffix=_out || true
check_val "air Z = 0"            plt_air_out Z 0.0
check_val "air phi = 0"          plt_air_out phi 0.0
check_val "air Z_ox = 1"         plt_air_out Z_ox 1.0
check_val "air X_H2_fuel masked" plt_air_out X_H2_fuel -1.0
run_cmf t_air_fill.log infile=plt_air $NH3H2 fuelBlend=1 blendFill=-7 outsuffix=_fill || true
check_val "air blendFill honoured" plt_air_fill X_NH3_fuel -7.0

run_cmf t_fuel.log infile=plt_fuel $NH3H2 equivRatio=1 fuelBlend=1 \
    phiMax=1000 outsuffix=_out || true
check_val "fuel Z = 1"            plt_fuel_out Z 1.0
check_val "fuel phi capped"       plt_fuel_out phi 1000.0
check_val "fuel Z_ox = 0"         plt_fuel_out Z_ox 0.0
check_val "fuel X_H2_fuel = 0.4"  plt_fuel_out X_H2_fuel 0.4

# ---------------------------------------------------------------------------
section "Phase 6: Error handling"
# ---------------------------------------------------------------------------
# CH4, C3H8 and H2 are three unknowns carried by only C and H: not separable.
if run_cmf t_err_rank.log infile=plt_blend3_fresh fuelNames=CH4 C3H8 H2 \
       fuelMoleFracs=0.4 0.3 0.3 fuelBlend=1 outsuffix=_err; then
    fail "rank-deficient blend should abort"
else
    if grep -q "cannot be told apart" t_err_rank.log; then
        pass "rank-deficient blend aborts with message"
    else
        fail "rank-deficient blend aborted without the expected message"
    fi
fi
no_dir "no output for rank-deficient blend" plt_blend3_fresh_err

# Without fuelBlend / equivRatio the output is as before: Z only
run_cmf t_plain.log infile=plt_nh3h2_fresh $NH3H2 outsuffix=_plain || true
if [[ "$(sed -n '2p' plt_nh3h2_fresh_plain/Header)" == "1" ]]; then
    pass "default output has a single component"
else
    fail "default output should hold Z only"
fi

# ---------------------------------------------------------------------------
section "Summary"
# ---------------------------------------------------------------------------
echo -e "  ${GREEN}$PASS passed${NC}, ${RED}$FAIL failed${NC}"
[[ $FAIL -eq 0 ]]
