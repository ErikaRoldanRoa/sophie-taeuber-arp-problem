#!/bin/sh
# Rerun the computations of Sections 2 to 7 of the paper; each step writes expected_output/<step>.txt
# (its command, its output and its exit code). With no argument every step runs, in this order;
# with arguments only the steps named. The searches of Sections 8 and 9 are run by
# small_hex/verify_paper_claims.sh (see README.md).
#
# With --check, each step runs into a temporary file (in a temporary copy of python/ and data/)
# and is compared with expected_output/<step>.txt, ignoring only these four timing patterns:
#   t= *[0-9]+\.[0-9]+s        d3_fast per-n time, e.g. t=  0.01s, t= 16.93s
#   "seconds": [0-9]+\.[0-9]+  cover_census_hex2 and cover_census_hex3 JSON field, e.g. "seconds": 0.2
#   \[[0-9]+\.[0-9]+s\]        four_pieces_census stage time, e.g. [0.4s], [126.1s]
#   \([0-9]+\.[0-9]+s\)        four_pieces_junctions per-n time, e.g. (1.1s), (4691.3s)
# Each checked step prints PASS or FAIL, and --check exits non-zero if any step fails.
#
#   sh reproduce.sh                              # every step (about three hours on one core)
#   sh reproduce.sh d3_fast d3_polygons          # two steps
#   sh reproduce.sh --check                      # check every step against expected_output/
#   sh reproduce.sh --check ck_pairs_check       # check only the steps named
#
# The step ck_bfile_check needs the b-file of OEIS A096004 in the file named by B096004
# (default: b096004.txt), from https://oeis.org/A096004/b096004.txt.
cd "$(dirname "$0")" || exit 1

CHECK=0
if [ "${1:-}" = "--check" ]; then
    CHECK=1
    shift
fi

norm_time() {
    sed -E '
        s/t= *[0-9]+\.[0-9]+s/t=<TIME>/g
        s/"seconds": [0-9]+\.[0-9]+/"seconds": <TIME>/g
        s/\[[0-9]+\.[0-9]+s\]/[<TIME>]/g
        s/\([0-9]+\.[0-9]+s\)/(<TIME>)/g
    '
}

if [ "$CHECK" = 1 ]; then
    EXP_DIR=$(cd "${EXPECTED_DIR:-expected_output}" && pwd) || exit 1
    BFILE_SRC="${B096004:-b096004.txt}"
    tmpdir=$(mktemp -d) || exit 1
    trap 'rm -rf "$tmpdir"' EXIT INT TERM
    cp -R python data "$tmpdir/" || exit 1
    if [ -f "$BFILE_SRC" ]; then
        cp "$BFILE_SRC" "$tmpdir/b096004.txt" || exit 1
        B096004=b096004.txt
    fi
    cd "$tmpdir" || exit 1
    PYTHONDONTWRITEBYTECODE=1
    export PYTHONDONTWRITEBYTECODE
else
    mkdir -p expected_output
fi

fail=0

run() {   # run STEP COMMAND...
    step=$1; shift
    if [ "$CHECK" = 1 ]; then
        exp="$EXP_DIR/$step.txt"
        out="$tmpdir/$step.out"
        if [ ! -f "$exp" ]; then
            echo "FAIL $step (missing expected_output/$step.txt)"
            fail=1
            return
        fi
        { echo "# $*"; "$@"; echo "exit $?"; } > "$out" 2>&1
        norm_time < "$out" > "$tmpdir/$step.got"
        norm_time < "$exp" > "$tmpdir/$step.exp"
        if cmp -s "$tmpdir/$step.exp" "$tmpdir/$step.got"; then
            echo "PASS $step"
        else
            echo "FAIL $step"
            diff -u "$tmpdir/$step.exp" "$tmpdir/$step.got" | sed -n '1,20p'
            fail=1
        fi
        return
    fi
    out=expected_output/$step.txt
    echo "== $step: $*"
    { echo "# $*"; "$@"; echo "exit $?"; } > "$out" 2>&1
    tail -1 "$out"
}

step() {
    case $1 in
    ck_bfile_check)      if [ -f "${B096004:-b096004.txt}" ]; then
                             run ck_bfile_check python3 python/ck_bfile_check.py 2000 "${B096004:-b096004.txt}"
                         elif [ "$CHECK" = 1 ] && [ "$EXPLICIT" -gt 0 ]; then
                             echo "FAIL ck_bfile_check ($BFILE_SRC not found)"; fail=1
                         elif [ "$CHECK" = 1 ]; then
                             echo "SKIP ck_bfile_check ($BFILE_SRC not found)"
                         else
                             echo "== ck_bfile_check: skipped, ${B096004:-b096004.txt} not found (see the comment above)"
                         fi ;;
    ck_pairs_check)      run ck_pairs_check python3 python/ck_pairs_check.py 200000 ;;
    cover_census_hex2)   run cover_census_hex2 python3 python/cover_census.py hex2 8 ;;
    cover_census_hex3)   run cover_census_hex3 python3 python/cover_census.py hex3 5 ;;
    three_pieces)        run three_pieces python3 python/three_pieces.py 1 2 3 4 5 6 ;;
    y_case_validation)   run y_case_validation python3 python/y_case_validation.py ;;
    r3_exact_structure)  run r3_exact_structure python3 python/r3_exact_structure.py ;;
    d3_fast)             run d3_fast sh -c 'python3 python/d3_fast.py 300 2 && python3 python/d3_fast.py 306 306 && python3 python/d3_fast.py 571 571' ;;
    d3_polygons)         run d3_polygons python3 python/d3_polygons.py 1 300 306 571 --kinds ;;
    d3_conjecture_test)  run d3_conjecture_test python3 python/d3_conjecture_test.py ;;
    two_chord_defect3)   run two_chord_defect3 python3 python/two_chord_checks.py defect3 300 ;;
    two_chord_parallel)  run two_chord_parallel python3 python/two_chord_checks.py parallel 20000 ;;
    two_cuts_cells)      run two_cuts_cells python3 python/two_cuts_cells.py 48 ;;
    two_cuts_polygons)   run two_cuts_polygons python3 python/two_cuts_polygons.py 2000 data/d3_results.json ;;
    converse_cuts)       run converse_cuts python3 python/converse_cuts.py 300 ;;
    converse_cuts_control) run converse_cuts_control python3 python/converse_cuts.py 40 --control ;;
    four_pieces_census)  run four_pieces_census sh -c 'for n in 2 3 4 5 6 7 8; do python3 python/four_pieces_census.py $n || exit 1; done' ;;
    four_pieces)         run four_pieces python3 python/four_pieces.py 2 3 4 5 6 ;;
    four_pieces_figure)  run four_pieces_figure python3 python/four_pieces.py --figure 4 ;;
    four_pieces_junctions) run four_pieces_junctions sh -c 'for n in 2 3 4 5 6; do python3 python/four_pieces_junctions.py $n || exit 1; done' ;;
    four_piece_lemmas)   run four_piece_lemmas python3 python/four_piece_lemmas.py 16 10 ;;
    *) echo "unknown step: $1"; exit 2 ;;
    esac
}

ALL="ck_bfile_check ck_pairs_check cover_census_hex2 cover_census_hex3 three_pieces y_case_validation r3_exact_structure
d3_fast d3_polygons d3_conjecture_test two_chord_defect3 two_chord_parallel two_cuts_cells two_cuts_polygons
converse_cuts converse_cuts_control four_pieces_census four_pieces four_pieces_figure four_pieces_junctions four_piece_lemmas"
EXPLICIT=$#
[ $# -eq 0 ] && set -- $ALL
for s in "$@"; do step "$s"; done
[ "$fail" -eq 0 ]
