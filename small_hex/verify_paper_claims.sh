#!/bin/bash
# Re-runs, in a temporary copy, every computation behind the exact values S(3) = 3, S(4) = 4,
# S(5) = 3 of the paper and compares each output with the stored log (times and paths aside).
#
#   ./verify_paper_claims.sh            the two exhaustive programs and the witness checks (4 min)
#   ./verify_paper_claims.sh --milp     also the three integer programs (numpy, scipy; 4 min more)
#   ./verify_paper_claims.sh --record   write the logs instead of comparing (after a code change)
#   ./verify_paper_claims.sh --twelve   the twelve values S(1), ..., S(12): the first program is run
#                                       again for n = 6, ..., 12 (about 40 minutes on 8 cores, most
#                                       of it for n = 9), and check_logs.py then compares its fresh
#                                       logs, window by window, with the stored logs of the second
#                                       program and with the witnesses; n <= 5 is the default part
#
# The copy matters: the integer programs write their witness beside themselves.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(mktemp -d)
cp "$HERE"/*.py "$T"/ && cp -R "$HERE"/independent "$HERE"/witnesses "$T"/
cd "$T" || exit 2
export PYTHONDONTWRITEBYTECODE=1
RECORD=0; MILP=0; TWELVE=0
for a in "$@"; do [ "$a" = --record ] && RECORD=1; [ "$a" = --milp ] && MILP=1; [ "$a" = --twelve ] && TWELVE=1; done
norm() { grep -v 'written to' | sed -E 's/[0-9]+\.[0-9]+s//g; s/[0-9]+s\)/)/g' ; }
fail=0
run() {
    name=$1; shift
    "$@" > "$name.out" 2>&1; code=$?
    echo "exit $code" >> "$name.out"
    if [ $RECORD = 1 ]; then cp "$name.out" "$HERE/logs/$name.log"; echo "recorded logs/$name.log"; return; fi
    if diff -q <(norm < "$name.out") <(norm < "$HERE/logs/$name.log") > /dev/null; then
        echo "SAME as logs/$name.log"
    else
        echo "DIFFERS from logs/$name.log (output kept in $T/$name.out)"; fail=1
    fi
}
run paper_boxes_3-5        python3 small_hex_boxes.py 3 4 5
run paper_boxes_nowindow_3 python3 small_hex_boxes.py --no-window 3
run paper_boxes_nowindow_4 python3 small_hex_boxes.py --no-window 4
run paper_boxes_nowindow_5 python3 small_hex_boxes.py --no-window 5
run paper_walks_1-5        python3 independent/side5_indep.py
run paper_witness_3        python3 small_hex_boxes.py --check independent/sets_hex3_3.json 3
run paper_witness_4        python3 small_hex_boxes.py --check independent/sets_hex4_4.json 4
run paper_witness_5        python3 small_hex_boxes.py --check independent/sets_hex5_3.json 5
run paper_witness_walks    python3 check_witness_walks.py witnesses/hex4_defect4_boxes.json witnesses/hex5_defect3_boxes.json
if [ $MILP = 1 ]; then
    run paper_milp_3 python3 independent/indep_verify.py
    run paper_milp_4 python3 independent/side4_exact2.py
    run paper_milp_5 python3 independent/side5_exact2.py
    shasum -a 256 -c "$HERE/independent/SHA256SUMS.txt" > /dev/null 2>&1 || true
    for f in sets_hex4_4.json sets_hex5_3.json; do
        cmp -s "independent/$f" "$HERE/independent/$f" && echo "SAME witness independent/$f" || { echo "DIFFERENT witness $f"; fail=1; }
    done
fi
if [ $TWELVE = 1 ] && [ $RECORD = 0 ]; then
    # fresh logs of the first program beside the stored logs of the second, then the checker
    cp -R "$HERE"/engine "$HERE"/logs "$T"/
    for e in lowcell dlx nowindow highcell; do cc -O2 -o engine/$e engine/$e.c || exit 2; done
    python3 hexdefect.py selftest > selftest.out 2>&1 || { echo "selftest FAILS ($T/selftest.out)"; fail=1; }
    python3 hexdefect.py enginetest > enginetest.out 2>&1 || { echo "enginetest FAILS ($T/enginetest.out)"; fail=1; }
    for pair in 6:3 7:3 8:3 9:4 10:3 11:2 12:1; do
        n=${pair%%:*}; b=${pair##*:}; extra=""; [ $n = 9 ] && extra="--parts 64"
        python3 -u hexdefect.py boxes $n --to $b --jobs 8 $extra > logs/hex${n}_boxes.log 2>&1 \
            || { echo "hex($n): the first program FAILS ($T/logs/hex${n}_boxes.log)"; fail=1; }
        echo "hex($n): defects 0..$b searched again by the first program"
    done
    if python3 check_logs.py > check_logs.out 2>&1; then
        echo "check_logs.py PASSES on the fresh logs: same windows and placed pieces as the second program"
    else
        echo "check_logs.py FAILS on the fresh logs ($T/check_logs.out)"; fail=1
    fi
fi
[ $RECORD = 1 ] && exit 0
[ $fail = 0 ] && echo "ALL SAME" || echo "SOMETHING DIFFERS"
exit $fail
