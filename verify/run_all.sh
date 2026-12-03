#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."

mode=${1:---quick}
if [[ $# -gt 1 || ( $mode != --quick && $mode != --full ) ]]; then
    printf 'Usage: bash verify/run_all.sh [--quick|--full]\n' >&2
    exit 2
fi

export CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" ROCR_VISIBLE_DEVICES=""
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
unset PYTHONOPTIMIZE
SECONDS=0
passed=0
failed=0
python=(uv run --no-project --python 3.12 --with mpmath==1.4.1 python)

run() {
    local start=$SECONDS
    printf '\n== %s ==\n' "$*"
    if "${python[@]}" "verify/$1" "${@:2}"; then
        printf 'PASS: %s (%ss)\n' "$*" "$((SECONDS - start))"
        passed=$((passed + 1))
    else
        local code=$?
        printf 'FAIL: %s (exit %s, %ss)\n' "$*" "$code" "$((SECONDS - start))" >&2
        failed=$((failed + 1))
    fi
}

if [[ $mode == --quick ]]; then
    run 54/t1_arcs.py 1 6
    run 54/t2_cutsampler.py 1 5
    run 54/t3_smallcall.py 1 6
    run 54/t4_buffer.py 1 6
    run 54/t5_poset.py 1 4 7
    run 54/t5b_synthetic.py 1 50 9
    run 54/t6_endtoend.py 1 4 6
else
    for seed in 1 2 3; do
        run 54/t1_arcs.py "$seed" 8
        run 54/t3_smallcall.py "$seed" 8
    done
    for seed in 1 2; do
        run 54/t2_cutsampler.py "$seed" 7
        run 54/t5_poset.py "$seed" 4 9
        run 54/t5b_synthetic.py "$seed" 50 10
        run 54/t6_endtoend.py "$seed" 4 8
    done
    for seed in 1 2 3 4; do
        run 54/t4_buffer.py "$seed" 8
    done
fi
for script in t1_flow t2_bins t3_terms t4_span t5_coupling t6_mw t7_links t8_join t9_smallshore; do
    run "55/$script.py"
done

printf '\nSummary (%s): %s PASS, %s FAIL, %ss\n' "$mode" "$passed" "$failed" "$SECONDS"
(( failed == 0 ))
