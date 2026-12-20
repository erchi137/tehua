#!/usr/bin/env bash
# Run within an existing allocation. Each worker owns its directory.
set -euo pipefail

if (( $# < 3 )); then
    echo "Usage: $0 OUTPUT WORKER_COMMAND PROFILE [PROFILE ...]" >&2
    echo "WORKER_COMMAND receives worker index, seed profile, and output directory." >&2
    exit 2
fi
output=$1
command=$2
shift 2
mkdir -p "$output"
pids=()
paths=()

for profile in "$@"; do
    index=$((${#pids[@]} + 1))
    printf -v label 'worker-%02d' "$index"
    path="$output/$label"
    mkdir -p "$path"
    paths+=("$path")
    (
        status=0
        "$command" "$index" "$profile" "$path" || status=$?
        printf '%s\n' "$status" > "$path/exit_status.tmp"
        mv "$path/exit_status.tmp" "$path/exit_status"
        exit "$status"
    ) >> "$path/worker.log" 2>&1 &
    pids+=("$!")
done

failed=0
for i in "${!pids[@]}"; do
    if wait "${pids[i]}"; then
        continue
    else
        status=$?
        printf 'Worker %s exited with status %s\n' "${paths[i]}" "$status" >&2
        failed=1
    fi
done
exit "$failed"
