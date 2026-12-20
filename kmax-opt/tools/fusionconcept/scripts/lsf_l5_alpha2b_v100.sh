#!/usr/bin/env bash
set -euo pipefail

if [[ ${1:-} == --submit-closeout && $# -eq 1 ]]; then
    cd "$(dirname "${BASH_SOURCE[0]}")/.."
    base=runs/l5-alpha2b-v100-validation
    mkdir -p -- "$base"
    count=1
    pair=$(bhosts -gpu hg_v100 | awk '
        $2 ~ /^[0-9]+$/ {host=$1}
        /TeslaV100/ && $(NF-3) == 0 {if (++free[host] >= 2) pair=1}
        END {print pair+0}') || pair=0
    if (( pair )); then count=2; fi
    submit() {
        bsub -q ssc-gpu -n "$count" -R "span[hosts=1]" -W 01:30 \
            -gpu "num=$count:mode=exclusive_process:mps=no:j_exclusive=yes" \
            -J l5_v100_closeout -oo "$base/acceptance.%J.raw" \
            env L5_V100_CPU_THREADS="$count" bash scripts/lsf_l5_alpha2b_v100.sh phase3-cold
    }
    submitted=$(submit)
    echo "$submitted"
    if (( count == 2 )); then
        [[ $submitted =~ \<([0-9]+)\> ]] || exit 2
        job=${BASH_REMATCH[1]}
        sleep 45
        state=$(bjobs -a -noheader -o stat "$job")
        if [[ $state =~ PEND ]]; then
            # This cluster cannot change an existing job's GPU count with bmod.
            # Hold our submission before replacing it so a dispatch race cannot
            # kill a running experiment or launch a duplicate.
            if bstop "$job"; then
                while :; do
                    state=$(bjobs -a -noheader -o stat "$job")
                    case ${state//[[:space:]]/} in
                        PSUSP)
                            bkill "$job"
                            count=1
                            submit
                            break ;;
                        USUSP)
                            bresume "$job"
                            break ;;
                        DONE|EXIT) break ;;
                        PEND|RUN) sleep 2 ;;
                        *) echo "Unexpected LSF state for $job: $state" >&2; exit 1 ;;
                    esac
                done
            else
                state=$(bjobs -a -noheader -o stat "$job")
                [[ $state =~ RUN|DONE|EXIT ]] || exit 1
            fi
        fi
    fi
    exit 0
fi

threads=1
entrypoint=test/l5_alpha2b_v100.jl
if [[ $# -eq 1 && ( ${1:-} == phase1-suite || ${1:-} == phase1-calibrate ) ]]; then
    test_arguments=("${1#phase1-}")
    runtime_limit=820s
    threads=${L5_V100_CPU_THREADS:-${LSB_DJOB_NUMPROC:-1}}
elif [[ $# -eq 1 && ( ${1:-} == phase1-ct || ${1:-} == phase1-forward || ${1:-} == phase1-invariants ) ]]; then
    test_arguments=("${1#phase1-}")
    runtime_limit=750s
elif [[ $# -eq 1 && ( ${1:-} == phase2-transposes || ${1:-} == phase2-transport || ${1:-} == phase2-rhs || ${1:-} == phase2-adjoint || ${1:-} == phase2-axis-diagnostic ) ]]; then
    test_arguments=("${1#phase2-}")
    runtime_limit=750s
elif [[ $# -eq 1 && ( ${1:-} == phase2-adjoint-suite || ${1:-} == phase2-memory-suite ) ]]; then
    test_arguments=("${1#phase2-}")
    runtime_limit=850s
elif [[ $# -eq 2 && ${1:-} == phase2-memory && $2 =~ ^[1-4]$ ]]; then
    test_arguments=(memory "$2")
    runtime_limit=820s
elif [[ $# -eq 1 && ( ${1:-} == phase3-d1 || ${1:-} == phase3-c || ${1:-} == phase3-d ) ]]; then
    entrypoint=scripts/run_l5_alpha2b_v100.jl
    test_arguments=("${1#phase3-}")
    runtime_limit=
    threads=${L5_V100_CPU_THREADS:-1}
elif [[ $# -eq 1 && ${1:-} == phase3-cold ]]; then
    entrypoint=scripts/validate_l5_alpha2b_v100.jl
    test_arguments=(--cold)
    runtime_limit=
    threads=${L5_V100_CPU_THREADS:-1}
elif [[ $# -eq 2 && ${1:-} == phase1-benchmark && $2 =~ ^[1-4]$ ]]; then
    test_arguments=(benchmark "$2")
    runtime_limit=820s
    threads=${L5_V100_CPU_THREADS:-${LSB_DJOB_NUMPROC:-1}}
elif [[ $# -ge 1 && $# -le 2 && ${1:-} == phase0 ]] &&
     [[ $# -eq 1 || $2 == 1 || $2 == 2 ]]; then
    test_arguments=("${@:2}")
    runtime_limit=105s
else
    echo "Usage: bash scripts/lsf_l5_alpha2b_v100.sh {phase0 [1|2]|phase1-ct|phase1-forward|phase1-invariants|phase1-benchmark 1..4|phase1-suite|phase1-calibrate|phase2-transposes|phase2-transport|phase2-rhs|phase2-adjoint|phase2-adjoint-suite|phase2-memory-suite|phase2-memory 1..4|phase3-d1|phase3-c|phase3-d|phase3-cold}" >&2
    exit 2
fi

node=$(hostname)
node=${node%%.*}
allocated_here=false
for host in ${LSB_HOSTS:-} ${LSB_MCPU_HOSTS:-}; do
    if [[ ${host%%.*} == "$node" ]]; then
        allocated_here=true
        break
    fi
done
if [[ $node == b04u17l || ${LSB_QUEUE:-} != ssc-gpu || -z ${LSB_JOBID:-} || $allocated_here != true ]]; then
    echo "Validation must run on an LSF-allocated V100 compute host (current host: $node)." >&2
    exit 2
fi

cd "$(dirname "${BASH_SOURCE[0]}")/.."
project_parent=$(cd .. && pwd -P)
if [[ $1 == phase1-suite || $1 == phase1-calibrate || $1 == phase1-benchmark ]]; then
    [[ $threads =~ ^[1-9][0-9]*$ ]] && (( threads >= 2 )) ||
        { echo "Benchmark requires at least two Julia CPU threads." >&2; exit 2; }
    cpus=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/self/status)
    allowed=$(awk -F, '{for (i=1;i<=NF;i++) {n=split($i,r,"-"); total+=(n==2?r[2]-r[1]+1:1)} print total+0}' <<< "$cpus")
    printf 'benchmark_threads=%s cpu_affinity=%s logical_cpus=%s\n' "$threads" "$cpus" "$allowed"
    (( allowed >= threads )) ||
        { echo "Request one LSF task with enough cores in its CPU affinity." >&2; exit 2; }
fi
export JULIA_DEPOT_PATH="$project_parent/.julia_l5_gpu:$project_parent/.julia"
export JULIA_LOAD_PATH=@:@stdlib
export JULIA_PKG_OFFLINE=true
export JULIA_PKG_SERVER=""
export JULIA_CUDA_USE_COMPAT=false
export L5_V100_EXEC_HOST="$node"

module load cuda/12.4
test -s src/l5_gpu/Manifest.toml

if [[ $1 == phase0 || $1 == phase1-suite ]]; then
    nvidia-smi
    nvidia-smi topo -m
    nvidia-smi --query-gpu=index,uuid,pci.bus_id,name,memory.total,driver_version --format=csv
fi

julia="$project_parent/software/julia-1.10.5/bin/julia"
"$julia" --version
if [[ $1 == phase3-cold ]]; then
    [[ $LSB_JOBID =~ ^[0-9]+$ ]] || { echo "Invalid LSF job ID." >&2; exit 2; }
    export L5_V100_OUTPUT="runs/l5-alpha2b-v100-validation/cold-$LSB_JOBID"
    export L5_V100_REFERENCE="${L5_V100_REFERENCE:-runs/l5-alpha2b-v100-validation}"
    mkdir -- "$L5_V100_OUTPUT"
    export L5_V100_COLD_EPOCH
    L5_V100_COLD_EPOCH=$(date +%s.%N)
fi
launcher=()
if [[ -n $runtime_limit ]]; then
    launcher=(timeout --kill-after=5s "$runtime_limit")
fi
exec "${launcher[@]}" "$julia" --project=src/l5_gpu --startup-file=no --threads="$threads" \
    "$entrypoint" "${test_arguments[@]}"
