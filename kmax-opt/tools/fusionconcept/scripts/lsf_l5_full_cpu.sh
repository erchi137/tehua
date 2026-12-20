#!/bin/bash
set -euo pipefail
: "${LSB_JOBID:?Submit this script through LSF on a CPU queue}"
: "${L5_EXECUTION_ROOT:?Set the isolated execution directory}"
: "${L5_ARCHIVE_SHA256:?Set the staged archive digest}"
: "${L5_JULIA:?Set the Julia 1.10.5 executable}"
: "${L5_READONLY_DEPOT:?Set the existing read-only depot}"
: "${L5_CPU_TASK:?Set the requested CPU validation task}"
cd "$L5_EXECUTION_ROOT"
printf '%s  source_bundle.tar.gz\n' "$L5_ARCHIVE_SHA256" | sha256sum -c -
mkdir source
tar -xzf source_bundle.tar.gz -C source
cd source
export JULIA_DEPOT_PATH="${L5_EXECUTION_ROOT}/../.julia_depot:${L5_READONLY_DEPOT}"
export JULIA_NUM_THREADS="${LSB_DJOB_NUMPROC:-16}"
export OPENBLAS_NUM_THREADS=1
export JULIA_PKG_OFFLINE=true
"$L5_JULIA" --project=. --startup-file=no scripts/stage_l5_full_hpc.jl verify
case "$L5_CPU_TASK" in
  transport-kernels)
    "$L5_JULIA" --project=. --startup-file=no test/l5_neutronics_geometry.jl
    "$L5_JULIA" --project=. --startup-file=no test/l5_neutronics_transport.jl
    "$L5_JULIA" --project=. --startup-file=no test/l5_neutronics_resonance.jl
    "$L5_JULIA" --project=. --startup-file=no test/l5_neutronics_mapping.jl
    "$L5_JULIA" --project=. --startup-file=no test/l5_neutronics_plant_coupling.jl
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_transport_convergence.jl
    ;;
  gk-convergence|edge-convergence)
    "$L5_JULIA" --project=. --startup-file=no test/l5_full_convergence.jl
    "$L5_JULIA" --project=. --startup-file=no test/l5_full_kinetic_smoke.jl
    study="${L5_CPU_TASK%-convergence}"
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_kinetic_convergence.jl "$study"
    ;;
  component-regressions)
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_component_regressions.jl
    ;;
  component-repairs)
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_component_regressions.jl stage3 stage92 gamma1_components gamma2_components full_interfaces
    ;;
  benchmark-i)
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_gamma1.jl
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_gamma1.jl
    ;;
  benchmark-i-replay)
    : "${L5_GAMMA1_BASELINE_RECEIPT:?Set the preceding signed Benchmark I receipt}"
    : "${L5_GAMMA1_BASELINE_SHA256:?Set the archived Benchmark I file digest}"
    "$L5_JULIA" --project=. --startup-file=no scripts/reclassify_l5_gamma1.jl \
      "$L5_GAMMA1_BASELINE_RECEIPT" "$L5_GAMMA1_BASELINE_SHA256" runs/l5-gamma1-validation/neutronics_oracle_truth.toml
    ;;
  benchmark-j)
    : "${L5_GAMMA1_ORACLE:?Set the signed Benchmark I receipt}"
    : "${L5_EDGE_RECEIPT:?Set the signed refined Benchmark H receipt}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_gamma2.jl "$L5_GAMMA1_ORACLE" "$L5_EDGE_RECEIPT"
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_gamma2.jl \
      runs/l5-gamma2-validation/plant_fea_oracle_truth.toml "$L5_GAMMA1_ORACLE" "$L5_EDGE_RECEIPT"
    ;;
  final-regressions)
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_component_regressions.jl --final
    ;;
  benchmark-k)
    : "${L5_BENCHMARK_K_DESIGNS:?Set the staged Benchmark K physical design declarations}"
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_ORACLE_MANIFEST:?Set the signed portable seven-oracle manifest}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k \
      "$L5_BENCHMARK_K_DESIGNS" "$L5_BENCHMARK_K_ORACLE_MANIFEST"
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_full.jl --benchmark-k runs/l5-full-validation/benchmark_k.toml
    ;;
  benchmark-k-neutronic-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-neutronic-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_neutronic_seed_preflight.toml
    ;;
  benchmark-k-warm-mesh-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-warm-mesh-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_warm_mesh_preflight.toml
    ;;
  benchmark-k-wall-mesh-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-wall-mesh-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_wall_mesh_preflight.toml
    ;;
  benchmark-k-dec-aperture-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-dec-aperture-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_dec_aperture_preflight.toml
    ;;
  benchmark-k-connections-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-connections-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_connections_preflight.toml
    ;;
  benchmark-k-open-aperture-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-aperture-preflight \
      "$L5_BENCHMARK_K_SEEDS" runs/l5-full-validation/benchmark_k_open_aperture_comparison.toml
    ;;
  benchmark-k-closed-excitation-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-excitation-preflight \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" runs/l5-full-validation/benchmark_k_closed_excitation_comparison.toml
    ;;
  benchmark-k-archived-g-windings)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_G_ORACLE:?Set the signed archived Benchmark G receipt}"
    winding_archives=()
    for key in L5_ALPHA_ARCHIVE_1 L5_ALPHA_ARCHIVE_2 L5_ALPHA_ARCHIVE_3; do
      [[ -z "${!key:-}" ]] || winding_archives+=("${!key}")
    done
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-archived-g-windings \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_G_ORACLE" runs/l5-full-validation/benchmark_k_archived_windings.toml "${winding_archives[@]}"
    ;;
  benchmark-k-hybrid-preflight)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_OPEN_SCREEN:?Set the signed open aperture screen}"
    : "${L5_BENCHMARK_K_CLOSED_SCREEN:?Set the signed closed winding screen}"
    prior=()
    [[ -z "${L5_BENCHMARK_K_HYBRID_PRIOR:-}" ]] || prior+=("$L5_BENCHMARK_K_HYBRID_PRIOR")
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-hybrid-preflight \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_OPEN_SCREEN" "$L5_BENCHMARK_K_CLOSED_SCREEN" \
      runs/l5-full-validation/benchmark_k_hybrid_candidates.toml "${prior[@]}"
    ;;
  benchmark-k-terminal-kinetics|benchmark-k-terminal-kinetics-extended)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_OPEN_SCREEN:?Set the signed open aperture screen}"
    : "${L5_BENCHMARK_K_CLOSED_SCREEN:?Set the signed closed winding screen}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl "--${L5_CPU_TASK}" \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_OPEN_SCREEN" "$L5_BENCHMARK_K_CLOSED_SCREEN" \
      "runs/l5-full-validation/${L5_CPU_TASK//-/_}.toml"
    ;;
  benchmark-k-open-burn-sol)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-burn-sol \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_open_burn_sol.toml
    ;;
  benchmark-k-open-dec|benchmark-k-open-plant-source)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed finest burn window}"
    receipt_name="${L5_CPU_TASK//-/_}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl "--$L5_CPU_TASK" \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "runs/l5-full-validation/$receipt_name.toml" "$L5_BENCHMARK_K_OPEN_BURN"
    ;;
  benchmark-k-open-window-handoff)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed fine and coarse burn windows}"
    : "${L5_BENCHMARK_K_MAINLINE_NEUTRON:?Set the signed ordinary mainline neutron response}"
    projected_source=runs/l5-full-validation/benchmark_k_open_window_handoff_source.toml
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-plant-source \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "$projected_source" "$L5_BENCHMARK_K_OPEN_BURN"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-mainline-window-start \
      "$L5_BENCHMARK_K_SEEDS" "$projected_source" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "$L5_BENCHMARK_K_MAINLINE_NEUTRON" runs/l5-full-validation/benchmark_k_open_window_handoff_assessment.toml
    ;;
  benchmark-k-closed-periodic)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-periodic \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_closed_periodic.toml
    ;;
  benchmark-k-closed-nested)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    coverage=()
    receipt_name=benchmark_k_closed_finite_beta_core
    if [[ -n "${L5_BENCHMARK_K_PREVIOUS_NESTED:-}" ]]; then
      coverage+=("$L5_BENCHMARK_K_PREVIOUS_NESTED")
      receipt_name=benchmark_k_closed_padded_finite_beta_core
    fi
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-nested \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "runs/l5-full-validation/$receipt_name.toml" "${coverage[@]}"
    ;;
  benchmark-k-closed-periodic-refined)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_PREVIOUS_PERIODIC:?Set the signed prior return search}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-periodic-refined \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_closed_periodic_refined.toml "$L5_BENCHMARK_K_PREVIOUS_PERIODIC"
    ;;
  benchmark-k-closed-section-map)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_PREVIOUS_PERIODIC:?Set the signed prior return search}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-section-map \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_closed_section_map.toml "$L5_BENCHMARK_K_PREVIOUS_PERIODIC"
    ;;
  benchmark-k-closed-conservative-field)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_PREVIOUS_PERIODIC:?Set the signed prior return search}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-closed-conservative-field \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_closed_conservative_field.toml "$L5_BENCHMARK_K_PREVIOUS_PERIODIC"
    ;;
  benchmark-k-closed-long-gk|benchmark-k-closed-profile-audit)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_WINDINGS:?Set the archived closed-core winding input}"
    : "${L5_BENCHMARK_K_KINETICS:?Set the signed same-candidate GK and magnetic axis receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the closed Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_PREVIOUS_PERIODIC:?Set the accepted conservative field response}"
    suffix=()
    output="runs/l5-full-validation/benchmark_k_closed_profile_audit.toml"
    if [[ "$L5_CPU_TASK" == "benchmark-k-closed-long-gk" ]]; then
      : "${L5_BENCHMARK_K_TRANSPORT_LEVEL:?Set the periodic GK refinement level}"
      case "$L5_BENCHMARK_K_TRANSPORT_LEVEL" in
        1|2) ;;
        *) exit 64 ;;
      esac
      output="runs/l5-full-validation/benchmark_k_closed_long_gk_level${L5_BENCHMARK_K_TRANSPORT_LEVEL}.toml"
      suffix+=("$L5_BENCHMARK_K_TRANSPORT_LEVEL")
    fi
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl "--${L5_CPU_TASK}" \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_WINDINGS" "$L5_BENCHMARK_K_KINETICS" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "$output" "$L5_BENCHMARK_K_PREVIOUS_PERIODIC" "${suffix[@]}"
    ;;
  benchmark-k-open-target)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-target \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_open_target_cooling.toml
    ;;
  benchmark-k-open-compact-target)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_PRIOR_OPEN_TARGET:?Set the previous target cooling receipt}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-compact-target \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_open_compact_target.toml "$L5_BENCHMARK_K_PRIOR_OPEN_TARGET"
    ;;
  benchmark-k-open-external-pipes)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_COMPACT_TARGET:?Set the signed folded target receipt}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-external-pipes \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_open_external_pipes.toml "$L5_BENCHMARK_K_COMPACT_TARGET"
    ;;
  benchmark-k-open-mainline|benchmark-k-open-mainline-finite|benchmark-k-open-mainline-window-start|benchmark-k-open-mainline-metered-feed)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_PLANT_SOURCE:?Set the signed audited open burn source}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_MAINLINE_NEUTRON:?Set the signed ordinary mainline neutron response}"
    replay=()
    if [[ "$L5_CPU_TASK" == "benchmark-k-open-mainline-finite" && -n "${L5_BENCHMARK_K_MAINLINE_CHECKPOINT:-}" ]]; then
      replay+=("$L5_BENCHMARK_K_MAINLINE_CHECKPOINT")
    fi
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl "--${L5_CPU_TASK}" \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_PLANT_SOURCE" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "$L5_BENCHMARK_K_MAINLINE_NEUTRON" "runs/l5-full-validation/${L5_CPU_TASK//-/_}_assessment.toml" "${replay[@]}"
    ;;
  benchmark-k-open-neutron-window|benchmark-k-open-neutron-mainline-bridge)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    receipt_name="${L5_CPU_TASK//-/_}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-neutron-window \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      "runs/l5-full-validation/$receipt_name.toml"
    ;;
  benchmark-k-open-spatial-heat)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    : "${L5_BENCHMARK_K_TERMINAL_STATE:?Set the open Hybrid checkpoint}"
    : "${L5_BENCHMARK_K_MAINLINE_NEUTRON:?Set the signed ordinary mainline neutron response}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-spatial-heat \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" "$L5_BENCHMARK_K_TERMINAL_STATE" \
      runs/l5-full-validation/benchmark_k_open_spatial_heat.toml "$L5_BENCHMARK_K_MAINLINE_NEUTRON"
    ;;
  benchmark-k-open-winding-support)
    : "${L5_BENCHMARK_K_SEEDS:?Set the signed Benchmark I/J seed handoff}"
    : "${L5_BENCHMARK_K_OPEN_BURN:?Set the signed same-candidate burn receipt}"
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl --benchmark-k-open-winding-support \
      "$L5_BENCHMARK_K_SEEDS" "$L5_BENCHMARK_K_OPEN_BURN" runs/l5-full-validation/benchmark_k_open_winding_support.toml
    ;;
  full-oracles)
    : "${L5_FULL_ORACLE_INPUT:?Set the production oracle input declaration}"
    output=runs/l5-full-validation/portable-oracles
    "$L5_JULIA" --project=. --startup-file=no scripts/run_l5_full.jl "$L5_FULL_ORACLE_INPUT" "$output"
    "$L5_JULIA" --project=. --startup-file=no scripts/validate_l5_full.jl \
      --production "$output/l5_full_oracle_manifest.toml"
    ;;
  *) printf 'Unknown CPU task: %s\n' "$L5_CPU_TASK" >&2; exit 2 ;;
esac
