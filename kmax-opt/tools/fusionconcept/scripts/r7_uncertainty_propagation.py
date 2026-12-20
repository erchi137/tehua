"""Join actual parameter-scenario and matched-mesh evaluations without mixing sources."""
from pathlib import Path
import json
import math
import os
import subprocess
import sys
import time
from copy import deepcopy
import tomllib

from r7_comparison import FUSION_Q, compare_candidates, inspect_candidate, relative_path

ROOT = Path(__file__).resolve().parents[1]


def explicit_case_envelopes(cases):
    """Summarize reliable quantities without discarding partial case evidence."""
    complete = [case for case in cases if case.get("status") == "complete"]
    metrics = ("finite_window_external_net_J", "inventory_adjusted_useful_net_J",
               "initial_inventory_J", "final_inventory_J", "inventory_change_J")
    if any(case.get("objective_metric") == FUSION_Q for case in cases):
        metrics += (FUSION_Q, "fusion_yield_J", "external_drive_J", "threshold_margin")
    envelope = {}
    for metric in metrics:
        values = [(case.get("member_id", case.get("candidate_id")),
                   case.get("metrics", {}).get(metric)) for case in cases
                  if case.get("metrics_reliable") and case.get("energy_status") == "computed"]
        values = [(name, float(value)) for name, value in values if isinstance(value, (int, float)) and math.isfinite(value)]
        envelope[metric] = ({"status": "computed", "sampled_min": min(v for _, v in values),
                             "sampled_max": max(v for _, v in values),
                             "unit": "1" if metric in (FUSION_Q, "threshold_margin") else "J",
                             "cases": [name for name, _ in values],
                             "complete_case_count": sum(case.get("status") == "complete" for case in cases),
                             "available_case_count": len(values),
                             "interpretation": "actual listed cases with a computed energy account; not a continuous-range bound or probability"}
                            if values else {"status": "unknown", "reason": "no scenario reports a reliable value for this quantity"})
    constraint_names = sorted({name for case in cases for name in case.get("constraints", {})})
    margins = {}
    for name in constraint_names:
        present = [(case.get("member_id", case.get("candidate_id")), case["constraints"].get(name))
                   for case in cases if case.get("metrics_reliable") and name in case.get("constraints", {})]
        numeric = [(case_id, row.get("margin")) for case_id, row in present
                   if row.get("status") in ("met", "not_met", "borderline") and
                   isinstance(row.get("margin"), (int, float)) and math.isfinite(row["margin"])]
        margins[name] = ({"status": "computed", "sampled_min": min(v for _, v in numeric),
                          "sampled_max": max(v for _, v in numeric),
                          "unit": next((row.get("unit", "unknown") for _, row in present), "unknown"),
                          "cases": [case_id for case_id, _ in numeric],
                          "complete_case_count": sum(case.get("status") == "complete" for case in cases),
                          "available_case_count": len(numeric),
                          "interpretation": "actual listed cases with a finite assessed margin; not a continuous-range bound or probability"}
                         if numeric else {"status": "unknown", "reason": "no reliable margin is available"})
    stability_cases = [{"candidate_id": case.get("member_id", case.get("candidate_id")),
                        "case_status": case.get("status"), **case.get("stability", {})} for case in cases]
    computed = [float(row["growth_rate_s-1"]) for row in stability_cases
                if row.get("case_status") == "complete" and row.get("status") == "computed" and isinstance(row.get("growth_rate_s-1"), (int, float))
                and math.isfinite(row["growth_rate_s-1"])]
    stability = ({"status": ("computed_for_listed_cases" if len(computed) == len(cases) else "computed_for_some_cases"), "growth_rate_s-1": {
                    "sampled_min": min(computed), "sampled_max": max(computed), "unit": "s^-1"},
                  "cases": stability_cases}
                 if computed else
                 {"status": "unknown_or_not_applicable_for_all_cases", "cases": stability_cases,
                  "reason": "stability remains explicitly unknown or not applicable where it was not computed"})
    return {"status": "computed_for_available_metrics" if any(x["status"] == "computed" for x in envelope.values()) else
            "no_computed_energy_metrics",
            "complete_case_count": len(complete), "listed_case_count": len(cases),
            "net_and_inventory_metrics": envelope, "constraint_margins": margins,
            "stability": stability}


def pairwise_deltas(comparison, comparison_kind=None):
    deltas = []
    for pair in comparison.get("pairwise_comparisons", []):
        row = dict(pair)
        if comparison_kind is not None:
            row["comparison_kind"] = comparison_kind
        left = next((x for x in comparison.get("candidates", []) if x.get("member_id") == pair.get("left")), {})
        right = next((x for x in comparison.get("candidates", []) if x.get("member_id") == pair.get("right")), {})
        if pair.get("status") == "not_comparable":
            row["observed_difference_interpretation"] = "not computed: task, boundary, resource, solver, or constraint contracts are not directly comparable"
            deltas.append(row)
            continue
        left_net = left.get("metrics", {}).get("inventory_adjusted_useful_net_J")
        right_net = right.get("metrics", {}).get("inventory_adjusted_useful_net_J")
        if isinstance(left_net, (int, float)) and isinstance(right_net, (int, float)):
            row["observed_inventory_adjusted_net_delta_J"] = right_net - left_net
        constraint_deltas = {}
        for name in sorted(set(left.get("constraints", {})) & set(right.get("constraints", {}))):
            a = left["constraints"][name].get("margin")
            b = right["constraints"][name].get("margin")
            if isinstance(a, (int, float)) and isinstance(b, (int, float)):
                constraint_deltas[name] = {"left_margin": a, "right_margin": b,
                                           "delta_right_minus_left": b - a,
                                           "unit": left["constraints"][name].get("unit", "unknown")}
        row["observed_constraint_margin_differences"] = constraint_deltas
        changed_parameters = []
        left_parameters = left.get("parameters", {})
        right_parameters = right.get("parameters", {})
        for name in sorted(set(left_parameters) | set(right_parameters)):
            a = left_parameters.get(name)
            b = right_parameters.get(name)
            if a == b:
                continue
            changed_parameters.append({"parameter_id": name,
                "left": a, "right": b,
                "left_contract": left.get("parameter_contracts", {}).get(name),
                "right_contract": right.get("parameter_contracts", {}).get(name)})
        row["changed_input_parameters"] = changed_parameters
        left_models = left.get("selected_model_contracts", {})
        right_models = right.get("selected_model_contracts", {})
        row["changed_model_contract_ids"] = sorted(
            name for name in set(left_models) | set(right_models)
            if left_models.get(name) != right_models.get(name))
        left_processes = left.get("process_contracts", {})
        right_processes = right.get("process_contracts", {})
        row["changed_process_contract_ids"] = {
            section: sorted(name for name in set(left_processes.get(section, {})) | set(right_processes.get(section, {}))
                            if left_processes.get(section, {}).get(name) != right_processes.get(section, {}).get(name))
            for section in sorted(set(left_processes) | set(right_processes))}
        row["observed_difference_interpretation"] = "actual saved result difference; not an error bound or probability"
        deltas.append(row)
    return deltas


def model_error_declarations(semantic):
    """Read the executable declarations shared by manual and coordinator runs."""
    declarations=[]
    for section in ("closures","computed_processes","conserved_processes"):
        for row in semantic.get(section,[]):
            err=row.get("model_error",{})
            if isinstance(err,dict) and err.get("status")=="bounded":
                declarations.append((section,str(row.get("id","")),err))
    factors={err.get("factor") for _,_,err in declarations}
    if not all(isinstance(x,str) and x.strip() for x in factors):
        raise ValueError("model-error factors must be nonempty names")
    support=semantic.get("physical_task",{}).get("model_error_joint_support")
    if support is not None:
        if (not isinstance(support,dict) or support.get("interpretation")!="exhaustive_discrete"
                or not isinstance(support.get("samples"),list) or not support["samples"]):
            raise ValueError("invalid explicit joint model-error support")
    return declarations, factors, support


def validate_model_error_samples(semantic, samples):
    declarations, factors, support = model_error_declarations(semantic)
    if not declarations:
        raise ValueError("model input has no bounded model-error declarations")
    for sample in samples:
        if not isinstance(sample,dict) or set(sample)!=factors:
            raise ValueError("each explicit joint sample must specify every declared factor")
        if support is not None and sample not in support["samples"]:
            raise ValueError("joint model-error sample is outside the declared discrete support")
        for _,ident,err in declarations:
            value=sample[err["factor"]]
            if (isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value)
                    or not isinstance(err.get("lower"),(int,float)) or not isinstance(err.get("upper"),(int,float))
                    or not err["lower"]<=value<=err["upper"]):
                raise ValueError(f"sample for {ident} is not finite or outside its declared range")


def model_error_sample_plan(semantic):
    declarations, factors, support = model_error_declarations(semantic)
    if not declarations:
        return [], "no bounded executable model-error declarations"
    if support is not None:
        samples = support["samples"]
        basis = "explicit exhaustive discrete joint support"
    elif len(factors) == 1:
        # The existing single-factor endpoint study varies one shared factor
        # together at every affected output. These are observations only.
        factor = next(iter(factors))
        low = max(err["lower"] for _, _, err in declarations)
        high = min(err["upper"] for _, _, err in declarations)
        samples = [{factor: low}] if low == high else [{factor: low}, {factor: high}]
        basis = "endpoints of one shared declared factor, sampled observations"
    else:
        return [], "multiple factors without a declared executable joint sampling plan"
    validate_model_error_samples(semantic, samples)
    unique = {json.dumps(sample, sort_keys=True): sample for sample in samples}
    return list(unique.values()), basis


def write_model_error_sample(model, sample, input_path):
    import toml

    validate_model_error_samples(model.get("semantic", {}), [sample])
    case = deepcopy(model)
    for _, _, error in model_error_declarations(case["semantic"])[0]:
        error["sample"] = sample[error["factor"]]
    with Path(input_path).open("x", encoding="utf8") as stream:
        stream.write(toml.dumps(case))


def run_model_error_samples(model_input, specification):
    """Execute explicit joint factors through the existing production entry.

    Each factor is assigned at every declared output carrying that factor;
    the joint list is supplied by the caller and no independence is assumed.
    Failures remain records. This is not a separate evaluator or candidate type.
    """
    source=resolve(model_input)
    model=tomllib.loads(source.read_text(encoding="utf8"))
    spec=deepcopy(specification)
    samples=spec.get("samples",[])
    existing=spec.get("existing_samples",[])
    if not isinstance(samples,list) or not isinstance(existing,list) or not (samples or existing):
        raise ValueError("model-error run needs explicit joint samples or existing evaluated samples")
    if not all(isinstance(row,dict) and row.get("input") and row.get("result") for row in existing):
        raise ValueError("each existing model-error sample needs its input and result")
    validate_model_error_samples(model.get("semantic", {}), samples)
    settings=spec.get("solve_settings",{})
    dt=finite(settings.get("dt"),"model-error dt")
    tol=finite(settings.get("tol"),"model-error tolerance")
    trajectory_tol=finite(settings.get("trajectory-tol"),"model-error trajectory tolerance")
    steps=settings.get("steps")
    if dt<=0 or tol<=0 or trajectory_tol<=0 or not isinstance(steps,int) or isinstance(steps,bool) or steps<=0:
        raise ValueError("model-error run needs positive dt, steps and tolerances")
    timeout=finite(spec.get("timeout_s",1800),"model-error single-task timeout")
    if timeout<=0: raise ValueError("model-error timeout must be positive")
    library = resolve(spec["process_model_library"]) if spec.get("process_model_library") else None
    if library is not None and not library.is_dir():
        raise ValueError("process model library must be an existing directory")
    output=resolve(spec["output_dir"])
    if output.exists(): raise FileExistsError(f"refusing to overwrite model-error run directory: {output}")
    output.mkdir(parents=True)
    records=deepcopy(existing)
    (output/"model_error_execution.json").write_text(json.dumps({"source":rel(source),"cases":records},indent=2),encoding="utf8")
    for index,sample in enumerate(samples,1):
        input_path=output/f"case-{index:04d}.toml"
        write_model_error_sample(model, sample, input_path)
        run_dir=output/f"case-{index:04d}"
        result=run_dir/"result.toml"
        log=output/f"case-{index:04d}.log"
        cmd=[spec.get("julia","julia"),f"--project={ROOT}","--startup-file=no",str(ROOT/"scripts"/"run.jl"),
             "--semantic-input",str(input_path),"--run-dir",str(run_dir),"--solve","implicit",
             "--dt",str(dt),"--steps",str(steps),"--tol",str(tol),"--trajectory-tol",str(trajectory_tol)]
        env = None
        if library is not None:
            cmd.insert(3, str(ROOT/"scripts"/"semantic_model_registry_dispatch.jl"))
            env = {**os.environ, "FUSIONCONCEPT_PROCESS_MODEL_LIBRARY": str(library)}
        started=time.monotonic(); status="finished"; code=None
        try:
            with log.open("w",encoding="utf8") as stream:
                proc=subprocess.run(cmd,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT,
                                    timeout=timeout,check=False,env=env)
                code=proc.returncode
        except subprocess.TimeoutExpired:
            status="timeout"
        except OSError as exc:
            status="launch_failed"
            log.write_text(str(exc),encoding="utf8")
        elapsed=time.monotonic()-started
        records.append({"member_id":f"model-error-{index:04d}","input":rel(input_path),"result":rel(result),
                        "factor_samples":sample,"execution_status":status,"exit_code":code,
                        "elapsed_seconds":elapsed,"log":rel(log)})
        (output/"model_error_execution.json").write_text(json.dumps({"source":rel(source),"cases":records},indent=2),encoding="utf8")
    return records


def build_manifest_report(manifest_path, output_path):
    manifest = (manifest_path if isinstance(manifest_path, dict) else
                json.loads(resolve(manifest_path).read_text(encoding="utf8")))
    if manifest.get("schema") != "r7_uncertainty_manifest_v1":
        raise ValueError("unsupported uncertainty manifest schema")
    out = resolve(output_path)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {out}")
    resolution = float(manifest.get("relative_comparison_resolution", 1e-3))
    if not math.isfinite(resolution) or resolution <= 0:
        raise ValueError("relative comparison resolution must be finite and positive")
    task_reports = []
    first_comparison = None
    for task in manifest.get("tasks", []):
        task_group = str(task.get("task_group", "unspecified-task"))
        scenario_cfg = task.get("scenario_report")
        run_spec = task.get("scenario_run")
        if run_spec:
            if scenario_cfg:
                raise ValueError("specify scenario_run or scenario_report, not both")
            run_dir = resolve(run_spec["output_dir"])
            settings = run_spec.get("solve_settings", {})
            cmd = [run_spec.get("julia", "julia"), f"--project={ROOT}", "--startup-file=no",
                   str(ROOT / "scripts" / "semantic_parameter_scenarios.jl"),
                   str(resolve(run_spec["model_input"])), str(run_dir), "--scenario-file",
                   str(resolve(run_spec["scenario_file"]))]
            for key in ("dt", "steps", "tol", "trajectory-tol"):
                if key in settings:
                    cmd.extend(["--" + key, str(settings[key])])
            subprocess.run(cmd, cwd=ROOT, check=True)
            scenario_cfg = run_dir / "scenario_report.toml"
        scenarios = []
        parameter_declarations = task.get("parameter_declarations", {})
        if scenario_cfg:
            scenario_report = tomllib.loads(resolve(scenario_cfg).read_text(encoding="utf8"))
            parameter_declarations = scenario_report.get("parameters", parameter_declarations)
            for scenario in scenario_report.get("scenarios", []):
                item = inspect_candidate({"member_id": scenario.get("scenario", "scenario"),
                    "input": scenario.get("scenario_input"), "result": scenario.get("scenario_result")})
                item["scenario_name"] = scenario.get("scenario")
                item["parameter_values"] = scenario.get("parameter_values", {})
                item["scenario_execution"] = {key: scenario.get(key) for key in
                    ("solver_status", "accepted_steps", "requested_steps", "scenario_process_error")}
                scenarios.append(item)
        else:
            for row in task.get("parameter_scenarios", []):
                item = inspect_candidate(row)
                item["parameter_values"] = row.get("parameter_values", {})
                scenarios.append(item)
        scenario_comparison = compare_candidates([{
            "member_id": row.get("member_id", row.get("scenario_name", row.get("candidate_id"))),
            "input": row.get("input"), "result": row.get("result")}
            for row in scenarios], resolution, task_group=task_group)
        scenario_differences = pairwise_deltas(scenario_comparison, "parameter_sensitivity")
        for difference in scenario_differences:
            for case in scenarios:
                if case.get("member_id") in (difference.get("left"), difference.get("right")):
                    difference.setdefault("parameter_values_by_member", {})[case["member_id"]] = case.get("parameter_values", {})
        candidate_sets = []
        model_error_runs = []
        for original_spec in task.get("candidate_comparisons", []):
            spec=deepcopy(original_spec)
            for candidate in spec.get("candidates",[]):
                request=candidate.pop("model_error_run",None)
                if request is not None:
                    if "model_error_samples" in candidate:
                        raise ValueError("choose existing model-error samples or a run, not both")
                    records=run_model_error_samples(candidate["input"],request)
                    candidate["model_error_samples"]=records
                    model_error_runs.append({"candidate_input":candidate["input"],"cases":records})
            comparison = compare_candidates(spec.get("candidates", []), resolution,
                task_group=task_group, additional_unknowns=task.get("unknown_error_sources", []),
                allow_time_discretization=spec.get("kind") in ("numerical", "discretization"))
            comparison["comparison_id"] = spec.get("comparison_id", "comparison")
            comparison["comparison_kind"] = spec.get("kind", "candidate")
            comparison["observed_differences"] = pairwise_deltas(comparison, comparison["comparison_kind"])
            candidate_sets.append(comparison)
            if first_comparison is None:
                first_comparison = comparison
        task_reports.append({
            "task_group": task_group,
            "task_kind": task.get("task_kind", "unspecified"),
            "task_description": task.get("task_description", ""),
            "parameter_scenarios": {
                "parameters": parameter_declarations,
                "cases": scenarios,
                "pairwise_observed_differences": scenario_differences,
                "pairwise_comparison_status": scenario_comparison.get("status"),
                "propagated_actual_metrics": explicit_case_envelopes(scenarios),
                "probability_distribution": "not_assumed",
                "model_error": "not inferred from parameter variation"},
            "model_error_runs": model_error_runs,
            "model_and_discretization_differences": [x for x in candidate_sets
                if x["comparison_kind"] in ("model", "discretization", "numerical")],
            "model_differences": [x for x in candidate_sets if x["comparison_kind"] == "model"],
            "discretization_differences": [x for x in candidate_sets if x["comparison_kind"] == "discretization"],
            "numerical_differences": [x for x in candidate_sets if x["comparison_kind"] == "numerical"],
            "candidate_comparisons": [x for x in candidate_sets
                if x["comparison_kind"] not in ("model", "discretization", "numerical")],
            "process_contract_evidence": (scenarios[0].get("process_contracts", {}) if scenarios else {}),
            "parameter_contract_evidence": (scenarios[0].get("parameter_contracts", {}) if scenarios else {}),
            "unknown_error_sources": task.get("unknown_error_sources", []),
            "limitations": task.get("limitations", [])})

    has_actual_evaluation = any(
        any(case.get("status") == "complete" for case in task["parameter_scenarios"]["cases"]) or
        any(comparison.get("eligible_count", 0) > 0 for comparison in
            task["candidate_comparisons"] + task["model_and_discretization_differences"])
        for task in task_reports)
    report = {"schema": "r7_uncertainty_propagation_v2", "status": "computed" if has_actual_evaluation else "incomplete",
              "relative_comparison_resolution": resolution,
              "tasks": task_reports,
              "source_separation": {"parameter_variation": "actual listed input scenarios",
                                    "model_error_propagation": "declared process-output discrepancy samples re-solved through the common pipeline; finite sample envelopes are not continuous bounds",
                                    "model_difference": "actual listed applicable model results; unknown unless a model comparison is supplied",
                                    "discretization_difference": "actual listed mesh or time-step results; unknown unless a discretization comparison is supplied",
                                    "numerical_error": "solver tolerances and actual time windows are recorded; no convergence/error bound is inferred without a separate numerical study",
                                    "unquantified_error": "retained as unknown; not replaced by parameter scans or observed differences"},
              "evidence_limit": "finite-window declared-task evidence only; no probability, confidence interval, general error bound, cycle-closure claim, net-energy claim, or device prediction"}
    if first_comparison is not None:
        report["task_group"] = first_comparison["task_group"]
        report["candidate_comparison"] = first_comparison
        first_candidate = next((x for x in first_comparison["candidates"] if x.get("status") == "complete"), None)
        report["task_scope"] = {"physical_task": first_candidate.get("task", {}) if first_candidate else {},
                                "initial_inventory_J": first_candidate.get("initial_inventory_total_J") if first_candidate else None}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf8")
    print(json.dumps({"output": relative_path(out), "status": report["status"],
                      "tasks": len(task_reports),
                      "comparisons": sum(len(x["model_and_discretization_differences"]) + len(x["candidate_comparisons"]) for x in task_reports)},
                     ensure_ascii=False))


def resolve(path):
    p = Path(path)
    return p.resolve() if p.is_absolute() else (ROOT / p).resolve()


def rel(path):
    p = resolve(path)
    try:
        return p.relative_to(ROOT).as_posix()
    except ValueError:
        return str(p)


def read_toml(path):
    return tomllib.loads(resolve(path).read_text(encoding="utf8"))


def finite(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{label} is unavailable or non-finite: {value!r}")
    return float(value)


def actual_case(input_path, result_path):
    source = read_toml(input_path)
    result = read_toml(result_path)
    configured = resolve(result.get("run", {}).get("config_path", ""))
    if configured != resolve(input_path):
        raise ValueError(f"saved result {result_path} was produced from a different input")
    solver = result.get("solver", {})
    if solver.get("status") != "converged" or solver.get("completed_steps") != solver.get("requested_steps"):
        raise ValueError(f"solve is incomplete for {result_path}")
    ref = result.get("semantic_reference", {})
    if ref.get("capabilities", {}).get("full_evaluation", {}).get("status") != "computed_for_declared_task":
        raise ValueError(f"common evaluation is incomplete for {result_path}")
    if ref.get("model_applicability_status") != "within_executable_declared_domains":
        raise ValueError(f"model applicability is not established for {result_path}")
    energy = ref.get("system_energy", {})
    if energy.get("status") != "computed":
        raise ValueError(f"finite-window energy evaluation is incomplete for {result_path}")
    useful = finite(energy.get("inventory_adjusted_useful_net_J"), "inventory-adjusted finite-window useful net")
    stability = ref.get("stability", {}).get("window", {})
    if stability.get("status") != "computed":
        raise ValueError(f"window stability is not computed for {result_path}: {stability.get('failure', '')}")
    constraints = ref.get("engineering_constraints", {}).get("constraints", {})
    if not constraints:
        raise ValueError(f"no engineering constraints were evaluated for {result_path}")
    margins = {}
    for name, item in sorted(constraints.items()):
        if item.get("required", True):
            margins[name] = {"value": finite(item.get("worst_value", item.get("value")), f"constraint {name} value"),
                             "margin": finite(item.get("margin"), f"constraint {name} margin"),
                             "threshold": finite(item.get("threshold"), f"constraint {name} threshold"),
                             "unit": item.get("unit", "unknown"), "status": item.get("status", "unknown")}
    return {"input": rel(input_path), "result": rel(result_path),
            "candidate_id": ref.get("capabilities", {}).get("candidate_id", source.get("candidate", {}).get("id", "unknown")),
            "model_id": source.get("model_id", source.get("semantic", {}).get("model_id", "not_declared")),
            "solver": {"status": solver.get("status"), "completed_steps": solver.get("completed_steps"),
                       "requested_steps": solver.get("requested_steps"), "dt_s": solver.get("dt_s"),
                       "initial_time_s": solver.get("trajectory_initial_time_s"),
                       "tolerance": solver.get("acceptance_tolerance")},
            "task": source.get("semantic", {}).get("physical_task", {}),
            "evaluation": {"status": ref.get("capabilities", {}).get("full_evaluation", {}).get("status"),
                           "result_status": ref.get("result_status"),
                           "finite_window_external_net_J": finite(energy.get("finite_window_external_net_J"), "finite-window external net"),
                           "inventory_adjusted_useful_net_J": useful,
                           "initial_inventory_J": finite(energy.get("initial_inventory_J"), "initial energy inventory"),
                           "constraints": margins,
                           "window_stability": {"method": stability.get("method"),
                                                "duration_s": finite(stability.get("duration_s"), "stability duration"),
                                                "amplification": finite(stability.get("amplification"), "window amplification"),
                                                "growth_rate_s-1": finite(stability.get("growth_rate_s"), "window growth rate")}},
            "selected_model_contracts": ref.get("model_assumption_chain", {}).get("selected_model_contracts", {}),
            "declared_missing_physics": source.get("semantic", {}).get("physical_task", {}).get("missing_physics", [])}


def comparable(a, b):
    if {k:v for k,v in a["task"].items() if k!="system_energy_contract"} != \
       {k:v for k,v in b["task"].items() if k!="system_energy_contract"}:
        raise ValueError("candidate physical-task declarations differ")
    for key in ("completed_steps", "requested_steps", "dt_s", "initial_time_s", "tolerance"):
        x, y = a["solver"].get(key), b["solver"].get(key)
        if x != y:
            raise ValueError(f"candidate solve windows differ at {key}: {x!r} != {y!r}")
    if not math.isclose(a["evaluation"]["initial_inventory_J"], b["evaluation"]["initial_inventory_J"],
                        rel_tol=1e-3, abs_tol=1e-9):
        raise ValueError("candidate initial energy inventories differ beyond the existing comparison tolerance")
    if set(a["evaluation"]["constraints"]) != set(b["evaluation"]["constraints"]):
        raise ValueError("candidate required-constraint sets differ")
    for name in a["evaluation"]["constraints"]:
        x, y = a["evaluation"]["constraints"][name], b["evaluation"]["constraints"][name]
        if (x["unit"], x["threshold"]) != (y["unit"], y["threshold"]):
            raise ValueError(f"candidate constraint {name} contracts differ")


def metric_envelope(cases, selector, label):
    values = [selector(case) for case in cases]
    return {"sampled_min": min(values), "sampled_max": max(values), "unit": label,
            "interpretation": "envelope of the actual listed scenarios only; not a continuous-range bound or probability interval"}


def legacy_inputs_manifest(parameter_path, model_path, relative_resolution):
    """Convert the former positional reports into the common v2 manifest shape."""
    parameter_report = read_toml(parameter_path)
    scenarios = parameter_report.get("scenarios", [])
    parameter_specs = parameter_report.get("parameters", {})
    if not scenarios or not parameter_specs:
        raise ValueError("legacy parameter report must contain actual scenarios and parameter declarations")
    model_report = json.loads(resolve(model_path).read_text(encoding="utf8"))
    if model_report.get("status") not in ("computed_model_difference", "computed"):
        raise ValueError("legacy model/discretization report is incomplete")
    model_rows = model_report.get("models", {})
    model_rows = list(model_rows.values()) if isinstance(model_rows, dict) else list(model_rows)
    if len(model_rows) < 2:
        raise ValueError("legacy model report must contain at least two actual model results")
    comparison_kind = str(model_report.get("comparison_kind", model_report.get("comparison_type", "model"))).lower()
    kind = "discretization" if "mesh" in comparison_kind or "discret" in comparison_kind else "model"
    candidates = []
    for index, row in enumerate(model_rows):
        candidates.append({"member_id": str(row.get("candidate_id", f"model-{index + 1}")),
                           "candidate_id": row.get("candidate_id"),
                           "input": row.get("source_input", row.get("input")),
                           "result": row.get("saved_result", row.get("result"))})
    unknowns = model_report.get("unknown_error_sources", [])
    return {"schema": "r7_uncertainty_manifest_v1", "relative_comparison_resolution": relative_resolution,
            "tasks": [{"task_group": model_report.get("task_group", "legacy-" + Path(model_path).stem),
                "task_kind": "legacy_import", "task_description": "converted from the earlier parameter and model comparison reports",
                "parameter_declarations": parameter_specs,
                "parameter_scenarios": [{"member_id": row.get("scenario", f"scenario-{i + 1}"),
                    "candidate_id": None, "input": row.get("scenario_input"), "result": row.get("scenario_result"),
                    "parameter_values": row.get("parameter_values", {})}
                    for i, row in enumerate(scenarios)],
                "candidate_comparisons": [{"comparison_id": "legacy-model-comparison", "kind": kind,
                                            "candidates": candidates}],
                "unknown_error_sources": unknowns,
                "limitations": ["legacy evidence was imported without assuming case names or model-key identities"]}]}


def main(args):
    if args and args[0] == "--manifest":
        if len(args) != 3:
            raise SystemExit("usage: python scripts/r7_uncertainty_propagation.py --manifest MANIFEST.json OUTPUT.json")
        build_manifest_report(args[1], args[2])
        return
    if len(args) not in (3, 4):
        raise SystemExit("usage: python scripts/r7_uncertainty_propagation.py --manifest MANIFEST.json OUTPUT.json\n   or: python scripts/r7_uncertainty_propagation.py PARAMETER_SCENARIO_REPORT.toml MODEL_DIFFERENCE_REPORT.json OUTPUT.json [RELATIVE_RESOLUTION]")
    parameter_path, model_path, output_path = args[:3]
    relative_resolution = float(args[3]) if len(args) == 4 else 1e-3
    manifest = legacy_inputs_manifest(parameter_path, model_path, relative_resolution)
    build_manifest_report(manifest, output_path)


if __name__ == "__main__":
    main(sys.argv[1:])
