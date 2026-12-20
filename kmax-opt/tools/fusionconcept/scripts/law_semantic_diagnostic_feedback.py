"""Read a declared diagnostic objective from a completed, source-bound trajectory."""

import hashlib
import json
import math
from pathlib import Path
import tomllib


def _read(path):
    with Path(path).open("rb") as stream:
        return tomllib.load(stream)


def _digest(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def _finite(value):
    return type(value) in (float, int) and math.isfinite(value)


def _native_task(source, overlay, result):
    base = source.parent / overlay["base_config"]
    dependency = result["input_dependency_sha256"]["base_config"]
    with base.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != dependency:
            return None
    graph = result["candidate_graph"]["hypergraph"]
    tasks = [op["metadata"]["native_objective_task"] for op in graph["operators"].values()
             if "native_objective_task" in op.get("metadata", {})]
    return tasks[0] if len(tasks) == 1 else None


def _semantic_parent_ready(report, task, name, measurement_only):
    full = report["capabilities"]["full_evaluation"]
    required = ("cycle", "engineering", "assumptions_uncertainty", "boundary_ownership",
                "account_coverage", "objectives", "provenance", "material",
                "stability", "applicability")
    gain_gaps = {"no defined energy gain task", "defined gain or useful net boundary accounting is unavailable"}
    attribution_gaps = {"a failed objective has no editable physical attribution",
                        "required failure attribution is unavailable"}
    energy = report["system_energy"]
    checks, gaps = full["checked_evidence"], set(full["gaps"])
    if full["status"] == "computed_for_declared_task":
        if (not gaps and all(checks.get(k) is True for k in (*required, "attribution", "gain_and_net"))
                and energy["status"] == "computed"):
            return True
        return None
    if (task.get("diagnostic_objective") != name or task.get("search_metric") == "fusion_Q"
            or full["status"] != "incomplete" or not all(checks.get(k) is True for k in required)
            or energy["status"] != "computed" or energy.get("useful_boundary", {}).get("status") != "computed"):
        return None
    if checks.get("attribution") is True and gaps <= gain_gaps:
        return True
    if (measurement_only and checks.get("attribution") is False and gaps & attribution_gaps
            and gaps <= gain_gaps | attribution_gaps and report["objectives"]["objectives"][name]["status"] == "not_met"):
        return False
    return None


def _trajectory(solver, result):
    steps = solver["requested_steps"]
    dt, start = solver["dt_s"], solver["trajectory_initial_time_s"]
    samples = result["implicit_trajectory"]
    if (solver["status"] != "converged" or type(steps) is not int or steps <= 0
            or type(solver["completed_steps"]) is not int or solver["completed_steps"] != steps or len(samples) != steps
            or not _finite(start) or not _finite(dt) or dt <= 0):
        return None
    for index, sample in enumerate(samples, start=1):
        expected = start + dt * index
        if (not _finite(sample.get("time_s")) or not _finite(sample.get("scaled_residual_norm"))
                or not math.isclose(sample["time_s"], expected, rel_tol=1e-11, abs_tol=abs(dt) * 1e-10)):
            return None
    if result["run"]["time_s"] != samples[-1]["time_s"]:
        return None
    return {"start_s": start, "end_s": start + steps * dt, "accepted_steps": steps}


def _objective(task, name, report, window):
    row = report["objectives"]["objectives"][name]
    metric = row["metric"]
    if metric == "fusion_Q" and name == "fusion_Q" and task.get("search_metric") == "fusion_Q":
        contract = task["fusion_q"]
        q = report["system_energy"]["fusion_q"]
        drive, release = q["external_drive_J"], q["fusion_yield_J"]
        resolution = q["effective_input_resolution_J"]
        if (q["status"] != "computed" or not _finite(drive) or not _finite(release) or not _finite(resolution)
                or not 0 <= resolution < drive or release < 0 or not q.get("drive_contributions") or not q.get("reactions")
                or q["window"]["accepted_steps"] != window["accepted_steps"]
                or row["value"] != q["value"] or not math.isclose(q["value"], release / drive, rel_tol=1e-10)
                or any(not math.isclose(q["window"][key], window[key], rel_tol=1e-10, abs_tol=1e-15)
                       or not math.isclose(contract[key], window[key], rel_tol=1e-10, abs_tol=1e-15)
                       for key in ("start_s", "end_s"))):
            return None
        declaration = {"metric": metric, "threshold": contract["target"], "comparison": ">=", "unit": "1"}
    else:
        declarations = [item for item in task.get("objectives", []) if item.get("id") == name]
        if (len(declarations) != 1 or name not in task.get("required_objectives", [])
                or declarations[0].get("required", True) is not True):
            return None
        declaration = declarations[0]
    if (row.get("required") is not True or row.get("status") not in ("met", "borderline", "not_met")
            or not row.get("unit") or any(not _finite(row.get(k)) for k in ("threshold", "margin", "value"))
            or any(row.get(k) != declaration.get(k) for k in ("metric", "threshold", "unit", "comparison"))):
        return None
    direction = {"<=": -1, ">=": 1}.get(row["comparison"])
    if direction is None or not math.isclose(row["margin"], direction * (row["value"] - row["threshold"]),
                                             rel_tol=1e-10, abs_tol=1e-15):
        return None
    return row


def _stability_evidence(report):
    raw = report.get("stability", {})
    branches = {k: raw[k] for k in ("window", "equilibrium") if isinstance(raw.get(k), dict)}
    if not branches and raw.get("kind") in ("dynamic_window", "equilibrium"):
        branches["window" if raw["kind"] == "dynamic_window" else "equilibrium"] = raw
    fields = ("status", "kind", "reason", "method", "duration_s", "amplification", "growth_rate_s-1",
              "growth_rate_s", "perturbation_scope")
    return {name: {k: row[k] for k in fields if k in row} for name, row in branches.items()}


def _semantic_services(sem, task):
    """Bind the externally supplied ports, their actual equations and fixed input values."""
    objects = {("parameter", row["id"]): row for row in sem.get("parameters", [])}
    objects.update({("process", row["id"]): row for row in sem.get("computed_processes", [])})
    inputs = {name for name, role in task.get("boundary_uses", {}).items() if role == "input"}
    bound = {row["id"]: row for row in sem.get("conserved_processes", []) if row.get("boundary_id") in inputs}
    pending = list(bound.values())
    dependencies = {}
    while pending:
        for reference in pending.pop().get("inputs", {}).values():
            if isinstance(reference, str) and reference not in dependencies:
                item = objects.get(tuple(reference.split(":", 1)))
                if item is not None:
                    dependencies[reference] = item
                    pending.append(item)
    return {"producers": bound, "upstream": dependencies}


def diagnostic_feedback(source, path, objective_id, *, measurement_only=False):
    """Return measured feedback for an explicitly named diagnostic task, or None."""
    try:
        source = Path(source)
        raw, result = _read(source), _read(path)
        if _digest(raw) != _digest(result["input_declaration_snapshot"]):
            return None
        window = _trajectory(result["solver"], result)
        if window is None:
            return None
        parent_ready = True
        if "semantic" in raw:
            family, report = "semantic", result["semantic_reference"]
            task = raw["semantic"]["physical_task"]
            parent_ready = _semantic_parent_ready(report, task, objective_id, measurement_only)
            if _digest(task) != _digest(report["physical_task"]) or parent_ready is None:
                return None
        elif "semantic_graph" in raw:
            family, report = "semantic_graph", result["native_spatial_account"]
            if objective_id != "fusion_Q":
                return None
            task = _native_task(source, raw["semantic_graph"], result)
        else:
            return None
        if task is None:
            return None
        row = _objective(task, objective_id, report, window)
        snapshot = report["initial_inventory_snapshot"]
        energy = snapshot["energy_J"]
        if (row is None or snapshot.get("status") != "computed" or not isinstance(energy, dict)
                or not energy or not all(_finite(value) for value in energy.values())):
            return None
        capabilities = report["capabilities"]
        full = capabilities["full_evaluation"]
        if "status" not in full or not isinstance(full.get("gaps"), list):
            return None
        gates = {"full_evaluation": full, "physical_result": capabilities["result_status"],
                 "model_applicability": report["model_applicability"]["status"],
                 "model_issues": report["model_applicability"].get("issues", []),
                 "engineering": report["engineering_constraints"].get("status"),
                 "account": report["system_energy"].get("status"), "missing_physics": task.get("missing_physics", [])}
        stability = _stability_evidence(report)
        constraints = report["engineering_constraints"].get("constraints", {})
        metrics = []
        missing = []
        for name, measured in [(objective_id, row), *constraints.items()]:
            if not measured.get("required", True):
                continue
            value = measured.get("value", measured.get("worst_value"))
            threshold, margin = measured.get("threshold"), measured.get("margin")
            if not all(_finite(v) for v in (value, threshold, margin)):
                missing.append(name)
                continue
            scale = max(abs(value), abs(threshold), abs(measured.get("resolution", 0)), 1e-300)
            metrics.append((name, measured["status"], max(0.0, -margin/scale)))
        gates["unmeasured_required_constraints"] = missing
        scope = {"family": family, "objective": objective_id, "task": task, "window": window,
                 "initial_inventory": snapshot}
        if family == "semantic":
            scope["boundaries"] = raw["semantic"].get("boundaries", [])
            scope["services"] = _semantic_services(raw["semantic"], task)
        else:
            q = report["system_energy"].get("fusion_q", {})
            scope["services"] = q.get("drive_input_by_boundary_J")
            scope["initial_states"] = q.get("initial_resources")
        return {"result": "diagnostic_only", "input_family": family, "objective_metric": "diagnostic:" + objective_id,
                "objective_value": row["value"], "diagnostic_objective": dict(row, id=objective_id),
                "diagnostic_gates": gates, "diagnostic_task_scope": _digest(scope), "diagnostic_parent_ready": parent_ready,
                "confidence_scope": {"input_family": family, "physical_status": full["status"],
                                     "model_applicability": gates["model_applicability"]},
                "initial_energy_J": energy, "window_stability": stability, "metrics": metrics,
                "violations": sum(status == "not_met" for _, status, _ in metrics),
                "normalized_deficits": sorted((deficit for _, _, deficit in metrics), reverse=True),
                "causes": report.get("failure_feedback", {}).get("causes", [])}
    except (OSError, ValueError, TypeError, KeyError, AttributeError, ArithmeticError):
        return None
