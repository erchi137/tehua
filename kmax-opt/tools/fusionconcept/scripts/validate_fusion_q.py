"""Build and exercise the controlled two-cell Q acceptance case."""
from copy import deepcopy
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import math
import subprocess
import sys
import tomllib

import toml
from r7_comparison import FUSION_Q, METRIC, compare_candidates
from r7_uncertainty_propagation import build_manifest_report, model_error_sample_plan, write_model_error_sample
from semantic_julia_command import julia_command


ROOT = Path(__file__).resolve().parents[1]
DT = 0.00625
STEPS = 40
TOL = 1e-9
DRIVE = [240_000.0, 240_000.0]
GROUP = "controlled-burn"


def load(path):
    with path.open("rb") as stream:
        return tomllib.load(stream)


def write(path, data):
    path.write_text(toml.dumps(data), encoding="utf-8")


def evaluation_record(directory, name, *, member_id=None, fine=False, samples=False):
    def record(label, input_name=None):
        return {"input": str(directory / f"{input_name or label}.toml"),
                "result": str(directory / f"{label}-eval" / "result.toml")}

    result = {**record(name), "member_id": member_id or name}
    if fine:
        result["numerical_refinement"] = record(f"{name}-fine", name)
    if samples:
        result["model_error_samples"] = [record(f"{name}-error-{i}") for i in (1, 2)]
    return result


def controlled_model(area, model_error=0.02):
    data = load(ROOT / "models/law_core/capability_c_dt_wall_exchange.toml")
    sem = data["semantic"]
    task = sem["physical_task"]
    plasma = sem["stores"][0]
    # A species-rate scale and an inventory scale have different units.
    # 1e17 particles/(m³ s) allows a 1e8 local rate residual at TOL, well
    # below the nominal reaction rate and above Float64 state differencing.
    for store in sem["stores"]:
        if store["quantity"] == "species_density":
            store["reference_rate_scale"] = 1e17
    field = {key: plasma[key] for key in ("shape", "space", "spatial_extents")}
    sem["parameters"] += [
        {"id": "heater_profile", "unit": "W/m^3", "value": DRIVE, **field},
        {"id": "exchange_surface", "unit": "m^2", "shape": "scalar", "value": area},
        {"id": "extraction_per_area", "unit": "1/(m^2 s)", "shape": "scalar", "value": 4.0},
    ]
    for pid, bid, sign, bindings, nodes in (
        ("heating", "deposited_heating", 1.0, {"power": "parameter:heater_profile"},
         {"power": {"op": "scale", "args": ["$power"], "factor": 1.0}}),
        ("extraction", "plasma_heat_export", -1.0,
         {"energy": "store:electron_energy", "exchange_area": "parameter:exchange_surface",
          "rate": "parameter:extraction_per_area"},
         {"coefficient": {"op": "multiply", "args": ["$exchange_area", "$rate"], "unit": "1/s", "shape": "scalar"},
          "power": {"op": "multiply", "args": ["$energy", "coefficient"]}}),
    ):
        nodes["power"].update(unit="W/m^3", shape="cells")
        sem["conserved_processes"].append({
            "id": pid, "balance_kind": "external_boundary", "boundary_id": bid,
            "contributions": [{"store": "electron_energy", "coefficient": sign, "unit": "1"}],
            "inputs": bindings, "expression": {"root": "power", "nodes": nodes},
        })
        sem["boundaries"].append({
            "id": bid, "exchange_type": "power", "external_medium": "prescribed_heater" if sign > 0 else "ideal_heat_receiver",
            "category": "deposited_power" if sign > 0 else "heat_output",
            "side": "system_boundary_exchange", "sign": -sign,
        })
        task["boundary_categories"][bid] = "heat"
        task["boundary_uses"][bid] = "input" if sign > 0 else "useful_output"
        task["system_energy_contract"]["required_contributions"].append(f"{pid}:electron_energy")
    task["system_energy_contract"]["required_contributions_basis"] += ", deposited heating and extracted electron heat"
    task["scope"] += "; prescribed deposited heating and adjustable heat extraction area"
    task["missing_physics"].append("ideal heat extraction and imposed heater; formation energy, ion-electron equilibration and hardware validation are outside this controlled burn window")
    task["search_metric"] = "fusion_Q"
    task["required_engineering_constraints"] = ["electron_energy_floor"]
    sem["constraints"] = [{
        "id": "electron_energy_floor", "name": "electron_energy_floor", "process_id": "electron_energy",
        "diagnostic": "value", "unit": "J/m^3", "comparison": ">=", "threshold": 10_000.0,
        "required": True, "aggregation": "minimum", "threshold_basis": "controlled case positive thermal inventory floor",
    }]
    task["fusion_q"] = {
        "boundary": "deposited energy at the plasma boundary",
        "boundary_basis": "imposed power density enters the electron energy balance in both plasma cells",
        "regions": ["plasma"], "drive_boundaries": ["deposited_heating"],
        "external_service_parameters": ["heater_profile", "electron_density", "cell_volumes"],
        "window_kind": "burn_window", "start_s": 0.0, "end_s": DT * STEPS,
        "initial_resource_basis": "identical prepared thermal, wall and species profiles; preparation energy lies outside this burn window",
        "target": 1.0, "target_basis": "scientific break-even for this declared energy meter and window",
        "input_resolution_J": 0.001, "absolute_resolution": 1e-5,
        "resolution_basis": "0.001 J minimum reported drive for this controlled fixture; Q comparison also requires a smaller-step re-solve",
    }
    task["model_error_joint_support"] = {
        "interpretation": "exhaustive_discrete",
        "basis": "controlled two-point rate multiplier exercise; remaining physical model errors are unknown",
        "samples": [{"reaction_rate_bias": sign * model_error, "prescribed_model_bias": 0.0}
                    for sign in (-1, 1)],
    }
    for process in sem["conserved_processes"]:
        port, unit = {
            "reaction": ("ne", "1/m^3"), "wall_cooling": ("energy", "J"),
            "neutron_wall_transfer": ("rate", "1/s"), "heating": ("power", "W/m^3"),
            "extraction": ("exchange_area", "m^2"),
        }[process["id"]]
        reaction = port == "ne"
        limit = model_error if reaction else 0.0
        process["model_error"] = {
            "status": "bounded", "effect": "relative_output", "unit": "1", "shape": "scalar",
            "input_dependence": "constant", "lower": -limit, "upper": limit,
            "basis": "explicit sensitivity for the controlled finite-support exercise",
            "unquantified": "none_for_declared_model_scope",
            "factor": "reaction_rate_bias" if reaction else "prescribed_model_bias",
            "domain": [{"input": port, "comparison": ">=", "value": 0.0, "unit": unit}],
        }
    return data


def prepare(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for label, area in (("a", 1.0), ("b", 0.05)):
        data = controlled_model(area)
        data["candidate"].update(id=label, name=f"controlled extraction {label}")
        write(directory / f"{label}.toml", data)
    anchor = load(directory / "b.toml")
    for name in ("zero-reaction", "zero-drive", "tiny-drive", "missing-drive", "other-service"):
        data = deepcopy(anchor)
        sem = data["semantic"]
        data["candidate"].update(id=name, name=name)
        if name == "zero-reaction":
            next(row for row in sem["stores"] if row["id"] == "deuterium")["initial_value"] = [0.0, 0.0]
        elif name == "missing-drive":
            sem["physical_task"]["fusion_q"]["drive_boundaries"] = ["unavailable_driver_meter"]
        else:
            power = {"zero-drive": 0.0, "tiny-drive": 0.001, "other-service": 237_600.0}[name]
            next(row for row in sem["parameters"] if row["id"] == "heater_profile")["value"] = [power, power]
        write(directory / f"{name}.toml", data)

    data = deepcopy(anchor)
    sem = data["semantic"]
    task = sem["physical_task"]
    data["candidate"].update(id="upstream-meter", name="meter at the driver buffer inlet")
    sem["regions"].append({"id": "driver", "geometry_kind": "declared two-channel driver buffer", "owner": "declared_system"})
    electron_store = next(row for row in sem["stores"] if row["id"] == "electron_energy")
    sem["stores"].append({**electron_store, "id": "drive_buffer", "region_id": "driver",
                           "ownership": "driver_buffer", "initial_value": [1000.0, 1000.0]})
    heater = next(row for row in sem["conserved_processes"] if row["id"] == "heating")
    transfer = deepcopy(heater)
    transfer.update(id="driver_delivery", balance_kind="internal_exchange")
    transfer.pop("boundary_id")
    transfer["contributions"] = [*transfer["contributions"], {"store": "drive_buffer", "coefficient": -1.0, "unit": "1"}]
    sem["conserved_processes"].append(transfer)
    heater["contributions"][0]["store"] = "drive_buffer"
    heater["expression"]["nodes"]["power"]["factor"] = 1.1
    task["cell_volume_measures"]["drive_buffer"] = "cell_volumes"
    energy = task["system_energy_contract"]
    energy["inventory_owners"]["drive_buffer"] = "upstream driver buffer energy"
    energy["required_contributions"].remove("heating:electron_energy")
    energy["required_contributions"] += ["heating:drive_buffer", "driver_delivery:drive_buffer", "driver_delivery:electron_energy"]
    task["fusion_q"].update(boundary="energy at the upstream driver buffer inlet",
                            boundary_basis="meter at the inlet upstream of the separate internal delivery to plasma",
                            regions=["plasma", "driver"])
    write(directory / "other-boundary.toml", data)

    data = deepcopy(anchor)
    data["candidate"].update(id="unrelated-label", name="opaque name")
    data["semantic"]["model_id"] = "different_label"
    sem = data["semantic"]
    next(row for row in sem["conserved_processes"] if row["id"] == "reaction")["id"] = "event_source"
    task = sem["physical_task"]
    task["required_material_contributions"] = [value.replace("reaction:", "event_source:")
                                                for value in task["required_material_contributions"]]
    energy = task["system_energy_contract"]
    energy["release_processes"] = ["event_source"]
    energy["required_contributions"] = [value.replace("reaction:", "event_source:") for value in energy["required_contributions"]]
    write(directory / "renamed.toml", data)
    data = controlled_model(0.052)
    data["candidate"].update(id="overlapping", name="slightly different heat extraction")
    write(directory / "overlap.toml", data)

    original = ROOT / "models/baseline/mirror.toml"
    mirror = load(original)
    sem = mirror["semantic"]
    task = sem["physical_task"]
    task["search_metric"] = "fusion_Q"
    task["fusion_q"] = {
        **anchor["semantic"]["physical_task"]["fusion_q"],
        "boundary": "declared mirror thermal reservoir",
        "regions": [row["id"] for row in sem["regions"]],
        "drive_boundaries": [key for key, value in task["boundary_uses"].items() if value == "input"],
        "external_service_parameters": [], "end_s": 40 * 5e-7,
    }
    write(directory / "mirror-q.toml", mirror)
    for name in ("a", "b", "renamed", "overlap"):
        data = load(directory / f"{name}.toml")
        samples, _ = model_error_sample_plan(data["semantic"])
        for index, sample in enumerate(samples, 1):
            path = directory / f"{name}-error-{index}.toml"
            if not path.exists():
                write_model_error_sample(data, sample, path)


def solve(directory, cases, workers):
    """Use the production solver and preserve each evaluation and log."""
    julia = julia_command()

    def run(case):
        name, input_path, dt, steps, tol = case
        output = directory / f"{name}-eval"
        if (output / "result.toml").is_file():
            return
        command = [*julia, "scripts/run.jl",
                   "--semantic-input", str(input_path), "--run-dir", str(output), "--solve", "implicit",
                   "--dt", str(dt), "--steps", str(steps), "--tol", str(tol)]
        with (directory / f"{name}.log").open("w", encoding="utf-8") as log:
            subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=360)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run, cases))


def evaluate(directory, workers, mode):
    def standard(name, input_name=None, steps=STEPS):
        return name, directory / f"{input_name or name}.toml", DT * STEPS / steps, steps, TOL

    error_cases = [standard(f"{name}-error-{i}") for name in ("a", "b", "renamed", "overlap") for i in (1, 2)]
    if mode == "roots":
        cases = [standard(name) for name in ("a", "b")] + [
            standard(f"{name}-fine", name, 2 * STEPS) for name in ("a", "b")]
        cases += error_cases[:4]
    else:
        cases = [standard(name) for name in ("zero-reaction", "zero-drive", "tiny-drive", "missing-drive",
                                              "other-service", "other-boundary", "renamed", "overlap")]
        cases += [standard(f"{name}-fine", name, 2 * STEPS) for name in ("renamed", "overlap")]
        cases += error_cases[4:]
        cases += [("mirror", ROOT / "models/baseline/mirror.toml", 5e-7, 40, 0.001),
                  ("mirror-q", directory / "mirror-q.toml", 5e-7, 40, 0.001)]
    solve(directory, cases, workers)


def nominal_pair(directory):
    return [evaluation_record(directory, label, member_id=member, fine=True, samples=True)
            for label, member in (("a", "seed"), ("b", "seed-2"))]


def search_inputs(directory):
    candidates = nominal_pair(directory)
    manifest = {"schema": "r7_uncertainty_manifest_v1", "tasks": [
        {"task_group": GROUP, "candidate_comparisons": [{"candidates": candidates}]}]}
    report_path = directory / "root-comparison.json"
    if not report_path.exists():
        build_manifest_report(manifest, report_path)
    comparison = json.loads(report_path.read_text(encoding="utf-8"))["candidate_comparison"]
    assert comparison["metric"] == FUSION_Q and comparison["ranked_order"] == ["seed-2", "seed"], comparison["status"]
    write(directory / "search.toml", {"search": {
        "seed": 178, "seed_input": candidates[0]["input"], "seed_result": candidates[0]["result"],
        "seed_group": GROUP, "children_per_generation": 1, "generations": 2, "max_proposals": 4,
        "record_gaps_only": True, "numeric_limit_s": 900.0, "task_limit_s": 240.0,
        "model_error_evidence_reports": [str(report_path)],
    }})
    search = [sys.executable, str(ROOT / "scripts/law_semantic_search.py"),
              "--run-dir", str(directory / "search"), "--initialize-only"]
    subprocess.run([*search, "--config", str(directory / "search.toml")], cwd=ROOT, check=True)
    subprocess.run([*search, "--resume", "--add-seed-group", GROUP, "--add-comparable-seed",
                    "--add-seed-input", candidates[1]["input"], "--add-seed-result", candidates[1]["result"],
                    "--credible-comparison-report", str(report_path)], cwd=ROOT, check=True)


def audit_trajectory(result):
    """Independently integrate the fixture's actual event and net drive traces."""
    source = result["input_declaration_snapshot"]["semantic"]
    params = {row["id"]: row["value"] for row in source["parameters"]}
    processes = {row["balance_kind"]: row for row in source["conserved_processes"]
                 if row["balance_kind"] == "reaction"}
    reaction = processes["reaction"]
    heating = next(row for row in source["conserved_processes"]
                   if row.get("boundary_id") == "deposited_heating")
    contribution = heating["id"] + ":" + heating["contributions"][0]["store"]
    graph = result["semantic_compilation"]
    operators = result["candidate_graph"]["hypergraph"]["operators"]
    reaction_op = graph["processes"][reaction["id"]]["model_operator"]
    drive_op = graph["contributions"][contribution]["operator"]
    rates, drive = [], []
    previous = result["solver"]["trajectory_initial_time_s"]
    for step in result["implicit_trajectory"]:
        width = step["time_s"] - previous
        previous = step["time_s"]
        traces = step["operator_traces"]
        for target, op in ((rates, reaction_op), (drive, drive_op)):
            target.extend(width * x * volume for x, volume in
                          zip(traces[op][operators[op]["root"]], params["cell_volumes"], strict=True))
    energy = result["semantic_reference"]["system_energy"]
    q = energy["fusion_q"]
    events = math.fsum(rates)
    numerator = events * reaction["release_energy"]["value"]
    denominator = math.fsum(drive)
    independent = {"fusion_yield_J": numerator, "external_drive_J": denominator, "value": numerator / denominator}
    for key, value in independent.items():
        assert math.isclose(q[key], value, rel_tol=1e-12), (key, q[key], value)
    assert math.isclose(energy["release_terms"][reaction["id"]], numerator, rel_tol=1e-12)
    assert math.isclose(q["reactions"][reaction["id"]]["events"], events, rel_tol=1e-12)
    boundary = result["semantic_reference"]["classified_boundary_ledger"]["boundaries"][heating["boundary_id"]]
    assert math.isclose(boundary["energy_input_J"], denominator, rel_tol=1e-12)
    return {**independent, "events": events, "legacy_net_J": energy[METRIC], "balance_defect_J": energy["balance_defect_J"],
            "heat_exports_J": q["boundary_outputs_J"], "losses_J": q["losses_J"],
            "threshold_margin": q["threshold_margin"]}


def verify_meter_control(name, row, expected):
    assert row["status"] == expected, (name, row.get("reason"))
    if name == "zero-reaction":
        assert row["value"] == row["fusion_yield_J"] == 0 and row["external_drive_J"] > 0
    else:
        assert "value" not in row and row["reason"]
    return {k: row[k] for k in ("status", "reason", "value", "external_drive_J") if k in row}


def regression(directory, workers):
    """Recompute a metered burn and two boundary controls without campaign data."""
    directory.mkdir(parents=True)
    prepare(directory)
    controls = {"zero-reaction": "computed", "missing-drive": "unknown"}
    solve(directory, [(name, directory / f"{name}.toml", DT, STEPS, TOL)
                      for name in ("b", *controls)], workers)
    results = {name: load(directory / f"{name}-eval" / "result.toml") for name in ("b", *controls)}
    for name, result in results.items():
        assert result["solver"]["completed_steps"] == STEPS, name
    burn = audit_trajectory(results["b"])
    assert burn["events"] > 0 and burn["external_drive_J"] > 0
    checked = {name: verify_meter_control(name, results[name]["semantic_reference"]["system_energy"]["fusion_q"], status)
               for name, status in controls.items()}
    report = directory / "regression.json"
    report.write_text(json.dumps({"burn": burn, "controls": checked}, indent=2) + "\n", encoding="utf-8")
    print(report)


def verify(directory):
    def result(name):
        return load(directory / f"{name}-eval" / "result.toml")

    def q(name):
        return result(name)["semantic_reference"]["system_energy"]["fusion_q"]

    def comparison(*names):
        fine = {"a", "b", "renamed", "overlap"}
        return compare_candidates([evaluation_record(directory, name, fine=name in fine, samples=name in fine)
                                   for name in names])

    a, b = [audit_trajectory(result(name)) for name in ("a", "b")]
    assert a["legacy_net_J"] > b["legacy_net_J"] and a["value"] < b["value"]
    assert math.isclose(a["external_drive_J"], b["external_drive_J"], rel_tol=1e-14)
    nominal = comparison("a", "b")
    assert nominal["ranked_order"] == ["b", "a"] and nominal["status"] == "conditional_order_on_declared_model_error_support"
    for candidate in nominal["candidates"]:
        assert candidate["fusion_numerical_evidence"]["status"] == "computed"
        assert candidate["fusion_threshold_evidence"]["status"] == "below_on_declared_support"

    controls = {}
    for name, expected in (("zero-reaction", "computed"), ("zero-drive", "undefined"),
                           ("tiny-drive", "undefined"), ("missing-drive", "unknown"), ("mirror-q", "unknown")):
        controls[name] = verify_meter_control(name, q(name), expected)
    assert controls["zero-drive"]["external_drive_J"] == 0
    assert 0 < controls["tiny-drive"]["external_drive_J"] < q("tiny-drive")["effective_input_resolution_J"]
    assert "fusion reaction" in controls["mirror-q"]["reason"]
    mirror_legacy = result("mirror")["semantic_reference"]
    mirror_energy = mirror_legacy["system_energy"]
    assert mirror_legacy["physical_task"]["system_energy_contract"]["release_processes"] == []
    gain = mirror_energy["gains"]["heat_per_recharge"]
    assert gain["status"] == "computed" and gain == result("mirror-q")["semantic_reference"]["system_energy"]["gains"]["heat_per_recharge"]
    controls["mirror_heat_per_recharge"] = gain["value"]
    for name in ("other-service", "other-boundary"):
        changed = comparison("b", name)
        assert q(name)["status"] == "computed" and changed["status"] == "not_comparable", (name, changed["status"])
        assert changed["ranked_order"] is None and changed["nominal_preference"] is None
        controls[name] = {"comparison": changed["status"], "meter": q(name)["boundary"], "external_drive_J": q(name)["external_drive_J"]}
    overlapping = comparison("b", "overlap")
    assert overlapping["status"] == "overlap_within_declared_resolution" and not overlapping["ranked_order"], overlapping["status"]
    controls["overlap"] = overlapping["pairwise_comparisons"][0]["sampled_model_error_comparison"]
    renamed = comparison("a", "renamed")
    assert renamed["ranked_order"] == ["renamed", "a"], renamed["status"]
    assert math.isclose(q("renamed")["value"], b["value"], rel_tol=1e-12)
    controls["rename"] = {"value": q("renamed")["value"], "order": renamed["ranked_order"]}

    before = json.loads((directory / "checkpoint-after-generation-1.json").read_text(encoding="utf-8"))
    after = json.loads((directory / "search/checkpoint.json").read_text(encoding="utf-8"))
    assert len(before["records"]) == 1 and len(after["records"]) >= 2
    first, second = after["records"][:2]
    assert before["records"][0] == first
    assert first["parent"] == "seed-2" and first["conditional_preference_applied"]
    assert first["selection_basis"] == "credible comparison exploitation"
    assert first["status"] in ("computed", "computed_new_task_group")
    assert second["group"] == GROUP and second["parent"] == "seed"
    assert second["selection_basis"] == "least explored branch and parent"
    child = load(Path(first["result_path"]))
    assert child["solver"]["completed_steps"] == STEPS
    assert child["semantic_reference"]["system_energy"]["fusion_q"]["status"] == "computed"
    assert all(after["group_objective_metrics"][name] == metric == FUSION_Q
               for name, metric in before["group_objective_metrics"].items())
    assert {(member["id"], member["group"]) for member in before["population"]} <= {
        (member["id"], member["group"]) for member in after["population"]}
    summary = {"nominals": {"a": a, "b": b}, "comparison": nominal["pairwise_comparisons"][0],
               "threshold_and_refinement": {c["member_id"]: {"threshold": c["fusion_threshold_evidence"],
                   "fine_Q": c["fusion_numerical_evidence"]["metrics"][FUSION_Q]} for c in nominal["candidates"]},
               "controls": controls, "checkpoint_group_metrics": after["group_objective_metrics"],
               "selection": [{k: row.get(k) for k in ("id", "parent", "group", "new_group", "selection_basis", "status")}
                             for row in (first, second)],
               "first_child": {"Q": child["semantic_reference"]["system_energy"]["fusion_q"]["value"],
                               "steps": child["solver"]["completed_steps"],
                               "edit": first["decision"]["rule"], "change": first["decision"]["new_source"]}}
    path = directory / "acceptance.json"
    path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--evaluate", choices=("roots", "controls"))
    parser.add_argument("--search-inputs", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--regression", action="store_true")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    directory = args.run_dir.resolve()
    if args.verify:
        verify(directory)
    elif args.regression:
        regression(directory, args.workers)
    elif args.search_inputs:
        search_inputs(directory)
    elif args.evaluate:
        evaluate(directory, args.workers, args.evaluate)
    else:
        prepare(directory)


if __name__ == "__main__":
    main()
