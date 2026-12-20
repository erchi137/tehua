"""Run the common GDT electron-window search and check both deposited-heat controls."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tomllib

from scipy.integrate import solve_ivp

from semantic_julia_command import julia_command


ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs/gdt-electron-control-20261121"
SEED = ROOT / "models/baseline/gdt_electron_core.toml"
CONFIG = ROOT / "models/baseline/gdt_electron_control_search.toml"
WINDOW = 0.00055
HEAT_CAPACITY = 0.23307095461852456


def read(path):
    with path.open("rb") as stream:
        return tomllib.load(stream)


def run(command, log, env=None):
    with log.open("a", encoding="utf8") as stream:
        subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=True, env=env)


def measure(model, result, deposition_W):
    data = read(result)
    assert data["input_declaration_snapshot"] == read(model)
    assert data["solver"]["completed_steps"] == 40
    assert math.isclose(data["implicit_trajectory"][-1]["time_s"], WINDOW)
    ref = data["semantic_reference"]
    energy = ref["system_energy"]
    balance = energy["balance_defect_J"]
    assert energy["status"] == "computed" and abs(balance) < 1e-5
    assert ref["physical_task"]["boundary_uses"]["axial_exhaust"] == "loss"
    assessment = ref["capabilities"]["full_evaluation"]
    missing = sorted(gate for gate, ok in assessment["checked_evidence"].items() if not ok)
    objective = ref["objectives"]["objectives"]["transient_electron_heating"]
    assert "gain_and_net" in missing
    assert set(missing) <= ({"gain_and_net", "attribution"} if objective["status"] == "not_met" else {"gain_and_net"})
    assert "fusion_q" not in energy and energy["useful_boundary"]["useful_output_J"] == 0
    total_deposition = sum(deposition_W.values())
    assert math.isclose(energy["external_input_J"], total_deposition * WINDOW, rel_tol=1e-10)
    accounts = ref["classified_boundary_ledger"]["boundaries"]
    for boundary, power in deposition_W.items():
        assert math.isclose(accounts[boundary]["energy_input_J"], power * WINDOW, rel_tol=1e-10, abs_tol=1e-10)
    measured = energy["final_inventory_J"] / HEAT_CAPACITY
    reference = solve_ivp(
        lambda _, y: (total_deposition - 40000 * (y / 180) ** 1.5) / HEAT_CAPACITY,
        [0, WINDOW], [180.0], method="DOP853", rtol=1e-11, atol=1e-10,
    )
    assert reference.success
    expected = float(reference.y[0, -1])
    assert abs(measured - expected) < 3
    return {
        "endpoint_Te_eV": measured, "independent_continuous_ODE_Te_eV": expected,
        "deposited_J": energy["external_input_J"], "axial_loss_J": energy["external_output_J"],
        "axial_loss_per_deposition": energy["external_output_J"] / energy["external_input_J"],
        "initial_J": energy["initial_inventory_J"], "final_J": energy["final_inventory_J"],
        "balance_defect_J": balance, "result_path": str(result.relative_to(ROOT)),
        "heating_objective": objective["status"], "common_evidence_gaps": assessment["gaps"],
        "unavailable_common_gates": missing,
        "diagnostic_parent_gates_satisfied": missing == ["gain_and_net"],
    }


def main():
    RUN.mkdir(parents=True, exist_ok=True)
    seed_result = RUN / "seed/result.toml"
    if not seed_result.is_file():
        run([*julia_command(), "scripts/run.jl", "--semantic-input", str(SEED), "--run-dir", str(seed_result.parent),
             "--solve", "implicit", "--dt", str(WINDOW / 40), "--steps", "40", "--tol", "1e-8",
             "--trajectory-tol", "1e-8"], RUN / "seed.log")
    if read(seed_result)["input_declaration_snapshot"] != read(SEED):
        raise ValueError("The archived seed evaluated a different declaration")
    root_powers = {"core_nbi_deposition": 20000.0, "core_microwave_deposition": 210000.0}
    seed = measure(SEED, seed_result, root_powers)
    output = RUN / "search"
    checkpoint = output / "checkpoint.json"
    previous = json.loads(checkpoint.read_text(encoding="utf8")) if checkpoint.exists() else {}
    previous_diagnostics = [r for r in previous.get("records", []) if r.get("status") == "computed_diagnostic"]
    if len(previous_diagnostics) < len(root_powers):
        options = ["--resume"] if previous else ["--config", str(CONFIG)]
        run([sys.executable, "scripts/law_semantic_search.py", "--run-dir", str(output), *options], RUN / "search.log")
    state = json.loads(checkpoint.read_text(encoding="utf8"))
    assert state["pending"] is None
    response = {}
    cooling_parent = None
    for record in state["records"]:
        if record["status"] != "computed_diagnostic":
            continue
        assert record["parent"] == "seed" and not record.get("valid_offspring")
        decision = record["decision"]
        assert decision["rule"] == "prescribed_deposition_shutoff"
        boundary, position = decision["new_source"].split("=")
        assert boundary in root_powers and position == "off" and boundary not in response
        model = output / (record["id"] + ".toml")
        result = output / (record["id"] + "-evaluation/result.toml")
        powers = root_powers | {boundary: 0.0}
        original = measure(model, result, powers)
        response[boundary] = original
        if not original["diagnostic_parent_gates_satisfied"]:
            assert boundary == "core_microwave_deposition"
            updated = RUN / "microwave-off-reevaluation/result.toml"
            if not updated.exists():
                run([*julia_command(), "scripts/run.jl", "--semantic-input", str(model),
                     "--re-evaluate-saved", str(result), "--run-dir", str(updated.parent), "--tol", "1e-8"],
                    RUN / "microwave-off-reevaluation.log")
            historical, rebuilt = read(result), read(updated)
            assert rebuilt["saved_trajectory_reevaluation"]["new_trajectory_steps"] == 0
            for key in ("time_s", "y", "ydot"):
                assert [step[key] for step in historical["implicit_trajectory"]] == [
                    step[key] for step in rebuilt["implicit_trajectory"]]
            newer = measure(model, updated, powers)
            assert newer["diagnostic_parent_gates_satisfied"] and newer["heating_objective"] == "not_met"
            cause = next(item for item in rebuilt["semantic_reference"]["failure_feedback"]["causes"]
                         if item.get("objective") == "transient_electron_heating")
            newer["attributed_boundaries"] = cause["measured_boundary_terms_J"]
            newer["new_trajectory_steps"] = 0
            newer["historical_result"] = original
            response[boundary] = newer
            result = updated
        if boundary == "core_microwave_deposition":
            cooling_parent = (model, result)
    assert set(response) == set(root_powers)
    assert response["core_microwave_deposition"]["endpoint_Te_eV"] < 180
    assert 180 < response["core_nbi_deposition"]["endpoint_Te_eV"] < seed["endpoint_Te_eV"]
    follow = RUN / "next-edit"
    follow.mkdir(exist_ok=True)
    grandchild = follow / "both-off.toml"
    decision = follow / "both-off.decision.toml"
    if not decision.exists():
        run([*julia_command(), "scripts/law_semantic_search_edit.jl", *map(str, cooling_parent),
             str(grandchild), str(decision), "41672", "0", "0", "0", ""], follow / "generate.log",
            env=dict(os.environ, FUSIONCONCEPT_DIAGNOSTIC_OBJECTIVE="transient_electron_heating"))
    operation = read(decision)
    assert operation["rule"] == "prescribed_deposition_shutoff" and operation["new_source"] == "core_nbi_deposition=off"
    processes = read(grandchild)["semantic"]["conserved_processes"]
    inputs = [proc for proc in processes if proc["boundary_id"] in root_powers]
    assert len(inputs) == 2 and all(proc["expression"]["nodes"][proc["expression"]["root"]]["factor"] == 0 for proc in inputs)
    evidence = {
        "source": "https://doi.org/10.1088/0029-5515/55/5/053009", "figure": 7, "window_s": WINDOW,
        "coordinator_stop": state["status"],
        "reference_endpoint_approx_eV": 480, "root": seed, "same_parent_channel_off": response,
        "continued_edit_from_cooling_child": {"operation": operation["new_source"],
            "declared_effect": "both core depositions are now off", "trajectory_solved": False,
            "decision": str(decision.relative_to(ROOT))},
        "scope": "Frozen reconstructed deposits, fixed density, uniform core and calibrated axial losses. "
                 "The control counterfactuals have no corresponding experimental comparison. "
                 "Fusion yield, fusion Q and independent device topology are outside this search.",
    }
    (RUN / "validation.json").write_text(json.dumps(evidence, indent=2, allow_nan=False), encoding="utf8")
    print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    main()
