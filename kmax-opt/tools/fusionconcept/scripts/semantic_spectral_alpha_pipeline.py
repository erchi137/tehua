"""Validate a selected spectral-alpha gap and publish both local energy channels."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tomllib

import toml

from r7_comparison import _same_comparison_resources, _same_task_scope, inspect_candidate
from semantic_julia_command import julia_command


ROOT = Path(__file__).resolve().parent.parent
REGISTRATION = ROOT / "scripts/semantic_spectral_alpha_registration.jl"
PHYSICS = ROOT / "src/law_particle_physics.jl"
CATEGORIES = {"local_alpha_spectrum_to_electron_power", "local_alpha_spectrum_to_ion_power"}


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def evidence(path):
    path = Path(path).resolve()
    return {"path": str(path), "sha256": digest(path)}


def read(path):
    with Path(path).open("rb") as stream:
        return tomllib.load(stream)


def write(path, data):
    with Path(path).open("x", encoding="utf-8") as stream:
        toml.dump(data, stream)


def reference_manifest(directory):
    files = {name: evidence(Path(directory) / (name + ".toml")) for name in ("input", "results")}
    inputs = read(files["input"]["path"])
    outputs = read(files["results"]["path"])
    if (inputs.get("schema") != "fast_alpha_spectral_reference_v1"
            or outputs.get("schema") != "fast_alpha_spectral_reference_output_v1"
            or 128 not in inputs["orders"]):
        raise ValueError("Independent spectral reference lacks the expected samples or quadrature output")
    return files


def selected_contracts(result, key):
    checks = result["semantic_reference"]["model_applicability"]["checks"]
    contracts = {x["contract_id"] for x in checks if x.get("status") == "within_executable_declared_domains"
                 and x.get("contract_id", "").startswith(key + "_")}
    return sorted(contracts)


def run(gap_path, manifest_path, output, library):
    gap_path, manifest_path, output, library = (Path(x).resolve() for x in (gap_path, manifest_path, output, library))
    gap = json.loads(gap_path.read_bytes())
    manifest = json.loads(manifest_path.read_bytes())
    if gap.get("process_category") not in CATEGORIES or gap.get("classification") != "model_missing":
        raise ValueError("A selected, materialized missing spectral-alpha model gap is required")
    candidate = Path(gap["candidate"]["path"])
    parent = Path(gap["lineage"]["parent_input"])
    if digest(candidate) != gap["candidate"]["sha256"]:
        raise ValueError("Original gap candidate changed")
    for record in manifest.values():
        if digest(record["path"]) != record["sha256"]:
            raise ValueError("Frozen independent reference inputs changed")
    models = {p.get("required_closure_category"): p for p in read(candidate)["semantic"]["conserved_processes"]
              if p.get("required_closure_category") in CATEGORIES}
    originals = {p["id"]: p for p in read(parent)["semantic"]["conserved_processes"]}
    if set(models) != CATEGORIES or any(
        proc["contributions"] != originals[proc["id"]]["contributions"] for proc in models.values()
    ):
        raise ValueError("The candidate must replace both closures and preserve each signed energy path")
    output.mkdir()
    source_digests = {name: evidence(path) for name, path in (
        ("registration", REGISTRATION), ("collision_physics", PHYSICS),
        ("gap", gap_path), ("candidate", candidate), ("independent_samples", manifest["input"]["path"]),
        ("independent_predictions", manifest["results"]["path"]))}
    model_key = "spectral_alpha_" + hashlib.sha256(
        (source_digests["registration"]["sha256"] + source_digests["collision_physics"]["sha256"]).encode()).hexdigest()[:20]
    sample_receipt = output / "numerical_validation.toml"
    subprocess.run(julia_command() + ["scripts/semantic_spectral_alpha_check.jl", manifest["input"]["path"],
                   manifest["results"]["path"], str(sample_receipt)], cwd=ROOT, check=True)
    samples = read(sample_receipt)
    if samples["status"] != "tested_numerical_reference" or len(samples["domain_rejections"]) < 4:
        raise ValueError("Independent numerical or out-of-domain checks failed")
    solver = gap["solver_contract"]
    production = output / "ordinary_trial"
    subprocess.run(julia_command() + ["scripts/semantic_spectral_alpha_trial_run.jl", model_key,
                   "--semantic-input", str(candidate), "--run-dir", str(production), "--solve", "implicit",
                   "--dt", str(solver["dt_s"]), "--steps", str(solver["steps"]), "--tol", str(solver["tolerance"]),
                   "--trajectory-tol", str(solver["trajectory_tolerance"])], cwd=ROOT, check=True)
    result_path = production / "result.toml"
    result = read(result_path)
    ref = result["semantic_reference"]
    q = ref["system_energy"]["fusion_q"]
    contracts = selected_contracts(result, model_key)
    old, new = [
        inspect_candidate({"input": str(item), "result": str(saved)})
        for item, saved in ((parent, gap["lineage"]["parent_result"]), (candidate, result_path))
    ]
    if not (ref["capabilities"]["full_evaluation"]["status"] == "computed_for_declared_task"
            and q["status"] == "computed" and len(contracts) == 2
            and _same_task_scope(old, new) and _same_comparison_resources(old, new)
            and result["solver"]["completed_steps"] == solver["steps"]
            and math.isclose(q["window"]["end_s"], solver["dt_s"] * solver["steps"], rel_tol=1e-10)):
        raise ValueError("Full same-task production trial or selected-model verification failed")
    energy = ref["system_energy"]
    exchanges = {p["id"]: energy["internal_exchange"][p["id"]]["gross_J"] / 2 for p in models.values()}
    if not all(x > 0 for x in exchanges.values()):
        raise ValueError("The published paths must execute both transfers on the selected trial")
    if any(digest(row["path"]) != row["sha256"] for row in source_digests.values()):
        raise ValueError("Candidate, source, or independent evidence changed during validation")
    validation = output / "validation.toml"
    validation_status = "passed_conditional_numerical_validation"
    write(validation, {
        "status": validation_status, "model_key": model_key, "executed_contracts": contracts,
        "full_trial": True, "same_task_same_resources": True, "alpha_exchange_J": exchanges,
        "evidence": {**source_digests, "numerical_validation": evidence(sample_receipt),
                     "production_result": evidence(result_path)},
        "scope": "Numerical agreement with independently discretized Coulomb slowing. Shared spectrum and collision "
                 "assumptions remain. Orbit escape, ash transfer and applicability to unseen discharges are unverified.",
    })
    card = output / (model_key + ".spectral_alpha.toml")
    write(card, {"schema": "validated_local_spectral_alpha_v1", "status": "validated",
                 "model_key": model_key, "registration_sha256": source_digests["registration"]["sha256"],
                 "categories": sorted(CATEGORIES), "validation": evidence(validation)})
    library.mkdir(exist_ok=True)
    destination = library / card.name
    os.link(card, destination)
    write(output / "publication.toml", {"status": "published_validated", "model_key": model_key,
                                         "validation_status": validation_status, "card": evidence(destination)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("gap")
    parser.add_argument("reference_manifest")
    parser.add_argument("output")
    parser.add_argument("library")
    args = parser.parse_args()
    run(args.gap, args.reference_manifest, args.output, args.library)
