"""Shared R7 candidate inspection and conservative same-task comparison.

This module is used by both uncertainty reports and the R6 search coordinator.
It compares saved production inputs/results, never candidate labels or model
names. Incomplete and non-comparable records remain visible and cannot receive
a normal ranking.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
import tomllib
from copy import deepcopy
from collections import Counter
from functools import lru_cache
from r7_ideal_constant_reference import verify as verify_ideal_constant_reference

ROOT = Path(__file__).resolve().parents[1]
METRIC = "inventory_adjusted_useful_net_J"
FUSION_Q = "fusion_Q"
FUSION_SCOPE_VERSION = 3
RANKABLE_STATUSES = ("rankable_order_on_declared_net_objective",
                     "rankable_order_on_declared_fusion_Q",
                     "conditional_order_on_declared_model_error_support")


def objective_metric(task):
    value = task.get("search_metric", METRIC)
    return value if isinstance(value, str) else "invalid_search_metric"


def metric_range_key(metric, kind):
    return kind + ("_net_range_J" if metric == METRIC else "_objective_range")


def fusion_task_scope(source, q=None):
    """Canonical description of the measured cut and its fixed services."""
    semantic = source.get("semantic", {})
    task = semantic.get("physical_task", {})
    definition = deepcopy(task.get("fusion_q", {}))
    if not isinstance(definition, dict):
        return {"invalid_contract": True}
    selected_regions = set(definition.pop("regions", []))
    drives = set(definition.pop("drive_boundaries", []))
    service_ids = set(definition.pop("external_service_parameters", []))
    design_ids = set(definition.pop("drive_design_parameters", []))
    for key in ("boundary", "boundary_basis", "initial_resource_basis", "target_basis", "resolution_basis"):
        definition.pop(key, None)
    regions = {row["id"]: {key: row.get(key) for key in ("geometry_kind", "owner")}
               for row in semantic.get("regions", [])}
    stores = {row["id"]: row for row in semantic.get("stores", [])}
    parameters = {row["id"]: {key: row.get(key) for key in
                  ("value", "unit", "shape", "spatial_extents", "component_extents")}
                  for row in semantic.get("parameters", [])}
    processes = semantic.get("conserved_processes", [])
    computed = {row["id"]: row for row in semantic.get("computed_processes", [])}
    reported = {}
    for path in (q or {}).get("drive_contributions", []):
        for pid, ids in path.get("parameter_bindings", {}).items():
            reported[pid] = set(ids)
    by_port = {}
    for process in processes:
        if process.get("boundary_id"):
            by_port.setdefault(process["boundary_id"], []).append(process)

    def sorted_physics(rows):
        return sorted(rows, key=lambda row: json.dumps(row, sort_keys=True))

    def endpoint(contribution):
        store = stores[contribution["store"]]
        return {"inventory": fusion_inventory_role(store, regions),
                "inside": store.get("region_id") in selected_regions,
                "coefficient": contribution["coefficient"], "coefficient_unit": contribution["unit"]}

    ambiguous_bindings = False
    used_services = set()

    def path_bindings(process, crossing=False):
        nonlocal ambiguous_bindings
        found = set()

        def walk(proc, seen, include_values):
            args = proc.get("inputs", {})

            def binding(port):
                ref = args.get(port, "")
                kind, _, ident = ref.partition(":")
                if kind == "parameter":
                    found.add(ident)
                    value = parameters.get(ident, {}).copy()
                    if ident in service_ids:
                        if not include_values:
                            value.pop("value", None)
                        return {"service": value, "source_id": ident}
                    value.pop("value", None)
                    return {"design_parameter": value}
                if kind == "process" and ident in computed and ident not in seen:
                    return walk(computed[ident], seen | {ident}, include_values)
                if kind in ("store", "rate", "temperature") and ident in stores:
                    return {"kind": kind, "inventory": fusion_inventory_role(stores[ident], regions)}
                return {"kind": kind}

            body = proc.get("expression")
            if not body:
                return {"closure_role": proc.get("required_closure_category"),
                        "typed_inputs": {port: binding(port) for port in sorted(args)}}

            def node(ref):
                if ref.startswith("$"):
                    return binding(ref[1:])
                raw = body["nodes"][ref]
                operands = [node(arg) for arg in raw.get("args", [])]
                if not include_values and raw["op"] in ("add", "multiply"):
                    for i, left in enumerate(operands):
                        for right in operands[i+1:]:
                            mark_symmetry(left, right)
                return {"operation": {key: value for key, value in raw.items() if key != "args"},
                        "operands": operands}

            return node(body["root"])

        def leaves(obj):
            if isinstance(obj, dict):
                if "source_id" in obj:
                    return {obj["source_id"]}
                return set().union(*(leaves(x) for x in obj.values()))
            return set().union(*(leaves(x) for x in obj)) if isinstance(obj, list) else set()

        def mark_symmetry(left, right):
            nonlocal ambiguous_bindings
            if normalize(left) == normalize(right) and leaves(left) != leaves(right):
                ambiguous_bindings = True

        # Remove source IDs before canonicalizing commutative operands, so
        # declaration aliases have no effect even when their sort order flips.
        def normalize(obj):
            if isinstance(obj, dict):
                result = {key: normalize(value) for key, value in obj.items() if key != "source_id"}
                if result.get("operation", {}).get("op") in ("add", "multiply"):
                    result["operands"] = sorted_physics(result["operands"])
                return result
            return [normalize(value) for value in obj] if isinstance(obj, list) else obj

        spec = normalize(walk(process, set(), True))
        # Editable drives stay in the cut contract at their zero setting.
        # Ordinary outward transfers need no drive-source declaration.
        if crossing and process["id"] not in reported and not found & design_ids:
            return {}
        walk(process, set(), False)
        used_services.update(found & service_ids)
        if not found <= service_ids | design_ids or (process["id"] in reported and reported[process["id"]] != found):
            ambiguous_bindings = True
        return spec

    ports = []
    for boundary in semantic.get("boundaries", []):
        ident = boundary["id"]
        anchored = [p for p in by_port.get(ident, []) if any(
            stores[c["store"]].get("region_id") in selected_regions for c in p["contributions"])]
        endpoints = [role for p in anchored for c in p["contributions"] if (role := endpoint(c))["inside"]]
        if not any(row["inside"] for row in endpoints) and ident not in drives:
            continue
        ports.append({"type": boundary.get("exchange_type"), "medium": boundary.get("external_medium"),
                      "temperature_K": boundary.get("temperature"), "sign": boundary.get("sign"),
                      "category": task.get("boundary_categories", {}).get(ident),
                      "use": task.get("boundary_uses", {}).get(ident), "direct_drive": ident in drives,
                      "endpoints": sorted_physics(endpoints),
                      "bound_services": sorted_physics([path_bindings(p) for p in anchored]) if ident in drives else []})
    crossing = []
    for process in processes:
        if process.get("balance_kind") not in ("internal_exchange", "integrated_exchange"):
            continue
        endpoints = [endpoint(c) for c in process["contributions"]
                     if stores[c["store"]].get("quantity") in ("energy", "energy_density")]
        if {row["inside"] for row in endpoints} == {True, False}:
            crossing.append({"role": process.get("account_role", "unclassified"),
                             "endpoints": sorted_physics(endpoints),
                             "bound_services": path_bindings(process, crossing=True)})
    region_roles = sorted_physics([regions.get(ident) for ident in selected_regions])
    keys = [json.dumps(row, sort_keys=True) for row in [*ports, *crossing]]
    unbound_roles = [json.dumps({key: value for key, value in parameters.get(ident, {}).items() if key != "value"},
                                sort_keys=True) for ident in service_ids - used_services]
    ambiguity = (ambiguous_bindings or len(set(keys)) != len(keys) or len(region_roles) != len(
        {json.dumps(row, sort_keys=True) for row in region_roles})
        or len(unbound_roles) != len(set(unbound_roles))
        or not service_ids <= parameters.keys()
        or not selected_regions <= regions.keys()
        or not drives <= {row["id"] for row in semantic.get("boundaries", [])})
    return {"schema": FUSION_SCOPE_VERSION, "contract": definition, "regions": region_roles, "ports": sorted_physics(ports),
            "cross_region_paths": sorted_physics(crossing),
            "external_services": sorted_physics([parameters.get(ident) for ident in service_ids]),
            "stability_requirements": task.get("stability_evaluation", {}),
            "cycle_requirement": task.get("cycle_evaluation"),
            "objectives": task.get("objectives", []),
            "ambiguity": ambiguity}


def fusion_inventory_role(store, regions):
    return {"region": regions.get(store.get("region_id")),
            **{key: store.get(key) for key in ("quantity", "unit", "shape", "spatial_extents",
                "component_extents", "ownership", "energy_role", "account_class", "conserved_properties")}}


def fusion_resource_scope(source, q):
    semantic = source.get("semantic", {})
    regions = {row["id"]: {key: row.get(key) for key in ("geometry_kind", "owner")}
               for row in semantic.get("regions", [])}
    initial = q.get("initial_resources", {})
    rows = []
    for store in semantic.get("stores", []):
        ident = store["id"]
        profile = initial.get("profiles", {}).get(ident)
        if profile is not None:
            rows.append({"role": fusion_inventory_role(store, regions), "profile": profile,
                         "energy_J": initial.get("energy_J", {}).get(ident),
                         "material": initial.get("material", {}).get(ident, {}).get("value")})
    return sorted(rows, key=lambda row: json.dumps(row, sort_keys=True))


def _same_task_scope(left, right):
    if left.get("objective_metric") == right.get("objective_metric") == FUSION_Q:
        scope = left.get("fusion_task_scope", {})
        return not scope.get("ambiguity") and scope == right.get("fusion_task_scope")
    return left.get("task") == right.get("task") and left.get("boundaries") == right.get("boundaries")


@lru_cache(maxsize=1)
def _archived_dt_channel():
    return read_toml(ROOT / "models/law_core/dt_event_channel.toml")


def verified_saved_channel_evidence(ref, graph, source):
    """Reuse only old Q observations backed by the compiled built-in channel."""
    energy = ref.get("system_energy", {})
    q = energy.get("fusion_q", {})
    reactions = q.get("reactions", {})
    if not reactions:
        return False
    if "non_fusion_reactions" in q:
        for row in reactions.values():
            model = row.get("channel_model", {})
            stages = model.get("stages", [])
            entrance = stages[0].get("consumed", []) if stages else []
            if (row.get("channel_kind") != "fusion" or model.get("mechanism") != "compound_nucleus"
                    or not entrance or any(not _finite(p.get("charge_number")) or
                                           p["charge_number"] <= 0 for p in entrance)):
                return False
        return True
    # Earlier evidence had no channel provenance envelope. The saved compiled
    # rate must be the existing fixed-channel closure, and every release term
    # must be covered. Candidate-declared rates require the new channel proof.
    if set(reactions) != set(energy.get("release_terms", {})):
        return False
    operators = graph.get("hypergraph", {}).get("operators", {})
    selected = ref.get("model_assumption_chain", {}).get("processes", {})
    semantic = source.get("semantic", {})
    processes = {row["id"]: row for row in semantic.get("conserved_processes", [])}
    stores = {row["id"]: row for row in semantic.get("stores", [])}
    channel = _archived_dt_channel()
    def participants(rows):
        return Counter({(row["nucleon_number"],row["charge_number"]): row["count"] for row in rows})
    expected = (participants(channel["stages"][0]["consumed"]),
                participants(channel["stages"][-1]["produced"]))
    for ident, reaction in reactions.items():
        contract = selected.get(ident, {})
        formula = contract.get("formula", "")
        if not (formula.startswith(("builtin_dt_bosch_hale_", "builtin_ion_dt_bosch_hale_")) or formula == "r01_dt_checked"):
            return False
        op = operators.get(reaction.get("rate_operator"), {})
        if (contract.get("model_operator") != reaction.get("rate_operator")
                or op.get("metadata", {}).get("semantic_formula") != formula
                or not any(node.get("op") == "semantic_process_rate" for node in op.get("ast", {}).values())
                or not math.isclose(reaction.get("energy_per_event_J", 0.0), channel["event_energy_J"], rel_tol=1e-10)):
            return False
        p = processes.get(ident, {})
        if p.get("balance_kind") != "reaction" or not {"nucleon_number", "charge_number"} <= set(p.get("conservation_laws", [])):
            return False
        consumed, produced = Counter(), Counter()
        for row in p["contributions"]:
            store = stores[row["store"]]
            if store["quantity"] != "species_density":
                continue
            atom = store.get("conserved_properties", {})
            if row["unit"] != "1" or not {"nucleon_number", "charge_number"} <= atom.keys():
                return False
            c = row["coefficient"]
            (consumed if c < 0 else produced)[(atom["nucleon_number"], atom["charge_number"])] += abs(c)
        if (consumed, produced) != expected:
            return False
    return True


def project_path(path: str | Path) -> Path:
    value = Path(path)
    return (value if value.is_absolute() else ROOT / value).resolve()


def relative_path(path: str | Path) -> str:
    value = project_path(path)
    try:
        return value.relative_to(ROOT).as_posix()
    except ValueError:
        return str(value)


def read_toml(path: str | Path) -> dict:
    with project_path(path).open("rb") as stream:
        return tomllib.load(stream)


def _finite(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _clean_task(task: dict) -> dict:
    value = deepcopy(task or {})
    # Required contribution IDs describe the implementation graph and can
    # change when a genuine design edit adds/removes a process. Preserve the
    # task's accounting scope, gains, inventory ownership, and declared basis.
    contract = value.get("system_energy_contract")
    if isinstance(contract, dict):
        contract.pop("required_contributions", None)
        if objective_metric(value) == FUSION_Q:
            # Each source is checked on its own assembled graph and all
            # physical roles remain required. These are implementation IDs.
            contract.pop("release_processes", None)
    if objective_metric(value) == FUSION_Q:
        value.pop("required_material_contributions", None)
    return value


def _initial_inventory(ref: dict, energy: dict) -> dict:
    snapshot = ref.get("initial_inventory_snapshot", {})
    values = snapshot.get("energy_J", {}) if isinstance(snapshot, dict) else {}
    if isinstance(values, dict) and values and all(_finite(v) for v in values.values()):
        return {str(k): float(v) for k, v in sorted(values.items())}
    scalar = energy.get("initial_inventory_J")
    if _finite(scalar):
        return {"reported_total": float(scalar)}
    return {}


def _stability_branch(ref, requested, kind):
    branch = ref.get("stability", {}).get(kind, {})
    if branch.get("status") == "computed":
        return {"status": "computed", "method": branch.get("method"),
                "duration_s": branch.get("duration_s"),
                "amplification": branch.get("amplification"),
                "growth_rate_s-1": branch.get("growth_rate_s")}
    if not requested.get(kind, False):
        return {"status": "not_applicable_or_not_declared",
                "reason": f"{kind} stability was not requested by the task"}
    return {"status": str(branch.get("status", "unknown")),
            "reason": str(branch.get("failure") or branch.get("reason") or
                           f"requested {kind} stability is unavailable")}


def _stability(ref: dict, source: dict) -> dict:
    task = source.get("semantic", {}).get("physical_task", {})
    requested = task.get("stability_evaluation", {})
    status = _stability_branch(ref, requested, "window")
    if objective_metric(task) == FUSION_Q and requested.get("equilibrium") is True:
        status["equilibrium"] = _stability_branch(ref, requested, "equilibrium")
    return status


def _model_contracts(source: dict, ref: dict) -> dict:
    selected = ref.get("model_assumption_chain", {}).get("selected_model_contracts", {})
    if selected:
        return selected
    # Keep the candidate-declared contracts when no selected-closure summary is
    # available. These are descriptive evidence, not proof of model validity.
    semantic = source.get("semantic", {})
    return {str(row.get("id", index)): row for index, row in
            enumerate(semantic.get("processes", [])) if isinstance(row, dict)}


def _verified_g2_generated_parameters(source: dict, result: dict, saved: dict) -> set[str]:
    """Identify source-quadrature parameters backed by the saved input and graph."""
    if result.get("input_declaration_snapshot") != source:
        return set()
    declaration = source.get("semantic", {}).get("g2_surface")
    g2 = result.get("semantic_compilation", {}).get("g2_surface")
    if not isinstance(declaration, dict) or not isinstance(g2, dict):
        return set()
    source_id = declaration.get("id")
    if not isinstance(source_id, str) or not source_id:
        return set()
    safe_id = re.sub(r"[^A-Za-z0-9_]", "_", source_id)
    prefix = "g2_" + safe_id
    currents = g2.get("currents")
    if (not isinstance(currents, list) or not currents or
            g2.get("field_process") != prefix + "_field" or
            g2.get("induced_process") != prefix + "_induced" or
            g2.get("discretization") != declaration.get("discretization")):
        return set()
    n = len(currents)
    names = {f"{prefix}_{kind}_{i}_{j}" for kind in ("L", "inverse_L")
             for i in range(1, n + 1) for j in range(1, n + 1)}
    names |= {f"{prefix}_{kind}_{i}" for kind in ("field_basis", "induced_basis")
              for i in range(1, n + 1)}
    operators = result.get("candidate_graph", {}).get("hypergraph", {}).get("operators", {})
    for name in names:
        op = operators.get("semantic_parameter_" + name, {})
        port = op.get("outputs", {}).get("value", {})
        row = saved.get(name, {})
        if (op.get("kind") != "input_data" or op.get("metadata", {}).get("semantic_id") != name or
                port.get("unit") != row.get("unit") or port.get("value") != row.get("nominal_value")):
            return set()
    inductance = g2.get("inductance_H")
    if not isinstance(inductance, list) or len(inductance) != n:
        return set()
    for i in range(n):
        if not isinstance(inductance[i], list) or len(inductance[i]) != n:
            return set()
        for j in range(n):
            if saved[f"{prefix}_L_{i+1}_{j+1}"].get("nominal_value") != inductance[i][j]:
                return set()
    # A declared constructed field inventory is a physical resource, not just
    # a source-geometry annotation. Verify it against the same initial currents
    # and inductance that entered the saved graph and the common account.
    energy_store = declaration.get("design", {}).get("initial_magnetic_energy_store", "")
    if g2.get("initial_magnetic_energy_store", "") != energy_store:
        return set()
    if energy_store:
        stores = {x.get("id"): x for x in source.get("semantic", {}).get("stores", []) if isinstance(x, dict)}
        try:
            initial_currents = []
            for ident in currents:
                item = stores[ident]
                state_name = "semantic_state_" + re.sub(r"[^A-Za-z0-9_]", "_", ident)
                state = operators[state_name]
                value = float(item["initial_value"])
                if (item.get("unit") != "A" or state.get("metadata", {}).get("semantic_id") != ident or
                        state.get("outputs", {}).get("value", {}).get("unit") != "A" or
                        not math.isclose(float(state["outputs"]["value"]["value"]), value,
                                         rel_tol=1e-10, abs_tol=1e-12)):
                    return set()
                initial_currents.append(value)
            store = stores[energy_store]
            if store.get("unit") != "J" or store.get("initial_role") != "constructed":
                return set()
            energy = 0.5 * sum(initial_currents[i] * float(inductance[i][j]) * initial_currents[j]
                               for i in range(n) for j in range(n))
            state_name = "semantic_state_" + re.sub(r"[^A-Za-z0-9_]", "_", energy_store)
            state = operators[state_name]
            inventory = result.get("semantic_reference", {}).get("initial_inventory_snapshot", {}).get("energy_J", {})
            if (state.get("metadata", {}).get("semantic_id") != energy_store or
                    not math.isclose(float(g2["initial_magnetic_energy_J"]), energy, rel_tol=1e-10, abs_tol=1e-12) or
                    not math.isclose(float(state["outputs"]["value"]["value"]), energy, rel_tol=1e-10, abs_tol=1e-12) or
                    not math.isclose(float(inventory[energy_store]), energy, rel_tol=1e-10, abs_tol=1e-12)):
                return set()
        except (KeyError, TypeError, ValueError, OverflowError):
            return set()
    return names


def _verified_radial_expansion(source: dict, result: dict, ref: dict):
    """Recognize the declared conservative radial-wall expansion in a saved solve."""
    if result.get("input_declaration_snapshot") != source:
        return None
    sem = source.get("semantic", {})
    specs = sem.get("radial_wall_expansions")
    compiled = result.get("semantic_compilation", {})
    reports = compiled.get("radial_wall_expansions")
    if not isinstance(specs, list) or not specs or not isinstance(reports, list) or len(specs) != len(reports):
        return None
    task = deepcopy(sem.get("physical_task", {}))
    contract = task.get("system_energy_contract", {})
    required = contract.get("required_contributions")
    owners = contract.get("inventory_owners")
    if not isinstance(required, list) or not isinstance(owners, dict):
        return None
    sources = {p.get("id"): p for p in sem.get("conserved_processes", []) if isinstance(p, dict)}
    params = {p.get("id"): p for p in sem.get("parameters", []) if isinstance(p, dict)}
    stores = {s.get("id"): s for s in sem.get("stores", []) if isinstance(s, dict)}
    saved_params = ref.get("model_assumption_chain", {}).get("parameters", {})
    graph = result.get("candidate_graph", {}).get("hypergraph", {}).get("operators", {})
    contributions = compiled.get("contributions", {})
    generated, removed, added = set(), set(), set()
    wall_cells = {}
    try:
        for spec in specs:
            ident, n, profile = spec["process_id"], spec["cells"], spec["initial_profile"]
            if not isinstance(n, int) or isinstance(n, bool) or n < 2 or profile not in ("steady_logarithmic", "uniform"):
                return None
            matches = [x for x in reports if x.get("source_transfer") == ident]
            if len(matches) != 1 or ident in removed:
                return None
            report, link = matches[0], sources[ident]
            if link.get("required_closure_category") != "cylindrical_wall_heat_transfer":
                return None
            binding = link["inputs"]
            hot, cold = binding["temperature_from"], binding["temperature_to"]
            if not hot.startswith("temperature:") or not cold.startswith("temperature:"):
                return None
            hot, cold = hot.split(":", 1)[1], cold.split(":", 1)[1]
            prefix = "radial_" + re.sub(r"[^A-Za-z0-9_]", "_", ident)
            cells = [f"{prefix}_cell_{i}" for i in range(1, n + 1)]
            faces = [f"{prefix}_face_{i}" for i in range(1, n + 2)]
            if (report.get("radial_cells") != n or report.get("cell_ids") != cells or
                    report.get("face_ids") != faces or report.get("hot_store") != hot or
                    report.get("cold_store") != cold):
                return None
            wall_cells[ident] = cells
            quantities = (("inner_radius", "m", "inner_radius_m"), ("outer_radius", "m", "outer_radius_m"),
                          ("conductivity", "W/(m K)", "conductivity_W_mK"),
                          ("axial_length", "m", "axial_length_m"), ("diffusivity", "m^2/s", "diffusivity_m2_s"))
            for port, unit, key in quantities:
                refname = binding[port]
                if not refname.startswith("parameter:"):
                    return None
                param = params[refname.split(":", 1)[1]]
                if param.get("unit") != unit or param.get("value") != report.get(key):
                    return None
            ri, ro, k, ell, alpha = (float(report[x]) for x in ("inner_radius_m", "outer_radius_m", "conductivity_W_mK", "axial_length_m", "diffusivity_m2_s"))
            if not (0 < ri < ro and k > 0 and ell > 0 and alpha > 0):
                return None
            temperatures = []
            for endpoint in (hot, cold):
                store = stores[endpoint]
                if store.get("unit") != "J" or store.get("heat_capacity_unit") != "J/K":
                    return None
                energy = float(store["initial_value"])
                state_name = "semantic_state_" + re.sub(r"[^A-Za-z0-9_]", "_", endpoint)
                state = graph[state_name]
                if (state.get("metadata", {}).get("semantic_id") != endpoint or
                        not math.isclose(float(state["outputs"]["value"]["value"]), energy, rel_tol=1e-10, abs_tol=1e-12) or
                        not math.isclose(float(ref["initial_inventory_snapshot"]["energy_J"][endpoint]), energy,
                                         rel_tol=1e-10, abs_tol=1e-12)):
                    return None
                temperatures.append(energy / float(store["heat_capacity"]))
            if (not math.isclose(temperatures[0], float(report["initial_hot_K"]), rel_tol=1e-12) or
                    not math.isclose(temperatures[1], float(report["initial_cold_K"]), rel_tol=1e-12)):
                return None
            nodes = [hot] + cells + [cold]
            radii = [ri] + [ri + (i - 0.5) * (ro - ri) / n for i in range(1, n + 1)] + [ro]
            inventories = ref.get("initial_inventory_snapshot", {}).get("energy_J", {})
            wall_energy = 0.0
            for i, cell in enumerate(cells):
                lo, hi = ri + i * (ro - ri) / n, ri + (i + 1) * (ro - ri) / n
                temp = (temperatures[0] + (temperatures[1] - temperatures[0]) *
                        math.log(radii[i + 1] / ri) / math.log(ro / ri) if profile == "steady_logarithmic"
                        else float(spec["initial_temperature_K"]))
                energy = (k / alpha) * math.pi * (hi * hi - lo * lo) * ell * temp
                state = graph["semantic_state_" + cell]
                if (state.get("kind") != "state" or state.get("metadata", {}).get("semantic_id") != cell or
                        not math.isclose(float(state["outputs"]["value"]["value"]), energy, rel_tol=1e-10, abs_tol=1e-12) or
                        not math.isclose(float(inventories[cell]), energy, rel_tol=1e-10, abs_tol=1e-12)):
                    return None
                wall_energy += energy
            if not math.isclose(wall_energy, float(report["wall_initial_energy_J"]), rel_tol=1e-10, abs_tol=1e-12):
                return None
            for i, face in enumerate(faces):
                name = face + "_conductance"
                row = saved_params[name]
                op = graph["semantic_parameter_" + name]
                port = op.get("outputs", {}).get("value", {})
                expected_g = 2 * math.pi * k * ell / math.log(radii[i + 1] / radii[i])
                if (row.get("unit") != "W/K" or port.get("unit") != "W/K" or
                        op.get("kind") != "input_data" or port.get("value") != row.get("nominal_value") or
                        not math.isclose(float(row["nominal_value"]), expected_g, rel_tol=1e-12, abs_tol=0.0)):
                    return None
                process = compiled.get("processes", {}).get(face, {})
                if process.get("inputs") != {"hot": "temperature:" + nodes[i], "cold": "temperature:" + nodes[i+1],
                                              "conductance": "parameter:" + name}:
                    return None
                for store, coefficient in ((nodes[i], -1.0), (nodes[i+1], 1.0)):
                    key = face + ":" + store
                    if contributions.get(key, {}).get("coefficient") != coefficient:
                        return None
                generated.add(name)
            for old in (ident + ":" + hot, ident + ":" + cold):
                required.remove(old)
            for i, cell in enumerate(cells, 1):
                owners[cell] = f"ideal radial wall cell {i}"
            for i, face in enumerate(faces):
                required.extend([face + ":" + nodes[i], face + ":" + nodes[i+1]])
            contract["required_contributions_basis"] = "original coupled task plus every conservative radial finite-volume face"
            task.setdefault("missing_physics", []).append(
                f"radial wall initial profile is explicitly declared as {profile}; material properties and hardware are unverified")
            removed.add(ident)
            added.update(faces)
    except (KeyError, TypeError, ValueError, ZeroDivisionError, OverflowError):
        return None
    if task != ref.get("physical_task"):
        return None
    return {"parameters": generated, "removed": removed, "added": added, "wall_cells": wall_cells}


def matches_inline_snapshot(source: dict, result: dict) -> bool:
    """Identify a moved single-file conserved input by the complete evaluated declaration."""
    snapshot = result.get("input_declaration_snapshot")
    if (set(source) != {"candidate", "semantic"} or not isinstance(snapshot, dict)
            or not isinstance(source["semantic"], dict) or not source["semantic"].get("conserved_processes")):
        return False
    # A logical value is distinct from an integer, including inside nested AST nodes.
    try:
        current = json.dumps(source, sort_keys=True, allow_nan=False)
        return current == json.dumps(snapshot, sort_keys=True, allow_nan=False)
    except (TypeError, ValueError):
        return False


def _input_matches_saved_evaluation(source: dict, result: dict, ref: dict) -> tuple[bool, str]:
    """Reject same-path inputs edited after the saved solve/evaluation."""
    snapshot = result.get("input_declaration_snapshot")
    if isinstance(snapshot, dict) and snapshot != source:
        return False, "input declaration differs from the saved solve snapshot"
    semantic = source.get("semantic", {})
    saved_task = ref.get("physical_task")
    radial = _verified_radial_expansion(source, result, ref)
    if isinstance(saved_task, dict) and saved_task != semantic.get("physical_task", {}) and radial is None:
        return False, "declared physical task differs from the saved evaluation"
    saved_parameters = ref.get("model_assumption_chain", {}).get("parameters", {})
    source_rows = semantic.get("parameters", [])
    source_parameters = {str(row.get("id", "")): row for row in source_rows if isinstance(row, dict)}
    if saved_parameters or source_parameters:
        generated = _verified_g2_generated_parameters(source, result, saved_parameters)
        g2_declaration = semantic.get("g2_surface")
        if isinstance(g2_declaration, dict) and snapshot == source and not generated:
            source_id = g2_declaration.get("id")
            if isinstance(source_id, str) and source_id:
                prefix = "g2_" + re.sub(r"[^A-Za-z0-9_]", "_", source_id) + "_"
                if any(name.startswith(prefix) for name in set(saved_parameters) - set(source_parameters)):
                    return False, "G2 generated parameters or constructed magnetic inventory differ from the saved graph"
        if radial is not None:
            generated |= radial["parameters"]
        if set(saved_parameters) != set(source_parameters) | generated:
            return False, "declared parameter set differs from the saved evaluation"
        for name, row in source_parameters.items():
            saved = saved_parameters[name]
            saved_range = saved.get("declared_range", "not_declared")
            source_range = row.get("domain", {})
            if saved_range == "not_declared":
                source_range = "not_declared" if not source_range else source_range
            if (saved.get("nominal_value") != row.get("value") or
                    saved.get("unit", "unknown") != row.get("unit", "unknown") or
                    saved_range != source_range):
                return False, f"declared parameter {name} differs from the saved evaluation"
    compiled = result.get("semantic_compilation", {})
    source_process_ids = {str(row.get("id", "")) for row in semantic.get("conserved_processes", [])
                          if isinstance(row, dict) and row.get("id")}
    source_process_ids |= {str(row.get("id", "")) for row in semantic.get("processes", [])
                           if isinstance(row, dict) and row.get("id")}
    if radial is not None:
        source_process_ids = (source_process_ids - radial["removed"]) | radial["added"]
    saved_process_ids = set(compiled.get("processes", {}))
    if source_process_ids and saved_process_ids and source_process_ids != saved_process_ids:
        return False, "declared process graph differs from the saved evaluation"
    return True, ""


def inspect_candidate(record: dict) -> dict:
    """Read one candidate's saved input and result, preserving failure states."""
    candidate_id = str(record.get("candidate_id", "unknown"))
    member_id = str(record.get("member_id", record.get("id", candidate_id)))
    input_ref = record.get("input")
    result_ref = record.get("result") or record.get("result_path")
    item = {"candidate_id": candidate_id, "member_id": member_id,
            "input": relative_path(input_ref) if input_ref else None,
            "result": relative_path(result_ref) if result_ref else None,
            "status": "incomplete", "reasons": []}
    if not input_ref or not project_path(input_ref).is_file():
        item["status"] = "missing_input"
        item["reasons"].append("saved candidate input is missing")
        return item
    try:
        source = read_toml(input_ref)
    except (OSError, tomllib.TOMLDecodeError) as exc:
        item["status"] = "invalid_input"
        item["reasons"].append(str(exc))
        return item
    item["declared_model_id"] = source.get("model_id", source.get("semantic", {}).get("model_id", "not_declared"))
    item["input_declaration"] = source
    item["model_id"] = item["declared_model_id"]
    item["task"] = _clean_task(source.get("semantic", {}).get("physical_task", {}))
    metric = item["objective_metric"] = objective_metric(item["task"])
    item["boundaries"] = source.get("semantic", {}).get("boundaries", source.get("boundaries", []))
    item["parameters"] = {str(row.get("id", index)): {
        "value": row.get("value"), "unit": row.get("unit", "unknown"),
        "shape": row.get("shape", "scalar"), "domain": row.get("domain", {})}
        for index, row in enumerate(source.get("semantic", {}).get("parameters", []))
        if isinstance(row, dict)}
    item["required_constraint_ids"] = sorted(required_constraint_names(source))
    item["declared_missing_physics"] = source.get("semantic", {}).get("physical_task", {}).get("missing_physics", [])
    if not result_ref or not project_path(result_ref).is_file():
        status_ref = record.get("solver_status")
        if not status_ref and result_ref:
            status_ref = str(project_path(result_ref).parent / "solver_status.toml")
        if status_ref and project_path(status_ref).is_file():
            try:
                status_data = read_toml(status_ref)
                solver = status_data.get("solver", status_data)
                item["solver"] = {key: solver.get(key) for key in
                    ("status", "completed_steps", "requested_steps", "dt_s",
                     "trajectory_initial_time_s", "acceptance_tolerance")}
                item["solver_status_path"] = relative_path(status_ref)
                item["status"] = ("out_of_domain" if solver.get("status") == "out_of_domain"
                                  else "solve_failed" if solver.get("status") not in ("converged", "unknown")
                                  else "incomplete_solve")
                item["reasons"].append(str(solver.get("failure", "production result is unavailable")))
            except (OSError, tomllib.TOMLDecodeError) as exc:
                item["status"] = "invalid_solver_status"
                item["reasons"].append(str(exc))
        else:
            item["status"] = "missing_result"
            item["reasons"].append("saved production result is missing")
        return item
    try:
        result = read_toml(result_ref)
    except (OSError, tomllib.TOMLDecodeError) as exc:
        item["status"] = "invalid_result"
        item["reasons"].append(str(exc))
        return item
    actual_input = result.get("run", {}).get("config_path", "")
    if not actual_input or (project_path(actual_input) != project_path(input_ref)
                            and not matches_inline_snapshot(source, result)):
        item["status"] = "input_result_mismatch"
        item["reasons"].append("saved result does not identify the supplied candidate input")
        return item

    solver = result.get("solver", {})
    ref = result.get("semantic_reference", {})
    item["input_snapshot_status"] = ("saved_full_declaration" if
        isinstance(result.get("input_declaration_snapshot"), dict) else "legacy_partial_verification")
    matches_saved, mismatch_reason = _input_matches_saved_evaluation(source, result, ref)
    if not matches_saved:
        item["status"] = "input_result_mismatch"
        item["reasons"].append(mismatch_reason)
        return item
    chain = ref.get("model_assumption_chain", {})
    item["parameter_contracts"] = chain.get("parameters", {})
    item["solver"] = {key: solver.get(key) for key in
                       ("status", "completed_steps", "requested_steps", "dt_s",
                        "trajectory_initial_time_s", "acceptance_tolerance")}
    if metric == FUSION_Q:
        item["solver"]["trajectory_numerical_tolerance"] = solver.get("trajectory_numerical_tolerance")
    item["model_applicability_status"] = ref.get("model_applicability_status", "unknown")
    actual_candidate_id = ref.get("capabilities", {}).get("candidate_id",
                               source.get("candidate", {}).get("id"))
    if actual_candidate_id is not None:
        item["candidate_id"] = str(actual_candidate_id)
    item["evaluation_status"] = ref.get("capabilities", {}).get("full_evaluation", {}).get("status", "not_evaluated")
    item["result_status"] = ref.get("result_status", "unknown")
    item["selected_model_contracts"] = _model_contracts(source, ref)
    item["process_contracts"] = {
        "processes": chain.get("processes", {}),
        "computed_processes": chain.get("computed_processes", {}),
        "algebraic_relations": chain.get("algebraic_relations", {}),
        "residual_relations": chain.get("residual_relations", {}),
        "derived_relations": chain.get("derived_relations", {}),
    }
    energy = ref.get("system_energy", {})
    item["energy_status"] = energy.get("status", "unknown")
    item["metrics"] = {}
    for key in ("finite_window_external_net_J", "inventory_adjusted_useful_net_J",
                "initial_inventory_J", "final_inventory_J", "inventory_change_J"):
        value = energy.get(key)
        if _finite(value):
            item["metrics"][key] = float(value)
    if metric == FUSION_Q:
        q = item["fusion_q"] = energy.get("fusion_q", {"status": "unknown", "reason": "fusion Q accounting was not recorded"})
        item["fusion_task_scope"] = fusion_task_scope(source, q)
        item["fusion_resource_scope"] = fusion_resource_scope(source, q)
        if q.get("status") == "computed" and (not q.get("drive_contributions") or
                not verified_saved_channel_evidence(ref, result.get("candidate_graph", {}), source)):
            item["fusion_q"] = {**q, "status": "obsolete", "reason": "saved Q lacks current cut or reaction-channel evidence"}
        elif q.get("status") == "computed" and _finite(q.get("value")) and q["value"] >= 0:
            item["metrics"][FUSION_Q] = q["value"]
            for key in ("fusion_yield_J", "external_drive_J", "threshold_margin"):
                if _finite(q.get(key)):
                    item["metrics"][key] = q[key]
    item["initial_inventory_components_J"] = _initial_inventory(ref, energy)
    radial = _verified_radial_expansion(source, result, ref)
    if radial is not None:
        item["verified_radial_inventory_cells"] = radial["wall_cells"]
    snapshot = ref.get("initial_inventory_snapshot", {})
    item["initial_material_inventory"] = (snapshot.get("material", {})
        if isinstance(snapshot, dict) else {})
    item["initial_inventory_total_J"] = (sum(item["initial_inventory_components_J"].values())
                                         if item["initial_inventory_components_J"] else None)
    constraints = ref.get("engineering_constraints", {}).get("constraints", {})
    physical = ref.get("physical_constraints", {})
    registered = {name for name, row in physical.items() if row.get("category") != "applicability"}
    item["required_constraint_ids"] = sorted(set(item["required_constraint_ids"]) | registered)
    item["constraints"] = {}
    for name, row in sorted(constraints.items()):
        if row.get("required", True):
            item["constraints"][str(name)] = {
                "value": row.get("worst_value", row.get("value")),
                "margin": row.get("margin"), "threshold": row.get("threshold"),
                "margin_lower": row.get("margin_lower"), "margin_upper": row.get("margin_upper"),
                "registered_model": row.get("model") if name in registered else None,
                "unit": row.get("unit", "unknown"), "comparison": row.get("comparison", "unknown"),
                "status": row.get("status", "unknown")}
    if metric == FUSION_Q:
        item["constraint_measurements"] = _fusion_constraint_measurements(
            source, ref, result.get("candidate_graph", {}), item["required_constraint_ids"])
    item["stability"] = _stability(ref, source)
    item["cycle_status"] = ref.get("cycle", {}).get("status", "unknown")
    requested_steps = solver.get("requested_steps")
    completed_trajectory = (isinstance(requested_steps, int) and not isinstance(requested_steps, bool)
        and requested_steps > 0 and solver.get("completed_steps") == requested_steps)
    item["metrics_reliable"] = (solver.get("status") == "converged" and completed_trajectory and
        solver.get("completed_steps") == solver.get("requested_steps") and
        item["model_applicability_status"] == "within_executable_declared_domains" and
        item["energy_status"] == "computed")
    item["raw_input_path"] = str(project_path(input_ref))
    item["raw_result_path"] = str(project_path(result_ref))

    missing_required_constraints = sorted(set(item["required_constraint_ids"]) - set(item["constraints"]))
    item["missing_required_constraint_ids"] = missing_required_constraints
    required_rows = [item["constraints"][name] for name in item["required_constraint_ids"]
                     if name in item["constraints"]]
    required_constraints_complete = (not missing_required_constraints and
        all(row.get("status") in ("met", "not_met", "borderline") and
            row.get("unit") not in (None, "unknown") and
            row.get("comparison") in ("<=", ">=", "<", ">") and
            _finite(row.get("margin")) and _finite(row.get("threshold")) and _finite(row.get("value"))
            for row in required_rows))
    complete = (solver.get("status") == "converged" and completed_trajectory and
                item["evaluation_status"] == "computed_for_declared_task" and
                item["model_applicability_status"] == "within_executable_declared_domains" and
                item["energy_status"] == "computed" and
                metric in (METRIC, FUSION_Q) and _finite(item["metrics"].get(metric)) and required_constraints_complete and
                (not item["task"].get("physical_observations") or isinstance(ref.get("physical_constraints"), dict)))
    if solver.get("status") == "out_of_domain" or item["model_applicability_status"] in (
            "outside_executable_declared_domains", "domain_exit", "closure_domain_exit"):
        item["status"] = "out_of_domain"
        item["reasons"].append("candidate left a declared model domain")
    elif complete and item["result_status"] in ("met", "not_met", "borderline"):
        item["status"] = "complete"
    else:
        item["status"] = "incomplete_evaluation"
        if solver.get("status") != "converged" or not completed_trajectory:
            item["reasons"].append("solver did not complete the requested trajectory")
        if item["evaluation_status"] != "computed_for_declared_task":
            item["reasons"].append("common evaluation is incomplete")
        if item["model_applicability_status"] != "within_executable_declared_domains":
            item["reasons"].append("model applicability is unknown or unsupported")
        if item["energy_status"] != "computed" or not _finite(item["metrics"].get(metric)):
            item["reasons"].append(item.get("fusion_q", {}).get("reason", f"required search metric {metric} is unavailable"))
        if missing_required_constraints:
            item["reasons"].append("required engineering constraints are missing: " + ", ".join(missing_required_constraints))
        elif not required_constraints_complete:
            item["reasons"].append("one or more required engineering-constraint values or margins are unavailable")
        if item["result_status"] not in ("met", "not_met", "borderline"):
            item["reasons"].append("physical result classification is incomplete")
    return item


def _same_inventory(a: dict, b: dict, rtol: float, atol: float) -> bool:
    x = a.get("initial_inventory_components_J", {})
    y = b.get("initial_inventory_components_J", {})
    if not isinstance(x, dict) or not isinstance(y, dict) or not x or not y:
        return False
    if set(x) != set(y):
        # Grid cells represent one physical wall only when both saved graphs,
        # profiles and inventories were independently verified.  Require the
        # entire declared input to be identical except the cell counts; never
        # aggregate arbitrary stores or silently erase a material difference.
        groups_a = a.get("verified_radial_inventory_cells")
        groups_b = b.get("verified_radial_inventory_cells")
        if not isinstance(groups_a, dict) or not isinstance(groups_b, dict) or set(groups_a) != set(groups_b) or not groups_a:
            return False
        left = deepcopy(a.get("input_declaration", {})); right = deepcopy(b.get("input_declaration", {}))
        try:
            for declaration in (left, right):
                for spec in declaration["semantic"]["radial_wall_expansions"]:
                    spec["cells"] = "mesh_resolution"
        except (KeyError, TypeError):
            return False
        if left != right:
            return False
        x = dict(x); y = dict(y)
        for ident in groups_a:
            cells_a, cells_b = groups_a[ident], groups_b[ident]
            if not cells_a or not cells_b or any(k not in x for k in cells_a) or any(k not in y for k in cells_b):
                return False
            wall_a = [x.pop(k) for k in cells_a]; wall_b = [y.pop(k) for k in cells_b]
            if not all(_finite(v) for v in wall_a + wall_b) or not math.isclose(sum(wall_a), sum(wall_b), rel_tol=rtol, abs_tol=atol):
                return False
        if set(x) != set(y):
            return False
    energy_matches = all(_finite(x[key]) and _finite(y[key]) and
               math.isclose(float(x[key]), float(y[key]), rel_tol=rtol, abs_tol=atol)
               for key in x)
    def same_material(left, right):
        if isinstance(left, dict) and isinstance(right, dict):
            return set(left) == set(right) and all(same_material(left[k], right[k]) for k in left)
        if isinstance(left, list) and isinstance(right, list):
            return len(left) == len(right) and all(same_material(u, v) for u, v in zip(left, right))
        if _finite(left) and _finite(right):
            return math.isclose(float(left), float(right), rel_tol=rtol, abs_tol=atol)
        return left == right
    return energy_matches and same_material(a.get("initial_material_inventory", {}),
                                            b.get("initial_material_inventory", {}))


def _constraint_contract(candidate: dict) -> dict:
    return {name: {key: row.get(key) for key in ("unit", "comparison", "threshold")}
            for name, row in candidate.get("constraints", {}).items()}


def _fusion_constraint_measurements(source, ref, graph, required):
    """Match the recorded reduction to a unique physical measurement."""
    semantic = source.get("semantic", {})
    task = semantic.get("physical_task", {})
    regions = {row["id"]: {key: row.get(key) for key in ("geometry_kind", "owner")}
               for row in semantic.get("regions", [])}
    stores = {row["id"]: row for row in semantic.get("stores", [])}
    parameters = {row["id"]: row for row in semantic.get("parameters", [])}
    cells = task.get("cell_volume_measures", {})
    declarations = {row["id"]: row for row in semantic.get("constraints", [])}
    records = ref.get("engineering_constraints", {}).get("constraints", {})
    chain = ref.get("model_assumption_chain", {})
    operators = graph.get("hypergraph", {}).get("operators", {})
    states = Counter(op.get("metadata", {}).get("semantic_id") for op in operators.values()
                     if op.get("metadata", {}).get("semantic_kind") == "storage")

    def parameter_scope(ident):
        row = parameters[ident]
        return {key: row.get(key) for key in ("unit", "shape", "spatial_extents", "component_extents", "value")}

    store_roles = {ident: {"role": fusion_inventory_role(row, regions),
                           "cell_measure": parameter_scope(cells[ident]) if cells.get(ident) in parameters else None}
                   for ident, row in stores.items()}
    region_roles = Counter(json.dumps(role, sort_keys=True) for role in regions.values())
    role_counts = Counter(json.dumps(role, sort_keys=True) for role in store_roles.values())

    def store_scope(ident):
        role = store_roles[ident]
        region_role = role["role"]["region"]
        if (states[ident] != 1 or role_counts[json.dumps(role, sort_keys=True)] != 1 or
                region_role is None or region_roles[json.dumps(region_role, sort_keys=True)] != 1):
            raise ValueError("ambiguous measured inventory")
        return role

    process_rows = {row["id"]: row for key in ("computed_processes", "conserved_processes")
                    for row in semantic.get(key, [])}

    def process_scope(ident, ancestors):
        if ident in ancestors:
            raise ValueError("cyclic measurement source")
        row = process_rows[ident]
        computed = chain.get("computed_processes", {}).get(ident)
        entry = computed if computed is not None else chain["processes"][ident]
        operator = operators[entry["operator" if computed is not None else "model_operator"]]
        if operator.get("metadata", {}).get("semantic_id") != ident:
            raise ValueError("unverified measurement operator")
        args = row.get("inputs", {})

        def binding(port):
            kind, _, name = args[port].partition(":")
            if kind in ("store", "rate", "temperature"):
                physical = store_scope(name)
            elif kind == "process":
                physical = process_scope(name, ancestors | {ident})
            elif kind == "parameter":
                physical = parameter_scope(name)
            else:
                raise ValueError("unsupported measurement input")
            return {"input_kind": kind, "physical": physical}

        def expression(name):
            if name.startswith("$"):
                return binding(name[1:])
            node = row["expression"]["nodes"][name]
            operands = [expression(arg) for arg in node.get("args", [])]
            if node["op"] in ("add", "multiply"):
                operands.sort(key=lambda item: json.dumps(item, sort_keys=True))
            return {"operation": {k: v for k, v in node.items() if k != "args"}, "operands": operands}

        body = row.get("expression")
        closure = operator.get("metadata", {}).get("semantic_formula")
        if not body and not closure:
            raise ValueError("unverified measurement closure")
        output = {key: value for key, value in operator["outputs"]["value"].items()
                  if key not in ("value", "space")}
        endpoints = [{"store": store_scope(c["store"]), "coefficient": c["coefficient"], "unit": c["unit"]}
                     for c in row.get("contributions", [])]
        boundary = next((b for b in semantic.get("boundaries", []) if b["id"] == row.get("boundary_id")), {})
        return {"definition": expression(body["root"]) if body else
                {"closure": closure, "inputs": {port: binding(port) for port in args}},
                "output": output, "balance_kind": row.get("balance_kind"),
                "account_role": row.get("account_role", "unclassified"),
                "boundary": {k: v for k, v in boundary.items() if k not in ("id", "name")},
                "endpoints": sorted(endpoints, key=lambda item: json.dumps(item, sort_keys=True))}

    result = {}
    for name in required:
        try:
            actual = records[name]
            if actual.get("source_kind") == "registered_physical_model":
                observations = task["physical_observations"]
                def observation_scope(role):
                    row = observations[role]
                    kind, _, ident = row["source"].partition(":")
                    if kind == "parameter":
                        physical = {k: v for k, v in parameter_scope(ident).items() if k != "value"}
                    elif kind in ("store", "temperature"):
                        physical = store_scope(ident)
                    elif kind == "process":
                        physical = process_scope(ident, set())
                    else:
                        raise ValueError("unverified registered constraint observation")
                    return {"kind": kind, "physical": physical, "basis": row["basis"]}
                result[name] = {"model": actual["model"], "category": actual["category"],
                    "observations": {role: observation_scope(role) for role in actual["observation_sources"]},
                    **{key: actual[key] for key in ("unit", "comparison", "threshold", "threshold_basis")}}
                continue
            declared = declarations[name]
            ident = actual["source"]
            keys = ("diagnostic", "aggregation", "comparison", "unit", "threshold")
            defaults = {"aggregation": "scalar"}
            if (ident != declared["process_id"] or not actual.get("required") or
                    actual.get("threshold_basis") != declared.get("threshold_basis", "unknown") or
                    any(actual.get(key) != declared.get(key, defaults.get(key)) for key in keys) or
                    any(actual.get(key) is None for key in keys)):
                continue
            scope = {"inventory": store_scope(ident)} if ident in stores else {
                "process": process_scope(ident, set())}
            if actual["diagnostic"] != "value":
                scope["diagnostic_input_unit"] = task["constraint_diagnostic_units"][ident][actual["diagnostic"]]
            result[name] = {**scope, **{key: actual[key] for key in keys}}
        except (KeyError, ValueError):
            continue
    return result


def constraint_matches(left, right):
    """Return corresponding margin rows, or None for different/ambiguous measurements."""
    if left.get("objective_metric") != FUSION_Q:
        contract = _constraint_contract(left)
        return [(name, name) for name in sorted(contract)] if contract == _constraint_contract(right) else None

    def by_measurement(candidate):
        measurements = candidate.get("constraint_measurements", {})
        if set(measurements) != set(candidate.get("required_constraint_ids", [])):
            return None
        rows = {json.dumps(row, sort_keys=True): name for name, row in measurements.items()}
        return rows if len(rows) == len(measurements) else None

    a, b = by_measurement(left), by_measurement(right)
    if a is None or b is None or a.keys() != b.keys():
        return None
    return [(a[key], b[key]) for key in sorted(a)]


def _same_comparison_resources(left, right):
    if left.get("objective_metric") != FUSION_Q:
        return _same_inventory(left, right, 1e-3, 1e-9)
    a = left.get("fusion_resource_scope", [])
    b = right.get("fusion_resource_scope", [])
    return bool(a) and a == b and not _ambiguous_fusion_resources(a)


def _ambiguous_fusion_resources(resources):
    roles = [json.dumps(row["role"], sort_keys=True) for row in resources]
    return len(roles) != len(set(roles))


def _objective_absolute_resolution(candidate: dict) -> float:
    """Use the associated task resolution in the objective's own unit."""
    if candidate.get("objective_metric") == FUSION_Q:
        return float(candidate["fusion_q"]["absolute_resolution"])
    task = candidate.get("input_declaration", {}).get("semantic", {}).get("physical_task", {})
    rows = task.get("objectives", []) if isinstance(task, dict) else []
    if not isinstance(rows, list):
        return 0.0
    values = [float(row["absolute_resolution"]) for row in rows if isinstance(row, dict)
              and row.get("metric") == "inventory_adjusted_useful_net" and row.get("unit") == "J"
              and _finite(row.get("absolute_resolution")) and row["absolute_resolution"] >= 0]
    return max(values, default=0.0)


def required_constraint_names(source: dict) -> set[str]:
    """Return constraints required by the candidate's declared task.

    A task with no engineering constraints can still have a complete energy
    evaluation. Older inputs without a task-level list fall back to required
    candidate constraint declarations.
    """
    semantic = source.get("semantic", {})
    task = semantic.get("physical_task", {})
    declared = task.get("required_engineering_constraints")
    if isinstance(declared, list):
        return {str(value) for value in declared if str(value)}
    rows = semantic.get("constraints", [])
    if isinstance(rows, list):
        return {str(row.get("id", "")) for row in rows
                if isinstance(row, dict) and row.get("id") and row.get("required", True)}
    return set()


def _unknown_model_information(candidate: dict) -> list[str]:
    unknowns = [str(value) for value in candidate.get("declared_missing_physics", [])]
    if candidate.get("input_snapshot_status") != "saved_full_declaration":
        unknowns.append("legacy result has no full saved input declaration; earlier same-path changes cannot be excluded")
    contracts = candidate.get("selected_model_contracts", {})
    process_groups=candidate.get("process_contracts", {})
    has_process_contracts=(isinstance(process_groups,dict) and any(bool(group) for group in process_groups.values()))
    if not contracts and not has_process_contracts:
        unknowns.append("selected process or model contracts and model error are not declared")
    uncertainty_declared = False
    def walk(value, path="model"):
        nonlocal uncertainty_declared
        if isinstance(value, dict):
            uncertainty = value.get("uncertainty")
            if uncertainty is not None:
                uncertainty_declared = True
            if isinstance(uncertainty, str) and uncertainty.strip().lower() in (
                    "unknown", "unquantified", "not_quantified", "not quantified"):
                unknowns.append(f"{path}: {uncertainty}; source={value.get('source', 'unknown')}")
            elif (isinstance(uncertainty, dict) and
                  uncertainty.get("status") == "exact_for_declared_ideal_model" and
                  isinstance(uncertainty.get("basis"), str) and uncertainty["basis"].strip()):
                pass  # Explicit ideal-model premise, not a real-world accuracy claim.
            elif uncertainty is not None:
                # A label or a numeric value alone is not an output error
                # bound. This comparator does not yet propagate a supplied
                # model-error bound into objective and constraint intervals.
                unknowns.append(f"{path}: model uncertainty has not been propagated to comparison metrics")
            for key, child in value.items():
                walk(child, f"{path}.{key}")
        elif isinstance(value, list):
            for index, child in enumerate(value):
                walk(child, f"{path}[{index}]")
    walk(contracts)
    # Candidate-defined expressions and other process families can carry
    # their own uncertainty even when registered closures are also present.
    # Checking only selected_model_contracts would silently drop those gaps.
    walk(candidate.get("process_contracts", {}), "process")
    if contracts and not uncertainty_declared:
        unknowns.append("selected models do not declare their uncertainty")
    return sorted(set(unknowns))


def _scenario_evidence(candidate: dict, records: list[dict]) -> dict:
    """Inspect actual variants of one design; sampled extrema are not bounds."""
    if not records:
        return {"status": "not_supplied", "cases": []}
    cases = []
    base = candidate.get("input_declaration", {})
    for record in records:
        case = inspect_candidate(record)
        varied = record.get("varied_parameters", [])
        reason = ""
        basis = record.get("basis")
        if (not isinstance(varied, list) or not varied or not all(isinstance(x, str) and x for x in varied)
                or not isinstance(basis, str) or not basis.strip()):
            reason = "scenario requires explicit varied parameter IDs and basis"
        else:
            original = deepcopy(base)
            variant = deepcopy(case.get("input_declaration", {}))
            def erase_values(data):
                params = data.get("semantic", {}).get("parameters", [])
                found = set()
                for p in params:
                    if p.get("id") in varied:
                        p.pop("value", None)
                        found.add(p["id"])
                return found
            if erase_values(original) != set(varied) or erase_values(variant) != set(varied) or original != variant:
                reason = "scenario changes more than declared parameter values"
            elif (case.get("status") != "complete" or case.get("solver") != candidate.get("solver") or
                  not _same_comparison_resources(candidate, case) or
                  case.get("fusion_task_scope") != candidate.get("fusion_task_scope") or
                  constraint_matches(candidate, case) is None):
                reason = "scenario is incomplete or its numerical window, resource, or constraint contract differs"
        cases.append({"member_id": case.get("member_id"), "input": case.get("input"),
                      "result": case.get("result"), "varied_parameters": varied,
                      "basis": basis,
                      "status": "valid" if not reason else "invalid", "reason": reason,
                      "metrics": case.get("metrics", {}), "constraints": case.get("constraints", {}),
                      "stability": case.get("stability", {}), "parameters": case.get("parameters", {})})
    valid = all(c["status"] == "valid" for c in cases)
    metric = candidate.get("objective_metric", METRIC)
    values = [candidate.get("metrics", {}).get(metric)] + [c.get("metrics", {}).get(metric) for c in cases]
    valid = valid and all(_finite(x) for x in values)
    return {"status": "computed" if valid else "incomplete", "cases": cases,
            metric_range_key(metric, "sampled"): [min(values), max(values)] if valid else None,
            "interpretation": "listed actual scenarios and nominal only; not a continuous bound or probability"}


def _model_variant_evidence(candidate: dict, records: list[dict]) -> dict:
    """Bind actual re-solves to declared process-category substitutions.

    These observations are deliberately not treated as an error bound.  The
    unchanged declaration check prevents unrelated candidate edits from being
    presented as model discrepancy. Model applicability and each result's
    complete input snapshot are checked by inspect_candidate.
    """
    cases = []
    metric = candidate.get("objective_metric", METRIC)
    for record in records:
        case = inspect_candidate(record)
        processes = record.get("substituted_processes")
        basis = record.get("basis")
        reason = ""
        if (not isinstance(processes, list) or not processes or
                not all(isinstance(x, str) and x for x in processes) or
                len(set(processes)) != len(processes) or
                not isinstance(basis, str) or not basis.strip()):
            reason = "model variant requires unique process IDs and a substitution basis"
        else:
            original = deepcopy(candidate.get("input_declaration", {}))
            variant = deepcopy(case.get("input_declaration", {}))
            def remove_categories(data):
                found = {}
                semantic = data.get("semantic", {})
                for section in ("processes", "conserved_processes", "computed_processes",
                                "algebraic_relations", "residual_relations"):
                    for row in semantic.get(section, []):
                        if row.get("id") in processes:
                            found[row["id"]] = row.pop("required_closure_category", None)
                return found
            a, b = remove_categories(original), remove_categories(variant)
            if (set(a) != set(processes) or set(b) != set(processes) or
                    original != variant or any(not a[k] or not b[k] or a[k] == b[k] for k in a)):
                reason = "variant must change only the declared process model categories"
            elif (case.get("status") != "complete" or
                  case.get("input_snapshot_status") != "saved_full_declaration" or
                  candidate.get("input_snapshot_status") != "saved_full_declaration" or
                  case.get("task") != candidate.get("task") or
                  case.get("boundaries") != candidate.get("boundaries") or
                  case.get("solver") != candidate.get("solver") or
                  not _same_comparison_resources(candidate, case) or
                  case.get("fusion_task_scope") != candidate.get("fusion_task_scope") or
                  constraint_matches(candidate, case) is None):
                reason = "variant is incomplete or its snapshot, task, window, resource, or constraint contract differs"
            elif case.get("selected_model_contracts") == candidate.get("selected_model_contracts"):
                reason = "saved evaluation does not establish a selected-model difference"
            else:
                def selected_processes(item):
                    result = {}
                    for section in item.get("process_contracts", {}).values():
                        if isinstance(section, dict):
                            result.update(section)
                    return result
                old, new = selected_processes(candidate), selected_processes(case)
                if any(not isinstance(old.get(k), dict) or not isinstance(new.get(k), dict) or
                       old[k].get("category") != a[k] or new[k].get("category") != b[k] or
                       not old[k].get("formula") or not new[k].get("formula") or
                       old[k].get("formula") == new[k].get("formula") for k in a):
                    reason = "selected process contracts do not confirm each declared substitution"
        changes = {}
        if not reason:
            changes["net_J" if metric == METRIC else metric] = case["metrics"][metric] - candidate["metrics"][metric]
            changes["constraint_margin"] = {
                name: {"delta": row["margin"] - candidate["constraints"][name]["margin"],
                       "unit": row["unit"]}
                for name, row in case.get("constraints", {}).items()
                if name in candidate.get("constraints", {}) and
                _finite(row.get("margin")) and _finite(candidate["constraints"][name].get("margin"))}
            if (case.get("stability", {}).get("status") == "computed" and
                    candidate.get("stability", {}).get("status") == "computed" and
                    _finite(case["stability"].get("growth_rate_s-1")) and
                    _finite(candidate["stability"].get("growth_rate_s-1"))):
                changes["window_growth_rate_s-1"] = (case["stability"]["growth_rate_s-1"] -
                                                      candidate["stability"]["growth_rate_s-1"])
        cases.append({"member_id": case.get("member_id"), "input": case.get("input"),
                      "result": case.get("result"), "substituted_processes": processes,
                      "basis": basis, "status": "valid" if not reason else "invalid", "reason": reason,
                      "metrics": case.get("metrics", {}), "constraints": case.get("constraints", {}),
                      "stability": case.get("stability", {}),
                      "selected_model_contracts": case.get("selected_model_contracts", {}),
                      "observed_changes_from_nominal": changes})
    values = [candidate.get("metrics", {}).get(metric)] + [c["metrics"].get(metric) for c in cases]
    valid = bool(cases) and all(c["status"] == "valid" for c in cases) and all(_finite(x) for x in values)
    return {"status": "computed" if valid else "incomplete", "cases": cases,
            metric_range_key(metric, "observed"): [min(values), max(values)] if valid else None,
            "interpretation": "observed model substitutions only; not an error bound or probability"}


def _model_error_evidence(candidate: dict, records: list[dict]) -> dict:
    """Bind listed process-error re-solves to one declaration and actual graph.

    This records sample envelopes, not an interval bound, confidence level, or
    a claim that distinct factors are independent. Failure and missing inputs
    remain visible. No comparator order is inferred from these samples alone.
    """
    metric = candidate.get("objective_metric", METRIC)
    base = deepcopy(candidate.get("input_declaration", {}))
    def unpack(data):
        samples, declared, unsampled = {}, {}, set()
        semantic = data.get("semantic", {})
        for section in ("computed_processes", "conserved_processes", "closures"):
            for row in semantic.get(section, []):
                error = row.get("model_error")
                if not isinstance(error, dict) or error.get("status") != "bounded":
                    continue
                ident = (section, str(row.get("id", "")))
                factor = error.get("factor")
                value = error.pop("sample", None)
                declared[ident] = deepcopy(error)
                if value is None:
                    unsampled.add(factor)
                    continue
                if (not isinstance(factor, str) or not factor.strip() or not _finite(value)
                        or not _finite(error.get("lower")) or not _finite(error.get("upper"))
                        or not error["lower"] <= value <= error["upper"]):
                    raise ValueError("invalid factor or sample")
                if factor in samples and samples[factor] != value:
                    raise ValueError("shared factor has inconsistent samples")
                samples[factor] = value
        if unsampled.intersection(samples):
            raise ValueError("shared factor is sampled on only some of its outputs")
        return declared, samples
    def applied_node_matches(op, error):
        node=op.get("ast",{}).get(op.get("root"),{})
        relative_constant=(error.get("effect")=="relative_output" and error.get("input_dependence")=="constant")
        expected_op="scale" if relative_constant else "model_error_apply"
        expected_factor=(1.0+float(error["sample"])) if relative_constant else float(error["sample"])
        args=node.get("args")
        if not isinstance(args,list) or not args or not isinstance(args[0],str) or args[0].startswith("$"):
            return False
        if error.get("input_dependence")=="proportional_to_input":
            if len(args)!=2 or args[1]!="$"+str(error.get("dependence_input","")): return False
        elif len(args)!=1:
            return False
        return (node.get("op")==expected_op and math.isclose(float(node.get("factor",float("nan"))),
                expected_factor,rel_tol=1e-12,abs_tol=1e-12))

    def selected_closures(result):
        operators = result.get("candidate_graph", {}).get("hypergraph", {}).get("operators", {})
        return {name: op["metadata"]["semantic_closure_id"] for name, op in operators.items()
                if op.get("metadata", {}).get("semantic_closure_id")}

    cases=[]
    try:
        base_declared, _ = unpack(base)
        base_closures = selected_closures(read_toml(candidate["result"])) if base_declared else {}
    except (ValueError, TypeError, KeyError, OSError):
        base_declared = {}
    for record in records:
        case = inspect_candidate(record)
        original = deepcopy(base)
        variant = deepcopy(case.get("input_declaration", {}))
        reason = ""
        samples = {}
        try:
            declared, samples = unpack(variant)
            if not base_declared or declared != base_declared or original != variant:
                reason = "error scenario changes more than declared model-error samples"
            elif not samples:
                reason = "no executable model-error sample"
            elif (case.get("status") != "complete" or
                  case.get("input_snapshot_status") != "saved_full_declaration" or
                  candidate.get("input_snapshot_status") != "saved_full_declaration" or
                  case.get("task") != candidate.get("task") or
                  case.get("boundaries") != candidate.get("boundaries") or
                  case.get("solver") != candidate.get("solver") or
                  not _same_comparison_resources(candidate, case) or
                  case.get("fusion_task_scope") != candidate.get("fusion_task_scope") or
                  constraint_matches(candidate, case) is None):
                reason = "scenario is incomplete or its task, snapshot, window, resource or constraint contract differs"
            else:
                result = read_toml(record["result"])
                if selected_closures(result) != base_closures:
                    reason = "model-error sample changed selected closure"
                operators = result.get("candidate_graph", {}).get("hypergraph", {}).get("operators", {})
                original_case = case["input_declaration"].get("semantic", {})
                for section in ("computed_processes", "conserved_processes"):
                    if reason:
                        break
                    for row in original_case.get(section, []):
                        error = row.get("model_error", {})
                        if error.get("status") != "bounded" or "sample" not in error:
                            continue
                        matches = [op for op in operators.values() if
                                   op.get("metadata", {}).get("semantic_id") == row.get("id") and
                                   op.get("metadata", {}).get("semantic_model_error") == error]
                        if len(matches) != 1:
                            reason = "saved graph does not identify the sampled process error"
                            break
                        op = matches[0]
                        if not applied_node_matches(op,error):
                            reason = "sample is not present at the actual process output"
                            break
                    if reason:
                        break
                if not reason:
                    for row in original_case.get("closures", []):
                        error=row.get("model_error",{})
                        if error.get("status")!="bounded" or "sample" not in error:
                            continue
                        matches=[op for op in operators.values() if
                                 op.get("metadata",{}).get("semantic_closure_id")==row.get("id") and
                                 op.get("metadata",{}).get("semantic_model_error")==error]
                        if not matches:
                            reason="saved graph does not identify the sampled selected closure"; break
                        for op in matches:
                            if not applied_node_matches(op,error):
                                reason="closure sample is not present at the actual process output"; break
                        if reason: break
        except (ValueError, TypeError, KeyError, OSError, tomllib.TOMLDecodeError):
            reason = "invalid model-error declaration or result"
        cases.append({"member_id":case.get("member_id"), "input":case.get("input"),
                      "result":case.get("result"), "status":"valid" if not reason else "invalid",
                      "reason":reason, "factor_samples":samples, "metrics":case.get("metrics", {}),
                      "constraints":case.get("constraints", {}), "stability":case.get("stability", {})})
    valid=bool(cases) and all(c["status"]=="valid" and _finite(c.get("metrics",{}).get(metric)) for c in cases)
    objective_values=[c["metrics"][metric] for c in cases] if valid else []
    margins={}
    for name in sorted({n for case in cases for n in case["constraints"]}):
        rows=[case["constraints"].get(name,{}) for case in cases]
        if valid and all(_finite(row.get("margin")) for row in rows) and len({row.get("unit") for row in rows}) == 1:
            margins[name]={"sampled_range":[min(row["margin"] for row in rows),max(row["margin"] for row in rows)],
                           "unit":rows[0].get("unit")}
    metric_ranges={}
    for quantity in ("finite_window_external_net_J", METRIC, "initial_inventory_J", "final_inventory_J",
                     "inventory_change_J", FUSION_Q, "fusion_yield_J", "external_drive_J", "threshold_margin"):
        values=[case["metrics"].get(quantity) for case in cases]
        if valid and all(_finite(value) for value in values):
            metric_ranges[quantity]={"sampled_range":[min(values),max(values)],
                                     "unit":"1" if quantity in (FUSION_Q, "threshold_margin") else "J"}
    rates=[case["stability"].get("growth_rate_s-1") for case in cases]
    stability=([min(rates),max(rates)] if valid and all(_finite(rate) for rate in rates) else None)
    # A declared finite joint support is different from a continuous interval:
    # only an explicit exhaustive set can turn these solves into a scoped
    # comparison. No product of marginal supports or independence is inferred.
    sem=candidate.get("input_declaration",{}).get("semantic",{})
    support=sem.get("physical_task",{}).get("model_error_joint_support",{})
    exhaustive=False
    try:
        processes=[(section,row) for section in ("computed_processes","conserved_processes")
                   for row in sem.get(section,[])]
        if (valid and not sem.get("processes") and processes and
            isinstance(support,dict) and support.get("interpretation")=="exhaustive_discrete" and
            isinstance(support.get("basis"),str) and support["basis"].strip() and
            isinstance(support.get("samples"),list) and support["samples"] and
            all((section,str(row.get("id",""))) in base_declared for section,row in processes) and
            all(error.get("unquantified")=="none_for_declared_model_scope" for error in base_declared.values())):
            factors={error["factor"] for error in base_declared.values()}
            actual=[case["factor_samples"] for case in cases]
            expected=support["samples"]
            serial=lambda x:json.dumps(x,sort_keys=True,separators=(",",":"))
            valid_support=all(isinstance(row,dict) and set(row)==factors and all(_finite(v) for v in row.values())
                              for row in expected)
            if valid_support and len({serial(row) for row in expected})==len(expected):
                exhaustive=(len(actual)==len(expected) and sorted(map(serial,actual))==sorted(map(serial,expected)))
    except (KeyError,TypeError,ValueError):
        exhaustive=False
    return {"status":"computed_for_listed_samples" if valid else "incomplete", "cases":cases,
            "exhaustive_declared_joint_support":exhaustive,
            "sampled_metric_ranges":metric_ranges,
            metric_range_key(metric, "sampled"): [min(objective_values),max(objective_values)] if objective_values else None,
            "sampled_constraint_margins":margins, "sampled_window_growth_rate_s-1":stability,
            "interpretation":"actual listed joint samples only; no continuous bound, distribution or independence assumed"}


def _compare_stability(left, right, relative_resolution, allow_unrequested):
    branches = [(left, right)]
    if "equilibrium" in left or "equilibrium" in right:
        branches.append((left.get("equilibrium", {}), right.get("equilibrium", {})))
    left_ok = right_ok = True
    for x, y in branches:
        if allow_unrequested and x.get("status") == y.get("status") == "not_applicable_or_not_declared":
            continue
        a, b = x.get("growth_rate_s-1"), y.get("growth_rate_s-1")
        if x.get("status") != "computed" or y.get("status") != "computed" or not (_finite(a) and _finite(b)):
            return False, False
        tolerance = relative_resolution * max(abs(a), abs(b), 1e-9)
        left_ok &= a <= b + tolerance
        right_ok &= b <= a + tolerance
    return left_ok, right_ok


def _fusion_refinement(candidate, record):
    """Observe a smaller-step change on the same saved model and full window."""
    if not record:
        return {"status": "not_supplied"}
    fine = inspect_candidate(record)
    nominal, refined = candidate.get("solver", {}), fine.get("solver", {})
    keys = ("dt_s", "requested_steps", "trajectory_initial_time_s", "acceptance_tolerance",
            "trajectory_numerical_tolerance")
    if (candidate.get("status") != "complete" or fine.get("status") != "complete"
            or candidate.get("input_snapshot_status") != "saved_full_declaration"
            or fine.get("input_snapshot_status") != "saved_full_declaration"
            or fine.get("input_declaration") != candidate.get("input_declaration")
            or not all(_finite(solver.get(key)) for solver in (nominal, refined) for key in keys)
            or refined["trajectory_initial_time_s"] != nominal["trajectory_initial_time_s"]
            or not 0 < refined["dt_s"] <= 0.5 * nominal["dt_s"]
            or any(refined[key] > nominal[key] for key in keys[-2:])
            or not math.isclose(nominal["dt_s"] * nominal["requested_steps"],
                                refined["dt_s"] * refined["requested_steps"], rel_tol=1e-12)
            or fine.get("selected_model_contracts") != candidate.get("selected_model_contracts")
            or fine.get("process_contracts") != candidate.get("process_contracts")
            or not _same_task_scope(candidate, fine)
            or not _same_comparison_resources(candidate, fine)
            or constraint_matches(fine, candidate) is None):
        return {"status": "incomplete", "reason": "refinement must re-solve the same saved task, models, resources and window at half step or smaller"}
    return {"status": "computed", "result": fine["result"], "dt_s": refined["dt_s"],
            "metrics": fine["metrics"], "constraints": fine["constraints"], "stability": fine["stability"],
            "observed_Q_change": abs(fine["metrics"][FUSION_Q] - candidate["metrics"][FUSION_Q]),
            "scope": "observed timestep difference on the declared model; no general discretization bound"}


def _fusion_threshold(candidate, relative_resolution, extra_unknowns):
    value = candidate.get("metrics", {}).get(FUSION_Q)
    if value is None:
        return {"status": "unknown"}
    target = candidate["fusion_q"]["target"]
    row = {"status": "nominal_only", "target": target, "nominal_margin": value - target}
    refinement = candidate["fusion_numerical_evidence"]
    if refinement["status"] != "computed" or extra_unknowns:
        return row
    model = candidate.get("model_error_evidence", {})
    ranges = model.get("sampled_objective_range") if model.get("exhaustive_declared_joint_support") else None
    if not ranges and (model or _unknown_model_information(candidate)):
        return row
    observed = [value, refinement["metrics"][FUSION_Q], *(ranges or [])]
    resolution = max(_objective_absolute_resolution(candidate), relative_resolution * max(target, *observed),
                     refinement["observed_Q_change"])
    low, high = min(observed) - resolution - target, max(observed) + resolution - target
    row.update(status=("above_on_declared_support" if low > 0 else
                       "below_on_declared_support" if high < 0 else "within_declared_resolution"),
               resolved_margin_range=[low, high],
               scope="declared models, available timestep evidence and any exhaustive discrete samples")
    return row


def _exhaustive_scoped_preference(left, right, relative_resolution, absolute_resolution, metric, margins):
    """Pareto order only on an explicitly exhaustive joint discrete support.

    This is conditional on the declared model/task, not a hardware claim. It
    never infers a bound from endpoints of a continuous uncertainty interval.
    """
    a=left.get("model_error_evidence",{}); b=right.get("model_error_evidence",{})
    if not (a.get("exhaustive_declared_joint_support") and b.get("exhaustive_declared_joint_support")):
        return None
    key_range = metric_range_key(metric, "sampled")
    ar, br = a[key_range], b[key_range]
    range_tolerance = max(absolute_resolution, relative_resolution * max(map(abs, ar + br)))
    if max(ar[0], br[0]) <= min(ar[1], br[1]) + (range_tolerance if metric == FUSION_Q else 0):
        return None
    key=lambda case:json.dumps(case["factor_samples"],sort_keys=True,separators=(",",":"))
    left_cases={key(case):case for case in a["cases"]};right_cases={key(case):case for case in b["cases"]}
    if set(left_cases)!=set(right_cases) or len(left_cases)!=len(a["cases"]) or len(right_cases)!=len(b["cases"]):
        return None
    left_better=right_better=True
    for k in left_cases:
        x,y=left_cases[k],right_cases[k]
        xnet,ynet=x["metrics"].get(metric),y["metrics"].get(metric)
        if not (_finite(xnet) and _finite(ynet)): return None
        tol=max(absolute_resolution,relative_resolution*max(abs(xnet),abs(ynet),1e-300))
        left_better &= xnet-ynet > tol; right_better &= ynet-xnet > tol
        xc,yc=x.get("constraints",{}),y.get("constraints",{})
        for left_name, right_name in margins:
            if left_name not in xc or right_name not in yc:
                return None
            xx,yy=xc[left_name],yc[right_name]
            if xx.get("unit")!=yy.get("unit") or not all(_finite(z) for z in
                (xx.get("margin"),yy.get("margin"),xx.get("value"),yy.get("value"),xx.get("threshold"),yy.get("threshold"))):
                return None
            scale=max(abs(xx["value"]),abs(yy["value"]),abs(xx["threshold"]),abs(yy["threshold"]),1e-300)
            margin_tol=relative_resolution*scale
            left_better &= xx["margin"] >= yy["margin"]-margin_tol
            right_better &= yy["margin"] >= xx["margin"]-margin_tol
        xs,ys=_compare_stability(x.get("stability",{}),y.get("stability",{}),relative_resolution,metric==FUSION_Q)
        left_better &= xs
        right_better &= ys
    if left_better == right_better: return None
    return "left" if left_better else "right"


def compare_candidates(records: list[dict], relative_resolution: float = 1e-3,
                       task_group: str | None = None,
                       additional_unknowns: list[str] | None = None,
                       allow_time_discretization: bool = False) -> dict:
    """Compare N actual candidates without making a composite score.

    A complete `not_met` or `borderline` result is eligible for exploration.
    It is not upgraded to a successful physical result. Incomplete, unsupported,
    and task-mismatched candidates are retained with explicit exclusion reasons.
    """
    if not _finite(relative_resolution) or relative_resolution <= 0:
        raise ValueError("relative_resolution must be finite and positive")
    candidates = [inspect_candidate(row) for row in records]
    metrics = {item["objective_metric"] for item in candidates if "objective_metric" in item}
    metric = next(iter(metrics)) if len(metrics) == 1 else METRIC if not metrics else None
    fusion = metric == FUSION_Q
    extra_unknowns = sorted(set(str(x) for x in (additional_unknowns or []) if str(x).strip()))
    for candidate, record in zip(candidates, records):
        if candidate.get("objective_metric") == METRIC and candidate.get("task", {}).get("comparison_reference"):
            candidate["ideal_reference_evidence"] = verify_ideal_constant_reference(candidate)
        if "scenarios" in record:
            candidate["scenario_records"] = deepcopy(record["scenarios"])
            candidate["scenario_evidence"] = _scenario_evidence(candidate, record["scenarios"])
        if "model_variants" in record:
            candidate["model_variant_records"] = deepcopy(record["model_variants"])
            candidate["model_variant_evidence"] = _model_variant_evidence(candidate, record["model_variants"])
        if "model_error_samples" in record:
            candidate["model_error_records"] = deepcopy(record["model_error_samples"])
            candidate["model_error_evidence"] = _model_error_evidence(candidate, record["model_error_samples"])
        if candidate.get("objective_metric") == FUSION_Q:
            if "numerical_refinement" in record:
                candidate["numerical_refinement_record"] = deepcopy(record["numerical_refinement"])
            candidate["fusion_numerical_evidence"] = _fusion_refinement(candidate, record.get("numerical_refinement"))
            candidate["fusion_threshold_evidence"] = _fusion_threshold(candidate, relative_resolution, extra_unknowns)
    known_paths = [x.get("result") or f"missing:{x.get('member_id')}" for x in candidates]
    if len(known_paths) != len(set(known_paths)):
        raise ValueError("each comparison member must identify a distinct saved result")
    eligible = [x for x in candidates if x["status"] == "complete"]
    pairs = []
    for i, left in enumerate(eligible):
        for right in eligible[i + 1:]:
            pair = {"left": left["member_id"], "right": right["member_id"],
                    "left_candidate_id": left["candidate_id"], "right_candidate_id": right["candidate_id"]}
            if left.get("objective_metric") != right.get("objective_metric") or not _same_task_scope(left, right):
                ambiguous=any(side.get("fusion_task_scope",{}).get("ambiguity") for side in (left,right))
                pair.update(status="not_comparable", reason=("ambiguous physical boundary correspondence" if ambiguous
                    else "physical task or external boundary declarations differ"))
            elif left.get("solver") != right.get("solver") and not (
                allow_time_discretization and
                read_toml(left["input"]) == read_toml(right["input"]) and
                all(_finite(c.get("solver", {}).get(k)) for c in (left, right)
                    for k in ("dt_s", "requested_steps", "trajectory_initial_time_s", "acceptance_tolerance")) and
                left["solver"]["trajectory_initial_time_s"] == right["solver"]["trajectory_initial_time_s"] and
                left["solver"]["acceptance_tolerance"] == right["solver"]["acceptance_tolerance"] and
                math.isclose(left["solver"]["dt_s"] * left["solver"]["requested_steps"],
                             right["solver"]["dt_s"] * right["solver"]["requested_steps"], rel_tol=1e-12, abs_tol=1e-12)):
                pair.update(status="not_comparable", reason="solver windows or tolerances differ")
            elif not _same_comparison_resources(left, right):
                ambiguous=any(_ambiguous_fusion_resources(side.get("fusion_resource_scope",[])) for side in (left,right))
                pair.update(status="not_comparable", reason=("ambiguous physical inventory correspondence" if ambiguous
                    else "initial energy or material inventories differ beyond the declared comparison tolerance"))
            elif (margins := constraint_matches(left, right)) is None:
                pair.update(status="not_comparable",
                            reason="required engineering-constraint measurements differ or are ambiguous")
            else:
                pair_metric = left["objective_metric"]
                pair_fusion = pair_metric == FUSION_Q
                if set(left.get("initial_inventory_components_J", {})) != set(right.get("initial_inventory_components_J", {})):
                    pair["inventory_comparison_basis"] = (
                        "verified radial cells aggregated by declared wall; each wall total and other "
                        "inventory components agree within the existing resource tolerance, not necessarily exactly")
                left_model = json.dumps(left.get("selected_model_contracts", {}), sort_keys=True, default=str)
                right_model = json.dumps(right.get("selected_model_contracts", {}), sort_keys=True, default=str)
                # Declared IDs can be candidate labels in generated inputs.
                # Model scope is derived from actual selected formula/fidelity/
                # source contracts, never candidate_id or model_id strings.
                model_difference = left_model != right_model
                ideal_verified = all(c.get("ideal_reference_evidence", {}).get("status") == "verified"
                                     for c in (left, right))
                # The independent exact calculation covers only this explicitly
                # declared ideal equation system, never physical hardware error.
                unknowns = sorted(set(extra_unknowns if ideal_verified else
                                      _unknown_model_information(left) +
                                      _unknown_model_information(right) + extra_unknowns))
                if model_difference and not unknowns:
                    unknowns.append("candidate model contracts differ and no quantified model-error evidence was declared")
                left_net = (left["ideal_reference_evidence"]["exact_net_J"] if ideal_verified else left["metrics"][pair_metric])
                right_net = (right["ideal_reference_evidence"]["exact_net_J"] if ideal_verified else right["metrics"][pair_metric])
                delta = right_net - left_net
                scale = max(abs(left_net), abs(right_net), 1e-300)
                relative_delta = abs(delta) / scale
                absolute_resolution = max(_objective_absolute_resolution(left), _objective_absolute_resolution(right))
                numeric_ready = True
                if pair_fusion:
                    refinements = [side["fusion_numerical_evidence"] for side in (left, right)]
                    numeric_ready = all(evidence["status"] == "computed" for evidence in refinements)
                    if numeric_ready:
                        absolute_resolution = max(absolute_resolution, sum(evidence["observed_Q_change"] for evidence in refinements))
                    else:
                        unknowns.append("both candidates need matching smaller-step Q evidence")
                objective_tolerance = max(relative_resolution * scale, absolute_resolution)
                objective_direction = (1 if delta > objective_tolerance else
                                        -1 if delta < -objective_tolerance else 0)
                constraint_directions = set()
                constraint_rows = {}
                for left_name, right_name in margins:
                    a = left["constraints"][left_name]
                    b = right["constraints"][right_name]
                    left_margin = (left["ideal_reference_evidence"]["exact_constraint_margins"][left_name]
                                   if ideal_verified else float(a["margin"]))
                    right_margin = (right["ideal_reference_evidence"]["exact_constraint_margins"][right_name]
                                    if ideal_verified else float(b["margin"]))
                    margin_delta = right_margin - left_margin
                    margin_scale = max(abs(float(a["value"])), abs(float(b["value"])),
                                       abs(float(a["threshold"])), abs(float(b["threshold"])), 1e-300)
                    margin_tolerance = relative_resolution * margin_scale
                    direction = (1 if margin_delta > margin_tolerance else
                                 -1 if margin_delta < -margin_tolerance else 0)
                    if a.get("registered_model") or b.get("registered_model"):
                        bounds = [a.get("margin_lower"), a.get("margin_upper"),
                                  b.get("margin_lower"), b.get("margin_upper")]
                        if not all(_finite(v) for v in bounds):
                            numeric_ready = False
                            unknowns.append(f"registered constraint {left_name} lacks robust margins")
                        else:
                            al, au, bl, bu = bounds
                            if bl > au + margin_tolerance:
                                direction = 1
                            elif al > bu + margin_tolerance:
                                direction = -1
                            elif max(au, bu) - min(al, bl) <= margin_tolerance:
                                direction = 0
                            else:
                                numeric_ready = False
                                unknowns.append(f"registered constraint {left_name} has overlapping uncertainty")
                    if direction:
                        constraint_directions.add(direction)
                    constraint_rows[left_name] = {
                        "right_constraint": right_name,
                        "left_margin": a["margin"], "right_margin": b["margin"],
                        "delta_right_minus_left": margin_delta, "unit": a["unit"],
                        "relative_resolution": relative_resolution,
                        "comparison_direction": ("right_better" if direction > 0 else
                                                  "left_better" if direction < 0 else "within_resolution")}
                if pair_fusion:
                    stability_left, stability_right = _compare_stability(left["stability"], right["stability"],
                                                                        relative_resolution, True)
                    if not stability_left or not stability_right:
                        if stability_left or stability_right:
                            constraint_directions.add(-1 if stability_left else 1)
                        else:
                            numeric_ready = False
                            unknowns.append("requested stability comparison is unavailable")
                resolution_key = "effective_absolute_resolution" if pair_fusion else "declared_absolute_resolution_J"
                pair[resolution_key] = absolute_resolution
                pair.update(metric=pair_metric, left_value=left_net,
                            right_value=right_net, delta_right_minus_left=delta,
                            relative_difference=relative_delta, relative_resolution=relative_resolution,
                            objective_direction=("right_better" if objective_direction > 0 else
                                                 "left_better" if objective_direction < 0 else "within_resolution"),
                            constraint_margin_comparisons=constraint_rows,
                            model_contracts_differ=model_difference,
                            independent_ideal_reference_used=ideal_verified)
                left_error = left.get("model_error_evidence", {"status":"not_supplied"})
                right_error = right.get("model_error_evidence", {"status":"not_supplied"})
                sampled_range = metric_range_key(pair_metric, "sampled")
                observed_range = metric_range_key(pair_metric, "observed")
                left_range = "left_range" if pair_fusion else "left_range_J"
                right_range = "right_range" if pair_fusion else "right_range_J"
                if (left_error.get("status") == right_error.get("status") == "computed_for_listed_samples"):
                    a, b = left_error[sampled_range], right_error[sampled_range]
                    def joint_cases(evidence):
                        return sorted(json.dumps(case["factor_samples"],sort_keys=True)
                                      for case in evidence["cases"])
                    pair["sampled_model_error_comparison"] = {
                        left_range:a, right_range:b,
                        "overlap":max(a[0],b[0])<=min(a[1],b[1])+(objective_tolerance if pair_fusion else 0),
                        "same_joint_factor_samples":joint_cases(left_error)==joint_cases(right_error),
                        "basis":"actual listed joint model-error samples only; not a continuous bound"}
                    unknowns.append("finite model-error samples do not establish an all-domain output bound")
                elif "model_error_evidence" in left or "model_error_evidence" in right:
                    unknowns.append("model-error propagation samples missing or incomplete for at least one candidate")
                left_scenario = left.get("scenario_evidence", {"status": "not_supplied"})
                right_scenario = right.get("scenario_evidence", {"status": "not_supplied"})
                left_variants = left.get("model_variant_evidence", {"status": "not_supplied"})
                right_variants = right.get("model_variant_evidence", {"status": "not_supplied"})
                if left_variants["status"] == right_variants["status"] == "computed":
                    a, b = left_variants[observed_range], right_variants[observed_range]
                    pair["observed_model_comparison"] = {
                        left_range: a, right_range: b,
                        "overlap": max(a[0], b[0]) <= min(a[1], b[1]),
                        "basis": "nominal and actual model substitutions only; not a model-error bound"}
                    unknowns.append("observed model differences do not establish a model-error bound")
                elif "model_variant_evidence" in left or "model_variant_evidence" in right:
                    unknowns.append("model substitution evidence is missing or incomplete for at least one candidate")
                if left_scenario["status"] == right_scenario["status"] == "computed":
                    a, b = left_scenario[sampled_range], right_scenario[sampled_range]
                    def case_conditions(evidence):
                        return sorted(json.dumps({p: c['parameters'].get(p) for p in c['varied_parameters']},
                                                 sort_keys=True) for c in evidence['cases'])
                    pair["sampled_scenario_comparison"] = {
                        left_range: a, right_range: b,
                        "overlap": max(a[0], b[0]) <= min(a[1], b[1]),
                        "same_listed_parameter_conditions": case_conditions(left_scenario) == case_conditions(right_scenario),
                        "basis": "listed actual scenarios only; not a continuous uncertainty bound"}
                    if not pair["sampled_scenario_comparison"]["same_listed_parameter_conditions"]:
                        unknowns.append("candidate scenario conditions differ")
                    if not pair["sampled_scenario_comparison"]["overlap"]:
                        unknowns.append("sampled extrema do not establish continuous-range bounds")
                elif "scenario_evidence" in left or "scenario_evidence" in right:
                    unknowns.append("scenario evidence is missing or incomplete for at least one candidate")
                scoped_preference = None
                if numeric_ready and not extra_unknowns and not any(key in side for side in (left,right) for key in ("scenario_evidence","model_variant_evidence")):
                    scoped_preference = _exhaustive_scoped_preference(
                        left, right, relative_resolution, absolute_resolution, pair_metric, margins)
                    if pair_fusion and scoped_preference:
                        direction = -1 if scoped_preference == "left" else 1
                        if objective_direction != direction or -direction in constraint_directions:
                            scoped_preference = None
                if scoped_preference:
                    pair.update(status="conditional_ranked_"+scoped_preference+"_over_"+("right" if scoped_preference=="left" else "left"),
                                reason="ordered across every explicitly declared joint discrete model-error case; conditional on the declared model, numerical resolution and remaining unknowns",
                                unknowns=unknowns, scope="declared finite support and task only; no continuous-range, probability or real-device claim")
                elif (not extra_unknowns and left_error.get("exhaustive_declared_joint_support") and
                      right_error.get("exhaustive_declared_joint_support") and
                      pair.get("sampled_model_error_comparison",{}).get("same_joint_factor_samples") and
                      pair["sampled_model_error_comparison"]["overlap"]):
                    pair.update(status="overlap_within_declared_resolution",
                                reason="actual outcomes overlap on the explicitly declared joint discrete support; explore without a preference",
                                unknowns=unknowns, scope="declared finite support and task only")
                elif unknowns:
                    pair.update(status="evidence_insufficient", reason="model uncertainty or required physical information is unknown",
                                unknowns=unknowns)
                elif pair.get("sampled_scenario_comparison", {}).get("overlap"):
                    pair.update(status="overlap_within_declared_resolution",
                                reason="sampled scenario output ranges overlap; no continuous-range coverage is asserted")
                elif objective_direction == 0 and not constraint_directions:
                    pair.update(status="overlap_within_declared_resolution",
                                reason="the objective and required constraint margins are within the declared numerical comparison resolution")
                elif ((objective_direction == 0 and constraint_directions) or
                      (objective_direction != 0 and any(direction == -objective_direction
                                                        for direction in constraint_directions)) or
                      len(constraint_directions) > 1):
                    pair.update(status="incomparable_tradeoff",
                                reason="the selected objective and required limits do not establish one candidate as no worse on every reported criterion")
                else:
                    pair.update(status="ranked_right_over_left" if delta > 0 else "ranked_left_over_right",
                                reason="same declared task, resource inventory, model scope, and required constraints; the resolved objective order does not worsen a required constraint margin")
            pairs.append(pair)

    if len(candidates) < 2:
        status = "insufficient_candidates"
        reason = "at least two candidate records are required"
    elif len(metrics) > 1:
        status = "not_comparable"
        reason = "search objective metrics differ"
    elif len(eligible) < 2:
        status = "evidence_insufficient"
        reason = "fewer than two candidates have complete applicable evaluations"
    elif any(x["status"] != "complete" for x in candidates):
        status = "evidence_insufficient"
        reason = "one or more candidates are incomplete, unsupported, or missing required evaluation data"
    elif any(x["status"] == "not_comparable" for x in pairs):
        status = "not_comparable"
        reason = "candidate task, boundary, initial resource, solver, or constraint contracts differ"
    elif any(x["status"] == "evidence_insufficient" for x in pairs):
        status = "evidence_insufficient"
        reason = "model error or necessary physical information is unknown"
    elif any(x["status"] == "incomparable_tradeoff" for x in pairs):
        status = "incomparable_tradeoff"
        reason = "the candidate set contains an objective and engineering-margin tradeoff with no declared priority"
    elif pairs and all(x["status"].startswith("conditional_ranked_") for x in pairs):
        status = "conditional_order_on_declared_model_error_support"
        reason = "every pair is ordered on the explicitly declared exhaustive joint support, conditional on stated model scope and remaining unknowns"
    elif any(x["status"] == "overlap_within_declared_resolution" for x in pairs):
        status = "overlap_within_declared_resolution"
        reason = "at least one candidate pair overlaps within the declared comparison resolution"
    elif any(x["status"].startswith("conditional_ranked_") for x in pairs):
        status = "evidence_insufficient"
        reason = "conditional and unconditional pairwise evidence cannot be combined into one order"
    else:
        status = "rankable_order_on_declared_fusion_Q" if fusion else "rankable_order_on_declared_net_objective"
        reason = "every candidate pair is ordered on the selected objective"

    preferred = None
    if eligible and metric is not None and (not fusion or status not in ("not_comparable", "insufficient_candidates")):
        preferred = max(eligible, key=lambda x: x["metrics"][metric])
    ranked = None
    if status == "conditional_order_on_declared_model_error_support":
        wins={x["member_id"]:0 for x in eligible}
        for pair in pairs:
            winner=pair["left"] if pair["status"]=="conditional_ranked_left_over_right" else pair["right"]
            wins[winner]+=1
        if sorted(wins.values()) != list(range(len(wins))):
            status="incomparable_tradeoff"; reason="conditional pairwise preferences are not a single transitive order"
        else:
            ranked=sorted(wins,key=lambda member:wins[member],reverse=True)
    if status in ("rankable_order_on_declared_net_objective", "rankable_order_on_declared_fusion_Q"):
        all_ideal = all(x.get("ideal_reference_evidence", {}).get("status") == "verified" for x in eligible)
        ranked = [x["member_id"] for x in sorted(eligible, key=lambda x:
                  x["ideal_reference_evidence"]["exact_net_J"] if all_ideal else x["metrics"][metric], reverse=True)]
    candidate_reports = []
    verified_preferred = ranked[0] if ranked else None
    preference_status = status if ranked else None
    if fusion and not ranked and len(candidates)>=2 and len(eligible)==len(candidates):
        wins = {row["member_id"]: [] for row in eligible}
        for pair in pairs:
            verdict = pair["status"]
            for direction, opposite in (("left","right"),("right","left")):
                if verdict in (f"ranked_{direction}_over_{opposite}",f"conditional_ranked_{direction}_over_{opposite}"):
                    wins[pair[direction]].append(verdict)
        winners=[(member, verdicts) for member, verdicts in wins.items() if len(verdicts)==len(candidates)-1]
        if len(winners)==1:
            verified_preferred, verdicts=winners[0]
            preference_status=("conditional_order_on_declared_model_error_support"
                if any(v.startswith("conditional") for v in verdicts) else "rankable_order_on_declared_fusion_Q")
    for item in candidates:
        candidate_reports.append({key: value for key, value in item.items()
                                  if not key.startswith("raw_")})
    return {"task_group": task_group or "unspecified-task",
            "candidate_count": len(candidates), "eligible_count": len(eligible),
            "candidates": candidate_reports, "pairwise_comparisons": pairs,
            "metric": metric,
            "nominal_preference": None if preferred is None else preferred["candidate_id"],
            "nominal_preference_member_id": None if preferred is None else preferred["member_id"],
            "ranked_order": ranked,
            **({"verified_preferred_member_id": verified_preferred, "preference_status": preference_status,
                "preference_scope": "beats every evaluated member of this group"} if fusion and verified_preferred else {}),
            "relative_comparison_resolution": relative_resolution,
            "resolution_basis": "declared relative resolution and, where present, the matching task absolute resolution; neither is an uncertainty bound",
            "status": status, "reason": reason,
            "ranking_rule": "no weighted score; incomplete candidates are excluded and unknown, task mismatch, or objective-constraint tradeoffs block trusted ranking"}

