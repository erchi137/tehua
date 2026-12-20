"""Meter and allocate worker time for an opt-in semantic search campaign."""

import math
from pathlib import Path
import tomllib


EDIT_LANES = ("performance", "structure")
LANES = (*EDIT_LANES, "model_gaps", "independent_review")
WORKER_LANES = {
    "reference": "model_gaps",
    "model_stage": "model_gaps",
    "model_validate": "model_gaps",
    "model_publish": "model_gaps",
    "recompute": "model_gaps",
    "model_error": "independent_review",
    "fusion_refinement": "independent_review",
}


def validate_config(config):
    shares = config.get("compute_shares")
    weights = config.get("lineage_weights", {})
    if shares is None:
        if weights:
            raise ValueError("lineage_weights requires compute_shares")
        return
    if (not isinstance(shares, dict) or set(shares) != set(LANES)
            or any(type(v) not in (float, int) or not math.isfinite(v) or v <= 0 for v in shares.values())
            or not math.isclose(sum(shares.values()), 1.0, rel_tol=0, abs_tol=1e-9)):
        raise ValueError("compute_shares must give four positive worker-time fractions summing to 1")
    if (not isinstance(weights, dict) or any(type(v) not in (float, int) or not math.isfinite(v) or v <= 0
                                            for v in weights.values())):
        raise ValueError("lineage_weights must give positive weights keyed by initial task group")


def normalized_seconds(state, lane):
    return state.get("compute_by_lane_s", {}).get(lane, 0.0) / state["config"]["compute_shares"][lane]


def edit_lane(state):
    if state["config"].get("compute_shares") is None:
        return None
    return min(EDIT_LANES, key=lambda lane: normalized_seconds(state, lane))


def deferred_structure(state, eligible):
    """Schedule one structural turn for a recently deferred cross-root opportunity."""
    if state["config"].get("compute_shares") is None or not state["config"].get("dynamic_mechanism_sources"):
        return {}
    allowed = {m["id"] for m in eligible}
    recent = state["records"][-24:]
    covered = {r.get("structural_coverage_receipt") for r in recent}
    offers = {}
    structural_turn_seen = set()
    for row in reversed(recent):
        parent = row["parent"]
        if parent not in allowed or row["id"] in covered or parent in structural_turn_seen:
            continue
        selection = row.get("operation_selection", {})
        picked = selection.get("selected", {})
        if row.get("requested_edit_lane") == "structure" or picked.get("compute_lane") == "structure":
            structural_turn_seen.add(parent)
            continue
        if picked.get("compute_lane") != "performance":
            continue
        donors = row.get("eligible_mechanism_donors", {})
        distinct = set()
        for item in selection.get("opportunities", []):
            if item.get("compute_lane") != "structure":
                continue
            identity = item.get("physical_choice") or (item["process"], item["port"], item["new_source"])
            paths = item.get("equivalent_sources", [item["new_source"]])
            if any((don := donors.get(source.split("#", 1)[0], {})).get("initial_root") not in
                   (None, row.get("initial_root")) for source in paths):
                distinct.add(identity)
        if distinct:
            offers.setdefault(parent, {"id": row["id"], "unserved_structural_options": len(distinct)})
    return offers


def background_turn(state, lane, generation_available):
    if state["config"].get("compute_shares") is None or not generation_available:
        return True
    # A requested edit can be charged to the other lane when its legal
    # operations are unavailable. Use delivered worker time so this fallback
    # cannot indefinitely defer eligible reviews or model-gap work.
    worker_seconds = sum(state.get("compute_by_lane_s", {}).values())
    return normalized_seconds(state, lane) <= worker_seconds


def choose_lineage(state, eligible):
    if state["config"].get("compute_shares") is None:
        return None
    last_used = {row["initial_root"]: index for index, row in enumerate(state["records"])
                 if row.get("initial_root")}
    meters = state.get("compute_by_initial_root_s", {})
    weights = state["config"].get("lineage_weights", {})
    roots = {m["id"]: m for m in state["population"] if m["id"] == m.get("initial_root")}
    present = dict.fromkeys(m["initial_root"] for m in eligible)
    return min(present, key=lambda ident: (meters.get(ident, 0.0) / weights.get(roots[ident]["group"], 1.0),
                                          last_used.get(ident, -1)))


def dispatch_context(state, task):
    preferred = edit_lane(state)
    if preferred is None:
        return
    kind, ident = task["kind"], task["id"]
    sources = sorted(
        ((m["id"], m.get("initial_root", m["id"])) for m in state["population"]),
        key=lambda item: len(item[0]), reverse=True,
    )
    sources.extend((row["id"], row.get("initial_root")) for row in reversed(state["records"]))
    lineage = next((root for name, root in sources if ident == name or ident.startswith(name + "-")), None)
    task["initial_root"] = lineage
    if kind in ("generate", "evaluate"):
        row = next(row for row in reversed(state["records"]) if row["id"] == ident)
        task["assigned_lane"] = row.get("requested_edit_lane", preferred)
        task["selection_receipt"] = str(Path(row["input_path"]).with_suffix(".selection.toml"))
    else:
        task["assigned_lane"] = WORKER_LANES.get(kind, "unclassified")


def record_charge(state, task, seconds):
    assigned = task.get("assigned_lane")
    if assigned is None:
        return
    selected = assigned
    receipt = task.get("selection_receipt")
    if receipt and Path(receipt).is_file():
        try:
            with open(receipt, "rb") as stream:
                actual = tomllib.load(stream).get("selected", {}).get("compute_lane")
            if actual in EDIT_LANES:
                selected = actual
        except (OSError, ValueError):
            # Keep the time spent on failed or interrupted generation.
            pass
    by_lane = state.setdefault("compute_by_lane_s", {})
    by_lane[selected] = by_lane.get(selected, 0.) + seconds
    lineage = task["initial_root"]
    if lineage is not None:
        by_root = state.setdefault("compute_by_initial_root_s", {})
        by_root[lineage] = by_root.get(lineage, 0.) + seconds
    state.setdefault("compute_dispatches", []).append({
        "kind": task["kind"], "id": task["id"], "seconds": seconds, "initial_root": lineage,
        "assigned_lane": assigned, "charged_lane": selected,
    })


def summarize(state):
    targets = state["config"]["compute_shares"]
    times = state.get("compute_by_lane_s", {})
    all_worker_time = sum(times.values())
    actual = {lane: times.get(lane, 0.) / all_worker_time if all_worker_time else 0. for lane in LANES}
    return {"target_shares": targets, "worker_s_by_lane": {**dict.fromkeys(LANES, 0.), **times},
            "worker_share_by_lane": actual, "share_minus_target": {lane: actual[lane] - targets[lane] for lane in LANES},
            "worker_s_by_initial_root": state.get("compute_by_initial_root_s", {}),
            "other_accounted_s": state["numeric_s"] - all_worker_time}
