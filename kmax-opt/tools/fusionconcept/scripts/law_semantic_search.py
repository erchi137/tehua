"""Continuous semantic search using the common Julia production evaluator.

Typed rewiring, thermal insertion, feedback-guided optional removal/replacement,
compatible crossover, physical geometry edits and isolated ideal recovery are
bounded by actual contracts. Full R6 acceptance remains separate. Checkpoints
are written before dispatch; an interrupted or ambiguous task is never replayed.
"""
import argparse
import atexit
from collections import Counter
import copy
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
from functools import lru_cache
import random
import shutil
import statistics
import subprocess
import sys
import time


def run_shell_search(argv):
    """The shell worker owns the mission, proposal ledger and library."""
    parser = argparse.ArgumentParser(description="Bounded shell discovery in a fresh private run directory")
    parser.add_argument("--shell-search", required=True, metavar="TOML")
    parser.add_argument("--run-dir", required=True)
    args = parser.parse_args(argv)
    config = Path(args.shell_search).resolve(strict=True)
    root = Path(__file__).resolve().parent.parent
    output = Path(args.run_dir).resolve()
    output.mkdir(parents=True, exist_ok=False)
    from semantic_julia_command import julia_command
    cmd = julia_command()
    cmd[0] = os.environ.get("JULIA", cmd[0])
    cmd.extend(["scripts/hpc/campaign_worker.jl", "--bounded", str(config)])
    return subprocess.call(cmd, cwd=str(root), env=dict(os.environ, WORK_ROOT=str(output)))


# Offline shell workers only require the Python standard library launcher.
if __name__ == "__main__" and any(arg.partition("=")[0] == "--shell-search" for arg in sys.argv[1:]):
    sys.exit(run_shell_search(sys.argv[1:]))

import tomllib

import psutil
from r06_thermal_variation_audit import assess as assess_thermal_variation
from r06_search_extension_policy import recovery_opportunity
from semantic_gap_record import make_gap, save_gap
from semantic_reference_registry import CAPABILITIES as REFERENCE_CAPABILITIES, discover as discover_reference
from r7_comparison import (compare_candidates, inspect_candidate, required_constraint_names,
                           _clean_task, _model_error_evidence, FUSION_Q, METRIC,
                           RANKABLE_STATUSES, objective_metric, fusion_task_scope, fusion_resource_scope,
                           _same_task_scope, _same_comparison_resources, _fusion_refinement, metric_range_key,
                           constraint_matches, matches_inline_snapshot,
                           FUSION_SCOPE_VERSION, verified_saved_channel_evidence)
from r7_uncertainty_propagation import model_error_sample_plan, write_model_error_sample
from semantic_julia_command import julia_command
from semantic_spectral_alpha_pipeline import (CATEGORIES as SPECTRAL_ALPHA_CATEGORIES,
    reference_manifest as spectral_alpha_reference_manifest, selected_contracts as spectral_alpha_contracts)
import law_semantic_compute_policy as compute_policy

ROOT = Path(__file__).resolve().parent.parent
JULIA = julia_command()
_FEEDBACK_SECONDS = 0.0
_OWNER_LOCKS = []

MODEL_GAPS = {'missing_closure', 'closure_domain_uncovered', 'applicability_unknown',
              'ambiguous_closure', 'port_type_mismatch', 'closure_domain_exit'}


def read_toml(path):
    with open(path, 'rb') as f:
        return tomllib.load(f)


def same_solver_contract(actual, root):
    keys=('dt_s','requested_steps','acceptance_tolerance',
          'trajectory_numerical_tolerance','trajectory_initial_time_s')
    return all(k in root and actual.get(k)==root[k] for k in keys)


def acquire_checkpoint_owner(run_dir):
    """Hold an OS-backed, non-blocking lease for the canonical search owner."""
    path = run_dir / '.semantic-search-owner.lock'
    handle = os.fdopen(os.open(path, os.O_CREAT | os.O_RDWR, 0o666), 'r+b')
    try:
        handle.seek(0, os.SEEK_END)
        if handle.tell() == 0:
            handle.write(b'\0')
            handle.flush()
        handle.seek(0)
        if os.name == 'nt':
            import msvcrt
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except (OSError, BlockingIOError) as exc:
        handle.close()
        raise RuntimeError(f'another semantic-search coordinator owns {run_dir}') from exc
    metadata = json.dumps({'pid': os.getpid(), 'created_unix': time.time(),
                           'checkpoint': str((run_dir / 'checkpoint.json').resolve())})
    handle.seek(1)
    handle.write(metadata.encode('utf8'))
    handle.truncate(1 + len(metadata.encode('utf8')))
    handle.flush()
    _OWNER_LOCKS.append(handle)
    return handle


def release_checkpoint_owners():
    for handle in reversed(_OWNER_LOCKS):
        if handle.closed:
            continue
        try:
            if os.name == 'nt':
                import msvcrt
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        except (OSError, ValueError):
            pass
        try:
            handle.close()
        except OSError:
            pass
    _OWNER_LOCKS.clear()


atexit.register(release_checkpoint_owners)


def archive_comparison(run_dir, comparison):
    """Keep the complete comparison available without copying it into each proposal."""
    payload = json.dumps(comparison, ensure_ascii=False, sort_keys=True, separators=(',', ':')).encode('utf8')
    digest = hashlib.sha256(payload).hexdigest()
    path = run_dir / 'comparison-evidence' / (digest + '.json')
    if not path.is_file():
        path.parent.mkdir(exist_ok=True)
        temp = path.with_suffix('.tmp')
        temp.write_bytes(payload)
        replace_with_retry(temp, path)
    return {'path': str(path.relative_to(run_dir)), 'sha256': digest}


def archive_inline_comparisons(run_dir, state):
    """Migrate inline comparisons without altering decisions or their evidence."""
    for event in state.get('comparison_events', []):
        if event.get('event') == 'dynamic_population_comparison' and 'comparison' in event:
            event['comparison_evidence'] = archive_comparison(run_dir, event['comparison'])
            del event['comparison']
    for row in state['records']:
        detail = row.get('credible_comparison')
        if detail is not None and 'candidate_comparison' in detail:
            detail['comparison_evidence'] = archive_comparison(run_dir, detail['candidate_comparison'])
            del detail['candidate_comparison']


def save(path, state):
    global _FEEDBACK_SECONDS
    objectives = state.setdefault('group_objective_metrics', {})
    for member in state['population']:
        metric = member['feedback'].get('objective_metric', METRIC)
        if objectives.setdefault(member['group'], metric) != metric:
            raise RuntimeError('saved search group mixes objective metrics')
    measured=_FEEDBACK_SECONDS
    _FEEDBACK_SECONDS=0.0
    if measured:
        state['numeric_s'] += measured
    if state['config'].get('valid_offspring_target'):
        state['valid_unique_offspring_count'] = len(state.get('valid_offspring', {}))
    if state['config'].get('diagnostic_objectives'):
        counts = Counter(row['status'] for row in state['records'])
        state['diagnostic_offspring_count'] = counts['computed_diagnostic'] + counts['computed_diagnostic_with_gaps']
        state['diagnostic_offspring_with_gaps_count'] = counts['computed_diagnostic_with_gaps']
    temp = path.with_suffix('.tmp')
    formatting = {'separators': (',', ':')} if state['config'].get('valid_offspring_target') else {'indent': 2}
    temp.write_text(json.dumps(state, ensure_ascii=False, **formatting), encoding='utf8')
    replace_with_retry(temp, path)
    if measured:
        with (path.parent/'dispatch_register.md').open('a',encoding='utf8') as ledger:
            ledger.write(f'| coordinator feedback and sampled applicability | measured wall | {measured:.3f} |\n')
    count = state.get('valid_unique_offspring_count', 0)
    if (count and state.get('status') == 'running' and count % 100 == 0
            and not (path.parent / f'milestone-{count:04d}.json').exists()):
        campaign_summary(state, path.parent)


def replace_with_retry(source, target):
    # On Windows another reader can briefly hold the destination open.
    # Keep the fully written temporary file if the bounded retries fail.
    for attempt in range(40):
        try:
            os.replace(source, target)
            return
        except PermissionError:
            if attempt == 39:
                raise
            time.sleep(0.1)


def recover_atomic_checkpoint(path):
    temp = path.with_suffix('.tmp')
    if not temp.exists():
        return
    old = json.loads(path.read_text(encoding='utf8'))
    new = json.loads(temp.read_text(encoding='utf8'))
    pending = old.get('pending')
    old_core = {k: v for k, v in old.items() if k not in ('pending', 'numeric_s')}
    new_core = {k: v for k, v in new.items() if k not in ('pending', 'numeric_s')}
    same_attempt = (pending and new.get('pending') is None and old['records'] and new['records']
                    and old['records'][-1]['id'] == new['records'][-1]['id'] == pending['id']
                    and new['numeric_s'] >= old['numeric_s'] and old_core == new_core)
    if not same_attempt:
        raise RuntimeError('uncommitted checkpoint cannot be safely reconciled automatically')
    suffix = str(int(time.time()))
    shutil.copy2(path, path.with_name('checkpoint_before_atomic_recovery_'+suffix+'.json'))
    shutil.copy2(temp, path.with_name('checkpoint_completed_atomic_recovery_'+suffix+'.json'))
    replace_with_retry(temp, path)


def _feedback_impl(path, source=None, frozen_seed=None):
    data = read_toml(path)
    sol = data.get('solver', {})
    ref = data.get('semantic_reference', {})
    if sol.get('status') != 'converged' or sol.get('completed_steps') != sol.get('requested_steps'):
        return None
    caps = ref.get('capabilities', {})
    task=ref.get('physical_task',{})
    metric=objective_metric(task)
    fusion=metric==FUSION_Q
    explore=fusion and caps.get('fusion_exploration_ready') is True
    if metric not in (METRIC,FUSION_Q) or (not explore and
            caps.get('full_evaluation', {}).get('status') != 'computed_for_declared_task'):
        return None
    if ref.get('model_applicability_status') != 'within_executable_declared_domains':
        return None
    stability_request=ref.get('physical_task',{}).get('stability_evaluation',{})
    stability=ref.get('stability',{})
    requested=[name for name in ('window','equilibrium') if stability_request.get(name) is True]
    stability_summary={}
    for name in ('window','equilibrium'):
        row=stability.get(name,{})
        if name not in requested:
            stability_summary[name]={'status':'not_applicable_or_not_declared',
                                     'reason':'stability quantity was not requested by this task'}
        elif row.get('status')=='computed':
            stability_summary[name]={'status':'computed','method':row.get('method'),
                'duration_s':row.get('duration_s'),'amplification':row.get('amplification'),
                'growth_rate_s-1':row.get('growth_rate_s')}
        else:
            stability_summary[name]={'status':row.get('status','unknown'),
                'reason':row.get('failure') or row.get('reason') or 'requested stability quantity could not be computed'}
    if not explore and ref.get('result_status') not in ('met', 'not_met', 'borderline'):
        return None
    # A declared variation time is a necessary condition for the wall model.
    # Check actual saved temperature rates rather than trusting the declaration.
    try:
        recorded = data.get('run', {}).get('config_path')
        if not recorded:
            return None
        source = Path(source or recorded)
        source_data = read_toml(source)
        if (source.resolve() != Path(recorded).resolve()
                and not verified_relocated_seed(source, path, source_data, data, frozen_seed)):
            return None
        if objective_metric(source_data.get('semantic',{}).get('physical_task',{}))!=metric:
            return None
        thermal_variation=assess_thermal_variation(source_data,data)
    except (OSError,KeyError,TypeError,ValueError,ArithmeticError,RuntimeError):
        return None
    if thermal_variation.get('status') not in ('met','not_applicable'):
        return None
    metrics = []
    for section, key in (('engineering_constraints', 'constraints'), ('objectives', 'objectives')):
        for name, row in sorted(ref.get(section, {}).get(key, {}).items()):
            if not row.get('required', True):
                continue
            if explore and row.get('metric')==FUSION_Q:
                continue
            margin = row.get('margin')
            threshold = row.get('threshold')
            value = row.get('value', row.get('worst_value'))
            if not all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)
                       for x in (margin, threshold, value)):
                return None
            scale = max(abs(threshold), abs(value), float(row.get('resolution', 0)), 1e-300)
            metrics.append((name, row.get('status', ''), max(0.0, -margin / scale)))
    if not metrics:
        return None
    energy=ref.get('system_energy',{})
    q=energy.get('fusion_q',{})
    value=q.get('value') if fusion else energy.get(METRIC)
    if fusion and q.get('status')=='computed' and (not q.get('drive_contributions') or
            not verified_saved_channel_evidence(ref,data.get('candidate_graph',{}),source_data)):
        return None
    if energy.get('status')!='computed' or (not explore and
            (not isinstance(value,(int,float)) or isinstance(value,bool) or not math.isfinite(value))):
        return None
    snapshot=ref.get('initial_inventory_snapshot',{})
    inventories=snapshot.get('energy_J',{})
    if snapshot.get('status')!='computed' or not isinstance(inventories,dict) or not inventories:
        return None
    if not all(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v)
               for v in inventories.values()):
        return None
    # Confidence must cover the models actually executed by every semantic
    # process, not just conserved-process wrappers. In particular an affine
    # face model lives under computed_processes; omitting it makes different
    # physical models appear to have the same search scope.
    processes = data.get('semantic_compilation', {}).get('processes', {})
    chain=ref.get('model_assumption_chain',{})
    rows=list(processes.values())
    for section in ('processes','computed_processes','algebraic_relations','residual_relations','derived_relations'):
        entries=chain.get(section,{})
        if isinstance(entries,dict):
            rows.extend(x for x in entries.values() if isinstance(x,dict))
    models = sorted({(str(row.get('formula', row.get('category', ''))),
                     str(row.get('fidelity', '')), str(row.get('uncertainty', 'unknown')),
                     str(row.get('source', 'unknown')))
                    for row in rows})
    stability_coverage={name:{'status':row.get('status'),'method':row.get('method'),
                              'reason':row.get('reason')}
                        for name,row in stability_summary.items()}
    confidence = {'models': models,
                  'uncertainty_propagation': ref.get('model_assumption_chain', {}).get('uncertainty_propagation', 'unknown'),
                  'stability_coverage':stability_coverage}
    objective={'objective_metric':metric, 'objective_value':value}
    if fusion:
        objective.update(fusion_task_scope=fusion_task_scope(source_data,q), fusion_q_status=q.get('status'),
                         fusion_resource_scope=fusion_resource_scope(source_data,q),
                         fusion_q_reason=q.get('reason'), fusion_threshold_margin=q.get('threshold_margin'))
    elif value is not None:
        objective[METRIC]=float(value)
    return {'result': ref['result_status'], 'violations': sum(x[1] == 'not_met' for x in metrics),
            'normalized_deficits': sorted((x[2] for x in metrics), reverse=True),
            'metrics': metrics, 'causes': ref.get('failure_feedback', {}).get('causes', []),
            'confidence_scope': confidence,'initial_energy_J':inventories,
            'thermal_variation':thermal_variation,'window_stability':stability_summary, **objective}


def feedback(path, source=None, frozen_seed=None):
    global _FEEDBACK_SECONDS
    started=time.monotonic()
    try:
        return _feedback_impl(path, source, frozen_seed)
    finally:
        _FEEDBACK_SECONDS+=time.monotonic()-started


def comparable_inventory(a,b):
    if set(a)!=set(b):
        return False
    return all(math.isclose(float(a[k]),float(b[k]),rel_tol=1e-3,abs_tol=1e-9) for k in a)


def diagnostic_objective(state, group):
    config = state.get('config', state)
    configured = config.get('diagnostic_objectives', {})
    if not configured or group in configured:
        return configured.get(group)
    return next((entry.get('diagnostic_objective') for entry in state.get('added_task_groups', [])
                 if entry['group'] == group), None)


def task_feedback(state, group, source, result, *, measurement_only=False):
    objective = diagnostic_objective(state, group)
    if objective is None:
        frozen = state.get('config', state).get('relocated_seed_evidence', {}).get(group)
        return feedback(result, source, frozen)
    from law_semantic_diagnostic_feedback import diagnostic_feedback
    return diagnostic_feedback(source, result, objective, measurement_only=measurement_only)


def verified_relocated_seed(source, result, declaration, evaluation, frozen):
    if not isinstance(frozen, dict) or not matches_inline_snapshot(declaration, evaluation):
        return False
    return all(editor_input_digest(str(path), file_stamp(path)) == frozen.get(field)
               for path, field in ((source, 'input_sha256'), (result, 'result_sha256')))


def diagnostic_solver_args(state, group, row=None):
    options = state['config'].get('diagnostic_solver_options', {})
    if not options:
        return []
    parents = {entry['group']:entry['parent_group'] for entry in state.get('added_task_groups', [])
               if entry.get('diagnostic_objective') and entry.get('parent_group')}
    while group not in options and group in parents:
        group = parents[group]
    if group not in options:
        return []
    policy = options[group]
    fields = {'construct_initial_current_continuity_compatible', 'initialization_solver', 'linear_solver',
              'resource_contract', 'resource_contract_sha256', 'parent_trajectory_warm_start'}
    if not diagnostic_objective(state, group) or not isinstance(policy, dict) or set(policy) - fields:
        raise ValueError('diagnostic solver options require a diagnostic group and recognized construction or solver fields')
    args = []
    for option in ('initialization_solver', 'linear_solver'):
        if option in policy:
            if policy[option] != 'dense_reference':
                raise ValueError(f'unsupported {option}')
            args.extend(['--'+option.replace('_','-'), policy[option]])
    init = 'construct_initial_current_continuity_compatible'
    if init in policy:
        if type(policy[init]) is not bool:
            raise ValueError(f'{init} must be boolean')
        args.extend(['--'+init.replace('_','-'), str(policy[init]).lower()])
    if 'resource_contract' in policy or 'resource_contract_sha256' in policy:
        if not isinstance(policy.get('resource_contract'), str) or not policy['resource_contract']:
            raise ValueError('diagnostic resource contract requires a path and SHA-256')
        path = project_path(policy['resource_contract'])
        with path.open('rb') as stream:
            if hashlib.file_digest(stream,'sha256').hexdigest() != policy.get('resource_contract_sha256'):
                raise ValueError('diagnostic resource contract does not match its frozen SHA-256')
        args.extend(['--phase065-resource-contract', str(path)])
    warm_start = policy.get('parent_trajectory_warm_start', False)
    if type(warm_start) is not bool:
        raise ValueError('parent_trajectory_warm_start must be boolean')
    if warm_start and row is not None:
        parent = next((m for m in state['population'] if m['id'] == row['parent']), None)
        if (parent is None or parent['group'] != row['group'] or
                parent['feedback'].get('input_family') != 'semantic_graph' or
                'semantic_graph' not in evidence_toml(row['input_path'])):
            raise ValueError('parent trajectory warm start requires a native graph child and its native diagnostic parent')
        path = Path(parent['result_path']).resolve(strict=True)
        # The parent supplies Newton guesses only. The solver rechecks the hash and solves each child step.
        with path.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest()
        args.extend(['--warm-start-trajectory', str(path), '--warm-start-sha256', digest])
    return args


def record_diagnostic_child(state, row, measured, root_feedback, child, result):
    row.update(status='computed_diagnostic', result='diagnostic_only', feedback=measured, design_change='diagnostic_only')
    changed_scope = (measured['diagnostic_task_scope'] != root_feedback['diagnostic_task_scope'] or
                     not comparable_inventory(measured['initial_energy_J'], root_feedback['initial_energy_J']))
    row['diagnostic_task_scope_changed'] = changed_scope
    if not measured['diagnostic_parent_ready']:
        row['status'] = 'computed_diagnostic_with_gaps'
        return
    member = {'id':row['id'], 'input':str(child), 'result_path':str(result), 'feedback':measured,
              'depth':row['depth'], 'visits':0, 'group':row['group']}
    if row.get('initial_root'):
        member['initial_root'] = row['initial_root']
    if changed_scope:
        origin,group,scope = derived_task_group(state, row)
        seed = 'seed-' + str(1 + sum(m['depth'] == 0 for m in state['population']))
        if any(m['group'] == group for m in state['population']):
            raise RuntimeError(f'{group} already exists')
        state.setdefault('added_task_groups', []).append({
            'group':group, 'seed':seed, 'input':str(child), 'result':str(result), 'at_unix':time.time(),
            'origin':origin, 'parent':row['parent'], 'parent_group':row['group'], 'generated_record':row['id'], 'scope':scope,
            'diagnostic_objective':diagnostic_objective(state, row['group'])})
        member.update(id=seed, group=group, depth=0)
        row.update(new_group=group, new_group_seed=seed)
    state['population'].append(member)


def project_path(path):
    value=Path(path)
    return (value if value.is_absolute() else ROOT/value).resolve()


def path_key(path):
    return os.path.normcase(os.path.normpath(str(project_path(path))))


def load_credible_comparison(path):
    report_path=project_path(path)
    report=json.loads(report_path.read_text(encoding='utf8'))
    if report.get('schema') not in ('r7_uncertainty_propagation_v1','r7_uncertainty_propagation_v2') or report.get('status')!='computed':
        raise RuntimeError('uncertainty comparison report is missing or incomplete')
    comparison=report.get('candidate_comparison',{})
    candidates=comparison.get('candidates',[])
    if len(candidates)<2 or comparison.get('task_group')!=report.get('task_group'):
        raise RuntimeError('uncertainty comparison must name at least two candidates in one task group')
    seen=set()
    for candidate in candidates:
        if not isinstance(candidate.get('input_declaration'),dict):
            raise RuntimeError('comparison predates input-declaration snapshots; rebuild it from the saved inputs and results')
        source=project_path(candidate['input']);result_path=project_path(candidate['result'])
        if not source.is_file() or not result_path.is_file():
            raise RuntimeError('uncertainty comparison input or result is missing')
        source_data=read_toml(source)
        result=read_toml(result_path)
        if path_key(result.get('run',{}).get('config_path',''))!=path_key(source):
            raise RuntimeError('uncertainty comparison result does not belong to its recorded candidate input')
        if candidate.get('candidate_id')!=result.get('semantic_reference',{}).get('capabilities',{}).get('candidate_id',
                source_data.get('candidate',{}).get('id')):
            raise RuntimeError('uncertainty comparison candidate identity does not match the saved evaluation')
        source_task=_clean_task(source_data.get('semantic',{}).get('physical_task',{}))
        if (objective_metric(source_task)!=FUSION_Q and report.get('task_scope',{}).get('physical_task') is not None
                and source_task!=report['task_scope']['physical_task']):
            raise RuntimeError('uncertainty comparison task provenance differs from its saved candidate input')
        declared_model=source_data.get('model_id',source_data.get('semantic',{}).get('model_id','not_declared'))
        if candidate.get('model_id',declared_model)!=declared_model:
            raise RuntimeError('uncertainty comparison model identity differs from its saved candidate input')
        ref=result.get('semantic_reference',{})
        if ref.get('capabilities',{}).get('full_evaluation',{}).get('status')!='computed_for_declared_task':
            raise RuntimeError('uncertainty comparison contains an incomplete common evaluation')
        solver=result.get('solver',{})
        if solver.get('status')!='converged' or solver.get('completed_steps')!=solver.get('requested_steps'):
            raise RuntimeError('uncertainty comparison contains a failed or incomplete solve')
        if ref.get('model_applicability_status')!='within_executable_declared_domains':
            raise RuntimeError('uncertainty comparison contains a candidate without established model applicability')
        energy=ref.get('system_energy',{})
        if energy.get('status')!='computed' or ref.get('result_status') not in ('met','not_met','borderline'):
            raise RuntimeError('uncertainty comparison contains incomplete energy or physical classification evidence')
        constraints=ref.get('engineering_constraints',{}).get('constraints',{})
        required_constraints=required_constraint_names(source_data)
        missing_constraints=required_constraints-set(constraints)
        if missing_constraints or any(
                not all(isinstance(x.get(key),(int,float)) and math.isfinite(x[key])
                        for key in ('margin','threshold'))
                for name,x in constraints.items() if name in required_constraints):
            raise RuntimeError('uncertainty comparison lacks complete task-required engineering-constraint margins')
        saved_metric=candidate.get('inventory_adjusted_useful_net_J',candidate.get('metrics',{}).get('inventory_adjusted_useful_net_J'))
        actual_net=energy.get(METRIC)
        if saved_metric is not None and (not isinstance(actual_net,(int,float)) or not math.isclose(float(saved_metric),
                            float(actual_net),rel_tol=1e-12,abs_tol=1e-12)):
            raise RuntimeError('uncertainty comparison metric differs from the actual saved evaluation')
        live=inspect_candidate({'member_id':candidate.get('member_id',candidate.get('candidate_id')),
                                'input':str(source),'result':str(result_path)})
        snapshot_fields=('status','candidate_id','declared_model_id','model_id','input_declaration','input_snapshot_status','task','boundaries','parameters',
                         'required_constraint_ids','missing_required_constraint_ids','parameter_contracts',
                         'selected_model_contracts','process_contracts','solver',
                         'model_applicability_status','evaluation_status','result_status','energy_status',
                         'metrics','initial_inventory_components_J','initial_material_inventory','constraints','stability','cycle_status',
                         'objective_metric','fusion_q','fusion_task_scope','fusion_resource_scope',
                         'constraint_measurements')
        for key in snapshot_fields:
            if key=='fusion_task_scope' and live.get('objective_metric')==FUSION_Q and (
                    candidate.get(key) or {}).get('schema')!=FUSION_SCOPE_VERSION:
                candidate[key]=live.get(key)
                continue
            if key in candidate and candidate[key]!=live.get(key):
                raise RuntimeError('uncertainty comparison no longer matches the live candidate input or saved evaluation')
            # Older v1 reports store only candidate identity and objective
            # summaries. Reconstruct omitted snapshot fields from the bound
            # production input/result pair so root validation remains useful.
            candidate.setdefault(key,live.get(key))
        for key,live_value in (('result_status',live.get('result_status')),
                               ('inventory_adjusted_useful_net_J',live.get('metrics',{}).get('inventory_adjusted_useful_net_J'))):
            if key in candidate and candidate[key]!=live_value:
                raise RuntimeError('uncertainty comparison summary differs from the actual saved evaluation')
        candidate.setdefault('result_status',live.get('result_status'))
        candidate.setdefault('inventory_adjusted_useful_net_J',
                             live.get('metrics',{}).get('inventory_adjusted_useful_net_J'))
        seen.add(path_key(result_path))
    if len(seen)!=len(candidates):
        raise RuntimeError('uncertainty comparison candidates do not identify distinct saved evaluations')
    task_report=next((row for row in report.get('tasks',[])
                      if row.get('task_group')==comparison.get('task_group')), {})
    unknowns=report.get('unknowns',task_report.get('unknown_error_sources',[]))
    if not isinstance(unknowns,list):
        unknowns=[]
    live_comparison=compare_candidates([
        {'member_id':row.get('member_id',row.get('candidate_id')),
         'candidate_id':row.get('candidate_id'),'input':row['input'],'result':row['result'],
         **({'scenarios':row['scenario_records']} if 'scenario_records' in row else {}),
         **({'model_variants':row['model_variant_records']} if 'model_variant_records' in row else {}),
         **({'numerical_refinement':row['numerical_refinement_record']} if 'numerical_refinement_record' in row else {}),
         **({'model_error_samples':row['model_error_records']} if 'model_error_records' in row else {})}
        for row in candidates],
        relative_resolution=float(comparison.get('relative_comparison_resolution',1e-3)),
        task_group=comparison.get('task_group'),additional_unknowns=unknowns)
    for saved, live in zip(candidates, live_comparison['candidates']):
        if 'scenario_evidence' in saved and saved['scenario_evidence'] != live.get('scenario_evidence'):
            raise RuntimeError('uncertainty comparison scenario evidence no longer matches its saved inputs and results')
        if 'model_variant_evidence' in saved and saved['model_variant_evidence'] != live.get('model_variant_evidence'):
            raise RuntimeError('uncertainty comparison model variant evidence no longer matches its saved inputs and results')
        if 'model_error_evidence' in saved and saved['model_error_evidence'] != live.get('model_error_evidence'):
            raise RuntimeError('model error evidence no longer matches its saved inputs and results')
        for key in ('fusion_numerical_evidence','fusion_threshold_evidence'):
            if key in saved and saved[key]!=live.get(key):
                raise RuntimeError('fusion comparison evidence no longer matches the actual saved evaluations')
    if comparison.get('metric',METRIC)!=live_comparison['metric']:
        raise RuntimeError('uncertainty comparison objective differs from the actual saved tasks')
    for key in ('status','nominal_preference','ranked_order','candidate_count','eligible_count'):
        if key in comparison and comparison.get(key)!=live_comparison.get(key):
            raise RuntimeError('uncertainty comparison decision no longer matches the live candidate set')
    if comparison.get('pairwise_comparisons') is not None:
        expected={(x.get('left'),x.get('right')):x.get('status')
                  for x in live_comparison.get('pairwise_comparisons',[])}
        actual={(x.get('left'),x.get('right')):x.get('status')
                for x in comparison.get('pairwise_comparisons',[])}
        if actual!=expected:
            raise RuntimeError('uncertainty comparison pairwise decisions differ from the actual saved evaluations')
    if comparison.get('status')!=live_comparison.get('status'):
        raise RuntimeError('uncertainty comparison status differs from the actual saved evaluations')
    comparison['report_path']=str(report_path)
    return report


def validate_comparison_roots(report, roots):
    if len(roots)<2:
        raise RuntimeError('a shared credible comparison requires at least two task roots')
    wanted={path_key(x['result_path']) for x in roots}
    candidates=report['candidate_comparison']['candidates']
    by_result={path_key(x['result']):x for x in candidates}
    if wanted!=set(by_result) or len(candidates)!=len(roots):
        raise RuntimeError('uncertainty report candidates do not match the current complete task roots')
    comparison=report['candidate_comparison']
    if comparison.get('status') in ('not_comparable','insufficient_candidates') or any(
            row.get('status')=='not_comparable' for row in comparison.get('pairwise_comparisons',[])):
        raise RuntimeError('candidates with different task, boundary, resource, solver, or constraint contracts cannot share a search group')

    reference=None
    root_inventory_total=float('nan')
    for root in roots:
        candidate=by_result[path_key(root['result_path'])]
        if path_key(candidate.get('input',''))!=path_key(root['input']):
            raise RuntimeError('uncertainty report root input path differs from the search root')
        if candidate.get('status')!='complete':
            raise RuntimeError('every admitted comparison root needs a complete applicable evaluation')
        actual=read_toml(root['result_path'])
        actual_candidate_id=actual.get('semantic_reference',{}).get('capabilities',{}).get('candidate_id',
            read_toml(root['input']).get('candidate',{}).get('id'))
        if str(candidate.get('candidate_id'))!=str(actual_candidate_id):
            raise RuntimeError('uncertainty report root candidate identity differs from the saved evaluation')
        inventories=candidate.get('initial_inventory_components_J',{})
        feedback_inventory=root['feedback'].get('initial_energy_J',{})
        if not isinstance(inventories,dict) or not inventories or set(inventories)!=set(feedback_inventory) or any(
                not math.isclose(float(inventories[k]),float(feedback_inventory[k]),rel_tol=1e-12,abs_tol=1e-12)
                for k in inventories):
            raise RuntimeError('uncertainty report root resource inventory differs from current search feedback')
        total=sum(float(v) for v in inventories.values())
        if reference is None:
            reference=candidate
            root_inventory_total=total
            continue
        if not _same_task_scope(candidate,reference):
            raise RuntimeError('candidate roots do not share a physically comparable task and external boundary')
        if candidate.get('solver')!=reference.get('solver'):
            raise RuntimeError('candidate roots do not share a solve window and numerical acceptance contract')
        if constraint_matches(candidate,reference) is None:
            raise RuntimeError('candidate roots do not share required engineering-constraint measurements')
        ref_inventory=reference.get('initial_inventory_components_J',{})
        if candidate['objective_metric']==FUSION_Q:
            if not _same_comparison_resources(candidate,reference):
                raise RuntimeError('candidate roots have different or ambiguous physical resource inventories')
        elif set(inventories)!=set(ref_inventory) or any(
                not math.isclose(float(inventories[k]),float(ref_inventory[k]),rel_tol=1e-3,abs_tol=1e-9)
                for k in inventories):
            raise RuntimeError('candidate roots have different initial resource channels or inventories')
    expected=float(report.get('task_scope',{}).get('initial_inventory_J',float('nan')))
    if not math.isfinite(expected) or not math.isclose(root_inventory_total,expected,rel_tol=1e-3,abs_tol=1e-9):
        raise RuntimeError('uncertainty report task scope differs from the actual root resource inventory')


def credible_comparison_for_members(state,members):
    member_paths={path_key(x['result_path']):x for x in members}
    for entry in state.get('credible_comparisons',[]):
        report=load_credible_comparison(entry['report_path'])
        candidates=report['candidate_comparison']['candidates']
        keys={path_key(x['result']) for x in candidates}
        if keys==set(member_paths):
            comparison=report['candidate_comparison']
            matched={path_key(x['result']):member_paths[path_key(x['result'])] for x in candidates}
            preferred_member=next((matched[path_key(x['result'])] for x in candidates
                if x.get('member_id')==comparison.get('nominal_preference_member_id')),None)
            if preferred_member is None:
                preferred_member=next((matched[path_key(x['result'])] for x in candidates
                    if x.get('candidate_id')==comparison.get('nominal_preference')),None)
            return {"report_path":str(project_path(entry['report_path'])),
                    "task_group":comparison['task_group'],"status":comparison['status'],
                    "nominal_preference":comparison.get('nominal_preference'),
                    "preferred_member_id":None if preferred_member is None else preferred_member['id'],
                    "total_initial_inventory_J":report.get('task_scope',{}).get('initial_inventory_J'),
                    "reason":comparison.get('reason',''),
                    "metric":comparison.get('metric',''),
                    "relative_difference":comparison.get('relative_difference'),
                    "relative_comparison_resolution":comparison.get('relative_comparison_resolution'),
                    "candidate_result_paths":sorted(str(project_path(x['result'])) for x in candidates)}
    return None


@lru_cache(maxsize=64)
def read_evidence_toml(path, modified_ns, size):
    return read_toml(path)


def evidence_toml(path):
    path = Path(path)
    stat = path.stat()
    return read_evidence_toml(path, stat.st_mtime_ns, stat.st_size)


def file_stamp(path):
    stat = Path(path).stat()
    return stat.st_mtime_ns, stat.st_size


def model_library_stamp(library):
    if not library:
        return ()
    return tuple((str(path), file_stamp(path)) for path in sorted(Path(library).rglob('*.toml')))


@lru_cache(maxsize=8192)
def saved_model_error_plan(source, stamp):
    return model_error_sample_plan(evidence_toml(source).get('semantic', {}))


@lru_cache(maxsize=8192)
def saved_model_error_context(source, result, library, source_stamp, result_stamp, library_stamp):
    return model_error_context(evidence_toml(source), evidence_toml(result), library)


def model_error_context(model, nominal, library):
    """Invalidate only evidence with changed inputs, solve settings or model dependencies."""
    sem = model.get('semantic', {})
    categories = {row.get('required_closure_category') or row.get('category')
                  for section in ('closures', 'processes', 'computed_processes', 'conserved_processes')
                  for row in sem.get(section, [])}
    categories.discard(None)
    operators = nominal.get('candidate_graph', {}).get('hypergraph', {}).get('operators', {})
    selected = {key: op for key, op in operators.items()
                if op.get('metadata', {}).get('semantic_closure_id')}
    selected_ids = {op['metadata']['semantic_closure_id'] for op in selected.values()}
    cards = {}
    if library:
        for path in sorted(Path(library).rglob('*.toml')):
            if path.name.endswith('.proof.toml') or not (path.name == 'model.toml' or
                    path.name.endswith(('.expression.toml', '.corrected_fv.toml'))):
                continue
            try:
                card = evidence_toml(path)
            except (OSError, ValueError):
                continue
            channels = card.get('process_channels', [])
            if isinstance(channels, dict):
                channels = list(channels.values())
            channel_categories = {x.get('category') for x in channels if isinstance(x, dict)}
            if (card.get('category') in categories or channel_categories & categories or
                card.get('model_key') in selected_ids or
                any(ident.startswith(str(card['model_key'])+'_') for ident in selected_ids if card.get('model_key'))):
                cards[path.relative_to(library).as_posix()] = card
    solver = nominal['solver']
    settings = {key: solver[key] for key in ('dt_s', 'requested_steps', 'acceptance_tolerance',
                 'trajectory_numerical_tolerance', 'trajectory_initial_time_s')}
    digest = hashlib.sha256(json.dumps([model, settings, selected, cards], sort_keys=True,
                                       default=str).encode()).hexdigest()
    return digest, settings


def refresh_model_error_work(state):
    """Find per-candidate work and revalidate compatible preexisting observations."""
    global _FEEDBACK_SECONDS
    started = time.monotonic()
    try:
        work = state.setdefault('model_error_work', {})
        active = state['active_model_error_work'] = {}
        reports = None
        library = state.get('model_library_dir')
        library_stamp = model_library_stamp(library)

        def importable_records():
            report_candidates = {}
            paths = [entry['report_path'] for entry in state.get('credible_comparisons', [])]
            paths += state['config'].get('model_error_evidence_reports', [])
            for path in dict.fromkeys(paths):
                try:
                    report = load_credible_comparison(path)['candidate_comparison']
                except (RuntimeError, ValueError, TypeError, KeyError, OSError) as exc:
                    state.setdefault('model_error_reuse_exclusions', {})[str(path)] = str(exc)
                    continue
                for candidate in report.get('candidates', []):
                    if candidate.get('model_error_records'):
                        report_candidates[path_key(candidate['result'])] = candidate
            return report_candidates

        for member in state['population']:
            key = path_key(member['result_path'])
            if member['feedback'].get('result') == 'diagnostic_only':
                active[key] = {'status':'diagnostic_only', 'reason':'outside the full-task model-error comparison'}
                continue
            try:
                source, result = member['input'], member['result_path']
                source_stamp = file_stamp(source)
                samples, basis = saved_model_error_plan(source, source_stamp)
                if not samples and basis.startswith('no bounded'):
                    active[key] = {'status':'not_declared', 'reason':basis}
                    continue
                context, settings = saved_model_error_context(
                    source, result, library, source_stamp, file_stamp(result), library_stamp)
            except (KeyError, TypeError, ValueError, OSError) as exc:
                active[key] = {'status':'unavailable', 'reason':str(exc)}
                continue
            if not samples:
                active[key] = {'status':'unavailable', 'reason':basis}
                continue
            identity = f"{member['id']}-{context}"
            if identity not in work:
                work[identity] = {'member_id':member['id'], 'nominal_result':key,
                                  'input':member['input'], 'result':member['result_path'],
                                  'cases':[{'factor_samples':sample, 'status':'queued', 'attempts':[]} for sample in samples],
                                  'basis':basis, 'solve_settings':settings,
                                  'supersedes':[x for x, previous in work.items()
                                                if previous['nominal_result'] == key]}
            item = work[identity]
            unstarted = [case for case in item['cases'] if case['status'] == 'queued' and not case['attempts']]
            if unstarted:
                if reports is None:
                    reports = importable_records()
                imported = reports.get(key)
                nominal_case = {'member_id':member['id'], 'input':member['input'], 'result':member['result_path']}
                model = evidence_toml(member['input'])
                pre_sampled = any('sample' in row.get('model_error', {})
                                  for section in ('closures','computed_processes','conserved_processes')
                                  for row in model.get('semantic', {}).get(section, []))
                reusable = [nominal_case] if pre_sampled else []
                if imported and not item.get('supersedes'):
                    reusable += imported['model_error_records']
                if reusable:
                    actual = inspect_candidate(nominal_case)
                    validated = _model_error_evidence(actual, reusable)['cases']
                    for case in unstarted:
                        for record, evidence in zip(reusable, validated, strict=True):
                            if evidence['status'] == 'valid' and evidence['factor_samples'] == case['factor_samples']:
                                case.update(status='reused', record=record)
                                break
            active[key] = {'status':'planned', 'work':identity}
    finally:
        _FEEDBACK_SECONDS += time.monotonic() - started


def reconcile_model_error_work(state, run_dir):
    """Recover sample outputs after the existing worker owner has settled."""
    ledger = run_dir / 'dispatch_register.md'
    outcomes = {}
    if ledger.is_file():
        for line in ledger.read_text(encoding='utf8').splitlines():
            if line.startswith('| model_error '):
                _, label, outcome, _, _ = line.split('|')
                outcomes[label.strip().removeprefix('model_error ')] = outcome.strip()
    for work in state.get('model_error_work', {}).values():
        for case in work['cases']:
            if case['status'] != 'running':
                continue
            record = case['attempts'][-1]
            output = Path(record['result'])
            outcome = outcomes.get(record['dispatch_id'])
            if outcome is not None:
                record['execution_status'] = outcome
            if output.is_file():
                nominal = inspect_candidate({'member_id':work['member_id'], 'input':work['input'],
                                             'result':work['result']})
                evidence = _model_error_evidence(nominal, [record])['cases'][0]
                case.update(status='computed' if evidence['status']=='valid' else 'failed',
                            record=record, reason=evidence['reason'])
            elif (outcome not in (None, 'reconciled') or
                  (output.parent / 'solver_status.toml').is_file()):
                failure, details = evaluation_failure(output.parent)
                case.update(status='failed', record=record, reason={'outcome':outcome,
                            'status':failure, 'details':details})
            else:
                # No completed trajectory or terminal failure survived. A new
                # attempt gets its own paths and charge. Retain the old files.
                record['execution_status'] = 'interrupted_without_result'
                case['status'] = 'queued'
                state.pop('model_error_turn', None)


def advance_model_error_work(state, checkpoint, run_dir, *, generation_available=True):
    refresh_model_error_work(state)
    turn = state.setdefault('model_error_turn', {})
    if turn.get('after_proposal_count') != len(state['records']):
        turn.update(after_proposal_count=len(state['records']), dispatched=0)
    if remaining(state) <= 0:
        state['model_error_dispatch_deferred'] = 'shared compute budget or run window exhausted'
        return False
    state.pop('model_error_dispatch_deferred', None)
    if generation_available and turn['dispatched'] >= 2:
        return False
    for entry in state['active_model_error_work'].values():
        if entry['status'] != 'planned':
            continue
        identity = entry['work']
        work = state['model_error_work'][identity]
        for index, case in enumerate(work['cases'], 1):
            if case['status'] != 'queued':
                continue
            ident = f"{identity[:identity.rindex('-')]}-{identity.rsplit('-',1)[1][:16]}-{index}-{len(case['attempts'])+1}"
            src = run_dir / (ident + '.sample.toml')
            out = run_dir / (ident + '-sample')
            log = run_dir / (ident + '.sample.log')
            record = {'member_id':f'model-error-{index:04d}', 'dispatch_id':ident,
                      'input':str(src), 'result':str(out/'result.toml'), 'log':str(log),
                      'factor_samples':case['factor_samples']}
            case['attempts'].append(record)
            case['status'] = 'running'
            turn['dispatched'] += 1
            save(checkpoint, state)
            try:
                write_model_error_sample(read_toml(work['input']), case['factor_samples'], src)
            except (OSError, ValueError, TypeError, ImportError) as exc:
                case.update(status='failed', reason=str(exc), record=record)
                save(checkpoint, state)
                return True
            if remaining(state) <= 0:
                record['execution_status'] = 'deferred_before_dispatch'
                case['status'] = 'queued'
                state['model_error_dispatch_deferred'] = 'shared compute budget or run window exhausted'
                save(checkpoint, state)
                return False
            settings = work['solve_settings']
            initial_time=['--time',str(settings['trajectory_initial_time_s'])] if settings['trajectory_initial_time_s'] else []
            execute(state, checkpoint, run_dir, 'model_error', ident,
                    JULIA + ['scripts/run.jl', '--semantic-input', str(src), '--run-dir', str(out),
                             '--solve', 'implicit', '--dt', str(settings['dt_s']),
                             '--steps', str(settings['requested_steps']),
                             '--tol', str(settings['acceptance_tolerance']),
                             '--trajectory-tol', str(settings['trajectory_numerical_tolerance'])]+initial_time,
                    out, log)
            reconcile_model_error_work(state, run_dir)
            save(checkpoint, state)
            return True
    return False


def refresh_fusion_refinement_work(state):
    work=state.setdefault('fusion_refinement_work',{})
    active=state['active_fusion_refinements']={}
    supplied=None
    library = state.get('model_library_dir')
    library_stamp = model_library_stamp(library)
    for member in state['population']:
        if member.get('replica_of') or member['feedback'].get('fusion_q_status')!='computed':
            continue
        key=path_key(member['result_path'])
        try:
            source, result = member['input'], member['result_path']
            context,settings = saved_model_error_context(
                source, result, library, file_stamp(source), file_stamp(result), library_stamp)
        except (OSError,ValueError,TypeError,KeyError):
            continue
        identity=f"{member['id']}-{context}"
        active[key]=identity
        if identity not in work:
            work[identity]={'status':'queued','attempts':[],'member_id':member['id'],
                            'input':member['input'],'nominal_result':member['result_path'],'settings':settings}
        item=work[identity]
        if item['status']!='queued' or item['attempts']:
            continue
        if supplied is None:
            supplied={}
            paths=[entry['report_path'] for entry in state.get('credible_comparisons',[])]
            paths+=state['config'].get('model_error_evidence_reports',[])
            for path in dict.fromkeys(paths):
                try:
                    report=load_credible_comparison(path)['candidate_comparison']
                except (RuntimeError,ValueError,TypeError,KeyError,OSError):
                    continue
                for row in report['candidates']:
                    if row.get('fusion_numerical_evidence',{}).get('status')=='computed':
                        supplied[path_key(row['result'])]=row['numerical_refinement_record']
        if key in supplied:
            item.update(status='reused',record=supplied[key])


def reconcile_fusion_refinements(state, run_dir):
    ledger=run_dir/'dispatch_register.md'
    outcomes={}
    if ledger.is_file():
        for line in ledger.read_text(encoding='utf8').splitlines():
            if line.startswith('| fusion_refinement '):
                _,label,outcome,_,_=line.split('|')
                outcomes[label.strip().removeprefix('fusion_refinement ')]=outcome.strip()
    for item in state.get('fusion_refinement_work',{}).values():
        if item['status']!='running':
            continue
        record=item['attempts'][-1]
        output=Path(record['result'])
        nominal={'input':item['input'],'result':item['nominal_result'],'member_id':item['member_id']}
        if output.is_file():
            evidence=_fusion_refinement(inspect_candidate(nominal),record)
            item.update(status='computed' if evidence['status']=='computed' else 'failed',
                        record=record,evidence=evidence)
        elif (outcomes.get(record['dispatch_id']) not in (None,'reconciled') or
              (output.parent/'solver_status.toml').is_file()):
            item.update(status='failed',record=record,reason=evaluation_failure(output.parent))
        else:
            record['execution_status']='interrupted_without_result'
            item['status']='queued'


def advance_fusion_refinement_work(state, checkpoint, run_dir):
    global _FEEDBACK_SECONDS
    started=time.monotonic()
    refresh_fusion_refinement_work(state)
    _FEEDBACK_SECONDS+=time.monotonic()-started
    if remaining(state)<=0:
        return False
    for identity in state['active_fusion_refinements'].values():
        item=state['fusion_refinement_work'][identity]
        if item['status']!='queued':
            continue
        settings=item['settings']
        initial_time=['--time',str(settings['trajectory_initial_time_s'])] if settings['trajectory_initial_time_s'] else []
        ident=f"{item['member_id']}-{identity.rsplit('-',1)[1][:16]}-{len(item['attempts'])+1}"
        output=run_dir/(ident+'-refinement')
        record={'input':item['input'],'result':str(output/'result.toml'),'dispatch_id':ident}
        item['attempts'].append(record)
        item['status']='running'
        save(checkpoint,state)
        execute(state,checkpoint,run_dir,'fusion_refinement',ident,
                JULIA+['scripts/run.jl','--semantic-input',item['input'],'--run-dir',str(output),
                       '--solve','implicit','--dt',str(settings['dt_s']/2),'--steps',str(settings['requested_steps']*2),
                       '--tol',str(settings['acceptance_tolerance']),
                       '--trajectory-tol',str(settings['trajectory_numerical_tolerance'])]+initial_time,
                output,run_dir/(ident+'.refinement.log'))
        reconcile_fusion_refinements(state,run_dir)
        save(checkpoint,state)
        return True
    return False


def dynamic_comparison_for_members(state, group, members):
    """Recompute the same comparison over current evaluated members and later records."""
    if diagnostic_objective(state, group):
        return None
    records=[]
    by_result={}
    for member in members:
        if member.get('group')!=group or member.get('replica_of'):
            continue
        path=path_key(member['result_path'])
        by_result[path]={'member_id':member['id'],'input':member['input'],'result':member['result_path']}
    # The live population is the group membership authority. In particular
    # the originating proposal of a new task retains its original group for
    # lineage; its result must only enter comparisons through the new root.
    records=list(by_result.values())
    if len(records)<2:
        return None
    resolution=float(state.get('config', {}).get('relative_comparison_resolution', 1e-3))
    unknowns=[]
    for entry in reversed(state.get('credible_comparisons',[])):
        if entry.get('group')==group:
            report=load_credible_comparison(entry['report_path'])
            resolution=float(report['candidate_comparison'].get('relative_comparison_resolution',resolution))
            report_group=report['candidate_comparison'].get('task_group')
            unknowns=[u for task in report.get('tasks',[]) if task.get('task_group')==report_group
                      for u in task.get('unknown_error_sources',[])]
            for candidate in report['candidate_comparison'].get('candidates',[]):
                key=path_key(candidate['result'])
                if key in by_result and 'numerical_refinement_record' in candidate:
                    by_result[key]['numerical_refinement']=candidate['numerical_refinement_record']
                if key in by_result and 'scenario_records' in candidate:
                    by_result[key]['scenarios']=candidate['scenario_records']
                if key in by_result and 'model_variant_records' in candidate:
                    by_result[key]['model_variants']=candidate['model_variant_records']
                if key in by_result and 'model_error_records' in candidate:
                    by_result[key]['model_error_samples']=candidate['model_error_records']
            records=list(by_result.values())
            if any('scenarios' in candidate for candidate in records) and any('scenarios' not in candidate for candidate in records):
                unknowns.append('current population contains candidates without propagated parameter scenarios')
            if any('model_variants' in candidate for candidate in records) and any('model_variants' not in candidate for candidate in records):
                unknowns.append('current population contains candidates without propagated model substitutions')
            break
    for key, candidate in by_result.items():
        refinement=state.get('active_fusion_refinements',{}).get(key)
        if refinement:
            item=state['fusion_refinement_work'][refinement]
            if item['status'] in ('computed','reused'):
                candidate['numerical_refinement']=item['record']
        active = state.get('active_model_error_work', {}).get(key)
        if not active or active['status'] == 'not_declared':
            continue
        if active['status'] == 'unavailable':
            candidate['model_error_samples'] = []
            unknowns.append(active['reason'])
            continue
        cases = state['model_error_work'][active['work']]['cases']
        # Until this plan settles, the comparator must retain missing evidence.
        candidate['model_error_samples'] = ([case['record'] for case in cases if 'record' in case]
                                           if all(case['status'] not in ('queued','running') for case in cases) else [])
    result=compare_candidates(records,relative_resolution=resolution,task_group=group,
                              additional_unknowns=unknowns)
    nominal_preferred=result.get('nominal_preference_member_id')
    ranked=result.get('ranked_order') or []
    preferred=result.get('verified_preferred_member_id') or (ranked[0] if ranked else None)
    return {"task_group":group,"status":result['status'],
            "preference_status":result.get('preference_status',result['status']),
            "nominal_preference":result.get('nominal_preference'),
            "nominal_preference_member_id":nominal_preferred,
            "preferred_member_id":preferred,
            "reason":result.get('reason',''),"metric":result.get('metric',''),
            "relative_comparison_resolution":result.get('relative_comparison_resolution'),
            "candidate_result_paths":sorted(str(project_path(x['result'])) for x in result.get('candidates',[]) if x.get('result')),
            "candidate_comparison":result}


def sampled_exploration_parent(comparison, population, branch_counts, branch):
    """Use observed sensitivity to decide what to explore when ranking is unavailable."""
    if comparison.get('status') not in ('evidence_insufficient', 'overlap_within_declared_resolution'):
        return None
    fewest = min(branch_counts[branch(member)] for member in population)
    peers = [member for member in population if branch_counts[branch(member)] == fewest]
    if len(peers) < 2:
        return None
    candidates = {row['member_id']: row for row in comparison.get('candidates', [])}
    ranges = {}
    for member in peers:
        evidence = candidates.get(member['id'], {}).get('model_error_evidence', {})
        interval = evidence.get(metric_range_key(comparison.get('metric', METRIC), 'sampled'))
        if evidence.get('status') == 'computed_for_listed_samples' and interval:
            ranges[member['id']] = interval
    if len(ranges) < 2:
        return None
    peers = [member for member in peers if member['id'] in ranges]
    spreads = {ident: high-low for ident, (low, high) in ranges.items()}
    scale = max(abs(value) for interval in ranges.values() for value in interval)
    resolution = comparison.get('relative_comparison_resolution', 1e-3) * scale
    if max(spreads.values()) - min(spreads.values()) <= resolution:
        return None
    chosen = min(peers, key=lambda m: (-spreads[m['id']], m['visits'], -m['depth']))
    fusion = comparison.get('metric') == FUSION_Q
    return chosen, {'sampled_Q_intervals' if fusion else 'sampled_net_intervals_J': ranges,
                    'spread_resolution' if fusion else 'spread_resolution_J': resolution,
                    'scope':'prioritize investigating a measured sensitivity among equally explored branches'}


def comparison_after_task_change(parent, child_input, child_result, child_id):
    """Record R7's actual response to a changed task without applying its ranking."""
    try:
        report=compare_candidates([
            {'member_id':parent['id'],'input':parent['input'],'result':parent['result_path']},
            {'member_id':child_id,'input':str(child_input),'result':str(child_result)}],
            task_group='changed-task-inspection')
        return {k:report.get(k) for k in ('status','reason','metric','pairwise_comparisons','candidates')}
    except (OSError, ValueError, TypeError, KeyError, ArithmeticError, RuntimeError) as exc:
        return {'status':'comparison_unavailable','reason':str(exc)}


def comparable_task_inventory(state,group,a,b):
    if comparable_inventory(a,b):
        return True
    roots=[x for x in state['population'] if x.get('group')==group and x['depth']==0]
    comparison=credible_comparison_for_members(state,roots) if len(roots)>=2 else None
    if comparison is None:
        return False
    try:
        expected=float(comparison['total_initial_inventory_J'])
        total_a=sum(float(v) for v in a.values())
        total_b=sum(float(v) for v in b.values())
    except (TypeError,ValueError,KeyError):
        return False
    return all(math.isfinite(x) for x in (expected,total_a,total_b)) and \
        math.isclose(total_a,total_b,rel_tol=1e-3,abs_tol=1e-9) and \
        math.isclose(total_a,expected,rel_tol=1e-3,abs_tol=1e-9)


def record_fusion_scope_change(row, root, child):
    if (root.get('objective_metric') == FUSION_Q or child.get('objective_metric') == FUSION_Q) and (
            root.get('fusion_task_scope') != child.get('fusion_task_scope')
            or root.get('fusion_resource_scope') != child.get('fusion_resource_scope')):
        row['fusion_task_scope_changed'] = True


def comparable_member_inventory(state,group,a,b):
    if a.get('objective_metric')==b.get('objective_metric')==FUSION_Q:
        return a.get('fusion_resource_scope')==b.get('fusion_resource_scope')
    return comparable_task_inventory(state,group,a['initial_energy_J'],b['initial_energy_J'])


def _evaluation_failure_impl(out):
    suffix='-evaluation'
    if out.name.endswith(suffix):
        log=out.parent/(out.name[:-len(suffix)]+'.evaluation.log')
        if log.exists():
            text=log.read_text(encoding='utf8',errors='replace')
            if 'Unable to load dependent library' in text and 'libjulia-codegen' in text:
                return 'runtime_startup_failure', {'reason':'Julia runtime dependent library could not be loaded before the candidate solve',
                                                   'log':str(log)}
    status = out / 'solver_status.toml'
    if status.exists():
        solver = read_toml(status).get('solver', {})
        if solver.get('status')=='out_of_domain':
            return 'model_domain_exit', {'reason':solver.get('failure','declared domain exited'),
                                         'completed_steps':solver.get('completed_steps',0)}
        if solver.get('failure_kind') == 'numerical_failure' and solver.get('status') not in ('invalid', 'out_of_domain'):
            return 'numerical_failure', {'reason': solver.get('failure', ''),
                                         'completed_steps': solver.get('completed_steps', 0)}
    result=out/'result.toml'
    if result.exists():
        try:
            data=read_toml(result)
            if data.get('solver',{}).get('status')=='converged':
                native = data.get('native_spatial_account')
                if native:
                    full = native.get('capabilities', {}).get('full_evaluation', {})
                    energy = native.get('system_energy', {})
                    return 'incomplete_evaluation', {'reason':'native window converged but the required objective evidence was unavailable',
                        'gaps':full.get('gaps', []), 'account_status':energy.get('status'),
                        'account_issues':energy.get('issues', []), 'native_issues':native.get('issues', [])}
                source=Path(data.get('run',{}).get('config_path',''))
                variation=assess_thermal_variation(read_toml(source),data)
                if variation.get('status')=='not_met':
                    return 'model_domain_exit', {'reason':'actual sampled thermal variation violates a declared model condition',
                                                 'thermal_variation':variation}
                if variation.get('status') not in ('met','not_applicable'):
                    return 'applicability_unknown', {'reason':'sampled thermal variation could not be established'}
                ref=data.get('semantic_reference',{})
                gaps=ref.get('capabilities',{}).get('full_evaluation',{}).get('gaps',[])
                return 'incomplete_evaluation', {'reason':'required common evaluation evidence is incomplete',
                                                 'gaps':gaps}
        except (OSError,KeyError,TypeError,ValueError,ArithmeticError,RuntimeError) as exc:
            return 'applicability_unknown', {'reason':f'cannot verify the actual sampled model condition: {exc}'}
    # Missing evidence remains unclassified and cannot receive a score.
    return 'incomplete_evaluation', {'reason': 'complete evaluation and classified solver failure unavailable'}


def evaluation_failure(out):
    global _FEEDBACK_SECONDS
    started=time.monotonic()
    try:
        return _evaluation_failure_impl(out)
    finally:
        _FEEDBACK_SECONDS+=time.monotonic()-started


def alive(pid, started, expected_name='julia.exe'):
    try:
        p = psutil.Process(pid)
        # Windows may expose only "julia" as the command line. PID and
        # creation time together distinguish this worker from PID reuse.
        names={expected_name.lower(), expected_name.lower().removesuffix('.exe')}
        if p.name().lower() not in names or abs(p.create_time()-started) > 2.0:
            raise RuntimeError('pending worker PID has been reused or differs from the recorded launch')
        return p.is_running()
    except (psutil.NoSuchProcess, psutil.ZombieProcess):
        return False
    except psutil.AccessDenied as exc:
        raise RuntimeError('cannot establish pending worker status') from exc


def find_worker(token, started, owner_pid):
    matches = []
    ambiguous = []
    for p in psutil.process_iter(['pid', 'name', 'cmdline', 'create_time']):
        try:
            if (p.info['name'] or '').lower() not in ('julia.exe', 'julia'):
                continue
            if p.info['cmdline'] is None or p.info['create_time'] is None:
                raise RuntimeError('cannot inspect a Julia process during pending reconciliation')
            if abs(p.info['create_time'] - started) <= 2:
                if token in ' '.join(p.info['cmdline'] or []) or p.ppid() == owner_pid:
                    matches.append(p.pid)
                elif len(p.info['cmdline'] or []) <= 1:
                    ambiguous.append(p.pid)
        except psutil.NoSuchProcess:
            continue
        except psutil.AccessDenied as exc:
            raise RuntimeError('cannot inspect a process during pending reconciliation') from exc
    if not matches and ambiguous:
        raise RuntimeError('cannot disambiguate a Julia process launched in the pending task window')
    return matches


def remaining(state):
    limits = []
    task_limit = state.get('task_limit_s')
    numeric_limit = state.get('numeric_limit_s')
    wall_deadline = state.get('wall_deadline_unix')
    if task_limit is not None:
        limits.append(float(task_limit))
    if numeric_limit is not None:
        limits.append(float(numeric_limit) - float(state['numeric_s']))
    if wall_deadline is not None:
        limits.append(float(wall_deadline) - time.time())
    return min(limits) if limits else math.inf


def charge(state, run_dir, task, elapsed, outcome):
    elapsed = max(0., elapsed)
    register = run_dir / 'dispatch_register.md'
    prefix = f"| {task['kind']} {task['id']} |"
    if register.exists():
        prior = [line for line in register.read_text(encoding='utf8').splitlines() if line.startswith(prefix)]
        if len(prior) > 1:
            raise RuntimeError('duplicate task charge in dispatch register')
        if prior:
            elapsed = float(prior[0].split('|')[-2].strip())
            compute_policy.record_charge(state, task, elapsed)
            state['numeric_s'] += elapsed
            return
    compute_policy.record_charge(state, task, elapsed)
    state['numeric_s'] += elapsed
    with register.open('a', encoding='utf8') as f:
        f.write(f"| {task['kind']} {task['id']} | {outcome} | {elapsed:.3f} |\n")


def settle_pending(state, checkpoint, run_dir):
    task = state.get('pending')
    if not task:
        return None
    token = task['token']
    saved_pid = task.get('pid')
    pids = [saved_pid] if saved_pid and psutil.pid_exists(saved_pid) else []
    if not saved_pid and task['kind'] in ('auxiliary', 'reference', 'model_stage', 'model_validate', 'model_publish'):
        raise RuntimeError(f"{task['kind']} task interrupted before worker PID was recorded; preserve for inspection")
    if not saved_pid:
        pids = find_worker(token, task['started'], task.get('owner_pid', -1))
    if len(pids) > 1:
        raise RuntimeError('multiple matching workers: preserve pending task for inspection')
    pid = pids[0] if pids else task.get('pid')
    while pid and alive(pid, task.get('process_created', task['started']),task.get('process_name','julia.exe')):
        deadlines = []
        if task.get('limit_s') is not None:
            deadlines.append(task['started'] + task['limit_s'])
        if state.get('wall_deadline_unix') is not None:
            deadlines.append(state['wall_deadline_unix'])
        deadline = min(deadlines) if deadlines else None
        if deadline is not None and time.time() >= deadline:
            proc = psutil.Process(pid)
            for child in proc.children(recursive=True):
                child.kill()
            proc.kill()
            task['timed_out'] = True
            break
        time.sleep(1. if deadline is None else min(1., max(0.05, deadline-time.time())))
    # On recovery, charge through observation time rather than inventing an
    # earlier process exit time. This is conservative, not an actual duration.
    elapsed = time.time() - task['started']
    charge(state, run_dir, task, elapsed, 'timeout' if task.get('timed_out') else 'reconciled')
    state['pending'] = None
    save(checkpoint, state)
    return task


def exclusive_mechanism_effect_sets(config):
    if 'exclusive_mechanism_effect_sets' not in config:
        return os.environ.get('FUSIONCONCEPT_EXCLUSIVE_MECHANISM_EFFECT_SETS')
    groups = config['exclusive_mechanism_effect_sets']
    if not isinstance(groups, list):
        raise ValueError('exclusive_mechanism_effect_sets must be an array of effect-role arrays')
    encoded = set()
    for group in groups:
        if not isinstance(group, list) or not group:
            raise ValueError('each exclusive mechanism effect set must be a nonempty array')
        roles = set()
        for role in group:
            if (not isinstance(role, str) or not role.strip() or
                    any(c in role for c in (',', ';', '\x00', '\n', '\r'))):
                raise ValueError('exclusive mechanism effect roles must be nonempty names without delimiters')
            roles.add(role.strip())
        encoded.add(','.join(sorted(roles)))
    return ';'.join(sorted(encoded))


def execute(state, checkpoint, run_dir, kind, ident, command, token, log):
    if state['config'].get('valid_offspring_target') and state.get('wall_deadline_unix') is None:
        state['formal_start_unix'] = time.time()
        state['wall_deadline_unix'] = state['formal_start_unix'] + float(state['config']['wall_limit_s'])
    limit = remaining(state)
    if limit <= 0:
        return None
    environment=os.environ.copy()
    effect_sets = exclusive_mechanism_effect_sets(state['config'])
    if effect_sets is not None:
        environment['FUSIONCONCEPT_EXCLUSIVE_MECHANISM_EFFECT_SETS'] = effect_sets
    if kind == 'evaluate' and state['config'].get('diagnostic_solver_options'):
        row = next(r for r in reversed(state['records']) if r['id'] == ident)
        extra = diagnostic_solver_args(state, row['group'], row)
        if extra:
            command = [*command, *extra]
            row['diagnostic_solver_arguments'] = extra
    if state['config'].get('local_references_only'):
        environment['FUSIONCONCEPT_LOCAL_REFERENCES_ONLY'] = '1'
    if state['config'].get('valid_offspring_target') and kind in ('evaluate', 'recompute'):
        environment['FUSIONCONCEPT_SEARCH_DESIGN_KEY'] = '1'
    if kind == 'generate':
        import toml

        environment.pop('FUSIONCONCEPT_EDIT_OPPORTUNITIES', None)
        environment.pop('FUSIONCONCEPT_EDIT_COMPUTE_LANE', None)
        environment.pop('FUSIONCONCEPT_MECHANISM_INTERFACE_OVERLAY', None)
        environment.pop('FUSIONCONCEPT_DYNAMIC_DONOR_PROVENANCE', None)
        row = next(r for r in reversed(state['records']) if r['id']==ident)
        member = next(m for m in state['population'] if m['id']==row['parent'])
        environment.pop('FUSIONCONCEPT_DIAGNOSTIC_OBJECTIVE', None)
        objective = diagnostic_objective(state, row['group'])
        if objective:
            environment['FUSIONCONCEPT_DIAGNOSTIC_OBJECTIVE'] = objective
        static_sources, overlay = declared_editor_inputs(state, member)
        if row.get('requested_edit_lane'):
            environment['FUSIONCONCEPT_EDIT_COMPUTE_LANE'] = row['requested_edit_lane']
        sources = list(static_sources)
        sources.extend(row.get('eligible_mechanism_donors', {}))
        if sources or state['config'].get('dynamic_mechanism_sources'):
            environment['FUSIONCONCEPT_MECHANISM_SOURCES'] = os.pathsep.join(dict.fromkeys(sources))
        if overlay:
            environment['FUSIONCONCEPT_MECHANISM_INTERFACE_OVERLAY'] = overlay
        dynamic = row.get('eligible_mechanism_donors', {})
        if dynamic and member.get('initial_root'):
            origin = run_dir / (ident + '.donor-provenance.toml')
            origin.write_text(toml.dumps({
                'parent_initial_root': member['initial_root'],
                'donors': {path: desc for path, desc in dynamic.items() if desc.get('initial_root')},
            }), encoding='utf8')
            environment['FUSIONCONCEPT_DYNAMIC_DONOR_PROVENANCE'] = str(origin)
        if 'external_edit_opportunities' in row:
            options = run_dir / (ident+'.opportunities.toml')
            options.write_text(toml.dumps(row['external_edit_opportunities']), encoding='utf8')
            environment['FUSIONCONCEPT_EDIT_OPPORTUNITIES'] = str(options)
        usage = {}
        costs = {}
        for prior in state['records']:
            if prior.get('group') != row.get('group'):
                continue
            port = prior.get('operation_selection', {}).get('selected', prior.get('decision', {})).get('port')
            if isinstance(port, str) and port and ',' not in port and '=' not in port:
                usage[port] = usage.get(port, 0) + 1
                elapsed = prior.get('dispatch_seconds', {})
                if prior.get('status') in ('computed', 'computed_new_task_group') and 'evaluate' in elapsed:
                    costs.setdefault(port, []).append(sum(elapsed.values()))
        environment['FUSIONCONCEPT_EDIT_USAGE'] = ','.join(f'{key}={value}' for key, value in sorted(usage.items()))
        environment['FUSIONCONCEPT_EDIT_COSTS'] = ','.join(
            f'{key}={statistics.median(costs[key]):.6f}' for key in sorted(costs))
    entry_index = len(JULIA)
    # All common Julia solves and semantic edits use the run's published models.
    if (state.get('model_library_dir') and len(command) > entry_index and command[:entry_index] == JULIA
            and command[entry_index] in ('scripts/run.jl', 'scripts/law_semantic_search_edit.jl')):
        environment['FUSIONCONCEPT_PROCESS_MODEL_LIBRARY']=state['model_library_dir']
        command=JULIA+['scripts/semantic_model_registry_dispatch.jl']+command[entry_index:]
    task = {'kind': kind, 'id': ident, 'token': str(token), 'started': time.time(),
            'limit_s': limit if math.isfinite(limit) else None,
            'command': command, 'owner_pid': os.getpid()}
    compute_policy.dispatch_context(state, task)
    state['pending'] = task
    save(checkpoint, state)
    with open(log, 'w', encoding='utf8') as stream:
        try:
            proc = subprocess.Popen(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, env=environment)
        except OSError as exc:
            if kind != 'model_error':
                raise
            stream.write(str(exc))
            charge(state, run_dir, task, time.time()-task['started'], 'launch_failed')
            state['pending'] = None
            save(checkpoint, state)
            return 127
        task['pid'] = proc.pid
        try:
            worker = psutil.Process(proc.pid)
            task['process_created'] = worker.create_time()
            task['process_name'] = worker.name()
        except psutil.NoSuchProcess:
            if proc.poll() is None:
                raise
        save(checkpoint, state)
        try:
            code = proc.wait(timeout=limit if math.isfinite(limit) else None)
            outcome = f'exit {code}'
        except subprocess.TimeoutExpired:
            p = psutil.Process(proc.pid)
            for child in p.children(recursive=True):
                child.kill()
            p.kill()
            proc.wait()
            code, outcome = None, 'timeout'
    elapsed = time.time() - task['started']
    charge(state, run_dir, task, elapsed, outcome)
    if kind in ('generate', 'evaluate'):
        proposal = next(r for r in reversed(state['records']) if r['id']==ident)
        proposal.setdefault('dispatch_seconds', {})[kind] = elapsed
    state['pending'] = None
    save(checkpoint, state)
    return code


def as_tuple(value):
    return tuple(as_tuple(v) for v in value) if isinstance(value, list) else value


def reconcile_reference_attempt(row):
    """Never redispatch an uncertain reference attempt during recovery."""
    attempt = Path(row['reference_attempt']) / 'attempt.json'
    try:
        report = json.loads(attempt.read_text(encoding='utf8'))
        gap = Path(row['gap_record'])
        if (Path(report.get('gap', '')).resolve() != gap.resolve() or
            report.get('gap_sha256') != hashlib.sha256(gap.read_bytes()).hexdigest()):
            raise ValueError('attempt is not bound to the saved gap')
        status = report.get('status', 'reference_interrupted')
        if status in ('running', 'preflight'):
            status = 'reference_interrupted'
        if status == 'reference_computed':
            output = Path(report['output'])
            if (output.parent.resolve() != attempt.parent.resolve() or
                hashlib.sha256(output.read_bytes()).hexdigest() != report.get('output_sha256')):
                raise ValueError('reference output is missing or changed')
        row['reference_status'] = status
        row['reference_attempt_report'] = str(attempt)
    except (OSError, ValueError, TypeError, KeyError):
        row['reference_status'] = 'reference_interrupted'
        row['reference_failure'] = 'reference attempt has no readable terminal report; not redispatched'


def capture_rejected_gaps(row, parent, solver_contract, run_dir, record_only=False):
    """Record actual rejected proposals even when another edit is accepted."""
    recorded = []
    decision = row.get('decision') or {}
    if not any(k in decision for k in ('rejected_edits', 'rejected_incompatible_choices')):
        decision = row.get('details') or decision
    proposals = decision.get('rejected_edits', []) + decision.get('rejected_incompatible_choices', [])
    for index, rejected in enumerate(proposals, 1):
        if rejected.get('code') not in MODEL_GAPS:
            continue
        rejected = dict(rejected)
        if 'from' not in rejected and 'source' in rejected:
            _, sep, pair = rejected['source'].partition(':')
            before, arrow, after = pair.partition('->')
            if sep and arrow:
                rejected.update({'from': before, 'to': after, 'rule': 'replace_optional_thermal_transfer'})
        item = {'id': f"{row['id']}-rejected-{index}", 'parent': row['parent'],
                'generation': row['generation'], 'group': row['group'],
                'input_path': rejected.get('input_path', ''), 'result_path': None,
                'decision': {k: rejected[k] for k in ('rule', 'process', 'from', 'to', 'source') if k in rejected},
                'details': rejected}
        if not item['input_path'] or not Path(item['input_path']).is_file():
            item['reference_status'] = 'candidate_input_missing'
            recorded.append(item)
            continue
        try:
            gap = make_gap(item, parent, solver_contract)
            path = run_dir / (item['id'] + '.gap.json')
            save_gap(path, gap)
            item['gap_record'] = str(path)
            if record_only:
                item['reference_status'] = 'record_only'
            else:
                item['reference_discovery'] = discover_reference(gap)
                status = item['reference_discovery']['status']
                item['reference_status'] = (status if status in ('gap_process_unidentified', 'insufficient_physical_inputs')
                                            else 'awaiting_dispatch')
        except (OSError, ValueError, TypeError, KeyError) as exc:
            item['reference_status'] = 'gap_record_failed'
            item['reference_failure'] = str(exc)
        recorded.append(item)
    return recorded


def dispatch_rejected_references(row, state, checkpoint, run_dir, *, one_only=False, include_direct=False):
    if state['config'].get('record_gaps_only', False):
        return False
    dispatched = False
    items = row.get('rejected_gaps', [])
    for item in ([row, *items] if include_direct else items):
        if item.get('reference_status') != 'awaiting_dispatch':
            continue
        if remaining(state) <= 0:
            break
        attempt = Path(item['reference_attempt']) if item.get('reference_attempt') else run_dir / (item['id'] + '-reference')
        item['reference_attempt'] = str(attempt)
        if not attempt.exists():
            item['reference_status'] = 'running'
            save(checkpoint, state)
            dispatch_id = attempt.name if state['config'].get('compute_shares') else item['id']
            execute(state, checkpoint, run_dir, 'reference', dispatch_id,
                    [sys.executable, 'scripts/semantic_reference_run.py', item['gap_record'], str(attempt)],
                    attempt, run_dir / (item['id'] + '.reference.log'))
        reconcile_reference_attempt(item)
        save(checkpoint, state)
        dispatched = True
        if one_only:
            break
    return dispatched


def advance_rejected_reference_work(state, checkpoint, run_dir, *, generation_available):
    """Give queued alternatives a turn between formal generation attempts."""
    counter = state['counter']
    if generation_available and state.get('alternative_reference_turn') == counter:
        return False
    if remaining(state) <= 0:
        return False
    for row in state['records']:
        if not any(item.get('reference_status') == 'awaiting_dispatch'
                   for item in [row, *row.get('rejected_gaps', [])]):
            continue
        state['alternative_reference_turn'] = counter
        return dispatch_rejected_references(row, state, checkpoint, run_dir, one_only=True, include_direct=True)
    return False


def process_direct_gap(row, parent, solver_contract, state, checkpoint, run_dir):
    """Record a persisted failed proposal and dispatch at most one reference."""
    ident = row['id']
    gap_path = run_dir / (ident + '.gap.json')
    gap = make_gap(row, parent, solver_contract)
    save_gap(gap_path, gap)
    row['gap_record'] = str(gap_path)
    state['status'] = 'model_gap_pending'
    if state['config'].get('record_gaps_only', False):
        row['reference_status'] = 'record_only'
        save(checkpoint, state)
        return all(k in row.get('decision', {}) for k in ('process', 'port', 'new_source'))
    if 'reference_status' not in row:
        row['reference_discovery'] = discover_reference(gap)
        if row['reference_discovery']['status'] not in ('gap_process_unidentified', 'insufficient_physical_inputs'):
            if state['config'].get('compute_shares'):
                row['reference_status'] = 'awaiting_dispatch'
                save(checkpoint, state)
                return all(k in row.get('decision', {}) for k in ('process', 'port', 'new_source'))
            attempt = run_dir / (ident + '-reference')
            row['reference_attempt'] = str(attempt)
            if not attempt.exists():
                row['reference_status'] = 'running'
                save(checkpoint, state)
                execute(state, checkpoint, run_dir, 'reference', ident,
                        [sys.executable, 'scripts/semantic_reference_run.py', str(gap_path), str(attempt)],
                        attempt, run_dir / (ident + '.reference.log'))
            reconcile_reference_attempt(row)
        else:
            row['reference_status'] = row['reference_discovery']['status']
    save(checkpoint, state)
    return all(k in row.get('decision', {}) for k in ('process', 'port', 'new_source'))


def refresh_reference_backlog(state, checkpoint, run_dir, *, defer_dispatch=False):
    """Reconsider unresolved recorded gaps when reference capabilities change."""
    unresolved = {'no_known_reference', 'related_but_not_applicable', 'ambiguous_applicable_references',
                  'gap_process_unidentified', 'insufficient_physical_inputs'}
    for row in state['records']:
        for item in [row] + row.get('rejected_gaps', []):
            if item.get('reference_status') not in unresolved or not item.get('gap_record'):
                continue
            try:
                gap = json.loads(Path(item['gap_record']).read_text(encoding='utf8'))
                updated = discover_reference(gap)
            except (OSError, ValueError, TypeError, KeyError) as exc:
                item['reference_status'] = 'reference_discovery_failed'
                item['reference_failure'] = str(exc)
                save(checkpoint, state)
                continue
            changed = updated != item.get('reference_discovery') or item['reference_status'] != updated['status']
            if updated != item.get('reference_discovery'):
                item.setdefault('reference_discovery_history', []).append({
                    'at_unix': time.time(), 'prior': item.get('reference_discovery'),
                    'prior_status': item.get('reference_status')})
                item['reference_discovery'] = updated
            item['reference_status'] = updated['status']
            if updated['status'] == 'applicable':
                attempt = run_dir / (item['id'] + '-reference')
                # A former discovery-only attempt cannot be reused as an
                # executable reference when a capability is added later.
                previous_report = item.get('reference_attempt_report')
                if previous_report:
                    try:
                        previous = json.loads(Path(previous_report).read_text(encoding='utf8'))
                    except (OSError, ValueError):
                        previous = {}
                    if previous.get('status') in unresolved:
                        attempt = run_dir / (item['id'] + '-reference-' + updated['selected'])
                item['reference_attempt'] = str(attempt)
                if not attempt.exists():
                    if defer_dispatch:
                        item['reference_status'] = 'awaiting_dispatch'
                        save(checkpoint, state)
                        continue
                    item['reference_status'] = 'running'
                    save(checkpoint, state)
                    execute(state, checkpoint, run_dir, 'reference', item['id'],
                            [sys.executable, 'scripts/semantic_reference_run.py', item['gap_record'], str(attempt)],
                            attempt, run_dir / (item['id'] + '.reference.log'))
                reconcile_reference_attempt(item)
            if changed or updated['status'] == 'applicable':
                save(checkpoint, state)


def reconcile_model_work(item, phase):
    """Keep incomplete or untrusted model work out of the model registry."""
    root=Path(item['model_stage_dir'] if phase=='stage' else item['model_validation_dir'])
    path=root/('stage_status.json' if phase=='stage' else 'validation.json')
    key='model_stage_status' if phase=='stage' else 'model_validation_status'
    try:
        report=json.loads(path.read_text(encoding='utf8'))
        if phase=='stage':
            if (report.get('status')!='staged_unvalidated' or
                hashlib.sha256(Path(report['model']).read_bytes()).hexdigest()!=report['model_sha256'] or
                hashlib.sha256(Path(report['holdout_plan']).read_bytes()).hexdigest()!=report['holdout_plan_sha256']):
                raise ValueError('model stage artifacts differ from their record')
        else:
            model=Path(item['model_stage_dir'])/'model_staged.json'
            plan=Path(item['model_stage_dir'])/'holdout_plan.json'
            frozen=json.loads(plan.read_text(encoding='utf8'))
            holdout_attempt=json.loads(Path(report['holdout_reference']).read_text(encoding='utf8'))
            holdout_output=Path(holdout_attempt['output'])
            if (report.get('status')!='independent_holdout_passed_not_registered' or
                hashlib.sha256(model.read_bytes()).hexdigest()!=report['model_sha256'] or
                hashlib.sha256(plan.read_bytes()).hexdigest()!=report['holdout_plan_sha256'] or
                holdout_attempt.get('status')!='reference_computed' or
                hashlib.sha256(holdout_output.read_bytes()).hexdigest()!=report['holdout_reference_sha256'] or
                holdout_attempt.get('output_sha256')!=report['holdout_reference_sha256'] or
                report['validator_source_sha256']!=frozen['validation_source_sha256'] or
                report['production_trial_source_sha256']!=frozen['trial_source_sha256'] or
                hashlib.sha256(Path(report['production_result']).read_bytes()).hexdigest()!=report['production_result_sha256'] or
                hashlib.sha256(Path(report['production_domain_negative']).read_bytes()).hexdigest()!=report['production_domain_negative_sha256']):
                raise ValueError('holdout is not bound to staged model and frozen plan')
        item[key]=report['status']
        item[key+'_report']=str(path)
    except (OSError, ValueError, TypeError, KeyError):
        item[key]='interrupted_or_failed'


def reconcile_model_publication(item, state, run_dir):
    """Accept only a publication bound to this exact staged model and proof."""
    try:
        model=Path(item['model_stage_dir'])/'model_staged.json'
        model_hash=hashlib.sha256(model.read_bytes()).hexdigest()
        library=run_dir/'process_model_library';target=library/('refop_'+model_hash[:24])
        proof=read_toml(target/'proof.toml')
        validation=Path(item['model_validation_dir'])/'validation.json'
        if (proof.get('status')!='validated' or proof.get('staged_model_sha256')!=model_hash or
            proof.get('validation_sha256')!=hashlib.sha256(validation.read_bytes()).hexdigest() or
            proof.get('model_card_sha256')!=hashlib.sha256((target/'model.toml').read_bytes()).hexdigest()):
            raise ValueError('published model evidence mismatch')
        item['model_publication_status']='published_validated'
        item['model_publication_proof']=str(target/'proof.toml')
        state['model_library_dir']=str(library)
    except (OSError, ValueError, TypeError, KeyError):
        item['model_publication_status']='interrupted_or_failed'


def advance_staged_models(state, checkpoint, run_dir):
    """Build and independently check supported reference operators; never promote here."""
    for row in state['records']:
        for item in [row]+row.get('rejected_gaps',[]):
            if item.get('reference_status')!='reference_computed':continue
            if (item.get('corrected_fv_stage_status') in ('staged_unvalidated','running') and
                item.get('corrected_fv_validation_status')!='interrupted_or_failed' and
                item.get('model_publication_status')!='interrupted_or_failed'):continue
            if item.get('model_kind')=='corrected_fv' and item.get('model_publication_status')=='published_validated':continue
            selected=item.get('reference_discovery',{}).get('selected')
            capability=next((cap for cap in REFERENCE_CAPABILITIES if cap.key==selected),None)
            pipeline=capability.model_pipeline if capability is not None else None
            if not pipeline:continue
            revision=pipeline.get('revision','v1')
            if item.get('model_pipeline_revision')!=revision:
                keys=('model_stage_status','model_stage_dir','model_stage_status_report',
                      'model_validation_status','model_validation_dir','model_validation_status_report',
                      'model_publication_status','model_publication_proof')
                prior={key:item[key] for key in keys if key in item}
                if prior:
                    prior['revision']=item.get('model_pipeline_revision','v1')
                    prior['reason']='new frozen holdout and production-evaluator acceptance added'
                    item.setdefault('model_work_history',[]).append(prior)
                for key in keys:item.pop(key,None)
                item['model_pipeline_revision']=revision
                save(checkpoint,state)
            if 'model_stage_status' not in item:
                stage=run_dir/(item['id']+'-model-stage-'+revision);item['model_stage_dir']=str(stage)
                if not stage.exists():
                    item['model_stage_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_stage',item['id']+'-'+revision,
                            [sys.executable,pipeline['stage'],item['gap_record'],
                             item['reference_attempt_report'],str(stage)],stage,run_dir/(item['id']+'.model-stage-'+revision+'.log'))
                reconcile_model_work(item,'stage');save(checkpoint,state)
            if item.get('model_stage_status')=='staged_unvalidated' and 'model_validation_status' not in item:
                validation=run_dir/(item['id']+'-model-validation-'+revision);item['model_validation_dir']=str(validation)
                if not validation.exists():
                    item['model_validation_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_validate',item['id']+'-'+revision,
                            [sys.executable,pipeline['validate'],item['gap_record'],
                             item['model_stage_dir'],str(validation)],validation,run_dir/(item['id']+'.model-validation-'+revision+'.log'))
                reconcile_model_work(item,'validation');save(checkpoint,state)
                return
            if (item.get('model_validation_status')=='independent_holdout_passed_not_registered' and
                'model_publication_status' not in item and pipeline.get('publish')):
                library=run_dir/'process_model_library'
                item['model_publication_status']='running';save(checkpoint,state)
                execute(state,checkpoint,run_dir,'model_publish',item['id']+'-'+revision,
                        [sys.executable,pipeline['publish'],item['model_stage_dir'],item['model_validation_dir'],str(library)],
                        library,run_dir/(item['id']+'.model-publish-'+revision+'.log'))
                reconcile_model_publication(item,state,run_dir);save(checkpoint,state)
                return


def advance_corrected_fv_stages(state, checkpoint, run_dir):
    """Use the common gap lifecycle for a source-mapped parameterized FV recipe."""
    for row in state['records']:
        for item in [row]+row.get('rejected_gaps',[]):
            if item.get('reference_status')!='reference_computed' or item.get('model_publication_status')=='published_validated':continue
            gap_path=item.get('gap_record');attempt=item.get('reference_attempt_report')
            if not gap_path or not attempt:continue
            try:
                gap=json.loads(Path(gap_path).read_text(encoding='utf8'))
                report=json.loads(Path(attempt).read_text(encoding='utf8'))
                if gap.get('process_category') not in ('r02_fv_face_flux_energy','r02_fv_face_flux_species'):continue
                hits=report.get('external_discovery',{}).get('content_attempts',[])
                if not any('diffusion' in str(x.get('title','')).lower() and
                           'non-orthogonal' in str(x.get('title','')).lower() and x.get('pages_path') for x in hits):continue
                stage=Path(item.get('corrected_fv_stage_dir') or (run_dir/(item['id']+'-corrected-fv-stage-v1')))
                item['corrected_fv_stage_dir']=str(stage)
                if 'corrected_fv_stage_status' not in item:
                    item['corrected_fv_stage_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_stage',item['id']+'-corrected-fv-v1',
                        [sys.executable,'scripts/semantic_corrected_fv_stage.py',gap_path,attempt,str(stage)],
                        stage,run_dir/(item['id']+'.corrected-fv-stage-v1.log'))
                if item.get('corrected_fv_stage_status')=='running':
                    data=json.loads((stage/'stage_status.json').read_text(encoding='utf8'))
                    if data.get('schema')!='corrected_fv_stage_v1':raise ValueError('invalid corrected FV stage report')
                    item['corrected_fv_stage_status']=data['status'];item['corrected_fv_stage_reason']=data.get('reason','')
                    save(checkpoint,state)
                if item.get('corrected_fv_stage_status')!='staged_unvalidated':continue
                validation=Path(item.get('corrected_fv_validation_dir') or (run_dir/(item['id']+'-corrected-fv-validation-v1')))
                item['corrected_fv_validation_dir']=str(validation)
                if 'corrected_fv_validation_status' not in item:
                    item['corrected_fv_validation_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_validate',item['id']+'-corrected-fv-v1',
                        [sys.executable,'scripts/semantic_corrected_fv_validate.py',gap_path,str(stage),str(validation)],
                        validation,run_dir/(item['id']+'.corrected-fv-validation-v1.log'))
                if item.get('corrected_fv_validation_status')=='running':
                    v=json.loads((validation/'validation.json').read_text(encoding='utf8'))
                    if v.get('schema')!='corrected_fv_validation_v1' or v.get('model_card_sha256')!=hashlib.sha256((stage/'model_staged.toml').read_bytes()).hexdigest():
                        raise ValueError('corrected FV validation does not bind the staged card')
                    item['corrected_fv_validation_status']=v['status'];save(checkpoint,state)
                if item.get('corrected_fv_validation_status')!='independent_holdout_passed_not_registered':continue
                key=read_toml(stage/'model_staged.toml')['model_key'];library=run_dir/'process_model_library'
                proof=library/(key+'.corrected_fv.proof.toml')
                item['model_kind']='corrected_fv'
                if not proof.exists():
                    item['model_publication_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_publish',item['id']+'-corrected-fv-v1',
                        [sys.executable,'scripts/semantic_corrected_fv_publish.py',str(stage),str(validation),str(library)],
                        library,run_dir/(item['id']+'.corrected-fv-publish-v1.log'))
                p=read_toml(proof)
                if p.get('status')!='validated' or p.get('model_key')!=key or p.get('validation_sha256')!=hashlib.sha256((validation/'validation.json').read_bytes()).hexdigest():
                    raise ValueError('corrected FV publication proof does not bind validation')
                item.update(model_publication_status='published_validated',model_publication_proof=str(proof),
                            model_pipeline_revision='corrected-fv-v1')
                state['model_library_dir']=str(library);save(checkpoint,state)
                return
            except (OSError,ValueError,TypeError,KeyError) as exc:
                item['corrected_fv_failure']=str(exc)
                if item.get('corrected_fv_stage_status')=='running':item['corrected_fv_stage_status']='interrupted_or_failed'
                elif item.get('corrected_fv_validation_status')=='running':item['corrected_fv_validation_status']='interrupted_or_failed'
                elif item.get('model_publication_status')=='running':item['model_publication_status']='interrupted_or_failed'
                save(checkpoint,state)


def advance_expression_stages(state, checkpoint, run_dir):
    """Stage, validate and publish mapped expressions in the common coordinator."""
    for row in state['records']:
        for item in [row]+row.get('rejected_gaps',[]):
            attempt=item.get('reference_attempt_report')
            if not attempt or not item.get('gap_record') or item.get('reference_status')=='reference_computed':
                continue
            try:
                reference=json.loads(Path(attempt).read_text(encoding='utf8'))
            except (OSError,ValueError,TypeError):
                continue
            if not reference.get('external_discovery'):
                continue
            status=item.get('expression_stage_status')
            out=Path(item.get('expression_stage_dir') or (run_dir/(item['id']+'-expression-stage-v1')))
            item['expression_stage_dir']=str(out)
            if status in (None,'running'):
                if status is None and not out.exists():
                    item['expression_stage_status']='running';save(checkpoint,state)
                    execute(state,checkpoint,run_dir,'model_stage',item['id']+'-expression-v1',
                            [sys.executable,'scripts/semantic_expression_model_stage.py',item['gap_record'],attempt,str(out)],
                            out,run_dir/(item['id']+'.expression-stage-v1.log'))
                try:
                    report_path=out/'stage_status.json'
                    report=json.loads(report_path.read_text(encoding='utf8'))
                    if report.get('schema')!='typed_expression_stage_v1':
                        raise ValueError('unexpected expression stage report')
                    if report.get('status')=='staged_unvalidated':
                        model=Path(report['model'])
                        if hashlib.sha256(model.read_bytes()).hexdigest()!=report['model_sha256']:
                            raise ValueError('staged expression differs from its report')
                    item['expression_stage_status']=report['status']
                    item['expression_stage_report']=str(report_path)
                    item['expression_stage_reason']=report.get('reason','')
                except (OSError,ValueError,TypeError,KeyError) as exc:
                    item['expression_stage_status']='interrupted_or_failed'
                    item['expression_stage_reason']=str(exc)
                save(checkpoint,state)
                status=item['expression_stage_status']
            if status!='staged_unvalidated':
                continue
            try:
                staged=json.loads((out/'stage_status.json').read_text(encoding='utf8'))
                samples=staged.get('validation_samples')
                if not samples:
                    if item.get('expression_validation_status')!='independent_reference_not_available':
                        item['expression_validation_status']='independent_reference_not_available'
                        item['expression_validation_reason']='source adapter supplied no independent sample artifact'
                        save(checkpoint,state)
                    continue
                if hashlib.sha256(Path(samples).read_bytes()).hexdigest()!=staged['validation_samples_sha256']:
                    raise ValueError('independent reference samples changed')
                validation_status=item.get('expression_validation_status')
                validation=Path(item.get('expression_validation_dir') or
                                (run_dir/(item['id']+'-expression-validation-v1')))
                item['expression_validation_dir']=str(validation)
                if validation_status in (None,'running'):
                    if validation_status is None and not validation.exists():
                        item['expression_validation_status']='running';save(checkpoint,state)
                        execute(state,checkpoint,run_dir,'model_validate',item['id']+'-expression-v1',
                                [sys.executable,'scripts/semantic_expression_model_validate.py',item['gap_record'],
                                 str(out),samples,str(validation)],validation,
                                run_dir/(item['id']+'.expression-validation-v1.log'))
                    report=read_toml(validation/'validation.toml')
                    item['expression_validation_status']=report['status']
                    item['expression_validation_report']=str(validation/'validation.toml')
                    item['expression_validation_reason']=report.get('reason','')
                    save(checkpoint,state)
                    validation_status=item['expression_validation_status']
                if validation_status!='independent_holdout_passed_not_registered':
                    continue
                if item.get('model_publication_status')=='published_validated':
                    continue
                library=run_dir/'process_model_library'
                card=read_toml(out/'model_staged.toml');key=card['model_key']
                proof=library/(key+'.expression.proof.toml')
                publication_status=item.get('model_publication_status')
                if publication_status in (None,'running') and not proof.exists():
                    item['model_publication_status']='running';item['model_kind']='typed_expression';save(checkpoint,state)
                    suffix='-expression-recover-v1' if publication_status=='running' else '-expression-v1'
                    execute(state,checkpoint,run_dir,'model_publish',item['id']+suffix,
                            [sys.executable,'scripts/semantic_expression_model_publish.py',str(out),str(validation),str(library)],
                            library,run_dir/(item['id']+'.expression-publish-v1.log'))
                publication=read_toml(proof)
                if (publication.get('status')!='validated' or publication.get('staged_model_sha256')!=
                    hashlib.sha256((out/'model_staged.toml').read_bytes()).hexdigest() or
                    publication.get('validation_sha256')!=hashlib.sha256((validation/'validation.toml').read_bytes()).hexdigest()):
                    raise ValueError('published expression is not bound to this model and validation')
                item.update(model_publication_status='published_validated',model_publication_proof=str(proof),
                            model_pipeline_revision='expression-v1',model_kind='typed_expression')
                state['model_library_dir']=str(library);save(checkpoint,state)
                return
            except (OSError,ValueError,TypeError,KeyError) as exc:
                if item.get('model_publication_status')=='running':
                    item['model_publication_status']='interrupted_or_failed'
                else:
                    item['expression_validation_status']='interrupted_or_failed'
                    item['expression_validation_reason']=str(exc)
                save(checkpoint,state)


def advance_spectral_alpha_models(state, checkpoint, run_dir):
    reference = state['config'].get('spectral_alpha_reference_manifest')
    if not reference:
        return False
    for row in state['records']:
        gap = row.get('gap_record')
        if not gap or row.get('model_publication_status') in ('published_validated', 'interrupted_or_failed'):
            continue
        declaration = json.loads(Path(gap).read_bytes())
        if (declaration.get('classification') != 'model_missing'
                or declaration.get('process_category') not in SPECTRAL_ALPHA_CATEGORIES):
            continue
        revision = 'spectral-alpha-v1'
        validation = run_dir / (row['id'] + '-' + revision)
        publication = validation / 'publication.toml'
        library = run_dir / 'process_model_library'
        if not validation.exists():
            row['model_publication_status'] = 'running'
            save(checkpoint, state)
            execute(state, checkpoint, run_dir, 'model_validate', row['id'] + '-' + revision,
                    [sys.executable, 'scripts/semantic_spectral_alpha_pipeline.py', gap, reference,
                     str(validation), str(library)], validation, run_dir / (row['id'] + '.' + revision + '.log'))
        try:
            report = read_toml(publication)
            card = Path(report['card']['path'])
            if (report['status'] != 'published_validated'
                    or card.parent.resolve() != library.resolve()
                    or hashlib.sha256(card.read_bytes()).hexdigest() != report['card']['sha256']):
                raise ValueError('Spectral alpha publication does not bind the current model library')
            row.update(model_publication_status='published_validated', model_publication_proof=str(card),
                       model_validation_status=report['validation_status'],
                       spectral_reference_status='independent_quadrature_verified',
                       model_pipeline_revision=revision, model_kind='spectral_alpha')
            state['model_library_dir'] = str(library)
        except (OSError, ValueError, KeyError) as exc:
            row.update(model_publication_status='interrupted_or_failed', spectral_alpha_failure=str(exc))
        save(checkpoint, state)
        return True
    return False


def transfer_context(raw):
    value=copy.deepcopy(raw);value.pop('candidate',None);sem=value['semantic'];sem.pop('model_id',None)
    sem.pop('conserved_processes',None)
    sem.get('physical_task', {}).get('system_energy_contract', {}).pop('required_contributions', None)
    return value


def transfer_links(raw):
    result=set()
    for process in raw['semantic'].get('conserved_processes',[]):
        inputs=process.get('inputs',{})
        a,b=inputs.get('temperature_from',''),inputs.get('temperature_to','')
        if process.get('balance_kind')=='internal_exchange' and a.startswith('temperature:') and b.startswith('temperature:'):
            result.add(tuple(sorted((a,b))))
    return result


def transfer_crossover_candidates(state):
    """Discover evaluated same-task parents with distinct additive thermal links."""
    # A thermal crossover combines the two parents' additive links. Reversing
    # the same pair yields the same union, so don't propose it a second time.
    attempted={frozenset(p) for p in state.get('crossover_pairs',[])}
    raw_cache={}
    def load(member):
        if member['id'] not in raw_cache:
            raw_cache[member['id']]=read_toml(member['input'])
        return raw_cache[member['id']]
    candidates=[]
    for root in (m for m in state['population'] if m['depth']==0):
        members=[m for m in state['population'] if m['group']==root['group'] and m['depth']>0]
        if len(members)<2:
            continue
        root_raw=load(root)
        if 'semantic' not in root_raw:
            continue
        base_links=transfer_links(root_raw);base_context=transfer_context(root_raw)
        for a in members:
            ar=load(a)
            if transfer_context(ar)!=base_context or not transfer_links(ar)-base_links:
                continue
            for b in members:
                if a['id']==b['id'] or frozenset((a['id'],b['id'])) in attempted:
                    continue
                br=load(b)
                if transfer_context(br)!=base_context:
                    continue
                additions=transfer_links(br)-base_links
                if len(additions)!=1 or additions.issubset(transfer_links(ar)):
                    continue
                candidates.append((root,a,b))
    return sorted(candidates,key=lambda t:(-t[1]['depth'],t[1]['feedback']['violations'],
                                            t[2]['feedback']['violations'],t[1]['id'],t[2]['id']))


def task_group_selection(state, eligible=None):
    groups = dict.fromkeys(member['group'] for member in state['population']
                           if eligible is None or member['group'] in eligible)
    positions = {row['id']: index for index, row in enumerate(state['records'])}
    recent = {group: -1 for group in groups}
    for index, row in enumerate(state['records']):
        for group in (row.get('group'), row.get('new_group'), row.get('model_recompute_group')):
            if group in recent:
                recent[group] = index
    for root in (member for member in state['population'] if member['depth'] == 0):
        group = root['group']
        if group in recent:
            recent[group] = max(recent[group], positions.get(Path(root['input']).stem, -1))
    if state['config'].get('valid_offspring_target'):
        # Creating more task groups must not multiply an initial lineage's turns.
        lineage_recent = {}
        for index, row in enumerate(state['records']):
            if row.get('initial_root'):
                lineage_recent[row['initial_root']] = index
        group_lineages = {group: set() for group in recent}
        for member in state['population']:
            if member['group'] in group_lineages and not member.get('replica_of'):
                group_lineages[member['group']].add(member['initial_root'])

        def coverage(group):
            return (max((lineage_recent.get(root, -1) for root in group_lineages[group]), default=-1),
                    recent[group])

        return min(groups, key=coverage), recent
    return min(groups, key=recent.__getitem__), recent


def select_parent(state, group, population, credible, different_model_scopes, eligible_ids=None):
    parents = {row['id']: row['parent'] for row in state['records']}
    roots = {member['id'] for member in population if member['depth'] == 0}

    def branch(member):
        ident = member['id']
        if ident in roots:
            return ident
        while parents.get(ident) not in roots and parents.get(ident) is not None:
            ident = parents[ident]
        return ident

    counts = {}
    for member in population:
        key = branch(member)
        counts[key] = counts.get(key, 0) + 1
    for root in roots:
        counts[root] = sum(parents.get(member['id']) == root for member in population)

    if eligible_ids is not None:
        population = [member for member in population if member['id'] in eligible_ids]

    coverage_limit = state['config'].get('root_edit_coverage', 0)
    uncovered_roots = [member for member in population if member['depth'] == 0 and member['visits'] < coverage_limit]
    if uncovered_roots:
        member = min(uncovered_roots, key=lambda m: m['visits'])
        return member, member['id'], counts[member['id']], 'fixed initial parent coverage without replacement', None

    preferred = None
    if credible and credible.get('preference_status',credible['status']) in RANKABLE_STATUSES:
        preferred = next((m for m in population if m['id']==credible['preferred_member_id']), None)
    choices = sum(row.get('group') == group for row in state['records'])
    if preferred and choices % 2 == 0:
        return preferred, branch(preferred), counts[branch(preferred)], 'credible comparison exploitation', None

    def coverage(member):
        return counts[branch(member)], member['visits']

    best = min(coverage(m) for m in population)
    candidates = [m for m in population if coverage(m) == best]
    sensitivity = None
    if credible or different_model_scopes:
        parent = min(candidates, key=lambda p: -p['depth'])
        basis = 'least explored branch and parent'
        if credible and not preferred:
            sampled = sampled_exploration_parent(credible['candidate_comparison'], population, counts, branch)
            if sampled:
                selected, sensitivity = sampled
                sensitivity['coverage_only_member_id'] = parent['id']
                parent = selected
                basis = 'explore measured model-error sensitivity among equally covered branches'
    else:
        parent = min(candidates, key=lambda p: (p['feedback']['violations'],
                     p['feedback']['normalized_deficits'], -p['depth']))
        basis = 'least explored branch and parent, then actual failed task constraints'
    return parent, branch(parent), counts[branch(parent)], basis, sensitivity


def edit_opportunities(state, group, parent, root):
    global _FEEDBACK_SECONDS
    started = time.monotonic()
    try:
        extensions = []
        exclusions = []
        if parent['feedback'].get('input_family') == 'semantic_graph':
            return {'ancestor':root['input'], 'extensions':extensions, 'exclusions':exclusions}
        local = dict(state, population=[m for m in state['population'] if m['group']==group])
        try:
            for ancestor, first, second in transfer_crossover_candidates(local):
                if first['id'] == parent['id']:
                    extensions.append({'operation':'crossover_thermal_transfer','process':'transfer_subgraph',
                                       'source':second['id'],'relevant':False,'ancestor':ancestor['input'],
                                       'common_ancestor':ancestor['id'],'co_parent_input':second['input'],
                                       'co_parent':second['id'],'co_parent_depth':second['depth']})
        except (OSError, KeyError, TypeError, ValueError) as exc:
            exclusions.append({'operation':'crossover_thermal_transfer','reason':str(exc)})
        try:
            recovery = recovery_opportunity(state, parent)
            if recovery:
                extensions.append(recovery)
        except (OSError, KeyError, TypeError, ValueError, ArithmeticError) as exc:
            exclusions.append({'operation':'automatic_recovery','reason':str(exc)})
        return {'ancestor':root['input'], 'extensions':extensions, 'exclusions':exclusions}
    finally:
        _FEEDBACK_SECONDS += time.monotonic() - started


@lru_cache(maxsize=8192)
def mechanism_signatures(path, stamp, overlay_path=None, overlay_stamp=None):
    sem = read_toml(path).get('semantic')
    if sem is None:
        return frozenset(), ()
    declarations = list(sem.get('mechanism_subgraphs', []))
    if overlay_path:
        overlay = read_toml(overlay_path)
        sections = set(overlay) - {'input_sha256'}
        if (not sections or not sections <= {'mechanism_subgraphs', 'component_catalog'}
                or overlay.get('input_sha256') != editor_input_digest(path, stamp)):
            raise ValueError('mechanism interface overlay differs from the frozen input')
        for section in sections:
            rows = overlay[section]
            if not isinstance(rows, list):
                raise ValueError(f'expected an array of {section} declarations')
            ids = [item.get('id') for item in [*sem.get(section, []), *rows] if isinstance(item, dict)]
            if (len(ids) != len(sem.get(section, [])) + len(rows) or
                    not all(isinstance(key, str) and key.strip() for key in ids) or len(set(ids)) != len(ids)):
                raise ValueError(f'missing or duplicate id in {section} overlay')
        declarations.extend(overlay.get('mechanism_subgraphs', []))
    if not declarations:
        return frozenset(), ()
    objects = {}
    for name, section in sem.items():
        if name in {'component_catalog', 'component_instances'}:
            continue
        rows = section if isinstance(section, list) else [section]
        for obj in rows:
            if isinstance(obj, dict) and isinstance(obj.get('id'), str):
                objects[obj['id']] = obj
    signatures = []
    for declaration in declarations:
        dependencies = {}

        def visit(value):
            if isinstance(value, dict):
                for item in value.values():
                    visit(item)
            elif isinstance(value, list):
                for item in value:
                    visit(item)
            elif isinstance(value, str):
                reference = value if value in objects else value.split(':', 1)[-1]
                if reference in objects and reference not in dependencies:
                    dependencies[reference] = objects[reference]
                    visit(objects[reference])

        visit({k: v for k, v in declaration.items() if k != 'id'})
        signature = digest_json([dependencies, {k: v for k, v in declaration.items() if k != 'id'}])
        signatures.append((frozenset(declaration.get('required_conditions', [])), signature))
    return frozenset(sem.get('mechanism_conditions', [])), tuple(signatures)


def digest_json(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def mechanism_donors(member, population, editor_inputs=None):
    editor_inputs = editor_inputs or {}

    def signatures_for(path):
        overlay = editor_inputs.get(path_key(path), {}).get('interface_overlay')
        return mechanism_signatures(path, file_stamp(path), overlay, file_stamp(overlay) if overlay else None)

    conditions, mechanisms = signatures_for(member['input'])
    if not mechanisms:
        return {}, ''
    ordered = sorted(population, key=lambda m: m.get('initial_root') == member.get('initial_root'))
    own = set()
    donors = {}
    for donor in ordered:
        if donor['input'] == member['input'] or donor.get('replica_of'):
            continue
        _, signatures = signatures_for(donor['input'])
        applicable = {key for required, key in signatures if required <= conditions}
        if applicable - own:
            descriptor = {'member': donor['id'], 'initial_root': donor.get('initial_root')}
            overlay = editor_inputs.get(path_key(donor['input']), {}).get('interface_overlay')
            if overlay:
                descriptor['interface_overlay'] = overlay
            donors[donor['input']] = descriptor
            own.update(applicable)
    return donors, digest_json(sorted(own))


def declared_editor_inputs(state, member):
    cfg = state['config']
    local = cfg.get('additional_editor_inputs', {}).get(path_key(member['input']), {})
    sources = [*cfg.get('mechanism_sources', []), *local.get('mechanism_sources', [])]
    overlay = local.get('interface_overlay')
    return tuple(str(Path(p).resolve()) for p in sources), str(Path(overlay).resolve()) if overlay else None


@lru_cache(maxsize=8192)
def editor_input_digest(path, stamp):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def editor_context_signature(state, member):
    def digest(path):
        try:
            return str(path), editor_input_digest(str(path), file_stamp(path))
        except FileNotFoundError:
            return str(path), 'missing'

    static, overlay = declared_editor_inputs(state, member)
    editor_files = sorted([*(ROOT / 'scripts').glob('law_semantic_*.jl'),
                           *(ROOT / 'src').glob('law_semantic*.jl')])
    if member.get('feedback', {}).get('input_family') == 'semantic_graph':
        editor_files.extend(sorted((ROOT / 'scripts').glob('law_native_*.jl')))
        editor_files.extend(sorted((ROOT / 'src').glob('law_native_*.jl')))
        base = evidence_toml(Path(member['input']))['semantic_graph']['base_config']
        editor_files.append(Path(member['input']).parent / base)
    library_path = state.get('model_library_dir')
    published = sorted(Path(library_path).rglob('*.toml')) if library_path else []
    return digest_json({
        'input': digest(member['input']), 'result': digest(member['result_path']),
        'static_sources': [digest(p) for p in static], 'overlay': digest(overlay) if overlay else None,
        'editor_sources': [digest(p) for p in editor_files], 'published_models': [digest(p) for p in published],
        'inherited_sources': [digest(p) for p in os.environ.get('FUSIONCONCEPT_MECHANISM_SOURCES', '').split(os.pathsep)
                              if p and not static and not state['config'].get('dynamic_mechanism_sources')],
        'exclusive_effect_sets': exclusive_mechanism_effect_sets(state['config']),
    })


def eligible_generation_members(state, donor_options):
    population = [m for m in state['population'] if not m.get('replica_of')]
    excluded = {}
    for row in state['records']:
        details = row.get('details')
        if isinstance(details, dict) and (details.get('code') == 'no_legal_semantic_edit' or
                (state['config'].get('dynamic_mechanism_sources') and details.get('code') in MODEL_GAPS
                 and not Path(row.get('input_path', '')).is_file())):
            excluded[row['parent']] = (row.get('publication_count'), row.get('donor_signature', ''),
                                       row.get('editor_context_signature'))
    publications = sum(item.get('model_publication_status')=='published_validated'
                       for row in state['records'] for item in [row]+row.get('rejected_gaps', []))
    if all(version[0] != publications for version in excluded.values()):
        return population, publications
    reopened = {first['id'] for _, first, _ in transfer_crossover_candidates(state)}
    def current_exclusion(member):
        previous = excluded.get(member['id'])
        if previous is None or previous[:2] != (publications, donor_options(member)[1]):
            return False
        return previous[2] is not None and previous[2] == editor_context_signature(state, member)
    return [m for m in population if m['id'] in reopened or not current_exclusion(m)], publications


def consume_edit_selection(state, row, child):
    receipt = child.with_suffix('.selection.toml')
    if not receipt.is_file():
        return
    row['operation_selection'] = read_toml(receipt)
    extension = row['operation_selection'].get('extension')
    if not extension:
        return
    row['operation'] = extension['operation']
    if 'co_parent' in extension:
        row.update(co_parent=extension['co_parent'], common_ancestor=extension['common_ancestor'],
                   depth=max(row['depth'], extension['co_parent_depth']+1))
        pairs = state.setdefault('crossover_pairs', [])
        pair = [row['parent'], row['co_parent']]
        if pair not in pairs:
            pairs.append(pair)


SCENARIO_EDITS = {'rigid_translation_with_uniform_carrier', 'prescribed_cell_velocity_scale',
                  'prescribed_uniform_boundary_scale'}

# Catalogs and instance receipts guide subsequent edits. The installed stores,
# processes, bindings and resources themselves are in the executable sections.
EDITOR_METADATA_KEYS = {'mechanism_sources', 'mechanism_subgraphs', 'mechanism_conditions',
                        'component_catalog', 'component_instances'}


@lru_cache(maxsize=512)
def declared_design_key(path):
    raw = copy.deepcopy(read_toml(path))
    raw.pop('candidate', None)
    for key in EDITOR_METADATA_KEYS | {'model_id', 'physical_task'}:
        raw['semantic'].pop(key, None)
    return digest_json(raw)


def replacement_physical_declaration(raw, aliases):
    """Compare the active declarations under the replacement serializer's mapping."""
    def normalize(value):
        if isinstance(value, dict):
            return {aliases.get(k, k): normalize(item) for k, item in value.items()}
        if isinstance(value, list):
            rows = [normalize(item) for item in value]
            if all(isinstance(item, dict) and 'id' in item for item in rows):
                return sorted(rows, key=lambda item: item['id'])
            if all(isinstance(item, dict) and 'store' in item and 'coefficient' in item for item in rows):
                return sorted(rows, key=lambda item: (item['store'], item['coefficient']))
            return rows
        if isinstance(value, str):
            prefix, sep, target = value.partition(':')
            if value in aliases:
                return aliases[value]
            if sep and target in aliases:
                return prefix + sep + aliases[target]
        return value

    def references(value):
        if isinstance(value, dict):
            for item in value.values():
                yield from references(item)
        elif isinstance(value, list):
            for item in value:
                yield from references(item)
        elif isinstance(value, str):
            yield value
            yield value.partition(':')[-1]

    sem = raw['semantic']
    excluded = EDITOR_METADATA_KEYS | {'model_id', 'physical_task', 'constraints', 'closures', 'regions'}
    active = normalize({name: value for name, value in sem.items() if name not in excluded and value != []})
    region_refs = set(references(active))
    active['regions'] = [region for region in normalize(sem.get('regions', [])) if region['id'] in region_refs]
    # The legacy guards and pinned closures participate in executed formulas.
    task = sem.get('physical_task', {})
    active['runtime_contract'] = normalize({key: task[key] for key in
        ('legacy_runtime_guards', 'legacy_selected_closures') if task.get(key)})
    return active, normalize({name: value for name, value in raw.items() if name not in ('candidate', 'semantic')})


@lru_cache(maxsize=128)
def historical_replacement_signature(report_path, result_path):
    decision = read_toml(report_path)
    if decision.get('rule') != 'typed_mechanism_replacement':
        return None
    raw = read_toml(result_path).get('input_declaration_snapshot')
    if not isinstance(raw, dict) or 'semantic' not in raw:
        return None
    names = {**decision.get('member_names', {}), **decision.get('donor_region_names', {})}
    declaration = replacement_physical_declaration(raw, {new: original for original, new in names.items()})
    return replacement_executable_signature(declaration)


def lineage_replacement_aliases(records):
    """Track serialized names across successive replacements in the lineage."""
    by_member = {}
    for row in records:
        aliases = by_member.get(row['parent'], {})
        decision = row.get('decision', {})
        if decision.get('rule') == 'typed_mechanism_replacement':
            names = {**decision.get('member_names', {}), **(decision.get('donor_region_names') or {})}
            aliases = {**aliases, **{new: aliases.get(old, old) for old, new in names.items()}}
        by_member[row['id']] = aliases
        if row.get('new_group_seed'):
            by_member[row['new_group_seed']] = aliases
    return by_member


@lru_cache(maxsize=2048)
def replacement_design_signature(path, aliases):
    declaration = replacement_physical_declaration(read_toml(path), dict(aliases))
    return replacement_executable_signature(declaration)


def replacement_executable_signature(declaration):
    """Compare executed expressions independently of old aliases and unused parameters."""
    raw, outer = declaration
    if any(raw.get(key) for key in ('algebraic_relations', 'residual_relations', 'derived_relations')):
        return digest_json(declaration)
    try:
        parameters = {row['id']: {k: v for k, v in row.items() if k != 'id'} for row in raw.get('parameters', [])}
        computed = {row['id']: row for row in raw.get('computed_processes', [])}

        @lru_cache(maxsize=None)
        def binding(reference):
            prefix, _, identifier = reference.partition(':')
            if prefix == 'parameter':
                return [prefix, parameters[identifier]]
            if prefix == 'process' and identifier in computed:
                return [prefix, process(computed[identifier])]
            return reference

        def process(row):
            inputs = row.get('inputs', {})
            body = row.get('expression')

            @lru_cache(maxsize=None)
            def node(key):
                if key.startswith('$'):
                    return binding(inputs[key[1:]])
                definition = body['nodes'][key]
                return {**{k: v for k, v in definition.items() if k != 'args'},
                        'args': [node(arg) for arg in definition.get('args', [])]}

            record = {k: v for k, v in row.items() if k not in ('id', 'expression', 'inputs', 'model_error')}
            if 'contributions' in record:
                # The Julia compiler stores every conservative contribution as Float64.
                record['contributions'] = [{**entry, 'coefficient': float(entry['coefficient'])}
                                           for entry in record['contributions']]
            if body:
                record['expression'] = node(body['root'])
            else:
                record['inputs'] = {port: binding(value) for port, value in inputs.items()}
            return record

        payload = {k: v for k, v in raw.items() if k not in ('parameters', 'computed_processes', 'conserved_processes')}
        payload['computed_processes'] = sorted(digest_json(process(row)) for row in computed.values())
        payload['conserved_processes'] = sorted(digest_json(process(row)) for row in raw.get('conserved_processes', []))
        return digest_json((payload, outer))
    except (KeyError, TypeError, ValueError, RecursionError):
        return digest_json(declaration)


def replacement_replica(state, row):
    decision = row.get('decision', {})
    if (not state['config'].get('valid_offspring_target') or
            decision.get('rule') != 'typed_mechanism_replacement' or not decision.get('member_names')):
        return None
    source = decision.get('donor_input')
    donor = next((m for m in state['population'] if m['input'] == source), None)
    parent = next((m for m in state['population'] if m['id'] == row['parent']), None)
    if donor is None and parent is None:
        return None
    child_raw = read_toml(row['input_path'])
    aliases = {alias: original for original, alias in decision['member_names'].items()}
    regions = decision.get('donor_region_names')
    if regions is None:
        # Older edit receipts recorded members but omitted generated region names.
        donor_raw = read_toml(source) if source and Path(source).is_file() else {}
        donor_regions = {r['id'] for r in donor_raw.get('semantic', {}).get('regions', [])}
        regions = {r['id'][len('mechanism_'):]: r['id'] for r in child_raw['semantic'].get('regions', [])
                   if r['id'].startswith('mechanism_') and r['id'][len('mechanism_'):] in donor_regions}
    aliases.update({alias: original for original, alias in regions.items()})
    aliases_by_member = lineage_replacement_aliases(state['records'])
    inherited = aliases_by_member.get(row['parent'], {})
    child = replacement_physical_declaration(child_raw, {
        **inherited, **{new: inherited.get(old, old) for new, old in aliases.items()}})
    signature = replacement_executable_signature(child)
    roots = [member for member in state['population'] if member['group'] == row.get('group') and member['depth'] == 0]
    for member in (parent, donor, *roots):
        if member is None:
            continue
        member_aliases = tuple(sorted(aliases_by_member.get(member['id'], {}).items()))
        if replacement_design_signature(member['input'], member_aliases) == signature:
            row['duplicate_of_member'] = member['id']
            row['design_identity_basis'] = 'identical executed equations and bindings to an evaluated root, parent or donor'
            return member['id']
    for historical in state.get('external_evaluated_structures', []):
        prior_signature = historical_replacement_signature(historical['report'], historical['result'])
        if prior_signature == signature:
            duplicate = 'historical:' + structural_digest(historical['structure'])
            row['duplicate_of_member'] = duplicate
            row['design_identity_basis'] = 'identical executed equations and bindings to a frozen prior replacement'
            return duplicate
    for prior in state['records']:
        if prior['id'] == row['id']:
            break
        if not prior.get('valid_offspring') or prior.get('group') != row.get('group'):
            continue
        aliases_prior = tuple(sorted(aliases_by_member.get(prior['id'], {}).items()))
        if replacement_design_signature(prior['input_path'], aliases_prior) == signature:
            row['duplicate_of_member'] = prior['id']
            row['design_identity_basis'] = 'identical active declarations to an earlier formal offspring after lineage normalization'
            return prior['id']
    return None


def reconcile_replacement_replicas(state):
    for row in state['records']:
        key = row.get('valid_offspring')
        if not key or not replacement_replica(state, row):
            continue
        prior = state['valid_offspring'].pop(key)
        row.pop('valid_offspring')
        row['design_change'] = 'duplicate_design'
        row['status_before_design_reclassification'] = row['status']
        row['status'] = 'computed_duplicate_design'
        duplicate_member = row.get('new_group_seed', row['id'])
        for member in state['population']:
            if member['id'] == duplicate_member:
                member['replica_of'] = row['duplicate_of_member']
        state.setdefault('design_reclassifications', []).append({
            'record': row['id'], 'former_credit': prior, 'duplicate_of': row['duplicate_of_member'],
            'basis': row['design_identity_basis']})


def derived_task_group(state, row):
    decision = row['decision']
    scope = 'changed declared external services, boundary or resources are isolated from the parent task'
    if decision.get('component'):
        origin = 'component_assembly'
        scope = 'component assembly changed the distribution of initial resources or the declared physical task'
    elif decision.get('rule') == 'rigid_translation_with_uniform_carrier':
        origin = 'rigid_translation'
    else:
        origin = 'prescribed_scenario'
    number = 1 + sum(x.get('origin') == origin for x in state.get('added_task_groups', []))
    return origin, f"{origin.replace('_', '-')}-{number}", scope


def component_execution_declaration(raw):
    semantic = {name: value for name, value in raw['semantic'].items()
                if name not in EDITOR_METADATA_KEYS and name != 'model_id'}
    outer = {name: value for name, value in raw.items() if name not in ('candidate', 'semantic')}
    return digest_json((semantic, outer))


@lru_cache(maxsize=512)
def saved_component_declaration(path, stamp):
    return component_execution_declaration(read_toml(path))


def component_replica(state, row):
    """Find the same executed assembly and task reached in a different edit order."""
    decision = row.get('decision', {})
    key = decision.get('component_effective_structure')
    if not key:
        return None
    # A stock split creates a comparison group for its initial distribution.
    # Such groups can converge to the same assembly. Other task changes start
    # a new scope; comparable Q rankings keep their own original groups.
    scopes = {}
    for prior in state['records']:
        if prior['id'] == row['id']:
            break
        if prior.get('new_group') and prior.get('decision', {}).get('component'):
            scopes[prior['new_group']] = scopes.get(prior['group'], prior['group'])
    scope = scopes.get(row['group'], row['group'])
    row['component_comparison_group'] = scope
    raw_key = structural_digest(decision['child_structure'])

    def same_archived_input(path):
        child = row.get('input_path')
        return (child and path and Path(path).is_file() and
                saved_component_declaration(child, file_stamp(child)) == saved_component_declaration(path, file_stamp(path)))

    if key == decision.get('parent_component_effective_structure'):
        duplicate = row['parent']
    else:
        duplicate = None
        for prior in state['records']:
            if prior['id'] == row['id']:
                break
            if scopes.get(prior.get('group'), prior.get('group')) != scope:
                continue
            detail = prior.get('decision', {})
            if key == detail.get('parent_component_effective_structure'):
                duplicate = prior['parent']
                break
            previous_key = detail.get('component_effective_structure')
            if key == previous_key or (not previous_key and structural_digest(detail.get('child_structure')) == raw_key
                                       and same_archived_input(prior.get('input_path'))):
                duplicate = prior.get('duplicate_of_member', prior.get('new_group_seed', prior['id']))
                break
        if duplicate is None and raw_key in state.get('root_structures', []):
            duplicate = next((m['id'] for m in state['population'] if m['depth'] == 0 and
                              scopes.get(m['group'], m['group']) == scope and same_archived_input(m['input'])), None)
        historical = state.get('external_evaluated_structures', [])
        for previous in historical:
            if duplicate is not None:
                break
            if key == previous.get('component_effective_structure'):
                duplicate = 'historical:' + key
            elif structural_digest(previous['structure']) == raw_key:
                archived = evidence_toml(Path(previous['result'])).get('input_declaration_snapshot', {})
                if 'semantic' in archived and component_execution_declaration(archived) == saved_component_declaration(
                        row['input_path'], file_stamp(row['input_path'])):
                    duplicate = 'historical:' + raw_key
        if (duplicate is None and raw_key in state.get('historical_structures', [])
                and not any(structural_digest(item['structure']) == raw_key for item in historical)):
            # Explicit graph-only exclusions in a frozen index predate full task keys.
            row['duplicate_of_member'] = 'historical:' + raw_key
            row['design_identity_basis'] = 'exact executed graph in the frozen historical structure index'
            return row['duplicate_of_member']
    if duplicate is not None:
        row['duplicate_of_member'] = duplicate
        row['design_identity_basis'] = 'identical normalized component graph and physical task in the same assembly search'
    return duplicate


def duplicate_proposal(state, row):
    decision = row['decision']
    if decision.get('component_effective_structure'):
        return bool(component_replica(state, row))
    if diagnostic_objective(state, row.get('group')):
        key = decision['child_structure']
        return (key == decision['parent_structure'] or any(
            r.get('group') == row['group'] and key in (r.get('decision', {}).get('child_structure'),
                                                       r.get('decision', {}).get('parent_structure'))
            for r in state['records'][:-1]))
    key = decision['child_structure']
    prior = [r for r in state['records'][:-1] if not diagnostic_objective(state, r.get('group'))]
    visited = {r.get('decision', {}).get('child_structure') for r in prior}
    visited.update(r.get('decision', {}).get('parent_structure') for r in prior)
    visited.update(x['structure'] for x in state.get('external_evaluated_structures', []))
    return (key == decision['parent_structure'] or key in visited or
            campaign_known_structure(state, key) or replacement_replica(state, row))


def campaign_offspring(state, row, result, feedback_result, *, recomputed=False):
    if not state['config'].get('valid_offspring_target') or row.get('valid_offspring'):
        return
    decision = row.get('decision', {})
    rule = decision.get('rule')
    if not rule or row.get('generation', 0) < 1:
        return
    donor = row.get('eligible_mechanism_donors', {}).get(decision.get('donor_input'))
    if donor:
        row['mechanism_donor'] = donor
    if rule in SCENARIO_EDITS:
        row['design_change'] = 'external_scenario'
        return
    data = read_toml(result)
    ref = data.get('semantic_reference', {})
    if (ref.get('capabilities', {}).get('full_evaluation', {}).get('status') != 'computed_for_declared_task'
            or feedback_result['result'] not in ('met', 'not_met', 'borderline')
            or any(x['status'] not in ('computed', 'not_applicable_or_not_declared')
                   for x in feedback_result['window_stability'].values())):
        row['design_change'] = 'incomplete_common_evaluation'
        return
    structure = (data.get('semantic_compilation', {}).get('search_design_key') if recomputed else
                 structural_digest(decision.get('child_structure')))
    if not structure or structure == structural_digest(decision.get('parent_structure')):
        row['design_change'] = 'unverified_design_change'
        return
    design = declared_design_key(row['input_path'])
    ledger = state.setdefault('valid_offspring', {})
    component_key = decision.get('component_effective_structure')
    if component_key:
        duplicate = component_replica(state, row)
        structure = digest_json((row['component_comparison_group'], component_key))
        duplicate = duplicate or structure in ledger
    else:
        duplicate = (structure in state.get('root_structures', []) or structure in state.get('historical_structures', [])
                     or structure in ledger or design in state.get('root_designs', [])
                     or any(entry['design'] == design for entry in ledger.values()))
    if duplicate:
        row['design_change'] = 'duplicate_design'
        return
    row['design_change'] = 'design_parameter' if rule == 'scale_declared_geometry_parameter' else 'structure'
    row['valid_offspring'] = structure
    ledger[structure] = {'id': row['id'], 'result': str(result), 'design': design,
                         'change': row['design_change'], 'initial_root': row.get('initial_root'),
                         'group': row.get('new_group', row.get('model_recompute_group', row['group']))}
    if component_key:
        ledger[structure].update(component_effective_structure=component_key,
                                 component_comparison_group=row['component_comparison_group'])


def structural_digest(key):
    if not key:
        return None
    if key.startswith('sha256:'):
        return key.removeprefix('sha256:')
    return hashlib.sha256(key.encode()).hexdigest()


def comparison_signature(value):
    """Keep a compact change detector while retaining full comparison events."""
    return 'sha256:' + structural_digest(value)


def search_decision(state, decision):
    details = read_toml(decision)
    if state['config'].get('valid_offspring_target'):
        for key in ('parent_structure', 'child_structure'):
            if key in details:
                details[key] = 'sha256:' + structural_digest(details[key])
    return details


def campaign_known_structure(state, key):
    digest = structural_digest(key)
    return (digest in state.get('root_structures', []) or digest in state.get('historical_structures', [])
            or digest in state.get('valid_offspring', {}))


def campaign_summary(state, run_dir):
    count = len(state.get('valid_offspring', {}))
    rows = state['records']
    items = [item for row in rows for item in [row] + row.get('rejected_gaps', [])]
    relation = [{k: row.get(k) for k in ('id', 'parent', 'initial_root', 'mechanism_donor', 'co_parent',
                                         'new_group_seed', 'design_change', 'status')}
                for row in items if row.get('mechanism_donor') or row.get('co_parent')]
    groups = {}
    for member in state['population']:
        fb = member['feedback']
        groups.setdefault(member['group'], []).append({
            'id': member['id'], 'physical_result': fb['result'], 'objective_metric': fb['objective_metric'],
            'objective_value': fb['objective_value'], 'constraints': fb['metrics'],
            'stability': fb['window_stability'], 'result_file': member['result_path']})
    summary = {
        'valid_unique_offspring_count': count, 'status': state['status'], 'proposals': state['counter'],
        'numeric_s': state['numeric_s'], 'deadline_unix': state['wall_deadline_unix'],
        'valid_per_compute_hour': count * 3600 / max(state['numeric_s'], 1e-9),
        'proposal_outcomes': Counter(row['status'] for row in rows),
        'root_visits': {m['id']: m['visits'] for m in state['population'] if m['id'] == m.get('initial_root')},
        'edits': Counter(row.get('decision', {}).get('rule', 'unknown') for row in items),
        'layers': Counter(row.get('decision', {}).get('layer', 'unknown') for row in items),
        'design_changes': Counter(row.get('design_change', 'unclassified') for row in items),
        'reference_status': Counter(row['reference_status'] for row in items if 'reference_status' in row),
        'model_recompute_status': Counter(row['model_recompute_status'] for row in items if 'model_recompute_status' in row),
        'model_error_cases': Counter(case['status'] for work in state.get('model_error_work', {}).values()
                                     for case in work['cases']),
        'cross_lineage': relation, 'task_group_results': groups, 'pending': state.get('pending'),
        'comparison_by_group': {row['group']: row['comparison_status']
                                for row in state.get('comparison_events', [])},
    }
    ledger = run_dir / 'dispatch_register.md'
    times = Counter()
    if ledger.exists():
        for line in ledger.read_text(encoding='utf8').splitlines():
            columns = line.split('|')
            if len(columns) == 5:
                try:
                    times[columns[1].strip().split()[0]] += float(columns[3])
                except (ValueError, IndexError):
                    continue
    summary['dispatch_seconds_by_kind'] = times
    if state['config'].get('compute_shares'):
        summary['compute_allocation'] = compute_policy.summarize(state)
    if state['config'].get('diagnostic_objectives'):
        summary['diagnostic_offspring_count'] = state.get('diagnostic_offspring_count', 0)
        summary['diagnostic_offspring_with_gaps_count'] = state.get('diagnostic_offspring_with_gaps_count', 0)
        summary['valid_offspring_account_enabled'] = bool(state['config'].get('valid_offspring_target'))
    label = f'milestone-{count:04d}' if state['status'] == 'running' else 'campaign-summary'
    dest = run_dir / (label + '.json')
    tmp = dest.with_suffix('.tmp')
    tmp.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf8')
    replace_with_retry(tmp, dest)


def refresh_campaign_members(state):
    """Resolve initial-lineage ownership through generated task-group aliases."""
    aliases = {row['seed']: row['parent'] for row in state.get('added_task_groups', []) if row.get('parent')}
    parents = {row['id']: row['parent'] for row in state['records']}
    parents.update(aliases)
    roots = {}

    def initial_root(ident):
        while ident in parents and ident not in roots:
            ident = parents[ident]
        return roots.get(ident, ident)

    for member in state['population']:
        ident = member['id']
        if 'initial_root' not in member:
            member['initial_root'] = initial_root(ident)
        roots[ident] = member['initial_root']


def register_campaign_root(state, member):
    if member['feedback'].get('result') == 'diagnostic_only':
        member['initial_root'] = member['id']
        return
    if not state['config'].get('valid_offspring_target'):
        return
    data = read_toml(member['result_path'])
    run = data['run']
    source = Path(member['input'])
    frozen = state['config'].get('relocated_seed_evidence', {}).get(member['group'])
    if (Path(run['config_path']).resolve() != source.resolve()
            and not verified_relocated_seed(source, member['result_path'], read_toml(source), data, frozen)):
        raise RuntimeError('root input differs from its saved evaluation input')
    ref = data['semantic_reference']
    if (ref['capabilities']['full_evaluation']['status'] != 'computed_for_declared_task'
            or ref['result_status'] not in ('met', 'not_met', 'borderline')
            or any(x['status'] not in ('computed', 'not_applicable_or_not_declared')
                   for x in member['feedback']['window_stability'].values())):
        raise RuntimeError('campaign root lacks required common evaluation evidence')
    key = data['semantic_compilation'].get('search_design_key')
    if not key:
        raise RuntimeError('campaign root must have its verified compiled design key')
    structures = state.setdefault('root_structures', [])
    designs = state.setdefault('root_designs', [])
    design = declared_design_key(member['input'])
    if key in structures or design in designs:
        raise RuntimeError('campaign root repeats an existing design')
    structures.append(key)
    designs.append(design)
    member['initial_root'] = member['id']


def run_l5_stage7_handoff(args, config, run_dir):
    mode = args.l5_backend or config.get('l5_backend', 'off')
    if mode == 'off':
        return
    if mode not in ('auto', 'local', 'hpc'):
        raise ValueError(f'unknown L5 backend mode: {mode}')
    stage6 = args.l5_checkpoint or config.get('l5_checkpoint')
    if stage6 is None and (run_dir / 'mission.toml').is_file():
        stage6 = run_dir
    if stage6 is None:
        if mode == 'auto':
            return
        raise ValueError('L5 verification needs a shell discovery checkpoint (--l5-checkpoint)')
    source = Path(stage6).resolve()
    if not all((source / file).is_file() for file in ('mission.toml', 'summary.toml')):
        raise ValueError(f'L5 verification checkpoint is incomplete: {source}')
    output = run_dir / 'l5-stage7'
    if (output / 'report.md').is_file():
        return
    staging = args.l5_staged_cards or config.get('l5_staged_cards')
    drafts = Path(staging).resolve() if staging else run_dir / 'l5-stage7-drafts'
    if not staging:
        drafts.mkdir(exist_ok=True)
    command = [*JULIA, 'scripts/run_stage7_model_library.jl', 'run', str(source),
               str(drafts), str(output), f'--l5-backend={mode}']
    completed = subprocess.run(command, cwd=ROOT, check=False)
    if completed.returncode and not (output / 'report.md').is_file():
        raise subprocess.CalledProcessError(completed.returncode, command)


def main():
    global _FEEDBACK_SECONDS
    parser = argparse.ArgumentParser()
    parser.add_argument('--config')
    parser.add_argument('--shell-search', help='bounded shell campaign TOML with private worker pools')
    parser.add_argument('--run-dir', required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--l5-backend', choices=('off', 'auto', 'local', 'hpc'))
    parser.add_argument('--l5-checkpoint', help='Stage 6 shell discovery checkpoint for L5 verification')
    parser.add_argument('--l5-staged-cards', help='optional additional drafts for the Stage 7 admission round')
    parser.add_argument('--initialize-only', action='store_true',
                        help='create or update a checkpoint, validate its members, and exit before search')
    parser.add_argument('--settle-only',action='store_true')
    parser.add_argument('--pre-meter-feedback-allowance-s',type=float)
    parser.add_argument('--shared-used-s',type=float,
                        help='reconcile the actual shared computation total before resuming')
    parser.add_argument('--stop-after-generation', type=int)
    parser.add_argument('--launcher-start', type=float, default=None)
    parser.add_argument('--extend-generations', type=int)
    parser.add_argument('--no-generation-limit', action='store_true',
                        help='remove an inherited generation limit when resuming')
    parser.add_argument('--extend-proposals', type=int)
    parser.add_argument('--add-seed-input')
    parser.add_argument('--add-seed-result')
    parser.add_argument('--add-seed-group')
    parser.add_argument('--add-comparable-seed',action='store_true',
                        help='add another root to an existing task group only with a verified uncertainty comparison report')
    parser.add_argument('--credible-comparison-report')
    parser.add_argument('--update-comparison-report', help='revalidate and attach propagation evidence for the current evaluated population')
    parser.add_argument('--update-comparison-group')
    parser.add_argument('--exclude-seed-edit-report')
    parser.add_argument('--exclude-seed-evaluation')
    parser.add_argument('--adopt-input')
    parser.add_argument('--adopt-result')
    parser.add_argument('--adopt-decision')
    parser.add_argument('--adopt-verification')
    parser.add_argument('--adopt-parent')
    parser.add_argument('--known-structure-report',action='append',default=[])
    parser.add_argument('--known-structure-result',action='append',default=[])
    parser.add_argument('--spectral-alpha-reference-dir',
                        help='freeze an independent spectral quadrature reference for selected alpha model gaps')
    args = parser.parse_args()
    if args.shell_search is not None:
        raise SystemExit(run_shell_search(sys.argv[1:]))
    launcher_elapsed = max(0., time.time() - args.launcher_start) if args.launcher_start is not None else None
    run_dir = Path(args.run_dir).resolve()
    if args.resume:
        if not run_dir.is_dir():
            raise RuntimeError(f'cannot resume missing run directory: {run_dir}')
    else:
        if not args.config or run_dir.exists():
            raise RuntimeError('new run needs a config and a previously unused run directory')
        run_dir.mkdir(parents=True, exist_ok=False)
    acquire_checkpoint_owner(run_dir)
    checkpoint = run_dir / 'checkpoint.json'
    if args.resume:
        recover_atomic_checkpoint(checkpoint)
        state = json.loads(checkpoint.read_text(encoding='utf8'))
        if state['config'].get('valid_offspring_target'):
            signatures = state.get('last_dynamic_comparison_signatures', {})
            for group, value in signatures.items():
                signatures[group] = comparison_signature(value)
        task = settle_pending(state, checkpoint, run_dir)
        if task:
            state['interrupted'].append(task)
        reconcile_model_error_work(state, run_dir)
        reconcile_fusion_refinements(state, run_dir)
        for record in state['records']:
            for item in [record] + record.get('rejected_gaps', []):
                if item.get('reference_status') == 'running':
                    reconcile_reference_attempt(item)
                if item.get('model_stage_status') == 'running':
                    reconcile_model_work(item,'stage')
                if item.get('model_validation_status') == 'running':
                    reconcile_model_work(item,'validation')
                if item.get('model_publication_status') == 'running' and item.get('model_kind') not in ('typed_expression','corrected_fv'):
                    reconcile_model_publication(item,state,run_dir)
        # Reconcile the one in-flight record even if interruption happened
        # after the worker settled and before the record was finalized.
        if state['records'] and state['records'][-1]['status'] in ('editing', 'evaluating'):
            row = state['records'][-1]
            ident = row['id']
            child = run_dir / (ident + '.toml')
            decision = run_dir / (ident + '.decision.toml')
            result = run_dir / (ident + '-evaluation') / 'result.toml'
            row['input_path']=str(child)
            row['result_path']=str(result)
            consume_edit_selection(state, row, child)
            group=row.get('group','group-1')
            fb = task_feedback(state, group, child, result, measurement_only=True) if result.exists() else None
            if row['status'] == 'evaluating' and fb is not None:
                root=next(m for m in state['population'] if m['depth']==0 and m.get('group','group-1')==group)
                base=task_feedback(state, group, root['input'], root['result_path'])
                if base is None:
                    raise RuntimeError('task seed is no longer a complete applicable evaluation')
                record_fusion_scope_change(row, base, fb)
                root_solver=read_toml(root['result_path']).get('solver',{})
                actual_solver=read_toml(result).get('solver',{})
                if not same_solver_contract(actual_solver,root_solver):
                    row.update(status='computed_unranked_numerical_contract',result=fb['result'],
                               details='reconciled solver contract differs from the task root')
                elif fb['result'] == 'diagnostic_only':
                    record_diagnostic_child(state, row, fb, base, child, result)
                    state['slot'] += 1
                elif (not comparable_member_inventory(state,group,fb,base) and
                      row.get('operation')!='automatic_recovery' and
                      not row.get('fusion_task_scope_changed') and
                      row.get('decision',{}).get('task_scope')!='new_task_group' and
                      row.get('decision',{}).get('rule')!='rigid_translation_with_uniform_carrier'):
                    row.update(status='computed_unranked_initial_inventory', result=fb['result'], feedback=fb)
                elif row.get('operation')=='automatic_recovery':
                    if row.get('decision',{}).get('rule')!='insert_ideal_carnot_recovery':
                        raise RuntimeError('recovered task lacks its actual typed recovery mechanism')
                    number=1+sum(x.get('origin')=='automatic_recovery' for x in state.get('added_task_groups',[]))
                    new_group=f'auto-recovery-{number}'
                    if any(m.get('group')==new_group for m in state['population']):
                        raise RuntimeError('automatic recovery group already exists during reconciliation')
                    seed_id='seed-'+str(1+sum(m['depth']==0 for m in state['population']))
                    state['population'].append({'id':seed_id,'input':str(child),'result_path':str(result),
                        'feedback':fb,'depth':0,'visits':0,'group':new_group})
                    state.setdefault('added_task_groups',[]).append({'group':new_group,'seed':seed_id,'input':str(child),
                        'result':str(result),'at_unix':time.time(),'origin':'automatic_recovery',
                        'parent':row['parent'],'generated_record':row['id'],
                        'scope':'new ideal mechanism assumptions are isolated from the parent task'})
                    row.update(status='computed_new_task_group',result=fb['result'],feedback=fb,
                               new_group=new_group,new_group_seed=seed_id,result_path=str(result))
                    state['slot'] += 1
                    parent=next(m for m in state['population'] if m['id']==row['parent'])
                    row['cross_task_credible_comparison']=comparison_after_task_change(parent,child,result,row['id'])
                elif (row.get('decision',{}).get('rule')=='rigid_translation_with_uniform_carrier' or
                      row.get('decision',{}).get('task_scope')=='new_task_group' or
                      row.get('fusion_task_scope_changed')):
                    origin,new_group,scope=derived_task_group(state,row)
                    if any(m.get('group')==new_group for m in state['population']):
                        raise RuntimeError(f'{new_group} already exists during reconciliation')
                    seed_id='seed-'+str(1+sum(m['depth']==0 for m in state['population']))
                    state['population'].append({'id':seed_id,'input':str(child),'result_path':str(result),
                        'feedback':fb,'depth':0,'visits':0,'group':new_group})
                    state.setdefault('added_task_groups',[]).append({'group':new_group,'seed':seed_id,'input':str(child),
                        'result':str(result),'at_unix':time.time(),'origin':origin,
                        'parent':row['parent'],'generated_record':row['id'],
                        'scope':scope})
                    row.update(status='computed_new_task_group',result=fb['result'],feedback=fb,
                               new_group=new_group,new_group_seed=seed_id,result_path=str(result))
                    state['slot'] += 1
                    parent=next(m for m in state['population'] if m['id']==row['parent'])
                    row['cross_task_credible_comparison']=comparison_after_task_change(parent,child,result,row['id'])
                else:
                    roots=[m['feedback']['confidence_scope'] for m in state['population']
                           if m.get('group','group-1')==group and m['depth']==0]
                    row.update(status='computed', result=fb['result'], feedback=fb)
                    if fb['confidence_scope'] not in roots:
                        row['model_scope_note']='different from task roots; comparison must retain model uncertainty'
                    state['population'].append({'id': ident, 'input': str(child), 'result_path': str(result),
                                                'feedback': fb, 'depth': row['depth'], 'visits': 0,'group':group})
                    state['slot'] += 1
            elif row['status'] == 'editing' and child.exists() and decision.exists():
                # Reconcile either a completed edit or a persisted assembly gap.
                details = search_decision(state, decision)
                if 'rule' in details:
                    row['decision'] = details
                    row['status'] = 'generated'
                elif details.get('code') in MODEL_GAPS:
                    row.update(status='model_gap', details=details)
                    if isinstance(details.get('operation'), dict):
                        row['decision'] = details['operation']
                else:
                    row['status'] = 'interrupted_incomplete'
            else:
                row['status'] = 'interrupted_incomplete'
            if row['status'] in ('computed', 'computed_new_task_group', 'computed_unranked_initial_inventory'):
                campaign_offspring(state, row, result, fb)
        if state['config'].get('valid_offspring_target') and not state.get('replacement_replica_audit_complete'):
            reconcile_replacement_replicas(state)
            state['replacement_replica_audit_complete'] = True
        save(checkpoint, state)
        if args.settle_only:
            state['status']='natural_checkpoint'
            save(checkpoint,state)
            return
    else:
        if args.settle_only:
            raise RuntimeError('settle-only requires an existing checkpoint')
        cfg = read_toml(args.config)['search']
        compute_policy.validate_config(cfg)
        exclusive_mechanism_effect_sets(cfg)
        root_coverage = cfg.get('root_edit_coverage', 0)
        if type(root_coverage) is not int or root_coverage < 0:
            raise ValueError('root_edit_coverage must be a nonnegative integer')
        seed_input = str(Path(cfg['seed_input']).resolve())
        if ('seed_result' in cfg) == ('seed_solve' in cfg):
            raise ValueError('search needs exactly one of seed_result or seed_solve')
        if 'seed_solve' in cfg:
            solve = cfg['seed_solve']
            if (not isinstance(solve, dict) or set(solve) != {'dt_s', 'steps', 'tolerance'} or
                    type(solve['steps']) is not int or solve['steps'] < 1 or
                    any(type(solve[k]) not in (int, float) or not math.isfinite(solve[k]) or solve[k] <= 0
                        for k in ('dt_s', 'tolerance'))):
                raise ValueError('seed_solve needs positive dt_s, steps and tolerance')
            seed_dir = run_dir / 'seed-evaluation'
            seed_budget_s = (float(cfg['numeric_limit_s']) - float(cfg.get('prior_numeric_s') or 0.0)
                             if cfg.get('numeric_limit_s') is not None else math.inf)
            limit = min(float(cfg.get('task_limit_s', math.inf)), seed_budget_s)
            if not limit > 0:
                raise RuntimeError('seed solve has no remaining computation budget')
            started = time.monotonic()
            with (run_dir / 'seed-evaluation.log').open('w', encoding='utf8') as log:
                subprocess.run([*JULIA, 'scripts/run.jl', '--semantic-input', seed_input,
                                '--run-dir', str(seed_dir), '--solve', 'implicit',
                                '--dt', str(solve['dt_s']), '--steps', str(solve['steps']),
                                '--tol', str(solve['tolerance'])],
                               cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True,
                               timeout=limit if math.isfinite(limit) else None)
            cfg['prior_numeric_s'] = float(cfg.get('prior_numeric_s') or 0.0) + time.monotonic() - started
            seed_result = str(seed_dir / 'result.toml')
        else:
            seed_result = str(Path(cfg['seed_result']).resolve())
        diagnostics = cfg.get('diagnostic_objectives', {})
        if (not isinstance(diagnostics, dict) or
                any(not isinstance(v, str) or not v.strip() for v in diagnostics.values())):
            raise ValueError('diagnostic_objectives must map task groups to nonempty declared objective ids')
        if not isinstance(cfg.get('diagnostic_solver_options', {}), dict):
            raise ValueError('diagnostic_solver_options must be keyed by task group')
        for diagnostic_group in cfg.get('diagnostic_solver_options', {}):
            diagnostic_solver_args({'config':cfg}, diagnostic_group)
        fb = task_feedback(cfg, str(cfg.get('seed_group', 'group-1')), seed_input, seed_result)
        if fb is None:
            raise RuntimeError('seed evaluation is incomplete')
        rng = random.Random(int(cfg['seed']))
        wall_limit = cfg.get('wall_limit_s')
        start_unix = cfg.get('start_unix')
        wall_deadline = (float(start_unix if start_unix is not None else time.time()) + float(wall_limit)
                         if wall_limit is not None else None)
        if cfg.get('valid_offspring_target'):
            wall_deadline = None
            if int(cfg['valid_offspring_target']) <= 0 or wall_limit is None or float(wall_limit) <= 0:
                raise RuntimeError('valid offspring campaigns require a positive target and wall limit')
        numeric_limit = cfg.get('numeric_limit_s')
        task_limit = cfg.get('task_limit_s')
        state = {'config': cfg, 'wall_deadline_unix': wall_deadline,
                 'numeric_limit_s': None if numeric_limit is None else float(numeric_limit),
                 'numeric_s': float(cfg.get('prior_numeric_s') or 0.0),
                 'task_limit_s': None if task_limit is None else float(task_limit),
                 'rng': rng.getstate(), 'generation': 1,
                 'slot': 1, 'counter': 0, 'pending': None, 'interrupted': [], 'records': [],
                 'population': [{'id': 'seed', 'input': seed_input, 'result_path': seed_result,
                                 'feedback': fb, 'depth': 0, 'visits': 0,
                                 'group': str(cfg.get('seed_group', 'group-1'))}], 'status': 'running'}
        register_campaign_root(state, state['population'][0])
        if cfg.get('historical_structure_index'):
            historical = json.loads(Path(cfg['historical_structure_index']).read_text(encoding='utf8'))
            state['historical_structures'] = list(historical)
        if cfg.get('process_model_library'):
            library = run_dir / 'process_model_library'
            shutil.copytree(project_path(cfg['process_model_library']), library)
            state['model_library_dir'] = str(library)
        save(checkpoint, state)
    if args.shared_used_s is not None:
        shared=float(args.shared_used_s)
        if not args.resume or not math.isfinite(shared) or shared < float(state['numeric_s']):
            raise RuntimeError('shared computation total must be finite, cumulative and no lower than this checkpoint')
        difference=shared-float(state['numeric_s'])
        if difference:
            state['numeric_s']=shared
            state.setdefault('accounting_adjustments',[]).append({
                'kind':'shared_total_reconciliation','seconds':difference,
                'basis':'actual shared-pool work outside this coordinator checkpoint', 'at_unix':time.time()})
            with (run_dir/'dispatch_register.md').open('a',encoding='utf8') as ledger:
                ledger.write(f'| shared computation reconciliation | external shared work | {difference:.3f} |\n')
            save(checkpoint,state)
    if launcher_elapsed is not None:
        elapsed = launcher_elapsed
        state['numeric_s'] += elapsed
        with (run_dir / 'dispatch_register.md').open('a', encoding='utf8') as f:
            f.write(f'| search launcher initialization | measured after Julia process entry | {elapsed:.3f} |\n')
        save(checkpoint, state)
    rng = random.Random()
    rng.setstate(as_tuple(state['rng']))
    cfg = state['config']
    if args.spectral_alpha_reference_dir:
        desired = spectral_alpha_reference_manifest(Path(args.spectral_alpha_reference_dir).resolve())
        manifest = run_dir / 'spectral-alpha-reference.json'
        if manifest.is_file():
            if json.loads(manifest.read_bytes()) != desired:
                raise RuntimeError('the frozen spectral alpha reference cannot change on resume')
        else:
            with manifest.open('x', encoding='utf-8') as stream:
                json.dump(desired, stream, indent=2)
        cfg['spectral_alpha_reference_manifest'] = str(manifest)
        save(checkpoint, state)
    if args.pre_meter_feedback_allowance_s is not None:
        allowance=float(args.pre_meter_feedback_allowance_s)
        if not args.resume or not math.isfinite(allowance) or allowance<=0:
            raise RuntimeError('pre-meter feedback allowance requires a positive conservative charge on resume')
        adjustments=state.setdefault('accounting_adjustments',[])
        if any(x.get('kind')=='pre_meter_feedback_allowance' for x in adjustments):
            raise RuntimeError('pre-meter feedback allowance was already charged')
        state['numeric_s']+=allowance
        adjustments.append({'kind':'pre_meter_feedback_allowance','seconds':allowance,
            'basis':'conservative upper allowance for unmetered coordinator feedback and applicability work before the timer was added; not additional budget',
            'at_unix':time.time()})
        save(checkpoint,state)
        with (run_dir/'dispatch_register.md').open('a',encoding='utf8') as ledger:
            ledger.write(f'| pre-meter feedback conservative allowance | one-time charge, no budget extension | {allowance:.3f} |\n')
    for member in state['population']:
        member.setdefault('group','group-1')
    add_seed = (args.add_seed_input,args.add_seed_result,args.add_seed_group)
    if any(add_seed):
        if not args.resume or not all(add_seed):
            raise RuntimeError('adding a task needs an existing checkpoint, input, result and group')
        group=args.add_seed_group
        existing_group=[member for member in state['population'] if member['group']==group]
        if existing_group and not args.add_comparable_seed:
            raise RuntimeError('task group already exists; an additional root requires --add-comparable-seed and verified uncertainty evidence')
        if not existing_group and args.add_comparable_seed:
            raise RuntimeError('--add-comparable-seed requires an existing task group')
        if args.add_comparable_seed and not args.credible_comparison_report:
            raise RuntimeError('--add-comparable-seed requires --credible-comparison-report')
        if args.credible_comparison_report and not args.add_comparable_seed:
            raise RuntimeError('--credible-comparison-report is only accepted with --add-comparable-seed')
        source=str(Path(args.add_seed_input).resolve()); result=str(Path(args.add_seed_result).resolve())
        fb=task_feedback(state, group, source, result)
        if fb is None:
            raise RuntimeError('new task lacks a complete applicable evaluation')
        ident='seed-'+str(1+sum(member['depth']==0 for member in state['population']))
        state['population'].append({'id':ident,'input':source,'result_path':result,
            'feedback':fb,'depth':0,'visits':0,'group':group})
        register_campaign_root(state, state['population'][-1])
        if args.add_comparable_seed:
            report=load_credible_comparison(args.credible_comparison_report)
            roots=[x for x in state['population'] if x['group']==group and x['depth']==0]
            validate_comparison_roots(report,roots)
            state.setdefault('credible_comparisons',[]).append({'report_path':str(project_path(args.credible_comparison_report)),
                'group':group,'registered_at_unix':time.time(),
                'relative_comparison_resolution':float(report['candidate_comparison'].get('relative_comparison_resolution',1e-3)),
                'basis':'actual saved candidate inputs and results, validated against the current shared task and model contracts'})
            state.setdefault('comparison_events',[]).append({'event':'credible_comparison_registered',
                'group':group,'report_path':str(project_path(args.credible_comparison_report)),
                'candidate_roots':[x['id'] for x in roots],'comparison_status':report['candidate_comparison']['status'],
                'nominal_preference':report['candidate_comparison'].get('nominal_preference'),
                'nominal_preference_member_id':report['candidate_comparison'].get('nominal_preference_member_id'),
                'candidate_result_paths':sorted(path_key(x['result']) for x in report['candidate_comparison']['candidates']),
                'trusted_order_applied':report['candidate_comparison']['status'] in RANKABLE_STATUSES[:2]})
        else:
            state.setdefault('added_task_groups',[]).append({'group':group,'seed':ident,'input':source,'result':result,'at_unix':time.time()})
        if args.exclude_seed_edit_report or args.exclude_seed_evaluation:
            if not (args.exclude_seed_edit_report and args.exclude_seed_evaluation):
                raise RuntimeError('a previously evaluated edit needs both its report and evaluation')
            prior=read_toml(args.exclude_seed_edit_report)
            if prior.get('status')!='physical_profile_reassembled' or feedback(args.exclude_seed_evaluation) is None:
                raise RuntimeError('previous edit evidence is incomplete')
            exclusion=[str(prior['source']),f"profile_{prior['axis']}_{prior['knot']}",str(prior['displacement_m'])]
            state.setdefault('seed_exclusions',{})[group]=[exclusion]
            state['added_task_groups'][-1]['previously_evaluated_edit']={'choice':exclusion,
                'report':str(Path(args.exclude_seed_edit_report).resolve()),
                'result':str(Path(args.exclude_seed_evaluation).resolve())}
    elif args.exclude_seed_edit_report or args.exclude_seed_evaluation:
        raise RuntimeError('previous edit evidence must accompany a new task group')
    adoption=(args.adopt_input,args.adopt_result,args.adopt_decision,args.adopt_verification,args.adopt_parent)
    if any(adoption):
        if not args.resume or not all(adoption):
            raise RuntimeError('adoption needs input, result, decision, verification and existing parent')
        parent=next((m for m in state['population'] if m['id']==args.adopt_parent),None)
        if parent is None:
            raise RuntimeError('adoption parent is not an evaluated population member')
        proof=read_toml(args.adopt_verification);decision=read_toml(args.adopt_decision)
        normalized=lambda p: os.path.normcase(os.path.normpath(str(Path(p).resolve())))
        if proof.get('status')!='saved_generated_input_reconstructed' or any(
            normalized(proof.get(k,''))!=normalized(v) for k,v in
            (('input',args.adopt_input),('result',args.adopt_result),('decision',args.adopt_decision))):
            raise RuntimeError('adoption verification does not identify the provided actual artifacts')
        if proof.get('child_structure')!=decision.get('child_structure') or proof.get('parent_structure')!=decision.get('parent_structure'):
            raise RuntimeError('adoption structure and typed generation record differ')
        parents=[r.get('decision',{}).get('parent_structure') for r in state['records'] if r.get('parent')==parent['id']]
        parents += [r.get('decision',{}).get('child_structure') for r in state['records'] if r['id']==parent['id']]
        if proof['parent_structure'] not in parents:
            raise RuntimeError('actual edit was not generated from the specified parent structure')
        known={r.get('decision',{}).get('child_structure') for r in state['records']}
        if proof['child_structure'] in known:
            raise RuntimeError('evaluated structure is already in the search')
        actual=read_toml(args.adopt_result)
        if normalized(actual.get('run',{}).get('config_path',''))!=normalized(args.adopt_input):
            raise RuntimeError('adopted result belongs to a different input')
        fb=feedback(args.adopt_result);base=feedback(parent['result_path'])
        if fb is None or base is None or fb['confidence_scope']!=base['confidence_scope'] or \
           fb.get('fusion_task_scope')!=base.get('fusion_task_scope') or \
           not comparable_inventory(fb['initial_energy_J'],base['initial_energy_J']):
            raise RuntimeError('adopted result is incomplete or incomparable with its parent')
        ident='adopted-'+str(1+sum(r['status']=='computed_auxiliary_adopted' for r in state['records']))
        row={'id':ident,'parent':parent['id'],'group':parent['group'],'generation':0,'depth':parent['depth']+1,
             'status':'computed_auxiliary_adopted','result':fb['result'],'feedback':fb,'decision':decision,
             'provenance':'previously generated and evaluated auxiliary candidate; no new generation or evaluation counted',
             'verification':str(Path(args.adopt_verification).resolve())}
        state['records'].append(row)
        state['population'].append({'id':ident,'input':str(Path(args.adopt_input).resolve()),
            'result_path':str(Path(args.adopt_result).resolve()),'feedback':fb,'depth':row['depth'],
            'visits':0,'group':parent['group']})
    if args.known_structure_report or args.known_structure_result:
        if len(args.known_structure_report)!=len(args.known_structure_result):
            raise RuntimeError('each previous evaluation needs both its structure report and result')
        for report_path,result_path in zip(args.known_structure_report,args.known_structure_result):
            known=read_toml(report_path)
            frozen = cfg.get('relocated_known_structure_evidence', {}).get(str(Path(report_path).resolve()))
            if frozen is None:
                prior_feedback = feedback(result_path)
            else:
                source = Path(frozen['input'])
                evaluated = read_toml(result_path)
                compiled_key = evaluated.get('semantic_compilation', {}).get('search_design_key')
                if (editor_input_digest(report_path, file_stamp(report_path)) != frozen['report_sha256']
                        or not verified_relocated_seed(source, result_path, read_toml(source), evaluated, frozen)
                        or (compiled_key and compiled_key != structural_digest(known.get('child_structure')))):
                    raise RuntimeError('frozen historical report, input and evaluated graph do not match')
                prior_feedback = feedback(result_path, source, frozen)
            if not known.get('child_structure') or prior_feedback is None:
                raise RuntimeError('previous structure or complete evaluation unavailable')
            if any(x['structure']==known['child_structure'] for x in state.get('external_evaluated_structures',[])):
                raise RuntimeError('previous evaluated structure is already registered')
            imported = {'structure':known['child_structure'], 'report':str(Path(report_path).resolve()),
                        'result':str(Path(result_path).resolve())}
            if known.get('component_effective_structure'):
                imported['component_effective_structure'] = known['component_effective_structure']
            state.setdefault('external_evaluated_structures',[]).append(imported)
            state.setdefault('historical_structures', []).append(structural_digest(known['child_structure']))
    if args.no_generation_limit and args.extend_generations is not None:
        raise RuntimeError('choose either an extended or an unbounded generation policy')
    if args.extend_generations is not None or args.extend_proposals is not None or args.no_generation_limit:
        if not args.resume:
            raise RuntimeError('search policy extension requires an existing checkpoint')
        change={'at_unix':time.time(), 'reason':'continue exploration within the original shared budget'}
        if args.no_generation_limit:
            change['generations']={'old':cfg.get('generations'),'new':None}
            cfg['generations']=None
            change['reason']='continue exploration without an inherited generation cap'
        for argument, key in ((args.extend_generations,'generations'),(args.extend_proposals,'max_proposals')):
            if argument is not None:
                if cfg.get(key) is not None and argument < int(cfg[key]):
                    raise RuntimeError('cannot reduce an existing policy limit on resume')
                change[key]={'old':cfg[key],'new':argument}
                cfg[key]=argument
        state.setdefault('policy_changes',[]).append(change)
    # Reconstruct the confidence declarations from each actual result on
    # resume; unknown propagation is retained rather than converted to a score.
    for member in state['population']:
        current = task_feedback(state, member['group'], member['input'], member['result_path'])
        if current is None:
            raise RuntimeError('saved population member no longer has complete applicable evaluation')
        saved_metric=member['feedback'].get('objective_metric',METRIC)
        if current['objective_metric']!=saved_metric:
            raise RuntimeError('saved population objective changed; evaluate under a separate task')
        prior_scope=member['feedback'].get('fusion_task_scope') or {}
        if (saved_metric==FUSION_Q and prior_scope.get('schema')==FUSION_SCOPE_VERSION and
                current['fusion_task_scope']!=prior_scope):
            raise RuntimeError('saved fusion task scope changed; evaluate under a separate task')
        if (current.get('result') == 'diagnostic_only' and
                current['diagnostic_task_scope'] != member['feedback'].get('diagnostic_task_scope')):
            raise RuntimeError('saved diagnostic objective or resource scope changed')
        member['feedback'] = current
    roots_by_group={}
    for member in state['population']:
        if member['depth']==0:
            roots_by_group.setdefault(member['group'],[]).append(member)
    confidences={}
    initial_inventories={}
    for group,roots in roots_by_group.items():
        scopes=[]
        for root in roots:
            if root['feedback']['confidence_scope'] not in scopes:
                scopes.append(root['feedback']['confidence_scope'])
        if any(member['feedback'].get('fusion_task_scope')!=roots[0]['feedback'].get('fusion_task_scope')
               for member in state['population'] if member['group']==group):
            raise RuntimeError('saved search group mixes fusion boundaries or external services')
        if len(scopes)>1 and credible_comparison_for_members(state,roots) is None:
            raise RuntimeError('different model scopes in one task group require a verified credible comparison')
        for member in state['population']:
            if member['group']==group and member['feedback']['confidence_scope'] not in scopes:
                scopes.append(member['feedback']['confidence_scope'])
        confidences[group]=scopes
        initial_inventories[group]=roots[0]['feedback']['initial_energy_J']
        if any(not comparable_member_inventory(state,group,root['feedback'],roots[0]['feedback']) for root in roots[1:]):
            raise RuntimeError('task roots in one comparison group have different initial energy inventories')
    # Each independent task keeps its own actual root window and tolerances.
    # Different tasks are never compared by mixing those numerical contracts.
    group_solve = {}
    for root in (m for m in state['population'] if m['depth']==0):
        sol=read_toml(root['result_path']).get('solver',{})
        dt=float(sol.get('dt_s',float('nan')))
        steps=int(sol.get('requested_steps',0))
        tol=float(sol.get('acceptance_tolerance',float('nan')))
        trajectory_tol=float(sol.get('trajectory_numerical_tolerance',float('nan')))
        start=float(sol.get('trajectory_initial_time_s',float('nan')))
        if not math.isfinite(dt) or dt<=0 or steps<=0 or not math.isfinite(tol) or tol<=0 or \
           not math.isfinite(trajectory_tol) or not 0<trajectory_tol<=tol or start!=0.0:
            raise RuntimeError('task root needs a valid independent window and explicit solver tolerances')
        contract={'dt_s':dt,'steps':steps,'tolerance':tol,'trajectory_tolerance':trajectory_tol,'initial_time_s':start}
        if root['group'] in group_solve and group_solve[root['group']]!=contract:
            raise RuntimeError('task roots in one comparison group have different numerical windows or tolerances')
        group_solve[root['group']]=contract
    saved_contracts=state.setdefault('task_solve_contracts',{})
    for group,contract in group_solve.items():
        prior=saved_contracts.get(group)
        if prior is not None and any(prior.get(k)!=v for k,v in contract.items() if k!='trajectory_tolerance'):
            raise RuntimeError('saved task window differs from the actual evaluated root')
        if prior is not None and 'trajectory_tolerance' in prior and prior['trajectory_tolerance']!=contract['trajectory_tolerance']:
            raise RuntimeError('saved trajectory tolerance differs from the actual evaluated root')
        saved_contracts[group]=contract
    incompatible=set()
    for member in state['population']:
        sol=read_toml(member['result_path']).get('solver',{})
        contract=group_solve[member['group']]
        if float(sol.get('dt_s',float('nan')))!=contract['dt_s'] or \
           int(sol.get('requested_steps',0))!=contract['steps'] or \
           float(sol.get('acceptance_tolerance',float('nan')))!=contract['tolerance'] or \
           float(sol.get('trajectory_numerical_tolerance',float('nan')))!=contract['trajectory_tolerance'] or \
           float(sol.get('trajectory_initial_time_s',float('nan')))!=contract['initial_time_s']:
            if member['depth']==0:
                raise RuntimeError('task root differs from its own numerical contract')
            incompatible.add(member['id'])
    # Descendants of an invalid parent are not retained as a reliable lineage.
    changed=True
    while changed:
        changed=False
        for group in state.get('added_task_groups',[]):
            if group.get('generated_record') in incompatible and group.get('seed') not in incompatible:
                incompatible.add(group['seed']); changed=True
        for row in state['records']:
            if row.get('parent') in incompatible or row.get('co_parent') in incompatible:
                if row['id'] not in incompatible:
                    incompatible.add(row['id']); changed=True
    if incompatible:
        backup=run_dir / ('checkpoint_before_numerical_contract_quarantine_'+str(time.time_ns())+'.json')
        shutil.copy2(checkpoint,backup)
        state['population']=[m for m in state['population'] if m['id'] not in incompatible]
        for row in state['records']:
            if row['id'] in incompatible:
                row['status_before_numerical_quarantine']=row['status']
                row['status']='quarantined_numerical_contract'
                row['quarantine_reason']='actual trajectory/window differs from task root or descends from such a member'
        state.setdefault('numerical_contract_quarantines',[]).append({
            'members':sorted(incompatible),'previous_checkpoint':str(backup),'at_unix':time.time()})
        save(checkpoint,state)
    if any(member['group'] not in confidences for member in state['population']):
        raise RuntimeError('a task group member lacks an evaluated root')
    if any(not comparable_member_inventory(state,member['group'],member['feedback'],roots_by_group[member['group']][0]['feedback'])
           for member in state['population']):
        raise RuntimeError('a task group contains different initial energy inventories; separate comparisons required')
    def record_completed(row,fb,group,child,result,out):
        population=state['population']
        row['input_path']=str(child)
        row['result_path']=str(result)
        actual_solver=read_toml(result).get('solver',{}) if fb is not None else {}
        if fb is not None:
            record_fusion_scope_change(row,roots_by_group[group][0]['feedback'],fb)
            if (row.get('decision', {}).get('task_scope') == 'verify_fusion_mechanism_scope'
                    and not row.get('fusion_task_scope_changed')):
                root = roots_by_group[group][0]
                before = inspect_candidate({'input': root['input'], 'result': root['result_path']})
                after = inspect_candidate({'input': str(child), 'result': str(result)})
                if (before['status'] != 'complete' or after['status'] != 'complete'
                        or not _same_task_scope(before, after) or not _same_comparison_resources(before, after)
                        or constraint_matches(before, after) is None):
                    row['fusion_task_scope_changed'] = True
                    row['fusion_task_scope_reason'] = 'equivalent Q scope, resources and constraint measurements were not established'
        if fb is None:
            row['status'],row['details']=evaluation_failure(out)
        elif any(actual_solver.get(key)!=value for key,value in (
                ('dt_s',group_solve[group]['dt_s']),
                ('requested_steps',group_solve[group]['steps']),
                ('acceptance_tolerance',group_solve[group]['tolerance']),
                ('trajectory_numerical_tolerance',group_solve[group]['trajectory_tolerance']),
                ('trajectory_initial_time_s',group_solve[group]['initial_time_s']))):
            row.update(status='computed_unranked_numerical_contract',result=fb['result'],
                       details='actual solver contract differs from the task root')
        elif fb['result'] == 'diagnostic_only':
            record_diagnostic_child(state, row, fb, roots_by_group[group][0]['feedback'], child, result)
            if row.get('new_group'):
                new_group = row['new_group']
                roots_by_group[new_group] = [population[-1]]
                group_solve[new_group] = dict(group_solve[group])
                saved_contracts[new_group] = dict(group_solve[group])
                confidences[new_group] = [fb['confidence_scope']]
                initial_inventories[new_group] = fb['initial_energy_J']
        elif (not comparable_member_inventory(state,group,fb,roots_by_group[group][0]['feedback']) and
              row.get('operation')!='automatic_recovery' and
              not row.get('fusion_task_scope_changed') and
              row.get('decision',{}).get('task_scope')!='new_task_group' and
              row.get('decision',{}).get('rule')!='rigid_translation_with_uniform_carrier'):
            row.update(status='computed_unranked_initial_inventory',result=fb['result'],feedback=fb)
        elif row.get('operation')=='automatic_recovery':
            if row.get('decision',{}).get('rule')!='insert_ideal_carnot_recovery':
                raise RuntimeError('automatic recovery output did not record its actual typed mechanism')
            number=1+sum(x.get('origin')=='automatic_recovery' for x in state.get('added_task_groups',[]))
            new_group=f'auto-recovery-{number}'
            if new_group in group_solve:
                raise RuntimeError('automatic recovery group already exists')
            seed_id='seed-'+str(1+sum(member['depth']==0 for member in population))
            source=str(child);saved=str(result)
            population.append({'id':seed_id,'input':source,'result_path':saved,'feedback':fb,
                               'depth':0,'visits':0,'group':new_group})
            roots_by_group[new_group]=[population[-1]]
            state.setdefault('added_task_groups',[]).append({'group':new_group,'seed':seed_id,'input':source,
                'result':saved,'at_unix':time.time(),'origin':'automatic_recovery',
                'parent':row['parent'],'generated_record':row['id'],
                'scope':'new ideal mechanism assumptions are isolated from the parent task'})
            group_solve[new_group]=dict(group_solve[group]);saved_contracts[new_group]=dict(group_solve[group])
            confidences[new_group]=[fb['confidence_scope']];initial_inventories[new_group]=fb['initial_energy_J']
            row.update(status='computed_new_task_group',result=fb['result'],feedback=fb,
                       new_group=new_group,new_group_seed=seed_id,result_path=saved)
            parent=next(m for m in population if m['id']==row['parent'])
            row['cross_task_credible_comparison']=comparison_after_task_change(parent,child,result,row['id'])
        elif (row.get('decision',{}).get('rule')=='rigid_translation_with_uniform_carrier' or
              row.get('decision',{}).get('task_scope')=='new_task_group' or
              row.get('fusion_task_scope_changed')):
            origin,new_group,scope=derived_task_group(state,row)
            if new_group in group_solve:
                raise RuntimeError(f'{new_group} already exists')
            seed_id='seed-'+str(1+sum(member['depth']==0 for member in population))
            source=str(child);saved=str(result)
            population.append({'id':seed_id,'input':source,'result_path':saved,'feedback':fb,
                               'depth':0,'visits':0,'group':new_group})
            roots_by_group[new_group]=[population[-1]]
            state.setdefault('added_task_groups',[]).append({'group':new_group,'seed':seed_id,'input':source,
                'result':saved,'at_unix':time.time(),'origin':origin,
                'parent':row['parent'],'generated_record':row['id'],
                'scope':scope})
            group_solve[new_group]=dict(group_solve[group]);saved_contracts[new_group]=dict(group_solve[group])
            confidences[new_group]=[fb['confidence_scope']];initial_inventories[new_group]=fb['initial_energy_J']
            row.update(status='computed_new_task_group',result=fb['result'],feedback=fb,
                       new_group=new_group,new_group_seed=seed_id,result_path=saved)
            parent=next(m for m in population if m['id']==row['parent'])
            row['cross_task_credible_comparison']=comparison_after_task_change(parent,child,result,row['id'])
        else:
            row.update(status='computed',result=fb['result'],feedback=fb)
            if fb['confidence_scope'] not in confidences[group]:
                confidences[group].append(fb['confidence_scope'])
                row['model_scope_note']='different from task roots; comparison must retain model uncertainty'
            member={'id':row['id'],'input':str(child),'result_path':str(result),
                    'feedback':fb,'depth':row['depth'],'visits':0,'group':group}
            if row.get('initial_root') is not None:
                member['initial_root']=row['initial_root']
            population.append(member)

    def reconcile_recompute(item):
        result=Path(item['model_recompute_dir'])/'result.toml'
        try:
            fb=feedback(result) if result.is_file() else None
            if fb is None:
                item['model_recompute_status']='incomplete_or_failed'
                item['model_recompute_details']=evaluation_failure(result.parent)
                return
            data=read_toml(result);parent=next(m for m in state['population'] if m['id']==item['parent'])
            root=next(m for m in state['population'] if m['depth']==0 and m['group']==parent['group'])
            if not same_solver_contract(data['solver'],read_toml(root['result_path'])['solver']):
                raise ValueError('recomputed solver window or tolerance differs from parent task')
            if not comparable_task_inventory(state,parent['group'],fb['initial_energy_J'],parent['feedback']['initial_energy_J']):
                raise ValueError('recomputed candidate has different initial inventory')
            proof=Path(item['model_publication_proof'])
            checks=data['semantic_reference']['model_applicability']['checks']
            if item.get('model_kind')=='typed_expression':
                suffix='.expression.proof.toml'
                if not proof.name.endswith(suffix):
                    raise ValueError('expression publication proof path is invalid')
                card=read_toml(proof.with_name(proof.name[:-len(suffix)]+'.expression.toml'))
                selected=[x for x in checks if x.get('contract_id')==card['model_key'] and
                          x.get('status')=='within_executable_declared_domains']
                if not selected:
                    raise ValueError('recomputed candidate did not consume the published expression model')
            elif item.get('model_kind')=='spectral_alpha':
                card=read_toml(proof)
                selected=spectral_alpha_contracts(data,card['model_key'])
                if len(selected)!=len(SPECTRAL_ALPHA_CATEGORIES):
                    raise ValueError('recomputed candidate did not execute both published spectral alpha channels')
            elif item.get('model_kind')=='corrected_fv':
                suffix='.corrected_fv.proof.toml'
                if not proof.name.endswith(suffix):raise ValueError('corrected FV proof path is invalid')
                card=read_toml(proof.with_name(proof.name[:-len(suffix)]+'.corrected_fv.toml'))
                selected=[x for x in checks if str(x.get('contract_id','')).startswith(card['model_key']) and
                          x.get('status')=='within_executable_declared_domains']
                if len(selected)<1:raise ValueError('recomputed candidate did not consume the corrected FV model')
            else:
                card=read_toml(proof.parent/'model.toml')
                prefix='reference_face_operator_'+card['reference_output_sha256'][:24]+'_'
                selected=[x for x in checks if str(x.get('contract_id','')).startswith(prefix)]
                if len(selected)!=len(card['process_channels']):
                    raise ValueError('recomputed candidate did not consume the published model channels')
            if item.get('model_recompute_seed'):
                return
            number=1+sum(x.get('origin')=='reference_model_recovery' for x in state.get('added_task_groups',[]))
            group=f'reference-model-{number}';seed='seed-'+str(1+sum(m['depth']==0 for m in state['population']))
            candidate=str(Path(item['input_path']).resolve());saved=str(result.resolve())
            recovered={'id':seed,'input':candidate,'result_path':saved,'feedback':fb,
                       'depth':0,'visits':0,'group':group}
            if parent.get('initial_root') is not None:
                recovered['initial_root']=parent['initial_root']
            state['population'].append(recovered)
            roots_by_group[group]=[state['population'][-1]]
            state.setdefault('added_task_groups',[]).append({'group':group,'seed':seed,'input':candidate,
                'result':saved,'at_unix':time.time(),'origin':'reference_model_recovery','parent':item['parent'],
                'generated_record':item['id'],'scope':'original gap task evaluated with a separately validated reference model'})
            group_solve[group]=dict(group_solve[parent['group']]);saved_contracts[group]=dict(group_solve[group])
            confidences[group]=[fb['confidence_scope']];initial_inventories[group]=fb['initial_energy_J']
            item.update(model_recompute_status='computed',model_recompute_result=saved,model_recompute_seed=seed,
                        model_recompute_group=group,model_recompute_feedback=fb)
            item.setdefault('initial_root', parent.get('initial_root'))
            campaign_offspring(state, item, result, fb, recomputed=True)
            item['model_recompute_cross_task_comparison']=comparison_after_task_change(parent,candidate,result,item['id'])
        except (OSError, ValueError, TypeError, KeyError, StopIteration) as exc:
            item['model_recompute_status']='incomplete_or_failed'
            item['model_recompute_details']=str(exc)

    def advance_recomputed_models():
        for row in state['records']:
            for item in [row]+row.get('rejected_gaps',[]):
                if item.get('model_publication_status')!='published_validated' or 'model_recompute_status' in item:
                    continue
                if remaining(state) <= 0:
                    return False
                group=item.get('group','group-1');contract=group_solve[group]
                revision=item['model_pipeline_revision'];out=run_dir/(item['id']+'-model-recompute-'+revision)
                item['model_recompute_dir']=str(out);item['model_recompute_status']='running';save(checkpoint,state)
                if not out.exists():
                    execute(state,checkpoint,run_dir,'recompute',item['id']+'-'+revision,
                        JULIA+['scripts/run.jl','--semantic-input',item['input_path'],'--run-dir',str(out),
                               '--solve','implicit','--dt',str(contract['dt_s']),'--steps',str(contract['steps']),
                               '--tol',str(contract['tolerance']),'--trajectory-tol',str(contract['trajectory_tolerance'])],
                        out,run_dir/(item['id']+'.model-recompute-'+revision+'.log'))
                reconcile_recompute(item);save(checkpoint,state)
                return True
        return False

    for record in state['records']:
        for item in [record]+record.get('rejected_gaps',[]):
            if item.get('model_recompute_status')=='running':
                reconcile_recompute(item)
    state['status'] = 'running'
    save(checkpoint, state)
    if args.update_comparison_report or args.update_comparison_group:
        if not args.resume or not args.update_comparison_report or not args.update_comparison_group:
            raise RuntimeError('updating propagation evidence requires resume, report and current task group')
        members=[member for member in state['population'] if member.get('group')==args.update_comparison_group]
        report=load_credible_comparison(args.update_comparison_report)
        if report['candidate_comparison'].get('task_group') != args.update_comparison_group:
            raise RuntimeError('updated propagation evidence has a different task group')
        validate_comparison_roots(report,members)
        state.setdefault('credible_comparisons',[]).append({
            'report_path':str(project_path(args.update_comparison_report)),
            'group':args.update_comparison_group,'registered_at_unix':time.time(),
            'relative_comparison_resolution':float(report['candidate_comparison'].get('relative_comparison_resolution',1e-3)),
            'basis':'revalidated saved uncertainty evidence for every current population member'})
        state.setdefault('comparison_events',[]).append({
            'event':'population_propagation_updated','group':args.update_comparison_group,
            'report_path':str(project_path(args.update_comparison_report)),
            'comparison_status':report['candidate_comparison']['status'],
            'candidate_result_paths':sorted(path_key(x['result']) for x in report['candidate_comparison']['candidates']),
            'at_unix':time.time()})
        save(checkpoint,state)
    if args.initialize_only:
        refresh_model_error_work(state)
        refresh_fusion_refinement_work(state)
        state['status'] = 'initialized'
        save(checkpoint, state)
        return
    metered = cfg.get('compute_shares') is not None
    if not cfg.get('record_gaps_only', False):
        refresh_reference_backlog(state, checkpoint, run_dir, defer_dispatch=metered)
        if not metered:
            advance_corrected_fv_stages(state, checkpoint, run_dir)
            advance_staged_models(state, checkpoint, run_dir)
            advance_expression_stages(state, checkpoint, run_dir)
            advance_recomputed_models()
    while ((cfg.get('generations') is None or state['generation'] <= int(cfg['generations']))
           and remaining(state) > 0
           and (cfg.get('max_proposals') is None or state['counter'] < int(cfg['max_proposals']))):
        recomputed_model = False
        if not cfg.get('record_gaps_only', False) and not metered:
            advance_corrected_fv_stages(state, checkpoint, run_dir)
            advance_staged_models(state, checkpoint, run_dir)
            advance_expression_stages(state, checkpoint, run_dir)
            recomputed_model = advance_recomputed_models()
        target = cfg.get('valid_offspring_target')
        count = len(state.get('valid_offspring', {}))
        if target:
            if (run_dir / 'pause-request').exists():
                state['status'] = 'natural_checkpoint'
                save(checkpoint, state)
                campaign_summary(state, run_dir)
                return
            if count >= int(target):
                if recomputed_model:
                    continue
                if not metered and advance_fusion_refinement_work(state, checkpoint, run_dir):
                    continue
                if not metered and advance_model_error_work(state, checkpoint, run_dir, generation_available=False):
                    continue
                state['status'] = 'valid_offspring_target_reached'
                save(checkpoint, state)
                campaign_summary(state, run_dir)
                return
        refresh_campaign_members(state)
        if state['slot'] > int(cfg['children_per_generation']):
            completed_generation = state['generation']
            state['generation'] += 1
            state['slot'] = 1
            save(checkpoint, state)
            if args.stop_after_generation is not None and completed_generation >= args.stop_after_generation:
                refresh_model_error_work(state)
                refresh_fusion_refinement_work(state)
                state['status'] = 'natural_checkpoint'
                save(checkpoint, state)
                return
            continue
        population = state['population']
        if (state['records'] and state['records'][-1].get('status') == 'model_gap' and
            not state['records'][-1].get('gap_record') and
            Path(state['records'][-1].get('input_path', '')).is_file()):
            row = state['records'][-1]
            group = row.get('group', 'group-1')
            parent = next(m for m in population if m['id'] == row['parent'])
            process_direct_gap(row, parent, group_solve[group], state, checkpoint, run_dir)
            state['status'] = 'running'
            save(checkpoint, state)
        if state['records'] and state['records'][-1]['status'] == 'generated':
            row = state['records'][-1]
            group=row.get('group','group-1')
            parent=next(m for m in state['population'] if m['id']==row['parent'])
            if 'rejected_gaps' not in row:
                row['rejected_gaps'] = capture_rejected_gaps(row, parent, group_solve[group], run_dir, cfg.get('record_gaps_only', False))
                save(checkpoint, state)
            if not target and not metered:
                dispatch_rejected_references(row, state, checkpoint, run_dir)
            ident = row['id']
            child = run_dir / (ident + '.toml')
            if duplicate_proposal(state, row):
                row['status'] = 'duplicate_structure'
                save(checkpoint, state)
                continue
            out = run_dir / (ident + '-evaluation')
            row['status'] = 'evaluating'
            save(checkpoint, state)
            code = execute(state, checkpoint, run_dir, 'evaluate', ident,
                JULIA + ['scripts/run.jl', '--semantic-input', str(child), '--run-dir', str(out),
                         '--solve', 'implicit', '--dt', str(group_solve[group]['dt_s']), '--steps', str(group_solve[group]['steps']),
                         '--tol', str(group_solve[group]['tolerance']),
                         '--trajectory-tol', str(group_solve[group]['trajectory_tolerance'])], out, run_dir / (ident+'.evaluation.log'))
            result = out / 'result.toml'
            fb = task_feedback(state, group, child, result, measurement_only=True) if result.exists() else None
            record_completed(row,fb,group,child,result,out)
            if row['status'] in ('computed', 'computed_new_task_group', 'computed_unranked_initial_inventory'):
                campaign_offspring(state, row, result, fb)
            if row['status'] in ('computed', 'computed_new_task_group', 'computed_diagnostic', 'computed_diagnostic_with_gaps'):
                state['slot'] += 1
            save(checkpoint, state)
            continue
        donor_cache = {}

        def donor_options(member):
            if not cfg.get('dynamic_mechanism_sources'):
                return {}, ''
            if member['id'] not in donor_cache:
                donor_cache[member['id']] = mechanism_donors(member, population, cfg.get('additional_editor_inputs'))
            return donor_cache[member['id']]

        eligible, publication_count = eligible_generation_members(state, donor_options)
        generation_available = bool(eligible)
        if compute_policy.background_turn(state, 'independent_review', generation_available):
            if advance_fusion_refinement_work(state, checkpoint, run_dir):
                continue
            if advance_model_error_work(state, checkpoint, run_dir, generation_available=generation_available):
                continue
        if compute_policy.background_turn(state, 'model_gaps', generation_available):
            if metered and not cfg.get('record_gaps_only', False):
                if advance_spectral_alpha_models(state, checkpoint, run_dir):
                    continue
                advance_corrected_fv_stages(state, checkpoint, run_dir)
                advance_staged_models(state, checkpoint, run_dir)
                advance_expression_stages(state, checkpoint, run_dir)
                if advance_recomputed_models():
                    continue
            if (target or metered) and advance_rejected_reference_work(state, checkpoint, run_dir, generation_available=generation_available):
                continue
        if remaining(state) <= 0:
            break
        if not eligible:
            state['status'] = 'no_eligible_work'
            save(checkpoint, state)
            if target or metered or cfg.get('diagnostic_objectives'):
                campaign_summary(state, run_dir)
            return
        deferred = compute_policy.deferred_structure(state, eligible)
        requested_edit_lane = 'structure' if deferred else compute_policy.edit_lane(state)
        if deferred:
            eligible = [m for m in eligible if m['id'] in deferred]
        preferred_lineage = compute_policy.choose_lineage(state, eligible)
        if preferred_lineage is not None:
            eligible = [m for m in eligible if m['initial_root'] == preferred_lineage]
        group, group_coverage = task_group_selection(state, {m['group'] for m in eligible})
        group_population = [m for m in population if m['group']==group]
        comparison_started = time.monotonic()
        credible = dynamic_comparison_for_members(state, group, group_population)
        _FEEDBACK_SECONDS += time.monotonic() - comparison_started
        sampled_exploration=None
        if credible:
            comparison=credible.get('candidate_comparison',{})
            paths=credible['candidate_result_paths']
            # The same paths can contain changed inputs or evaluations. Record
            # changes to the actual comparison, not merely population growth.
            signature=json.dumps(comparison,sort_keys=True,ensure_ascii=False)
            if target:
                signature = comparison_signature(signature)
            comparison_fields = {'comparison': comparison}
            comparison_reference = None
            if cfg.get('archive_dynamic_comparisons'):
                comparison_reference = archive_comparison(run_dir, comparison)
                comparison_fields = {'comparison_evidence': comparison_reference}
            previous=state.setdefault('last_dynamic_comparison_signatures',{}).get(group)
            if signature!=previous:
                state.setdefault('comparison_events',[]).append({
                    'event':'dynamic_population_comparison','group':group,
                    'candidate_result_paths':list(paths),'comparison_status':credible['status'],
                    'nominal_preference':credible.get('nominal_preference'),
                    'trusted_order_available':credible['status'] in RANKABLE_STATUSES[:2],
                    'conditional_order_available':credible['status']=='conditional_order_on_declared_model_error_support',
                    **comparison_fields,'at_unix':time.time()})
                state.setdefault('last_dynamic_comparison_paths',{})[group]=paths
                state['last_dynamic_comparison_signatures'][group]=signature
        parent, selected_branch, branch_count, selection_basis, sampled_exploration = select_parent(
            state, group, group_population, credible, len(confidences.get(group, [])) > 1,
            {m['id'] for m in eligible})
        root = next(m for m in group_population if m['depth']==0)
        opportunities = edit_opportunities(state, group, parent, root)
        parent['visits'] += 1
        state['counter'] += 1
        ident = f"g{state['generation']:03d}-n{state['counter']:05d}"
        child = run_dir / (ident + '.toml')
        decision = run_dir / (ident + '.decision.toml')
        edit_seed = rng.randrange(2**31)
        state['rng'] = rng.getstate()
        row = {'id': ident, 'parent': parent['id'], 'generation': state['generation'],
               'depth':parent['depth']+1, 'seed':edit_seed, 'status':'editing', 'group':group,
               'input_path':str(child), 'result_path':str(run_dir/(ident+'-evaluation')/'result.toml'),
               'selection_branch':selected_branch, 'selection_branch_population':branch_count,
               'selection_basis':selection_basis, 'eligible_groups_last_selected':group_coverage,
               'selection_parent_visits_before':parent['visits']-1,
               'selection_parent_violations':parent['feedback']['violations'],
               'external_edit_opportunities':opportunities, 'publication_count':publication_count}
        if diagnostic_objective(state, group):
            row['diagnostic_objective'] = diagnostic_objective(state, group)
        if target or metered:
            row['initial_root'] = parent['initial_root']
        if metered:
            row['requested_edit_lane'] = requested_edit_lane
        if parent['id'] in deferred:
            row['structural_coverage_receipt'] = deferred[parent['id']]['id']
            row['structural_coverage_options'] = deferred[parent['id']]['unserved_structural_options']
        if cfg.get('dynamic_mechanism_sources'):
            row['eligible_mechanism_donors'], row['donor_signature'] = donor_options(parent)
        row['editor_context_signature'] = editor_context_signature(state, parent)
        if sampled_exploration:
            row['model_error_exploration']=sampled_exploration
        if credible:
            row['credible_comparison']={k:v for k,v in credible.items() if k!='preferred_member_id'}
            if comparison_reference is not None:
                row['credible_comparison']['comparison_evidence'] = comparison_reference
                del row['credible_comparison']['candidate_comparison']
            row['nominal_preference_member_id']=credible.get('nominal_preference_member_id')
            preference_status=credible['preference_status']
            row['credible_preference_applied']=selection_basis=='credible comparison exploitation' and preference_status in RANKABLE_STATUSES[:2]
            row['conditional_preference_applied']=selection_basis=='credible comparison exploitation' and preference_status=='conditional_order_on_declared_model_error_support'
        elif len(confidences.get(group,[]))>1:
            row['credible_comparison_status']='evidence_insufficient_for_current_population'
        state['records'].append(row)
        save(checkpoint, state)
        visited = []
        if parent['depth']==0:
            for choice in state.get('seed_exclusions',{}).get(group,[]):
                visited.extend(choice)
        for prior in state['records'][:-1]:
            choice = prior.get('operation_selection', {}).get('selected', prior.get('decision', {}))
            if prior.get('parent') == parent['id'] and all(k in choice for k in ('process', 'port', 'new_source')):
                visited.extend([choice['process'], choice['port'], choice['new_source']])
                selected = prior.get('operation_selection', {}).get('selected', {})
                visited.extend(x for source in selected.get('equivalent_sources', [])
                               for x in (choice['process'], choice['port'], source))
                if selected.get('physical_choice'):
                    visited.extend([choice['process'], choice['port'], selected['physical_choice']])
            if prior.get('parent') == parent['id']:
                for gap_item in prior.get('rejected_gaps', []):
                    rejected = gap_item.get('decision', {})
                    if (rejected.get('rule') == 'insert_typed_thermal_transfer' and
                        all(k in rejected for k in ('process', 'from', 'to'))):
                        visited.extend([rejected['process'], 'insert_thermal_transfer',
                                        rejected['from'] + '->' + rejected['to']])
                    elif (rejected.get('rule') == 'replace_optional_thermal_transfer' and
                          all(k in rejected for k in ('process', 'source'))):
                        visited.extend([rejected['process'], 'replace_optional_transfer', rejected['source']])
        layer_usage = {'G1':0, 'G2':0, 'G3':0}
        for prior in state['records'][:-1]:
            if prior.get('group') != group:
                continue
            layer = prior.get('operation_selection', {}).get('selected', prior.get('decision', {})).get('layer')
            if layer in layer_usage:
                layer_usage[layer] += 1
        command = JULIA + ['scripts/law_semantic_search_edit.jl', parent['input'], parent['result_path'],
                   str(child), str(decision), str(edit_seed), str(layer_usage['G1']),
                   str(layer_usage['G2']), str(layer_usage['G3']), ''] + visited
        code = execute(state, checkpoint, run_dir, 'generate', ident, command, child,
                       run_dir / (ident+'.edit.log'))
        consume_edit_selection(state, row, child)
        if code != 0:
            details = read_toml(decision) if decision.exists() else {}
            row.update(status='model_gap' if details.get('code') in MODEL_GAPS else 'generation_failure', details=details)
            if isinstance(details.get('operation'), dict):
                row['decision'] = details['operation']
            row['rejected_gaps'] = capture_rejected_gaps(row, parent, group_solve[group], run_dir, cfg.get('record_gaps_only', False))
            save(checkpoint, state)
            if not target and not metered:
                dispatch_rejected_references(row, state, checkpoint, run_dir)
        else:
            row['decision'] = search_decision(state, decision)
            row['rejected_gaps'] = capture_rejected_gaps(row, parent, group_solve[group], run_dir, cfg.get('record_gaps_only', False))
            save(checkpoint, state)
            if not target and not metered:
                dispatch_rejected_references(row, state, checkpoint, run_dir)
            if duplicate_proposal(state, row):
                row['status'] = 'duplicate_structure'
                save(checkpoint, state)
                print(f"generation={state['generation']} child={ident} status=duplicate_structure", flush=True)
                continue
            out = run_dir / (ident + '-evaluation')
            row['status'] = 'evaluating'
            save(checkpoint, state)
            code = execute(state, checkpoint, run_dir, 'evaluate', ident,
                JULIA + ['scripts/run.jl', '--semantic-input', str(child), '--run-dir', str(out),
                         '--solve', 'implicit', '--dt', str(group_solve[group]['dt_s']), '--steps', str(group_solve[group]['steps']),
                         '--tol', str(group_solve[group]['tolerance']),
                         '--trajectory-tol', str(group_solve[group]['trajectory_tolerance'])], out, run_dir / (ident+'.evaluation.log'))
            result = out / 'result.toml'
            fb = task_feedback(state, group, child, result, measurement_only=True) if result.exists() else None
            record_completed(row,fb,group,child,result,out)
            if row['status'] in ('computed', 'computed_new_task_group', 'computed_unranked_initial_inventory'):
                campaign_offspring(state, row, result, fb)
        if row['status'] in ('computed', 'computed_new_task_group', 'computed_diagnostic', 'computed_diagnostic_with_gaps'):
            state['slot'] += 1
        save(checkpoint, state)
        print(f"generation={state['generation']} child={ident} status={row['status']} "
              f"population={len(population)} numeric_s={state['numeric_s']:.1f}", flush=True)
        if row['status'] == 'model_gap' and child.is_file():
            process_direct_gap(row, parent, group_solve[group], state, checkpoint, run_dir)
            state['status'] = 'running'
            save(checkpoint, state)
    state['status'] = ('configured_window_complete' if cfg.get('generations') is not None and
                       state['generation'] > int(cfg['generations']) else
                       'proposal_limit' if cfg.get('max_proposals') is not None and
                       state['counter'] >= int(cfg['max_proposals']) else 'budget_exhausted')
    save(checkpoint, state)
    if cfg.get('valid_offspring_target') or metered or cfg.get('diagnostic_objectives'):
        campaign_summary(state, run_dir)
    run_l5_stage7_handoff(args, cfg, run_dir)


if __name__ == '__main__':
    main()
