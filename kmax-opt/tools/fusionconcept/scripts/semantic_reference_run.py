"""Run one discovered reference with immutable inputs and an auditable result."""
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy
import scipy

import semantic_reference_registry as registry
from semantic_reference_registry import ROOT, CAPABILITIES, discover
from semantic_external_discovery import discover_external


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(gap_path, run_dir):
    gap_path, run_dir = Path(gap_path).resolve(), Path(run_dir).resolve()
    run_dir.mkdir(parents=True, exist_ok=False)
    started = time.time()
    gap = json.loads(gap_path.read_text(encoding='utf8'))
    selection = discover(gap)
    manifest = {'schema': 'semantic_reference_attempt_v1', 'started_unix': started,
                'gap': str(gap_path), 'gap_sha256': digest(gap_path), 'selection': selection,
                'status': 'preflight', 'python': sys.version, 'numpy': numpy.__version__,
                'scipy': scipy.__version__}
    manifest_path = run_dir / 'attempt.json'
    def save():
        tmp = run_dir / 'attempt.tmp'
        tmp.write_text(json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf8')
        tmp.replace(manifest_path)
    save()
    if selection['status'] == 'insufficient_physical_inputs':
        manifest.update(status=selection['status'], elapsed_s=time.time()-started)
        save()
        return
    local_only = os.environ.get('FUSIONCONCEPT_LOCAL_REFERENCES_ONLY') == '1'
    if selection['status'] != 'applicable':
        if not local_only:
            manifest['external_discovery'] = discover_external(
                gap, cache_dir=run_dir.parent / 'external_search_cache',
                content_dir=run_dir.parent / 'external_reference_content',
                artifact_dir=run_dir / 'independent_reference')
        manifest.update(status=selection['status'], elapsed_s=time.time()-started)
        save()
        return
    cap = next(c for c in selection['capabilities'] if c['key'] == selection['selected'])
    capability = next(c for c in CAPABILITIES if c.key == selection['selected'])
    script = ROOT / cap['entry']
    source = Path(gap['candidate']['path'])
    output = run_dir / 'reference.json'
    command = capability.adapter.command(capability, ROOT, gap, output)
    manifest.update(status='running', command=command, candidate_sha256=digest(source),
                    reference_source_sha256=digest(script),
                    adapter_source_sha256=digest(capability.adapter.__file__),
                    registry_source_sha256=digest(registry.__file__))
    save()
    with (run_dir / 'reference.log').open('x', encoding='utf8') as log:
        proc = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    manifest['exit_code'] = proc.returncode
    manifest['elapsed_s'] = time.time()-started
    if digest(source) != gap['candidate']['sha256']:
        manifest.update(status='input_changed_during_execution', reason='reference output cannot be bound to the recorded candidate')
    elif digest(script) != manifest['reference_source_sha256']:
        manifest.update(status='reference_source_changed', reason='reference source changed during execution')
    elif (digest(capability.adapter.__file__) != manifest['adapter_source_sha256'] or
          digest(registry.__file__) != manifest['registry_source_sha256']):
        manifest.update(status='reference_adapter_changed', reason='reference adapter or registry changed during execution')
    elif proc.returncode != 0 or not output.is_file():
        manifest.update(status='reference_execution_failed', reason='reference process failed or did not produce its output')
    else:
        try:
            report = json.loads(output.read_text(encoding='utf8'))
            checks = capability.adapter.validate(gap, report)
            manifest.update(status='reference_computed', output=str(output), output_sha256=digest(output),
                            checks=checks,
                            uncertainty=cap['uncertainty'])
            # An executable local reference is reused first. External source
            # discovery can add context without invalidating a successful
            # independent calculation when no suitable source is available.
            if not local_only:
                try:
                    manifest['external_discovery'] = discover_external(
                        gap, cache_dir=run_dir.parent / 'external_search_cache',
                        content_dir=run_dir.parent / 'external_reference_content',
                        artifact_dir=run_dir / 'independent_reference')
                except (OSError, ValueError, TypeError, KeyError) as exc:
                    manifest['external_discovery']={'status':'discovery_failed',
                                                     'reason':f'{type(exc).__name__}: {exc}'}
        except (OSError, ValueError, TypeError, KeyError, json.JSONDecodeError) as exc:
            manifest.update(status='reference_check_failed', reason=str(exc))
    save()


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: semantic_reference_run.py GAP_JSON NEW_RUN_DIRECTORY')
    run(sys.argv[1], sys.argv[2])
