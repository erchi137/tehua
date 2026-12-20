"""Share Julia runtime options between search and its validation subprocesses."""
import json
import os


def julia_command():
    flags = json.loads(os.environ.get('FUSIONCONCEPT_JULIA_RUNTIME_FLAGS', '[]'))
    if not isinstance(flags, list) or any(not isinstance(flag, str) or not flag.startswith('-') for flag in flags):
        raise ValueError('FUSIONCONCEPT_JULIA_RUNTIME_FLAGS must be a JSON list of Julia option strings')
    return ['julia', '--project=.', '--startup-file=no', *flags]
