"""Fingerprint the local Julia evaluator sources relevant to model validation."""
import hashlib
from pathlib import Path


def evaluator_source_digest():
    root=Path(__file__).resolve().parent.parent
    paths=sorted([p.relative_to(root).as_posix() for p in (root/'src').rglob('*.jl')]+
                 [name for name in ('Project.toml','Manifest.toml','scripts/run.jl',
                                    'scripts/r04_legacy_saved_compat.jl') if (root/name).is_file()])
    h=hashlib.sha256()
    for name in paths:
        h.update(name.encode('utf8'));h.update(b'\0');h.update((root/name).read_bytes())
    return h.hexdigest()
