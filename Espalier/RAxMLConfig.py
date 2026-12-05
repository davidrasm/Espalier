"""Executable discovery shared by the runner and command-line audits."""
import os
from pathlib import Path
import re
import shutil
import subprocess
from functools import lru_cache


@lru_cache(maxsize=64)
def _version(path, modified):
    output = subprocess.check_output([path, '--version'], text=True, stderr=subprocess.STDOUT)
    match = re.search(r'RAxML-NG v\.\s*(\d+\.\d+\.\d+)', output)
    if not match:
        raise ValueError(f'Cannot identify RAxML-NG version: {path}')
    return match.group(1)


def raxml_version(path):
    return _version(path, Path(path).stat().st_mtime_ns)


def resolve_raxml_path(requested=None):
    """Prefer v2 on PATH; preserve explicit paths and ESPALIER_RAXML_PATH.

    Fall back to the first PATH executable when v2 is unavailable, so existing
    installations still work. Pass an absolute v1 path for historical replays.
    """
    if requested and requested != 'raxml-ng':
        return shutil.which(str(requested)) or str(requested)
    configured = os.environ.get('ESPALIER_RAXML_PATH')
    if configured:
        return shutil.which(configured) or configured
    candidates = []
    for directory in os.get_exec_path():
        candidate = shutil.which('raxml-ng', path=directory)
        if candidate and candidate not in candidates:
            candidates.append(candidate)
    for candidate in candidates:
        try:
            if int(raxml_version(candidate).split('.')[0]) >= 2:
                return candidate
        except (OSError, ValueError, subprocess.SubprocessError):
            continue
    return candidates[0] if candidates else 'raxml-ng'
