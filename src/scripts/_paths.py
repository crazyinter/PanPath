"""Project-root resolver shared by the workflow scripts.

The root is resolved without any hard-coded absolute path.

1. If the ``PANPATH_ROOT`` environment variable is set and points to a
   directory, it is used.
2. Otherwise the repository root is inferred from this file's location
   (``src/scripts/_paths.py`` -> two levels up).

Usage in a sibling script::

    from _paths import ROOT
"""
import os
from pathlib import Path


def project_root():
    env = os.environ.get("PANPATH_ROOT")
    if env:
        candidate = Path(env).expanduser()
        if candidate.is_dir():
            return candidate.resolve()
    return Path(__file__).resolve().parents[2]


ROOT = project_root()
