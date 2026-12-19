# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Select a reproducible Python 3.12 package profile without removing compatibility installs."""
from pathlib import Path
import hashlib
import os
import sys


def installation_plan(app, version=None, profile=None):
    app = Path(app)
    version = sys.version_info[:2] if version is None else tuple(version[:2])
    profile = os.environ.get('JILFEMA_DEPENDENCY_PROFILE', 'auto') if profile is None else profile
    if profile not in ('auto', 'tested', 'compatible'):
        raise ValueError('JILFEMA_DEPENDENCY_PROFILE must be auto, tested or compatible.')
    tested = app / 'requirements-tested-py312.txt'
    constraints = app / 'constraints-py312.txt'
    use_tested = profile != 'compatible' and version == (3, 12) and tested.is_file() and constraints.is_file()
    if profile == 'tested' and not use_tested:
        raise ValueError('The tested package profile requires Python 3.12 and the complete source ZIP.')
    files = [app / 'requirements.txt'] + ([tested, constraints] if use_tested else [])
    signature = b'\n'.join(path.read_bytes().replace(b'\r\n', b'\n') for path in files)
    return (tested if use_tested else files[0]), signature


if __name__ == '__main__':
    try:
        file, signature = installation_plan(Path(__file__).resolve().parent)
        print(hashlib.sha256(signature).hexdigest() if '--signature' in sys.argv else file)
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1)
