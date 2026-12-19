# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Optional streamed raw-data verification; metadata checks remain the fast default."""
import hashlib
import os
from pathlib import Path


def content_signatures(sources):
    """Hash file bytes and relative paths; absolute location does not affect identity.

    This is explicit I/O, never called during ordinary UI reruns. Changes observed
    while reading are rejected. In-memory simulated runs cannot verify raw bytes.
    """
    entries = list(sources.items()) if isinstance(sources, dict) else [(Path(p).name, p) for p in sources]
    names = [str(name).casefold() for name, _ in entries]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate injection filenames cannot be verified unambiguously.")
    result = {}
    for name, source in entries:
        if not isinstance(source, (str, os.PathLike)):
            raise ValueError("Content verification needs local raw files, not an in-memory run.")
        root = Path(source)
        if not root.exists():
            raise ValueError(f"Raw source is unavailable: {name}")
        if root.is_dir():
            files = []
            def onerror(error):
                raise error
            for folder, _, children in os.walk(root, onerror=onerror):
                files.extend(Path(folder) / child for child in children)
            files.sort(key=lambda p: p.relative_to(root).as_posix())
        else:
            files = [root]
        if not files:
            raise ValueError(f"Raw folder is empty: {name}")
        digest, total = hashlib.sha256(), 0
        for path in files:
            before = path.stat()
            relative = path.relative_to(root).as_posix() if root.is_dir() else ''
            identifier = relative.encode('utf-8')
            digest.update(len(identifier).to_bytes(8, 'big'))
            digest.update(identifier)
            digest.update(before.st_size.to_bytes(8, 'big'))
            count = 0
            with path.open('rb') as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b''):
                    digest.update(block)
                    count += len(block)
            after = path.stat()
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns) or count != before.st_size:
                raise ValueError(f"Raw source changed while verifying: {name}")
            total += count
        result[str(name)] = {'sha256': digest.hexdigest(), 'bytes': total, 'files': len(files),
                             'algorithm': 'SHA-256 paths-and-bytes v1'}
    return result
