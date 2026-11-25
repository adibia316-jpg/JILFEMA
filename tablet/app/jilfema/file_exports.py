# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Chunked local table exports without creating a browser download byte copy."""

import os
import tempfile
from pathlib import Path

from jilfema.limits import MAX_UPLOAD_BYTES


def write_csv(
    frame, destination, *, max_bytes=MAX_UPLOAD_BYTES, overwrite=False, index=False
):
    destination = Path(destination).expanduser()
    if destination.suffix.lower() != ".csv":
        raise ValueError("Use a .csv filename for a large local table export.")
    if not destination.parent.is_dir():
        raise ValueError("The export folder does not exist.")
    if destination.exists() and not overwrite:
        raise ValueError(
            "That file already exists. Choose a different filename or enable overwrite."
        )
    if max_bytes <= 0:
        raise ValueError("Export size limit must be positive.")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=destination.parent, suffix=".csv.part", delete=False
        ) as output:
            temporary = output.name

            class Sink:
                size = 0

                def write(self, text):
                    data = text.encode("utf-8")
                    if self.size + len(data) > max_bytes:
                        raise ValueError(
                            "The export exceeds the configured 30 GiB file limit."
                        )
                    output.write(data)
                    self.size += len(data)
                    return len(text)

            sink = Sink()
            frame.to_csv(sink, index=index, chunksize=10000)
            output.flush()
        if destination.exists() and not overwrite:
            raise ValueError(
                "The destination was created during export; choose another filename."
            )
        os.replace(temporary, destination)
        temporary = None
        return {
            "Path": str(destination.resolve()),
            "Bytes": sink.size,
            "Rows": len(frame),
        }
    finally:
        if temporary is not None:
            Path(temporary).unlink(missing_ok=True)
