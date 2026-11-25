"""Copy one browser upload to disk in bounded chunks without materialising a bytes copy."""
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
import hashlib
import os
import tempfile
from jilfema.limits import MAX_UPLOAD_BYTES, UPLOAD_CHUNK_BYTES


@dataclass
class StagedUpload:
    path: str
    name: str
    size: int
    sha256: str
    retained: bool = False

    def retain(self):
        """Keep a backing file that an indexed run will read after import."""
        self.retained = True


@contextmanager
def stage_upload(upload, folder=None, max_bytes=MAX_UPLOAD_BYTES, chunk_bytes=UPLOAD_CHUNK_BYTES):
    if chunk_bytes <= 0 or max_bytes <= 0:
        raise ValueError('Upload limits must be positive.')
    declared = getattr(upload, 'size', None)
    if declared is not None and declared > max_bytes:
        raise ValueError('The upload exceeds the 30 GiB per-file limit.')
    name = str(upload.name).replace('\\', '/').rsplit('/', 1)[-1]
    position = upload.tell()
    path = None
    staged = None
    try:
        upload.seek(0)
        digest = hashlib.sha256()
        size = 0
        with tempfile.NamedTemporaryFile(suffix='_' + name, dir=folder, delete=False) as file:
            path = file.name
            while True:
                chunk = upload.read(chunk_bytes)
                if not chunk:
                    break
                size += len(chunk)
                if size > max_bytes:
                    raise ValueError('The upload exceeds the 30 GiB per-file limit.')
                digest.update(chunk)
                file.write(chunk)
        staged = StagedUpload(path, name, size, digest.hexdigest())
        yield staged
    finally:
        try:
            upload.seek(position)
        finally:
            if path is not None and (staged is None or not staged.retained):
                try:
                    os.unlink(path)
                except FileNotFoundError:
                    pass


def cleanup_uploaded_run(run):
    """Remove only the temporary backing file owned by this uploader, never local source files."""
    path=getattr(run,'_uploaded_backing_path',None)
    if path is None:
        return False
    with getattr(run,'_lock',nullcontext()):
        if hasattr(run,'_reopen'):
            run._reopen()
        try:
            os.unlink(path)
        except FileNotFoundError:
            pass
    run._uploaded_backing_path=None
    return True
