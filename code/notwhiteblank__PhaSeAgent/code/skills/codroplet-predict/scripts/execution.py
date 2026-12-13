"""Small execution primitives shared by the CoDropleT batch stages."""
import hashlib
import json
import os
from pathlib import Path
import signal
import shutil
import subprocess
import time


class StageError(RuntimeError):
    def __init__(self, code, message):
        self.code = code
        super().__init__(message)


def key(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def fingerprint(path):
    path = Path(path)
    with path.open('rb') as stream:
        if hasattr(hashlib, 'file_digest'):
            return hashlib.file_digest(stream, 'sha256').hexdigest()
        hasher = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            hasher.update(chunk)
        return hasher.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def cache_artifact(source, target, expected_sha):
    """Keep cached results independent of a previous task's output directory."""
    source, target = Path(source), Path(target)
    if target.exists():
        if fingerprint(target) != expected_sha:
            raise StageError('cache_changed', f'Cached artifact changed: {target}')
        return str(target.resolve())
    if fingerprint(source) != expected_sha:
        raise StageError('cache_changed', f'Artifact changed: {source}')
    target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.with_suffix(target.suffix + '.tmp')
    shutil.copyfile(source, temp)
    temp.replace(target)
    return str(target.resolve())


def read_fasta(path):
    records = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records or not name:
                raise StageError('invalid_input', 'Duplicate/empty FASTA ID')
            records[name] = ''
        elif line.strip():
            if name is None:
                raise StageError('invalid_input', 'Sequence before FASTA header')
            records[name] += line.strip().upper()
    if not records or any(not s or set(s) - set('ACDEFGHIKLMNPQRSTVWY') for s in records.values()):
        raise StageError('invalid_input', 'Submit nonempty canonical amino-acid sequences')
    return records


def run(argv, log, timeout, env=None):
    """Bound the whole process tree; preserve logs and classify failures."""
    started = time.monotonic()
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('w') as stream:
        try:
            child = subprocess.Popen([str(x) for x in argv], stdout=stream, stderr=subprocess.STDOUT,
                                     env=env, start_new_session=True)
        except PermissionError as exc:
            raise StageError('permission_denied', str(exc)) from exc
        except FileNotFoundError as exc:
            raise StageError('missing_dependency', str(exc)) from exc
        try:
            rc = child.wait(timeout=timeout)
        except BaseException as exc:
            os.killpg(child.pid, signal.SIGTERM)
            try:
                child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL)
                child.wait()
            if isinstance(exc, subprocess.TimeoutExpired):
                raise StageError('timeout', f'Exceeded {timeout}s; log: {log}') from exc
            raise
    if rc:
        with log.open('rb') as stream:
            stream.seek(max(0, log.stat().st_size - 16000))
            text = stream.read().decode(errors='replace')
        code = ('permission_denied' if 'Permission denied' in text or 'PermissionError' in text else
                'gpu_memory' if 'out of memory' in text.lower() or 'RESOURCE_EXHAUSTED' in text else
                'missing_dependency' if 'ModuleNotFoundError' in text else 'execution_failed')
        raise StageError(code, f'Process exited {rc}; log: {log}')
    return {'seconds': round(time.monotonic() - started, 3), 'log': str(log)}


def configure_platform(platform, threads):
    os.environ.update(XLA_PYTHON_CLIENT_PREALLOCATE='false', OMP_NUM_THREADS=str(threads),
                      TF_NUM_INTRAOP_THREADS=str(threads), TF_NUM_INTEROP_THREADS='1')
    if platform != 'auto':
        os.environ['JAX_PLATFORMS'] = 'cuda' if platform == 'gpu' else platform
    if platform == 'gpu':
        os.environ.pop('LD_LIBRARY_PATH', None)
        if hasattr(os, 'sched_setaffinity'):
            os.sched_setaffinity(0, set(sorted(os.sched_getaffinity(0))[:threads]))
        import jax
        if not any(d.platform == 'gpu' for d in jax.devices()):
            raise StageError('gpu_unavailable', 'GPU requested, but no GPU is available')
    elif platform == 'cpu':
        os.environ['CUDA_VISIBLE_DEVICES'] = ''
        if hasattr(os, 'sched_setaffinity'):
            os.sched_setaffinity(0, set(sorted(os.sched_getaffinity(0))[:threads]))
