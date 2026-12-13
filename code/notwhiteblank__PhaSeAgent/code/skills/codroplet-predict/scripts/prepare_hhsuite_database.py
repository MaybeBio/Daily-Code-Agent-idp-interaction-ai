#!/usr/bin/env python3
"""Restore an existing, uncompressed HHsuite archive as user-owned resources.

No ownership/permission changes are made to the source. Completed members are
reused; interrupted copies resume at the saved byte offset and are MD5 checked
against the archive's own checksum list before atomic publication.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile
import time


SUFFIXES = [f'_{kind}.{ext}' for kind in ('a3m', 'cs219', 'hhm') for ext in ('ffdata', 'ffindex')]


def save(path, value):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def restore(archive, destination, prefix):
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / '.restore.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _restore(archive, destination, prefix)


def _restore(archive, destination, prefix):
    destination.mkdir(parents=True, exist_ok=True)
    manifest = destination / 'database.json'
    source_stat = archive.stat()
    identity = {'archive': str(archive.resolve()), 'size': source_stat.st_size,
                'mtime_ns': source_stat.st_mtime_ns, 'prefix': prefix}
    previous = json.loads(manifest.read_text()) if manifest.exists() else {}
    if previous and previous.get('source') != identity:
        raise ValueError('Destination belongs to another archive/version')
    state = {'source': identity, 'status': 'restoring', 'files': previous.get('files', {})}
    with tarfile.open(archive, 'r:') as tar:
        members = {m.name: m for m in tar.getmembers()}
        names = [prefix + s for s in SUFFIXES]
        if any(n not in members or not members[n].isfile() for n in names):
            raise ValueError('Archive lacks the six regular HHsuite database files')
        sums_name = prefix + '.md5sums'
        with tar.extractfile(members[sums_name]) as stream:
            sums_text = stream.read().decode()
        sums = {}
        for line in sums_text.splitlines():
            digest, name = line.split(maxsplit=1)
            sums[name.lstrip('*').removeprefix('./')] = digest
        if any(n not in sums for n in names):
            raise ValueError('Archive checksum list does not cover the database')
        remaining = sum(max(0, members[n].size - (
            (destination / n).stat().st_size if (destination / n).exists() else
            (destination / (n + '.partial')).stat().st_size if (destination / (n + '.partial')).exists() else 0
        )) for n in names)
        if shutil.disk_usage(destination).free < remaining + 1024**3:
            raise OSError('Insufficient space for database restoration')
        save(manifest, state)
        for name in names:
            target = destination / name
            member = members[name]
            known = state['files'].get(name)
            if target.exists():
                st = target.stat()
                if known and known['md5'] == sums[name] and st.st_size == known['size'] and st.st_mtime_ns == known['mtime_ns']:
                    continue
                with target.open('rb') as stream:
                    if hasattr(hashlib, 'file_digest'):
                        digest = hashlib.file_digest(stream, 'md5').hexdigest()
                    else:
                        hasher = hashlib.md5()
                        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                            hasher.update(chunk)
                        digest = hasher.hexdigest()
                if st.st_size != member.size or digest != sums[name]:
                    raise ValueError(f'{name}: existing file differs; preserve it and use another destination')
            else:
                partial = destination / (name + '.partial')
                digest = hashlib.md5()
                offset = partial.stat().st_size if partial.exists() else 0
                if offset > member.size:
                    raise ValueError(f'{name}: invalid partial copy size')
                if offset:
                    with partial.open('rb') as stream:
                        while chunk := stream.read(8 * 1024**2):
                            digest.update(chunk)
                with tar.extractfile(member) as src, partial.open('ab') as dst:
                    src.seek(offset)
                    last = 0
                    while chunk := src.read(8 * 1024**2):
                        dst.write(chunk)
                        digest.update(chunk)
                        offset += len(chunk)
                        now = time.monotonic()
                        if now - last > 30:
                            print(json.dumps({'file': name, 'bytes': offset, 'total': member.size}), flush=True)
                            last = now
                if offset != member.size or digest.hexdigest() != sums[name]:
                    raise ValueError(f'{name}: archive copy checksum differs')
                partial.chmod(0o644)
                partial.replace(target)
            st = target.stat()
            state['files'][name] = {'size': st.st_size, 'mtime_ns': st.st_mtime_ns, 'md5': sums[name]}
            save(manifest, state)
        (destination / sums_name).write_text(sums_text)
        state.update(status='completed', database_prefix=str((destination / prefix).resolve()),
                     database_id=hashlib.sha256(json.dumps(sums, sort_keys=True).encode()).hexdigest())
        save(manifest, state)
        return state


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--prefix', required=True, help='Basename inside archive, e.g. UniRef30_2023_02')
    a = p.parse_args()
    if Path(a.prefix).name != a.prefix or a.prefix in ('', '.', '..'):
        p.error('prefix must be a basename')
    print(json.dumps(restore(a.archive, a.out, a.prefix), indent=2))


if __name__ == '__main__':
    main()
