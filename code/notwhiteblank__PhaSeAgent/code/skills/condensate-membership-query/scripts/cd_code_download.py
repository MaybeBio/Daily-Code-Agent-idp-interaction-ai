#!/usr/bin/env python3
"""List and download CD-CODE's official public release files without a browser."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import time
from urllib.parse import quote, unquote, urlparse
import urllib.request
import xml.etree.ElementTree as ET

SHARE = 'https://owncloud.mpi-cbg.de/index.php/s/OuBpmU7S8cbXuNb'
DAV = 'https://owncloud.mpi-cbg.de/remote.php/dav/public-files/OuBpmU7S8cbXuNb/'
LIST_LIMIT = 2 * 1024 * 1024
NS = {'d': 'DAV:'}
PROPS = b'<?xml version="1.0"?><d:propfind xmlns:d="DAV:"><d:prop><d:getcontentlength/><d:getcontenttype/><d:resourcetype/><d:getlastmodified/><d:getetag/></d:prop></d:propfind>'


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError('Public download redirected; verify the official source before continuing')


def request(url, method='GET', data=None):
    headers = {'Accept-Encoding': 'identity', 'User-Agent': 'condensate-membership-query/1.0'}
    if method == 'PROPFIND':
        headers.update({'Depth': '1', 'Content-Type': 'application/xml'})
    return urllib.request.build_opener(NoRedirect()).open(
        urllib.request.Request(url, data, headers, method=method), timeout=30)


def parse_listing(data):
    if b'<!DOCTYPE' in data.upper() or b'<!ENTITY' in data.upper():
        raise ValueError('Unexpected XML declaration in listing')
    root = ET.fromstring(data)
    if root.tag != '{DAV:}multistatus':
        raise ValueError('Expected a DAV multistatus, not an HTML page or error response')
    base = urlparse(DAV)
    files = []
    for response in root.findall('d:response', NS):
        raw = response.findtext('d:href', default='', namespaces=NS)
        href = urlparse(raw)
        if href.netloc and (href.scheme != base.scheme or href.netloc != base.netloc):
            raise ValueError('Listing contains an external file URL')
        path = unquote(href.path)
        if not path.startswith(base.path) or href.query or href.fragment:
            raise ValueError('Listing contains an out-of-scope file path')
        name = path[len(base.path):]
        if not name:
            continue
        if '/' in name or '\\' in name or name in {'.', '..'} or any(ord(c) < 32 for c in name):
            raise ValueError('Listing contains an unsupported nested or unsafe path')
        props = next((p.find('d:prop', NS) for p in response.findall('d:propstat', NS)
                      if p.findtext('d:status', default='', namespaces=NS).split()[1:2] == ['200']), None)
        if props is None or props.find('d:resourcetype/d:collection', NS) is not None:
            continue
        length = props.findtext('d:getcontentlength', default='', namespaces=NS)
        if not length.isdigit():
            raise ValueError(f'Missing file size for {name}')
        files.append({'name': name, 'bytes': int(length),
                      'contentType': props.findtext('d:getcontenttype', default='', namespaces=NS),
                      'modified': props.findtext('d:getlastmodified', default='', namespaces=NS),
                      'etag': props.findtext('d:getetag', default='', namespaces=NS),
                      'url': DAV + quote(name, safe='')})
    if len({f['name'] for f in files}) != len(files):
        raise ValueError('Duplicate release filenames')
    return sorted(files, key=lambda f: f['name'])


def list_files():
    with request(DAV, 'PROPFIND', PROPS) as response:
        if response.status != 207:
            raise ValueError(f'Expected listing status 207, got {response.status}')
        data = response.read(LIST_LIMIT + 1)
    if len(data) > LIST_LIMIT:
        raise ValueError('Release listing exceeds metadata budget')
    return parse_listing(data)


def copy_bounded(source, target, expected, maximum):
    if expected > maximum:
        raise ValueError(f'Listed size {expected} exceeds max-bytes {maximum}')
    digest = hashlib.sha256()
    count = 0
    while True:
        chunk = source.read(min(65536, maximum - count + 1))
        if not chunk:
            break
        count += len(chunk)
        if count > maximum:
            raise ValueError('Response exceeds max-bytes')
        if count == len(chunk) and chunk.lstrip().lower().startswith((b'<!doctype html', b'<html')):
            raise ValueError('Received an HTML page instead of a release file')
        target.write(chunk)
        digest.update(chunk)
    if count != expected:
        raise ValueError(f'Listing declared {expected} bytes, received {count}; re-list the release')
    return count, digest.hexdigest()


def validate_json(path):
    text = path.read_text(encoding='utf-8-sig')
    try:
        json.loads(text)
        return 'json'
    except json.JSONDecodeError:
        # Some official .json releases are newline-delimited JSON, despite the suffix.
        lines = text.splitlines()
        if len(lines) < 2 or any(not line.strip() for line in lines):
            raise
        for line in lines:
            json.loads(line)
        return 'jsonl'


def download(file, directory, maximum):
    if file['bytes'] > maximum:
        raise ValueError(f"{file['name']}: listed size {file['bytes']} exceeds max-bytes {maximum}")
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / file['name']
    sidecar = directory / (file['name'] + '.source.json')
    if target.exists() or sidecar.exists():
        raise ValueError(f'{target} already exists; verify and reuse it or select another output directory')
    with tempfile.TemporaryDirectory(prefix='.cd-code-', dir=directory) as temporary:
        staged = Path(temporary) / file['name']
        with request(file['url']) as response, staged.open('wb') as output:
            if response.status != 200 or 'text/html' in response.headers.get('Content-Type', '').lower():
                raise ValueError('Expected a release file with status 200')
            count, digest = copy_bounded(response, output, file['bytes'], maximum)
        serialization = validate_json(staged) if staged.suffix.lower() == '.json' else None
        metadata = {**file, 'shareURL': SHARE, 'retrievedAt': datetime.now(timezone.utc).isoformat(),
                    'downloadedBytes': count, 'sha256': digest, 'maxBytes': maximum}
        if serialization:
            metadata['serialization'] = serialization
        # Exclusive destinations preserve existing scientific inputs, including a concurrent writer's file.
        with target.open('xb') as output, staged.open('rb') as source:
            shutil.copyfileobj(source, output)
        with sidecar.open('x') as output:
            json.dump(metadata, output, ensure_ascii=False, indent=2)
            output.write('\n')
    return {**metadata, 'path': str(target)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['list', 'download'])
    parser.add_argument('filenames', nargs='*')
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--max-bytes', type=int, default=20 * 1024 * 1024, help='Per-file limit; default 20 MiB')
    args = parser.parse_args()
    if args.max_bytes < 1 or args.max_bytes > 100 * 1024 * 1024:
        parser.error('max-bytes must be between 1 and 104857600')
    if args.mode == 'download' and (not args.filenames or args.output_dir is None):
        parser.error('download needs exact filenames from list and --output-dir')
    try:
        files = list_files()
        if args.mode == 'list':
            print(json.dumps({'shareURL': SHARE, 'files': files}, ensure_ascii=False, indent=2))
            return
        available = {f['name']: f for f in files}
        if len(set(args.filenames)) != len(args.filenames) or any(n not in available for n in args.filenames):
            raise ValueError('Use unique exact filenames returned by list; nested paths and invented filenames are not accepted')
        if any(available[n]['bytes'] > args.max_bytes for n in args.filenames):
            raise ValueError('At least one listed file exceeds max-bytes; no file was downloaded')
        result = []
        for name in args.filenames:
            time.sleep(1)
            result.append(download(available[name], args.output_dir, args.max_bytes))
        print(json.dumps({'files': result}, ensure_ascii=False, indent=2))
    except (OSError, ValueError, ET.ParseError) as error:
        print(json.dumps({'error': type(error).__name__, 'message': str(error)}, ensure_ascii=False), file=sys.stderr)
        raise SystemExit(2)


if __name__ == '__main__':
    main()
