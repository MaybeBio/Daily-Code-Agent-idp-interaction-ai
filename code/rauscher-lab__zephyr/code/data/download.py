import hashlib
import io
import os
import tempfile
import threading
import warnings
import zipfile
import zlib
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
import random
import shutil
import time

import requests
from tqdm import tqdm

import config

ZENODO_RECORD_ID = '23224748'
ZENODO_URL = "https://zenodo.org"

# Optional share token, only needed while the record is a draft.
token_filepath = Path(config.data_dir, 'zenodo_token.txt').resolve()
ZENODO_TOKEN = token_filepath.read_text().strip() if token_filepath.exists() else None
ZENODO_PARAMS = {"token": ZENODO_TOKEN} if ZENODO_TOKEN else {}
IS_DRAFT = ZENODO_TOKEN is not None  # a draft is only reachable with a share token

# The same files are mirrored on Figshare (DOI 10.6084/m9.figshare.35247592). Downloads use whichever of Zenodo and
# Figshare is faster, and switch to the other one if the transfer rate of the current one drops.
FIGSHARE_ITEM_ID = '35247592'
FIGSHARE_API_URL = "https://api.figshare.com"

# Optional Figshare personal token, only needed while the Figshare item is private.
figshare_token_filepath = Path(config.data_dir, 'figshare_token.txt').resolve()
FIGSHARE_TOKEN = figshare_token_filepath.read_text().strip() if figshare_token_filepath.exists() else None

# Where the files are downloaded from: "auto" (the faster of Zenodo and Figshare), "zenodo" or "figshare".
DOWNLOAD_SOURCE = os.environ.get("ZEPHYR_DOWNLOAD_SOURCE", "auto").strip().lower()
SOURCE_NAMES = ("zenodo", "figshare")

PROBE_MB = 4  # MB downloaded from each source to measure its speed
PROBE_SECONDS = 8  # longest time spent measuring the speed of one source
MONITOR_INTERVAL = 10  # seconds between two checks of the transfer rate
RATE_WINDOW = 30  # seconds over which the transfer rate is averaged
SLOW_FRACTION = 0.5  # the other source is measured when the rate falls below this fraction of the best rate so far
SWITCH_MARGIN = 1.5  # switch only to a source that is at least this many times faster than the current one
RECHECK_SECONDS = 300  # the other source is also measured this often during long downloads
SOURCE_CACHE_SECONDS = 600  # speed measurements are reused for this long by later downloads of the same file

# Optional client identification, in the format Zenodo asks for: "AppName/1.0 (+url; contact@email)". Unset by default.
USER_AGENT = os.environ.get("ZENODO_USER_AGENT")

# Partly downloaded datasets are staged here, outside the destination tree, and only moved into
# place once complete. Override with the ZENODO_STAGING_DIR environment variable - worth doing if
# the system temporary directory is a RAM disk (tmpfs) or sits on a smaller/slower filesystem than
# the destination, since a staged dataset is as large as the dataset itself.
PROJECT_NAME = getattr(config, "project_name", "zenodo")
STAGING_ROOT = Path(os.environ.get("ZENODO_STAGING_DIR",
                                   Path(tempfile.gettempdir()) / f"{PROJECT_NAME}_download_staging"))

DEFAULT_CHUNK_MB = 32  # MB fetched per Range request when reading the zip index
DEFAULT_WORKERS = 4  # files fetched in parallel: hides per-request latency (1 = sequential)
STREAM_PIECE = 256 * 1024  # bytes read per socket read; also the progress-bar update granularity
MAX_ATTEMPTS = 5
RETRY_STATUS = (408, 425, 429, 500, 502, 503, 504)
TIMEOUT = (30, 120)  # (connect, read) timeout in seconds

SESSION = requests.Session()
if USER_AGENT:
    SESSION.headers.update({"User-Agent": USER_AGENT})

_url_cache: dict[tuple, dict] = {}
_advice_given = False


def set_user_agent(user_agent: str):
    """
    Identifies this client to Zenodo, which reduces the chance of being throttled.
    Use the format "AppName/1.0 (+url; contact@email)", e.g.
        set_user_agent("MyProject/1.0 (+https://example.org/myproject; me@example.org)")
    """
    global USER_AGENT
    USER_AGENT = user_agent
    SESSION.headers.update({"User-Agent": user_agent})


def _advise_user_agent():
    """Printed once, when Zenodo throttles or refuses requests from an unidentified client."""
    global _advice_given
    if _advice_given:
        return
    _advice_given = True
    if USER_AGENT:
        print("  Zenodo is throttling this client despite a custom User-Agent. Wait a few minutes "
              "and retry; see https://blog.zenodo.org for current limits.")
    else:
        print("  Zenodo throttles unidentified clients. If this keeps happening, identify yours with\n"
              '    export ZENODO_USER_AGENT="MyProject/1.0 (+https://example.org/project; me@example.org)"\n'
              "  or call download.set_user_agent(...) before downloading.")


def _sleep_time(response: requests.Response | None, attempt: int) -> float:
    """Honours Retry-After when Zenodo sends it, otherwise exponential backoff with jitter."""
    if response is not None:
        retry_after = response.headers.get("Retry-After")
        if retry_after:
            try:
                return min(float(retry_after), 300.0)
            except ValueError:
                pass
    return min(2 ** attempt, 60) + random.uniform(0, 2)


def _request(method: str, url: str, max_attempts: int = MAX_ATTEMPTS, **kwargs) -> requests.Response:
    """GET/HEAD with retries on rate limits, server errors and dropped connections."""
    kwargs.setdefault("timeout", TIMEOUT)
    kwargs.setdefault("params", ZENODO_PARAMS)
    is_zenodo = url.startswith(ZENODO_URL)
    response = None
    for attempt in range(1, max_attempts + 1):
        try:
            response = SESSION.request(method, url, **kwargs)
        except (requests.ConnectionError, requests.Timeout) as error:
            if attempt == max_attempts:
                raise
            wait = _sleep_time(None, attempt)
            print(f"  {type(error).__name__}; retrying in {wait:.0f}s ({attempt}/{max_attempts})")
            time.sleep(wait)
            continue

        if response.status_code in (429, 403) and is_zenodo:
            _advise_user_agent()
        if response.status_code in RETRY_STATUS and attempt < max_attempts:
            wait = _sleep_time(response, attempt)
            server = "Zenodo" if is_zenodo else "the server"
            reason = f"rate-limited by {server}" if response.status_code == 429 else f"HTTP {response.status_code}"
            print(f"  {reason}; retrying in {wait:.0f}s ({attempt}/{max_attempts})")
            time.sleep(wait)
            continue
        return response
    return response


class BufferedRemoteZipStream(io.RawIOBase):
    """
    A single-threaded seekable stream caching large HTTP Range blocks in RAM
    to eliminate network latency from zipfile micro-reads.
    """

    def __init__(self, url: str, headers: dict = None, chunk_size: int = DEFAULT_CHUNK_MB, params: dict = None,
                 max_attempts: int = MAX_ATTEMPTS):
        self.url = url
        self.headers = headers or {}
        # Query parameters sent with every request (default: the Zenodo share token, if any)
        self._request_kwargs = {"max_attempts": max_attempts}
        if params is not None:
            self._request_kwargs["params"] = params
        self.chunk_size = chunk_size * 1024 * 1024
        self._pos = 0

        self._buffer = b""
        self._buffer_offset = 0

        response = _request("HEAD", self.url, headers=self.headers, allow_redirects=True, **self._request_kwargs)
        if response.status_code in (403, 405) or not response.headers.get("Content-Length"):
            response = _request("GET", self.url, headers=self.headers, stream=True, **self._request_kwargs)
            response.close()
        response.raise_for_status()

        content_length = response.headers.get("Content-Length")
        if not content_length:
            raise ValueError("Server did not return Content-Length required for Range requests.")
        self._length = int(content_length)
        if response.headers.get("Accept-Ranges", "").lower() == "none":
            raise ValueError("Server does not accept Range requests; partial download is impossible.")

    def seekable(self) -> bool:
        return True

    def readable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self._pos = offset
        elif whence == io.SEEK_CUR:
            self._pos += offset
        elif whence == io.SEEK_END:
            self._pos = self._length + offset

        self._pos = max(0, min(self._pos, self._length))
        return self._pos

    def tell(self) -> int:
        return self._pos

    def read(self, size: int = -1) -> bytes:
        if size == 0 or self._pos >= self._length:
            return b""

        if self._buffer and self._buffer_offset <= self._pos < self._buffer_offset + len(self._buffer):
            offset_in_buf = self._pos - self._buffer_offset
            if size > 0 and offset_in_buf + size <= len(self._buffer):
                data = self._buffer[offset_in_buf:offset_in_buf + size]
                self._pos += len(data)
                return data

        fetch_size = max(size if size > 0 else self.chunk_size, self.chunk_size)
        end = min(self._pos + fetch_size - 1, self._length - 1)

        headers = {**self.headers, "Range": f"bytes={self._pos}-{end}"}
        response = _request("GET", self.url, headers=headers, **self._request_kwargs)
        response.raise_for_status()

        content = response.content
        if response.status_code != 206:
            # Range ignored: the whole file was returned, so slice out the requested window
            content = content[self._pos:end + 1]

        self._buffer = content
        self._buffer_offset = self._pos

        data = self._buffer[:size] if size > 0 else self._buffer
        self._pos += len(data)
        return data


def get_zenodo_file_url(record_id: str, target_filename: str, is_draft: bool = IS_DRAFT) -> str:
    """
    Fetches download URL for a file on a Zenodo repository
    Args:
        record_id: record ID of the Zenodo repository
        target_filename: target filename in the repository
        is_draft: set to True if repository is a draft (requires a share token)

    Returns:
        download url
    """
    return get_zenodo_file_info(record_id, target_filename, is_draft=is_draft)['url']


def get_zenodo_file_info(record_id: str, target_filename: str, is_draft: bool = IS_DRAFT) -> dict:
    """
    Fetches the download URL, size and MD5 checksum of a file on a Zenodo repository
    Args:
        record_id: record ID of the Zenodo repository
        target_filename: target filename in the repository
        is_draft: set to True if repository is a draft (requires a share token)

    Returns:
        {'url': download URL, 'size': size in bytes or None, 'md5': MD5 checksum or None}
    """
    cache_key = (record_id, target_filename)
    if cache_key in _url_cache:
        return _url_cache[cache_key]

    api_url = f"{ZENODO_URL}/api/records/{record_id}"
    if is_draft:
        api_url += "/draft"

    response = _request("GET", api_url)
    if response.status_code in (403, 404) and is_draft:
        response = _request("GET", f"{ZENODO_URL}/api/records/{record_id}")  # published version
    if response.status_code in (401, 403):
        raise PermissionError(
            f"Zenodo denied access to record {record_id!r} ({response.status_code}). If the record is "
            f"not public yet, save the token of a share link in {token_filepath}."
        )
    if response.status_code == 404:
        raise FileNotFoundError(
            f"Zenodo record {record_id!r} was not found (404). If the record is not public yet, save the token of "
            f"a share link in {token_filepath}."
        )
    response.raise_for_status()

    data = response.json()
    files_data = data.get("files", {})
    files_list = files_data.get("entries", files_data) if isinstance(files_data, dict) else files_data
    if isinstance(files_list, dict):
        files_list = list(files_list.values())

    available = []
    for file_info in files_list:
        filename = file_info.get("key") or file_info.get("filename")
        available.append(filename)
        if filename == target_filename:
            links = file_info.get("links", {})
            download_url = links.get("content") or links.get("self") or links.get("download")
            if download_url:
                algorithm, _, checksum = (file_info.get("checksum") or "").partition(":")
                info = dict(url=download_url, size=file_info.get("size"),
                            md5=checksum if algorithm == "md5" and checksum else None)
                _url_cache[cache_key] = info
                return info

    raise FileNotFoundError(f"File {target_filename!r} not found in record/draft {record_id!r}. "
                            f"Available files: {sorted(f for f in available if f)}")


def get_figshare_file_info(item_id: str, target_filename: str) -> dict:
    """
    Fetches the download URL, size and MD5 checksum of a file on a Figshare item
    Args:
        item_id: ID of the Figshare item (the number at the end of its DOI)
        target_filename: target filename in the item

    Returns:
        {'url': download URL, 'size': size in bytes, 'md5': MD5 checksum or None, 'headers': headers to send}
    """
    cache_key = ("figshare", item_id, target_filename)
    if cache_key in _url_cache:
        return _url_cache[cache_key]

    # A private item is only listed for its owner. Version 3 of the API is tried first, version 2 second.
    if FIGSHARE_TOKEN:
        headers = {"Authorization": f"token {FIGSHARE_TOKEN}"}
        paths = [f"/v3/account/items/{item_id}/files", f"/v2/account/articles/{item_id}/files"]
    else:
        headers = {}
        paths = [f"/v3/items/{item_id}/files", f"/v2/articles/{item_id}/files"]
    response = None
    for path in paths:
        response = _request("GET", FIGSHARE_API_URL + path, params={"page_size": 1000}, headers=headers,
                            max_attempts=2, timeout=(15, 60))
        if response.ok:
            break
    if response.status_code in (401, 403, 404):
        raise FileNotFoundError(f"Figshare item {item_id!r} is not available ({response.status_code}). If it is "
                                f"not public yet, save a Figshare personal token in {figshare_token_filepath}.")
    response.raise_for_status()

    available = []
    for file_info in response.json():
        available.append(file_info.get("name"))
        if file_info.get("name") == target_filename and file_info.get("download_url"):
            # The Authorization header is not forwarded when the download is redirected to the storage host
            info = dict(url=file_info["download_url"], size=file_info.get("size"),
                        md5=file_info.get("computed_md5") or file_info.get("supplied_md5") or None, headers=headers)
            _url_cache[cache_key] = info
            return info
    raise FileNotFoundError(f"File {target_filename!r} not found in Figshare item {item_id!r}. "
                            f"Available files: {sorted(f for f in available if f)}")


@dataclass(eq=False)
class Source:
    """One copy of a file that can be downloaded with HTTP Range requests."""
    name: str
    url: str
    size: int | None = None
    md5: str | None = None
    params: dict = field(default_factory=dict)  # query parameters sent with every request
    headers: dict = field(default_factory=dict)  # headers sent with every request
    rate: float = 0.0  # last measured speed of one connection, in bytes/s

    def request(self, method: str = "GET", headers: dict = None, **kwargs) -> requests.Response:
        return _request(method, self.url, params=self.params, headers={**self.headers, **(headers or {})}, **kwargs)

    def open_stream(self, max_attempts: int = MAX_ATTEMPTS) -> BufferedRemoteZipStream:
        return BufferedRemoteZipStream(self.url, headers=self.headers, params=self.params, max_attempts=max_attempts)


_sources_cache: dict[tuple, dict] = {}
_unavailable_reported: set[tuple] = set()


def _same_file(a: Source, b: Source) -> bool:
    """True if two sources hold the same file, judged by MD5 checksum or, failing that, by size."""
    if a.md5 and b.md5:
        return a.md5.lower() == b.md5.lower()
    return a.size is not None and a.size == b.size


def get_sources(zip_filename: str, record_id: str = ZENODO_RECORD_ID, is_draft: bool = IS_DRAFT) -> list[Source]:
    """
    Finds the copies of a file on Zenodo and on Figshare (see DOWNLOAD_SOURCE). A Figshare copy is only used if it
    is identical to the Zenodo copy.
    """
    names = SOURCE_NAMES if DOWNLOAD_SOURCE == "auto" else (DOWNLOAD_SOURCE,)
    if any(name not in SOURCE_NAMES for name in names):
        raise ValueError(f"ZEPHYR_DOWNLOAD_SOURCE must be 'auto' or one of {SOURCE_NAMES}, not {DOWNLOAD_SOURCE!r}.")

    sources, errors = [], {}
    for name in names:
        try:
            if name == "zenodo":
                info = get_zenodo_file_info(record_id, zip_filename, is_draft=is_draft)
                sources.append(Source("Zenodo", info['url'], info['size'], info['md5'], params=ZENODO_PARAMS))
            else:
                info = get_figshare_file_info(FIGSHARE_ITEM_ID, zip_filename)
                sources.append(Source("Figshare", info['url'], info['size'], info['md5'], params={},
                                      headers=info['headers']))
        except (requests.RequestException, FileNotFoundError, PermissionError, ValueError) as error:
            errors[name] = error

    if not sources:
        details = "; ".join(f"{name}: {error}" for name, error in errors.items())
        raise FileNotFoundError(f"{zip_filename!r} could not be found ({details})")
    for name, error in errors.items():
        if (name, zip_filename) not in _unavailable_reported:
            _unavailable_reported.add((name, zip_filename))
            reason = str(error).split(". ")[0]
            print(f"  {name.capitalize()} copy of {zip_filename!r} unavailable ({reason}); "
                  f"downloading from {sources[0].name} only.")

    reference = sources[0]
    for source in sources[1:]:
        if not _same_file(reference, source):
            warnings.warn(f"The {source.name} copy of {zip_filename!r} differs from the {reference.name} copy "
                          f"(MD5 {source.md5} vs {reference.md5}); it is not used.")
    return [reference] + [source for source in sources[1:] if _same_file(reference, source)]


def measure_rate(source: Source, size_mb: float = None, max_seconds: float = None) -> float:
    """
    Measures the download speed of one connection to a source by downloading a few MB from the middle of the file.
    Args:
        source: source to measure
        size_mb: MB to download (default: PROBE_MB)
        max_seconds: longest time spent measuring (default: PROBE_SECONDS)

    Returns:
        speed in bytes/s (0 if the source could not be reached); also stored in source.rate
    """
    size_mb = PROBE_MB if size_mb is None else size_mb
    max_seconds = PROBE_SECONDS if max_seconds is None else max_seconds
    nbytes = int(size_mb * 1024 ** 2)
    start = max(0, (source.size or 0) // 2 - nbytes // 2)
    end = start + nbytes - 1
    if source.size:
        end = min(end, source.size - 1)
    received = 0
    started = time.monotonic()
    try:
        with source.request(headers={"Range": f"bytes={start}-{end}"}, stream=True, max_attempts=1,
                            timeout=(10, max_seconds)) as response:
            if response.status_code in (200, 206):
                for piece in response.iter_content(STREAM_PIECE):
                    received += len(piece)
                    if received >= nbytes or time.monotonic() - started > max_seconds:
                        break
    except requests.RequestException:
        pass
    source.rate = received / max(time.monotonic() - started, 1e-6)
    return source.rate


def _format_rate(rate: float) -> str:
    return f"{rate / 1024 ** 2:.1f} MB/s"


def select_sources(zip_filename: str, record_id: str = ZENODO_RECORD_ID, is_draft: bool = IS_DRAFT
                   ) -> tuple[list[Source], Source]:
    """
    Finds the copies of a file and picks the fastest one. The choice is remembered for SOURCE_CACHE_SECONDS, so that
    listing a .zip file and downloading from it do not measure the speeds twice.
    Returns:
        (all usable sources, the fastest source)
    """
    key = (zip_filename, record_id, is_draft, DOWNLOAD_SOURCE)
    cached = _sources_cache.get(key)
    if cached and time.monotonic() - cached['time'] < SOURCE_CACHE_SECONDS:
        return cached['sources'], cached['current']

    sources = get_sources(zip_filename, record_id=record_id, is_draft=is_draft)
    current = sources[0]
    if len(sources) > 1:
        for source in sources:
            measure_rate(source)
        fastest = max(sources, key=lambda s: s.rate)
        if fastest.rate > 0:
            current = fastest
        speeds = ", ".join(f"{s.name} {_format_rate(s.rate)}" for s in sources)
        print(f"Download speed of {zip_filename!r}: {speeds}; using {current.name}.")
    _sources_cache[key] = dict(time=time.monotonic(), sources=sources, current=current)
    return sources, current


def _remember_source(zip_filename: str, record_id: str, is_draft: bool, source: Source):
    """Makes later downloads of the same file start from the source a download ended on."""
    cached = _sources_cache.get((zip_filename, record_id, is_draft, DOWNLOAD_SOURCE))
    if cached:
        cached['current'] = source


def _open_zip(sources: list[Source], preferred: Source) -> tuple[zipfile.ZipFile, Source]:
    """Reads the zip index from the preferred source, or from another one if that fails."""
    ordered = [preferred] + sorted((s for s in sources if s is not preferred), key=lambda s: -s.rate)
    max_attempts = 2 if len(ordered) > 1 else MAX_ATTEMPTS  # with a fallback, give up on a source quickly
    for source in ordered:
        try:
            return zipfile.ZipFile(source.open_stream(max_attempts=max_attempts)), source
        except (requests.RequestException, ValueError, zipfile.BadZipFile, OSError) as error:
            if source is ordered[-1]:
                raise
            print(f"  Could not read {source.name} ({error}); trying {ordered[ordered.index(source) + 1].name}.")


class SourceMonitor:
    """
    Watches the transfer rate of a download and switches it to another source when that source is clearly faster.

    The rate of the current source is compared, per connection, with the best rate seen so far. When it falls below
    SLOW_FRACTION of it (or every RECHECK_SECONDS), the speed of the other sources is measured, and the download
    switches to the fastest of them if it is at least SWITCH_MARGIN times faster than the current rate. Open
    connections notice the switch and continue from the same byte on the new source, so nothing is downloaded twice.
    """

    def __init__(self, sources: list[Source], current: Source, write=print):
        self.sources = sources
        self.current = current
        self.used = [current]
        self.generation = 0  # increases at every switch
        self._write = write
        self._lock = threading.Lock()
        self._samples = deque()
        self._readers = set()  # open connections
        self._best = current.rate  # best rate of one connection to the current source
        self._last_switch = self._last_check = time.monotonic()
        self._stop = threading.Event()
        self._thread = None

    def record(self, nbytes: int):
        with self._lock:
            self._samples.append((time.monotonic(), nbytes))

    def stream_opened(self, reader):
        with self._lock:
            self._readers.add(reader)

    def stream_closed(self, reader):
        with self._lock:
            self._readers.discard(reader)

    def connection_rate(self) -> tuple[float, int]:
        """Returns the rate of one connection over the last RATE_WINDOW seconds, and the number of open connections."""
        with self._lock:
            cutoff = time.monotonic() - RATE_WINDOW
            while self._samples and self._samples[0][0] < cutoff:
                self._samples.popleft()
            total = sum(nbytes for _, nbytes in self._samples)
            streams = len(self._readers)
        return total / RATE_WINDOW / max(streams, 1), streams

    def _switch(self, source: Source, reason: str):
        with self._lock:
            if source is self.current:
                return
            self._write(f"  {reason}; switching to {source.name}.")
            self.current = source
            if source not in self.used:
                self.used.append(source)
            self._best = source.rate
            self._samples.clear()
            self._last_switch = self._last_check = time.monotonic()
            self.generation += 1
            readers = list(self._readers)
        for reader in readers:
            reader.interrupt()  # connections stalled on the old source would otherwise wait for their read timeout

    def check(self):
        """Measures the other sources if the current one is slow (or has not been compared for a while)."""
        if len(self.sources) < 2:
            return
        now = time.monotonic()
        if now - self._last_switch < RATE_WINDOW:
            return  # the rate of the current source is not known yet
        rate, streams = self.connection_rate()
        if streams == 0:
            return
        self._best = max(self._best, rate)
        slow = rate < SLOW_FRACTION * self._best
        if now - self._last_check < (RATE_WINDOW if slow else RECHECK_SECONDS):
            return
        self._last_check = now
        current = self.current
        others = [s for s in self.sources if s is not current]
        for source in others:
            measure_rate(source)
        fastest = max(others, key=lambda s: s.rate)
        if fastest.rate > SWITCH_MARGIN * rate:
            current.rate = rate
            self._switch(fastest, f"{current.name}: {_format_rate(rate)} per connection, "
                                  f"{fastest.name}: {_format_rate(fastest.rate)}")

    def fail_over(self, failed: Source):
        """Moves the download away from a source whose connections keep failing."""
        others = [s for s in self.sources if s is not failed]
        if others and self.current is failed:
            self._switch(max(others, key=lambda s: s.rate), f"{failed.name} connection failed")

    def _run(self):
        while not self._stop.wait(MONITOR_INTERVAL):
            try:
                self.check()
            except Exception as error:  # the monitor must never stop the download
                self._write(f"  Download monitor error: {error}")

    def __enter__(self):
        if len(self.sources) > 1:
            self._thread = threading.Thread(target=self._run, name="download-monitor", daemon=True)
            self._thread.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=PROBE_SECONDS + 15)


def get_zenodo_zip_content(record_id: str, zip_filename: str) -> list[Path]:
    """Lists the files and directories contained in a .zip file stored on Zenodo (or its Figshare copy)."""
    sources, current = select_sources(zip_filename, record_id=record_id)
    zf, _ = _open_zip(sources, current)
    with zf:
        names = zf.namelist()

    # Include directories that are implied by file paths but have no entry of their own
    paths = set()
    for name in names:
        path = Path(name)
        paths.add(path)
        paths.update(path.parents)
    paths.discard(Path('.'))
    return sorted(paths)


def extract_file(zf: zipfile.ZipFile, member: zipfile.ZipInfo, staging_dir: Path,
                 chunk_size: int = 1024 * 1024, on_bytes=None):
    """
    Extracts a member through the shared zipfile stream (fallback path).
    Not thread-safe: the caller must hold a lock on zf.
    """
    staged_file_path = staging_dir / member.filename
    staged_file_path.parent.mkdir(parents=True, exist_ok=True)

    existing_size = staged_file_path.stat().st_size if staged_file_path.exists() else 0
    if member.file_size == 0:
        staged_file_path.touch()  # an empty member still has to produce an empty file
        return
    if existing_size >= member.file_size:
        return

    mode = "ab" if existing_size > 0 else "wb"
    with zf.open(member) as src_file, staged_file_path.open(mode) as dst_file:
        if existing_size > 0:
            src_file.seek(existing_size)
        while True:
            chunk = src_file.read(chunk_size)
            if not chunk:
                break
            dst_file.write(chunk)
            if on_bytes:
                on_bytes(len(chunk))


class UnsupportedMember(Exception):
    """Raised when a zip member cannot be fetched with a plain Range request."""


MIN_GROUP_MB = 8  # smallest span covered by one request when splitting work across workers
MAX_GAP_MB = 1  # unselected bytes worth streaming past rather than paying a new round trip


def is_streamable(member: zipfile.ZipInfo) -> bool:
    """True if a member can be fetched with a plain Range request and decompressed with zlib."""
    return (not member.flag_bits & 0x1
            and member.compress_type in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED))


def _open_range(source: Source, start: int, end: int, max_attempts: int = MAX_ATTEMPTS) -> requests.Response:
    """Opens a streamed Range request for bytes start to end (inclusive) of a source."""
    response = source.request(headers={"Range": f"bytes={start}-{end}"}, stream=True, max_attempts=max_attempts)
    response.raise_for_status()
    if response.status_code != 206:
        response.close()
        raise UnsupportedMember(f"{source.name} ignored the Range request")
    return response


class _RangeReader:
    """
    Sequential reader over bytes start to end of a remote file, reporting bytes to a progress callback.

    The bytes come from the current source of the monitor. When the monitor switches source, or when the connection
    drops, the reader reconnects and continues from the next byte it needs.
    """

    def __init__(self, monitor: SourceMonitor, start: int, end: int, on_bytes=None):
        self._monitor = monitor
        self._end = end
        self._next = start  # next byte to request
        self._response = None
        self._pieces = iter(())
        self._buffer = b""
        self._on_bytes = on_bytes
        self.pos = start
        self._connect()

    def _connect(self):
        """(Re)opens the request on the current source, from the next byte needed."""
        self.close()
        retries = 1 if len(self._monitor.sources) > 1 else MAX_ATTEMPTS  # with a fallback, fail over quickly
        for attempt in range(1, MAX_ATTEMPTS + 1):
            self._generation = self._monitor.generation
            self._source = self._monitor.current
            if self._next > self._end:
                return
            try:
                self._response = _open_range(self._source, self._next, self._end, max_attempts=retries)
                self._pieces = self._response.iter_content(STREAM_PIECE)
                return
            except requests.RequestException:
                if attempt == MAX_ATTEMPTS:
                    raise
                self._monitor.fail_over(self._source)
                time.sleep(_sleep_time(None, attempt))

    def close(self):
        if self._response is not None:
            self._response.close()
            self._response = None
        self._pieces = iter(())

    def interrupt(self):
        """Called by the monitor when it switches source: unblocks a read waiting on a stalled connection."""
        response = self._response
        if response is not None and self._source is not self._monitor.current:
            response.close()

    def _pull(self) -> bool:
        failures = 0
        while True:
            if self._monitor.generation != self._generation:
                self._connect()  # the monitor switched source
            try:
                piece = next(self._pieces, None)
                error = None
            except Exception as exception:
                if self._monitor.generation != self._generation:
                    continue  # the monitor closed this connection to switch source
                if not isinstance(exception, (requests.ConnectionError, requests.Timeout,
                                              requests.exceptions.ChunkedEncodingError)):
                    raise
                piece, error = None, exception
            if piece is None and self._next <= self._end and error is None:
                if self._monitor.generation != self._generation:
                    continue
                error = IOError("connection closed early")
            if error is not None:
                failures += 1
                if failures >= MAX_ATTEMPTS:
                    raise error
                print(f"  {type(error).__name__} from {self._source.name}; reconnecting ({failures}/{MAX_ATTEMPTS})")
                self._monitor.fail_over(self._source)
                time.sleep(_sleep_time(None, failures))
                self._connect()
                continue
            if piece is None:
                return False
            if piece:
                self._next += len(piece)
                self._buffer += piece
                if self._on_bytes:
                    self._on_bytes(len(piece))
                return True

    def read_upto(self, size: int) -> bytes:
        while not self._buffer:
            if not self._pull():
                return b""
        data, self._buffer = self._buffer[:size], self._buffer[size:]
        self.pos += len(data)
        return data

    def read_exact(self, size: int) -> bytes:
        parts, remaining = [], size
        while remaining > 0:
            piece = self.read_upto(remaining)
            if not piece:
                raise IOError(f"stream ended {remaining} bytes early")
            parts.append(piece)
            remaining -= len(piece)
        return b"".join(parts)

    def skip_to(self, offset: int):
        while self.pos < offset:
            if not self.read_upto(offset - self.pos):
                raise IOError("stream ended while skipping")


def group_members(members: list[zipfile.ZipInfo], max_workers: int = DEFAULT_WORKERS
                  ) -> list[list[zipfile.ZipInfo]]:
    """
    Splits members into runs that each become ONE streamed Range request.

    Members of a directory sit next to each other in the archive, so a single sequential request
    fetches many files at once - far cheaper than one request per file. The runs are sized so that
    there are roughly max_workers of them, which keeps that efficiency while still using several
    connections in parallel. A run is also cut whenever skipping unselected bytes would cost more
    than starting a new request.
    """
    ordered = sorted(members, key=lambda m: m.header_offset)
    if not ordered:
        return []

    span = sum(m.compress_size for m in ordered)
    target = max(MIN_GROUP_MB * 1024 ** 2, span // max(1, max_workers))
    groups, current, current_span, previous_end = [], [], 0, None

    for member in ordered:
        gap = member.header_offset - previous_end if previous_end is not None else 0
        if current and (current_span >= target or gap > MAX_GAP_MB * 1024 ** 2):
            groups.append(current)
            current, current_span = [], 0
        current.append(member)
        current_span += member.compress_size
        previous_end = member.header_offset + member.compress_size
    if current:
        groups.append(current)
    return groups


def download_members(monitor: SourceMonitor, members: list[zipfile.ZipInfo], staging_dir: Path, on_bytes=None,
                     extra_field_slack: int = 256):
    """
    Downloads a run of zip members with a single streamed Range request, decompressing each one on
    the fly. Data is written as it arrives, so progress is continuous rather than per file.
    The request goes to the current source of the monitor, and follows it when it switches.
    Raises UnsupportedMember for encrypted or unusual members.
    """
    unsupported = [m.filename for m in members if not is_streamable(m)]
    if unsupported:
        raise UnsupportedMember(f"encrypted or unusual members: {unsupported}")

    start = members[0].header_offset
    last = members[-1]
    end = (last.header_offset + 30 + len(last.filename.encode("utf-8")) + extra_field_slack
           + last.compress_size - 1)
    if monitor.current.size:
        end = min(end, monitor.current.size - 1)  # a reconnection must never ask for bytes past the end of the file

    reader = _RangeReader(monitor, start, end, on_bytes)
    monitor.stream_opened(reader)
    try:
        for member in members:
            reader.skip_to(member.header_offset)
            header = reader.read_exact(30)
            if header[:4] != b"PK\x03\x04":
                raise UnsupportedMember(f"{member.filename!r} has no local file header")
            reader.read_exact(int.from_bytes(header[26:28], "little")  # file name
                              + int.from_bytes(header[28:30], "little"))  # extra field
            _write_member(reader, member, staging_dir)
    finally:
        monitor.stream_closed(reader)
        reader.close()


def _write_member(reader: _RangeReader, member: zipfile.ZipInfo, staging_dir: Path):
    """Decompresses one member out of the stream into staging_dir, verifying size and CRC."""
    destination = staging_dir / member.filename
    destination.parent.mkdir(parents=True, exist_ok=True)
    part_path = destination.with_name(destination.name + ".part")

    decompressor = zlib.decompressobj(-15) if member.compress_type == zipfile.ZIP_DEFLATED else None
    remaining, crc, written = member.compress_size, 0, 0
    try:
        with part_path.open("wb") as output:
            while remaining > 0:
                piece = reader.read_upto(min(STREAM_PIECE, remaining))
                if not piece:
                    raise IOError(f"{member.filename!r}: stream ended early")
                remaining -= len(piece)
                chunk = decompressor.decompress(piece) if decompressor else piece
                if chunk:
                    crc = zlib.crc32(chunk, crc)
                    written += len(chunk)
                    output.write(chunk)
            if decompressor:
                tail = decompressor.flush()
                if tail:
                    crc = zlib.crc32(tail, crc)
                    written += len(tail)
                    output.write(tail)

        if written != member.file_size:
            raise IOError(f"{member.filename!r}: got {written} bytes, expected {member.file_size}")
        if member.CRC and crc != member.CRC:
            raise IOError(f"{member.filename!r}: CRC mismatch, the download is corrupt")
        part_path.replace(destination)
    except BaseException:
        part_path.unlink(missing_ok=True)
        raise


def download_zenodo_content(remote_filepath: str | Path, local_filepath: str | Path,
                            record_id: str = ZENODO_RECORD_ID, zip_filename: str = "datasets.zip",
                            is_draft: bool = IS_DRAFT, max_workers: int = DEFAULT_WORKERS):
    """
    Downloads files from a .zip file stored in a Zenodo repository
    Args:
        remote_filepath: filepath or directory in the remote .zip file.
        local_filepath: local filepath or directory where the content of the downloaded files will be saved
        record_id: record ID of the Zenodo repository
        zip_filename: filename of the .zip file
        is_draft: True if downloading from a draft repository (requires a share token)
        max_workers: number of files fetched in parallel (1 = sequential). Parallelism hides the
            round-trip latency of each request, which dominates when files are small.

    Returns:
        None
    """
    # The file is downloaded from the faster of its Zenodo and Figshare copies (see SourceMonitor)
    sources, preferred = select_sources(zip_filename, record_id=record_id, is_draft=is_draft)
    remote_filepath = Path(remote_filepath)
    local_filepath = Path(local_filepath).expanduser().resolve()
    if remote_filepath.suffix:
        remote_dir = remote_filepath.parent
        local_dir = local_filepath.parent
    else:
        remote_dir = remote_filepath
        local_dir = local_filepath

    # Downloads land in a staging directory under STAGING_ROOT; neither it nor the final directory
    # is created before there is something to download, and the final one only once every file is
    # complete, so an interrupted download never leaves a half-populated dataset directory behind.
    # The destination path is hashed into the name so that two datasets sharing a name, or the same
    # dataset downloaded to two places, never share a staging directory. A single file (e.g. model
    # weights) is staged under its own path rather than its directory's, so that concurrent downloads
    # of different files into the same directory do not share, and delete, each other's staging directory.
    staging_dir = staging_directory(local_filepath if remote_filepath.suffix else local_dir)

    zf, index_source = _open_zip(sources, preferred)
    with zf:
        remote_files = [f for f in zf.infolist()
                        if not f.is_dir() and _matches(Path(f.filename), remote_filepath)]
        if not remote_files:
            print(f"No files found in {str(remote_filepath)!r}")
            return

        # Define local filepath of each remote file. A single requested file keeps the name given in
        # local_filepath; files taken from a directory keep their name inside that directory.
        def local_path_of(member_name: Path) -> Path:
            if remote_filepath.suffix and member_name == remote_filepath:
                return local_filepath
            return local_dir / member_name.relative_to(remote_dir)

        def is_complete(path: Path, member: zipfile.ZipInfo) -> bool:
            return path.exists() and path.stat().st_size == member.file_size

        pairs = [(member, local_path_of(Path(member.filename))) for member in remote_files]
        # A file already staged by an interrupted run is kept: it only needs to be moved into place.
        staged_ready = [member for member, _ in pairs
                        if is_complete(staging_dir / member.filename, member)]
        todo = [(member, local_file) for member, local_file in pairs
                if not is_complete(local_file, member)
                and not is_complete(staging_dir / member.filename, member)]

        total_bytes = sum(m.file_size for m in remote_files)
        print(f"Found {len(remote_files)} file(s) ({total_bytes / (1024 ** 2):.2f} MB total) in"
              f" {remote_dir} inside {zip_filename!r}.")
        if not todo and not staged_ready:
            print(f"All files already present in {local_dir}")
            shutil.rmtree(staging_dir, ignore_errors=True)
            return
        if staged_ready:
            print(f"Resuming: {len(staged_ready)} file(s) already downloaded to {staging_dir}")
        print(f"Saving to {local_dir}")
        staging_dir.mkdir(parents=True, exist_ok=True)

        # The bar measures bytes coming off the network (i.e. compressed bytes), so it advances
        # continuously while a file is being fetched instead of jumping once per completed file.
        transfer_total = sum(m.compress_size for m, _ in todo)
        pbar = tqdm(total=transfer_total, desc=f"Downloading {remote_filepath}", unit="B",
                    unit_scale=True, unit_divisor=1024, smoothing=0.1)
        progress_lock = threading.Lock()
        zf_lock = threading.Lock()
        transferred = 0
        monitor = SourceMonitor(sources, index_source, write=tqdm.write)

        def on_bytes(count: int):
            nonlocal transferred
            monitor.record(count)
            with progress_lock:
                allowed = max(0, min(count, transfer_total - transferred))
                transferred += allowed
            if allowed:
                pbar.update(allowed)

        def fetch(group: list[zipfile.ZipInfo]):
            try:
                download_members(monitor, group, staging_dir, on_bytes=on_bytes)
            except UnsupportedMember as error:
                warnings.warn(f"Falling back to block reads: {error}")
                for member in group:
                    with zf_lock:
                        extract_file(zf, member, staging_dir, on_bytes=on_bytes)

        wanted = [member for member, _ in todo]
        # Encrypted or exotically compressed members (rare) go through zipfile instead of being
        # streamed, and are kept out of the groups so they do not slow the others down.
        groups = group_members([m for m in wanted if is_streamable(m)], max_workers=max_workers)
        odd_members = [m for m in wanted if not is_streamable(m)]
        started = time.monotonic()
        with pbar, monitor:
            if max_workers > 1 and len(groups) > 1:
                with ThreadPoolExecutor(max_workers=max_workers) as pool:
                    for future in [pool.submit(fetch, group) for group in groups]:
                        future.result()  # re-raise the first failure
            else:
                for group in groups:
                    fetch(group)
            for member in odd_members:
                warnings.warn(f"{member.filename!r} cannot be streamed; using block reads")
                with zf_lock:
                    extract_file(zf, member, staging_dir, on_bytes=on_bytes)
        elapsed = time.monotonic() - started
        _remember_source(zip_filename, record_id, is_draft, monitor.current)

        # Every file is complete: create the final directory and move the staged files into it
        local_dir.mkdir(parents=True, exist_ok=True)
        for member, local_file in pairs:
            staged_filepath = staging_dir / member.filename
            if staged_filepath.exists() and staged_filepath.stat().st_size == member.file_size:
                local_file.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(staged_filepath, local_file)

        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)
        try:
            STAGING_ROOT.rmdir()  # only succeeds when empty, i.e. when no other download is in progress
        except OSError:
            pass

    used = " and ".join(source.name for source in monitor.used)
    if elapsed > 0:
        print(f"Download complete: {transferred / 1024 ** 2:.1f} MB transferred from {used} in {elapsed:.0f}s "
              f"({transferred / 1024 ** 2 / elapsed:.2f} MB/s).")
    else:
        print("Download complete.")


def staging_directory(local_path: Path) -> Path:
    """Returns the staging directory holding the partial download destined for local_path (a directory or a file)."""
    digest = hashlib.sha1(str(local_path).encode()).hexdigest()[:8]
    return STAGING_ROOT / f"{local_path.name}-{digest}"


def clear_staging(older_than_days: float = None) -> int:
    """
    Deletes staging directories left behind by interrupted downloads.
    Args:
        older_than_days: only delete directories untouched for this long (None deletes all)

    Returns:
        number of directories removed
    """
    if not STAGING_ROOT.exists():
        return 0
    removed = 0
    for directory in STAGING_ROOT.iterdir():
        if not directory.is_dir():
            continue
        if older_than_days is not None:
            age_days = (time.time() - directory.stat().st_mtime) / 86400
            if age_days < older_than_days:
                continue
        shutil.rmtree(directory, ignore_errors=True)
        removed += 1
    return removed


def _matches(member: Path, target: Path) -> bool:
    """True if a zip member is the target file itself or lies inside the target directory."""
    return member == target or target in member.parents


def download_dataset(name: str, type: str):
    supported_types = ['MD', 'processed', 'generated']
    assert type in supported_types, f"type must be one of the following options:{supported_types}."

    # Find dataset path in zenodo repository
    dataset_zip_filename = f'{type}_datasets.zip'
    zenodo_files = get_zenodo_zip_content(ZENODO_RECORD_ID, zip_filename=dataset_zip_filename)
    zenodo_dirs = [f for f in zenodo_files if f.name == name]
    if len(zenodo_dirs) < 1:
        warnings.warn(f"No Zenodo directory found for {type} dataset {name!r}.")
        return
    elif len(zenodo_dirs) > 1:
        raise ValueError(f"{len(zenodo_dirs)} Zenodo directories found for dataset {name!r}.\n{zenodo_dirs}")
    dataset_zenodo_dir = zenodo_dirs[0]

    # Download dataset to local directory
    dataset_parent_dirs = {'processed': config.proc_datasets_dir, 'MD': config.MD_datasets_dir,
                           'generated': config.gen_datasets_dir}
    dataset_local_dir = dataset_parent_dirs[type] / name
    download_zenodo_content(remote_filepath=dataset_zenodo_dir, local_filepath=dataset_local_dir,
                            zip_filename=dataset_zip_filename)


def download_model_weights(weight_filepath: str | Path):
    weight_filepath = Path(weight_filepath)
    if not weight_filepath.is_absolute():
        weight_filepath = config.weights_dir / weight_filepath
    remote_filepath = Path('model_weights') / weight_filepath.name
    download_zenodo_content(remote_filepath=remote_filepath, local_filepath=weight_filepath,
                            zip_filename='model_weights.zip')



def download_url(url: str, filepath: str | Path, md5: str = None, desc: str = None) -> Path:
    """
    Downloads a file from a URL (e.g. raw data hosted outside this project's Zenodo record). The file is written to a
    temporary '.part' file first, so an interrupted download never leaves a partial file at filepath.
    Args:
        url: URL of the file
        filepath: local filepath where the file is saved
        md5: expected MD5 checksum of the file. Checked if given.
        desc: description shown in the progress bar (default: the filename)

    Returns:
        filepath
    """
    filepath = Path(filepath)
    filepath.parent.mkdir(parents=True, exist_ok=True)
    part_filepath = filepath.with_name(filepath.name + '.part')

    # The share token of this project's Zenodo draft is never sent to other URLs
    response = _request("GET", url, stream=True, params={})
    response.raise_for_status()
    total = int(response.headers.get('Content-Length', 0)) or None
    hasher = hashlib.md5()
    with open(part_filepath, 'wb') as file, tqdm(total=total, unit='B', unit_scale=True,
                                                 desc=desc or filepath.name) as progress_bar:
        for piece in response.iter_content(STREAM_PIECE):
            file.write(piece)
            hasher.update(piece)
            progress_bar.update(len(piece))

    if md5 is not None and hasher.hexdigest() != md5:
        part_filepath.unlink()
        raise IOError(f"MD5 checksum of {url!r} does not match. Expected {md5}, got {hasher.hexdigest()}.")
    part_filepath.replace(filepath)
    return filepath


def get_zenodo_record_files(record_id: str) -> dict[str, dict]:
    """
    Lists the files of a published Zenodo record (e.g. a record holding raw data used by this project).
    Args:
        record_id: ID of the published Zenodo record

    Returns:
        dictionary {filename: {'url': download URL, 'size': size in bytes, 'md5': MD5 checksum}}
    """
    response = _request("GET", f"{ZENODO_URL}/api/records/{record_id}", params={})
    response.raise_for_status()
    files = {}
    for file in response.json()['files']:
        algorithm, checksum = file['checksum'].split(':', 1)
        files[file['key']] = dict(url=file['links']['self'], size=file['size'],
                                  md5=checksum if algorithm == 'md5' else None)
    return files

if __name__ == '__main__':
    # Test download of a processed dataset
    # download_dataset('nup98_12_1', 'processed')

    # Test download of an MD dataset
    download_dataset('RS', 'MD')

    # Test download of a generated dataset
    # download_dataset('Diff_CS1_HA1_nup98_12_1_C1H1', 'generated')
