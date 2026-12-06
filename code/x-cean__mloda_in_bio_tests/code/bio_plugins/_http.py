"""Shared HTTP JSON fetching for all FeatureGroups.

Every remote call in the pipeline (UniProt, MobiDB, IUPred3) goes through
get_json so that timeout, retry, and error behavior are defined in exactly
one place. Callers that can degrade (e.g. one of the two disorder sources)
catch FetchError; callers that cannot let it propagate.
"""

import requests

# (connect, read). Connect measured up to 4.4s against UniProt from this
# machine, so 10s connect; reads of large entries measured up to 11.6s.
TIMEOUT = (10, 45)
RETRIES = 2  # additional attempts after the first


class FetchError(RuntimeError):
    """A remote fetch failed after all retries, or returned unusable data."""


def get_json(url: str, *, timeout=TIMEOUT, retries: int = RETRIES):
    """GET url and return the parsed JSON body.

    Retries on connection errors, timeouts, and 5xx responses. Does not
    retry 4xx responses. Raises FetchError naming the url and the reason;
    never returns None and never fabricates data.
    """
    last_error = None
    attempts = 0
    for attempt in range(1 + retries):
        attempts += 1
        try:
            response = requests.get(url, timeout=timeout)
        except requests.RequestException as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            continue

        if response.status_code == 200:
            try:
                return response.json()
            except ValueError as exc:
                raise FetchError(f"Non-JSON body from {url}: {exc}") from exc

        last_error = f"HTTP {response.status_code}"
        if 400 <= response.status_code < 500:
            break

    raise FetchError(f"GET {url} failed after {attempts} attempt(s): {last_error}")
