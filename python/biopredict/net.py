"""HTTP layer shared by every stage.

All public datasources are called through here so that a slow or broken API
degrades one stage instead of hanging the pipeline. Two rules, both enforced:

* a per-call timeout (default 25 s) and a small retry budget;
* never raise to the caller unless ``strict`` — return ``None`` and let the
  stage record a warning. A missing number is honest; an invented one is not.

Caching: all external calls route through the HTTPCache layer (cache.py)
which provides file-based caching with TTL, request deduplication, and
statistics. Use the ``use_cache`` parameter to control per-call.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Dict, Optional, Tuple

# Cache layer imports (lazy to avoid circular import)
# from .cache import HTTPCache, get_cache, cached_get_json, cached_get_text, cached_post_json

USER_AGENT = "BioPredict/0.1 (drug-analysis pipeline; contact: local user)"
DEFAULT_TIMEOUT = 25
RETRIES = 2
# Responses from these public APIs are a few MB at most; a runaway body must
# not be able to exhaust memory. Anything over this cap is treated as a failed
# request (never truncated — a cut JSON body is worse than no answer).
MAX_RESPONSE_BYTES = 64 * 1024 * 1024


def _open(
    url: str,
    *,
    data: Optional[bytes] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = DEFAULT_TIMEOUT,
) -> bytes:
    hdrs = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        body = resp.read(MAX_RESPONSE_BYTES + 1)
    if len(body) > MAX_RESPONSE_BYTES:
        raise OSError(f"响应超过上限 {MAX_RESPONSE_BYTES} 字节")
    return body


class HttpErrorInfo:
    """What an HTTP failure actually said.

    Some services (ARAX among them) answer 400 with a *body* that explains the
    failure — a server-side traceback. Returning only ``None`` throws that away
    and leaves a caller unable to distinguish "no data" from "the service is
    broken", so the status and a slice of the body are kept.
    """

    __slots__ = ("status", "url", "body", "reason")

    def __init__(self, status: Optional[int], url: str, body: str = "",
                 reason: str = "") -> None:
        self.status = status
        self.url = url
        self.body = body
        self.reason = reason

    def summary(self, limit: int = 240) -> str:
        """A short, quotable line for a warning or an Evidence note."""
        text = " ".join(self.body.split()) if self.body else self.reason
        if self.status:
            head = f"HTTP {self.status}"
        else:
            head = "请求失败"
        return f"{head}: {text[:limit]}" if text else head

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"HttpErrorInfo({self.status}, {self.url!r}, {self.body[:80]!r})"


def _attempt(
    url: str,
    *,
    data: Optional[bytes] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
) -> Tuple[Optional[bytes], Optional[HttpErrorInfo]]:
    """One request with retries; returns (body, error_info) and never raises."""
    last_error: Optional[HttpErrorInfo] = None
    for attempt in range(retries + 1):
        try:
            return _open(url, data=data, headers=headers, timeout=timeout), None
        except urllib.error.HTTPError as exc:
            # the response body is where a 4xx explains itself
            body = ""
            try:
                # Only a slice of the error body is ever shown (240 chars);
                # cap the read so a huge 4xx page cannot exhaust memory.
                body = exc.read(MAX_RESPONSE_BYTES).decode("utf-8", "replace")
            except Exception:
                body = ""
            last_error = HttpErrorInfo(exc.code, url, body, str(exc.reason or ""))
            if exc.code in (400, 401, 403, 404, 422):
                break  # asking again will not help
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_error = HttpErrorInfo(None, url, "", str(exc))
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None, last_error


def get_json_ex(
    url: str,
    *,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
) -> Tuple[Optional[Any], Optional[HttpErrorInfo]]:
    """GET + parse JSON, returning the parsed body *and* any HTTP error info."""
    body, error = _attempt(url, timeout=timeout, retries=retries)
    if body is None:
        return None, error
    try:
        return json.loads(body.decode("utf-8", "replace")), None
    except ValueError as exc:
        return None, HttpErrorInfo(None, url, body.decode("utf-8", "replace")[:400],
                                   f"JSON 解析失败: {exc}")


def post_json_ex(
    url: str,
    payload: Any,
    *,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
) -> Tuple[Optional[Any], Optional[HttpErrorInfo]]:
    """POST JSON, returning the parsed body *and* any HTTP error info.

    Needed for services whose failures are only explained in the error body —
    ARAX answers 400 with a traceback that must reach the user.
    """
    body = json.dumps(payload).encode("utf-8")
    hdrs = {"Content-Type": "application/json"}
    if headers:
        hdrs.update(headers)
    raw, error = _attempt(url, data=body, headers=hdrs, timeout=timeout,
                          retries=retries)
    if raw is None:
        return None, error
    try:
        return json.loads(raw.decode("utf-8", "replace")), None
    except ValueError as exc:
        return None, HttpErrorInfo(None, url, raw.decode("utf-8", "replace")[:400],
                                   f"JSON 解析失败: {exc}")


def get_json(
    url: str,
    *,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
    strict: bool = False,
    use_cache: bool = True,
    ttl: Optional[int] = None,
) -> Optional[Any]:
    """GET a URL and parse JSON. Returns None on failure unless ``strict``.

    By default uses the HTTP cache layer. Pass ``use_cache=False`` to bypass.
    """
    if use_cache:
        from .cache import cached_get_json
        result = cached_get_json(url, timeout=timeout, retries=retries, ttl=ttl, use_cache=True)
        if result is None and strict:
            raise RuntimeError(f"GET {url} failed (cached path)")
        return result

    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_open(url, timeout=timeout).decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break  # asking again will not help
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    if strict:
        raise RuntimeError(f"GET {url} failed: {last}") from last
    return None


def post_json(
    url: str,
    payload: Any,
    *,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
    strict: bool = False,
    use_cache: bool = True,
    ttl: Optional[int] = None,
) -> Optional[Any]:
    """POST a JSON body and parse a JSON answer.

    By default uses the HTTP cache layer. Pass ``use_cache=False`` to bypass.
    """
    if use_cache:
        from .cache import cached_post_json
        result = cached_post_json(url, payload, timeout=timeout, retries=retries, ttl=ttl, use_cache=True)
        if result is None and strict:
            raise RuntimeError(f"POST {url} failed (cached path)")
        return result

    body = json.dumps(payload).encode("utf-8")
    hdrs = {"Content-Type": "application/json"}
    if headers:
        hdrs.update(headers)
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_open(url, data=body, headers=hdrs, timeout=timeout))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    if strict:
        raise RuntimeError(f"POST {url} failed: {last}") from last
    return None


def get_text(
    url: str,
    *,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = RETRIES,
    strict: bool = False,
    use_cache: bool = True,
    ttl: Optional[int] = None,
) -> Optional[str]:
    """GET a URL as text (SDF blocks, XML, plain text).

    By default uses the HTTP cache layer. Pass ``use_cache=False`` to bypass.
    """
    if use_cache:
        from .cache import cached_get_text
        result = cached_get_text(url, timeout=timeout, retries=retries, ttl=ttl, use_cache=True)
        if result is None and strict:
            raise RuntimeError(f"GET {url} failed (cached path)")
        return result

    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return _open(url, timeout=timeout).decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    if strict:
        raise RuntimeError(f"GET {url} failed: {last}") from last
    return None


def q(value: str) -> str:
    """URL-quote a path or query value."""
    return urllib.parse.quote(str(value), safe="")


def pug(seed: str) -> str:
    """PubChem PUG-REST base for a name or CID."""
    return f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{seed}"


def round_sig(value: Any, digits: int = 4) -> Optional[float]:
    """Round a numeric value for display; None passes through."""
    if value is None or isinstance(value, bool):
        return None
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    if f != f or f in (float("inf"), float("-inf")):  # NaN / inf
        return None
    return round(f, digits)
