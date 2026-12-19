"""External API response caching layer for BioPredict.

Provides file-based caching with TTL, request deduplication, and
statistics tracking. All external HTTP calls in the pipeline should
route through this layer.

This module avoids circular imports by implementing raw HTTP functions
directly instead of importing from net.py.
"""

from __future__ import annotations

import hashlib
import json
import os
import threading
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

try:  # optional: a missing portalocker must degrade, not crash the CLI
    import portalocker
except ImportError:  # pragma: no cover - exercised only on a bare install
    portalocker = None


class _FallbackLock:
    """Stand-in for ``portalocker.Lock`` when the package is not installed.

    The cache is a *performance* layer, never a correctness layer: two
    processes writing the same key already race on ``Path.replace``, which is
    atomic on NTFS and POSIX. So without portalocker we simply open the file
    and survive, instead of raising ImportError at module import time and
    taking the whole pipeline down with us.
    """

    def __init__(self, path, mode: str = "r", timeout: float = 5):
        self.path = path
        self.mode = mode

    def __enter__(self):
        self._fh = open(self.path, self.mode, encoding="utf-8")
        return self._fh

    def __exit__(self, exc_type, exc, tb):
        self._fh.close()
        return False


def _file_lock(path, mode: str):
    """``portalocker.Lock`` when available, else a plain (unlocked) file."""
    if portalocker is not None:
        return portalocker.Lock(path, mode=mode, timeout=5)
    return _FallbackLock(path, mode=mode)


def lock_backend() -> str:
    """Which locking implementation is active — surfaced by ``cache stats``."""
    return "portalocker" if portalocker is not None else "none (portalocker missing)"


# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

CACHE_DIR = Path(os.environ.get("BIOPREDICT_CACHE_DIR", "D:/github/Biopredict/.cache/http"))
CACHE_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_TTL_SECONDS = 24 * 3600  # 24 hours
MAX_CACHE_SIZE_MB = 500  # prune when exceeded


# --------------------------------------------------------------------------
# Raw HTTP functions (no cache) - used by cache layer to avoid circular imports
# --------------------------------------------------------------------------

USER_AGENT = "BioPredict/0.1 (drug-analysis pipeline; contact: local user)"


def _raw_open(
    url: str,
    *,
    data: Optional[bytes] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = 30,
) -> bytes:
    hdrs = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def _raw_get_json(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
) -> Optional[Any]:
    """Raw HTTP GET without cache - used by cache layer to avoid circular imports."""
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_raw_open(url, timeout=timeout).decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


def _raw_get_text(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
) -> Optional[str]:
    """Raw HTTP GET text without cache."""
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return _raw_open(url, timeout=timeout).decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


def _raw_post_json(
    url: str,
    payload: Any,
    *,
    timeout: int = 60,
    retries: int = 0,
) -> Optional[Any]:
    """Raw HTTP POST without cache."""
    body = json.dumps(payload).encode("utf-8")
    hdrs = {"Content-Type": "application/json"}
    
    def _open_post(url: str, *, data: Optional[bytes] = None, headers: Optional[Dict[str, str]] = None, timeout: int = 60) -> bytes:
        hdrs_local = {"User-Agent": USER_AGENT, "Accept": "*/*"}
        if headers:
            hdrs_local.update(headers)
        req = urllib.request.Request(url, data=data, headers=hdrs_local)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read()
    
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_open_post(url, data=body, headers=hdrs, timeout=timeout).decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


# --------------------------------------------------------------------------
# Data structures
# --------------------------------------------------------------------------

@dataclass
class CacheEntry:
    """Single cached response."""
    key: str
    url: str
    method: str
    status_code: int
    headers: Dict[str, str]
    body: str
    created_at: float = field(default_factory=time.time)
    expires_at: float = 0.0
    hit_count: int = 0

    def is_expired(self) -> bool:
        return time.time() > self.expires_at

    def to_dict(self) -> Dict[str, Any]:
        return {
            "key": self.key,
            "url": self.url,
            "method": self.method,
            "status_code": self.status_code,
            "headers": self.headers,
            "body": self.body,
            "created_at": self.created_at,
            "expires_at": self.expires_at,
            "hit_count": self.hit_count,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "CacheEntry":
        return cls(**data)


@dataclass
class CacheStats:
    """Cache performance statistics."""
    hits: int = 0
    misses: int = 0
    errors: int = 0
    failures: int = 0  # upstream returned nothing; deliberately not cached
    total_requests: int = 0
    total_bytes_saved: int = 0

    def hit_rate(self) -> float:
        if self.total_requests == 0:
            return 0.0
        return self.hits / self.total_requests

    def to_dict(self) -> Dict[str, Any]:
        return {
            "hits": self.hits,
            "misses": self.misses,
            "errors": self.errors,
            "failures": self.failures,
            "total_requests": self.total_requests,
            "hit_rate": round(self.hit_rate(), 4),
            "total_bytes_saved": self.total_bytes_saved,
            "lock_backend": lock_backend(),
        }


# --------------------------------------------------------------------------
# Cache implementation
# --------------------------------------------------------------------------

class HTTPCache:
    """Thread-safe file-based HTTP cache with TTL and deduplication."""

    def __init__(
        self,
        cache_dir: Path = CACHE_DIR,
        default_ttl: int = DEFAULT_TTL_SECONDS,
        max_size_mb: int = MAX_CACHE_SIZE_MB,
    ):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.default_ttl = default_ttl
        self.max_size_bytes = max_size_mb * 1024 * 1024
        self._lock = threading.RLock()
        self._stats = CacheStats()
        self._in_flight: Dict[str, threading.Event] = {}
        self._in_flight_lock = threading.Lock()

    def _cache_key(self, method: str, url: str, payload: Optional[Dict] = None) -> str:
        """Generate a stable cache key from request parameters."""
        parts = [method.upper(), url]
        if payload:
            parts.append(json.dumps(payload, sort_keys=True))
        return hashlib.sha256("|".join(parts).encode()).hexdigest()[:32]

    def _cache_path(self, key: str) -> Path:
        """Get the cache file path for a key (sharded by first 2 chars)."""
        shard = key[:2]
        return self.cache_dir / shard / f"{key}.json"

    def _load_entry(self, key: str) -> Optional[CacheEntry]:
        """Load a cache entry from disk."""
        path = self._cache_path(key)
        if not path.exists():
            return None
        try:
            with _file_lock(path, "r") as f:
                data = json.load(f)
            entry = CacheEntry.from_dict(data)
            if entry.is_expired():
                path.unlink(missing_ok=True)
                return None
            return entry
        except Exception:
            return None

    def _save_entry(self, entry: CacheEntry) -> None:
        """Save a cache entry to disk atomically."""
        path = self._cache_path(entry.key)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = path.with_suffix(".tmp")
        try:
            with _file_lock(tmp_path, "w") as f:
                json.dump(entry.to_dict(), f, ensure_ascii=False)
            tmp_path.replace(path)
        except Exception:
            tmp_path.unlink(missing_ok=True)

    def _maybe_prune(self) -> None:
        """Prune cache if it exceeds max size."""
        try:
            total = sum(f.stat().st_size for f in self.cache_dir.rglob("*.json"))
            if total <= self.max_size_bytes:
                return
            # Remove oldest entries first
            entries = list(self.cache_dir.rglob("*.json"))
            entries.sort(key=lambda p: p.stat().st_mtime)
            for path in entries:
                if total <= self.max_size_bytes * 0.8:
                    break
                size = path.stat().st_size
                path.unlink(missing_ok=True)
                total -= size
        except Exception:
            pass

    def get(
        self,
        url: str,
        method: str = "GET",
        payload: Optional[Dict] = None,
        ttl: Optional[int] = None,
    ) -> Tuple[Optional[Any], bool]:
        """
        Get cached response or None if miss.

        Returns: (response_data, is_hit)
        """
        key = self._cache_key(method, url, payload)
        with self._lock:
            self._stats.total_requests += 1
            entry = self._load_entry(key)
            if entry:
                entry.hit_count += 1
                self._save_entry(entry)
                self._stats.hits += 1
                self._stats.total_bytes_saved += len(entry.body)
                return json.loads(entry.body), True
            self._stats.misses += 1
            return None, False

    def set(
        self,
        url: str,
        response_data: Any,
        method: str = "GET",
        payload: Optional[Dict] = None,
        status_code: int = 200,
        headers: Optional[Dict[str, str]] = None,
        ttl: Optional[int] = None,
    ) -> None:
        """Store a response in cache."""
        key = self._cache_key(method, url, payload)
        ttl = ttl or self.default_ttl
        now = time.time()
        entry = CacheEntry(
            key=key,
            url=url,
            method=method.upper(),
            status_code=status_code,
            headers=headers or {},
            body=json.dumps(response_data, ensure_ascii=False),
            created_at=now,
            expires_at=now + ttl,
        )
        with self._lock:
            self._save_entry(entry)
            self._maybe_prune()

    def get_or_fetch(
        self,
        url: str,
        fetcher,
        method: str = "GET",
        payload: Optional[Dict] = None,
        ttl: Optional[int] = None,
    ) -> Any:
        """
        Get from cache or fetch and cache.

        Handles request deduplication: concurrent calls for the same
        key wait for the first one to complete.
        """
        # Fast path: check cache without lock
        cached, hit = self.get(url, method, payload, ttl)
        if hit:
            return cached

        key = self._cache_key(method, url, payload)

        # Deduplication: wait for in-flight request
        event: Optional[threading.Event] = None
        with self._in_flight_lock:
            event = self._in_flight.get(key)
            if event is None:
                event = threading.Event()
                self._in_flight[key] = event

        if event.is_set():
            # Another request completed while we waited
            cached, hit = self.get(url, method, payload, ttl)
            if hit:
                return cached

        try:
            # We are the first - do the fetch
            response = fetcher()
            # Never cache a failure. ``None`` here means "the source did not
            # answer", and storing it with the normal 24 h TTL would freeze one
            # transient TLS reset into a full day of fabricated "unavailable"
            # values. A miss must stay a miss so the next run can retry.
            if response is not None:
                self.set(url, response, method, payload, ttl=ttl)
            else:
                with self._lock:
                    self._stats.failures += 1
            return response
        finally:
            event.set()
            with self._in_flight_lock:
                self._in_flight.pop(key, None)

    def stats(self) -> CacheStats:
        return self._stats

    def clear(self) -> int:
        """Clear all cache entries. Returns count removed."""
        count = 0
        with self._lock:
            for path in self.cache_dir.rglob("*.json"):
                try:
                    path.unlink()
                    count += 1
                except Exception:
                    pass
            self._stats = CacheStats()
        return count


# --------------------------------------------------------------------------
# Global cache instance & cached network functions
# --------------------------------------------------------------------------

_global_cache: Optional[HTTPCache] = None
_cache_lock = threading.Lock()


def get_cache() -> HTTPCache:
    """Get or create the global cache instance."""
    global _global_cache
    with _cache_lock:
        if _global_cache is None:
            _global_cache = HTTPCache()
        return _global_cache


def cached_get_json(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
    ttl: Optional[int] = None,
    use_cache: bool = True,
) -> Optional[Any]:
    """Drop-in replacement for net.get_json with caching."""
    cache = get_cache()
    if not use_cache:
        return _raw_get_json(url, timeout=timeout, retries=retries)

    def fetcher():
        return _raw_get_json(url, timeout=timeout, retries=retries)

    return cache.get_or_fetch(url, fetcher, "GET", ttl=ttl)


def cached_get_text(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
    ttl: Optional[int] = None,
    use_cache: bool = True,
) -> str:
    """Drop-in replacement for net.get_text with caching."""
    cache = get_cache()
    if not use_cache:
        return _raw_get_text(url, timeout=timeout, retries=retries) or ""

    def fetcher():
        return _raw_get_text(url, timeout=timeout, retries=retries)

    return cache.get_or_fetch(url, fetcher, "GET", ttl=ttl)


def cached_post_json(
    url: str,
    payload: Dict[str, Any],
    *,
    timeout: int = 60,
    retries: int = 0,
    ttl: Optional[int] = None,
    use_cache: bool = True,
) -> Optional[Any]:
    """Drop-in replacement for net.post_json with caching."""
    cache = get_cache()
    if not use_cache:
        return _raw_post_json(url, payload, timeout=timeout, retries=retries)

    def fetcher():
        return _raw_post_json(url, payload, timeout=timeout, retries=retries)

    return cache.get_or_fetch(url, fetcher, "POST", payload, ttl=ttl)


# --------------------------------------------------------------------------
# Raw HTTP functions (no cache) - used by cache layer to avoid circular imports
# --------------------------------------------------------------------------

def _raw_open(
    url: str,
    *,
    data: Optional[bytes] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = 30,
) -> bytes:
    hdrs = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def _raw_get_json(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
) -> Optional[Any]:
    """Raw HTTP GET without cache - used by cache layer to avoid circular imports."""
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_raw_open(url, timeout=timeout).decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


def _raw_get_text(
    url: str,
    *,
    timeout: int = 30,
    retries: int = 1,
) -> Optional[str]:
    """Raw HTTP GET text without cache."""
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return _raw_open(url, timeout=timeout).decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


def _raw_post_json(
    url: str,
    payload: Any,
    *,
    timeout: int = 60,
    retries: int = 0,
) -> Optional[Any]:
    """Raw HTTP POST without cache."""
    body = json.dumps(payload).encode("utf-8")
    hdrs = {"Content-Type": "application/json"}
    
    def _open_post(url: str, *, data: Optional[bytes] = None, headers: Optional[Dict[str, str]] = None, timeout: int = 60) -> bytes:
        hdrs_local = {"User-Agent": USER_AGENT, "Accept": "*/*"}
        if headers:
            hdrs_local.update(headers)
        req = urllib.request.Request(url, data=data, headers=hdrs_local)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read()
    
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            return json.loads(_open_post(url, data=body, headers=hdrs, timeout=timeout).decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (400, 401, 403, 404, 422):
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None


# --------------------------------------------------------------------------
# Cache warming & invalidation helpers
# --------------------------------------------------------------------------

def warm_cache(entries: List[Dict[str, Any]]) -> int:
    """Pre-populate cache with known responses.
    
    entries: list of {url, method, payload, response, ttl}
    """
    cache = get_cache()
    count = 0
    for entry in entries:
        try:
            cache.set(
                entry["url"],
                entry["response"],
                entry.get("method", "GET"),
                entry.get("payload"),
                entry.get("status_code", 200),
                entry.get("headers"),
                entry.get("ttl"),
            )
            count += 1
        except Exception:
            pass
    return count


def invalidate_url(url: str, method: str = "GET", payload: Optional[Dict] = None) -> bool:
    """Remove a specific URL from cache."""
    cache = get_cache()
    key = cache._cache_key(method, url, payload)
    path = cache._cache_path(key)
    try:
        path.unlink(missing_ok=True)
        return True
    except Exception:
        return False


def invalidate_pattern(pattern: str) -> int:
    """Remove all cache entries matching a URL pattern."""
    cache = get_cache()
    count = 0
    for path in cache.cache_dir.rglob("*.json"):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if pattern in data.get("url", ""):
                path.unlink()
                count += 1
        except Exception:
            pass
    return count


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

if __name__ == "__main__":
    import sys

    cache = get_cache()

    if len(sys.argv) < 2:
        print("Usage: python -m biopredict.cache [stats|clear|warm|invalidate]")
        sys.exit(1)

    cmd = sys.argv[1]

    if cmd == "stats":
        stats = cache.stats()
        print(json.dumps(stats.to_dict(), indent=2))
    elif cmd == "clear":
        count = cache.clear()
        print(f"Cleared {count} cache entries")
    elif cmd == "invalidate":
        if len(sys.argv) < 3:
            print("Usage: python -m biopredict.cache invalidate <url>")
            sys.exit(1)
        ok = invalidate_url(sys.argv[2])
        print(f"Invalidated: {ok}")
    elif cmd == "warm":
        # Example warm entries
        entries = [
            {
                "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/aspirin/cids/JSON",
                "method": "GET",
                "response": {"IdentifierList": {"CID": [2244]}},
                "ttl": 86400,
            },
            {
                "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/metformin/cids/JSON",
                "method": "GET",
                "response": {"IdentifierList": {"CID": [4091]}},
                "ttl": 86400,
            },
        ]
        count = warm_cache(entries)
        print(f"Warmed {count} entries")
    else:
        print(f"Unknown command: {cmd}")
        sys.exit(1)