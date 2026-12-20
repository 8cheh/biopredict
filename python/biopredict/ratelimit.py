"""Rate limiting and circuit breaker for external API calls.

Provides token bucket rate limiting, adaptive backoff, and circuit breaker
patterns to protect against API throttling and cascading failures.
"""

from __future__ import annotations

import functools
import threading
import time
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Callable, Dict, Optional, Tuple


class CircuitState(Enum):
    CLOSED = "closed"      # Normal operation
    OPEN = "open"          # Failing, rejecting requests
    HALF_OPEN = "half_open"  # Testing if service recovered


@dataclass
class RateLimiterConfig:
    """Configuration for a token bucket rate limiter."""
    requests_per_second: float = 10.0
    burst: int = 20
    key: str = "default"


@dataclass
class CircuitBreakerConfig:
    """Configuration for circuit breaker."""
    failure_threshold: int = 5          # failures before opening
    success_threshold: int = 2          # successes in half-open before closing
    timeout_seconds: float = 30.0       # time before half-open
    key: str = "default"


@dataclass
class TokenBucket:
    """Token bucket rate limiter (thread-safe)."""
    rate: float  # tokens per second
    burst: int   # max tokens
    tokens: float = field(init=False)
    last_refill: float = field(init=False)
    _lock: threading.Lock = field(default_factory=threading.Lock, init=False)

    def __post_init__(self):
        self.tokens = float(self.burst)
        self.last_refill = time.monotonic()

    def take(self, tokens: int = 1, block: bool = True, timeout: Optional[float] = None) -> bool:
        """Take tokens from the bucket. Returns True if successful."""
        deadline = time.monotonic() + timeout if timeout is not None else None
        while True:
            with self._lock:
                self._refill()
                if self.tokens >= tokens:
                    self.tokens -= tokens
                    return True
                available_now = self.tokens
            if not block:
                return False
            # A bucket can never produce more than ``burst`` tokens, and a
            # non-positive rate never refills: blocking would spin forever.
            if self.rate <= 0 or tokens > self.burst:
                return False
            if deadline is not None and time.monotonic() >= deadline:
                return False
            # Wait for next token
            wait_time = (tokens - available_now) / self.rate
            time.sleep(min(wait_time, 0.1))

    def _refill(self) -> None:
        now = time.monotonic()
        elapsed = now - self.last_refill
        self.tokens = max(0.0, min(self.burst, self.tokens + elapsed * self.rate))
        self.last_refill = now

    def available(self) -> int:
        with self._lock:
            self._refill()
            return int(self.tokens)


class RateLimiter:
    """Per-key token bucket rate limiter."""
    
    def __init__(self):
        self._buckets: Dict[str, TokenBucket] = {}
        self._lock = threading.Lock()
        self._default_config = RateLimiterConfig()

    def get_bucket(self, key: str, config: Optional[RateLimiterConfig] = None) -> TokenBucket:
        """Get or create a token bucket for a key."""
        with self._lock:
            if key not in self._buckets:
                cfg = config or RateLimiterConfig(key=key)
                self._buckets[key] = TokenBucket(cfg.requests_per_second, cfg.burst)
            return self._buckets[key]

    def acquire(self, key: str, tokens: int = 1, block: bool = True, 
                timeout: Optional[float] = None, config: Optional[RateLimiterConfig] = None) -> bool:
        """Acquire tokens for a key."""
        bucket = self.get_bucket(key, config)
        return bucket.take(tokens, block, timeout)

    def available(self, key: str) -> int:
        """Get available tokens for a key."""
        with self._lock:
            bucket = self._buckets.get(key)
            return bucket.available() if bucket else 0


class CircuitBreaker:
    """Circuit breaker with thread-safe state transitions."""
    
    def __init__(self, config: CircuitBreakerConfig):
        self.config = config
        self._state = CircuitState.CLOSED
        self._failure_count = 0
        self._success_count = 0
        self._last_failure_time = 0.0
        self._lock = threading.Lock()

    @property
    def state(self) -> CircuitState:
        with self._lock:
            if self._state == CircuitState.OPEN:
                if time.monotonic() - self._last_failure_time >= self.config.timeout_seconds:
                    self._state = CircuitState.HALF_OPEN
                    self._success_count = 0
            return self._state

    def can_execute(self) -> bool:
        """Check if a request can proceed."""
        return self.state != CircuitState.OPEN

    def record_success(self) -> None:
        """Record a successful call."""
        with self._lock:
            if self._state == CircuitState.HALF_OPEN:
                self._success_count += 1
                if self._success_count >= self.config.success_threshold:
                    self._state = CircuitState.CLOSED
                    self._failure_count = 0
            elif self._state == CircuitState.CLOSED:
                self._failure_count = 0

    def record_failure(self) -> None:
        """Record a failed call."""
        with self._lock:
            self._failure_count += 1
            self._last_failure_time = time.monotonic()
            if self._state == CircuitState.HALF_OPEN:
                self._state = CircuitState.OPEN
                self._success_count = 0
            elif self._failure_count >= self.config.failure_threshold:
                self._state = CircuitState.OPEN

    def force_open(self) -> None:
        """Force circuit to open state."""
        with self._lock:
            self._state = CircuitState.OPEN
            self._last_failure_time = time.monotonic()

    def force_close(self) -> None:
        """Force circuit to closed state."""
        with self._lock:
            self._state = CircuitState.CLOSED
            self._failure_count = 0
            self._success_count = 0


class CircuitBreakerRegistry:
    """Registry of circuit breakers per service."""
    
    def __init__(self):
        self._breakers: Dict[str, CircuitBreaker] = {}
        self._lock = threading.Lock()
        self._default_config = CircuitBreakerConfig()

    def get_breaker(self, key: str, config: Optional[CircuitBreakerConfig] = None) -> CircuitBreaker:
        """Get or create a circuit breaker for a key."""
        with self._lock:
            if key not in self._breakers:
                cfg = config or CircuitBreakerConfig(key=key)
                self._breakers[key] = CircuitBreaker(cfg)
            return self._breakers[key]

    def execute(self, key: str, func: Callable, *args, 
                config: Optional[CircuitBreakerConfig] = None,
                fallback: Optional[Callable] = None,
                **kwargs) -> Any:
        """Execute a function with circuit breaker protection."""
        breaker = self.get_breaker(key, config)
        
        if not breaker.can_execute():
            if fallback:
                return fallback(*args, **kwargs)
            raise CircuitOpenError(f"Circuit breaker for {key} is OPEN")
        
        try:
            result = func(*args, **kwargs)
            breaker.record_success()
            return result
        except Exception as e:
            breaker.record_failure()
            if fallback:
                return fallback(*args, **kwargs)
            raise


class CircuitOpenError(Exception):
    """Raised when circuit breaker is open."""
    pass


# Global instances
_global_rate_limiter: Optional[RateLimiter] = None
_global_circuit_registry: Optional[CircuitBreakerRegistry] = None
_global_lock = threading.Lock()


def get_rate_limiter() -> RateLimiter:
    global _global_rate_limiter
    with _global_lock:
        if _global_rate_limiter is None:
            _global_rate_limiter = RateLimiter()
        return _global_rate_limiter


def get_circuit_registry() -> CircuitBreakerRegistry:
    global _global_circuit_registry
    with _global_lock:
        if _global_circuit_registry is None:
            _global_circuit_registry = CircuitBreakerRegistry()
        return _global_circuit_registry


# --------------------------------------------------------------------------
# Pre-configured rate limits for known APIs
# --------------------------------------------------------------------------

API_RATE_LIMITS = {
    "pubchem": RateLimiterConfig(requests_per_second=20.0, burst=50, key="pubchem"),
    "chembl": RateLimiterConfig(requests_per_second=10.0, burst=20, key="chembl"),
    "opentargets": RateLimiterConfig(requests_per_second=5.0, burst=10, key="opentargets"),
    "openfda": RateLimiterConfig(requests_per_second=10.0, burst=20, key="openfda"),
    "rxnav": RateLimiterConfig(requests_per_second=10.0, burst=20, key="rxnav"),
    "dailymed": RateLimiterConfig(requests_per_second=5.0, burst=10, key="dailymed"),
    "arax": RateLimiterConfig(requests_per_second=2.0, burst=5, key="arax"),
    "ebi_ols": RateLimiterConfig(requests_per_second=2.0, burst=5, key="ebi_ols"),
    "uniprot": RateLimiterConfig(requests_per_second=10.0, burst=20, key="uniprot"),
    "mesh": RateLimiterConfig(requests_per_second=5.0, burst=10, key="mesh"),
}

API_CIRCUIT_CONFIGS = {
    "pubchem": CircuitBreakerConfig(failure_threshold=10, success_threshold=3, timeout_seconds=60, key="pubchem"),
    "chembl": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=60, key="chembl"),
    "opentargets": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=120, key="opentargets"),
    "openfda": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=120, key="openfda"),
    "rxnav": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=60, key="rxnav"),
    "dailymed": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=60, key="dailymed"),
    "arax": CircuitBreakerConfig(failure_threshold=3, success_threshold=1, timeout_seconds=300, key="arax"),
    "ebi_ols": CircuitBreakerConfig(failure_threshold=3, success_threshold=1, timeout_seconds=300, key="ebi_ols"),
    "uniprot": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=60, key="uniprot"),
    "mesh": CircuitBreakerConfig(failure_threshold=5, success_threshold=2, timeout_seconds=60, key="mesh"),
}


def get_api_key(url: str) -> str:
    """Extract API key from URL for rate limiting."""
    if "pubchem.ncbi.nlm.nih.gov" in url:
        return "pubchem"
    elif "ebi.ac.uk/chembl" in url:
        return "chembl"
    elif "platform.opentargets.org" in url:
        return "opentargets"
    elif "api.fda.gov" in url:
        return "openfda"
    elif "rxnav.nlm.nih.gov" in url:
        return "rxnav"
    elif "dailymed.nlm.nih.gov" in url:
        return "dailymed"
    elif "arax.transltr.io" in url or "arax.ncats.io" in url:
        return "arax"
    elif "ebi.ac.uk/chebi" in url or "ebi.ac.uk/ols" in url:
        return "ebi_ols"
    elif "uniprot.org" in url or "rest.uniprot.org" in url:
        return "uniprot"
    elif "id.nlm.nih.gov/mesh" in url:
        return "mesh"
    return "default"


# --------------------------------------------------------------------------
# Decorator for easy rate limiting
# --------------------------------------------------------------------------

def rate_limited(api_key: Optional[str] = None, tokens: int = 1):
    """Decorator to rate limit a function."""
    def decorator(func: Callable) -> Callable:
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            limiter = get_rate_limiter()
            key = api_key or func.__module__
            limiter.acquire(key, tokens=tokens)
            return func(*args, **kwargs)
        return wrapper
    return decorator


def circuit_protected(api_key: Optional[str] = None, fallback: Optional[Callable] = None):
    """Decorator to protect a function with circuit breaker."""
    def decorator(func: Callable) -> Callable:
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            registry = get_circuit_registry()
            key = api_key or func.__module__
            return registry.execute(key, func, *args, fallback=fallback, **kwargs)
        return wrapper
    return decorator


# --------------------------------------------------------------------------
# Integration with HTTP cache
# --------------------------------------------------------------------------

def protected_request(
    fetcher: Callable,
    url: str,
    *,
    rate_limit: bool = True,
    circuit_breaker: bool = True,
    fallback: Optional[Callable] = None,
) -> Any:
    """Execute a request with rate limiting and circuit breaker."""
    api_key = get_api_key(url)
    
    limiter = get_rate_limiter() if rate_limit else None
    registry = get_circuit_registry() if circuit_breaker else None
    
    if limiter:
        rate_config = API_RATE_LIMITS.get(api_key)
        limiter.acquire(api_key, config=rate_config)
    
    if registry:
        circuit_config = API_CIRCUIT_CONFIGS.get(api_key)
        return registry.execute(api_key, fetcher, config=circuit_config, fallback=fallback)
    
    return fetcher()


if __name__ == "__main__":
    # Simple test
    import time
    
    limiter = RateLimiter()
    config = RateLimiterConfig(requests_per_second=5.0, burst=10)
    
    print("Testing rate limiter...")
    start = time.time()
    for i in range(15):
        limiter.acquire("test", config=config)
    elapsed = time.time() - start
    print(f"15 requests at 5/sec: {elapsed:.2f}s (expected ~3s)")
    
    print("\nTesting circuit breaker...")
    registry = CircuitBreakerRegistry()
    config = CircuitBreakerConfig(failure_threshold=3, success_threshold=2, timeout_seconds=1)
    
    def fail():
        raise RuntimeError("Simulated failure")
    
    def succeed():
        return "ok"
    
    # Trip the breaker
    for i in range(4):
        try:
            registry.execute("test_service", fail)
        except RuntimeError:
            pass
    
    print(f"State after failures: {registry.get_breaker('test_service').state}")
    
    # Wait for half-open
    time.sleep(1.5)
    print(f"State after timeout: {registry.get_breaker('test_service').state}")
    
    # Recover
    for i in range(2):
        try:
            registry.execute("test_service", succeed)
        except RuntimeError:
            pass
    
    print(f"State after recovery: {registry.get_breaker('test_service').state}")