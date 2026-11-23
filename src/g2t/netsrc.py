"""Network sources for the metadata look-ups (ENA, NCBI, DDBJ): a rate limiter shared by threads, a proxy policy per
source, a circuit breaker, short retries for connection errors, and batch fetching that bisects a failing batch.

Measured (2026-11): ENA works DIRECT (through the proxy 4 of 10 TLS handshakes end in EOF); NCBI must go THROUGH the
proxy (direct connections time out); DDBJ direct. Override per source with ``G2T_PROXY_<NAME>=direct|proxy`` or
``Source.proxy``. "proxy" means the proxy variables of the environment.

Why bisecting: a failing batch of 200 used to be split into 200 single requests with 2 / 4 / 8 s sleeps, which made
1000 accessions take 634 s (healthy: ~40 s). Now the batch is halved until the bad id stands alone (~2 log2(n)
requests), within a wall-clock budget per batch; a source that fails 5 times in a row is skipped for 10 minutes.
"""
from __future__ import annotations

import os
import random
import ssl
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from typing import Any, TypeVar

T = TypeVar("T")

DEFAULT_PROXY = {"ena": "direct", "ncbi": "proxy", "ddbj": "direct"}
DEFAULT_RATE = {"ena": 5.0, "ncbi": 3.0, "ddbj": 2.0}  # requests per second
BREAKER_FAILS = 5
BREAKER_PAUSE = 600.0  # s
RETRIES = 3
BATCH_BUDGET = 120.0  # s of wall-clock per batch before the rest is given up (marked failed, retried next run)


class SourceDown(RuntimeError):
    """The source's circuit breaker is open."""


class HTTPFail(RuntimeError):
    """A permanent HTTP answer (4xx other than 429): the source is up, this request is wrong."""


class Source:
    def __init__(self, name: str, rate: float | None = None, proxy: str | None = None,
                 clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep):
        self.name = name
        self.rate = rate if rate is not None else DEFAULT_RATE.get(name, 3.0)
        self.proxy = proxy or os.environ.get(f"G2T_PROXY_{name.upper()}") or DEFAULT_PROXY.get(name, "proxy")
        self.clock, self.sleep = clock, sleep
        self.fails = 0
        self.down_until = 0.0
        self._next = 0.0
        self._lock = threading.Lock()

    def available(self) -> bool:
        return self.clock() >= self.down_until

    def _wait(self) -> None:
        """Token bucket with one token: requests of all threads are spaced 1/rate seconds apart."""
        with self._lock:
            now = self.clock()
            start = max(now, self._next)
            self._next = start + 1.0 / self.rate
        if start > now:
            self.sleep(start - now)

    def _ok(self) -> None:
        with self._lock:
            self.fails = 0

    def _fail(self) -> None:
        with self._lock:
            self.fails += 1
            if self.fails >= BREAKER_FAILS:
                self.down_until = self.clock() + BREAKER_PAUSE
                self.fails = 0

    def call(self, fn: Callable[[], T]) -> T:
        """fn() under the rate limit and the breaker. Connection / TLS / timeout / 429 / 5xx errors are retried after
        0.5-1 s (up to RETRIES times); each call that still fails counts once for the breaker. A permanent HTTP
        error (400, 404 ...) means the source answered: it raises ``HTTPFail`` without touching the breaker."""
        if not self.available():
            raise SourceDown(self.name)
        err: Exception | None = None
        for attempt in range(RETRIES + 1):
            self._wait()
            try:
                out = fn()
            except urllib.error.HTTPError as exc:
                if exc.code not in (429, 500, 502, 503, 504):
                    self._ok()
                    raise HTTPFail(f"{self.name}: HTTP {exc.code}") from exc
                err = exc
            except (OSError, ssl.SSLError, TimeoutError, EOFError) as exc:  # URLError is an OSError
                err = exc
            else:
                self._ok()
                return out
            if attempt < RETRIES:
                self.sleep(random.uniform(0.5, 1.0))  # noqa: S311 - jitter only
        self._fail()
        raise ConnectionError(f"{self.name}: {type(err).__name__}: {err}") from err


_SOURCES: dict[str, Source] = {}


def get(name: str) -> Source:
    if name not in _SOURCES:
        _SOURCES[name] = Source(name)
    return _SOURCES[name]


def reset() -> None:
    _SOURCES.clear()


TLS12_HOSTS = ("ddbj.nig.ac.jp",)  # TLS 1.3 handshake hangs with OpenSSL >= 3.5 (measured 2026-11-23); 1.2 takes 0.2 s


def _tls12_context() -> ssl.SSLContext:
    ctx = ssl.create_default_context()
    ctx.maximum_version = ssl.TLSVersion.TLSv1_2
    return ctx


def _urlopen(req: urllib.request.Request, proxy: str, timeout: float) -> bytes:
    """The one place that touches the network (tests replace it)."""
    handlers: list[Any] = [urllib.request.ProxyHandler({})] if proxy == "direct" else []
    if (urllib.parse.urlsplit(req.full_url).hostname or "").endswith(TLS12_HOSTS):
        handlers.append(urllib.request.HTTPSHandler(context=_tls12_context()))
    opener = urllib.request.build_opener(*handlers)
    with opener.open(req, timeout=timeout) as r:
        data: bytes = r.read()
    return data


def request(name: str, url: str, data: dict[str, str] | None = None, timeout: float = 60.0,
            headers: dict[str, str] | None = None) -> bytes:
    """GET (data None) or form POST through source ``name`` (rate limit, proxy policy, retries, breaker)."""
    src = get(name)
    body = urllib.parse.urlencode(data).encode() if data is not None else None
    req = urllib.request.Request(url, data=body, headers=headers or {})
    return src.call(lambda: _urlopen(req, src.proxy, timeout))


def bisect_fetch(ids: list[str], fn: Callable[[list[str]], T], budget: float = BATCH_BUDGET,
                 clock: Callable[[], float] = time.monotonic) -> tuple[list[T], list[str]]:
    """fn(ids) -> result, raising on failure. A failing batch is halved until single ids; an id that still fails is
    returned in the failed list. -> (results of the parts that worked, failed ids). When the source is down or the
    wall-clock ``budget`` for this batch is spent, everything not yet fetched is returned as failed at once (never
    one request per id)."""
    t0 = clock()
    out: list[T] = []
    failed: list[str] = []

    def go(part: list[str]) -> None:
        if clock() - t0 > budget:
            failed.extend(part)
            return
        try:
            out.append(fn(part))
            return
        except SourceDown:
            failed.extend(part)
            return
        except Exception:  # noqa: BLE001 - network / parse
            if len(part) == 1:
                failed.extend(part)
                return
        mid = len(part) // 2
        go(part[:mid])
        go(part[mid:])

    if ids:
        go(list(ids))
    return out, failed


def proxy_info() -> dict[str, Any]:
    return {n: get(n).proxy for n in ("ena", "ncbi", "ddbj")}
