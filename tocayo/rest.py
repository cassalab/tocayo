"""Ensembl REST client: batching, retries, rate limiting, and a persistent SQLite cache.

Only public identifiers are sent (genomic coordinates, HGVS strings, gene symbols, stable IDs).
Standard library only.
"""
import json
import os
import sqlite3
import ssl
import sys
import threading
import time
import urllib.error
import urllib.request

SERVER = os.environ.get("TOCAYO_ENSEMBL_SERVER", "https://rest.ensembl.org")
UA = "tocayo/2.0 (research pipeline)"
_CAFILE = "/etc/ssl/cert.pem"
CTX = ssl.create_default_context(cafile=_CAFILE) if os.path.exists(_CAFILE) else ssl.create_default_context()


class RateLimiter:
    """Keeps requests under Ensembl's limit of 15 per second (default 10)."""

    def __init__(self, per_second=10.0):
        self.dt = 1.0 / per_second
        self.lock = threading.Lock()
        self.next = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            if now < self.next:
                time.sleep(self.next - now)
            self.next = max(now, self.next) + self.dt


_LIMIT = RateLimiter(float(os.environ.get("TOCAYO_REST_RPS", "10")))


def request(path, payload=None, params=None, timeout=600, tries=8, log=None):
    """GET (payload None) or POST JSON to the Ensembl REST server. Returns parsed JSON, or None on failure.

    400 responses are returned as {"_error": status, "_body": text} so callers can split a batch.
    """
    url = SERVER + path
    if params:
        url += "?" + "&".join(f"{k}={v}" for k, v in params.items())
    data = None if payload is None else json.dumps(payload).encode()
    delay = 5
    for _ in range(tries):
        _LIMIT.wait()
        req = urllib.request.Request(url, data=data, headers={
            "Content-Type": "application/json", "Accept": "application/json", "User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(float(e.headers.get("Retry-After", 10)) + 1)
                continue
            if e.code in (400, 404):
                try:
                    body = e.read().decode()[:500]
                except Exception:
                    body = ""
                return {"_error": e.code, "_body": body}
            (log or _stderr)(f"HTTP {e.code} on {path}; retrying in {delay}s")
        except Exception as e:  # network errors, timeouts
            (log or _stderr)(f"{type(e).__name__} on {path}: {str(e)[:120]}; retrying in {delay}s")
        time.sleep(delay)
        delay = min(delay * 2, 120)
    return None


def _stderr(msg):
    print(msg, file=sys.stderr, flush=True)


class Cache:
    """Key -> JSON store in one SQLite file. Thread-safe; one table per namespace."""

    def __init__(self, path):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.path = path
        self.lock = threading.Lock()
        self.db = sqlite3.connect(path, check_same_thread=False, timeout=60)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=NORMAL")
        self.tables = set()

    def _t(self, ns):
        if ns not in self.tables:
            with self.lock:
                self.db.execute(f"CREATE TABLE IF NOT EXISTS {ns} (k TEXT PRIMARY KEY, v TEXT)")
                self.db.commit()
            self.tables.add(ns)
        return ns

    def get_many(self, ns, keys):
        t = self._t(ns)
        out = {}
        keys = list(keys)
        with self.lock:
            for i in range(0, len(keys), 900):
                chunk = keys[i:i + 900]
                q = f"SELECT k, v FROM {t} WHERE k IN ({','.join('?' * len(chunk))})"
                for k, v in self.db.execute(q, chunk):
                    out[k] = json.loads(v)
        return out

    def put_many(self, ns, items):
        t = self._t(ns)
        with self.lock:
            self.db.executemany(f"INSERT OR REPLACE INTO {t} (k, v) VALUES (?, ?)",
                                [(k, json.dumps(v, separators=(",", ":"))) for k, v in items.items()])
            self.db.commit()

    def keys(self, ns):
        t = self._t(ns)
        with self.lock:
            return [k for (k,) in self.db.execute(f"SELECT k FROM {t}")]

    def count(self, ns):
        t = self._t(ns)
        with self.lock:
            return self.db.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]


def batched_fetch(keys, fetch_batch, cache, ns, batch_size, workers=2, log=None, label="items", cache_missing=True):
    """Fetch values for keys not already cached, in parallel batches. fetch_batch(list) -> dict.

    Keys that the server cannot resolve are cached as {"_missing": 1} so they are not re-queried.
    Returns a dict for all requested keys that resolved (including cached ones).
    """
    keys = list(dict.fromkeys(keys))
    have = cache.get_many(ns, keys)
    todo = [k for k in keys if k not in have]
    say = log or (lambda m: None)
    if todo:
        say(f"[{ns}] {len(keys)} {label}: {len(have)} cached, fetching {len(todo)} from Ensembl")
    batches = [todo[i:i + batch_size] for i in range(0, len(todo), batch_size)]
    lock = threading.Lock()
    state = {"done": 0, "t0": time.time()}

    def run():
        while True:
            with lock:
                if not batches:
                    return
                b = batches.pop(0)
            got = fetch_batch(b)
            if got is None:  # hard failure: do not cache, report
                say(f"[{ns}] batch of {len(b)} failed after retries; left uncached")
                continue
            for k in b:
                got.setdefault(k, {"_missing": 1})
            cache.put_many(ns, got if cache_missing else {k: v for k, v in got.items() if not v.get("_missing") and v.get("vcf", 1)})
            with lock:
                have.update(got)
                state["done"] += len(b)
                el = time.time() - state["t0"]
                if state["done"] == len(todo) or state["done"] % (batch_size * 10) < len(b):
                    say(f"[{ns}] {state['done']}/{len(todo)} fetched in {el:.0f}s ({state['done'] / max(el, 1e-9):.1f}/s)")

    th = [threading.Thread(target=run) for _ in range(max(1, workers))]
    for t in th:
        t.start()
    for t in th:
        t.join()
    return {k: v for k, v in have.items() if not (isinstance(v, dict) and v.get("_missing"))}
