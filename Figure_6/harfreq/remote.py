"""Small, resumable reads of the public gnomAD v4.1 genome release."""

import gzip
import json
import os
import random
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import requests

BASE = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/"
HT = BASE + "ht/genomes/gnomad.genomes.v4.1.allele_number_all_sites.ht/"
_connections = threading.local()


def download(url, start=None, end=None):
    """Fetch a complete object, an inclusive byte interval, or a suffix (negative start)."""
    headers = {"Accept-Encoding": "identity"}
    if start is not None:
        headers["Range"] = f"bytes={start}" if start < 0 else f"bytes={start}-{end}"
    if not hasattr(_connections, "session"):
        _connections.session = requests.Session()
    for attempt in range(6):
        try:
            with _connections.session.get(url, headers=headers, timeout=(15, 60), stream=True) as r:
                r.raise_for_status()
                if start is None:
                    return r.content
                if r.status_code != 206:
                    raise ValueError(f"HTTP byte ranges unavailable: {url}")
                interval, length = r.headers["Content-Range"].split("/")
                length = int(length)
                lo, hi = (
                    (max(0, length + start), length - 1)
                    if start < 0
                    else (start, min(end, length - 1))
                )
                if interval != f"bytes {lo}-{hi}" or len(r.content) != hi - lo + 1:
                    raise ValueError(f"Unexpected byte range for {url}: {interval}")
                return r.content
        except requests.RequestException:
            if attempt == 5:
                raise
            time.sleep(2**attempt + random.random())


def cache_bytes(path, data):
    """Publish only complete responses and respect the output permission convention."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        try:
            f.write(data)
            f.flush()
            os.fchmod(f.fileno(), 0o644)
            os.replace(f.name, path)
        finally:
            if os.path.exists(f.name):
                os.unlink(f.name)


def cached_json(path, build):
    if not path.exists():
        cache_bytes(path, gzip.compress(json.dumps(build()).encode(), compresslevel=2))
    with gzip.open(path) as f:
        return json.load(f)


def batch(title, fn, jobs, workers):
    """Bound parallelism and report progress for the two public data sources."""
    jobs = list(jobs)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, part in enumerate(pool.map(fn, jobs), 1):
            if i % 250 == 0 or i == len(jobs):
                print(f"{title}: {i}/{len(jobs)}", flush=True)
            yield part
