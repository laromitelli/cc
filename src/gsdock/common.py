"""Shared plumbing: paths, cached HTTP, provenance records.

Design rules this module exists to enforce:

1. Every byte fetched from a remote API is cached on disk under
   ``data/cache`` keyed by a hash of the request. A re-run is therefore
   reproducible and offline-capable, and a reviewer can diff the cache.
2. Every stage writes a provenance record (what it read, what it wrote,
   tool versions, UTC timestamp, content hashes). A result without a
   provenance record is treated as not having happened.
3. Nothing here raises bare exceptions on network trouble; callers get a
   typed failure so a single dead endpoint does not void a whole audit.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import sys
import time
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

# --------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------

# repo root = two levels above this file (src/gsdock/common.py -> repo)
ROOT = Path(__file__).resolve().parents[2]

CONFIG_DIR = ROOT / "config"
DATA_DIR = ROOT / "data"
CACHE_DIR = DATA_DIR / "cache"
RAW_DIR = DATA_DIR / "raw"           # untouched downloads (read-only by convention)
WORK_DIR = DATA_DIR / "work"         # cleaned / derived structures
REPORT_DIR = ROOT / "reports"
PROV_DIR = REPORT_DIR / "provenance"

for _d in (CACHE_DIR, RAW_DIR, WORK_DIR, REPORT_DIR, PROV_DIR):
    _d.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------------------------------
# HTTP with on-disk cache
# --------------------------------------------------------------------------

USER_AGENT = "gsdock-pipeline/0.1 (open-source structural bioinformatics workflow)"

# Deliberately generic. Do not put an email or institution here: the
# pipeline should not leak operator identity to third-party APIs.

_SESSION: requests.Session | None = None


def _session() -> requests.Session:
    global _SESSION
    if _SESSION is None:
        s = requests.Session()
        s.headers.update({"User-Agent": USER_AGENT, "Accept": "application/json"})
        _SESSION = s
    return _SESSION


class FetchError(RuntimeError):
    """Remote fetch failed after retries. Carries the URL for the report."""

    def __init__(self, url: str, detail: str) -> None:
        super().__init__(f"{url}: {detail}")
        self.url = url
        self.detail = detail


def _cache_key(method: str, url: str, body: Any) -> str:
    blob = json.dumps({"m": method, "u": url, "b": body}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()[:40]


def http_json(
    url: str,
    *,
    method: str = "GET",
    json_body: Any = None,
    use_cache: bool = True,
    timeout: int = 40,
    retries: int = 3,
    allow_404: bool = False,
) -> Any:
    """Fetch JSON with on-disk caching, retry and backoff.

    ``allow_404`` returns ``None`` instead of raising when the resource is
    genuinely absent -- which, for an audit, is itself a finding (e.g. a
    PDB entity that has no non-polymer components).
    """
    key = _cache_key(method, url, json_body)
    cache_file = CACHE_DIR / f"{key}.json"

    if use_cache and cache_file.exists():
        with cache_file.open("r", encoding="utf-8") as fh:
            cached = json.load(fh)
        if cached.get("status") == 404:
            if allow_404:
                return None
            raise FetchError(url, "404 (cached)")
        return cached["payload"]

    last = ""
    for attempt in range(retries):
        try:
            if method == "GET":
                resp = _session().get(url, timeout=timeout)
            else:
                resp = _session().post(url, json=json_body, timeout=timeout)

            if resp.status_code == 404:
                if use_cache:
                    cache_file.write_text(json.dumps({"status": 404}), encoding="utf-8")
                if allow_404:
                    return None
                raise FetchError(url, "404 not found")

            if resp.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {resp.status_code}"
                time.sleep(2 ** attempt)
                continue

            resp.raise_for_status()
            payload = resp.json()
            if use_cache:
                cache_file.write_text(
                    json.dumps({"status": 200, "payload": payload}), encoding="utf-8"
                )
            return payload

        except FetchError:
            raise
        except requests.RequestException as exc:  # network, DNS, timeout, bad JSON
            last = f"{type(exc).__name__}: {exc}"
            time.sleep(2 ** attempt)

    raise FetchError(url, f"failed after {retries} attempts ({last})")


def http_text(url: str, *, use_cache: bool = True, timeout: int = 60, retries: int = 3) -> str:
    """Fetch a text payload (FASTA, PDB, mmCIF) with the same caching policy."""
    key = _cache_key("GET", url, None)
    cache_file = CACHE_DIR / f"{key}.txt"

    if use_cache and cache_file.exists():
        return cache_file.read_text(encoding="utf-8")

    last = ""
    for attempt in range(retries):
        try:
            resp = _session().get(url, timeout=timeout, headers={"Accept": "*/*"})
            if resp.status_code == 404:
                raise FetchError(url, "404 not found")
            if resp.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {resp.status_code}"
                time.sleep(2 ** attempt)
                continue
            resp.raise_for_status()
            text = resp.text
            if use_cache:
                cache_file.write_text(text, encoding="utf-8")
            return text
        except FetchError:
            raise
        except requests.RequestException as exc:
            last = f"{type(exc).__name__}: {exc}"
            time.sleep(2 ** attempt)

    raise FetchError(url, f"failed after {retries} attempts ({last})")


# --------------------------------------------------------------------------
# Provenance
# --------------------------------------------------------------------------


def rel(path: str | Path) -> str:
    """Repo-relative POSIX path, for anything written into ``reports/``.

    Reports are committed, so a path in one is read on machines other than
    the one that wrote it. An absolute path there records the operator's
    home directory and nothing of scientific interest, and it sends the
    next reader looking for a file that does exist -- one directory tree
    over. Paths outside the repo are returned unchanged, because shortening
    them would be a lie rather than a convenience.
    """
    p = Path(path)
    try:
        return p.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(p)


def resolve_report_path(recorded: str, *, default_dir: Path | None = None) -> Path:
    """Turn a path recorded in a report back into a file on this machine.

    Accepts all three forms a report may hold: a repo-relative path (what
    ``rel`` writes now), and the absolute POSIX or Windows paths that
    earlier runs wrote. ``default_dir`` is where to look when only the file
    name survives -- a path written on another platform cannot be walked,
    only its last component read.
    """
    p = Path(recorded)
    if p.is_absolute() and p.exists():
        return p
    candidate = ROOT / recorded
    if candidate.exists():
        return candidate
    name = re.split(r"[\\/]", recorded)[-1]
    if default_dir is not None:
        return default_dir / name
    return Path(name)


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@dataclass
class Provenance:
    """A record of one pipeline stage. Written as JSON next to the outputs."""

    stage: str
    started_utc: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat())
    finished_utc: str | None = None
    inputs: dict[str, Any] = field(default_factory=dict)
    outputs: dict[str, str] = field(default_factory=dict)   # path -> sha256
    parameters: dict[str, Any] = field(default_factory=dict)
    environment: dict[str, str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    failures: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.environment = {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "requests": requests.__version__,
        }

    def add_output(self, path: str | Path) -> None:
        p = Path(path)
        if p.exists():
            self.outputs[rel(p)] = sha256_file(p)

    def note(self, msg: str) -> None:
        self.notes.append(msg)

    def fail(self, msg: str) -> None:
        self.failures.append(msg)

    def write(self) -> Path:
        self.finished_utc = datetime.now(timezone.utc).isoformat()
        stamp = self.started_utc.replace(":", "").replace("-", "")[:15]
        out = PROV_DIR / f"{self.stage}_{stamp}.json"
        out.write_text(json.dumps(asdict(self), indent=2), encoding="utf-8")
        return out


# --------------------------------------------------------------------------
# Config loading
# --------------------------------------------------------------------------


def load_targets(path: str | Path | None = None) -> dict[str, Any]:
    """Load config/targets.yaml and index targets by id."""
    import yaml

    p = Path(path) if path else CONFIG_DIR / "targets.yaml"
    with p.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    by_id: dict[str, Any] = {}
    for t in cfg.get("targets", []):
        if t["id"] in by_id:
            raise ValueError(f"duplicate target id in {p}: {t['id']}")
        by_id[t["id"]] = t
    cfg["by_id"] = by_id
    return cfg


def primary_targets(cfg: dict[str, Any]) -> list[dict[str, Any]]:
    """Targets that are actually being screened (excludes partner-only entries)."""
    return [t for t in cfg["targets"] if t.get("role") != "partner"]
