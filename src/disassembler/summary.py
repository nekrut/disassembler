"""The summary contract, shared by every Python tool.

One writer, so the tools cannot drift apart. The rules are in `docs/summaries.md`;
`walker/src/io/output.rs` is the same contract on the Rust side.

Blocks, always in this order: `schema`, `tool`, `inputs`, `settings`, `run`, `discards`,
`cohort` (optional). Nothing in a summary scales with the cohort: per-accession rows are
tables, written on request.
"""

from __future__ import annotations

import hashlib
import bisect
import json
import os
import time
from pathlib import Path

# 3: run-level blocks only. Schema 2 carried one record per unit in `records[]`.
SCHEMA = 3


def seq_sha256(seq: str | bytes) -> str:
    """Lowercase hex sha256 of a sequence, uppercased first.

    How a summary names a sequence without carrying it. Matches `seq_sha256` in the walker, so
    a hash means the same thing on both sides of the suite.
    """
    if isinstance(seq, str):
        seq = seq.encode()
    return hashlib.sha256(seq.upper()).hexdigest()


def quantiles(values) -> dict | None:
    """`p10`, `p25`, `p50`, `p75`, `p90`, `mean`, to 4 decimals, or None when empty.

    The same five quantiles under the same names everywhere. 0.1.x `lexicmap` (now `tile`)
    called the median `p50_median` and the walker reported no quantiles at all, so neither of
    a pair of summaries could be read with the other's parser.
    """
    v = sorted(float(x) for x in values)
    if not v:
        return None

    def at(q: float) -> float:
        """Linear interpolation between the two neighbouring order statistics.

        This used to be `v[round((n - 1) * q)]`, which with banker's rounding returned
        one of the two middle values of an even cohort, sometimes the lower and sometimes the
        upper. The p50s drive the tiler's divergent-regime call, so coverages of 0.55 and 0.65
        (true median 0.60) reported 0.55 and `divergent`, while 0.50/0.55/0.65/0.70 reported
        0.65 and `conserved`. This is numpy's "linear" and
        `statistics.quantiles(method="inclusive")`.
        """
        pos = (len(v) - 1) * q
        lo = int(pos)
        hi = min(lo + 1, len(v) - 1)
        return v[lo] + (v[hi] - v[lo]) * (pos - lo)

    return {
        "p10": round(at(0.10), 4),
        "p25": round(at(0.25), 4),
        "p50": round(at(0.50), 4),
        "p75": round(at(0.75), 4),
        "p90": round(at(0.90), 4),
        "mean": round(sum(v) / len(v), 4),
    }


def quantiles_from_counts(counts, scale: float = 1.0) -> dict | None:
    """`quantiles` over a multiset given as {value: how many}, each value times `scale`.

    A stage that streams millions of records cannot keep one Python float per record
    just to report five quantiles; where the values are small integers, such as how many
    reference positions an accession covered, a Counter is bounded by the range instead and
    is exact. The result has to agree with `quantiles` on the same multiset, including the
    interpolation, so the order statistics are addressed by index rather than recomputed.
    """
    total = sum(counts.values())
    if total == 0:
        return None
    values = sorted(counts)
    cumulative, running = [], 0
    for v in values:
        running += counts[v]
        cumulative.append(running)

    def nth(i: int) -> float:
        """The i-th smallest value, 0-based."""
        return values[bisect.bisect_right(cumulative, i)] * scale

    def at(q: float) -> float:
        pos = (total - 1) * q
        lo = int(pos)
        hi = min(lo + 1, total - 1)
        return nth(lo) + (nth(hi) - nth(lo)) * (pos - lo)

    mean = sum(v * n for v, n in counts.items()) * scale / total
    return {
        "p10": round(at(0.10), 4),
        "p25": round(at(0.25), 4),
        "p50": round(at(0.50), 4),
        "p75": round(at(0.75), 4),
        "p90": round(at(0.90), 4),
        "mean": round(mean, 4),
    }


def tool(name: str, version: str, external: list[dict] | None = None) -> dict:
    """The `tool` block. `external` is every binary whose version changes the result."""
    from disassembler import __version__

    return {
        "name": name,
        "version": version,
        "disassembler": __version__,
        "external": external or [],
    }


def source(kind: str, ident: str, n_requested: int) -> dict:
    """The `inputs.source` block. `kind` is one of s3, file, galaxy, stdin, cache."""
    return {"kind": kind, "id": ident, "n_requested": int(n_requested)}


def run_block(
    status: str,
    started: float,
    wall_seconds: float,
    n_records: int,
    n_ok: int,
    stage_seconds: dict | None = None,
    exit_code: int | None = None,
    error: str | None = None,
) -> dict:
    """The `run` block. `started` is a UNIX timestamp; it is written as ISO 8601 UTC."""
    if status not in ("ok", "partial", "failed"):
        raise ValueError(f"status must be ok, partial or failed, not {status!r}")
    block = {
        "status": status,
        "exit_code": (1 if status == "failed" else 0) if exit_code is None else exit_code,
        "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(started)),
        "wall_seconds": round(wall_seconds, 3),
        "stage_seconds": stage_seconds or {},
        "n_records": int(n_records),
        "n_ok": int(n_ok),
    }
    if error is not None:
        block["error"] = error
    return block


def status_of(n_records: int, n_ok: int) -> str:
    """`ok` when everything worked, `failed` when nothing did, `partial` in between."""
    if n_records > 0 and n_ok == n_records:
        return "ok"
    return "failed" if n_ok == 0 else "partial"


def _block(key: str, value) -> str:
    body = json.dumps(value, indent=2, sort_keys=False)
    return f'  "{key}": ' + body.replace("\n", "\n  ")


def write(
    path,
    *,
    tool: dict,
    inputs: dict,
    settings: dict,
    run: dict,
    discards: dict,
    cohort: dict | None = None,
) -> Path | None:
    """Write one summary, atomically. Called on every path, failure included, so a missing
    summary is never how a caller learns something went wrong. `path` is None under
    `--no-summary`, and nothing is written."""
    if path is None:
        return None
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    blocks = [("tool", tool), ("inputs", inputs), ("settings", settings), ("run", run),
              ("discards", discards)]
    if cohort is not None:
        blocks.append(("cohort", cohort))
    part = path.with_name(path.name + ".part")
    with part.open("w", encoding="utf-8") as f:
        f.write("{\n")
        f.write(f'  "schema": {SCHEMA},\n')
        f.write(",\n".join(_block(k, v) for k, v in blocks) + "\n}\n")
    os.replace(part, path)
    return path
