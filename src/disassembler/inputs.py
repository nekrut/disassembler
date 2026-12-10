"""Recognise a discovery output by its content and read accessions and scores from it.

Four kinds are read: a bare accession list, a LexicMap table, a kmindex JSON (one merged file,
or shard files), and any tab-separated table with an `accession` column. The kind is decided
from the content, never from the file name, and anything else is refused.
"""

from __future__ import annotations

import collections
import itertools
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from disassembler.textio import open_input, open_text

ACCESSION_LIST = "accession_list"
ACCESSION_TABLE = "accession_table"
LEXICMAP_TABLE = "lexicmap_table"
KMINDEX_JSON = "kmindex_json"

LABEL = {
    ACCESSION_LIST: "accession list",
    ACCESSION_TABLE: "table with an accession column",
    LEXICMAP_TABLE: "LexicMap table",
    KMINDEX_JSON: "kmindex JSON",
}

ACCEPTED = ("a bare accession list (one per line), a LexicMap table (with an `sgenome` "
            "column), a kmindex JSON, or a tab-separated table with an `accession` column")

# The walker's own rule for one accession (walker/src/io/input.rs).
ACCESSION = re.compile(r"[A-Za-z0-9_-]{1,64}\Z")

LEXICMAP_ACCESSION = "sgenome"
LEXICMAP_SCORE = "qcovGnm"
LEXICMAP_QUERY = "query"
KMINDEX_SCORE = "score"


class Unrecognised(ValueError):
    """The input is none of the kinds this suite reads."""


class Empty(ValueError):
    """The one input given holds no line that is not blank or a comment, so it has no kind.
    `walk` reads it as an empty accession list, which is what `stratify --allow-empty`
    writes; an empty file among several is a truncated shard and stays a plain error."""


@dataclass
class Cohort:
    kind: str
    sources: list
    accessions: list                 # distinct; score order for kmindex, file order otherwise
    scores: dict | None = None       # accession -> value of `column`
    column: str | None = None
    targets: list = field(default_factory=list)   # kmindex records, or LexicMap queries
    n_rows: int = 0                  # data rows, or kmindex hits, read
    notes: list = field(default_factory=list)     # things the caller should print as warnings
    counts: dict = field(default_factory=dict)    # what was dropped on the way in


def describe(c: Cohort) -> str:
    """One line: what was detected and how many accessions came out."""
    what = LABEL[c.kind]
    src = c.sources[0] if len(c.sources) == 1 else f"{len(c.sources)} files"
    rows = "hits" if c.kind == KMINDEX_JSON else "rows"
    extra = f", {c.n_rows:,} {rows}" if c.kind != ACCESSION_LIST else ""
    return f"input: {what} ({src}){extra}, {len(c.accessions):,} accessions"


_open = open_input


def _expand(paths) -> list:
    """Each directory becomes its regular, non-hidden files."""
    out = []
    for p in paths:
        q = Path(p)
        if str(p) != "-" and q.is_dir():
            files = sorted(x for x in q.iterdir() if x.is_file() and not x.name.startswith("."))
            if not files:
                raise ValueError(f"{p}: the directory holds no files")
            out.extend(str(x) for x in files)
        else:
            out.append(str(p))
    return out


def _first_content_line(fh):
    """`(line number, line)` of the first line that is not blank or a `#` comment."""
    for n, line in enumerate(fh, 1):
        s = line.strip()
        if not s or (s.startswith("#") and "\t" not in s):
            continue
        return n, line
    return 0, ""


def _columns(header: str) -> list:
    return [c.strip() for c in header.rstrip("\r\n").lstrip("#").split("\t")]


def sniff(first: str) -> str:
    """The kind a file is, from its first content line. Raises `Unrecognised`."""
    s = first.strip()
    if s.startswith("{"):
        return KMINDEX_JSON
    cols = _columns(first)
    lowered = [c.lower() for c in cols]
    if LEXICMAP_ACCESSION in cols:
        return LEXICMAP_TABLE
    if "accession" in lowered:
        return ACCESSION_TABLE
    if "\t" not in s and ACCESSION.match(s):
        return ACCESSION_LIST
    raise Unrecognised(f"not recognised: the first line is {s[:60]!r}. Expected {ACCEPTED}")


# kmindex ---------------------------------------------------------------------------------

def safe_target_name(raw):
    """First token of a kmindex record name, minus the phiX174 spike-in prefix and path
    separators. None when nothing usable is left."""
    tokens = str(raw).split()
    if not tokens:
        return None
    name = tokens[0].replace("phiX174_", "").replace("phiX174", "")
    name = name.replace("/", "_").replace("\\", "_").strip(". ")
    return None if not name or name in (".", "..") else name


KMINDEX_SHAPE = "a kmindex result is {index: {record: {accession: score}}}"


def _json_kind(value) -> str:
    return {dict: "an object", list: "a list", str: "a string", bool: "a boolean",
            type(None): "null"}.get(type(value), "a number")


def merge_kmindex(payload: dict, per_target) -> tuple:
    """Fold one kmindex result into `per_target` (record -> {accession: best score}).

    Reads `{index: {record: {accession: ratio}}}` and the `json_vec` form, where the ratio is
    `{"R": ratio, "P": [...]}`. Returns `(unusable record names, non-numeric hits, hits)`.
    Raises ValueError for any other JSON object: a level that is not an object was skipped
    once, so a summary or a flat `{accession: score}` file was read as a result with no hits,
    or with its key names as accessions.
    """
    if "schema" in payload and isinstance(payload.get("tool"), dict):
        raise ValueError(f"this is the summary of a disassembler "
                         f"{payload['tool'].get('name', '')} run, not a kmindex result".replace("  ", " "))
    n_bad_target = n_unparsed = n_hits = 0
    for index, records in payload.items():
        if not isinstance(records, dict):
            flat = (" A flat {accession: score} object is not read."
                    if isinstance(records, (int, float)) and not isinstance(records, bool)
                    else "")
            raise ValueError(f"not a kmindex result: {index!r} holds {_json_kind(records)}, "
                             f"not the records of an index; {KMINDEX_SHAPE}.{flat}")
        for name, hits in records.items():
            if not isinstance(hits, dict):
                raise ValueError(f"not a kmindex result: {name!r} under {index!r} holds "
                                 f"{_json_kind(hits)}, not the hits of a record; "
                                 f"{KMINDEX_SHAPE}")
            target = safe_target_name(name)
            if target is None:
                n_bad_target += 1
                continue
            best = per_target[target]
            for acc, score in hits.items():
                if isinstance(score, dict) and "R" in score:
                    score = score["R"]
                try:
                    sc = float(score)
                except (TypeError, ValueError):
                    n_unparsed += 1
                    continue
                n_hits += 1
                if sc > best.get(acc, 0.0):
                    best[acc] = sc
    return n_bad_target, n_unparsed, n_hits


def by_score(scores: dict) -> list:
    """Accessions by score, highest first, ties by accession. Two sorts, no tuple per key."""
    accs = sorted(scores)
    accs.sort(key=lambda a: -scores[a])
    return accs


def _read_kmindex(texts, sources, target) -> Cohort:
    per_target = collections.defaultdict(dict)
    n_bad = n_unparsed = n_hits = n_empty = 0
    for src, text in zip(sources, texts):
        try:
            payload = json.loads(text)
        except ValueError as e:
            raise ValueError(f"{src}: not valid JSON ({e})") from None
        if not isinstance(payload, dict):
            raise ValueError(f"{src}: JSON {type(payload).__name__}, not a kmindex result")
        if not payload:
            n_empty += 1
            continue
        try:
            bad, unparsed, hits = merge_kmindex(payload, per_target)
        except ValueError as e:
            raise ValueError(f"{src}: {e}") from None
        n_bad, n_unparsed, n_hits = n_bad + bad, n_unparsed + unparsed, n_hits + hits
    if n_unparsed and not any(per_target.values()):
        raise ValueError(
            f"none of the {n_unparsed} hit value(s) read were numeric. kmindex writes the "
            f"ratio directly with --format json and as {{\"R\": ratio, \"P\": [...]}} with "
            f"--format json_vec; both are read. Check the format of this result.")

    targets = sorted(per_target)
    notes = []
    if n_unparsed:
        notes.append(f"{n_unparsed} hit value(s) were not numeric and were skipped")
    if n_bad:
        notes.append(f"{n_bad} record name(s) were unusable and were skipped")
    if target is not None:
        if target not in per_target:
            raise ValueError(f"no kmindex record named {target!r}; the records are "
                             f"{', '.join(targets) or '(none)'}")
        scores = per_target[target]
    elif len(targets) == 1:
        scores = per_target[targets[0]]
    else:
        scores = {}
        for hits in per_target.values():
            for acc, sc in hits.items():
                if sc > scores.get(acc, 0.0):
                    scores[acc] = sc
        if len(targets) > 1:
            shown = ", ".join(targets[:8]) + (", ..." if len(targets) > 8 else "")
            notes.append(f"the kmindex result holds {len(targets)} records ({shown}); "
                         f"taking the union, with each accession's best score")
    return Cohort(KMINDEX_JSON, list(sources), by_score(scores), scores, KMINDEX_SCORE,
                  targets, n_hits, notes,
                  {"empty_files": n_empty, "non_numeric_score": n_unparsed,
                   "unusable_record_name": n_bad})


# tables ----------------------------------------------------------------------------------

def _find(cols, name, src):
    """Index of column `name`, exact first, then case-insensitive."""
    if name in cols:
        return cols.index(name)
    low = [c.lower() for c in cols]
    if name.lower() in low:
        return low.index(name.lower())
    raise ValueError(f"{src}: no column {name!r}; the columns are {', '.join(cols)}")


def _read_table(kind, header, rows, src, start, column, target) -> Cohort:
    cols = _columns(header)
    lex = kind == LEXICMAP_TABLE
    i_acc = cols.index(LEXICMAP_ACCESSION) if lex else _find(cols, "accession", src)
    i_query = cols.index(LEXICMAP_QUERY) if lex and LEXICMAP_QUERY in cols else None
    if target is not None and i_query is None:
        raise ValueError(f"{src}: --target needs a `{LEXICMAP_QUERY}` column or a kmindex "
                         f"JSON; this table has neither")
    if column is not None:
        i_score = _find(cols, column, src)
    elif lex and LEXICMAP_SCORE in cols:
        i_score = cols.index(LEXICMAP_SCORE)
    else:
        i_score = None
    col_name = None if i_score is None else cols[i_score]
    need = max(x for x in (i_acc, i_score, i_query) if x is not None)

    order, scores, queries = {}, ({} if i_score is not None else None), {}
    n_rows = n_other = 0
    for n, line in enumerate(rows, start + 1):
        if not line.strip() or (line.startswith("#") and "\t" not in line):
            continue
        parts = line.rstrip("\r\n").split("\t", need + 1)
        if len(parts) <= need:
            raise ValueError(f"{src}: line {n} has {len(parts)} column(s), fewer than the "
                             f"header's {len(cols)}")
        if i_query is not None:
            q = parts[i_query]
            queries[q] = queries.get(q, 0) + 1
            if target is not None and q != target:
                n_other += 1
                continue
        n_rows += 1
        acc = parts[i_acc].strip()
        if not acc:
            raise ValueError(f"{src}: line {n} has an empty {cols[i_acc]} value")
        order.setdefault(acc, None)
        if i_score is not None:
            try:
                sc = float(parts[i_score])
            except ValueError:
                raise ValueError(f"{src}: line {n}: {cols[i_score]} is {parts[i_score]!r}, "
                                 f"not a number") from None
            if acc not in scores or sc > scores[acc]:
                scores[acc] = sc

    notes = []
    if target is not None and target not in queries:
        raise ValueError(f"{src}: no rows for query {target!r}; the queries are "
                         f"{', '.join(sorted(queries)) or '(none)'}")
    if target is None and len(queries) > 1:
        shown = ", ".join(sorted(queries)[:8]) + (", ..." if len(queries) > 8 else "")
        notes.append(f"the table holds hits for {len(queries)} queries ({shown}); they are "
                     f"pooled")
    return Cohort(kind, [src], list(order), scores, col_name, sorted(queries), n_rows, notes,
                  {"rows_for_other_queries": n_other})


def _read_list(first, rows, src, start) -> Cohort:
    order = {}
    for n, line in enumerate(itertools.chain([first], rows), start):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if not ACCESSION.match(s):
            raise Unrecognised(f"{src}: line {n} is {s[:60]!r}, which is not one accession, "
                               f"so this is not an accession list. Expected {ACCEPTED}")
        order.setdefault(s, None)
    return Cohort(ACCESSION_LIST, [src], list(order))


# entry -----------------------------------------------------------------------------------

def read(paths, column: str | None = None, target: str | None = None) -> Cohort:
    """Recognise `paths` and read their accessions, with scores where the input has them.

    Several paths, or a directory, are read only as kmindex shard files. `column` names the
    score column of a table (default `qcovGnm` for a LexicMap table, none otherwise);
    `target` keeps one kmindex record or one LexicMap query. `-` is standard input.
    """
    sources = _expand([paths] if isinstance(paths, (str, Path)) else list(paths))
    if not sources:
        raise ValueError("no input given")
    texts = []
    for src in sources:
        with _open(src) as fh:
            n, first = _first_content_line(fh)
            if not first:
                raise (Empty if len(sources) == 1 else ValueError)(f"{src}: the file is empty")
            try:
                kind = sniff(first)
            except Unrecognised as e:
                raise Unrecognised(f"{src}: {e}") from None
            if kind == KMINDEX_JSON:
                texts.append(first + fh.read())
                continue
            if len(sources) > 1:
                raise ValueError(f"{src} is a {LABEL[kind]}; several inputs are only read "
                                 f"together when all are kmindex JSON files")
            if kind == ACCESSION_LIST:
                if column or target:
                    raise ValueError(f"{src} is a bare accession list: it has no "
                                     f"{'score column' if column else 'records'} to select")
                return _read_list(first, fh, src, n)
            return _read_table(kind, first, fh, src, n, column, target)
    if column not in (None, KMINDEX_SCORE):
        raise ValueError(f"a kmindex JSON has one score per hit; --column {column!r} does "
                         f"not apply")
    return _read_kmindex(texts, sources, target)


def filter_lexicmap(path, keep, out, target: str | None = None) -> int:
    """Copy a LexicMap table's header and the rows of the accessions in `keep` to `out`.

    A second pass over the file, so `path` cannot be a pipe. Returns the rows written.
    """
    n = 0
    with open_text(path) as fh:
        _n, header = _first_content_line(fh)
        cols = _columns(header)
        i_acc = cols.index(LEXICMAP_ACCESSION)
        i_query = cols.index(LEXICMAP_QUERY) if LEXICMAP_QUERY in cols else None
        need = max(i_acc, i_query or 0)
        out.write(header if header.endswith("\n") else header + "\n")
        for line in fh:
            if not line.strip():
                continue
            parts = line.split("\t", need + 1)
            if len(parts) <= need:
                continue
            if target is not None and i_query is not None and parts[i_query] != target:
                continue
            if parts[i_acc].strip() in keep:
                out.write(line if line.endswith("\n") else line + "\n")
                n += 1
    return n
