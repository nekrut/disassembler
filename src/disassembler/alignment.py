"""The alignment `tile` and `walk` write, and `merge` and `sieve` read.

Two forms on one grid, the reference row first in both. Collapsed, the default output:

    >REFERENCE_<id> len=<n> count=<total> type=reference
    >haplotype_00001 count=3 freq=0.37500 tag=WT
    >haplotype_00002 count=2 freq=0.25000 tag=variant_rank_2 indels=685_686insT

and before collapsing, one row per clean accession:

    >REFERENCE_<id> len=<n> type=reference
    >SRR1 cov=0.9996 pid=97.52 status=CLEAN_FULL_LENGTH[ anchor=<id>][ indels=31del,5_6insA(edge)]

A haplotype is a row plus its trusted indels, the ones not marked `(edge)`: an insertion has
no column, so the row alone cannot tell two accessions apart that differ only by one. The
walker writes the same bytes from `walker/src/io/msa.rs`.

`sieve` passes the reference row through, and when it drops rows it says so there
(`sieved=<rows kept>/<rows read>`, before `type=reference`): the uncollapsed form carries no
count that would show the loss, and `merge` must not count what is left as a cohort.
"""

from __future__ import annotations

import math
import os
import re
from pathlib import Path
from typing import NamedTuple

FULL_LENGTH = "CLEAN_FULL_LENGTH"
PARTIAL = "CLEAN_PARTIAL"


def shannon_bits(counts) -> float:
    """Shannon entropy in bits over a list of counts."""
    total = sum(counts)
    if total <= 0:
        return 0.0
    h = 0.0
    for c in counts:
        if c > 0:
            pr = c / total
            h -= pr * math.log2(pr)
    return h


def reference_row(ref_name: str, ref_len: int, ref_seq: str, count: int = None) -> str:
    """The first record of every alignment this suite writes. `sieve` recognises it by
    `type=reference`. The collapsed form carries the number of rows behind it."""
    n = "" if count is None else f" count={count}"
    return f">REFERENCE_{ref_name} len={ref_len}{n} type=reference\n{ref_seq}\n"


def haplotype_id(rank: int) -> str:
    return f"haplotype_{rank:05d}"


def write_collapsed(f, ref_name: str, ref_len: int, ref_seq: str, ranked, total: int) -> None:
    """The collapsed form. `ranked` is `[((row, trusted indel notations), count)]`, most
    common first."""
    f.write(reference_row(ref_name, ref_len, ref_seq, total))
    for rank, ((seq, indels), count) in enumerate(ranked, 1):
        freq = count / total if total > 0 else 0
        tag = "WT" if seq == ref_seq and not indels else f"variant_rank_{rank}"
        # An insertion has no column, so the row alone cannot show it; the header does.
        indel_tag = f" indels={','.join(indels)}" if indels else ""
        f.write(f">{haplotype_id(rank)} count={count} freq={freq:.5f} tag={tag}{indel_tag}\n"
                f"{seq}\n")


def rewrite_ids(part, final_id: dict) -> None:
    """Replace the token in a table's last column with the id it maps to, or with nothing.

    A haplotype's id is its rank, known only once every row is read, so a table written as
    the rows stream carries a provisional token there until this pass.
    """
    part = Path(part)
    tmp = part.with_name(part.name + ".ids")
    try:
        with open(part, encoding="utf-8") as src, open(tmp, "w", encoding="utf-8") as dst:
            dst.write(next(src))
            for line in src:
                head, _tab, token = line.rstrip("\n").rpartition("\t")
                dst.write(f"{head}\t{final_id.get(token, '')}\n")
        os.replace(tmp, part)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


# Loose on purpose: `sieve` passes through any leading record that says it is the reference.
_REFERENCE_ROW = re.compile(r">REFERENCE_\S+\s(.*\s)?type=reference(\s|$)")
_WILDTYPE_ROW = re.compile(r">haplotype_\d+\s(.*\s)?tag=WT(\s|$)")


def is_reference_row(header: str) -> bool:
    return bool(_REFERENCE_ROW.match(header))


def is_wildtype_row(header: str) -> bool:
    """The haplotype identical to the reference."""
    return bool(_WILDTYPE_ROW.match(header))


# Exact, and anchored at both ends: an id may hold spaces, `/` or `|`, and the fields after
# it may not. These read what the writers above and the walker's write, and nothing else.
_REFERENCE = re.compile(r"REFERENCE_(.+) len=(\d+)(?: count=(\d+))?(?: sieved=(\d+)/(\d+))? "
                        r"type=reference")
_ACCESSION = re.compile(r"(.+) cov=\S+ pid=\S+ status=(\S+)(?: anchor=\S+)?(?: indels=(\S+))?")
_HAPLOTYPE = re.compile(r"haplotype_\d+ count=(\d+) freq=\S+ tag=\S+(?: indels=(\S+))?")


class Reference(NamedTuple):
    id: str
    length: int
    count: int | None            # None in the per-accession form
    sieved: tuple | None = None  # (rows kept, rows read), once a sieve has dropped rows


def parse_reference(header: str) -> Reference | None:
    """A reference row's header (without `>`), or None when it is not one."""
    m = _REFERENCE.fullmatch(header)
    if not m:
        return None
    return Reference(m.group(1), int(m.group(2)), None if m.group(3) is None else int(m.group(3)),
                     None if m.group(4) is None else (int(m.group(4)), int(m.group(5))))


def sieved_header(line: str, kept: int, read: int) -> str:
    """A reference row's header line after a sieve kept `kept` of the `read` rows behind it.

    Left as it was when it is not one of this suite's, or when nothing was dropped: that
    alignment is still what its writer wrote. A second pass counts from the rows the first
    one read.
    """
    ref = parse_reference(line.rstrip("\r\n")[1:])
    if ref is None:
        return line
    if ref.sieved is not None:
        read = ref.sieved[1]
    elif kept >= read:
        return line
    count = "" if ref.count is None else f" count={ref.count}"
    return f">REFERENCE_{ref.id} len={ref.length}{count} sieved={kept}/{read} type=reference\n"


def parse_accession(header: str):
    """`(accession, status, trusted indel notations)` of a per-accession row, or None."""
    m = _ACCESSION.fullmatch(header)
    if not m:
        return None
    indels = m.group(3).split(",") if m.group(3) else []
    return m.group(1), m.group(2), tuple(t for t in indels if not t.endswith("(edge)"))


def parse_haplotype(header: str):
    """`(count, trusted indel notations)` of a collapsed row, or None."""
    m = _HAPLOTYPE.fullmatch(header)
    if not m:
        return None
    return int(m.group(1)), tuple(m.group(2).split(",")) if m.group(2) else ()


def records(fh):
    """`(header without '>', sequence)` of each FASTA record. Sequence lines are joined and
    never re-cased; text before the first header is a `ValueError`."""
    header, seq = None, []
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(seq)
            header, seq = line[1:], []
        elif header is not None:
            seq.append(line.strip())
        elif line.strip():
            raise ValueError("text before the first '>' header; not a FASTA")
    if header is not None:
        yield header, "".join(seq)


__all__ = [
    "FULL_LENGTH", "PARTIAL", "Reference", "haplotype_id", "is_reference_row",
    "is_wildtype_row", "parse_accession", "parse_haplotype", "parse_reference", "records",
    "reference_row", "rewrite_ids", "shannon_bits", "sieved_header", "write_collapsed",
]
