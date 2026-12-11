"""Tighten loose ``extract`` bounds with MUMs found locally around the query edges.

Global multi-MUMs must be unique across whole genomes, so duplicated sequence, or
sequence missing from one genome, can leave a query far from its nearest anchors. Here
mumemto is rerun on just the gap(s) between neighbouring MUMs that hold a query edge,
where matches only have to be unique within the gap, optionally leaving out genomes whose
gap is unusually short.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import os
import subprocess
import sys

import numpy as np
import pysam

from shredtools.enhance import (
    _pair_gap_coords,
    compute_outlier_mask,
    enhance_gap,
    gap_contig_intervals,
)
from shredtools.extract_fastas import region_to_interval
from shredtools.extract_from_mums import anchored_interval, concat_mums, find_anchors

# A genome is a candidate for omission if its gap is below median - OUTLIER_FACTOR * MAD.
OUTLIER_FACTOR = 5


class RefineError(Exception):
    """Sequences needed for refinement could not be read."""


@dataclass
class Layout:
    """Per-genome metadata from the .lengths file."""

    paths: list
    contig_names: list
    seq_lengths_multi: list

    def __post_init__(self):
        self.total_lens = [int(sum(x)) for x in self.seq_lengths_multi]

    def name(self, i):
        return f"{i} ({os.path.basename(self.paths[i])})"


@dataclass
class Result:
    """Outcome of :func:`refine`. ``intervals`` is None if the original bounds stand."""

    margins: tuple
    reason: str
    intervals: list | None = None
    omitted: list = field(default_factory=list)
    # genomes where the strand or order of the two anchors shows a rearrangement between them
    breakpoints: list = field(default_factory=list)


def _log(msg):
    print(f"enhance: {msg}", file=sys.stderr)


def _some(items, limit=5):
    items = list(items)
    more = f" and {len(items) - limit} more" if len(items) > limit else ""
    return ", ".join(items[:limit]) + more


####### Reading sequences #######


def fetch_fasta(layout, intervals):
    """Sequences for {genome: (contig, start, end)} from the FASTA paths in the .lengths file."""
    missing = [layout.paths[i] for i in intervals if not os.path.isfile(layout.paths[i])]
    if missing:
        raise RefineError(
            f"{len(missing)} FASTA file(s) listed in the lengths file not found: {_some(missing, 3)}. "
            "Give a lengths file with valid paths (-l) or an AGC archive (--agc)."
        )
    seqs = {}
    for i, (contig, start, end) in intervals.items():
        try:
            with pysam.FastaFile(layout.paths[i]) as fasta:
                seqs[i] = fasta.fetch(contig, start, end)
        except (OSError, ValueError, KeyError) as e:
            raise RefineError(f"cannot read {contig}:{start}-{end} from {layout.paths[i]}: {e}") from e
    return seqs


def fetch_agc(archive, agc_bin="agc"):
    """Return a fetcher like :func:`fetch_fasta` that reads all intervals with one ``agc getctg``."""

    def fetch(layout, intervals):
        regions = [region_to_interval(*iv) for iv in intervals.values()]
        try:
            proc = subprocess.run(
                [agc_bin, "getctg", archive, *regions], check=True, capture_output=True, text=True
            )
        except FileNotFoundError as e:
            raise RefineError(f"agc executable not found: {agc_bin}") from e
        except subprocess.CalledProcessError as e:
            raise RefineError(f"agc getctg failed on {archive}: {(e.stderr or e.stdout).strip()}") from e
        records = [r.partition("\n") for r in proc.stdout.split(">")[1:]]
        seqs = [body.replace("\n", "") for _, _, body in records]
        ok = len(records) == len(intervals) and all(
            head.startswith(contig) and len(seq) == end - start
            for (head, _, _), seq, (contig, start, end) in zip(records, seqs, intervals.values())
        )
        if not ok:
            # A missing contig makes agc write nothing, but it still exits 0.
            raise RefineError(
                f"could not read all {len(intervals)} regions from {archive}"
                + (f" ({_some(proc.stderr.strip().splitlines())})" if proc.stderr.strip() else "")
                + ". Contig names must match the lengths file and be unique across genomes; "
                "use -x to search only genomes that are in the archive."
            )
        return dict(zip(intervals, seqs))

    return fetch


####### Refinement #######


def edge_gaps(mums, coords, seq_idx):
    """
    Pairs of adjacent rows whose gap contains a query edge that no MUM covers.

    ``mums`` must be sorted on ``seq_idx`` and hold the MUMs nearest each edge on both sides.
    """
    (left, _), (right, _), margins = find_anchors(mums, coords, seq_idx)
    gaps = []
    if margins[0] > 0:
        gaps.append((left, left + 1))
    if margins[1] > 0 and (right - 1, right) not in gaps:
        gaps.append((right - 1, right))
    return gaps


def refine(
    mums,
    coords,
    seq_idx,
    sequences,
    layout,
    fetch,
    rounds=1,
    max_omit=0,
    min_match_len=20,
    max_bases=1_000_000_000,
):
    """
    Look for local MUMs that bring the margins of query ``coords`` closer to 0/0.

    mums: complete global MUMs around the query, sorted on ``seq_idx`` (see
        ``extract_from_mums.load_inner_mums``).
    fetch: callable (layout, {genome: (contig, start, end)}) -> {genome: sequence}.
    max_omit: how many outlier genomes may be left out; 0 turns outlier detection off.
    """
    num_seqs = len(layout.paths)
    keep = np.zeros(num_seqs, dtype=bool)
    keep[sorted({seq_idx, *sequences})] = True
    wanted = keep.copy()
    margins = find_anchors(mums, coords, seq_idx)[2]
    start_margins = margins
    reason = f"reached the limit of {rounds} round(s)"

    for n in range(1, rounds + 1):
        if margins == (0, 0):
            break
        table, keep_now = mums, keep
        for gap in edge_gaps(mums, coords, seq_idx):
            budget = max_omit - int((wanted & ~keep_now).sum())
            local, keep_now, failure = _search_gap(
                mums, gap, coords, seq_idx, layout, fetch, keep_now, budget, min_match_len, max_bases
            )
            if local is None:
                _log(f"round {n}: {failure}")
            else:
                table = concat_mums([table, local])
                table.sort(seq_idx)
        new_margins = find_anchors(table, coords, seq_idx)[2]
        _log(f"round {n}: margins {margins[0]}/{margins[1]} -> {new_margins[0]}/{new_margins[1]}")
        if sum(new_margins) >= sum(margins):
            reason = "bounds stopped improving"
            break
        mums, keep, margins = table, keep_now, new_margins
        reason = f"reached the limit of {rounds} round(s)"

    if margins == (0, 0):
        reason = "bounds are exact"
    if margins == start_margins:
        return Result(margins, reason)
    left, right, _ = find_anchors(mums, coords, seq_idx)
    intervals = [anchored_interval(mums, left, right, i, seq_idx) if keep[i] else None for i in sequences]
    return Result(
        margins,
        reason,
        intervals,
        omitted=np.flatnonzero(wanted & ~keep).tolist(),
        breakpoints=[int(i) for i in np.flatnonzero(keep) if _rearranged(mums, left[0], right[0], i, seq_idx)],
    )


def _rearranged(mums, left, right, i, seq_idx):
    """Whether genome ``i`` has the two anchor rows on different strands, or in the wrong order for their strand."""
    forward = [bool(mums.strands[row, i]) == bool(mums.strands[row, seq_idx]) for row in (left, right)]
    in_order = left == right or mums.starts[left, i] < mums.starts[right, i]
    return forward[0] != forward[1] or (left != right and forward[0] != in_order)


def _search_gap(mums, gap, coords, seq_idx, layout, fetch, keep, budget, min_match_len, max_bases):
    """
    Find local MUMs in one gap of ``mums``, leaving out at most ``budget`` more genomes.

    Returns (local MUMs or None, genomes still kept, why not if None). Genomes are only
    given up if that brings a MUM closer to the query edge(s) in this gap, and as few as
    possible.
    """
    gap_coords, gap_lengths = _pair_gap_coords(mums, *gap)
    intervals = gap_contig_intervals(
        gap_coords, keep, layout.contig_names, layout.seq_lengths_multi, layout.total_lens
    )
    if intervals[seq_idx] is None:
        return None, keep, "the query genome's own flanking MUMs are on different contigs"

    # Genomes with nothing to search: flanks adjacent, overlapping or on different contigs.
    unusable = [i for i in np.flatnonzero(keep) if intervals[i] is None]
    if len(unusable) > budget:
        names = _some(layout.name(i) for i in unusable)
        advice = "allow more with" if budget else "consider"
        return None, keep, (
            f"no usable sequence between the flanking MUMs in {len(unusable)} genome(s): {names}; "
            f"{advice} --omit-outliers"
        )
    budget -= len(unusable)
    kept = np.flatnonzero([iv is not None for iv in intervals])
    if len(kept) < 2:
        return None, keep, "fewer than two genomes left to compare"
    bases = int(sum(intervals[i][2] - intervals[i][1] for i in kept))
    if bases > max_bases:
        return None, keep, f"this gap needs {bases:,} bp of sequence, above --max-bases {max_bases:,}"

    candidates = []
    if budget > 0:
        short = kept[compute_outlier_mask(gap_lengths[kept][None, :], OUTLIER_FACTOR)[0]]
        if seq_idx in short:
            _log(f"the query genome {layout.name(seq_idx)} is itself unusually short here, but is never omitted")
        short = short[np.argsort(gap_lengths[short], kind="stable")]
        candidates = [i for i in short if i != seq_idx][: min(budget, len(kept) - 2)]

    # Only edges inside this gap can be tightened by searching it.
    lo, hi = int(gap_coords[seq_idx, 0]), int(gap_coords[seq_idx, 1])
    edges = [k for k in (0, 1) if lo <= coords[k] < hi]

    def margin(table):
        margins = find_anchors(table, coords, seq_idx)[2]
        return sum(margins[k] for k in edges)

    seqs = fetch(layout, {int(i): intervals[i] for i in kept})
    payloads = [(int(gap_coords[i, 0]), seqs[i]) if i in seqs else None for i in range(len(intervals))]

    best, best_margin, best_dropped = None, margin(mums), 0
    any_found = False
    for dropped in range(len(candidates) + 1):
        if dropped:
            payloads[candidates[dropped - 1]] = None
        local = enhance_gap(payloads, min_match_len)
        if local is None or len(local) == 0:
            continue
        any_found = True
        merged = concat_mums([mums, local])
        merged.sort(seq_idx)
        new_margin = margin(merged)
        if new_margin < best_margin:
            best, best_margin, best_dropped = local, new_margin, dropped
        if new_margin == 0:
            break
    if best is None:
        return None, keep, "new MUMs are no closer to the query" if any_found else "no new MUMs found"
    keep = keep.copy()
    keep[unusable + candidates[:best_dropped]] = False
    return best, keep, ""
