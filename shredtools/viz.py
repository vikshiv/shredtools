#!/usr/bin/env python3
"""Multipurpose synteny visualization for shredtools.

Modes (``shredtools viz <mode>``):
  enhanced         Plot enhanced / partial-aware MUMs (strict blue + purple partials).
  extract-remake   Remake an extract-style window plot from MUMs + extract BED.
  shred-remake     Remake a shred-boundary overlay plot from MUMs + shred BED(s).

Uses mumemto>=1.5.0 library helpers (``build_synteny_polygons``, ``draw_synteny``,
``add_interval_overlays``) instead of duplicating ``archive/viz_enhanced_mums.py``.
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
from typing import Optional, Sequence

import numpy as np

from shredtools import utils as sutils

# Matplotlib is optional at import time for non-plot CLI paths; required to run viz.
try:
    from matplotlib import pyplot as plt
except ImportError as _mpl_err:  # pragma: no cover - exercised when matplotlib missing
    plt = None  # type: ignore[assignment]
    _MATPLOTLIB_IMPORT_ERROR = _mpl_err
else:
    _MATPLOTLIB_IMPORT_ERROR = None


def _require_matplotlib() -> None:
    if plt is None:
        raise SystemExit(
            "matplotlib is required for `shredtools viz`. "
            "Install with: pip install 'shredtools[plot]' "
            f"(import error: {_MATPLOTLIB_IMPORT_ERROR})"
        )


def _require_mumemto_viz():
    try:
        from mumemto.viz_mums import (
            DEFAULT_INV_COLOR,
            DEFAULT_MUM_COLOR,
            DEFAULT_PARTIAL_COLOR,
            add_interval_overlays,
            build_synteny_polygons,
            default_max_break,
            draw_synteny,
        )
        from mumemto.utils import (
            MUMdata,
            get_contig_names,
            get_seq_paths,
            get_sequence_lengths,
        )
    except ImportError as exc:
        raise SystemExit(
            "mumemto>=1.5.0 is required for `shredtools viz` "
            f"(import error: {exc})"
        ) from exc
    return {
        "MUMdata": MUMdata,
        "get_contig_names": get_contig_names,
        "get_seq_paths": get_seq_paths,
        "get_sequence_lengths": get_sequence_lengths,
        "build_synteny_polygons": build_synteny_polygons,
        "draw_synteny": draw_synteny,
        "add_interval_overlays": add_interval_overlays,
        "default_max_break": default_max_break,
        "DEFAULT_MUM_COLOR": DEFAULT_MUM_COLOR,
        "DEFAULT_PARTIAL_COLOR": DEFAULT_PARTIAL_COLOR,
        "DEFAULT_INV_COLOR": DEFAULT_INV_COLOR,
    }


# ---------------------------------------------------------------------------
# Shared helpers (usable by extract/shred --plot once refactored)
# ---------------------------------------------------------------------------


def resolve_mum_and_lengths(
    mumfile: Optional[str],
    prefix: Optional[str],
    lens: Optional[str],
) -> tuple[str, str, str]:
    """Return ``(mumfile, lengths, prefix)`` with defaults filled in."""
    if mumfile:
        base, ext = os.path.splitext(mumfile)
        resolved_prefix = base if ext in (".mums", ".bumbl") else mumfile
    elif prefix:
        resolved_prefix = prefix
        if resolved_prefix.endswith(".mums") or resolved_prefix.endswith(".bumbl"):
            resolved_prefix = os.path.splitext(resolved_prefix)[0]
        if os.path.exists(resolved_prefix + ".mums"):
            mumfile = resolved_prefix + ".mums"
        elif os.path.exists(resolved_prefix + ".bumbl"):
            mumfile = resolved_prefix + ".bumbl"
        else:
            raise SystemExit(
                f"No *.mums or *.bumbl file found for prefix {resolved_prefix}"
            )
    else:
        raise SystemExit("Either --mums/-m or --input-prefix/-i is required")

    if lens is None:
        lens = resolved_prefix + ".lengths"
    if not os.path.exists(lens):
        raise SystemExit(f"Lengths file not found: {lens}")
    if not os.path.exists(mumfile):
        raise SystemExit(f"MUM file not found: {mumfile}")
    return mumfile, lens, resolved_prefix


def make_synteny_figure(
    polygons,
    colors,
    genome_lengths,
    centering=None,
    *,
    size=(10.0, 5.0),
    genomes=None,
    alpha=0.8,
    linewidth=0,
    mode="normal",
    multilengths=None,
    spacer_bp=0,
    region=None,
    invert_yaxis=True,
    plot_xmax=None,
):
    """Create a figure/axes and draw synteny via mumemto ``draw_synteny``."""
    _require_matplotlib()
    api = _require_mumemto_viz()
    fig, ax = plt.subplots()
    if size:
        fig.set_size_inches(*size)
    api["draw_synteny"](
        ax,
        polygons,
        colors,
        genome_lengths,
        centering,
        alpha=alpha,
        linewidth=linewidth,
        genomes=genomes,
        mode=mode,
        multilengths=multilengths,
        spacer_bp=spacer_bp,
        region=region,
        invert_yaxis=invert_yaxis,
        plot_xmax=plot_xmax,
    )
    fig.set_tight_layout(True)
    return fig, ax


def save_figure(fig, filename: str, *, dpi: int = 300) -> str:
    """Save figure; append ``.pdf`` when no image extension is present."""
    _require_matplotlib()
    root, ext = os.path.splitext(filename)
    if ext.lower() not in (".png", ".pdf", ".svg"):
        filename = filename + ".pdf"
    out_dir = os.path.dirname(filename)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(filename, dpi=dpi, bbox_inches="tight", pad_inches=0.25)
    return filename


def load_labels(path: Optional[str], n_seqs: int) -> Optional[list[str]]:
    if not path:
        return None
    labels = open(path).read().splitlines()
    if len(labels) != n_seqs:
        raise SystemExit(
            f"labels file has {len(labels)} lines but MUM file has {n_seqs} sequences"
        )
    return labels


def parse_bed_intervals(bed_path: str) -> list[tuple[str, int, int, str]]:
    """Parse BED4 ``chrom start end path`` (end may be inclusive or exclusive)."""
    rows = []
    with open(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                raise SystemExit(f"Malformed BED line in {bed_path}: {line}")
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            path = parts[3] if len(parts) > 3 else ""
            rows.append((chrom, start, end, path))
    if not rows:
        raise SystemExit(f"No intervals found in BED: {bed_path}")
    return rows


def bed_to_global_intervals(
    bed_rows: Sequence[tuple[str, int, int, str]],
    contig_names: Sequence[Sequence[str]],
    seq_lengths_multi: Sequence[Sequence[int]],
    seq_paths: Sequence[str],
    *,
    half_open: bool = False,
    required_seqs: Optional[Sequence[int]] = None,
) -> list[tuple[int, int]]:
    """Map BED rows to global half-open [start, end) per genome index.

    Matching prefers the FASTA path in column 4; falls back to row order.
    Returns a list aligned to ``seq_paths`` (``None`` slots omitted only when
    ``required_seqs`` is set — then only those indices must be present).
    """
    path_to_idx = {p: i for i, p in enumerate(seq_paths)}
    basename_to_idx = {os.path.basename(p): i for i, p in enumerate(seq_paths)}
    n = len(seq_paths)
    intervals: list[Optional[tuple[int, int]]] = [None] * n

    for row_i, (chrom, start, end, path) in enumerate(bed_rows):
        if path in path_to_idx:
            g = path_to_idx[path]
        elif path and os.path.basename(path) in basename_to_idx:
            g = basename_to_idx[os.path.basename(path)]
        elif row_i < n:
            g = row_i
        else:
            raise SystemExit(
                f"Could not match BED path {path!r} to a lengths-file sequence"
            )
        end_excl = end if half_open else end + 1
        region = f"{chrom}:{start}-{end_excl}"
        g0, g1_incl = sutils.convert_local_to_global_coords(
            region, list(contig_names[g]), list(seq_lengths_multi[g])
        )
        intervals[g] = (g0, g1_incl + 1)

    need = list(required_seqs) if required_seqs is not None else list(range(n))
    missing = [i for i in need if intervals[i] is None]
    if missing:
        raise SystemExit(
            f"BED is missing intervals for sequence indices: {missing}"
        )
    return intervals  # type: ignore[return-value]


def subset_mums_to_window(mums, sequences: Sequence[int], windows: Sequence[tuple[int, int]]):
    """Keep MUM rows that intersect any selected genome's window; shift to window-local."""
    api = _require_mumemto_viz()
    MUMdata = api["MUMdata"]
    starts = mums.starts[:, list(sequences)].astype(np.int64, copy=True)
    lengths = mums.lengths.copy()
    strands = mums.strands[:, list(sequences)].copy()
    offs = np.array([w[0] for w in windows], dtype=np.int64)
    ends = np.array([w[1] for w in windows], dtype=np.int64)

    present = starts >= 0
    in_window = np.zeros(len(lengths), dtype=bool)
    for g in range(len(sequences)):
        s = starts[:, g]
        e = s + lengths
        hit = present[:, g] & (e > offs[g]) & (s < ends[g])
        in_window |= hit

    if not np.any(in_window):
        raise SystemExit("No MUMs overlap the extract BED windows")

    starts = starts[in_window]
    lengths = lengths[in_window]
    strands = strands[in_window]
    for g in range(len(sequences)):
        mask = starts[:, g] >= 0
        starts[mask, g] -= offs[g]
    return MUMdata.from_arrays(lengths, starts, strands)


def shred_cuts_from_beds(
    bed_paths: Sequence[str],
    contig_names,
    seq_lengths_multi,
    seq_paths,
    *,
    half_open: bool = True,
) -> np.ndarray:
    """Build ``(n_genomes, n_cuts)`` global cut starts from shred BED files.

    Accepts either one BED per shred (``shred{j}.bed``, one row per genome) or
    one BED per sequence (``sequence{i}.bed``, consecutive shred intervals).
    """
    api = _require_mumemto_viz()
    n_seqs = len(seq_paths)
    # Heuristic: per-sequence beds if every basename starts with "sequence"
    basenames = [os.path.basename(p) for p in bed_paths]
    per_sequence = all(b.startswith("sequence") for b in basenames)

    if per_sequence:
        # Each file: successive intervals for one genome; cuts = all unique boundaries
        cuts_per_genome: list[list[int]] = [[] for _ in range(n_seqs)]
        for bed in bed_paths:
            rows = parse_bed_intervals(bed)
            # infer genome from first path
            sample = rows[0]
            path = sample[3]
            if path in {p: i for i, p in enumerate(seq_paths)}:
                g = seq_paths.index(path) if path in seq_paths else None
            else:
                g = None
            if g is None:
                # try basename / filename sequenceN.bed
                base = os.path.basename(bed)
                if base.startswith("sequence") and base[8:].split(".")[0].isdigit():
                    g = int(base[8:].split(".")[0])
                else:
                    raise SystemExit(f"Cannot map {bed} to a sequence index")
            bounds: list[int] = []
            for chrom, start, end, _path in rows:
                end_excl = end if half_open else end + 1
                region = f"{chrom}:{start}-{end_excl}"
                g0, g1_incl = sutils.convert_local_to_global_coords(
                    region, list(contig_names[g]), list(seq_lengths_multi[g])
                )
                if not bounds or bounds[-1] != g0:
                    bounds.append(g0)
                bounds.append(g1_incl + 1)
            cuts_per_genome[g] = bounds
        if any(not c for c in cuts_per_genome):
            raise SystemExit("Missing sequence BED coverage for some genomes")
        n_cuts = len(cuts_per_genome[0])
        if any(len(c) != n_cuts for c in cuts_per_genome):
            raise SystemExit("Per-sequence shred BEDs have inconsistent cut counts")
        return np.array(cuts_per_genome, dtype=np.int64)

    # One BED per shred: each file has one interval per genome; cuts = left edges
    # plus a final right edge from the last shred.
    path_to_idx = {p: i for i, p in enumerate(seq_paths)}
    basename_to_idx = {os.path.basename(p): i for i, p in enumerate(seq_paths)}
    lefts: list[np.ndarray] = []
    rights: list[np.ndarray] = []
    for bed in bed_paths:
        rows = parse_bed_intervals(bed)
        left = np.full(n_seqs, -1, dtype=np.int64)
        right = np.full(n_seqs, -1, dtype=np.int64)
        for chrom, start, end, path in rows:
            if path in path_to_idx:
                g = path_to_idx[path]
            elif path and os.path.basename(path) in basename_to_idx:
                g = basename_to_idx[os.path.basename(path)]
            else:
                raise SystemExit(f"Could not match BED path {path!r} in {bed}")
            end_excl = end if half_open else end + 1
            region = f"{chrom}:{start}-{end_excl}"
            g0, g1_incl = sutils.convert_local_to_global_coords(
                region, list(contig_names[g]), list(seq_lengths_multi[g])
            )
            left[g] = g0
            right[g] = g1_incl + 1
        if np.any(left < 0) or np.any(right < 0):
            raise SystemExit(f"Incomplete genome coverage in {bed}")
        lefts.append(left)
        rights.append(right)

    # cuts = left edges of each shred + final right edge
    cuts = np.column_stack(lefts + [rights[-1]])
    return cuts


# ---------------------------------------------------------------------------
# Mode implementations
# ---------------------------------------------------------------------------


def run_enhanced(args) -> str:
    _require_matplotlib()
    api = _require_mumemto_viz()
    mumfile, lens, prefix = resolve_mum_and_lengths(args.mumfile, args.prefix, args.lens)
    seq_lengths = api["get_sequence_lengths"](lens)
    mums = api["MUMdata"](
        mumfile,
        lenfilter=args.lenfilter,
        subsample=args.subsample,
        verbose=args.verbose,
    )
    if args.verbose:
        print(f"Loaded {mums.num_mums} MUMs from {mumfile}", file=sys.stderr)

    centering = [0] * len(seq_lengths)
    if args.center:
        max_length = max(seq_lengths) if seq_lengths else 0
        centering = [(max_length - g) / 2 for g in seq_lengths]

    max_break = args.max_break
    if max_break is None and not args.no_coll_block:
        max_break = api["default_max_break"](seq_lengths, args.dpi, args.size[0])

    polygons, colors = api["build_synteny_polygons"](
        mums,
        centering,
        collinear=not args.no_coll_block,
        max_break=max_break,
        keep_partials=args.partials,
        mum_color=args.mum_color,
        partial_color=args.partial_color,
        inv_color=args.inv_color,
        verbose=args.verbose,
    )
    if not polygons:
        raise SystemExit("No polygons to plot (empty after filtering)")

    genomes = load_labels(args.labels, mums.num_seqs)
    alpha = args.alpha
    if alpha is None:
        alpha = 0.05 if args.no_coll_block else 0.8
    linewidth = args.linewidth
    if linewidth is None:
        linewidth = 0.05 if args.no_coll_block else 0

    fig, ax = make_synteny_figure(
        polygons,
        colors,
        seq_lengths,
        centering,
        size=tuple(args.size),
        genomes=genomes,
        alpha=alpha,
        linewidth=linewidth,
        region=tuple(args.region) if args.region is not None else None,
        invert_yaxis=not args.no_invert_yaxis,
    )
    out = args.filename or prefix
    path = save_figure(fig, out, dpi=args.dpi)
    plt.close(fig)
    if args.verbose:
        print(f"Wrote {path}", file=sys.stderr)
    return path


def run_extract_remake(args) -> str:
    _require_matplotlib()
    api = _require_mumemto_viz()
    mumfile, lens, prefix = resolve_mum_and_lengths(args.mumfile, args.prefix, args.lens)
    seq_lengths_multi = api["get_sequence_lengths"](lens, multilengths=True)
    seq_lengths = [sum(x) for x in seq_lengths_multi]
    contig_names = api["get_contig_names"](lens)
    seq_paths = api["get_seq_paths"](lens)
    n_seqs = len(seq_lengths)

    sequences = args.sequences if args.sequences is not None else list(range(n_seqs))
    if any(s >= n_seqs for s in sequences):
        raise SystemExit(f"Invalid --sequences (N={n_seqs})")

    bed_rows = parse_bed_intervals(args.bed)
    # extract BED uses inclusive end (see extract_from_mums.extract_bed)
    windows_all = bed_to_global_intervals(
        bed_rows,
        contig_names,
        seq_lengths_multi,
        seq_paths,
        half_open=False,
        required_seqs=sequences,
    )
    windows = [windows_all[i] for i in sequences]  # type: ignore[index]
    window_lens = [w[1] - w[0] for w in windows]
    plot_lengths = [max(window_lens)] * len(sequences)

    mums = api["MUMdata"](mumfile, verbose=args.verbose)
    plot_mums = subset_mums_to_window(mums, sequences, windows)

    centering = [0] * len(sequences)
    max_break = args.max_break if args.max_break is not None else 0
    polygons, colors = api["build_synteny_polygons"](
        plot_mums,
        centering,
        collinear=args.collinear,
        max_break=max_break if args.collinear else None,
        keep_partials=args.partials,
        mum_color=args.mum_color,
        partial_color=args.partial_color,
        inv_color=args.inv_color,
        verbose=args.verbose,
    )

    fig, ax = make_synteny_figure(
        polygons,
        colors,
        plot_lengths,
        centering,
        size=tuple(args.size),
        genomes=load_labels(args.labels, len(sequences)),
        alpha=args.alpha if args.alpha is not None else 0.8,
        linewidth=args.linewidth if args.linewidth is not None else 0,
        region=(0, max(window_lens)),
        invert_yaxis=True,
    )

    # Window edge overlays for every genome (black dotted)
    edge_intervals = []
    for g, (w0, w1) in enumerate(windows):
        edge_intervals.append((g, 0, w1 - w0))
    api["add_interval_overlays"](
        ax,
        edge_intervals,
        color="black",
        linestyle=":",
        linewidth=1.0,
        scope="per_genome",
    )

    # Request bounds on the query genome (red dashed), if provided
    if args.range is not None:
        if args.seq_idx is None:
            raise SystemExit("--seq-idx/-s is required with --range/-r")
        if args.seq_idx not in sequences:
            raise SystemExit("--seq-idx must be included in --sequences")
        local_g = sequences.index(args.seq_idx)
        q0, q1_incl = sutils.convert_local_to_global_coords(
            args.range,
            list(contig_names[args.seq_idx]),
            list(seq_lengths_multi[args.seq_idx]),
        )
        # display coords relative to that genome's window
        d0 = q0 - windows[local_g][0]
        d1 = (q1_incl + 1) - windows[local_g][0]
        api["add_interval_overlays"](
            ax,
            [(local_g, d0, d1)],
            color="red",
            linestyle="--",
            linewidth=1.0,
            scope="per_genome",
        )

    out = args.filename or (prefix + "_extract_synteny")
    path = save_figure(fig, out, dpi=args.dpi)
    plt.close(fig)
    if args.verbose:
        print(f"Wrote {path}", file=sys.stderr)
    return path


def run_shred_remake(args) -> str:
    _require_matplotlib()
    api = _require_mumemto_viz()
    mumfile, lens, prefix = resolve_mum_and_lengths(args.mumfile, args.prefix, args.lens)
    seq_lengths_multi = api["get_sequence_lengths"](lens, multilengths=True)
    seq_lengths = [sum(x) for x in seq_lengths_multi]
    contig_names = api["get_contig_names"](lens)
    seq_paths = api["get_seq_paths"](lens)

    bed_paths = list(args.beds) if args.beds else []
    if args.bed_dir:
        found = sorted(glob.glob(os.path.join(args.bed_dir, "shred*.bed")))
        if not found:
            found = sorted(glob.glob(os.path.join(args.bed_dir, "sequence*.bed")))
        bed_paths.extend(found)
    if not bed_paths:
        raise SystemExit("Provide --beds and/or --bed-dir with shred*.bed / sequence*.bed")

    cuts = shred_cuts_from_beds(
        bed_paths,
        contig_names,
        seq_lengths_multi,
        seq_paths,
        half_open=True,
    )

    mums = api["MUMdata"](mumfile, verbose=args.verbose)
    centering = [0] * len(seq_lengths)
    max_break = args.max_break
    if max_break is None:
        max_break = api["default_max_break"](seq_lengths, args.dpi, args.size[0])

    polygons, colors = api["build_synteny_polygons"](
        mums,
        centering,
        collinear=not args.no_coll_block,
        max_break=max_break,
        keep_partials=args.partials,
        mum_color=args.mum_color,
        partial_color=args.partial_color,
        inv_color=args.inv_color,
        verbose=args.verbose,
    )

    fig, ax = make_synteny_figure(
        polygons,
        colors,
        seq_lengths,
        centering,
        size=tuple(args.size),
        genomes=load_labels(args.labels, mums.num_seqs),
        alpha=args.alpha if args.alpha is not None else 0.8,
        linewidth=args.linewidth if args.linewidth is not None else 0,
        invert_yaxis=True,
    )
    api["add_interval_overlays"](
        ax,
        cuts,
        color="red",
        linestyle="-",
        linewidth=args.cut_linewidth,
        scope="per_genome",
        connected=True,
    )

    out = args.filename or (prefix + "_shred_synteny")
    path = save_figure(fig, out, dpi=args.dpi)
    plt.close(fig)
    if args.verbose:
        print(f"Wrote {path}", file=sys.stderr)
    return path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _add_common_plot_args(parser: argparse.ArgumentParser, *, defaults_from_mumemto=True) -> None:
    api_defaults = {
        "mum_color": "#00A2FF",
        "partial_color": "#9B30FF",
        "inv_color": "green",
    }
    if defaults_from_mumemto:
        try:
            api = _require_mumemto_viz()
            api_defaults["mum_color"] = api["DEFAULT_MUM_COLOR"]
            api_defaults["partial_color"] = api["DEFAULT_PARTIAL_COLOR"]
            api_defaults["inv_color"] = api["DEFAULT_INV_COLOR"]
        except SystemExit:
            pass

    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--input-prefix", "-i", dest="prefix",
        help="prefix for *.mums/*.bumbl and *.lengths",
    )
    src.add_argument("--mums", "-m", dest="mumfile", help="path to *.mums or *.bumbl")
    parser.add_argument("--lengths", "-l", dest="lens", help="lengths file (default: <prefix>.lengths)")
    parser.add_argument("--labels", "-n", dest="labels", help="y-axis labels, one per line")
    parser.add_argument("--fout", "-o", dest="filename", help="output plot path (default: derived from prefix)")
    parser.add_argument("--dims", dest="size", type=float, nargs=2, default=(10.0, 5.0),
                        help="figure size inches (default: 10 5)")
    parser.add_argument("--dpi", "-d", dest="dpi", type=int, default=300)
    parser.add_argument("--verbose", "-v", action="store_true", default=False)
    parser.add_argument("--mum-color", "-mc", dest="mum_color", default=api_defaults["mum_color"])
    parser.add_argument("--partial-color", "-pc", dest="partial_color", default=api_defaults["partial_color"])
    parser.add_argument("--inversion-color", "-ic", dest="inv_color", default=api_defaults["inv_color"])
    parser.add_argument(
        "--partials", dest="partials", choices=["auto", "keep", "drop"], default="auto",
        help="partial MUMs (starts==-1): auto=purple if present; keep; drop=strict only",
    )
    parser.add_argument("--alpha", "-a", dest="alpha", type=float, default=None)
    parser.add_argument("--linewidth", "-lw", dest="linewidth", type=float, default=None)
    parser.add_argument("--max-gap-len", "-g", dest="max_break", type=int, default=None,
                        help="max break within a collinear block")


def parse_arguments(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="shredtools viz",
        description=(
            "Synteny plots via mumemto>=1.5.0 helpers. "
            "Replaces archive/viz_enhanced_mums.py for the common enhanced-MUM case."
        ),
    )
    sub = parser.add_subparsers(dest="mode", required=False)

    # --- enhanced (default) ---
    p_enh = sub.add_parser(
        "enhanced",
        help="Plot enhanced MUMs with strict (blue) + partial (purple) layers (default)",
    )
    _add_common_plot_args(p_enh)
    p_enh.add_argument("--len-filter", "-L", dest="lenfilter", type=int, default=0)
    p_enh.add_argument("--subsample", "-s", dest="subsample", type=int, default=1)
    p_enh.add_argument("--center", "-c", dest="center", action="store_true", default=False)
    p_enh.add_argument("--no-coll-block", "-b", dest="no_coll_block", action="store_true", default=False)
    p_enh.add_argument("--region", dest="region", type=float, nargs=2, default=None,
                       help="zoom xlim in global/concat coords")
    p_enh.add_argument("--no-invert-yaxis", dest="no_invert_yaxis", action="store_true", default=False)
    p_enh.set_defaults(_runner=run_enhanced)

    # --- extract-remake ---
    p_ex = sub.add_parser(
        "extract-remake",
        help="Remake extract-style window synteny from MUMs + extract BED",
    )
    _add_common_plot_args(p_ex)
    p_ex.add_argument("--bed", required=True, help="extract BED (contig start end path)")
    p_ex.add_argument("--sequences", "-x", type=int, nargs="*", default=None,
                      help="subset of sequence indices (default: all)")
    p_ex.add_argument("--seq-idx", type=int, default=None,
                      help="query genome index for --range overlays")
    p_ex.add_argument("--range", "-r", dest="range", default=None,
                      help="original query region contig:start-end (red overlays)")
    p_ex.add_argument("--collinear", action="store_true", default=False,
                      help="draw collinear blocks instead of individual MUMs "
                           "(extract --plot uses individual MUMs by default)")
    p_ex.set_defaults(_runner=run_extract_remake)

    # --- shred-remake ---
    p_sh = sub.add_parser(
        "shred-remake",
        help="Remake shred-boundary synteny from MUMs + shred BED(s)",
    )
    _add_common_plot_args(p_sh)
    p_sh.add_argument("--beds", nargs="*", default=None, help="shred BED files (shred*.bed or sequence*.bed)")
    p_sh.add_argument("--bed-dir", default=None, help="directory containing shred*.bed or sequence*.bed")
    p_sh.add_argument("--no-coll-block", "-b", dest="no_coll_block", action="store_true", default=False)
    p_sh.add_argument("--cut-linewidth", type=float, default=2.0, help="shred cut line width")
    p_sh.set_defaults(size=(10.0, 15.0))
    p_sh.set_defaults(_runner=run_shred_remake)

    # Default mode = enhanced when first arg looks like a flag / no subcommand
    argv_list = list(argv) if argv is not None else sys.argv[1:]
    if not argv_list or argv_list[0] in ("-h", "--help"):
        # Show top-level help (includes subcommands)
        parser.parse_args(argv_list if argv_list else ["-h"])
        return argparse.Namespace()  # unreachable when -h exits

    known_modes = {"enhanced", "extract-remake", "shred-remake"}
    if argv_list[0] not in known_modes and not argv_list[0].startswith("-"):
        parser.error(f"Unknown mode {argv_list[0]!r}; choose from {sorted(known_modes)}")
    if argv_list[0] not in known_modes:
        argv_list = ["enhanced"] + argv_list

    args = parser.parse_args(argv_list)
    return args


def main(args: Optional[Sequence[str]] = None) -> None:
    ns = parse_arguments(args)
    runner = getattr(ns, "_runner", None)
    if runner is None:
        raise SystemExit("No viz mode selected")
    runner(ns)


if __name__ == "__main__":
    main()
