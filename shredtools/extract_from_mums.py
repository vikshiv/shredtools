#!/usr/bin/env python3

import argparse
import sys, os
import numpy as np
import mumemto.utils as mutils
import mumemto.viz_mums
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.ticker import FuncFormatter
from tqdm.auto import tqdm
from bisect import bisect_left, bisect_right

from shredtools import utils as sutils

def parse_arguments(args=None):
    parser = argparse.ArgumentParser(description="Shred a MUM file into smaller fragments and optionally visualize.")
    parser.add_argument("mum_file", type=str, help="Path or URL to input MUM file (.bumbl supported).")
    parser.add_argument("--seq-idx", '-s', type=int, help="Index of sequence with target region", required=True)
    parser.add_argument("--range", '-r', type=str, help="region coordinates. Format -> chr:start-end", required=True)
    parser.add_argument("--plot", action="store_true", help="If set, generate a visualization of the extracted region using MUMs from MUM file.")
    parser.add_argument("--plot-full", action="store_true", help="If set, generate a visualization of the extracted region using all MUMs from MUM file.")
    parser.add_argument("--output", '-o', type=str, default=None, help="Output prefix for .bed and plot PDFs (BED to stdout if omitted)")
    parser.add_argument("--sequences", '-x', type=int, nargs='*', default=None, help="One or more sequence indices to output BED for. By default, all sequences are included. With --enhance, only these (and the query sequence) are searched.")
    parser.add_argument('--lengths','-l', dest='lens', help='Path or URL to lengths file (default: <stem>.lengths)')
    parser.add_argument('--bumblbi','-b', dest='bi', help='Path or URL to bumbl index (default: <mum_file>.bi)')
    parser.add_argument(
        "--internal",
        action="store_true",
        help="Anchor extract on nearest MUMs inside the query region (margins ≤ 0) instead of outward flanks.",
    )
    group = parser.add_argument_group(
        "local enhancement",
        "Tighten loose bounds by rerunning mumemto only on the gap(s) between multi-MUMs that hold a query edge, "
        "where matches need not be unique genome-wide. Reads sequence from the FASTA paths in the lengths file, or "
        "--agc. Adds a fifth BED column: refined, omitted (left out, original interval kept) or original.",
    )
    group.add_argument("--enhance", action="store_true", help="Look for local MUMs closer to the query edges if the margins are not 0/0.")
    group.add_argument(
        "--omit-outliers",
        type=int,
        nargs="?",
        const=10,
        default=0,
        metavar="MAX",
        help="If bounds stay loose, leave out up to MAX genomes (default when given: 10) with an unusually short gap, "
        "shortest first, keeping only omissions that tighten the bounds. Off by default. The query genome is never omitted.",
    )
    group.add_argument("--rounds", type=int, default=1, help="Maximum enhancement rounds (default: 1). Stops early if bounds are exact or stop improving.")
    group.add_argument("--min-match-len", type=int, default=20, help="Minimum local MUM length (default: 20).")
    group.add_argument("--max-bases", type=float, default=1e9, help="Skip a gap needing more than this many bp of sequence over all genomes (default: 1e9).")
    group.add_argument("--agc", metavar="PATH", help="Read sequence from this AGC archive instead of FASTA files.")
    group.add_argument("--agc-bin", default="agc", help="agc executable (default: agc)")

    args = parser.parse_args(args)
    if args.enhance and (args.internal or args.plot or args.plot_full):
        parser.error("--enhance cannot be combined with --internal, --plot or --plot-full")
    if not args.enhance and (args.omit_outliers or args.agc or args.rounds != 1):
        parser.error("--omit-outliers, --rounds and --agc require --enhance")
    if args.omit_outliers < 0 or args.rounds < 1 or args.min_match_len < 1:
        parser.error("--omit-outliers must be >= 0; --rounds and --min-match-len must be >= 1")
    args.bi, args.lens = sutils.resolve_bumbl_sidecars(args.mum_file, args.bi, args.lens)
        
    if args.output is None and (args.plot_full or args.plot):
        print('Output prefix required for plotting.', file=sys.stderr)
        raise SystemExit(1)
    return args

def anchor_position(mums, row, seq, offset, query_seq):
    """
    Global position in ``seq`` of the base ``offset`` bp into MUM ``row`` in ``query_seq``.

    Where ``seq`` matches on the opposite strand to the query, left-to-right order is
    reversed, so the offset counts back from the last base. ``offset`` may be -1 (the
    base just before the MUM).
    """
    start = int(mums.starts[row, seq])
    if bool(mums.strands[row, seq]) == bool(mums.strands[row, query_seq]):
        return start + offset
    return start + int(mums.lengths[row]) - 1 - offset


def anchored_interval(mums, left, right, seq, query_seq):
    """
    Half-open global interval in ``seq`` between two anchors, each ``(row, offset)``.

    Anchors name the first and last included base in query order; where ``seq`` is
    inverted relative to the query they come out swapped, so order them here.
    """
    a = anchor_position(mums, left[0], seq, left[1], query_seq)
    b = anchor_position(mums, right[0], seq, right[1], query_seq)
    return min(a, b), max(a, b) + 1


def find_anchors(coll_mums, coords, seq_idx):
    """
    Nearest MUMs bounding the inclusive query ``coords`` on ``seq_idx`` (rows sorted on it).

    Returns (left, right, margins): each anchor is ``(row, offset)`` of the first/last
    included base, and a margin is 0 if that query edge falls inside its MUM.
    """
    starts = coll_mums.starts
    ### bisect_right is correct for both edge cases of landing on the MUM boundary
    left_mum_idx = bisect_right(starts[:, seq_idx], coords[0]) - 1
    right_mum_idx = bisect_right(starts[:, seq_idx] + coll_mums.lengths, coords[1])
    left_mum, right_mum = coll_mums[left_mum_idx], coll_mums[right_mum_idx]
    ### sanity check
    assert (coords[0] >= left_mum.starts[seq_idx]) and (coords[1] < right_mum.starts[seq_idx] + right_mum.length)
    ### outer edges of bounding region (both exclusive)
    left_bound = left_mum.starts[seq_idx] + left_mum.length - 1
    right_bound = right_mum.starts[seq_idx]
    ### offsets of the first/last included base; -1 = stop just before the right MUM
    left_offset, right_offset = 0, -1
    if coords[0] <= left_bound:
        left_offset = int(coords[0] - left_mum.starts[seq_idx])
        left_margin = 0
    else:
        left_margin = int(coords[0] - left_bound)
    if coords[1] >= right_bound:
        right_offset = int(coords[1] - right_bound)
        right_margin = 0
    else:
        right_margin = int(right_bound - coords[1])
    return (left_mum_idx, left_offset), (right_mum_idx, right_offset), (left_margin, right_margin)


def find_target_region(coll_mums, coords, seq_idx, sequences):
    left, right, (left_margin, right_margin) = find_anchors(coll_mums, coords, seq_idx)
    print(f"left margin: {left_margin}", file=sys.stderr)
    print(f"right margin: {right_margin}", file=sys.stderr)
    other_coords = [anchored_interval(coll_mums, left, right, i, seq_idx) for i in sequences]
    return (left[0], right[0]), other_coords

def find_target_region_internal(coll_mums, coords, seq_idx, sequences):
    """Nearest MUMs fully inside ``coords``; margins are ≤ 0 when anchors sit inside the query."""
    starts = coll_mums.starts
    query_start, query_end = coords
    seq_starts = starts[:, seq_idx]
    inclusive_ends = seq_starts + coll_mums.lengths - 1

    # first MUM with start >= query_start; last MUM with inclusive end <= query_end
    left_mum_idx = bisect_left(seq_starts, query_start)
    right_mum_idx = bisect_right(inclusive_ends, query_end) - 1

    if (
        left_mum_idx >= len(seq_starts)
        or right_mum_idx < 0
        or left_mum_idx > right_mum_idx
    ):
        print(
            f"No internal MUMs found for region spanning {query_start}-{query_end}.",
            file=sys.stderr,
        )
        raise SystemExit(1)

    mum_bounds = (left_mum_idx, right_mum_idx)
    left_mum, right_mum = coll_mums[mum_bounds[0]], coll_mums[mum_bounds[1]]
    # sanity: anchors lie inside the inclusive query (do not reuse outside assert)
    assert left_mum.starts[seq_idx] >= query_start
    assert right_mum.starts[seq_idx] + right_mum.length - 1 <= query_end

    left_offset = 0
    right_offset = int(right_mum.length) - 1
    left_margin = query_start - int(left_mum.starts[seq_idx])
    right_margin = int(right_mum.starts[seq_idx] + right_mum.length - 1) - query_end
    print(f"left margin: {left_margin}", file=sys.stderr)
    print(f"right margin: {right_margin}", file=sys.stderr)
    left, right = (left_mum_idx, left_offset), (right_mum_idx, right_offset)
    other_coords = [anchored_interval(coll_mums, left, right, i, seq_idx) for i in sequences]
    return mum_bounds, other_coords

def get_mum_ranges_flanks(index, coords):
    """
    Return only the *flanking* bin ranges for `coords` on `seq_idx`.

    - Uses `index.coord_to_bin(coord)` for bin math (kept in index machinery).
    - Widens outward only: left edge searches left, right edge searches right.
    - Only returns ranges for the left snapped bin and right snapped bin (no middle bins).
    - Uses stored per-bin spans to optionally slide one bin outward if the snapped
      non-empty bin cannot left/right-bound the query start/end.
    - Returns None on any failure (same outcome as no usable flanks); callers print one message.
    """
    idx = index
    s, e = coords
    bin_start = idx.coord_to_bin(s)
    bin_end = idx.coord_to_bin(e)
    
    if bin_start > idx.max_bin or bin_end > idx.max_bin:
        return None

    # widen outward only: left edge searches left, right edge searches right
    left_bin = idx.closest_nonzero_bin_left(bin_start)
    right_bin = idx.closest_nonzero_bin_right(bin_end)
    if left_bin is None or right_bin is None:
        # case where there's no non-empty bin to the left and/or right
        return None

    # Now check if the bins have bounding mums for the query coords
    # if they do not, slide left (or right) until you find a non-empty bin (generally just the next one)
    if not idx.contains_left_bound(left_bin, s):
        if left_bin <= 0:
            return None
        left_bin = idx.closest_nonzero_bin_left(left_bin - 1)
        if left_bin is None or not idx.contains_left_bound(left_bin, s):
            return None

    if not idx.contains_right_bound(right_bin, e):
        if right_bin >= idx.max_bin:
            return None
        right_bin = idx.closest_nonzero_bin_right(right_bin + 1)
        if right_bin is None or not idx.contains_right_bound(right_bin, e):
            return None

    left_bin = int(left_bin)
    right_bin = int(right_bin)

    left_ranges = idx.get_bins(left_bin)
    if right_bin == left_bin:
        ranges = left_ranges
    else:
        right_ranges = idx.get_bins(right_bin)
        ranges = np.concatenate([left_ranges, right_ranges], axis=0)

    return ranges

def complete_mums(mums, sequences):
    """Drop partial MUMs (start == -1) that are missing from any of ``sequences``."""
    present = (mums.starts[:, sequences] >= 0).all(axis=1)
    return mums if present.all() else mums[present]


def concat_mums(parts):
    if len(parts) == 1:
        return parts[0]
    return mutils.MUMdata.from_arrays(
        np.concatenate([p.lengths for p in parts]),
        np.vstack([p.starts for p in parts]),
        np.vstack([p.strands for p in parts]),
    )


def load_flank_mums(mum_file, idx, coords, seq_idx, sequences):
    """
    Load MUMs around ``coords`` that can anchor every one of ``sequences``, sorted on ``seq_idx``.

    Normally just the flanking bins. If those only bound the query with partial MUMs,
    keep stepping outward. Returns None if either side has no usable anchor.
    """
    ranges = get_mum_ranges_flanks(idx, coords)
    if ranges is None:
        return None
    needed = sorted({seq_idx, *sequences})
    parts = [complete_mums(sutils.parse_bumbl_range(mum_file, ranges), needed)]

    def bounded(side):
        for m in parts:
            starts = m.starts[:, seq_idx]
            ok = starts <= coords[0] if side < 0 else starts + m.lengths > coords[1]
            if ok.any():
                return True
        return False

    for side, edge in ((-1, coords[0]), (1, coords[1])):
        b = int(idx.coord_to_bin(edge))
        while not bounded(side):
            b += side
            if not 0 <= b <= int(idx.max_bin):
                return None
            b = idx.closest_nonzero_bin_left(b) if side < 0 else idx.closest_nonzero_bin_right(b)
            if b is None:
                return None
            parts.append(complete_mums(sutils.parse_bumbl_range(mum_file, idx.get_bins(int(b))), needed))

    mums = concat_mums(parts)
    mums.sort(seq_idx)
    return mums


def load_inner_mums(mum_file, idx, coords, seq_idx, sequences, mums):
    """
    Add to ``mums`` (from :func:`load_flank_mums`) the nearest bins inside the two anchors.

    Flank bins can miss the MUM just inside a loose query edge when it is in another bin.
    """
    left, right, _ = find_anchors(mums, coords, seq_idx)
    lo, hi = (int(idx.coord_to_bin(int(mums.starts[row, seq_idx]))) for row in (left[0], right[0]))
    inner = set()
    if lo + 1 < hi:
        inner = {idx.closest_nonzero_bin_right(lo + 1), idx.closest_nonzero_bin_left(hi - 1)}
    parts = [mums]
    for b in inner:
        if lo < b < hi:
            rows = sutils.parse_bumbl_range(mum_file, idx.get_bins(int(b)))
            rows = complete_mums(rows, sorted({seq_idx, *sequences}))
            parts.append(rows[~np.isin(rows.starts[:, seq_idx], mums.starts[:, seq_idx])])
    if len(parts) == 1:
        return mums
    merged = concat_mums(parts)
    merged.sort(seq_idx)
    return merged


def safe_convert_global_to_local_coords(
    global_start,
    global_end,
    contig_name,
    seq_lengths_multi,
    *,
    on_fail_prefix,
    path_for_msg,
):
    try:
        return sutils.convert_global_to_local_coords(
            global_start, global_end, contig_name, seq_lengths_multi
        )
    except AssertionError as e:
        reason = e.args[0] if e.args else str(e)
        print(
            f"Skipping {on_fail_prefix} for {os.path.basename(path_for_msg)}: {reason}",
            file=sys.stderr,
        )
        return None



def extract_bed(output_prefix, lengths_file, contig_names, seq_lengths_multi, other_coords, sequences, status=None):
    """Write one BED row per sequence; ``other_coords[k]`` is the half-open global interval in ``sequences[k]``.

    ``status``, if given, is a label per row written as a fifth column.
    """
    paths = mutils.get_seq_paths(lengths_file)
    if output_prefix is None:
        bed_file = sys.stdout
    else:
        bed_file = open(output_prefix + ".bed", "w")
    for k, i in enumerate(sequences):
        p = paths[i]
        converted = safe_convert_global_to_local_coords(
            other_coords[k][0],
            other_coords[k][1] - 1,
            contig_names[i],
            seq_lengths_multi[i],
            on_fail_prefix="BED line",
            path_for_msg=p,
        )
        if converted is None:
            continue
        name, rel_offsets = converted
        extra = f"\t{status[k]}" if status is not None else ""
        bed_file.write(f"{name}\t{rel_offsets[0]}\t{rel_offsets[1] + 1}\t{p}{extra}\n")
    if output_prefix is not None:
        bed_file.close()

# TODO: refactor plot_extract / plot_full_synteny to call shredtools.viz helpers
# (make_synteny_figure + add_interval_overlays) once extract --plot axis-label work settles.


def plot(genome_lengths, polygons, colors, centering, xlims = None, size=None, genomes=None):
    fig, ax = plt.subplots()
    max_length = max(genome_lengths)
    # Just plot simple genome lines
    for idx, g in enumerate(genome_lengths):
        ax.plot([centering[idx] + 0, centering[idx] + g], [idx, idx], 
                alpha=0.2, linewidth=0.75, c='black')
     
    if xlims is not None:
        ax.set_xlim(*xlims) 
    else:
        ax.set_xlim(0, max_length)
    ax.add_collection(PolyCollection(polygons, linewidths=0, alpha=0.8, edgecolors=colors, facecolors=colors))
    
    ax.yaxis.set_ticks(list(range(len(genome_lengths))))
    ax.tick_params(axis='y', which='both',length=0)
    if genomes:
        ax.set_yticklabels(genomes)
    else:
        ax.yaxis.set_ticklabels([])
    
    ax.set_xlabel('genomic position')
    ax.set_ylabel('sequences')
    ax.set_ylim(-0.25, len(genome_lengths)-1 + 0.25)
    # ax.invert_yaxis()
    fig.set_tight_layout(True)
    if size:
        fig.set_size_inches(*size)
    return fig, ax


def query_window_contig_local(other_coords, seq_idx, sequences, contig_names, seq_lengths_multi):
    """Contig name and contig-local start of the extracted query window."""
    q_row = sequences.index(seq_idx)
    contig, (local0, _) = sutils.convert_global_to_local_coords(
        other_coords[q_row][0],
        other_coords[q_row][1] - 1,
        contig_names[seq_idx],
        seq_lengths_multi[seq_idx],
    )
    return contig, int(local0)


def contig_local_tick_formatter(local0):
    """Map window-relative plot x to query contig-local coordinate labels."""
    local0 = int(local0)
    return FuncFormatter(lambda x, _pos: f"{int(round(x)) + local0}")


def plot_extract(
    args,
    coords,
    mums,
    mum_bounds,
    other_coords,
    seq_idx,
    sequences,
    seq_lengths,
    contig_names,
    seq_lengths_multi,
):
    offsets = np.array(other_coords)
    q_row = sequences.index(seq_idx)
    plot_mums = mutils.MUMdata.from_arrays(
        mums.lengths[mum_bounds[0]:mum_bounds[1] + 1].copy(), 
        mums.starts[mum_bounds[0]:mum_bounds[1] + 1, sequences].copy(), 
        mums.strands[mum_bounds[0]:mum_bounds[1] + 1, sequences].copy()
    )
    # Geometry stays window-relative (x runs 0…width); labels add contig-local offset.
    plot_mums.starts -= offsets[:,0]
    start, end = np.array(coords) - offsets[q_row,0]
    xmax = max(x[1] - x[0] for x in other_coords)
    centering= [0] * len(sequences)
    poly, colors = mumemto.viz_mums.get_mum_polygons(plot_mums, centering, inv_color='green')
    fig, ax = plot(np.array(seq_lengths)[sequences], poly, colors, centering, xlims=(0, xmax), size=(10,5))
    ax.plot([start, start], [q_row - 0.5, q_row + 0.5], color='red', linestyle='--', linewidth=1)
    ax.plot([end, end], [q_row - 0.5, q_row + 0.5], color='red', linestyle='--', linewidth=1)

    contig, local0 = query_window_contig_local(
        other_coords, seq_idx, sequences, contig_names, seq_lengths_multi
    )
    ax.xaxis.set_major_formatter(contig_local_tick_formatter(local0))
    ax.set_xlabel(f"{contig} position")
    tick_xs = sorted({0.0, float(start), float(end), float(xmax)})
    ax.set_xticks(tick_xs)

    # print('saving plot to', os.path.join(args.output, 'extract_synteny.pdf'), file=sys.stderr)
    fig.savefig(args.output + '_extract_synteny.pdf')

def plot_full_synteny(args, coords, mums, mum_bounds, other_coords, seq_idx, sequences, seq_lengths):
    offsets = np.array(other_coords)
    q_row = sequences.index(seq_idx)
    plot_mums = mutils.MUMdata.from_arrays(
        mums.lengths.copy(), 
        mums.starts[:, sequences].copy(), 
        mums.strands[:, sequences].copy(),
    )
    # plot_mums.starts -= offsets[:,0]
    start, end = np.array(coords)# - offsets[q_row,0]
    centering= [0] * len(sequences)
    plot_mums.blocks = mutils.find_coll_blocks(plot_mums, max_break=100)
    poly, colors = mumemto.viz_mums.get_block_polygons(plot_mums.blocks, plot_mums, centering, inv_color='green')
    fig, ax = plot(np.array(seq_lengths)[sequences], poly, colors, centering, size=(10,5))
    ax.plot([start, start], [q_row - 0.5, q_row + 0.5], color='red', linestyle='--', linewidth=1)
    ax.plot([end, end], [q_row - 0.5, q_row + 0.5], color='red', linestyle='--', linewidth=1)
    for i, (start_coord, end_coord) in enumerate(other_coords):
        ax.plot([start_coord, start_coord], [i - 0.5, i + 0.5], color='black', linestyle=':', linewidth=1)
        ax.plot([end_coord, end_coord], [i - 0.5, i + 0.5], color='black', linestyle=':', linewidth=1)
    # print('saving plot to', os.path.join(args.output, 'extract_synteny.pdf'), file=sys.stderr)
    fig.savefig(args.output +'_full_synteny.pdf')

def enhance_bounds(args, idx, mums, coords, other_coords, lens_path, contig_names, seq_lengths_multi):
    """Run ``--enhance``; returns the intervals to report and a status label for each."""
    from shredtools import refine

    layout = refine.Layout(mutils.get_seq_paths(lens_path), contig_names, seq_lengths_multi)
    mums = load_inner_mums(args.mum_file, idx, coords, args.seq_idx, args.sequences, mums)
    try:
        result = refine.refine(
            mums,
            coords,
            args.seq_idx,
            args.sequences,
            layout,
            refine.fetch_agc(args.agc, args.agc_bin) if args.agc else refine.fetch_fasta,
            rounds=args.rounds,
            max_omit=args.omit_outliers,
            min_match_len=args.min_match_len,
            max_bases=int(args.max_bases),
        )
    except refine.RefineError as e:
        print(f"enhance: {e}", file=sys.stderr)
        raise SystemExit(1) from e

    if result.intervals is None:
        if result.margins == (0, 0):
            print("enhance: bounds are already exact; nothing to do", file=sys.stderr)
        else:
            print(f"enhance: no improvement ({result.reason}); reporting the original bounds", file=sys.stderr)
        return other_coords, ["original"] * len(other_coords)

    print(f"enhanced left margin: {result.margins[0]}", file=sys.stderr)
    print(f"enhanced right margin: {result.margins[1]}", file=sys.stderr)
    print(f"enhance: stopped because {result.reason}", file=sys.stderr)
    if result.omitted:
        print(f"enhance: omitted {len(result.omitted)} genome(s), original interval kept:", file=sys.stderr)
        for i in result.omitted:
            print(f"  {layout.name(i)}", file=sys.stderr)
    if result.breakpoints:
        print(
            f"enhance: warning: {len(result.breakpoints)} genome(s) have a rearrangement between the two "
            "anchors, so their interval may not cover the whole query:",
            file=sys.stderr,
        )
        for i in result.breakpoints:
            print(f"  {layout.name(i)}", file=sys.stderr)
    coords_out = [new or old for new, old in zip(result.intervals, other_coords)]
    return coords_out, ["refined" if new else "omitted" for new in result.intervals]


def main(args=None):
    args = parse_arguments(args)
    with sutils.local_file(args.lens) as lens_path:
        seq_lengths_multi = mutils.get_sequence_lengths(lens_path, multilengths=True)
        seq_lengths = [sum(x) for x in seq_lengths_multi]
        contig_names = mutils.get_contig_names(lens_path)
        NUM_SEQS = len(seq_lengths)
        if args.sequences is not None and any([s >= NUM_SEQS for s in args.sequences]):
            print(f"Sequence index {max(args.sequences)} is invalid (N = {NUM_SEQS})", file=sys.stderr)
            raise SystemExit(1)
        if args.sequences is None:
            args.sequences = list(range(NUM_SEQS))
        if (args.plot or args.plot_full) and args.seq_idx not in args.sequences:
            print("--plot / --plot-full need the query sequence (-s) to be included in -x", file=sys.stderr)
            raise SystemExit(1)
        coords = sutils.convert_local_to_global_coords(args.range, contig_names[args.seq_idx], seq_lengths_multi[args.seq_idx])
        idx = sutils.parse_index(args.bi, seq_idx=args.seq_idx)
        if args.internal:
            ranges = sutils.get_mum_ranges_region(idx, coords)
            mums = None
            if ranges is not None:
                mums = complete_mums(
                    sutils.parse_bumbl_range(args.mum_file, ranges),
                    sorted({args.seq_idx, *args.sequences}),
                )
                mums.sort(args.seq_idx)
        else:
            mums = load_flank_mums(args.mum_file, idx, coords, args.seq_idx, args.sequences)
        if mums is None:
            print(
                f"No bounding MUMs found for region {args.range}.",
                file=sys.stderr,
            )
            raise SystemExit(1)

        if args.internal:
            mum_bounds, other_coords = find_target_region_internal(
                mums, coords, args.seq_idx, args.sequences
            )
        else:
            mum_bounds, other_coords = find_target_region(
                mums, coords, args.seq_idx, args.sequences
            )
        if args.plot:
            if not args.lens:
                raise ValueError("--lengths-file is required when --plot is specified")
            plot_extract(
                args,
                coords,
                mums,
                mum_bounds,
                other_coords,
                args.seq_idx,
                args.sequences,
                seq_lengths,
                contig_names,
                seq_lengths_multi,
            )
        if args.plot_full:
            plot_full_synteny(args, coords, mums, mum_bounds, other_coords, args.seq_idx, args.sequences, seq_lengths)
        status = None
        if args.enhance:
            other_coords, status = enhance_bounds(
                args, idx, mums, coords, other_coords, lens_path, contig_names, seq_lengths_multi
            )
        extract_bed(args.output, lens_path, contig_names, seq_lengths_multi, other_coords, args.sequences, status)
    

if __name__ == "__main__":
    main()
