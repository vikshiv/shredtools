"""Tests for shredtools extract."""

from __future__ import annotations

import io
import textwrap
from contextlib import redirect_stderr
from pathlib import Path

import numpy as np
import pytest

from shredtools import utils as sutils
from shredtools.extract_from_mums import (
    contig_local_tick_formatter,
    find_target_region_internal,
    get_mum_ranges_flanks,
    query_window_contig_local,
)
from tests.conftest import ShredtoolsRunner
from tests.hg_edge_regions import CHR1_START

BAC_REGION = "GCF_000009045.1_ASM904v1_genomic.fna:100000-200000"


def _parse_margins(stderr: str) -> tuple[int, int]:
    left = right = None
    for line in stderr.splitlines():
        if line.startswith("left margin:"):
            left = int(line.split(":", 1)[1].strip())
        elif line.startswith("right margin:"):
            right = int(line.split(":", 1)[1].strip())
    assert left is not None and right is not None, stderr
    return left, right


def _synthetic_sorted_mums():
    """Four MUMs on seq 0 with starts 50, 150, 180, 250 (sorted)."""
    import mumemto.utils as mutils

    lengths = np.array([10, 20, 15, 10], dtype=np.uint32)
    starts = np.array(
        [
            [50, 50],
            [150, 150],
            [180, 180],
            [250, 250],
        ],
        dtype=np.int64,
    )
    strands = np.ones((4, 2), dtype=bool)
    return mutils.MUMdata.from_arrays(lengths, starts, strands)


@pytest.fixture
def tiny_extract_fixture(tmp_path: Path, runner: ShredtoolsRunner) -> dict[str, Path]:
    """Minimal bumbl + multi-index for internal/outside extract CLI tests."""
    import mumemto.utils as mutils

    lengths_path = tmp_path / "tiny.lengths"
    lengths_path.write_text(
        textwrap.dedent(
            """\
            /tmp/a.fa * 1000
            /tmp/a.fa chrA 1000
            /tmp/b.fa * 1000
            /tmp/b.fa chrB 1000
            """
        )
    )
    mums = _synthetic_sorted_mums()
    bumbl = tmp_path / "tiny.bumbl"
    mums.write_bums(str(bumbl))
    bi = tmp_path / "tiny.bi"
    runner.run_ok("index", str(bumbl), "--multi", "-w", "100", "-o", str(bi))
    return {"bumbl": bumbl, "bi": bi, "lengths": lengths_path}


def test_extract_bed(
    runner: ShredtoolsRunner,
    bac_sorted,
    bac_multi_index,
    bac_paths,
    tmp_out,
):
    prefix = tmp_out / "extract"
    result = runner.run_ok(
        "extract",
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        BAC_REGION,
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
        "-o",
        str(prefix),
    )
    bed = tmp_out / "extract.bed"
    assert bed.is_file()
    lines = bed.read_text().strip().splitlines()
    assert len(lines) == 5  # one row per sequence
    for line in lines:
        parts = line.split("\t")
        assert len(parts) == 4
        assert int(parts[1]) < int(parts[2])
    assert "left margin" in result.stderr
    assert "right margin" in result.stderr


def test_extract_stdout_bed(
    runner: ShredtoolsRunner,
    bac_sorted,
    bac_multi_index,
    bac_paths,
):
    result = runner.run_ok(
        "extract",
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        BAC_REGION,
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
    )
    assert result.stdout.count("\t") >= 4


def test_extract_sequence_subset(
    runner: ShredtoolsRunner,
    bac_sorted,
    bac_multi_index,
    bac_paths,
    tmp_out,
):
    prefix = tmp_out / "extract_x"
    runner.run_ok(
        "extract",
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        BAC_REGION,
        "-x",
        "0",
        "2",
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
        "-o",
        str(prefix),
    )
    lines = (tmp_out / "extract_x.bed").read_text().strip().splitlines()
    assert len(lines) == 2


def test_get_mum_ranges_flanks_past_index(bac_multi_index):
    idx = sutils.parse_index(str(bac_multi_index), seq_idx=0)
    assert get_mum_ranges_flanks(idx, (9_999_999_999, 9_999_999_999)) is None


def test_extract_no_bounds_fails(
    runner: ShredtoolsRunner,
    bac_sorted,
    bac_multi_index,
    bac_paths,
):
    result = runner.run(
        "extract",
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        "GCF_000009045.1_ASM904v1_genomic.fna:999999999-1000000000",
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
        check=False,
    )
    assert result.returncode == 1


def test_extract_plot_requires_output(
    runner: ShredtoolsRunner, bac_sorted, bac_multi_index, bac_paths
):
    result = runner.run(
        "extract",
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        BAC_REGION,
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
        "--plot",
        check=False,
    )
    assert result.returncode == 1
    assert "Output prefix required" in result.stderr


def test_contig_local_tick_formatter_maps_zero_to_local0():
    fmt = contig_local_tick_formatter(100)
    assert fmt.func(0, None) == "100"
    assert fmt.func(50, None) == "150"
    assert fmt.func(200.4, None) == "300"


def test_query_window_contig_local():
    # Two contigs on seq 0: chr1 (len 1000), chr2 (len 500). Global 1040 == chr2:40.
    contig_names = [["chr1", "chr2"], ["other"]]
    seq_lengths_multi = [[1000, 500], [200]]
    other_coords = [(1040, 1340), (0, 100)]
    contig, local0 = query_window_contig_local(
        other_coords, 0, [0, 1], contig_names, seq_lengths_multi
    )
    assert contig == "chr2"
    assert local0 == 40
    assert contig_local_tick_formatter(local0).func(0, None) == "40"
    assert contig_local_tick_formatter(local0).func(100, None) == "140"


@pytest.mark.slow
def test_extract_hg(
    runner: ShredtoolsRunner,
    hg_paths,
    hg_multi_index,
    tmp_out,
):
    prefix = tmp_out / "hg_extract"
    runner.run_ok(
        "extract",
        str(hg_paths["bumbl"]),
        "-s",
        "0",
        "-r",
        "CHM13#0#chr1:1000000-2000000",
        "-b",
        str(hg_multi_index),
        "-l",
        str(hg_paths["lengths"]),
        "-o",
        str(prefix),
    )
    assert (tmp_out / "hg_extract.bed").is_file()


def test_find_target_region_internal_indices_and_negative_margins():
    mums = _synthetic_sorted_mums()
    buf = io.StringIO()
    with redirect_stderr(buf):
        mum_bounds, other_coords = find_target_region_internal(
            mums, (100, 200), 0, [0, 1]
        )
    assert mum_bounds == (1, 2)
    assert other_coords == [(150, 195), (150, 195)]
    left, right = _parse_margins(buf.getvalue())
    assert left == -50
    assert right == -6
    assert left <= 0 and right <= 0


def test_find_target_region_internal_empty_exits():
    mums = _synthetic_sorted_mums()
    buf = io.StringIO()
    with redirect_stderr(buf):
        with pytest.raises(SystemExit) as exc:
            find_target_region_internal(mums, (100, 120), 0, [0, 1])
    assert exc.value.code == 1
    assert "No internal MUMs found" in buf.getvalue()


def test_extract_internal_vs_outside_cli(runner: ShredtoolsRunner, tiny_extract_fixture):
    fx = tiny_extract_fixture
    common = [
        str(fx["bumbl"]),
        "-s",
        "0",
        "-r",
        "chrA:100-200",
        "-b",
        str(fx["bi"]),
        "-l",
        str(fx["lengths"]),
    ]
    outside = runner.run_ok("extract", *common)
    internal = runner.run_ok("extract", *common, "--internal")

    o_left, o_right = _parse_margins(outside.stderr)
    i_left, i_right = _parse_margins(internal.stderr)
    assert o_left >= 0 and o_right >= 0
    assert i_left <= 0 and i_right <= 0
    assert outside.stdout.count("\t") >= 4
    assert internal.stdout.count("\t") >= 4
    # Internal anchors are the in-region MUMs [150, 195), tighter than outside flanks.
    assert "150" in internal.stdout
    assert "\t195\t" in internal.stdout


def test_extract_internal_empty_interior_fails(
    runner: ShredtoolsRunner, tiny_extract_fixture
):
    fx = tiny_extract_fixture
    result = runner.run(
        "extract",
        str(fx["bumbl"]),
        "-s",
        "0",
        "-r",
        "chrA:100-120",
        "-b",
        str(fx["bi"]),
        "-l",
        str(fx["lengths"]),
        "--internal",
        check=False,
    )
    assert result.returncode == 1
    assert "No internal MUMs found" in result.stderr


def test_extract_bac_internal_margins(
    runner: ShredtoolsRunner,
    bac_sorted,
    bac_multi_index,
    bac_paths,
):
    common = [
        str(bac_sorted),
        "-s",
        "0",
        "-r",
        BAC_REGION,
        "-b",
        str(bac_multi_index),
        "-l",
        str(bac_paths["lengths"]),
    ]
    outside = runner.run_ok("extract", *common)
    internal = runner.run_ok("extract", *common, "--internal")
    o_left, o_right = _parse_margins(outside.stderr)
    i_left, i_right = _parse_margins(internal.stderr)
    assert o_left >= 0 and o_right >= 0
    assert i_left <= 0 and i_right <= 0


@pytest.mark.slow
def test_extract_hg_chr1_start_internal_succeeds(
    runner: ShredtoolsRunner,
    hg_paths,
    hg_multi_index,
    tmp_out,
):
    """Telomere gap: outside flanks fail; --internal uses overlapping in-region MUMs."""
    outside = runner.run(
        "extract",
        str(hg_paths["bumbl"]),
        "-s",
        "0",
        "-r",
        CHR1_START,
        "-b",
        str(hg_multi_index),
        "-l",
        str(hg_paths["lengths"]),
        check=False,
    )
    assert outside.returncode == 1

    prefix = tmp_out / "chr1_start_internal"
    internal = runner.run_ok(
        "extract",
        str(hg_paths["bumbl"]),
        "-s",
        "0",
        "-r",
        CHR1_START,
        "-b",
        str(hg_multi_index),
        "-l",
        str(hg_paths["lengths"]),
        "--internal",
        "-o",
        str(prefix),
    )
    left, right = _parse_margins(internal.stderr)
    assert left <= 0 and right <= 0
    bed = tmp_out / "chr1_start_internal.bed"
    assert bed.is_file()
    assert bed.read_text().strip()
