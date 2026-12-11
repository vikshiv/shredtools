"""Coordinate tests for extract: BED ends, minus-strand anchors and inverted regions.

Genomes are built from a known ancestor, so every reported interval can be checked
against the sequence it should contain.
"""

from __future__ import annotations

import io
from contextlib import redirect_stderr

import mumemto.utils as mutils
import numpy as np
import pytest

from shredtools.extract_from_mums import find_target_region, find_target_region_internal
from tests.conftest import ShredtoolsRunner

COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def make_mums(rows):
    """rows: (length, [start per genome], [strand per genome])"""
    return mutils.MUMdata.from_arrays(
        np.array([r[0] for r in rows], dtype=np.uint32),
        np.array([r[1] for r in rows], dtype=np.int64),
        np.array([r[2] for r in rows], dtype=bool),
    )


@pytest.fixture(scope="module")
def inverted():
    """Genome 1 is genome 0 with [200, 800) reverse-complemented; genome 2 has a 50 bp prefix."""
    rng = np.random.default_rng(1)
    g0 = "".join(rng.choice(list("ACGT"), 1000))
    g1 = g0[:200] + rc(g0[200:800]) + g0[800:]
    g2 = "".join(rng.choice(list("ACGT"), 50)) + g0
    rows = []
    for s, length in [(100, 40), (300, 40), (400, 40), (600, 50), (850, 40)]:
        inv = 200 <= s < 800
        s1 = 200 + 800 - (s + length) if inv else s
        rows.append((length, [s, s1, s + 50], [True, not inv, True]))
    return [g0, g1, g2], make_mums(rows)


def region(mums, coords, fn=find_target_region):
    err = io.StringIO()
    with redirect_stderr(err):
        _, out = fn(mums, coords, 0, list(range(mums.num_seqs)))
    margins = [int(line.split(": ")[1]) for line in err.getvalue().splitlines()]
    return margins, out


@pytest.mark.parametrize(
    "start,end",
    [(110, 130), (110, 860), (310, 625), (305, 340), (300, 340), (600, 650)],
)
def test_exact_query_returns_homologous_sequence(inverted, start, end):
    """0/0 margins: the query's own interval is the query, and every genome holds the same bases."""
    genomes, mums = inverted
    margins, out = region(mums, (start, end - 1))
    assert margins == [0, 0]
    assert out[0] == (start, end)
    assert out[2] == (start + 50, end + 50)
    lo, hi = out[1]
    assert hi - lo == end - start
    expected = genomes[0][start:end]
    if start < 200:  # outside, or spanning, the whole inversion
        assert (lo, hi) == (start, end)
    else:
        assert genomes[1][lo:hi] == rc(expected)


def test_inverted_interval_is_reverse_complement(inverted):
    genomes, mums = inverted
    _, out = region(mums, (310, 624))
    lo, hi = out[1]
    assert lo < hi
    assert rc(genomes[1][lo:hi]) == genomes[0][310:625]


def test_loose_inverted_query_spans_flanks(inverted):
    """Loose margins keep the old convention: include the left MUM, stop before the right one."""
    genomes, mums = inverted
    margins, out = region(mums, (350, 380))
    assert margins == [11, 20]
    assert out[0] == (300, 400)
    lo, hi = out[1]
    assert rc(genomes[1][lo:hi]) == genomes[0][300:400]


def test_internal_interval_includes_last_base(inverted):
    genomes, mums = inverted
    _, out = region(mums, (290, 700), find_target_region_internal)
    assert out[0] == (300, 650)
    lo, hi = out[1]
    assert rc(genomes[1][lo:hi]) == genomes[0][300:650]


@pytest.fixture
def inverted_files(inverted, tmp_path, runner: ShredtoolsRunner):
    genomes, mums = inverted
    lengths = tmp_path / "inv.lengths"
    lines = []
    for i, seq in enumerate(genomes):
        lines += [f"/data/g{i}.fa * {len(seq)}\n"]
        # genome 2's extra prefix is its own contig
        if i == 2:
            lines += ["/data/g2.fa extra 50\n", f"/data/g2.fa c2 {len(seq) - 50}\n"]
        else:
            lines += [f"/data/g{i}.fa c{i} {len(seq)}\n"]
    lengths.write_text("".join(lines))
    bumbl = tmp_path / "inv.bumbl"
    mums.write_bums(str(bumbl))
    runner.run_ok("index", str(bumbl), "-w", "100")
    return bumbl


def bed(result):
    rows = [line.split("\t") for line in result.stdout.splitlines()]
    return [(r[0], int(r[1]), int(r[2]), r[3]) for r in rows]


def test_cli_exact_query_round_trips(runner, inverted_files):
    result = runner.run_ok("extract", str(inverted_files), "-s", "0", "-r", "c0:310-625")
    assert bed(result) == [
        ("c0", 310, 625, "/data/g0.fa"),
        ("c1", 375, 690, "/data/g1.fa"),
        ("c2", 310, 625, "/data/g2.fa"),
    ]


def test_cli_query_from_inverted_genome(runner, inverted_files):
    """Querying the inverted genome gives back the same three intervals."""
    result = runner.run_ok("extract", str(inverted_files), "-s", "1", "-r", "c1:375-690")
    assert [r[:3] for r in bed(result)] == [("c0", 310, 625), ("c1", 375, 690), ("c2", 310, 625)]


@pytest.mark.parametrize("order", [["2"], ["1", "2"], ["2", "0"]])
def test_cli_sequence_subset_matches_full_output(runner, inverted_files, order):
    """-x selects (and orders) rows of the full output; it must not relabel them."""
    query = ["extract", str(inverted_files), "-s", "0", "-r", "c0:310-625"]
    full = bed(runner.run_ok(*query))
    assert bed(runner.run_ok(*query, "-x", *order)) == [full[int(i)] for i in order]


def test_cli_plot_with_sequence_subset(runner, inverted_files, tmp_path):
    query = ["extract", str(inverted_files), "-s", "2", "-r", "c2:310-625", "--plot", "-o", str(tmp_path / "p")]
    runner.run_ok(*query, "-x", "1", "2")
    assert (tmp_path / "p_extract_synteny.pdf").is_file()
    result = runner.run(*query, "-x", "0", "1", check=False)
    assert result.returncode == 1
    assert "included in -x" in result.stderr


@pytest.fixture
def partial_files(tmp_path, runner: ShredtoolsRunner):
    """Two genomes; the MUMs nearest the query (starts 300 and 500) are missing from genome 1."""
    rows = [(20, [s, s1], [True, True]) for s, s1 in
            [(50, 50), (150, 150), (300, -1), (500, -1), (750, 650), (900, 800)]]
    (tmp_path / "p.lengths").write_text(
        "/data/a.fa * 1000\n/data/a.fa a 1000\n/data/b.fa * 900\n/data/b.fa b 900\n"
    )
    bumbl = tmp_path / "p.bumbl"
    make_mums(rows).write_bums(str(bumbl))
    runner.run_ok("index", str(bumbl), "-w", "100")
    return bumbl


def test_partial_mums_do_not_anchor_genomes_they_miss(runner, partial_files):
    query = ["extract", str(partial_files), "-s", "0", "-r", "a:400-450"]
    assert bed(runner.run_ok(*query)) == [("a", 150, 750, "/data/a.fa"), ("b", 150, 650, "/data/b.fa")]
    # still the nearest anchors when only genomes that have them are asked for
    assert bed(runner.run_ok(*query, "-x", "0")) == [("a", 300, 500, "/data/a.fa")]


def test_partial_mums_internal(runner, partial_files):
    result = runner.run_ok("extract", str(partial_files), "-s", "0", "-r", "a:100-800", "--internal")
    assert bed(result) == [("a", 150, 770, "/data/a.fa"), ("b", 150, 670, "/data/b.fa")]
