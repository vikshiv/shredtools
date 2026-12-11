"""Tests for extract --enhance.

Each case builds small genomes from a shared ancestor, takes their real global MUMs, and
checks the refined intervals against the known position of the query in every genome.
"""

from __future__ import annotations

import random
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

from shredtools import refine
from shredtools.enhance import enhance_gap
from tests.conftest import ShredtoolsRunner
from tests.test_extract_coords import make_mums, rc

# Blocks of the ancestor: the query lies in D, which is also found in the far copy.
SIZES = {"U1": 600, "A": 400, "D": 500, "B": 400, "U2": 600, "U3": 500}


def dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def mutate(rng, s, gap=60):
    """One substitution about every ``gap`` bases."""
    s = list(s)
    for i in range(gap // 2, len(s), gap):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def write_pangenome(tmp_path, runner, genomes):
    """genomes: list of [(contig, sequence), ...]. Writes FASTAs, .lengths, global MUMs and index."""
    lengths = []
    for i, contigs in enumerate(genomes):
        path = tmp_path / f"g{i}.fa"
        path.write_text("".join(f">{name}\n{seq}\n" for name, seq in contigs))
        lengths.append(f"{path} * {sum(len(s) for _, s in contigs)}\n")
        lengths += [f"{path} {name} {len(seq)}\n" for name, seq in contigs]
    (tmp_path / "p.lengths").write_text("".join(lengths))
    mums = enhance_gap([(0, "".join(s for _, s in contigs)) for contigs in genomes], 20)
    mums.write_bums(str(tmp_path / "p.bumbl"))
    runner.run_ok("index", str(tmp_path / "p.bumbl"), "-w", "200")
    return tmp_path / "p.bumbl"


def pangenome(tmp_path, runner, n=5, duplicate=False, delete=None, invert=None):
    """
    ``n`` genomes, each a spacer contig s{i} and a contig c{i} of the blocks above.

    duplicate: D occurs a second time in every genome, so it has no global MUMs.
    delete: {genome: blocks to leave out}.
    invert: genomes where A-D-B is reverse-complemented.
    """
    rng = random.Random(7)
    anc = {name: dna(rng, size) for name, size in SIZES.items()}
    genomes, where = [], []
    for i in range(n):
        blocks = {name: mutate(rng, seq) for name, seq in anc.items()}
        middle, d_start = "", None
        for name in "ADB":
            if name in (delete or {}).get(i, ()):
                continue
            if name == "D":
                d_start = len(middle)
            middle += blocks[name]
        inv = i in (invert or ())
        if inv:
            d_start = len(middle) - d_start - len(blocks["D"])
            middle = rc(middle)
        seq = blocks["U1"] + middle + blocks["U2"]
        if duplicate:
            seq += blocks["D"] + blocks["U3"]
        genomes.append([(f"s{i}", dna(rng, 100 + 10 * i)), (f"c{i}", seq)])
        where.append(None if d_start is None else (len(blocks["U1"]) + d_start, inv))
    bumbl = write_pangenome(tmp_path, runner, genomes)

    def homolog(i, start, end):
        """Expected (contig, start, end) of D[start:end] in genome i."""
        d, inv = where[i]
        if inv:
            start, end = SIZES["D"] - end, SIZES["D"] - start
        return f"c{i}", d + start, d + end

    return SimpleNamespace(bumbl=bumbl, homolog=homolog, n=n)


def extract(runner, pan, start, end, *flags, seq=0, check=True):
    contig, lo, hi = pan.homolog(seq, start, end)
    result = runner.run(
        "extract", str(pan.bumbl), "-s", str(seq), "-r", f"{contig}:{lo}-{hi}", *flags, check=False
    )
    if check:
        assert result.returncode == 0, result.stderr
    result.rows = [line.split("\t") for line in result.stdout.splitlines()]
    result.intervals = [(r[0], int(r[1]), int(r[2])) for r in result.rows]
    result.status = [r[4] if len(r) > 4 else None for r in result.rows]
    result.margins = {}
    for line in result.stderr.splitlines():
        for key in ("left margin", "right margin", "enhanced left margin", "enhanced right margin"):
            if line.startswith(key + ":"):
                result.margins[key] = int(line.split(":")[1])
    return result


def exact(result):
    return (result.margins.get("enhanced left margin"), result.margins.get("enhanced right margin")) == (0, 0)


# Query edges away from the substitutions at 30, 90, 150, ... so that they can fall in a MUM.
Q = (100, 400)


@pytest.mark.parametrize("seq", [0, 3])
def test_duplication(tmp_path, runner, seq):
    pan = pangenome(tmp_path, runner, duplicate=True)
    plain = extract(runner, pan, *Q, seq=seq)
    assert plain.margins["left margin"] > 50 and plain.margins["right margin"] > 50
    assert plain.status == [None] * pan.n

    result = extract(runner, pan, *Q, "--enhance", seq=seq)
    assert exact(result)
    assert result.intervals == [pan.homolog(i, *Q) for i in range(pan.n)]
    assert result.status == ["refined"] * pan.n


def test_deletion_needs_outlier_detection(tmp_path, runner):
    pan = pangenome(tmp_path, runner, delete={2: "D"})
    plain = extract(runner, pan, *Q)
    strict = extract(runner, pan, *Q, "--enhance")
    assert strict.intervals == plain.intervals
    assert set(strict.status) == {"original"}
    assert "no improvement" in strict.stderr

    result = extract(runner, pan, *Q, "--enhance", "--omit-outliers")
    assert exact(result)
    assert "omitted 1 genome(s)" in result.stderr and "2 (g2.fa)" in result.stderr
    for i in range(pan.n):
        if i == 2:
            assert result.status[i] == "omitted"
            assert result.intervals[i] == plain.intervals[i]
        else:
            assert result.status[i] == "refined"
            assert result.intervals[i] == pan.homolog(i, *Q)


def test_omission_limit(tmp_path, runner):
    """Two genomes lack D, so one omission is not enough and nothing is given up."""
    pan = pangenome(tmp_path, runner, n=7, delete={2: "D", 5: "D"})
    plain = extract(runner, pan, *Q)
    one = extract(runner, pan, *Q, "--enhance", "--omit-outliers", "1")
    assert one.intervals == plain.intervals
    assert set(one.status) == {"original"}
    two = extract(runner, pan, *Q, "--enhance", "--omit-outliers", "2")
    assert exact(two)
    assert [i for i, s in enumerate(two.status) if s == "omitted"] == [2, 5]


def test_only_needed_genomes_are_omitted(tmp_path, runner):
    """Genome 4 is short too, but still has the query, so only genome 2 goes."""
    pan = pangenome(tmp_path, runner, n=7, delete={2: "D", 4: "B"})
    result = extract(runner, pan, *Q, "--enhance", "--omit-outliers")
    assert exact(result)
    assert [i for i, s in enumerate(result.status) if s == "omitted"] == [2]
    assert result.intervals[4] == pan.homolog(4, *Q)


def test_query_genome_is_never_omitted(tmp_path, runner):
    """The query genome has the shortest gap; genome 2 is the one missing the query."""
    pan = pangenome(tmp_path, runner, n=7, delete={0: "AB", 2: "D"})
    result = extract(runner, pan, *Q, "--enhance", "--omit-outliers")
    assert "never omitted" in result.stderr
    assert exact(result)
    assert [i for i, s in enumerate(result.status) if s == "omitted"] == [2]


@pytest.mark.parametrize("seq", [0, 1])
def test_inversion(tmp_path, runner, seq):
    pan = pangenome(tmp_path, runner, duplicate=True, invert=[1])
    result = extract(runner, pan, *Q, "--enhance", seq=seq)
    assert exact(result)
    assert result.intervals == [pan.homolog(i, *Q) for i in range(pan.n)]


def test_sequence_subset_limits_the_search(tmp_path, runner):
    """Leaving the deleted genome out with -x gives the same bounds as omitting it."""
    pan = pangenome(tmp_path, runner, delete={2: "D"})
    result = extract(runner, pan, *Q, "--enhance", "-x", "4", "0", "1")
    assert result.intervals == [pan.homolog(i, *Q) for i in (4, 0, 1)]
    assert result.status == ["refined"] * 3


def test_exact_query_is_unchanged_and_reads_no_sequence(tmp_path, runner):
    pan = pangenome(tmp_path, runner)
    plain = extract(runner, pan, *Q)
    assert (plain.margins["left margin"], plain.margins["right margin"]) == (0, 0)
    for fa in tmp_path.glob("*.fa"):
        fa.unlink()
    result = extract(runner, pan, *Q, "--enhance")
    assert result.intervals == plain.intervals
    assert "already exact" in result.stderr


def test_missing_fasta_and_base_limit(tmp_path, runner):
    pan = pangenome(tmp_path, runner, duplicate=True)
    capped = extract(runner, pan, *Q, "--enhance", "--max-bases", "100")
    assert set(capped.status) == {"original"}
    assert "--max-bases" in capped.stderr
    (tmp_path / "g3.fa").unlink()
    result = extract(runner, pan, *Q, "--enhance", check=False)
    assert result.returncode == 1
    assert "g3.fa" in result.stderr and "--agc" in result.stderr
    assert result.stdout == ""


@pytest.mark.skipif(shutil.which("agc") is None, reason="agc not on PATH")
def test_agc_gives_the_same_result(tmp_path, runner):
    pan = pangenome(tmp_path, runner, duplicate=True)
    direct = extract(runner, pan, *Q, "--enhance")
    fastas = sorted(map(str, tmp_path.glob("*.fa")))
    archive = tmp_path / "x.agc"
    subprocess.run(["agc", "create", "-o", str(archive), *fastas], check=True, capture_output=True)
    for fa in fastas:
        (tmp_path / fa).unlink()
    assert extract(runner, pan, *Q, "--enhance", "--agc", str(archive)).rows == direct.rows

    partial = tmp_path / "partial.agc"
    for i in range(4):
        out = subprocess.run(["agc", "getset", str(archive), f"g{i}"], check=True, capture_output=True, text=True)
        (tmp_path / f"g{i}.fa").write_text(out.stdout)
    subprocess.run(["agc", "create", "-o", str(partial), *fastas[:4]], check=True, capture_output=True)
    result = extract(runner, pan, *Q, "--enhance", "--agc", str(partial), check=False)
    assert result.returncode == 1
    assert "c4" in result.stderr and "use -x" in result.stderr


@pytest.mark.parametrize(
    "flags",
    [["--enhance", "--internal"], ["--omit-outliers"], ["--rounds", "2"], ["--enhance", "--rounds", "0"]],
)
def test_bad_flag_combinations(tmp_path, runner, flags):
    pan = pangenome(tmp_path, runner)
    assert extract(runner, pan, *Q, *flags, check=False).returncode == 2


####### Gap choice and stopping rules, with the local search stubbed out #######

LAYOUT = refine.Layout(["a.fa", "b.fa"], [["a"], ["b"]], [[10_000], [10_000]])


def same(*starts, length=20):
    return make_mums([(length, [s, s], [True, True]) for s in starts])


def run_refine(monkeypatch, mums, coords, results, **kw):
    """Run refine() with enhance_gap returning ``results`` in turn; reports the gaps searched."""
    results = iter(results)
    searched = []

    def fetch(layout, intervals):
        searched.append(intervals[0][1:])
        return {i: "A" * (end - start) for i, (_, start, end) in intervals.items()}

    monkeypatch.setattr(refine, "enhance_gap", lambda payloads, k: next(results))
    return refine.refine(mums, coords, 0, [0, 1], LAYOUT, fetch, **kw), searched


def test_only_gaps_with_a_loose_edge_are_searched(monkeypatch):
    mums = same(100, 500, 900, 1300, 1700)
    result, searched = run_refine(monkeypatch, mums, (300, 1500), [same(290), same(1490)])
    assert searched == [(120, 500), (1320, 1700)]
    assert result.margins == (0, 0)
    assert result.intervals == [(300, 1501)] * 2

    _, searched = run_refine(monkeypatch, mums, (300, 1310), [same(290)])
    assert searched == [(120, 500)]


def test_one_side_can_improve_alone(monkeypatch):
    result, _ = run_refine(monkeypatch, same(100, 500, 900), (300, 700), [same(290), None])
    assert result.margins == (0, 200)
    assert result.intervals == [(300, 900)] * 2


def test_rounds_continue_until_exact(monkeypatch):
    results = [same(200, 700), same(250, 600), same(290, 490)]
    result, searched = run_refine(monkeypatch, same(100, 900), (300, 500), results, rounds=10)
    assert searched == [(120, 900), (220, 700), (270, 600)]
    assert result.margins == (0, 0) and "exact" in result.reason


def test_default_is_one_round(monkeypatch):
    result, searched = run_refine(monkeypatch, same(100, 900), (300, 500), [same(200, 700)])
    assert len(searched) == 1
    assert result.intervals == [(200, 700)] * 2


@pytest.mark.parametrize("second", [None, same(100)[:0], same(400, 450)])
def test_stops_when_nothing_closer_is_found(monkeypatch, second):
    """No MUMs, an empty set, or only MUMs inside the query, which bound neither edge."""
    results = [same(200, 700), second]
    result, searched = run_refine(monkeypatch, same(100, 900), (300, 500), results, rounds=10)
    assert len(searched) == 2
    assert result.intervals == [(200, 700)] * 2
    assert "stopped improving" in result.reason


@pytest.mark.parametrize(
    "left,right,broken",
    [
        ((290, True), (490, True), False),
        ((490, False), (290, False), False),  # whole region inverted
        ((400, False), (490, True), True),
        ((290, False), (490, False), True),  # same strand, wrong order
        ((490, True), (290, True), True),
    ],
)
def test_rearrangement_between_anchors_is_reported(monkeypatch, left, right, broken):
    local = make_mums([(20, [290, left[0]], [True, left[1]]), (20, [490, right[0]], [True, right[1]])])
    result, _ = run_refine(monkeypatch, same(100, 900), (300, 500), [local])
    assert result.breakpoints == ([1] if broken else [])


def test_no_improvement_returns_none(monkeypatch):
    result, _ = run_refine(monkeypatch, same(100, 900), (300, 500), [None], rounds=3)
    assert result.intervals is None and result.margins == (181, 400)


def test_failed_search_gives_up_no_genomes(monkeypatch):
    """A genome with nothing to search is only dropped if dropping it helped."""
    layout = refine.Layout([f"{c}.fa" for c in "abc"], [[c] for c in "abc"], [[10_000]] * 3)
    mums = make_mums([(20, [100, 100, 100], [True] * 3), (20, [900, 900, 120], [True] * 3)])
    fetch = lambda layout, ivs: {i: "A" * 10 for i in ivs}
    for found, omitted in [(None, []), (make_mums([(20, [290, 290, -1], [True] * 3)]), [2])]:
        monkeypatch.setattr(refine, "enhance_gap", lambda payloads, k: found)
        result = refine.refine(mums, (300, 500), 0, [0, 1, 2], layout, fetch, max_omit=1)
        assert result.omitted == omitted
        assert (result.intervals is None) == (found is None)
    assert result.intervals[2] is None
    blocked = refine.refine(mums, (300, 500), 0, [0, 1, 2], layout, fetch, max_omit=0)
    assert blocked.intervals is None
