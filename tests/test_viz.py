"""Smoke / unit tests for shredtools.viz (mumemto>=1.5.0 helpers)."""

from __future__ import annotations

import importlib

import numpy as np
import pytest

from shredtools import viz


def test_viz_module_imports_with_pythonpath():
    """Importing shredtools.viz must succeed when mumemto 1.5+ is on PYTHONPATH."""
    mod = importlib.import_module("shredtools.viz")
    assert hasattr(mod, "main")
    assert hasattr(mod, "run_enhanced")
    assert hasattr(mod, "run_extract_remake")
    assert hasattr(mod, "run_shred_remake")
    assert hasattr(mod, "make_synteny_figure")


def test_mumemto_viz_helpers_available():
    api = viz._require_mumemto_viz()
    assert callable(api["build_synteny_polygons"])
    assert callable(api["draw_synteny"])
    assert callable(api["add_interval_overlays"])


def test_cli_lists_viz(runner):
    result = runner.run_ok("-h")
    assert "viz" in result.stdout


def test_viz_help(runner):
    result = runner.run("viz", "-h", check=False)
    # argparse -h exits 0
    assert result.returncode == 0
    assert "enhanced" in result.stdout
    assert "extract-remake" in result.stdout
    assert "shred-remake" in result.stdout


def test_viz_mode_helps(runner):
    for mode in ("enhanced", "extract-remake", "shred-remake"):
        result = runner.run("viz", mode, "-h", check=False)
        assert result.returncode == 0, result.stderr
        assert "usage:" in result.stdout.lower() or "Usage:" in result.stdout


def test_parse_bed_intervals(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text("chr1\t10\t20\t/path/a.fa\nchr2\t0\t5\t/path/b.fa\n")
    rows = viz.parse_bed_intervals(str(bed))
    assert rows == [
        ("chr1", 10, 20, "/path/a.fa"),
        ("chr2", 0, 5, "/path/b.fa"),
    ]


def test_resolve_mum_and_lengths(tmp_path):
    mum = tmp_path / "demo.mums"
    lens = tmp_path / "demo.lengths"
    mum.write_text("")
    lens.write_text("1\t/a.fa\n")
    m, l, prefix = viz.resolve_mum_and_lengths(str(mum), None, None)
    assert m == str(mum)
    assert l == str(lens)
    assert prefix.endswith("demo")


def test_build_synteny_polygons_smoke():
    """Tiny synthetic MUMs → polygons via mumemto library API."""
    api = viz._require_mumemto_viz()
    MUMdata = api["MUMdata"]
    lengths = np.array([10, 10], dtype=np.uint32)
    starts = np.array([[0, 0], [20, 25]], dtype=np.int64)
    strands = np.ones((2, 2), dtype=bool)
    mums = MUMdata.from_arrays(lengths, starts, strands)
    polys, colors = api["build_synteny_polygons"](
        mums, collinear=False, keep_partials="drop"
    )
    assert len(polys) == len(colors) > 0


def test_add_interval_overlays_smoke():
    pytest.importorskip("matplotlib")
    from matplotlib import pyplot as plt

    api = viz._require_mumemto_viz()
    fig, ax = plt.subplots()
    ax.set_ylim(1.25, -0.25)  # inverted like draw_synteny
    artists = api["add_interval_overlays"](
        ax,
        np.array([[0, 100], [10, 110], [5, 105]], dtype=np.int64),
        connected=True,
        scope="per_genome",
    )
    assert artists
    plt.close(fig)
