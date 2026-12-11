"""Unit tests for O(n) enhance merge (merge_mumdatas)."""

from __future__ import annotations

import time

import numpy as np
import pytest

import mumemto.utils as mutils
from shredtools.enhance import merge_mumdatas


def _piece(n_mums: int, n_seqs: int, start0: int) -> mutils.MUMdata:
    lengths = np.full(n_mums, 10, dtype=np.uint32)
    starts = np.zeros((n_mums, n_seqs), dtype=np.int64)
    starts[:, 0] = np.arange(start0, start0 + n_mums, dtype=np.int64)
    strands = np.ones((n_mums, n_seqs), dtype=bool)
    return mutils.MUMdata.from_arrays(lengths, starts, strands)


def test_merge_mumdatas_matches_repeated_add():
    base = _piece(5, 3, 0)
    parts = [_piece(2, 3, 100 + 10 * i) for i in range(20)]
    # Include empties / None like the enhance worker can return
    mixed = [base, None, parts[0], _piece(0, 3, 0), *parts[1:]]

    merged = merge_mumdatas(mixed)

    quadratic = base.copy()
    for p in mixed[1:]:
        if p is None or len(p) == 0:
            continue
        quadratic = quadratic + p

    assert len(merged) == len(quadratic)
    np.testing.assert_array_equal(merged.lengths, quadratic.lengths)
    np.testing.assert_array_equal(merged.starts, quadratic.starts)
    np.testing.assert_array_equal(merged.strands, quadratic.strands)


def test_merge_mumdatas_single_returns_copy():
    base = _piece(4, 2, 50)
    out = merge_mumdatas([base])
    assert len(out) == 4
    assert out is not base
    np.testing.assert_array_equal(out.starts, base.starts)
    out.starts[0, 0] = -999
    assert base.starts[0, 0] != -999


def test_merge_mumdatas_rejects_all_empty():
    with pytest.raises(ValueError, match="no non-empty"):
        merge_mumdatas([None, _piece(0, 2, 0)])


def test_merge_mumdatas_faster_than_quadratic_add():
    """Many small pieces: one-shot merge should dominate repeated __add__."""
    n_parts = 400
    parts = [_piece(25, 4, i * 25) for i in range(n_parts)]

    t0 = time.perf_counter()
    merged = merge_mumdatas(parts)
    t_merge = time.perf_counter() - t0

    t0 = time.perf_counter()
    quadratic = parts[0].copy()
    for p in parts[1:]:
        quadratic = quadratic + p
    t_add = time.perf_counter() - t0

    assert len(merged) == len(quadratic) == n_parts * 25
    np.testing.assert_array_equal(merged.lengths, quadratic.lengths)
    # Allow some noise on tiny machines, but expect a clear win
    assert t_merge < t_add, f"merge={t_merge:.4f}s add={t_add:.4f}s"
    # Stronger check when the quadratic path is measurably slow
    if t_add > 0.05:
        assert t_merge * 5 < t_add, f"merge={t_merge:.4f}s add={t_add:.4f}s"


def test_enhance_gap_matches_stay_inside_the_gap():
    """Sequences sharing their last bases: matches must not run past the end of the gap."""
    import random

    from shredtools.enhance import enhance_gap

    rng = random.Random(3)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    core, tail = dna(100), dna(200)
    seqs = [dna(50) + core + dna(1) + tail, dna(70) + core + dna(3) + tail]
    offsets = [1000, 5000]
    mums = enhance_gap([(offsets[0], seqs[0]), None, (offsets[1], seqs[1])], 20)
    assert len(mums) == 2
    for length, starts in zip(mums.lengths, mums.starts):
        a, b = int(starts[0]) - offsets[0], int(starts[2]) - offsets[1]
        assert starts[1] == -1
        assert b + length <= len(seqs[1])
        assert seqs[0][a : a + int(length)] == seqs[1][b : b + int(length)]
    assert int(mums.starts[-1, 0] + mums.lengths[-1]) == offsets[0] + len(seqs[0])
