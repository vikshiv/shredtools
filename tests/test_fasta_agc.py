"""fasta --agc must return the same records as reading the FASTA files directly."""

from __future__ import annotations

import random
import shutil
import subprocess

import pysam
import pytest

from shredtools.extract_fastas import region_to_interval


def test_region_to_interval_is_zero_based_inclusive():
    assert region_to_interval("c", 0, 10) == "c:0-9"
    with pytest.raises(ValueError):
        region_to_interval("c", 5, 5)


@pytest.mark.skipif(shutil.which("agc") is None, reason="agc not on PATH")
@pytest.mark.parametrize("flags", [[], ["--multi-fasta"]])
def test_agc_matches_fasta(runner, tmp_path, flags):
    rng = random.Random(0)
    paths = []
    for name in "ab":
        path = tmp_path / f"{name}.fa"
        path.write_text(f">{name}1\n{''.join(rng.choices('ACGT', k=5000))}\n")
        pysam.faidx(str(path))
        paths.append(path)
    archive = tmp_path / "x.agc"
    subprocess.run(["agc", "create", "-o", str(archive), *map(str, paths)], check=True, capture_output=True)
    bed = tmp_path / "r.bed"
    bed.write_text("".join(f"{p.stem}1\t{s}\t{e}\t{p}\n" for p, (s, e) in zip(paths, [(0, 120), (900, 5000)])))

    runner.run_ok("fasta", str(bed), "-o", str(tmp_path / "direct"), *flags)
    runner.run_ok("fasta", str(bed), "-o", str(tmp_path / "agc"), "--agc", str(archive), *flags)
    direct = sorted((tmp_path / "direct").iterdir())
    assert direct
    for f in direct:
        with pysam.FastxFile(str(f)) as a, pysam.FastxFile(str(tmp_path / "agc" / f.name)) as b:
            assert [(r.name, r.sequence) for r in a] == [(r.name, r.sequence) for r in b]
