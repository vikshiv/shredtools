# **shredtools**: pangenome coordinates from multi-MUMs

<img src="logo/shredtools_logo.png" alt="Shredtools logo" width="130" align="right"/>

Shredtools is a toolkit for querying a pangenome using multi-MUMs computed by [Mumemto](https://github.com/vikshiv/mumemto). It takes in a set of multi-MUMs (`.bumbl)`, builds an index (`.bumbl.bi`) for fast lookup, and enables operations like extracting syntenic regions across the pangenome, slicing a set of assemblies into smaller subunits (shreds), and refining the multiple alignment by finding more exact matches recursively.

Shredtools expects a set of multi-MUMs in a `.bumbl` file (use `mumemto -b` or `mumemto convert`) and a corresponding `.lengths`. See [Mumemto](https://github.com/vikshiv/mumemto) for details on file formats.

**Browser:** try the `shredtools` extract web app at [https://vikshiv.github.io/shredtools/](https://vikshiv.github.io/shredtools/)

**Preprint:** [https://www.biorxiv.org/content/biorxiv/early/2026/07/08/2026.07.03.736354.full.pdf](https://www.biorxiv.org/content/biorxiv/early/2026/07/08/2026.07.03.736354.full.pdf)

---



## Installation



### Conda (recommended)

Requires [mumemto](https://github.com/vikshiv/mumemto) at runtime. The Bioconda package installs both shredtools and mumemto. Python 3.10–3.13 (mumemto requires `>=3.10`; shredtools itself is `>=3.9`). Installs all dependencies.

```bash
conda create -n shredtools_env python=3.10
conda activate shredtools_env
conda install -c conda-forge -c bioconda shredtools
shredtools -h
```



### From source (development)

```bash
git clone https://github.com/vikshiv/shredtools.git
cd shredtools
pip install -e .
shredtools -h
```

Install [mumemto](https://github.com/vikshiv/mumemto) `>=1.3.4` separately (Bioconda, or `git clone` + `pip install .` from source).

You can also run `python -m shredtools`.

**Dependencies:** `numpy`, `pysam`, `tqdm`, and `mumemto >=1.3.4`

**Optional:** `matplotlib` (for `extract --plot` / `--plot-full`; included in the Bioconda package); `.fai` indexes beside reference FASTAs, or the `agc` tool (`fasta --agc`) for sequence extraction (can be installed via bioconda).

**System:** Linux or macOS; Conda installs work with Python 3.10–3.13. Tested on macOS and Linux with Python 3.10. Typical install time: ~5 seconds on a macbook pro.

---



## Quick start

After running mumemto on a collection of assemblies (e.g. `mumemto assemblies/*.fa -o pangenome -b`), build an index and extract a region:

```bash
# Prepare .bumbl for indexing (sort and compute collinear blocks to filter out non-coordinate system MUMs)
shredtools filter pangenome.bumbl -o pangenome_sorted.bumbl

# Build .bumbl.bi (default: multi-index)
shredtools index --multi pangenome_sorted.bumbl -v

# Extract syntenic regions, then fetch FASTA
shredtools extract pangenome_sorted.bumbl -s 0 -r chr1:1000000-2000000 -o regions/prefix -l pangenome.lengths
shredtools fasta regions/prefix.bed -o fasta_out/
```

> [!TIP]  
> You can overwrite the original `bumbl` file with `-i`

For a real example on pre-built HPRC data, see [More examples](#more-examples).

---



## Getting started



### Index a `.bumbl` file

`extract` and `subset` on a `.bumbl` input require a `.bumbl.bi` index alongside it. The index maps genomic bins to row ranges in the `.bumbl` file so only subsets of MUMs are loaded at a time. For remote queries, `.bumbl`, `.bumbl.bi`, and `.lengths` can all be HTTP(S) URLs when co-hosted in the same directory (auto-detected from the `.bumbl` path). The `.bumbl` and `.bumbl.bi` files require byte-range HTTP support; `.lengths` is fetched with a plain GET.

**Prerequisites**

The input `bumbl` file should be pre-processed before indexing. `shredtools filter` (default mode) can both sort and filter for collinear multi-MUMs in a single command. For completeness, the following prerequisites are required prior to indexing:

1. **Sorted rows.** MUM rows must be sorted by position in one of the sequences. Use `shredtools sort`.
2. **Optional filter.** `shredtools filter` keeps only MUMs that belong to collinear blocks, which form the coordinate system and filters out potentially spurious matches. Use `shredtools filter --partial` to drop partial MUMs (any start == `-1`) without collinear-block filtering.

```bash
# achieves both pre-processing steps in one command, in place
shredtools filter -i pangenome.bumbl

# split into two steps:
shredtools sort pangenome.bumbl -s 0 -o pangenome.sorted.bumbl
shredtools filter -i pangenome.sorted.bumbl
# optional; use -o explicitly
```

**Build the index**
There are two index types. A single-index is based on one reference assembly and can handle queries with respect to regions in the reference coordinates. A multi-index is a slightly larger index that can accept queries of any region from any assembly.

```bash
shredtools index pangenome.coll.bumbl --multi # multi-index
shredtools index pangenome.coll.bumbl -s 0 --single # single-index
```


| Flag                   | Default             | Description                                                           |
| ---------------------- | ------------------- | --------------------------------------------------------------------- |
| `-s` / `--seq-idx`     | `0`                 | Reference assembly for single-index                                   |
| `--multi` / `--single` | `--multi` (default) | Multi-index: per-sequence bins (used by `extract` and `subset`)       |
| `-w` / `--bin-width`   | `1000000`           | Genomic bin width (bp) (large = smaller index, more memory per query) |
| `-o` / `--output`      | `<bumbl>.bi`        | Output path                                                           |
| `-v` / `--verbose`     | off                 | Progress on stderr                                                    |


> [!WARNING]
> A `.bumbl.bi` file is a binary index corresponding to an associated `.bumbl` **row order**. If the order of the `.bumbl` file changes (such as running `shredtools sort`), then the index is invalid and needs to be re-generated. 

For the full index specifications, see **[bumbl_index/bumbl_index.md](bumbl_index/bumbl_index.md)**.

### Subset MUM rows in a region

With a `.bumbl.bi` index, `subset` loads only the multi-MUM rows overlapping a query interval on one assembly (same `-s` / `-r` as `extract`). Writes `.mums` to stdout by default, or `.bumbl` with `-o`. The input `.bumbl`, index (`-b`), and lengths (`-l`) can be local paths or HTTP(S) URLs; when all three are co-hosted, only the `.bumbl` URL is required.

```bash
shredtools subset pangenome.coll.bumbl -s 0 -r chr1:1000000-2000000 -l pangenome.lengths > region.mums
shredtools subset pangenome.coll.bumbl -s 0 -r chr1:1000000-2000000 -o region.bumbl

# Remote .bumbl only (auto-detects .bumbl.bi and .lengths in the same directory)
shredtools subset https://url/to/pangenome.bumbl -s 0 -r chr1:1-1000
```

---



### Extract homologous regions

Given a query interval on one pangenome sequence, `extract` finds the bounding multi-MUMs and reports the syntenic interval on each selected genome as BED. Input files can be remote URLs (see the [Index Zone](https://benlangmead.github.io/aws-indexes/mumemto) for pre-built indexes over HPRC2).

**Required inputs**


| File                 | Description                                                                                 |
| -------------------- | ------------------------------------------------------------------------------------------- |
| `pangenome.bumbl`    | Positional argument; local path or HTTP(S) URL                                              |
| `pangenome.bumbl.bi` | Default: `<mum_file>.bi`, or `-b`; local path or HTTP(S) URL                                |
| `pangenome.lengths`  | Default: `<stem>.lengths`, or `-l`; local path or HTTP(S) URL (mumemto multilengths format) |


**Region format.** `--range` is **contig-local** on the sequence named by `-s`: `contig:start-end` (e.g. `chr1:1000000-2000000`).

```bash
shredtools extract pangenome.coll.bumbl \
  -s 0 \
  -r chr1:1000000-2000000 \
  -o regions/prefix \
  -l pangenome.lengths
```


| Flag               | Required | Description                                                            |
| ------------------ | -------- | ---------------------------------------------------------------------- |
| `-s` / `--seq-idx` | yes      | Pangenome column that defines the query coordinate system              |
| `-r` / `--range`   | yes      | `contig:start-end` on that sequence                                    |
| `-o` / `--output`  | no       | Output prefix → `<prefix>.bed`; writes to stdout if omitted            |
| `--plot`           | no       | Write `<prefix>_extract_synteny.pdf` (requires `-o`, needs matplotlib) |


> [!TIP]
> A `lengths` file or `bumbl.bi` index can be passed in with `-l` or `-b` respectively, if not automatically detected with the same input prefix.

### Tighten loose bounds (`--enhance`)

Large margins mean the query is far from the nearest multi-MUMs, usually because its sequence is duplicated elsewhere (so it is not unique genome-wide) or missing from a few genomes. `--enhance` reruns Mumemto on only the gap(s) between multi-MUMs that hold a query edge, where a match just has to be unique within the gap, and reports the refined intervals in the original genome coordinates.

```bash
# IGKV6-21 in 15 T2T human genomes
shredtools extract hprc_t2t.bumbl -s 0 -r CHM13#0#chr2:89168754-89169041 \
  --enhance --omit-outliers -o igkv6-21
```

```
left margin: 326982
right margin: 74148
enhance: round 1: margins 326982/74148 -> 0/0
enhanced left margin: 0
enhanced right margin: 0
enhance: stopped because bounds are exact
enhance: omitted 1 genome(s), original interval kept:
  12 (HG002.pat.fa)
```

With `--enhance` the BED has a fifth column: `refined`, `omitted` (left out of the search; original interval kept) or `original` (nothing closer was found, so every row is the plain `extract` result).


| Flag                    | Default | Description                                                                                                       |
| ----------------------- | ------- | ----------------------------------------------------------------------------------------------------------------- |
| `--omit-outliers [MAX]` | off     | If bounds stay loose, leave out up to `MAX` (10) genomes with an unusually short gap, shortest first, as few as needed |
| `--rounds`              | `1`     | Maximum rounds; stops early when bounds are exact or stop improving                                               |
| `--min-match-len`       | `20`    | Minimum local MUM length                                                                                          |
| `--max-bases`           | `1e9`   | Skip a gap that needs more sequence than this, summed over genomes                                                 |
| `--agc`                 | none    | Read sequence from an AGC archive instead of the FASTA paths in the `.lengths` file                                |


The sequences must be available locally. If the paths in the `.lengths` file are not valid on your system, pass a corrected copy with `-l` or use `--agc`. To leave out particular genomes yourself, list the ones to keep with `-x`.

### More examples

```bash
# BED to stdout; only genomes 0, 1, 2
shredtools extract pangenome.coll.bumbl -s 0 -r chr1:1-50000 -x 0 1 2

# With synteny plot
shredtools extract pangenome.coll.bumbl -s 0 -r chr1:1000000-2000000 \
  -o regions/prefix -l pangenome.lengths --plot

# Demo: BRCA1 (CHM13) on pre-built HPRCv2 index (~1 s; writes brca1.bed)
# .bumbl.bi is auto-detected; lengths must be passed explicitly for this index
shredtools extract https://genome-idx.s3.amazonaws.com/mumemto/hprc/hprcv2_enhanced_merged.bumbl \
  -l https://genome-idx.s3.amazonaws.com/mumemto/hprc/hprcv2.lengths \
  -s 0 -r CHM13#0#chr17:43902856-43983996 -o brca1
```

Expected output: `brca1.bed` — one BED line per assembly (`contig start end path`); stderr may report left/right margins.

When the query interval does not align exactly to MUM boundaries, `extract` prints `left margin` and/or `right margin` on stderr (distance in bp from the query edge to the enclosing MUM). This serves as a guide for the bounding region around the extracted regions. By default anchors are the nearest MUMs *outside* the query (margins ≥ 0). Pass `--internal` to anchor on the nearest MUMs fully inside the query instead; margins are then ≤ 0 (how far the internal anchors sit inward from the query edges).

**BED output format**

Four tab-separated columns (0-based start, exclusive end):

```
contig    start    end    /path/to/sequence.fa
```

Paths come from the `.lengths` file. `--enhance` adds a fifth column (see [above](#tighten-loose-bounds---enhance)).

**Fetch sequences**

You can extract the FASTA sequences of extracted regions using `shredtools fasta`. If the pangenome is compressed with an AGC archive (see [AGC](https://github.com/refresh-bio/agc)), you can provide it via the `--agc` option to fetch sequences directly from the archive.

```bash
shredtools fasta regions/prefix.bed -o fasta_out/
# or from an AGC archive:
shredtools fasta regions/prefix.bed -o fasta_out/ --agc archive.agc -t 8
```

---



## Other commands


| Command              | Description                                             |
| -------------------- | ------------------------------------------------------- |
| `shredtools shred`   | Vertically slice a pangenome into syntenic strips (BED) |
| `shredtools sort`    | Sort a `.bumbl` by position in an assembly              |
| `shredtools filter`  | Keep collinear-block MUMs, or drop partials (`--partial`) |
| `shredtools index`   | Build a `.bumbl.bi` index for interval queries          |
| `shredtools extract` | Extract syntenic regions from a query interval (BED)    |
| `shredtools subset`  | Subset multi-MUM rows overlapping a query region        |
| `shredtools fasta`   | Fetch FASTA sequences for an extract/shred BED          |
| `shredtools enhance` | Fill gaps between collinear MUMs with local mumemto     |
| `shredtools stats`   | Print MUM file metadata and associated sidecar paths    |


Run `shredtools <command> -h` for full options.

---



## Getting help

If you run into issues or have questions, open a GitHub issue on this repository or reach out to vs632 [at] cam.ac.uk.