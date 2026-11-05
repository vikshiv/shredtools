# Vendored from shredtools/utils.py (index + range I/O for Pyodide / static hosting).
# Keep in sync with shredtools/utils.py (_BUMBL_RANGE_HELPERS_VERSION) and
# shredtools/extract_from_mums.py (get_mum_ranges_flanks, find_target_region margins).
# HPRCv2 uses a multi-index only (FORMAT=1); single-index parsing is omitted.
_BUMBL_RANGE_HELPERS_VERSION = 2
#
# To avoid a slow Pyodide micropip install, this file also includes a tiny subset
# of `mumemto.utils` needed by this browser:
# - multilengths parsing (`get_sequence_lengths`, `get_contig_names`)
# - a minimal `MUMdata` container (row indexing)

from dataclasses import dataclass
from array import array
from bisect import bisect_right
import os
import struct
import sys
from typing import Protocol


def _nonempty_lines(text: str):
    for ln in text.splitlines():
        s = ln.strip()
        if s:
            yield s


def get_sequence_lengths_from_text(text: str, multilengths=False, *, label="<lengths>"):
    """Parse simple or multilengths format from in-memory text (same rules as mumemto file parsers)."""
    lines = list(_nonempty_lines(text))
    if not lines:
        raise ValueError(f"Empty lengths: {label}")

    def get_lengths_simple():
        return [int(l.split()[1]) for l in lines]

    def get_multilengths_parsed():
        offset = []
        cur_offset = []
        for l in lines:
            parts = l.split()
            if parts[1] == "*":
                if cur_offset:
                    offset.append(cur_offset)
                cur_offset = []
                continue
            cur_offset.append(int(parts[2]))
        offset.append(cur_offset)
        return offset

    first = lines[0].split()
    simple = not (len(first) > 1 and first[1] == "*")
    if simple and multilengths:
        raise ValueError("Multi-FASTA lengths not available in ", label)
    if not simple:
        offsets = get_multilengths_parsed()
        return offsets if multilengths else [sum(o) for o in offsets]
    return get_lengths_simple()


def get_contig_names_from_text(text: str, *, label="<lengths>"):
    """Multilengths contig names from in-memory text."""
    names = []
    cur_name = []
    first_line = True
    for raw in _nonempty_lines(text):
        parts = raw.split()
        if first_line and parts[1] != "*":
            raise ValueError("Lengths file must be formatted as multilengths.")
        first_line = False
        if parts[1] == "*":
            if cur_name:
                names.append(cur_name)
            cur_name = []
            continue
        cur_name.append(parts[1])
    names.append(cur_name)
    return names


# Strip sequence-file suffixes from assembly labels (order matters: compound first).
_ASSEMBLY_EXTS = (
    ".fasta.gz",
    ".fastq.gz",
    ".fa.gz",
    ".fna.gz",
    ".fq.gz",
    ".fasta.bz2",
    ".fa.bz2",
    ".fna.bz2",
    ".fasta.xz",
    ".fa.xz",
    ".fna.xz",
    ".fasta",
    ".fastq",
    ".fna",
    ".fa",
    ".fq",
)


def clean_assembly_label(name: str) -> str:
    """Basename of a path/label with standard sequence extensions removed."""
    s = str(name or "").strip()
    if not s:
        return s
    base = s.rsplit("/", 1)[-1].rsplit("\\", 1)[-1]
    lower = base.lower()
    for ext in _ASSEMBLY_EXTS:
        if lower.endswith(ext):
            return base[: -len(ext)]
    return base


def get_assembly_names_from_text(text: str, *, label="<lengths>"):
    """
    Assembly labels from multilengths ``*`` header lines (column 0).

    Supports both ``asm *`` and ``/path/to/asm.fa.gz * 12345`` styles.
    Returns cleaned basenames (no directory / sequence extensions).
    """
    names = []
    first_line = True
    for raw in _nonempty_lines(text):
        parts = raw.split()
        if len(parts) < 2:
            continue
        if first_line and parts[1] != "*":
            raise ValueError("Lengths file must be formatted as multilengths.")
        first_line = False
        if parts[1] == "*":
            names.append(clean_assembly_label(parts[0]))
    if not names:
        raise ValueError(f"No assembly headers found in lengths: {label}")
    return names


def get_sequence_lengths(lengths_file, multilengths=False):
    # Copied from https://github.com/vikshiv/mumemto/blob/main/mumemto/utils.py
    try:
        with open(lengths_file, "r", encoding="utf-8", errors="replace") as f:
            body = f.read()
    except FileNotFoundError:
        raise FileNotFoundError(f"File {lengths_file} not found.") from None
    return get_sequence_lengths_from_text(body, multilengths=multilengths, label=lengths_file)


def get_contig_names(lengths_file):
    """
    Copied from https://github.com/vikshiv/mumemto/blob/main/mumemto/utils.py

    Get contig names from a multilengths file.
    Returns a list of lists where each inner list contains the contig names for one sequence.

    Args:
        lengths_file: Path to the lengths file in multilengths format

    Returns:
        List of lists where names[i] is the list of contig names for sequence i
    """
    with open(lengths_file, "r", encoding="utf-8", errors="replace") as f:
        body = f.read()
    return get_contig_names_from_text(body, label=lengths_file)


@dataclass(frozen=True, slots=True)
class _MUMRow:
    length: int
    starts: list[int]
    strands: list[bool]


@dataclass(slots=True)
class MUMdata:
    """
    Minimal MUM container for the browser (pure Python, no numpy).

    Storage is row-major:
    - lengths[i] is uint32 length
    - starts[(i*n_seqs)+j] is int64 start for seq j
    - strands[(i*n_seqs)+j] is 0/1
    """

    n_seqs: int
    lengths: array  # 'I'
    starts: array  # 'q'
    strands: bytearray  # 0/1 per entry, length = n_mums*n_seqs

    @property
    def num_mums(self) -> int:
        return len(self.lengths)

    @property
    def num_seqs(self) -> int:
        return int(self.n_seqs)

    @classmethod
    def empty(cls, n_seqs: int):
        return cls(int(n_seqs), array("I"), array("q"), bytearray())

    def start(self, i: int, j: int) -> int:
        return int(self.starts[i * self.n_seqs + j])

    def strand(self, i: int, j: int) -> bool:
        return bool(self.strands[i * self.n_seqs + j])

    def starts_col(self, j: int) -> list[int]:
        n = self.num_mums
        ns = self.n_seqs
        base = int(j)
        return [int(self.starts[i * ns + base]) for i in range(n)]

    def __getitem__(self, idx):
        if isinstance(idx, int):
            i = int(idx)
            ns = self.n_seqs
            s0 = i * ns
            starts = [int(self.starts[s0 + j]) for j in range(ns)]
            strands = [bool(self.strands[s0 + j]) for j in range(ns)]
            return _MUMRow(length=int(self.lengths[i]), starts=starts, strands=strands)
        raise TypeError("Only integer row indexing is supported in this minimal MUMdata.")

    def __iter__(self):
        for i in range(self.num_mums):
            row = self[i]
            yield row.length, row.starts, row.strands

    def slice_rows(self, i0: int, i1: int, seq_cols: list[int]) -> "MUMdata":
        """
        Copy rows ``i0`` through ``i1`` inclusive, keeping only columns ``seq_cols``.
        Column ``k`` in the result maps to source column ``seq_cols[k]``.
        """
        i0, i1 = int(i0), int(i1)
        if i0 > i1:
            raise ValueError(f"slice_rows: i0 ({i0}) > i1 ({i1})")
        seq_cols = [int(c) for c in seq_cols]
        n_out = len(seq_cols)
        n_rows = i1 - i0 + 1
        out_lengths = array("I")
        out_starts = array("q")
        out_strands = bytearray()
        src_ns = self.n_seqs
        for i in range(i0, i1 + 1):
            out_lengths.append(int(self.lengths[i]))
            s0 = i * src_ns
            for j in seq_cols:
                out_starts.append(int(self.starts[s0 + j]))
                out_strands.append(1 if self.strands[s0 + j] else 0)
        return MUMdata(n_out, out_lengths, out_starts, out_strands)

    def offset_starts_col(self, col: int, delta: int) -> None:
        """Subtract ``delta`` from start coordinate in column ``col`` for every row."""
        ns = self.n_seqs
        c = int(col)
        for i in range(self.num_mums):
            idx = i * ns + c
            x = int(self.starts[idx])
            if x != -1:
                self.starts[idx] = x - int(delta)

_U64 = struct.Struct("<Q")
_HEADER_MAGIC = b"bumblbi"
_HEADER_SIZE = 4


def _array_from_bytes(typecode: str, b: bytes) -> array:
    a = array(typecode)
    a.frombytes(b)
    # Ensure little-endian interpretation.
    if sys.byteorder != "little":
        a.byteswap()
    return a


def _parse_bins_arg(bins):
    if type(bins) == int:
        return bins, bins
    if isinstance(bins, (tuple, list)) and len(bins) == 2:
        return int(bins[0]), int(bins[1])
    raise ValueError("Invalid type for bins. Must be int or (start, end).")


def _parse_header_word(header_word):
    raw = int(header_word).to_bytes(8, "little")
    if raw[:7] != _HEADER_MAGIC:
        raise AssertionError("invalid bumbl index header")
    return raw[7]


@dataclass(frozen=True, slots=True)
class BumblMultiIndex:
    """In-memory view of one document (one seq_idx) inside a multi-index."""

    src: str
    seq_idx: int
    bin_width: int
    num_seqs: int
    bin_num: int
    max_bin: int  # largest valid bin index: bin_num - 1
    span_min: array  # 'Q', length bin_num — per-bin min start on this seq (UINT64_MAX if empty)
    span_max: array  # 'Q', length bin_num — per-bin max end on this seq (0 if empty)
    boundaries: array  # 'Q' byte offsets
    range_set_base: int  # absolute byte offset of the ranges section start

    async def get_bins(self, bins):
        bin_start, bin_end = _parse_bins_arg(bins)
        bin_num = int(self.bin_num)
        if not (0 <= bin_start <= bin_end < bin_num):
            raise AssertionError("invalid bin")

        off0 = int(self.boundaries[bin_start])
        off1 = int(self.boundaries[bin_end + 1])
        if off1 < off0:
            raise AssertionError("corrupt index (bin offsets)")
        if (off0 % 16) != 0 or (off1 % 16) != 0:
            raise AssertionError("corrupt index (bin offsets not multiple of 2*u64)")
        if off1 == off0:
            return []

        # Fetch only the needed range bytes for these bins.
        reader = _open_reader(self.src)
        if not isinstance(reader, _UrlReader):
            # Keep the browser app URL-only; local file support can be added if needed.
            raise RuntimeError("BumblMultiIndex.get_bins requires a URL src in this app")
        raw = await reader.read_at(self.range_set_base + off0, off1 - off0)
        u64s = _array_from_bytes("Q", raw)
        if (len(u64s) % 2) != 0:
            raise AssertionError("corrupt index (range pairs)")
        out = []
        for i in range(0, len(u64s), 2):
            out.append((int(u64s[i]), int(u64s[i + 1])))
        return out

    def bin_is_empty(self, b: int) -> bool:
        b = int(b)
        boundaries = self.boundaries
        return boundaries[b] == boundaries[b + 1]

    def contains_left_bound(self, b: int, pos: int) -> bool:
        if self.bin_is_empty(b):
            return False
        return int(pos) >= int(self.span_min[b])

    def contains_right_bound(self, b: int, pos: int) -> bool:
        if self.bin_is_empty(b):
            return False
        return int(pos) <= int(self.span_max[b])

    def closest_nonzero_bin_left(self, bin_idx: int):
        n = int(self.bin_num)
        b = int(bin_idx)
        if not (0 <= b < n):
            raise AssertionError("invalid bin")
        for i in range(b, -1, -1):
            if not self.bin_is_empty(i):
                return i
        return None

    def closest_nonzero_bin_right(self, bin_idx: int):
        n = int(self.bin_num)
        b = int(bin_idx)
        if not (0 <= b < n):
            raise AssertionError("invalid bin")
        for i in range(b, n):
            if not self.bin_is_empty(i):
                return i
        return None

    def coord_to_bin(self, coord) -> int:
        return int(coord) // int(self.bin_width)


def _url_size(url):
    raise RuntimeError("sync _url_size is not supported in Pyodide; use _url_size_async")


class _RandomAccessReader(Protocol):
    def read_at(self, offset: int, nbytes: int) -> bytes: ...
    def size(self) -> int: ...


class _AsyncRandomAccessReader(Protocol):
    async def read_at(self, offset: int, nbytes: int) -> bytes: ...
    async def size(self) -> int: ...


class _FileReader:
    def __init__(self, fin):
        self._fin = fin
        self._size = int(os.fstat(fin.fileno()).st_size)

    def read_at(self, offset: int, nbytes: int) -> bytes:
        self._fin.seek(int(offset))
        data = self._fin.read(int(nbytes))
        if len(data) != int(nbytes):
            raise AssertionError("short read")
        return data

    def size(self) -> int:
        return self._size


class _UrlReader:
    def __init__(self, url: str):
        self._url = url
        self._size = None

    async def read_at(self, offset: int, nbytes: int) -> bytes:
        # In Pyodide, urllib does not support https (no SSL); use browser fetch via pyfetch.
        # pyodide.http exists at runtime inside Pyodide (not in CPython).
        from pyodide.http import pyfetch  # type: ignore

        start = int(offset)
        n = int(nbytes)
        end = start + n - 1
        resp = await pyfetch(self._url, headers={"Range": f"bytes={start}-{end}"})
        if resp.status not in (200, 206):
            raise RuntimeError(f"Range request failed ({resp.status}). URL may not support byte ranges.")
        data = await resp.bytes()
        if len(data) != n:
            raise RuntimeError(f"Short read: wanted {n} bytes @ {start}, got {len(data)}")
        return data

    async def size(self) -> int:
        if self._size is None:
            self._size = await _url_size_async(self._url)
        return int(self._size)


def _open_reader(src):
    if isinstance(src, (_FileReader, _UrlReader)):
        return src
    is_url = isinstance(src, str) and (
        src.startswith("http://") or src.startswith("https://")
    )
    if is_url:
        return _UrlReader(src)
    return src


async def _url_size_async(url):
    from pyodide.http import pyfetch  # type: ignore

    resp = await pyfetch(url, headers={"Range": "bytes=0-0"})
    if resp.status not in (200, 206):
        raise RuntimeError(f"Range request failed ({resp.status}). URL may not support byte ranges.")
    cr = resp.headers.get("Content-Range")
    if cr is None:
        raise RuntimeError("Missing Content-Range header")
    try:
        return int(cr.split("/")[-1])
    except Exception as e:
        raise RuntimeError(f"Could not parse Content-Range: {cr!r}") from e


async def _parse_multi_index_reader(reader: _AsyncRandomAccessReader, seq_idx):
    header = await reader.read_at(0, 8 * _HEADER_SIZE)
    _format = _parse_header_word(_U64.unpack_from(header, 0)[0])
    assert _format == 1, "Invalid FORMAT, multi-index format is type 1."
    bin_width = int(_U64.unpack_from(header, 16)[0])
    num_seqs = int(_U64.unpack_from(header, 24)[0])
    if not (0 <= int(seq_idx) < int(num_seqs)):
        raise AssertionError("invalid seq_idx")

    off = (_HEADER_SIZE * 8) + 8 * int(seq_idx)
    doc_offs = await reader.read_at(off, 16)
    doc_start = int(_U64.unpack_from(doc_offs, 0)[0])
    doc_end = int(_U64.unpack_from(doc_offs, 8)[0])
    if not (doc_start < doc_end):
        raise AssertionError("corrupt index (doc offsets)")

    # Per-sequence doc: BIN_NUM, BIN_SPAN (2×BIN_NUM uint64s), BOUNDARY (BIN_NUM+1).
    doc_head = await reader.read_at(doc_start, 8)
    if len(doc_head) != 8:
        raise AssertionError("corrupt index (doc too small)")
    bin_num = int(_U64.unpack_from(doc_head, 0)[0])
    span_bytes = bin_num * 16
    boundaries_bytes = (bin_num + 1) * 8
    rest = await reader.read_at(doc_start + 8, span_bytes + boundaries_bytes)
    if len(rest) != span_bytes + boundaries_bytes:
        raise AssertionError("corrupt index (doc truncated)")

    span_min = array("Q")
    span_max = array("Q")
    for b in range(bin_num):
        lo = b * 16
        span_min.append(int(_U64.unpack_from(rest, lo)[0]))
        span_max.append(int(_U64.unpack_from(rest, lo + 8)[0]))

    boundaries = _array_from_bytes("Q", rest[span_bytes:])
    header_bytes = 8 + span_bytes + boundaries_bytes
    range_set_base = doc_start + header_bytes
    max_bin = int(bin_num) - 1 if bin_num else -1

    return BumblMultiIndex(
        src=getattr(reader, "_url", ""),  # best-effort; replaced in parse_index wrapper
        seq_idx=int(seq_idx),
        bin_width=int(bin_width),
        num_seqs=int(num_seqs),
        bin_num=int(bin_num),
        max_bin=int(max_bin),
        span_min=span_min,
        span_max=span_max,
        boundaries=boundaries,
        range_set_base=int(range_set_base),
    )


async def parse_index(src, seq_idx=None):
    reader = _open_reader(src)
    if isinstance(reader, _UrlReader):
        r = reader
        fin = None
    elif isinstance(reader, _FileReader):
        r = reader
        fin = None
    else:
        fin = open(reader, "rb")
        r = _FileReader(fin)

    try:
        index_format = _parse_header_word(_U64.unpack(await r.read_at(0, 8))[0])
        if index_format != 1:
            raise ValueError(
                "Expected multi-index (FORMAT=1) for this app; "
                f"index has FORMAT={index_format}."
            )
        if seq_idx is None:
            raise ValueError("seq_idx is required for multi-index")
        idx = await _parse_multi_index_reader(r, seq_idx=seq_idx)
        # Ensure the returned index knows its URL for on-demand bin range fetches.
        return BumblMultiIndex(
            src=str(src),
            seq_idx=idx.seq_idx,
            bin_width=idx.bin_width,
            num_seqs=idx.num_seqs,
            bin_num=idx.bin_num,
            max_bin=idx.max_bin,
            span_min=idx.span_min,
            span_max=idx.span_max,
            boundaries=idx.boundaries,
            range_set_base=idx.range_set_base,
        )
    finally:
        if fin is not None:
            fin.close()


async def parse_bumbl_range(mumfile, mum_ranges):
    length_size = 4
    start_size = 8

    lengths_out = array("I")
    starts_out = array("q")
    strands_out = bytearray()

    reader = _open_reader(mumfile)
    if isinstance(reader, _UrlReader):
        r = reader
        fin = None
    elif isinstance(reader, _FileReader):
        r = reader
        fin = None
    else:
        fin = open(reader, "rb")
        r = _FileReader(fin)

    try:
        header = await r.read_at(0, 2 + 8 + 8)
        # flags (uint16) unused
        n_seqs = int(_U64.unpack_from(header, 2)[0])
        n_mums = int(_U64.unpack_from(header, 10)[0])

        lengths_pos = 2 + 8 + 8
        offsets_pos = lengths_pos + (n_mums * length_size)
        strands_pos = offsets_pos + (n_mums * n_seqs * start_size)

        for mum_start, mum_end in mum_ranges:
            mum_start = int(mum_start)
            mum_end = int(mum_end)
            if mum_start < 0:
                mum_start = n_mums + mum_start
            if mum_end < 0:
                mum_end = n_mums + mum_end
            mum_start = max(0, min(mum_start, n_mums))
            mum_end = max(mum_start, min(mum_end, n_mums))
            n_sel = mum_end - mum_start
            if n_sel == 0:
                continue

            lengths_bytes = await r.read_at(
                lengths_pos + mum_start * length_size, n_sel * length_size
            )
            lengths_chunk = _array_from_bytes("I", lengths_bytes)
            lengths_out.extend(lengths_chunk)

            starts_off = offsets_pos + mum_start * n_seqs * start_size
            starts_nbytes = n_sel * n_seqs * start_size
            starts_bytes = await r.read_at(starts_off, starts_nbytes)
            starts_chunk = _array_from_bytes("q", starts_bytes)
            starts_out.extend(starts_chunk)

            bit0 = mum_start * n_seqs
            n_bits = n_sel * n_seqs
            byte0 = bit0 // 8
            byte1 = (bit0 + n_bits + 7) // 8
            packed = await r.read_at(strands_pos + byte0, byte1 - byte0)
            # numpy.unpackbits default is MSB-first; replicate that mapping.
            off = bit0 % 8
            base_bit = off
            for k in range(n_bits):
                bit_index = base_bit + k
                b = packed[bit_index // 8]
                strands_out.append((b >> (7 - (bit_index % 8))) & 1)
    finally:
        if fin is not None:
            fin.close()

    return MUMdata(int(n_seqs), lengths_out, starts_out, strands_out)


def sort_mums_by_seq_column(mums: MUMdata, seq_idx: int) -> MUMdata:
    """Sort MUM rows by start on ``seq_idx`` (matches ``mums.sort(seq_idx)`` in mumemto)."""
    n = mums.num_mums
    if n <= 1:
        return mums
    ns = mums.n_seqs
    j = int(seq_idx)
    order = sorted(range(n), key=lambda i: mums.start(i, j))
    new_lengths = array("I")
    new_starts = array("q")
    new_strands = bytearray()
    for i in order:
        new_lengths.append(mums.lengths[i])
        base = i * ns
        for k in range(ns):
            new_starts.append(mums.starts[base + k])
            new_strands.append(mums.strands[base + k])
    return MUMdata(ns, new_lengths, new_starts, new_strands)


def find_chr(starts, lengths):
    # Pure Python replacement for the previous numpy-based implementation.
    offsets = []
    s = 0
    for L in lengths:
        s += int(L)
        offsets.append(s)
    contig_idx = [bisect_right(offsets, int(x)) for x in starts]
    left_start = [0] + offsets[:-1]
    rel_offsets = [int(starts[i]) - left_start[contig_idx[i]] for i in range(len(starts))]
    return contig_idx, rel_offsets


def convert_local_to_global_coords(coords, names, lengths):
    """Convert contig-local ``contig:start-end_excl`` to global inclusive endpoints (matches ``shredtools.utils``)."""
    coords = coords.split(":")
    contig = coords[0]
    start = int(coords[1].split("-")[0])
    end_excl = int(coords[1].split("-")[1])
    if contig not in names:
        raise ValueError(f"sequence {contig} not found in indicated FASTA file")
    contig_idx = names.index(contig)
    L = int(lengths[contig_idx])
    if not (0 <= start < end_excl <= L):
        raise ValueError(
            f"Region {start}-{end_excl} is invalid for contig {contig} with length {L} "
            "(expected half-open interval [start, end_excl) in contig coordinates)"
        )
    offset = sum(int(x) for x in lengths[:contig_idx])
    return offset + start, offset + (end_excl - 1)


def convert_global_to_local_coords(start, end, names, lengths):
    contig, rel_offsets = find_chr((start, end), lengths)
    if contig[0] != contig[1]:
        # Match shredtools/utils.py exception type/message so callers can consistently
        # detect and handle split-contig projections.
        raise AssertionError(
            f"start and end coords are in different contigs: {names[contig[0]]} and {names[contig[1]]}"
        )
    return names[contig[0]], rel_offsets


async def get_mum_ranges_flanks(index, coords):
    """
    Flanking-bin MUM row ranges for ``coords`` (same logic as ``extract_from_mums.get_mum_ranges_flanks``).

    Returns ``None`` if no usable flanking bins, else
    ``(ranges, (left_bin, right_bin), (bin_start, bin_end))`` where ``ranges`` is a list of
    ``(mum_start, mum_end)`` half-open row intervals.
    """
    idx = index
    s, e = int(coords[0]), int(coords[1])
    bin_start = idx.coord_to_bin(s)
    bin_end = idx.coord_to_bin(e)
    max_bin = int(idx.max_bin)

    if bin_start > max_bin or bin_end > max_bin:
        return None

    left_bin = idx.closest_nonzero_bin_left(bin_start)
    right_bin = idx.closest_nonzero_bin_right(bin_end)
    if left_bin is None or right_bin is None:
        return None

    if not idx.contains_left_bound(left_bin, s):
        if left_bin <= 0:
            return None
        left_bin = idx.closest_nonzero_bin_left(left_bin - 1)
        if left_bin is None or not idx.contains_left_bound(left_bin, s):
            return None

    if not idx.contains_right_bound(right_bin, e):
        if right_bin >= max_bin:
            return None
        right_bin = idx.closest_nonzero_bin_right(right_bin + 1)
        if right_bin is None or not idx.contains_right_bound(right_bin, e):
            return None

    left_bin = int(left_bin)
    right_bin = int(right_bin)

    left_ranges = await idx.get_bins(left_bin)
    if right_bin == left_bin:
        ranges = left_ranges
    else:
        right_ranges = await idx.get_bins(right_bin)
        ranges = left_ranges + right_ranges

    return ranges, (left_bin, right_bin), (bin_start, bin_end)


async def get_mum_ranges_region(index, coords):
    """
    Row ranges for every bin overlapping ``coords`` (shredtools ``utils.get_mum_ranges_region``).

    ``coords`` is ``(start, end)`` with inclusive global end.
    Returns ``None`` if bins are out of range, else
    ``(ranges, (bin_start, bin_end))`` where ``ranges`` is a list of
    ``(mum_start, mum_end)`` half-open row intervals.
    """
    s, e = int(coords[0]), int(coords[1])
    bin_start = index.coord_to_bin(s)
    bin_end = index.coord_to_bin(e)
    max_bin = int(index.max_bin)
    if bin_start > max_bin or bin_end > max_bin:
        return None
    ranges = await index.get_bins((bin_start, bin_end))
    return ranges, (int(bin_start), int(bin_end))
