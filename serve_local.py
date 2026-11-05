#!/usr/bin/env python3
"""
Launch the shredtools browser locally with HTTP Range support.

stdlib ``http.server.SimpleHTTPRequestHandler`` does **not** honor Range
requests; the browser extract path needs them, so this script serves with a
Range-capable handler.

Examples
--------
  # UI only (built-in remote HPRC / custom-add still work)
  python serve_local.py --port 8765

  # Local index: pass the .bumbl; .lengths and .bumbl.bi are auto-detected
  python serve_local.py --port 8765 /path/to/my_index.bumbl

  # Override lengths when the sibling .lengths name does not match
  python serve_local.py my_index.bumbl -l other.lengths

  # Optional annotation + Canvas beta (.gff3.gz / .gtf.gz / .bed.gz OK)
  python serve_local.py --beta my_index.bumbl -a genes.gff3.gz --annotation-build TAIR10
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import threading
import time
import webbrowser
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import quote, urlencode


ROOT = Path(__file__).resolve().parent
LOCAL_DIR_NAME = "_local_data"
LAUNCH_JSON_NAME = "launch.json"


class RangeRequestHandler(SimpleHTTPRequestHandler):
    """Static file server with Accept-Ranges / partial content (RFC 7233)."""

    protocol_version = "HTTP/1.1"

    def end_headers(self) -> None:
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header(
            "Access-Control-Expose-Headers",
            "Accept-Ranges, Content-Range, Content-Length, Content-Type",
        )
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def do_OPTIONS(self) -> None:
        self.send_response(204)
        self.send_header("Access-Control-Allow-Methods", "GET, HEAD, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Range, Content-Type")
        self.end_headers()

    def send_head(self):
        path = self.translate_path(self.path)
        if os.path.isdir(path):
            return super().send_head()

        if not os.path.isfile(path):
            self.send_error(404, "File not found")
            return None

        try:
            f = open(path, "rb")
        except OSError:
            self.send_error(404, "File not found")
            return None

        try:
            fs = os.fstat(f.fileno())
            file_len = fs.st_size
            ctype = self.guess_type(path)
            range_header = self.headers.get("Range")

            if not range_header:
                self.send_response(200)
                self.send_header("Content-Type", ctype)
                self.send_header("Content-Length", str(file_len))
                self.send_header("Last-Modified", self.date_time_string(fs.st_mtime))
                self.end_headers()
                return f

            # Only single byte ranges: bytes=START-END
            units, _, spec = range_header.strip().partition("=")
            if units != "bytes" or "," in spec:
                f.close()
                self.send_error(416, "Requested range not satisfiable")
                return None

            start_s, _, end_s = spec.partition("-")
            try:
                if start_s == "":
                    # suffix: bytes=-N
                    suffix = int(end_s)
                    if suffix <= 0:
                        raise ValueError
                    start = max(0, file_len - suffix)
                    end = file_len - 1
                else:
                    start = int(start_s)
                    end = int(end_s) if end_s else file_len - 1
            except ValueError:
                f.close()
                self.send_error(400, "Invalid Range header")
                return None

            if start < 0 or start >= file_len or end < start:
                f.close()
                self.send_header("Content-Range", f"bytes */{file_len}")
                self.send_error(416, "Requested range not satisfiable")
                return None

            end = min(end, file_len - 1)
            length = end - start + 1
            f.seek(start)
            self.send_response(206)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Range", f"bytes {start}-{end}/{file_len}")
            self.send_header("Content-Length", str(length))
            self.send_header("Last-Modified", self.date_time_string(fs.st_mtime))
            self.end_headers()

            # Wrap so copyfile stops after ``length`` bytes.
            return _LimitedReader(f, length)
        except Exception:
            f.close()
            raise


class _LimitedReader:
    def __init__(self, f, remaining: int):
        self._f = f
        self._remaining = int(remaining)

    def read(self, n: int = -1) -> bytes:
        if self._remaining <= 0:
            return b""
        if n is None or n < 0:
            n = self._remaining
        n = min(n, self._remaining)
        data = self._f.read(n)
        self._remaining -= len(data)
        return data

    def close(self) -> None:
        self._f.close()


def _die(msg: str, code: int = 2) -> None:
    print(f"serve_local: {msg}", file=sys.stderr)
    raise SystemExit(code)


def resolve_bumbl_arg(bumbl_arg: Path) -> Path:
    """Resolve a positional bumbl path (``foo.bumbl`` or ``foo`` → ``foo.bumbl``)."""
    p = bumbl_arg.expanduser()
    if p.is_file() and p.name.endswith(".bumbl"):
        return p.resolve()
    if not p.name.endswith(".bumbl"):
        cand = Path(str(p) + ".bumbl")
        if cand.is_file():
            return cand.resolve()
    p = p.resolve()
    if p.is_file() and p.name.endswith(".bumbl"):
        return p
    _die(f"Bumbl not found: {bumbl_arg} (expected a .bumbl file)")


def resolve_trio(
    *,
    bumbl: Path,
    lengths: Path | None,
) -> tuple[Path, Path, Path, str]:
    """
    Return (bumbl, lengths, bi, stem).

    Sidecars are auto-detected beside the bumbl:
    - ``<stem>.lengths`` (override with ``-l``)
    - ``<bumbl>.bi`` (required; errors if missing)
    """
    bumbl = resolve_bumbl_arg(bumbl)
    stem = bumbl.name[: -len(".bumbl")]

    if lengths is None:
        lengths = bumbl.with_name(stem + ".lengths")
    else:
        lengths = lengths.expanduser().resolve()
        if not lengths.is_file():
            _die(f"Lengths not found: {lengths}")

    bi = Path(str(bumbl) + ".bi")
    if not bi.is_file():
        _die(
            f"Bumbl index not found: {bi}\n"
            f"  Expected sidecar next to the bumbl (auto-detected as <bumbl>.bi)."
        )
    if not lengths.is_file():
        _die(
            f"Lengths not found: {lengths}\n"
            f"  Auto-detected as <stem>.lengths beside the bumbl; "
            f"pass -l/--lengths if it lives elsewhere."
        )

    return bumbl, lengths, bi, stem


def _clear_local_data_dir() -> Path:
    dest_dir = ROOT / LOCAL_DIR_NAME
    dest_dir.mkdir(parents=True, exist_ok=True)
    for old in dest_dir.iterdir():
        if old.is_symlink() or old.is_file():
            old.unlink()
        elif old.is_dir():
            shutil.rmtree(old)
    return dest_dir


def _link_or_copy(src: Path, dest: Path) -> None:
    try:
        dest.symlink_to(src)
    except OSError:
        shutil.copy2(src, dest)


def stage_local_files(
    bumbl: Path, lengths: Path, bi: Path, stem: str
) -> tuple[str, str, str]:
    """Symlink (or copy) trio into ``ROOT/_local_data/``; return URL paths."""
    dest_dir = _clear_local_data_dir()
    mapping = {
        f"{stem}.bumbl": bumbl,
        f"{stem}.lengths": lengths,
        f"{stem}.bumbl.bi": bi,
    }
    for name, src in mapping.items():
        _link_or_copy(src, dest_dir / name)

    base = f"/{LOCAL_DIR_NAME}/"
    return (
        base + quote(f"{stem}.bumbl"),
        base + quote(f"{stem}.lengths"),
        base + quote(f"{stem}.bumbl.bi"),
    )


def stage_annotation(
    annotation: Path,
    *,
    stem: str,
    build: str,
    fmt: str | None = None,
) -> str:
    """
    Stage an annotation for the browser.

    - ``.json`` / ``.json.gz``: stage as genes JSON.
    - BED / GTF / GFF3 (plain or ``.gz``): convert via ``build_gene_index.py``.
    """
    annotation = annotation.expanduser().resolve()
    if not annotation.is_file():
        _die(f"Annotation not found: {annotation}")

    dest_dir = ROOT / LOCAL_DIR_NAME
    dest_dir.mkdir(parents=True, exist_ok=True)
    out_name = f"{stem}.annotations.genes.json"
    dest = dest_dir / out_name

    lower = annotation.name.lower()
    if lower.endswith(".json") or lower.endswith(".json.gz"):
        if lower.endswith(".json.gz"):
            import gzip

            with gzip.open(annotation, "rb") as fin, open(dest, "wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            _link_or_copy(annotation, dest)
        print(f"Staged annotation JSON → /{LOCAL_DIR_NAME}/{out_name}")
        return f"/{LOCAL_DIR_NAME}/" + quote(out_name)

    # Convert BED/GTF/GFF3 → browser genes JSON
    sys.path.insert(0, str(ROOT))
    try:
        import build_gene_index as bgi
    except ImportError as e:
        _die(f"Could not import build_gene_index.py: {e}")

    try:
        inferred = bgi._infer_format(str(annotation), fmt)
    except SystemExit as e:
        _die(str(e) or "Could not infer annotation format; pass --annotation-format.")

    prefer = ("gene",)
    with bgi._open_text(str(annotation)) as fin:
        if inferred == "bed":
            records = bgi._iter_bed(fin)
            agg = bgi._aggregate_intervals(
                records, input_coords="bed", output_coords="bed"
            )
        else:
            raw = bgi._iter_gtf_or_gff(fin, fmt=inferred, feature_preference=prefer)
            picked = bgi._pick_best_features(raw, feature_preference=prefer)
            agg = bgi._aggregate_intervals(
                picked, input_coords="gtf", output_coords="bed"
            )

    bgi._emit_json(agg, build=str(build), out_path=str(dest), label_mode="gene")
    n_genes = len(agg)
    print(
        f"Converted {annotation.name} ({inferred}) → "
        f"/{LOCAL_DIR_NAME}/{out_name} ({n_genes} genes, build={build!r})"
    )
    return f"/{LOCAL_DIR_NAME}/" + quote(out_name)


def write_launch_json(
    *,
    name: str,
    bumbl_path: str,
    lengths_path: str,
    bi_path: str,
    annotation_path: str | None = None,
) -> str:
    """
    Write ``/_local_data/launch.json`` so the browser can load the local dataset
    even when query params are dropped (common with sticky preview URLs).
    """
    dest_dir = ROOT / LOCAL_DIR_NAME
    dest_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "name": name,
        "bumbl": bumbl_path,
        "lengths": lengths_path,
        "bi": bi_path,
        "annotation": annotation_path or "",
    }
    path = dest_dir / LAUNCH_JSON_NAME
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    url_path = f"/{LOCAL_DIR_NAME}/{LAUNCH_JSON_NAME}"
    print(f"Wrote {url_path}")
    return url_path


def clear_launch_json() -> None:
    path = ROOT / LOCAL_DIR_NAME / LAUNCH_JSON_NAME
    if path.is_file() or path.is_symlink():
        path.unlink()


def build_url(
    host: str,
    port: int,
    *,
    beta: bool,
    has_local: bool,
) -> str:
    # Prefer a clean entry URL; dataset comes from /_local_data/launch.json.
    path = "/beta/" if beta else "/"
    q = {"localLaunch": "1"} if has_local else {}
    query = f"?{urlencode(q)}" if q else ""
    return f"http://{host}:{port}{path}{query}"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Serve the shredtools browser with HTTP Range support, optionally "
            "staging a local .bumbl (auto-detects .lengths and required .bumbl.bi)."
        )
    )
    p.add_argument(
        "bumbl",
        nargs="?",
        type=Path,
        help="Optional path to .bumbl (or stem). Sidecars: <stem>.lengths, <bumbl>.bi",
    )
    p.add_argument(
        "--port",
        "-p",
        type=int,
        default=8765,
        help="Port to bind (default: 8765)",
    )
    p.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind address (default: 127.0.0.1)",
    )
    p.add_argument(
        "--beta",
        action="store_true",
        help="Open the Canvas viz beta entry (/beta/)",
    )
    p.add_argument(
        "--lengths",
        "-l",
        type=Path,
        help="Lengths file if not <stem>.lengths beside the bumbl",
    )
    p.add_argument(
        "--name",
        default=None,
        help="Dataset label in the UI (default: bumbl stem)",
    )
    p.add_argument(
        "--annotation",
        "-a",
        type=Path,
        help=(
            "Optional gene annotation: BED/GTF/GFF3 (also .gz) converted to JSON, "
            "or an existing genes JSON / .json.gz."
        ),
    )
    p.add_argument(
        "--annotation-format",
        choices=["bed", "gtf", "gff3"],
        default=None,
        help="Force annotation format when converting (default: infer from filename).",
    )
    p.add_argument(
        "--annotation-build",
        default=None,
        help="Build key in converted annotation JSON (default: dataset name / stem).",
    )
    p.add_argument(
        "--no-open",
        action="store_true",
        help="Do not open a browser tab",
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    has_local = False
    annotation_url = None
    label = args.name
    if args.bumbl is not None:
        b, l, i, stem = resolve_trio(bumbl=args.bumbl, lengths=args.lengths)
        bumbl_url, lengths_url, bi_url = stage_local_files(b, l, i, stem)
        label = label or stem
        print(f"Staged local index under /{LOCAL_DIR_NAME}/ ({stem})")
        print(f"  bumbl:   {b}")
        print(f"  lengths: {l}")
        print(f"  bi:      {i}")
        if args.annotation is not None:
            annotation_url = stage_annotation(
                args.annotation,
                stem=stem,
                build=str(args.annotation_build or label or stem),
                fmt=args.annotation_format,
            )
        write_launch_json(
            name=label,
            bumbl_path=bumbl_url,
            lengths_path=lengths_url,
            bi_path=bi_url,
            annotation_path=annotation_url,
        )
        has_local = True
    else:
        clear_launch_json()
        if args.annotation is not None:
            _die("--annotation requires a positional .bumbl argument.")
        if args.lengths is not None:
            _die("-l/--lengths requires a positional .bumbl argument.")

    handler = partial(RangeRequestHandler, directory=str(ROOT))
    try:
        httpd = ThreadingHTTPServer((args.host, args.port), handler)
    except OSError as e:
        _die(f"Could not bind {args.host}:{args.port}: {e}")

    url = build_url(
        args.host if args.host != "0.0.0.0" else "127.0.0.1",
        args.port,
        beta=args.beta,
        has_local=has_local,
    )

    print(f"Serving {ROOT}")
    print(f"Open {url}")
    print("HTTP Range requests enabled (required for .bumbl extract).")
    print("Ctrl+C to stop.")

    if not args.no_open:
        threading.Thread(
            target=lambda: (time.sleep(0.4), webbrowser.open(url)),
            daemon=True,
        ).start()

    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        httpd.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
