# **shredtools browser**: extract syntenic regions from HPRC



This branch hosts a small, static, in-browser UI for running `shredtools extract` queries against precomputed multi-MUM indexes for pangenomes from the Human Pangenome Reference Consortium (HPRC). It runs entirely client-side via Pyodide and reads the index/MUM data from public S3 using HTTP Range requests.

**Browser link:** [https://vikshiv.github.io/shredtools/hprc](https://vikshiv.github.io/shredtools/hprc)

**Canvas viz beta** (parallel app under `/beta`): [https://vikshiv.github.io/shredtools/beta/](https://vikshiv.github.io/shredtools/beta/)

---

## Run locally

**Preferred entrypoint** (HTTP **Range** support — required for `.bumbl` extract):

```bash
# UI only (built-in remote indexes / Add dataset)
python serve_local.py --port 8765

# Local index: pass the .bumbl; auto-detects <stem>.lengths and required <bumbl>.bi
python serve_local.py --port 8765 /path/to/my_index.bumbl

# Override lengths when the sibling name does not match
python serve_local.py my_index.bumbl -l other.lengths

# Optional gene annotation (BED/GTF/GFF3, plain or .gz → temp JSON; or existing genes JSON)
python serve_local.py my_index.bumbl -a genes.gff3.gz --annotation-build TAIR10

# Canvas viz beta
python serve_local.py --beta my_index.bumbl
```

`serve_local.py` stages files under `/_local_data/` (including `launch.json` for auto-load, with optional converted annotations) and opens the app. Missing `.bumbl.bi` is an error. Plain filesystem paths / `file://` are not supported; indexes must be served over HTTP.

> **Note:** stdlib `python -m http.server` does **not** implement byte-range requests, so extract against local `.bumbl` files will fail with that server. Use `serve_local.py` instead.

```bash
# UI-only fallback (remote S3 indexes only — not for local .bumbl)
python -m http.server 8000
```