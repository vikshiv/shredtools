import {
  isFastaDownloadSupported,
  isFastaBuildCancelled,
  buildMultifasta,
  triggerDownload,
  fastaDownloadFilename,
  setBgzfDecompressor,
} from "./fasta_download.js";
import { NativeSyntenyView, PAD_T } from "./canvas/view_canvas.mjs?v=9";
import {
  buildContigSegments,
  identityOrder,
  shiftSegmentsToExtract,
} from "./canvas/overview_geom.mjs?v=8";
import { blocksFromMums } from "./canvas/blocks_from_mums.mjs?v=8";
import {
  extractWindowsFromBlocks,
  projectBlocksToExtract,
} from "./canvas/extract_nav.mjs?v=8";

const $ = (id) => document.getElementById(id);
    const THEME_KEY = "shredtools-theme";
    const CUSTOM_DATASETS_KEY = "shredtools.customDatasets";
    const HUMAN_TAB_ID = "human";
    const CICHLID_TAB_ID = "cichlid";
    const ARABIDOPSIS_TAB_ID = "arabidopsis";
    const ADD_TAB_ID = "__add__";

    const HUMAN_EMOJI = "🧍";
    const CICHLID_EMOJI = "🐟";
    const ARABIDOPSIS_EMOJI = "🌱";
    const CICHLID_BUMBL_URL =
      "https://ftp.ebi.ac.uk/pub/databases/metagenomics/research-team/shivakumar/cichlids.bumbl";
    const CICHLID_ANNOTATION_URL = new URL(
      "data/cichlid.annotations.genes.json",
      import.meta.url
    ).href;
    const ARABIDOPSIS_BUMBL_URL =
      "https://ftp.ebi.ac.uk/pub/databases/metagenomics/research-team/shivakumar/athaliana.bumbl";
    const ARABIDOPSIS_ANNOTATION_URL = new URL(
      "data/arabidopsis.annotations.genes.json",
      import.meta.url
    ).href;

    const ROUTE_BY_TAB = {
      [HUMAN_TAB_ID]: "hprc",
      [CICHLID_TAB_ID]: "cichlid",
      [ARABIDOPSIS_TAB_ID]: "arabidopsis",
    };
    const TAB_BY_ROUTE = {
      hprc: HUMAN_TAB_ID,
      cichlid: CICHLID_TAB_ID,
      arabidopsis: ARABIDOPSIS_TAB_ID,
    };

    function pathnameLastSegment() {
      let p = location.pathname.replace(/\/+$/, "");
      if (p.endsWith("/index.html")) p = p.slice(0, -"/index.html".length);
      const parts = p.split("/").filter(Boolean);
      return (parts[parts.length - 1] || "").toLowerCase();
    }

    function isRoutedPath() {
      return !!TAB_BY_ROUTE[pathnameLastSegment()];
    }

    function appBasePath() {
      let p = location.pathname.replace(/\/+$/, "");
      if (p.endsWith("/index.html")) p = p.slice(0, -"/index.html".length);
      const parts = p.split("/").filter(Boolean);
      const last = (parts[parts.length - 1] || "").toLowerCase();
      if (TAB_BY_ROUTE[last]) parts.pop();
      return parts.length ? "/" + parts.join("/") : "";
    }

    function urlForRoute(route) {
      const base = appBasePath();
      return `${base}/${route}`.replace(/\/{2,}/g, "/");
    }

    function routeFromLocation() {
      const forced = String(window.__SHREDTOOLS_ROUTE__ || "").trim().toLowerCase();
      if (forced && TAB_BY_ROUTE[forced]) return forced;
      const last = pathnameLastSegment();
      if (TAB_BY_ROUTE[last]) return last;
      return ROUTE_BY_TAB[HUMAN_TAB_ID];
    }

    function tabIdFromRoute(route) {
      return TAB_BY_ROUTE[route] || HUMAN_TAB_ID;
    }

    function appAssetBase() {
      return new URL(".", import.meta.url).href;
    }

    function updateDocumentTitle(tab) {
      if (!tab) return;
      let suffix;
      if (tab.kind === "human") suffix = "HPRC";
      else if (tab.id === CICHLID_TAB_ID) suffix = "Cichlid";
      else if (tab.id === ARABIDOPSIS_TAB_ID) suffix = "Arabidopsis";
      else suffix = tab.label;
      const pageTitle = `Shredtools extract - ${suffix}`;
      document.title = `Shredtools - ${suffix}`;
      const h1 = $("appTitle");
      if (h1) h1.textContent = pageTitle;
    }

    function updateBrowserRoute(tabId, { replace = false } = {}) {
      const route = ROUTE_BY_TAB[tabId];
      if (!route) return;
      const targetPath = urlForRoute(route);
      const currentPath = location.pathname.replace(/\/+$/, "") || "/";
      const targetNorm = targetPath.replace(/\/+$/, "") || "/";
      if (currentPath === targetNorm) return;
      const target = targetPath + location.search + location.hash;
      const state = { tabId };
      if (replace) history.replaceState(state, "", target);
      else history.pushState(state, "", target);
    }

    function isBetaSite() {
      return /\/beta(\/|$)/.test(location.pathname) || /\/beta\//.test(String(import.meta.url));
    }

    /** Site root without trailing dataset route or `/beta` (e.g. ``/shredtools``). */
    function siteRootPath() {
      const parts = location.pathname.replace(/\/+$/, "").split("/").filter(Boolean);
      if (TAB_BY_ROUTE[(parts[parts.length - 1] || "").toLowerCase()]) parts.pop();
      if ((parts[parts.length - 1] || "").toLowerCase() === "beta") parts.pop();
      return parts.length ? "/" + parts.join("/") : "";
    }

    /** Stable ↔ beta link for the *current* dataset route (not always HPRC). */
    function updateCrossSiteLink(tabId = null) {
      const el = $("crossSiteLink");
      if (!el) return;
      const route =
        (tabId && ROUTE_BY_TAB[tabId]) ||
        routeFromLocation() ||
        ROUTE_BY_TAB[HUMAN_TAB_ID];
      const qh = location.search + location.hash;
      const root = siteRootPath();
      if (isBetaSite()) {
        el.href = `${root}/${route}/${qh}`.replace(/\/{2,}/g, "/");
        el.textContent = `shredtools/${route}`;
        el.title = `Open the stable extract UI for ${route}`;
      } else {
        el.href = `${root}/beta/${route}/${qh}`.replace(/\/{2,}/g, "/");
        el.textContent = `Try the interactive synteny beta for ${route}`;
        el.title = `Open the Canvas beta for ${route}`;
      }
    }

    function getTheme() {
      return localStorage.getItem(THEME_KEY) || "dark";
    }
    document.documentElement.dataset.theme = getTheme();
    const t0 = performance.now();
    let statusEpoch = 0;
    const status = (t, sub = "") => {
      $("status").textContent = t;
      $("substatus").textContent = sub;
    };
    const beginStatus = () => ++statusEpoch;
    const statusAt = (epoch, t, sub = "") => {
      if (epoch !== statusEpoch) return;
      status(t, sub);
    };
    const secs = (tStart = t0) => ((performance.now() - tStart) / 1000).toFixed(1) + "s";

    function renderIntroMarkdown(md, wrap) {
      const restEl = $("appIntroRest");
      const firstEl = $("appIntroFirst");
      const detailsEl = $("appIntroDetails");
      const s = String(md || "").trim();
      if (!s) {
        wrap.style.display = "none";
        restEl.innerHTML = "";
        firstEl.innerHTML = "";
        restEl.hidden = true;
        detailsEl.hidden = true;
        return;
      }
      let first;
      let rest;
      const sep = "\n\n---\n\n";
      const sepIdx = s.indexOf(sep);
      if (sepIdx === -1) {
        const m = /\n\s*\n/.exec(s);
        if (!m) {
          first = s;
          rest = "";
        } else {
          first = s.slice(0, m.index).trim();
          rest = s.slice(m.index).replace(/^\s*\n+/, "").trim();
        }
      } else {
        first = s.slice(0, sepIdx).trim();
        rest = s.slice(sepIdx + sep.length).trim();
      }

      const parse =
        typeof marked !== "undefined" && typeof marked.parse === "function"
          ? marked.parse.bind(marked)
          : null;

      function setHtml(el, src) {
        if (!src) {
          el.innerHTML = "";
          return;
        }
        if (parse) {
          const out = parse(src, { breaks: true });
          if (out instanceof Promise) {
            void out.then((html) => {
              el.innerHTML = html;
            });
          } else {
            el.innerHTML = out;
          }
        } else {
          el.textContent = src;
        }
      }

      wrap.style.display = "";
      restEl.hidden = !rest;
      setHtml(restEl, rest);
      detailsEl.hidden = !first;
      setHtml(firstEl, first);
      wrap.dataset.hasIntro = "1";
    }

    function prettyGenome(label) {
      // Standard: GENOME#HAP_NUM#CONTIG -> GENOME_hapHAP_NUM
      const s = String(label ?? "");
      const parts = s.split("#");
      if (parts.length >= 2) return `${parts[0]}_hap${parts[1]}`;
      return s;
    }

    const ASSEMBLY_EXTS = [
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
    ];

    function cleanAssemblyLabel(name) {
      let baseName = String(name || "").trim();
      if (!baseName) return "";
      baseName = baseName.split(/[/\\]/).pop();
      const lower = baseName.toLowerCase();
      for (const ext of ASSEMBLY_EXTS) {
        if (lower.endsWith(ext)) return baseName.slice(0, -ext.length);
      }
      return baseName;
    }

    /** Assembly labels from multilengths ``*`` header lines (column 0). */
    function parseAssemblyLabelsFromLengths(text) {
      const labels = [];
      for (const raw of String(text || "").split(/\r?\n/)) {
        const line = raw.trim();
        if (!line) continue;
        const parts = line.split(/\s+/);
        if (parts.length >= 2 && parts[1] === "*") {
          labels.push(cleanAssemblyLabel(parts[0]));
        }
      }
      return labels;
    }

    function applyAssemblyLabelsToManifest(mani, labels) {
      if (!mani?.genomes || !labels?.length) return mani;
      for (const g of mani.genomes) {
        const lab = labels[g.seq_idx];
        if (lab) g.label = lab;
      }
      return mani;
    }

    /** Assembly display id for a seq_idx (custom datasets); null for HPRC / unknown. */
    function assemblyNameForSeq(seqIdx) {
      if (isHumanTab()) return null;
      const i = Number(seqIdx);
      if (!Number.isFinite(i)) return null;
      const tab = activeTab();
      if (tab?.assemblyLabels?.[i]) return tab.assemblyLabels[i];
      const g = getGenome(i);
      if (g?.label) return String(g.label);
      return null;
    }

    function genomeDisplayForRow(r) {
      const raw = String(r?.contig ?? "");
      const asm = assemblyNameForSeq(r?.seq_idx);
      if (asm) return asm;
      // HPRC / PanSN contigs: GENOME#HAP#CONTIG
      return prettyGenome(raw || r?.label || `seq_${r?.seq_idx ?? ""}`);
    }

    function contigDisplayForRow(r) {
      return prettyContig(String(r?.contig ?? ""));
    }

    function bedLineForRow(r) {
      const contig = contigDisplayForRow(r);
      const start = r?.start ?? "";
      const end = r?.end ?? "";
      if (isHumanTab()) {
        // HPRC: keep full contig id in col1; name field unused.
        return `${r.contig}\t${start}\t${end}\t.\n`;
      }
      const asm = assemblyNameForSeq(r?.seq_idx) || ".";
      return `${contig}\t${start}\t${end}\t${asm}\n`;
    }

    function prettyContig(label) {
      // Standard: GENOME#HAP_NUM#CONTIG -> CONTIG
      const s = String(label ?? "");
      const parts = s.split("#");
      if (parts.length >= 3) return parts.slice(2).join("#");
      return s;
    }

    function regionLength(r) {
      const d = Number(r?.end) - Number(r?.start);
      return Number.isFinite(d) ? Math.max(0, d) : 0;
    }

    status("Loading Pyodide…", `elapsed ${secs()}`);
    const pyodide = await loadPyodide();
    // No micropip installs needed: we vendor the tiny mumemto subset we need.
    const base = appAssetBase();
    // Bust CDN/browser caches of MEMFS sources (GitHub Pages often serves stale .py).
    const _assetQ = `v=${Date.now()}`;
    status("Loading app code…", `fetching local scripts (elapsed ${secs()})`);
    const uRes = await fetch(new URL(`bumbl_index_utils.py?${_assetQ}`, base), { cache: "no-store" });
    const aRes = await fetch(new URL(`app.py?${_assetQ}`, base), { cache: "no-store" });
    if (!uRes.ok) throw new Error("Could not load bumbl_index_utils.py (serve this folder over HTTP, not file://).");
    if (!aRes.ok) throw new Error("Could not load app.py.");
    const [uText, aText] = [await uRes.text(), await aRes.text()];
    pyodide.FS.writeFile("/bumbl_index_utils.py", uText);
    pyodide.FS.writeFile("/app.py", aText);
    status("Initializing Python…", `importing app (elapsed ${secs()})`);
    await pyodide.runPythonAsync(`
import sys
if "/" not in sys.path:
    sys.path.insert(0, "/")
# Ensure a fresh import after writing MEMFS sources (avoids stale module cache).
for _mod in ("app", "bumbl_index_utils"):
    sys.modules.pop(_mod, None)
    `);
    await pyodide.runPythonAsync("import app");

    function bytesFromB64(b64) {
      const bin = atob(b64);
      const out = new Uint8Array(bin.length);
      for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
      return out;
    }

    setBgzfDecompressor(async (blockBytes) => {
      pyodide.FS.writeFile("/bgzf_block.bin", blockBytes);
      const b64 = await pyodide.runPythonAsync(`
import base64, zlib
with open("/bgzf_block.bin", "rb") as f:
    block = f.read()
xlen = block[10] | (block[11] << 8)
raw = block[12 + xlen : len(block) - 8]
data = zlib.decompressobj(-15).decompress(raw)
base64.b64encode(data).decode()
      `);
      return bytesFromB64(b64);
    });

    const jRes = await fetch(new URL("data/pangenome_lengths.json", base));
    if (!jRes.ok) {
      throw new Error(
        `Missing data/pangenome_lengths.json (HTTP ${jRes.status}). Build it with lengths_to_json.py (see docstring in that file).`
      );
    }
    const jBuf = await jRes.arrayBuffer();
    pyodide.FS.writeFile("/pangenome_lengths.json", new Uint8Array(jBuf));
    await pyodide.runPythonAsync("import app; app.load_lengths_bundle_path('/pangenome_lengths.json')");
    const intro = String(
      await pyodide.runPythonAsync("import app as _a; getattr(_a, 'INTRO', '') or ''")
    ).trim();
    renderIntroMarkdown(intro, $("appIntroWrap"));

    let manifest = null;
    let selectedSeqs = null; // Set<number>; null means not initialized yet
    /** Preferred y-order for plot/list; selection is independent via selectedSeqs. */
    let seqOrder = null; // number[] | null
    let lastRows = null;
    let lastMeta = null;
    let lastUnavailable = null;
    let lastFastaBlob = null;
    let lastFastaFilename = "extract.fa";
    let lastFastaGzip = false;
    let geneIndex = null; // { [gene: string]: Array<{contig,start,end,label}> }
    let pangenomeList = null;
    /** Lengths: ``data/pangenome_lengths.json`` → MEMFS → ``app.load_lengths_bundle_path``. */
    let mplReady = null;
    let plotModulesReady = null;
    /** @type {NativeSyntenyView | null} */
    let syntenyView = null;
    /** Plot column → assembly seq_idx for the active Canvas dataset. */
    let canvasPlotSeqs = null;
    let canvasQuerySeqIdx = null;
    let canvasHasData = false;
    /** Home extract (first Plot): ribbons in home-justified coords for Reset / nested zoom. */
    let canvasHome = null;
    /** Current nested windows in home-justified coords, or null at home. */
    let canvasNestWindows = null;
    /** Selected plot-column ids on the Canvas label strip (survives row-height redraw). */
    let labelSelection = new Set();
    /** Anchor plot-column for Shift+click range select. */
    let labelAnchorCol = null;
    let labelDragMoved = false;
    let labelKeyHandlerBound = false;

    /** @type {{ id: string, kind: "human"|"builtin"|"custom", label: string, emoji?: string, bumblUrl?: string, lengthsUrl?: string, biUrl?: string, annotationUrl?: string, pyKey?: string, annotationJson?: object|null, loadError?: string|null, registered?: boolean }} */
    let datasetTabs = [
      { id: HUMAN_TAB_ID, kind: "human", label: "Human" },
      {
        id: CICHLID_TAB_ID,
        kind: "builtin",
        label: "Cichlid",
        emoji: CICHLID_EMOJI,
        bumblUrl: CICHLID_BUMBL_URL,
        lengthsUrl: CICHLID_BUMBL_URL.replace(/\.bumbl$/i, ".lengths"),
        biUrl: `${CICHLID_BUMBL_URL}.bi`,
        pyKey: "builtin_cichlid",
        annotationUrl: CICHLID_ANNOTATION_URL,
        annotationJson: null,
        loadError: null,
        registered: false,
      },
      {
        id: ARABIDOPSIS_TAB_ID,
        kind: "builtin",
        label: "Arabidopsis",
        emoji: ARABIDOPSIS_EMOJI,
        bumblUrl: ARABIDOPSIS_BUMBL_URL,
        lengthsUrl: ARABIDOPSIS_BUMBL_URL.replace(/\.bumbl$/i, ".lengths"),
        biUrl: `${ARABIDOPSIS_BUMBL_URL}.bi`,
        pyKey: "builtin_arabidopsis",
        annotationUrl: ARABIDOPSIS_ANNOTATION_URL,
        annotationJson: null,
        loadError: null,
        registered: false,
      },
    ];
    let activeTabId = HUMAN_TAB_ID;
    let lengthsUrlTouched = false;
    /** Aborts the in-flight tab switch so a hung FTP fetch cannot lock the sidebar. */
    let tabSwitchAbort = null;
    let switchEpoch = 0;
    let emojiSelectReady = null;
    /** @type {Array<{e: string, n: string, g: string, q: string}>} */
    let emojiCatalog = [];
    let emojiHighlight = -1;

    function setSelectedEmoji(emoji) {
      const val = normalizeEmojiIcon(emoji || "");
      $("addEmoji").value = val;
      $("addEmojiPreview").textContent = val;
      if (!val) {
        $("addEmojiSearch").value = "";
      } else if (!$("addEmojiSearch").value.trim()) {
        $("addEmojiSearch").value = val;
      }
    }

    function hideEmojiList() {
      const list = $("addEmojiList");
      list.hidden = true;
      list.innerHTML = "";
      emojiHighlight = -1;
    }

    function showEmojiResults(query) {
      const list = $("addEmojiList");
      const q = String(query || "").trim().toLowerCase();
      list.innerHTML = "";
      emojiHighlight = -1;
      if (!emojiCatalog.length) {
        list.hidden = true;
        return;
      }
      // Empty query: show a short starter set from each group; otherwise filter.
      let hits;
      if (!q) {
        hits = emojiCatalog.slice(0, 80);
      } else {
        hits = [];
        for (const item of emojiCatalog) {
          if (item.e === q || item.q.includes(q) || item.e.includes(query.trim())) {
            hits.push(item);
            if (hits.length >= 120) break;
          }
        }
      }
      if (!hits.length) {
        const empty = document.createElement("div");
        empty.className = "emoji-picker-empty";
        empty.textContent = "No matching emoji.";
        list.appendChild(empty);
        list.hidden = false;
        return;
      }
      const frag = document.createDocumentFragment();
      hits.forEach((item, i) => {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "emoji-picker-item";
        btn.role = "option";
        btn.dataset.index = String(i);
        btn.dataset.emoji = item.e;
        btn.innerHTML =
          `<span class="e">${item.e}</span><span class="n">${item.n} · ${item.g}</span>`;
        btn.addEventListener("mousedown", (ev) => {
          // mousedown before blur so selection sticks
          ev.preventDefault();
          setSelectedEmoji(item.e);
          $("addEmojiSearch").value = `${item.e} ${item.n}`;
          hideEmojiList();
        });
        frag.appendChild(btn);
      });
      list.appendChild(frag);
      list.hidden = false;
    }

    function moveEmojiHighlight(delta) {
      const list = $("addEmojiList");
      if (list.hidden) return;
      const items = Array.from(list.querySelectorAll(".emoji-picker-item"));
      if (!items.length) return;
      emojiHighlight = (emojiHighlight + delta + items.length) % items.length;
      items.forEach((el, i) => el.setAttribute("aria-selected", i === emojiHighlight ? "true" : "false"));
      items[emojiHighlight].scrollIntoView({ block: "nearest" });
    }

    async function ensureEmojiSelect() {
      if (emojiSelectReady) return emojiSelectReady;
      emojiSelectReady = (async () => {
        const hint = $("addEmojiHint");
        try {
          const res = await fetch(new URL("data/emoji-by-group.json", base));
          if (!res.ok) throw new Error(`HTTP ${res.status}`);
          const groups = await res.json();
          const catalog = [];
          for (const g of groups) {
            const gName = String(g.name || "");
            for (const item of g.emojis || []) {
              const e = String(item.e || "");
              const n = String(item.n || "");
              if (!e) continue;
              catalog.push({
                e,
                n,
                g: gName,
                q: `${n} ${gName}`.toLowerCase(),
              });
            }
          }
          emojiCatalog = catalog;
          if (hint) hint.textContent = "Type to search by name, or pick from the list.";
          wireEmojiPicker();
        } catch (e) {
          console.warn("[shredtools] emoji list load failed", e);
          if (hint) hint.textContent = "Emoji list unavailable; leave blank to use the name.";
        }
      })();
      return emojiSelectReady;
    }

    let emojiPickerWired = false;
    function wireEmojiPicker() {
      if (emojiPickerWired) return;
      emojiPickerWired = true;
      const search = $("addEmojiSearch");
      const clearBtn = $("addEmojiClear");
      search.addEventListener("focus", () => {
        showEmojiResults(search.value);
      });
      search.addEventListener("input", () => {
        // Typing clears a prior selection until the user picks again.
        if ($("addEmoji").value && !search.value.includes($("addEmoji").value)) {
          $("addEmoji").value = "";
          $("addEmojiPreview").textContent = "";
        }
        showEmojiResults(search.value);
      });
      search.addEventListener("keydown", (ev) => {
        if (ev.key === "ArrowDown") {
          ev.preventDefault();
          if ($("addEmojiList").hidden) showEmojiResults(search.value);
          moveEmojiHighlight(1);
        } else if (ev.key === "ArrowUp") {
          ev.preventDefault();
          moveEmojiHighlight(-1);
        } else if (ev.key === "Enter") {
          const list = $("addEmojiList");
          if (!list.hidden && emojiHighlight >= 0) {
            ev.preventDefault();
            const item = list.querySelector(`.emoji-picker-item[data-index="${emojiHighlight}"]`);
            if (item) {
              setSelectedEmoji(item.dataset.emoji);
              search.value = `${item.dataset.emoji} ${item.querySelector(".n")?.textContent?.split(" · ")[0] || ""}`.trim();
              hideEmojiList();
            }
          }
        } else if (ev.key === "Escape") {
          hideEmojiList();
        }
      });
      search.addEventListener("blur", () => {
        // Delay so option mousedown can run first.
        setTimeout(() => hideEmojiList(), 120);
      });
      clearBtn.addEventListener("click", () => {
        setSelectedEmoji("");
        hideEmojiList();
        $("addEmojiSearch").focus();
      });
    }

    function activeTab() {
      return datasetTabs.find((t) => t.id === activeTabId) || datasetTabs[0];
    }

    function isHumanTab() {
      return activeTabId === HUMAN_TAB_ID;
    }

    function tabHasGeneAnnotations(tab) {
      return (tab?.kind === "custom" || tab?.kind === "builtin") && !!tab.annotationJson;
    }

    function defaultLengthsUrl(bumblUrl) {
      const s = String(bumblUrl || "").trim();
      if (/\.bumbl$/i.test(s)) return s.replace(/\.bumbl$/i, ".lengths");
      return s ? `${s}.lengths` : "";
    }

    function deriveBiUrl(bumblUrl) {
      return `${String(bumblUrl || "").trim()}.bi`;
    }

    function shortTabLabel(name) {
      const s = String(name || "").trim() || "?";
      if (s.length <= 6) return s;
      return s.slice(0, 5) + "…";
    }

    /** Keep at most one visible emoji / short grapheme cluster for the sidebar. */
    function normalizeEmojiIcon(raw) {
      const s = String(raw || "").trim();
      if (!s) return "";
      const chars = Array.from(s);
      // Allow a single emoji that may use a ZWJ sequence (take first ~8 code points max).
      if (chars.length <= 8) return chars.join("");
      return chars.slice(0, 8).join("");
    }

    function loadStoredCustomDatasets() {
      try {
        const raw = localStorage.getItem(CUSTOM_DATASETS_KEY);
        if (!raw) return [];
        const parsed = JSON.parse(raw);
        if (!Array.isArray(parsed)) return [];
        return parsed
          .filter((e) => e && typeof e === "object" && e.bumblUrl && e.name)
          .map((e) => ({
            id: String(e.id || `custom_${Math.random().toString(36).slice(2, 10)}`),
            name: String(e.name),
            bumblUrl: String(e.bumblUrl),
            lengthsUrl: String(e.lengthsUrl || defaultLengthsUrl(e.bumblUrl)),
            annotationUrl: e.annotationUrl ? String(e.annotationUrl) : "",
            emoji: normalizeEmojiIcon(e.emoji || ""),
          }));
      } catch {
        return [];
      }
    }

    function saveStoredCustomDatasets() {
      const payload = datasetTabs
        .filter((t) => t.kind === "custom" && !t.ephemeral)
        .map((t) => ({
          id: t.id,
          name: t.label,
          bumblUrl: t.bumblUrl,
          lengthsUrl: t.lengthsUrl,
          annotationUrl: t.annotationUrl || "",
          emoji: t.emoji || "",
        }));
      try {
        localStorage.setItem(CUSTOM_DATASETS_KEY, JSON.stringify(payload));
      } catch (e) {
        console.warn("[shredtools] localStorage save failed", e);
      }
    }

    function clearQueryResults() {
      lastRows = null;
      lastMeta = null;
      lastUnavailable = null;
      $("out").value = "";
      $("bounds").textContent = "";
      renderIntervalsTable([]);
      renderUnavailableTable([]);
      renderLengthsView([]);
      showPlotButton(false);
      showFastaDownloadButton(false);
      clearFastaSave();
      clearSyntenyPlot();
    }

    function setMainView(mode) {
      const add = $("viewAddDataset");
      const query = $("viewQuery");
      if (mode === "add") {
        add.classList.add("active");
        query.classList.add("hidden-view");
      } else {
        add.classList.remove("active");
        query.classList.remove("hidden-view");
      }
    }

    function renderSidebar() {
      const host = $("sidebarTabs");
      host.innerHTML = "";
      for (const tab of datasetTabs) {
        const btn = document.createElement("button");
        btn.type = "button";
        const useEmoji = tab.kind === "human" || !!(tab.emoji && String(tab.emoji).trim());
        btn.className =
          "sidebar-btn" +
          (useEmoji ? " sidebar-emoji" : " sidebar-name");
        btn.dataset.tabId = tab.id;
        btn.setAttribute("aria-selected", tab.id === activeTabId && activeTabId !== ADD_TAB_ID ? "true" : "false");
        btn.title = tab.label;
        btn.setAttribute("aria-label", tab.label);
        if (tab.kind === "human") {
          btn.textContent = HUMAN_EMOJI;
        } else if (tab.emoji) {
          btn.textContent = tab.emoji;
        } else {
          btn.textContent = shortTabLabel(tab.label);
        }
        btn.addEventListener("click", () => {
          void switchToTab(tab.id);
        });
        host.appendChild(btn);
      }
      const addBtn = $("sidebarAdd");
      addBtn.setAttribute("aria-selected", activeTabId === ADD_TAB_ID ? "true" : "false");
    }

    function setHumanUiChrome(visible) {
      $("pangenomeRow").style.display = visible ? "" : "none";
      const clearEl = $("headerClear");
      if (!visible) {
        $("appIntroWrap").style.display = "none";
        // Let query controls sit beside the floated logo (avoids a logo-height gap).
        clearEl.classList.add("logo-clear-skip");
      } else {
        clearEl.classList.remove("logo-clear-skip");
        if ($("appIntroWrap").dataset.hasIntro === "1") {
          $("appIntroWrap").style.display = "";
        }
      }
    }

    function setCustomRemoveVisible(visible) {
      $("customDatasetRemoveRow").classList.toggle("visible", !!visible);
    }

    function fillBuildOptionsFromKeys(keys, selected) {
      const sel = $("build");
      sel.innerHTML = "";
      for (const k of keys) {
        const o = document.createElement("option");
        o.value = k;
        o.textContent = k;
        sel.appendChild(o);
      }
      if (selected && keys.includes(selected)) sel.value = selected;
      else if (keys.length) sel.value = keys[0];
    }

    function resetHumanBuildOptions() {
      fillBuildOptionsFromKeys(["CHM13v2.0", "GRCh38"], "CHM13v2.0");
    }

    function findGenomeForContig(contigWanted) {
      const want = String(contigWanted || "");
      const hasChr = want.startsWith("chr");
      const alt = hasChr ? want.slice(3) : `chr${want}`;
      if (!manifest?.genomes) return null;
      for (const g of manifest.genomes) {
        for (const v of g.contigs || []) {
          const pc = prettyContig(v);
          if (v === want || v === alt || pc === want || pc === alt) {
            return { seqIdx: g.seq_idx, contig: v };
          }
        }
      }
      return null;
    }

    function isAbortError(e) {
      return (
        e?.name === "AbortError" ||
        (typeof DOMException !== "undefined" &&
          e instanceof DOMException &&
          e.name === "AbortError")
      );
    }

    /** fetch that honors an outer AbortSignal and a wall-clock timeout (FTP hangs). */
    async function fetchAbortable(url, { signal, timeoutMs = 20000, ...rest } = {}) {
      const ctrl = new AbortController();
      const onOuter = () => ctrl.abort();
      if (signal) {
        if (signal.aborted) ctrl.abort();
        else signal.addEventListener("abort", onOuter, { once: true });
      }
      const timer =
        timeoutMs > 0
          ? setTimeout(() => ctrl.abort(), timeoutMs)
          : null;
      try {
        return await fetch(url, { ...rest, signal: ctrl.signal });
      } catch (e) {
        if (isAbortError(e) && signal?.aborted) throw e;
        if (isAbortError(e)) {
          throw new Error(
            `Timed out fetching ${url} after ${Math.round(timeoutMs / 1000)}s (host may be down).`
          );
        }
        throw e;
      } finally {
        if (timer) clearTimeout(timer);
        if (signal) signal.removeEventListener("abort", onOuter);
      }
    }

    async function registerCustomInPython(tab, signal) {
      const lengthsRes = await fetchAbortable(tab.lengthsUrl, { signal });
      if (!lengthsRes.ok) {
        throw new Error(`Lengths fetch failed (HTTP ${lengthsRes.status}). Check URL and CORS.`);
      }
      const lengthsText = await lengthsRes.text();
      if (signal?.aborted) throw new DOMException("Aborted", "AbortError");
      tab.assemblyLabels = parseAssemblyLabelsFromLengths(lengthsText);
      const biUrl = tab.biUrl || deriveBiUrl(tab.bumblUrl);
      tab.biUrl = biUrl;
      const memPath = `/custom_lengths_${tab.pyKey}.txt`;
      pyodide.FS.writeFile(memPath, lengthsText);
      await pyodide.runPythonAsync(`
import app
with open(${JSON.stringify(memPath)}, "r", encoding="utf-8") as _f:
    _lengths_text = _f.read()
app.register_custom_pangenome(
    ${JSON.stringify(tab.pyKey)},
    ${JSON.stringify(tab.label)},
    ${JSON.stringify(tab.bumblUrl)},
    ${JSON.stringify(biUrl)},
    _lengths_text,
)
      `);
      if (signal?.aborted) throw new DOMException("Aborted", "AbortError");

      // Annotations are optional: failure should not unload the index dataset.
      tab.annotationJson = null;
      if (tab.annotationUrl) {
        try {
          const aRes = await fetchAbortable(tab.annotationUrl, {
            signal,
            timeoutMs: 30000,
          });
          if (!aRes.ok) {
            throw new Error(`Annotation fetch failed (HTTP ${aRes.status}).`);
          }
          const parsed = await aRes.json();
          if (!parsed || typeof parsed !== "object" || Array.isArray(parsed)) {
            throw new Error("Annotation JSON must be an object of build → genes.");
          }
          tab.annotationJson = parsed;
        } catch (e) {
          if (isAbortError(e)) throw e;
          console.warn("[shredtools] annotation load failed", e);
          status(
            "Dataset loaded without annotations.",
            String(e?.message ?? e)
          );
        }
      }
      tab.registered = true;
      tab.loadError = null;
    }

    async function getActivePangenomeKey() {
      return String(await pyodide.runPythonAsync("import app; app.ACTIVE_PANGENOME"));
    }

    async function setActivePangenomeKey(key) {
      await pyodide.runPythonAsync(`import app; app.set_active_pangenome(${JSON.stringify(key)})`);
    }

    /** Invalidate query UI so Run cannot use a stale manifest after a failed switch. */
    function markQueryUiUnloaded(hint) {
      manifest = null;
      selectedSeqs = null;
      seqOrder = null;
      $("genome").innerHTML = "";
      $("contig").innerHTML = "";
      $("genome").disabled = true;
      $("contig").disabled = true;
      $("start").disabled = true;
      $("end").disabled = true;
      if ($("fullContig")) {
        $("fullContig").checked = false;
        $("fullContig").disabled = true;
      }
      $("region").disabled = true;
      $("run").disabled = true;
      $("lucky").disabled = true;
      if (hint) $("lengthsHint").textContent = hint;
      setGeneUiVisible(false);
      showPlotButton(false);
      showFastaDownloadButton(false);
    }

    async function switchToTab(tabId, { fromPopstate = false } = {}) {
      // Cancel any in-flight switch (e.g. lengths fetch hung on dead FTP).
      if (tabSwitchAbort) {
        try {
          tabSwitchAbort.abort();
        } catch (_) {
          /* ignore */
        }
      }
      const abort = new AbortController();
      tabSwitchAbort = abort;
      const epoch = ++switchEpoch;
      const stillThisSwitch = () => epoch === switchEpoch && !abort.signal.aborted;

      if (tabId === ADD_TAB_ID) {
        activeTabId = ADD_TAB_ID;
        renderSidebar();
        setMainView("add");
        $("addDatasetError").textContent = "";
        if (tabSwitchAbort === abort) tabSwitchAbort = null;
        return;
      }
      const tab = datasetTabs.find((t) => t.id === tabId);
      if (!tab) {
        if (tabSwitchAbort === abort) tabSwitchAbort = null;
        return;
      }

      activeTabId = tab.id;
      renderSidebar();
      setMainView("query");
      clearQueryResults();
      setCustomRemoveVisible(tab.kind === "custom");
      updateDocumentTitle(tab);
      if (!fromPopstate && (tab.kind === "human" || tab.kind === "builtin")) {
        updateBrowserRoute(tab.id);
      }
      updateCrossSiteLink(tab.id);

      let prevPyKey = null;
      try {
        prevPyKey = await getActivePangenomeKey();
        if (!stillThisSwitch()) return;

        if (tab.kind === "human") {
          setHumanUiChrome(true);
          resetHumanBuildOptions();
          $("pangenome").disabled = true;
          try {
            const key = $("pangenome").value || "hprcv2_enhanced";
            await loadPangenomeAndInitUI(key);
            if (!stillThisSwitch()) return;
            status("Ready.", "Human (HPRC)");
          } finally {
            if (stillThisSwitch()) $("pangenome").disabled = false;
          }
          return;
        }

        setHumanUiChrome(false);
        if (!tab.registered || !tab.assemblyLabels?.length) {
          status("Loading dataset…", tab.label);
          try {
            await registerCustomInPython(tab, abort.signal);
          } catch (e) {
            if (!stillThisSwitch() || isAbortError(e)) return;
            tab.loadError = String(e?.message ?? e);
            tab.registered = false;
            markQueryUiUnloaded("Dataset failed to load.");
            status("Could not load dataset.", tab.loadError);
            return;
          }
        }
        if (!stillThisSwitch()) return;
        if (tab.loadError && !tab.registered) {
          markQueryUiUnloaded("Dataset failed to load.");
          status("Could not load dataset.", tab.loadError);
          return;
        }
        if (tab.annotationJson) {
          const builds = Object.keys(tab.annotationJson);
          fillBuildOptionsFromKeys(builds, builds[0]);
        } else {
          setGeneUiVisible(false);
        }
        await setActivePangenomeKey(tab.pyKey);
        if (!stillThisSwitch()) return;
        try {
          await initLengthsUI();
          if (!stillThisSwitch()) return;
          if (tab.annotationJson) {
            setGeneUiVisible(true);
            $("geneQuery").value = "";
            await loadGeneIndexFromAnnotation($("build").value);
          } else {
            setGeneUiVisible(false);
          }
        } catch (e) {
          if (!stillThisSwitch() || isAbortError(e)) return;
          // Roll back Python so ACTIVE_PANGENOME cannot disagree with JS manifest.
          try {
            if (prevPyKey && prevPyKey !== tab.pyKey) await setActivePangenomeKey(prevPyKey);
          } catch (_) {
            /* ignore */
          }
          markQueryUiUnloaded("Dataset switch failed (see status).");
          throw e;
        }
        if (!stillThisSwitch()) return;
        showFastaDownloadButton(false);
        status("Ready.", tab.label);
      } catch (e) {
        if (!stillThisSwitch() || isAbortError(e)) return;
        status("Error", String(e?.message ?? e));
      } finally {
        if (tabSwitchAbort === abort) tabSwitchAbort = null;
      }
    }

    async function addCustomDatasetFromForm({
      name,
      bumblUrl,
      lengthsUrl,
      annotationUrl,
      emoji,
      biUrl = null,
      persist = true,
      id = null,
    }) {
      const tabId =
        id || `custom_${Date.now().toString(36)}_${Math.random().toString(36).slice(2, 7)}`;
      const pyKey = tabId;
      const tab = {
        id: tabId,
        kind: "custom",
        label: name,
        bumblUrl,
        lengthsUrl,
        biUrl: biUrl || deriveBiUrl(bumblUrl),
        annotationUrl: annotationUrl || "",
        emoji: normalizeEmojiIcon(emoji || ""),
        pyKey,
        annotationJson: null,
        loadError: null,
        registered: false,
        ephemeral: !persist,
      };
      status("Loading custom dataset…", name);
      await registerCustomInPython(tab);
      // Replace prior ephemeral/local-launch tab with the same id if present.
      datasetTabs = datasetTabs.filter((t) => t.id !== tabId);
      datasetTabs.push(tab);
      if (persist) saveStoredCustomDatasets();
      renderSidebar();
      await switchToTab(tab.id);
    }

    /**
     * Load dataset staged by ``serve_local.py``.
     * Prefer ``/_local_data/launch.json`` (survives sticky preview URLs that drop
     * query params). Query params still override when present.
     */
    async function loadLocalLaunchFromQuery() {
      const sp = new URLSearchParams(location.search);
      const toAbs = (u) => {
        try {
          return new URL(u, location.origin).href;
        } catch {
          return u;
        }
      };

      let bumbl = String(sp.get("localBumbl") || "").trim();
      let lengths = String(sp.get("localLengths") || "").trim();
      let bi = String(sp.get("localBi") || "").trim();
      let name = String(sp.get("localName") || "").trim();
      let annotation = String(sp.get("localAnnotation") || "").trim();

      // Fixed manifest written by serve_local.py (includes annotation path).
      try {
        const launchUrl = new URL(
          `/_local_data/launch.json?v=${Date.now()}`,
          location.origin
        ).href;
        const res = await fetch(launchUrl, { cache: "no-store" });
        if (res.ok) {
          const cfg = await res.json();
          if (cfg && typeof cfg === "object") {
            if (!bumbl && cfg.bumbl) bumbl = String(cfg.bumbl);
            if (!lengths && cfg.lengths) lengths = String(cfg.lengths);
            if (!bi && cfg.bi) bi = String(cfg.bi);
            if (!name && cfg.name) name = String(cfg.name);
            if (!annotation && cfg.annotation) annotation = String(cfg.annotation);
          }
        }
      } catch (e) {
        console.warn("[shredtools] launch.json not loaded", e);
      }

      if (!bumbl) return null;
      lengths = lengths || defaultLengthsUrl(bumbl);
      bi = bi || deriveBiUrl(bumbl);
      name = name || "Local index";

      // Last resort: staged convert writes <stem>.annotations.genes.json
      if (!annotation) {
        try {
          const stem = bumbl.replace(/\.bumbl$/i, "").split("/").pop();
          if (stem) {
            const guess = `/_local_data/${stem}.annotations.genes.json`;
            const probe = await fetch(guess, { method: "HEAD", cache: "no-store" });
            if (probe.ok) annotation = guess;
          }
        } catch (_) {
          /* ignore */
        }
      }

      await addCustomDatasetFromForm({
        name,
        bumblUrl: toAbs(bumbl),
        lengthsUrl: toAbs(lengths),
        biUrl: toAbs(bi),
        annotationUrl: annotation ? toAbs(annotation) : "",
        emoji: "💾",
        persist: false,
        id: "local_launch",
      });
      return "local_launch";
    }

    async function removeActiveCustomDataset() {
      const tab = activeTab();
      if (!tab || tab.kind !== "custom") return;
      if (!window.confirm(`Remove dataset “${tab.label}”? This only deletes the saved links.`)) return;
      try {
        if (tab.registered) {
          await pyodide.runPythonAsync(`import app; app.unregister_custom_pangenome(${JSON.stringify(tab.pyKey)})`);
        }
      } catch (e) {
        console.warn(e);
      }
      datasetTabs = datasetTabs.filter((t) => t.id !== tab.id);
      saveStoredCustomDatasets();
      renderSidebar();
      await switchToTab(HUMAN_TAB_ID);
    }

    async function restoreCustomDatasetsOnBoot() {
      const stored = loadStoredCustomDatasets();
      for (const e of stored) {
        datasetTabs.push({
          id: e.id,
          kind: "custom",
          label: e.name,
          bumblUrl: e.bumblUrl,
          lengthsUrl: e.lengthsUrl,
          biUrl: deriveBiUrl(e.bumblUrl),
          annotationUrl: e.annotationUrl || "",
          emoji: e.emoji || "",
          pyKey: e.id,
          annotationJson: null,
          loadError: null,
          registered: false,
        });
      }
      // Eagerly register custom datasets; built-in remote tabs load on first select.
      for (const tab of datasetTabs.filter((t) => t.kind === "custom")) {
        try {
          await registerCustomInPython(tab);
        } catch (err) {
          tab.loadError = String(err?.message ?? err);
          tab.registered = false;
          console.warn("[shredtools] restore failed for", tab.label, err);
        }
      }
      renderSidebar();
    }

    const LENGTH_HIST_NUM_BINS = 40;

    async function ensurePlotModules() {
      if (!plotModulesReady) {
        plotModulesReady = (async () => {
          const plotBase = appAssetBase();
          const plotQ = `v=${Date.now()}`;
          const [vRes, sRes] = await Promise.all([
            fetch(new URL(`viz_mums.py?${plotQ}`, plotBase), { cache: "no-store" }),
            fetch(new URL(`synteny_plot.py?${plotQ}`, plotBase), { cache: "no-store" }),
          ]);
          if (!vRes.ok) throw new Error("Could not load viz_mums.py.");
          if (!sRes.ok) throw new Error("Could not load synteny_plot.py.");
          const [vText, sText] = await Promise.all([vRes.text(), sRes.text()]);
          pyodide.FS.writeFile("/viz_mums.py", vText);
          pyodide.FS.writeFile("/synteny_plot.py", sText);
          await pyodide.runPythonAsync(`
import sys
for _mod in ("viz_mums", "synteny_plot"):
    sys.modules.pop(_mod, None)
import synteny_plot
          `);
        })();
      }
      return plotModulesReady;
    }

    function ensureMpl() {
      if (!mplReady) {
        // numpy comes in as a matplotlib dependency. Pyodide logs the full package list
        // twice by default ("Loading …", then "Loaded …"), which reads as a double load.
        mplReady = pyodide.loadPackage("matplotlib", { messageCallback: () => {} });
      }
      return mplReady;
    }

    function showPlotButton(show) {
      const btn = $("plotBtn");
      btn.classList.toggle("visible", !!show);
      btn.disabled = !show;
    }

    function showFastaDownloadButton(show) {
      const btn = $("fastaDownloadBtn");
      const gzipWrap = $("fastaGzipWrap");
      const gzipCb = $("fastaGzip");
      const supported = isHumanTab() && isFastaDownloadSupported($("pangenome").value);
      const visible = !!show && supported;
      btn.classList.toggle("visible", visible);
      btn.disabled = !visible;
      gzipWrap.classList.toggle("visible", visible);
      gzipCb.disabled = !visible;
      btn.title = supported
        ? ""
        : "FASTA download is available for HPRCr2 pangenomes only.";
    }

    function refreshFastaDownloadButton() {
      showFastaDownloadButton(!!lastRows?.length);
    }

    function clearFastaSave() {
      lastFastaBlob = null;
      lastFastaGzip = false;
      setFastaProgress(false);
      const saveBtn = $("fastaSaveBtn");
      saveBtn.textContent = "Save FASTA";
      saveBtn.classList.remove("visible");
      saveBtn.disabled = true;
    }

    function showFastaSaveButton(show) {
      const btn = $("fastaSaveBtn");
      btn.textContent = lastFastaGzip ? "Save FASTA.gz" : "Save FASTA";
      btn.classList.toggle("visible", !!show);
      btn.disabled = !show || !lastFastaBlob;
    }

    let fastaBuildAbort = null;

    function showFastaCancelButton(show) {
      const btn = $("fastaCancelBtn");
      btn.classList.toggle("visible", !!show);
      btn.hidden = !show;
      btn.disabled = !show;
    }

    function setFastaProgress(on, done = 0, total = 0, label = "", phase = "fetch") {
      const wrap = $("fastaProgress");
      const bar = $("fastaProgressBar");
      const text = $("fastaProgressText");
      const pct = total > 0 ? Math.round((done / total) * 100) : 0;
      wrap.classList.toggle("visible", !!on);
      wrap.hidden = !on;
      bar.style.width = `${pct}%`;
      bar.setAttribute("aria-valuenow", String(pct));
      if (!on) {
        text.textContent = "";
        return;
      }
      const phaseLabel =
        phase === "write" ? "Writing" : phase === "start" ? "Loading" : "Fetching";
      const detail = label ? ` ${label}` : "";
      text.textContent = `${phaseLabel} ${done}/${total} (${pct}%)${detail}`;
    }

    function showPlotDownload(show) {
      const btn = $("plotDownloadBtn");
      btn.classList.toggle("visible", !!show);
      btn.disabled = !show;
    }

    function syntenyDownloadFilename() {
      const b = lastMeta?.bounds;
      if (b?.contig != null && b.start != null && b.end != null) {
        const contig = String(b.contig).replace(/[^\w.-]+/g, "_");
        return `synteny_${contig}_${b.start}-${b.end}.png`;
      }
      return "synteny_extract.png";
    }

    function ensureSyntenyView() {
      if (syntenyView) return syntenyView;
      const canvas = $("syntenyCanvas");
      const wrap = $("syntenyCanvasWrap");
      wrap.style.cursor = "crosshair";
      syntenyView = new NativeSyntenyView(canvas, wrap, {
        onViewChange: ({ nGenomes, rowH }) => {
          renderSyntenyLabels(nGenomes, rowH);
        },
        onSelectDrag: (ev) => showSelectTip(ev),
        onExtractSelect: (sel) => {
          showSelectTip({ active: false });
          runNestedExtract(sel);
        },
      });
      $("syntenyLabels").addEventListener("scroll", () => {
        $("syntenyCanvasWrap").scrollTop = $("syntenyLabels").scrollTop;
      });
      $("syntenyCanvasWrap").addEventListener("scroll", () => {
        $("syntenyLabels").scrollTop = $("syntenyCanvasWrap").scrollTop;
      });
      if (!labelKeyHandlerBound) {
        labelKeyHandlerBound = true;
        $("syntenyLabels").addEventListener("keydown", (e) => {
          if (e.key !== "Backspace" && e.key !== "Delete") return;
          if (!labelSelection.size) return;
          e.preventDefault();
          deleteSelectedLabelGenomes();
        });
      }
      return syntenyView;
    }

    function showSelectTip(ev) {
      const tip = $("selectTip");
      if (!tip) return;
      if (!ev?.active) {
        tip.classList.remove("visible");
        tip.textContent = "";
        return;
      }
      const s = Math.min(ev.xStart, ev.xEnd);
      const e = Math.max(ev.xStart, ev.xEnd);
      const span = Math.max(0, e - s);
      const si =
        canvasPlotSeqs && ev.genomeIdx != null ? canvasPlotSeqs[ev.genomeIdx] : null;
      const g = si != null ? getGenome(si) : null;
      const name = g ? prettyGenome(g.label) : `g${ev.genomeIdx}`;
      const qa = syntenyView?.queryAxis;
      let line1;
      if (qa && ev.genomeIdx === qa.seqIdx) {
        const loc0 = (Number(qa.local0) || 0) + s;
        const loc1 = (Number(qa.local0) || 0) + e;
        const ctg = qa.contigName ? shortNameTip(qa.contigName) : "contig";
        line1 = `${ctg}:${Math.round(loc0)}-${Math.round(loc1)}`;
      } else {
        line1 = `${name}  ${formatBpHint(s)}–${formatBpHint(e)}`;
      }
      tip.textContent = `${line1}\nspan ${formatBpHint(span)}`;
      const pad = 14;
      let left = ev.clientX + pad;
      let top = ev.clientY + pad;
      tip.classList.add("visible");
      const tw = tip.offsetWidth || 180;
      const th = tip.offsetHeight || 40;
      if (left + tw > window.innerWidth - 8) left = ev.clientX - tw - pad;
      if (top + th > window.innerHeight - 8) top = ev.clientY - th - pad;
      tip.style.left = `${Math.max(8, left)}px`;
      tip.style.top = `${Math.max(8, top)}px`;
    }

    function shortNameTip(name) {
      const s = String(name || "");
      return s.length <= 18 ? s : s.slice(0, 16) + "…";
    }

    function clearLabelSelection() {
      labelSelection = new Set();
      labelAnchorCol = null;
    }

    function showSyntenyReset(show) {
      const btn = $("syntenyResetBtn");
      if (!btn) return;
      btn.classList.toggle("visible", !!show);
      btn.disabled = !show;
    }

    /**
     * Reset nested extract → home ribbons/region only.
     * Keep the live genome order and hidden (deselected) rows — never fall back
     * to the full Plot-time order, which reintroduces removed genomes and their
     * strand-conflict (red) edges.
     */
    function genomeOrderForReset() {
      const live = syntenyView?.genomeOrder?.slice() || [];
      const ui = canvasGenomeOrderFromUi();
      if (ui?.length) {
        const allow = new Set(ui);
        const filtered = live.filter((c) => allow.has(c));
        return filtered.length ? filtered : ui;
      }
      const selected = new Set(getSelectedSeqIndices());
      const keepCol = (c) => {
        const si = canvasPlotSeqs?.[c];
        return si != null && (selected.has(si) || si === canvasQuerySeqIdx);
      };
      const fromLive = live.filter(keepCol);
      if (fromLive.length) return fromLive;
      return (canvasHome?.genomeOrder || []).filter(keepCol);
    }

    function resetSyntenyView() {
      if (!syntenyView || !canvasHasData || !canvasHome) return;
      canvasNestWindows = null;
      const order = genomeOrderForReset();
      const focus =
        canvasHome.focusRegion &&
        canvasHome.focusRegion.x1 > canvasHome.focusRegion.x0
          ? { ...canvasHome.focusRegion }
          : canvasHome.extractRegion &&
              canvasHome.extractRegion.x1 > canvasHome.extractRegion.x0
            ? {
                x0: canvasHome.extractRegion.x0,
                x1: canvasHome.extractRegion.x1,
              }
            : {
                x0: canvasHome.dataXMin,
                x1: canvasHome.dataXMax,
              };
      // canvasHome omits ephemeral view state; always re-assert extract mode
      // so reset cannot fall back to overview (twist + contig cascades).
      pushCanvasExtract(
        {
          ...canvasHome,
          genomeOrder: order,
          centering: order.map(() => 0),
          mode: "concat",
          viewKind: "extract",
          focusRegion: focus,
        },
        { saveHome: false }
      );
      const wrap = $("syntenyCanvasWrap");
      if (wrap) wrap.scrollLeft = 0;
      $("syntenyHint").textContent =
        `Extract home (${canvasHome.nBlocks} ribbons). Order/selection kept. Drag=extract · Reset=home.`;
      $("syntenyHint").hidden = false;
    }

    /**
     * Mumemto-style nested extract: map selection → per-genome windows from
     * denseloaded home ribbons, re-justify, keep flanks for pan. Reset restores home.
     */
    function runNestedExtract(sel) {
      if (!sel || !canvasHome || !syntenyView) return;
      const nSeqs = canvasHome.left[0]?.length || 0;
      if (!nSeqs) return;
      let s = Math.min(sel.xStart, sel.xEnd);
      let e = Math.max(sel.xStart, sel.xEnd);
      if (!(e > s)) return;
      const g = sel.genomeIdx;
      // Selection is in current justified space; map back to home coords if nested.
      if (canvasNestWindows?.[g]) {
        const w0 = canvasNestWindows[g][0];
        s += w0;
        e += w0;
      }
      const ext = extractWindowsFromBlocks(
        canvasHome.left,
        canvasHome.right,
        g,
        s,
        e,
        nSeqs
      );
      if (!ext.ok) {
        status("Nested extract failed", ext.error || "unknown");
        return;
      }
      const order = syntenyView.genomeOrder.slice();
      const proj = projectBlocksToExtract(
        canvasHome.left,
        canvasHome.right,
        canvasHome.strands,
        ext.windows,
        order,
        { context: true }
      );
      canvasNestWindows = ext.windows;
      const homeQa = canvasHome.queryAxis || {};
      const qCol = homeQa.seqIdx != null ? homeQa.seqIdx : 0;
      // Contig-local at nested x=0 = home local0 + query window start in home space.
      const qWin = ext.windows[qCol] || ext.windows[g];
      const local0 =
        (Number(homeQa.local0) || 0) + (qWin ? qWin[0] : ext.query.start);
      const segsNested = shiftSegmentsToExtract(
        canvasHome.segmentsByGenome || [],
        ext.windows
      );
      const payload = {
        left: proj.left,
        right: proj.right,
        strands: proj.strands,
        genomeOrder: order,
        seqLengths: canvasHome.seqLengths,
        centering: proj.centering,
        dataXMin: proj.dataXMin,
        dataXMax: proj.dataXMax,
        segmentsByGenome: segsNested,
        mode: "concat",
        viewKind: "extract",
        queryAxis: {
          seqIdx: qCol,
          contigName: homeQa.contigName,
          local0,
        },
        extractRegion: {
          x0: proj.regionX0,
          x1: proj.regionX1,
          endsByGenome: proj.regionEnds,
        },
        focusRegion: { x0: proj.regionX0, x1: proj.regionX1 },
        nBlocks: proj.nBlocks,
        source: "nested",
      };
      pushCanvasExtract(payload, { saveHome: false });
      $("syntenyHint").textContent =
        `Nested extract · ${proj.nBlocks} ribbons · ${formatBpHint(e - s)} on row. Alt-drag pan · Reset=extract home.`;
      $("syntenyHint").hidden = false;
      status("Nested extract", `${proj.nBlocks} ribbons`);
    }

    function formatBpHint(n) {
      const v = Math.abs(n);
      if (v >= 1e6) return `${(n / 1e6).toFixed(v >= 1e7 ? 0 : 1)} Mb`;
      if (v >= 1e3) return `${(n / 1e3).toFixed(v >= 1e4 ? 0 : 1)} kb`;
      return `${Math.round(n)} bp`;
    }

    /** Apply display-row order to Canvas + keep seqOrder in sync for ↑↓ / Plot. */
    function applyDisplayGenomeOrder(order, { syncSeqList = true } = {}) {
      if (!syntenyView || !canvasPlotSeqs || !order?.length) return;
      syntenyView.setGenomeOrder(order);
      renderSyntenyLabels(order.length, syntenyView.rowH);
      if (!seqOrder) return;
      const newHead = order.map((col) => canvasPlotSeqs[col]).filter((si) => si != null);
      const headSet = new Set(newHead);
      seqOrder = newHead.concat(seqOrder.filter((si) => !headSet.has(si)));
      if (syncSeqList) {
        updateSeqSummary();
        renderSeqList();
      }
    }

    function selectLabelCol(col, { additive = false, toggle = false, range = false } = {}) {
      if (col == null || !Number.isFinite(col)) return;
      if (range && labelAnchorCol != null && syntenyView) {
        const order = syntenyView.genomeOrder || [];
        const a = order.indexOf(labelAnchorCol);
        const b = order.indexOf(col);
        if (a >= 0 && b >= 0) {
          const lo = Math.min(a, b);
          const hi = Math.max(a, b);
          labelSelection = new Set();
          for (let i = lo; i <= hi; i++) labelSelection.add(order[i]);
          return;
        }
      }
      if (toggle) {
        if (labelSelection.has(col)) labelSelection.delete(col);
        else labelSelection.add(col);
        labelAnchorCol = col;
        return;
      }
      if (additive) {
        labelSelection.add(col);
        labelAnchorCol = col;
        return;
      }
      labelSelection = new Set([col]);
      labelAnchorCol = col;
    }

    /** Move selected columns as one cluster to before target display row. */
    function reorderLabelCluster(order, selectedCols, toDisplayRow) {
      const selected = new Set(selectedCols);
      const cluster = order.filter((c) => selected.has(c));
      if (!cluster.length) return order.slice();
      const remaining = order.filter((c) => !selected.has(c));
      const targetCol = order[toDisplayRow];
      let insertAt;
      if (targetCol == null || selected.has(targetCol)) {
        insertAt = remaining.length;
        for (let i = toDisplayRow; i < order.length; i++) {
          if (!selected.has(order[i])) {
            insertAt = remaining.indexOf(order[i]);
            break;
          }
        }
        if (insertAt < 0) insertAt = remaining.length;
      } else {
        insertAt = remaining.indexOf(targetCol);
        if (insertAt < 0) insertAt = remaining.length;
      }
      return remaining.slice(0, insertAt).concat(cluster, remaining.slice(insertAt));
    }

    function deleteSelectedLabelGenomes() {
      if (!selectedSeqs || !labelSelection.size || !canvasPlotSeqs) return;
      for (const col of labelSelection) {
        const si = canvasPlotSeqs[col];
        if (si == null) continue;
        selectedSeqs.delete(si);
      }
      clearLabelSelection();
      updateSeqSummary();
      renderSeqList();
      applySeqFilterToOutput();
      if (!applyCanvasGenomeOrderLive()) hintReplotIfNeeded();
      else renderSyntenyLabels();
    }

    function renderSyntenyLabels(nGenomes, rowH) {
      const box = $("syntenyLabels");
      if (!syntenyView || !canvasPlotSeqs) {
        box.innerHTML = "";
        return;
      }
      const order = syntenyView.genomeOrder || [];
      const axisPad = syntenyView.axisH || 32;
      const n = nGenomes != null ? nGenomes : order.length;
      const rh = rowH != null ? rowH : syntenyView.rowH || 16;
      // Drop stale columns no longer displayed.
      const visibleCols = new Set(order.slice(0, n));
      for (const col of [...labelSelection]) {
        if (!visibleCols.has(col)) labelSelection.delete(col);
      }
      box.innerHTML = "";
      const topPad = document.createElement("div");
      topPad.style.height = `${PAD_T}px`;
      box.appendChild(topPad);
      for (let i = 0; i < n; i++) {
        const col = order[i];
        const si = canvasPlotSeqs[col];
        const g = getGenome(si);
        const el = document.createElement("div");
        el.className = "synteny-genome-label";
        if (labelSelection.has(col)) el.classList.add("selected");
        el.draggable = true;
        el.dataset.displayRow = String(i);
        el.dataset.col = String(col);
        el.style.height = `${rh}px`;
        el.style.lineHeight = `${rh}px`;
        el.title =
          (g ? prettyGenome(g.label) : `seq_${si}`) +
          " — click select · Shift range · Ctrl/⌘ toggle · Delete hide · drag reorder";
        el.textContent = g ? prettyGenome(g.label) : `seq_${si}`;

        el.addEventListener("mousedown", () => {
          labelDragMoved = false;
        });
        el.addEventListener("click", (e) => {
          if (labelDragMoved) return;
          e.preventDefault();
          if (e.shiftKey) selectLabelCol(col, { range: true });
          else if (e.metaKey || e.ctrlKey) selectLabelCol(col, { toggle: true });
          else selectLabelCol(col);
          renderSyntenyLabels(n, rh);
          box.focus();
        });
        el.addEventListener("dragstart", (e) => {
          labelDragMoved = true;
          if (!labelSelection.has(col)) {
            selectLabelCol(col);
          }
          const rows = [];
          for (let r = 0; r < order.length; r++) {
            if (labelSelection.has(order[r])) rows.push(r);
          }
          if (!rows.length) rows.push(i);
          el.classList.add("dragging");
          e.dataTransfer.setData(
            "application/x-shredtools-label-rows",
            JSON.stringify(rows)
          );
          e.dataTransfer.setData("text/plain", String(i));
          e.dataTransfer.effectAllowed = "move";
          // Refresh selected styling without wiping drag image mid-start.
          for (const node of box.querySelectorAll(".synteny-genome-label")) {
            const c = Number(node.dataset.col);
            node.classList.toggle("selected", labelSelection.has(c));
          }
        });
        el.addEventListener("dragend", () => el.classList.remove("dragging"));
        el.addEventListener("dragover", (e) => {
          e.preventDefault();
          el.classList.add("drop-target");
        });
        el.addEventListener("dragleave", () => el.classList.remove("drop-target"));
        el.addEventListener("drop", (e) => {
          e.preventDefault();
          el.classList.remove("drop-target");
          if (!syntenyView) return;
          let rows = [];
          try {
            rows = JSON.parse(
              e.dataTransfer.getData("application/x-shredtools-label-rows") || "[]"
            );
          } catch (_) {
            rows = [];
          }
          if (!Array.isArray(rows) || !rows.length) {
            const from = parseInt(e.dataTransfer.getData("text/plain"), 10);
            if (Number.isFinite(from)) rows = [from];
          }
          rows = rows
            .map((r) => Number(r))
            .filter((r) => Number.isFinite(r) && r >= 0 && r < order.length)
            .sort((a, b) => a - b);
          if (!rows.length) return;
          const selectedCols = rows.map((r) => order[r]);
          const next = reorderLabelCluster(order, selectedCols, i);
          applyDisplayGenomeOrder(next);
          // Keep cluster selected at new positions.
          labelSelection = new Set(selectedCols);
          labelAnchorCol = selectedCols[0];
          renderSyntenyLabels(next.length, rh);
        });
        box.appendChild(el);
      }
      const spacer = document.createElement("div");
      spacer.style.height = `${axisPad}px`;
      box.appendChild(spacer);
    }

    /**
     * Display-row genomeOrder (plot columns) from current seqOrder ∩ selection.
     * Subset OK (deselected rows hide without replot). Returns null if a selected
     * genome was never denseloaded (needs Plot).
     */
    function canvasGenomeOrderFromUi() {
      if (!canvasPlotSeqs?.length) return null;
      const colOf = new Map(canvasPlotSeqs.map((si, i) => [si, i]));
      const selected = getSelectedSeqIndices();
      for (const si of selected) {
        if (!colOf.has(si)) return null;
      }
      const order = [];
      const seen = new Set();
      for (const si of selected) {
        const col = colOf.get(si);
        order.push(col);
        seen.add(si);
      }
      // Query column always stays visible even if unchecked in the picker.
      if (
        canvasQuerySeqIdx != null &&
        colOf.has(canvasQuerySeqIdx) &&
        !seen.has(canvasQuerySeqIdx)
      ) {
        order.unshift(colOf.get(canvasQuerySeqIdx));
      }
      return order.length ? order : null;
    }

    function buildExtractCanvasPayload(mumPayload, blocks) {
      const plotSeqs = mumPayload.seq_indices;
      const oc = mumPayload.other_coords;
      const qSi = mumPayload.query_seq_idx;
      const qCol = plotSeqs.indexOf(qSi);
      const coords = mumPayload.coords;

      const multilengths = plotSeqs.map((si) => {
        const g = getGenome(si);
        return (g?.contig_lengths || []).map((x) => Number(x) || 0);
      });
      const contigNames = plotSeqs.map((si) => {
        const g = getGenome(si);
        return (g?.contigs || []).map(String);
      });
      const order = identityOrder(multilengths);
      const segsAll = buildContigSegments(multilengths, contigNames, order, 0, null);
      // Windows in concat-global space (= other_coords); shift start → 0.
      const windows = plotSeqs.map((si) => {
        const w = oc[si];
        return w ? [w[0], w[1]] : null;
      });
      const segmentsByGenome = shiftSegmentsToExtract(segsAll, windows);

      const windowSpans = windows.map((w) => (w ? Math.max(1, w[1] - w[0]) : 1));
      const dataXMax = Math.max(1, ...windowSpans);
      const margins = lastMeta?.margins || { left: 0, right: 0 };
      const mL = Number(margins.left) || 0;
      const mR = Number(margins.right) || 0;
      const isInternal =
        lastMeta?.mode === "internal" || mL < 0 || mR < 0;

      const refOff = oc[qSi] ? oc[qSi][0] : 0;
      const regionX0 = coords[0] - refOff;
      const regionX1 = coords[1] - refOff;
      const endsByGenome = windowSpans.slice();

      let dataXMin;
      let dataXMaxPad;
      if (isInternal) {
        // Full requested query span on selected assembly; others stay extract windows.
        dataXMin = Math.min(0, regionX0);
        dataXMaxPad = Math.max(dataXMax, regionX1);
        if (qCol >= 0 && qCol < endsByGenome.length) {
          endsByGenome[qCol] = regionX1;
        }
        const qSegsShifted = segmentsByGenome[qCol] || [];
        if (qSegsShifted.length) {
          qSegsShifted[0] = {
            ...qSegsShifted[0],
            start: Math.min(qSegsShifted[0].start, regionX0),
          };
          const last = qSegsShifted.length - 1;
          qSegsShifted[last] = {
            ...qSegsShifted[last],
            end: Math.max(qSegsShifted[last].end, regionX1),
          };
        }
      } else {
        const padL = Math.max(0, mL);
        const padR = Math.max(0, mR);
        dataXMin = -padL;
        dataXMaxPad = dataXMax + padR;
      }

      const bounds = lastMeta?.bounds;
      let contigName = bounds?.contig != null ? String(bounds.contig) : `g${qSi}`;
      let local0 = bounds?.start != null ? Number(bounds.start) : 0;
      if (!(Number.isFinite(local0))) local0 = 0;
      // Prefer segment lookup for contig name at window start
      const qSegs = segsAll[qCol] || [];
      const wQ = windows[qCol];
      if (wQ) {
        for (const seg of qSegs) {
          if (wQ[0] >= seg.start && wQ[0] < seg.end) {
            contigName = seg.name;
            local0 = wQ[0] - seg.start;
            break;
          }
        }
      }

      const seqLengths = plotSeqs.map((si) => {
        const g = getGenome(si);
        if (!g?.contig_lengths) return dataXMax;
        return g.contig_lengths.reduce((a, b) => a + (Number(b) || 0), 0);
      });

      const genomeOrder = canvasGenomeOrderFromUi() || plotSeqs.map((_, i) => i);

      return {
        left: blocks.left,
        right: blocks.right,
        strands: blocks.strands,
        genomeOrder,
        seqLengths,
        centering: genomeOrder.map(() => 0),
        dataXMin,
        dataXMax: dataXMaxPad,
        segmentsByGenome,
        mode: "concat",
        viewKind: "extract",
        queryAxis: { seqIdx: qCol, contigName, local0 },
        extractRegion: { x0: regionX0, x1: regionX1, endsByGenome },
        focusRegion: { x0: Math.max(dataXMin, regionX0), x1: Math.min(dataXMaxPad, regionX1) },
        nBlocks: blocks.nBlocks,
        source: blocks.source,
      };
    }

    function pushCanvasExtract(payload, { saveHome = true } = {}) {
      const view = ensureSyntenyView();
      $("syntenyMain").classList.add("visible");
      view.setData(payload);
      canvasHasData = true;
      if (saveHome) {
        clearLabelSelection();
        canvasHome = {
          left: payload.left,
          right: payload.right,
          strands: payload.strands,
          genomeOrder: payload.genomeOrder.slice(),
          seqLengths: payload.seqLengths,
          segmentsByGenome: payload.segmentsByGenome,
          dataXMin: payload.dataXMin,
          dataXMax: payload.dataXMax,
          mode: payload.mode || "concat",
          viewKind: payload.viewKind || "extract",
          queryAxis: payload.queryAxis ? { ...payload.queryAxis } : null,
          extractRegion: payload.extractRegion
            ? {
                x0: payload.extractRegion.x0,
                x1: payload.extractRegion.x1,
                endsByGenome: payload.extractRegion.endsByGenome
                  ? payload.extractRegion.endsByGenome.slice()
                  : null,
              }
            : null,
          focusRegion: payload.focusRegion
            ? { ...payload.focusRegion }
            : null,
          centering: payload.centering ? payload.centering.slice() : null,
          nBlocks: payload.nBlocks,
          source: payload.source,
        };
        canvasNestWindows = null;
      }
      renderSyntenyLabels(payload.genomeOrder.length, view.rowH);
      showPlotDownload(true);
      showSyntenyReset(true);
    }

    /** Explain a (nearly) empty plot when there are too few MUMs to draw visible synteny. */
    function updateSparsePlotWarning(numMums) {
      const el = $("syntenyWarning");
      const n = Number(numMums);
      el.hidden = n > 2;
      if (el.hidden) {
        el.textContent = "";
        return;
      }
      const count = n === 0 ? "No multi-MUMs were" : n === 1 ? "Only 1 multi-MUM was" : `Only ${n} multi-MUMs were`;
      el.textContent =
        lastMeta?.mode === "internal"
          ? `Warning: ${count} found inside this interval, so the synteny plot may look empty.`
          : `Warning: ${count} found for this region: the markers flanking the interval, with none in between. ` +
            "The extracted coordinates are still reported in the Table and BED tabs.";
    }

    function setPlotLoading(on, text) {
      const wrap = $("plotLoading");
      wrap.classList.toggle("visible", !!on);
      wrap.hidden = !on;
      wrap.setAttribute("aria-busy", String(!!on));
      if (text) $("plotLoadingText").textContent = text;
      if (on) {
        $("syntenyMain").classList.remove("visible");
        $("syntenyHint").hidden = true;
        $("syntenyWarning").hidden = true;
      } else {
        $("syntenyHint").hidden = false;
      }
    }

    function clearSyntenyPlot() {
      setPlotLoading(false);
      $("syntenyWarning").hidden = true;
      showPlotDownload(false);
      showSyntenyReset(false);
      canvasHasData = false;
      canvasPlotSeqs = null;
      canvasQuerySeqIdx = null;
      canvasHome = null;
      canvasNestWindows = null;
      clearLabelSelection();
      showSelectTip({ active: false });
      $("syntenyMain").classList.remove("visible");
      $("syntenyLabels").innerHTML = "";
      const img = $("syntenyImg");
      img.removeAttribute("src");
      img.classList.remove("visible");
      $("syntenyHint").textContent =
        "Run a query, then click Plot for interactive Canvas synteny (Export PNG uses matplotlib).";
      $("syntenyHint").hidden = false;
    }

    function defaultSeqOrder() {
      return manifest.genomes.map((g) => g.seq_idx);
    }

    /** Selected genomes in UI/plot y-order (seqOrder), not sorted by seq_idx. */
    function getSelectedSeqIndices() {
      if (!manifest) return [];
      if (selectedSeqs && seqOrder) return seqOrder.filter((i) => selectedSeqs.has(i));
      if (selectedSeqs) return [...selectedSeqs];
      return defaultSeqOrder();
    }

    function getFilteredRows() {
      if (!lastRows || !manifest) return [];
      const keep = selectedSeqs ? selectedSeqs : new Set(manifest.genomes.map((g) => g.seq_idx));
      return lastRows.filter((r) => keep.has(r.seq_idx));
    }

    function fmtBp(n) {
      return Number.isFinite(n) ? Math.round(n).toLocaleString() : "";
    }

    function themeColor(name) {
      return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    }

    function updateThemeToggleLabel() {
      const dark = document.documentElement.dataset.theme === "dark";
      const btn = $("themeToggle");
      btn.setAttribute("aria-pressed", String(dark));
      btn.setAttribute("aria-label", dark ? "Dark mode on" : "Dark mode off");
      btn.title = dark ? "Dark mode on (click for light)" : "Light mode (click for dark)";
    }

    function applyTheme(theme) {
      document.documentElement.dataset.theme = theme;
      localStorage.setItem(THEME_KEY, theme);
      updateThemeToggleLabel();
      if ($("tabLengths").getAttribute("aria-selected") === "true") {
        renderLengthsView(getFilteredRows());
      }
    }

    updateThemeToggleLabel();
    $("themeToggle").addEventListener("click", () => {
      applyTheme(document.documentElement.dataset.theme === "dark" ? "light" : "dark");
    });

    /** Integer tick positions from 0 to maxY inclusive (for count axis). */
    function countAxisTicks(maxY, desiredSteps = 5) {
      if (maxY <= 0) return [0];
      const step = Math.max(1, Math.ceil(maxY / desiredSteps));
      const out = [];
      for (let v = 0; v <= maxY; v += step) out.push(v);
      if (out[out.length - 1] !== maxY) out.push(maxY);
      return out;
    }

    function renderLengthsView(rows) {
      const canvas = $("lengthsHistCanvas");
      const hint = $("lengthsHistHint");
      if (!canvas || !hint) return;
      const ctx = canvas.getContext("2d");
      const rr = Array.isArray(rows) ? rows : [];

      const panel = $("panelLengths");
      const rect = canvas.getBoundingClientRect();
      const cssW = Math.max(320, (panel && panel.offsetWidth) || rect.width || canvas.clientWidth || 800);
      const cssH = 240;
      const dpr = window.devicePixelRatio || 1;
      canvas.style.height = `${cssH}px`;
      canvas.width = Math.floor(cssW * dpr);
      canvas.height = Math.floor(cssH * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      if (rr.length === 0) {
        hint.textContent = "No output. Run a query or select assemblies in the sequence list.";
        ctx.fillStyle = themeColor("--hist-bg");
        ctx.fillRect(0, 0, cssW, cssH);
        return;
      }

      const lengths = rr.map(regionLength);
      const n = lengths.length;
      const minL = Math.min(...lengths);
      const maxL = Math.max(...lengths);
      hint.textContent = `Region lengths (bp) for ${n.toLocaleString()} assembly row(s): min ${fmtBp(minL)}, max ${fmtBp(maxL)}.`;

      let numBins = Math.min(LENGTH_HIST_NUM_BINS, Math.max(1, n));
      const counts = new Array(numBins).fill(0);
      const lo = minL;
      const hi = maxL;
      let step;
      if (hi === lo) {
        numBins = 1;
        step = 1;
        counts[0] = n;
      } else {
        step = (hi - lo) / numBins;
        for (const L of lengths) {
          let i = Math.floor((L - lo) / step);
          if (i < 0) i = 0;
          if (i >= numBins) i = numBins - 1;
          counts[i]++;
        }
      }

      const maxCount = Math.max(1, ...counts);
      const yTicks = countAxisTicks(maxCount, 5);
      const margin = { L: 58, R: 12, T: 20, B: 36 };
      const pw = cssW - margin.L - margin.R;
      const ph = cssH - margin.T - margin.B;
      const plotLeft = margin.L;
      const plotRight = margin.L + pw;
      const plotTop = margin.T;
      const plotBot = margin.T + ph;

      ctx.fillStyle = themeColor("--hist-bg");
      ctx.fillRect(0, 0, cssW, cssH);

      ctx.strokeStyle = themeColor("--hist-grid");
      ctx.lineWidth = 1;
      for (const tick of yTicks) {
        const y = plotBot - (tick / maxCount) * ph;
        ctx.beginPath();
        ctx.moveTo(plotLeft, y);
        ctx.lineTo(plotRight, y);
        ctx.stroke();
      }

      const bw = pw / numBins;
      ctx.fillStyle = themeColor("--accent-bar");
      for (let i = 0; i < numBins; i++) {
        const h = (counts[i] / maxCount) * ph;
        const x = plotLeft + i * bw + 1;
        const y = plotBot - h;
        const wbar = Math.max(0, bw - 2);
        if (h > 0) ctx.fillRect(x, y, wbar, h);
      }

      ctx.strokeStyle = themeColor("--hist-axis");
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(plotLeft, plotTop);
      ctx.lineTo(plotLeft, plotBot);
      ctx.lineTo(plotRight, plotBot);
      ctx.stroke();

      ctx.fillStyle = themeColor("--hist-label");
      ctx.font = "12px system-ui,sans-serif";
      ctx.textBaseline = "middle";
      ctx.textAlign = "right";
      for (const tick of yTicks) {
        const y = plotBot - (tick / maxCount) * ph;
        ctx.fillText(String(tick.toLocaleString()), plotLeft - 6, y);
      }

      ctx.save();
      ctx.translate(14, plotTop + ph / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText("Count", 0, 0);
      ctx.restore();

      ctx.textBaseline = "alphabetic";
      ctx.textAlign = "center";
      ctx.font = "12px system-ui,sans-serif";
      ctx.fillStyle = themeColor("--hist-label");
      const xTickY = cssH - 20;
      ctx.fillText(fmtBp(lo), plotLeft, xTickY);
      ctx.fillText(fmtBp(hi), plotRight, xTickY);
      if (hi !== lo) {
        const mid = (lo + hi) / 2;
        ctx.fillText(fmtBp(mid), plotLeft + pw / 2, xTickY);
      }
      ctx.font = "11px system-ui,sans-serif";
      ctx.fillStyle = themeColor("--hist-label-sub");
      ctx.fillText("Length (bp)", plotLeft + pw / 2, cssH - 6);
    }

    function setActiveTab(which) {
      const isTable = which === "table";
      const isBed = which === "bed";
      const isUnavail = which === "unavailable";
      const isLengths = which === "lengths";
      const isSynteny = which === "synteny";
      $("tabTable").setAttribute("aria-selected", String(isTable));
      $("tabBed").setAttribute("aria-selected", String(isBed));
      $("tabUnavailable").setAttribute("aria-selected", String(isUnavail));
      $("tabLengths").setAttribute("aria-selected", String(isLengths));
      $("tabSynteny").setAttribute("aria-selected", String(isSynteny));
      $("panelTable").classList.toggle("active", isTable);
      $("panelBed").classList.toggle("active", isBed);
      $("panelUnavailable").classList.toggle("active", isUnavail);
      $("panelLengths").classList.toggle("active", isLengths);
      $("panelSynteny").classList.toggle("active", isSynteny);
      if (isLengths) renderLengthsView(getFilteredRows());
    }

    $("tabTable").addEventListener("click", () => setActiveTab("table"));
    $("tabBed").addEventListener("click", () => setActiveTab("bed"));
    $("tabUnavailable").addEventListener("click", () => setActiveTab("unavailable"));
    $("tabLengths").addEventListener("click", () => setActiveTab("lengths"));
    $("tabSynteny").addEventListener("click", () => setActiveTab("synteny"));

    function renderIntervalsTable(rows) {
      const body = $("bedTableBody");
      body.innerHTML = "";
      const rr = Array.isArray(rows) ? rows : [];
      if (rr.length === 0) {
        const tr = document.createElement("tr");
        const td = document.createElement("td");
        td.colSpan = 5;
        td.className = "hint";
        td.textContent = "No output.";
        tr.appendChild(td);
        body.appendChild(tr);
        return;
      }
      for (const r of rr) {
        const genome = genomeDisplayForRow(r);
        const contig = contigDisplayForRow(r);
        const tr = document.createElement("tr");
        const tdG = document.createElement("td");
        tdG.textContent = genome;
        const tdC = document.createElement("td");
        tdC.className = "col-contig";
        tdC.textContent = contig;
        tdC.title = contig;
        const tdS = document.createElement("td");
        tdS.className = "mono";
        tdS.textContent = String(r?.start ?? "");
        const tdE = document.createElement("td");
        tdE.className = "mono";
        tdE.textContent = String(r?.end ?? "");
        const tdL = document.createElement("td");
        tdL.className = "mono";
        tdL.textContent = fmtBp(regionLength(r));
        tr.appendChild(tdG);
        tr.appendChild(tdC);
        tr.appendChild(tdS);
        tr.appendChild(tdE);
        tr.appendChild(tdL);
        body.appendChild(tr);
      }
    }

    function renderUnavailableTable(unavailable) {
      const body = $("unavailTableBody");
      body.innerHTML = "";
      const rows = Array.isArray(unavailable) ? unavailable : [];
      if (rows.length === 0) {
        const tr = document.createElement("tr");
        const td = document.createElement("td");
        td.colSpan = 3;
        td.className = "hint";
        td.textContent = "None.";
        tr.appendChild(td);
        body.appendChild(tr);
        return;
      }
      for (const r of rows) {
        const tr = document.createElement("tr");
        const asm = assemblyNameForSeq(r?.seq_idx);
        const genome = asm || prettyGenome(r?.label ?? `seq_${r?.seq_idx ?? ""}`);
        const c1 = prettyContig(String(r?.contig_a ?? ""));
        const c2 = prettyContig(String(r?.contig_b ?? ""));
        for (const v of [genome, c1, c2]) {
          const td = document.createElement("td");
          td.textContent = v;
          tr.appendChild(td);
        }
        body.appendChild(tr);
      }
    }

    const buildToSeqIdx = {
      "CHM13v2.0": 0,
      "GRCh38": 11,
    };
    const seqIdxToBuild = {
      0: "CHM13v2.0",
      11: "GRCh38",
    };
    const buildToGeneJson = {
      "CHM13v2.0": "data/annotations.genes.chm13.json",
      "GRCh38": "data/annotations.genes.grch38.json",
    };
    let syncingBuildGenome = false;
    let suppressGeneClear = false;
    let suppressRegionSync = false;

    function clearGeneIfUserEdit() {
      if (suppressGeneClear) return;
      if ($("geneQuery").value) $("geneQuery").value = "";
    }

    function clearIntervalFieldsIfGeneEdit() {
      if (suppressGeneClear) return;
      suppressRegionSync = true;
      try {
        $("region").value = "";
        $("start").value = "";
        $("end").value = "";
      } finally {
        queueMicrotask(() => {
          suppressRegionSync = false;
          refreshRegionValidation();
        });
      }
    }

    function setGeneStatus(msg) {
      $("geneStatus").textContent = msg || "";
    }

    async function loadGeneIndexForBuild(build) {
      const buildKey = String(build || "");
      const rel = buildToGeneJson[buildKey];
      if (!rel) {
        geneIndex = null;
        setGeneStatus("Unknown build.");
        return;
      }
      try {
        setGeneStatus("Loading genes…");
        const res = await fetch(new URL(rel, base));
        if (!res.ok) throw new Error(`fetch failed (${res.status})`);
        const parsed = await res.json();
        const idx = parsed?.[buildKey] ?? null;
        if (!idx || typeof idx !== "object") throw new Error("missing build key in JSON");
        geneIndex = idx;
        const n = Object.keys(geneIndex).length;
        setGeneStatus(`Loaded ${n.toLocaleString()} genes.`);
        fillGeneDatalist();
      } catch (e) {
        geneIndex = null;
        setGeneStatus(`Gene load error: ${String(e?.message ?? e)}`);
      }
    }

    async function loadGeneIndexFromAnnotation(build) {
      const tab = activeTab();
      const buildKey = String(build || "");
      const root = tab?.annotationJson;
      if (!root || typeof root !== "object") {
        geneIndex = null;
        setGeneStatus("No annotation loaded.");
        return;
      }
      const idx = root[buildKey];
      if (!idx || typeof idx !== "object") {
        geneIndex = null;
        setGeneStatus("Unknown build in annotation.");
        return;
      }
      geneIndex = idx;
      const n = Object.keys(geneIndex).length;
      setGeneStatus(`Loaded ${n.toLocaleString()} genes.`);
      fillGeneDatalist();
    }

    function fillGeneDatalist() {
      const dl = $("geneList");
      dl.innerHTML = "";
      if (!geneIndex) return;
      const genes = Object.keys(geneIndex);
      genes.sort();
      const frag = document.createDocumentFragment();
      for (const g of genes) {
        const opt = document.createElement("option");
        opt.value = g;
        frag.appendChild(opt);
      }
      dl.appendChild(frag);
    }

    function ensureContigValue(contig) {
      const sel = $("contig");
      const want = String(contig || "");
      const hasChr = want.startsWith("chr");
      const alt = hasChr ? want.slice(3) : `chr${want}`;
      for (const o of Array.from(sel.options)) {
        const v = String(o.value || "");
        const pc = prettyContig(v);
        if (v === want || v === alt || pc === want || pc === alt) return v;
      }
      return null;
    }

    function setGeneUiVisible(visible) {
      const show = !!visible;
      $("buildRow").style.display = show ? "" : "none";
      $("geneRow").style.display = show ? "" : "none";
      $("build").disabled = !show;
      $("geneQuery").disabled = !show;
      if (!show) {
        $("geneQuery").value = "";
        $("geneList").innerHTML = "";
        geneIndex = null;
        setGeneStatus("");
      }
    }

    function parseRegion(text) {
      const s = String(text || "").trim();
      // Accept UCSC-like contig:start-end with optional commas/underscores/spaces.
      const m = /^([^:]+)\s*:\s*([0-9][0-9,_]*)\s*-\s*([0-9][0-9,_]*)\s*$/.exec(s);
      if (!m) return { ok: false, error: "Expected CONTIG:START-END" };
      const contig = m[1].trim();
      const start = Number(String(m[2]).replace(/[,_]/g, ""));
      const end = Number(String(m[3]).replace(/[,_]/g, ""));
      if (!Number.isFinite(start) || !Number.isFinite(end)) return { ok: false, error: "Start/end must be numbers" };
      if (start < 0 || end < 0 || start >= end) {
        return { ok: false, error: "Need start < end (half-open: end is exclusive, same as shredtools -r)" };
      }
      return { ok: true, contig, start: Math.trunc(start), end: Math.trunc(end) };
    }

    function getGenome(seqIdx) {
      if (!manifest?.genomes) return null;
      return manifest.genomes.find((x) => x.seq_idx === seqIdx) ?? null;
    }

    function contigLength(seqIdx, contigValue) {
      const g = getGenome(seqIdx);
      if (!g?.contigs || !g?.contig_lengths) return null;
      const i = g.contigs.indexOf(contigValue);
      if (i < 0) return null;
      return g.contig_lengths[i];
    }

    function validateHalfOpenInterval(contig, start, end, L) {
      const c = String(contig || "");
      const s = Math.trunc(Number(start));
      const e = Math.trunc(Number(end));
      if (!Number.isFinite(L) || L < 0) {
        return { ok: false, error: "Contig length unknown." };
      }
      if (!(0 <= s && s < e && e <= L)) {
        return {
          ok: false,
          error:
            `Region ${s}-${e} is invalid for contig ${prettyContig(c)} with length ${fmtBp(L)} ` +
            "(expected half-open [start, end) in contig coordinates)",
        };
      }
      return { ok: true, start: s, end: e };
    }

    function resolveIntervalInputs() {
      if (!manifest) return { ok: false, error: "Still loading…" };
      const seqIdx = parseInt($("genome").value, 10);
      if (!Number.isFinite(seqIdx)) return { ok: false, error: "No genome selected." };

      const regionText = String($("region").value || "").trim();
      if (regionText) {
        const parsed = parseRegion(regionText);
        if (!parsed.ok) return { ok: false, error: parsed.error };
        const contigWanted = ensureContigValue(parsed.contig);
        if (!contigWanted) {
          return { ok: false, error: `Invalid contig for selected genome: ${parsed.contig}` };
        }
        return {
          ok: true,
          seqIdx,
          contig: contigWanted,
          start: parsed.start,
          end: parsed.end,
          source: "region",
        };
      }

      const contig = $("contig").value;
      const start = Number($("start").value);
      const end = Number($("end").value);
      if (!contig) return { ok: false, error: "No contig selected." };
      if (!Number.isFinite(start) || !Number.isFinite(end)) {
        return { ok: false, error: "Start/end must be numbers." };
      }
      if (start >= end) {
        return { ok: false, error: "Need start < end (half-open: end is exclusive)." };
      }
      return {
        ok: true,
        seqIdx,
        contig,
        start: Math.trunc(start),
        end: Math.trunc(end),
        source: "fields",
      };
    }

    function validateResolvedInterval() {
      const resolved = resolveIntervalInputs();
      if (!resolved.ok) return resolved;
      const L = contigLength(resolved.seqIdx, resolved.contig);
      if (L == null) {
        return { ok: false, error: "Contig not found for selected genome." };
      }
      const bounds = validateHalfOpenInterval(
        resolved.contig,
        resolved.start,
        resolved.end,
        L
      );
      if (!bounds.ok) return bounds;
      return {
        ok: true,
        seqIdx: resolved.seqIdx,
        contig: resolved.contig,
        start: bounds.start,
        end: bounds.end,
        contigLen: L,
      };
    }

    function setInputInvalid(el, invalid) {
      el.classList.toggle("input-invalid", !!invalid);
    }

    function updateContigLengthLabel(contigValue) {
      const el = $("contigLen");
      if (!manifest) {
        el.textContent = "";
        return;
      }
      const seqIdx = parseInt($("genome").value, 10);
      const contig = contigValue ?? $("contig").value;
      const L = contigLength(seqIdx, contig);
      el.textContent = L != null ? `${fmtBp(L)} bp` : "";
    }

    function refreshRegionValidation() {
      if (!manifest) return;
      // Skip while lengths UI is still locked; Full contig locks start/end on purpose.
      if ($("genome").disabled) return;
      const resolved = resolveIntervalInputs();
      const v = resolved.ok ? validateResolvedInterval() : resolved;
      const invalid = !v.ok;
      setInputInvalid($("start"), invalid);
      setInputInvalid($("end"), invalid);
      setInputInvalid($("region"), invalid && String($("region").value || "").trim() !== "");
      $("run").disabled = invalid;
      if (resolved.ok) {
        updateContigLengthLabel(resolved.contig);
      } else {
        updateContigLengthLabel();
      }
    }

    function updateRegionFromFields() {
      if (suppressRegionSync) return;
      const contigRaw = String($("contig").value || "");
      const contig = prettyContig(contigRaw);
      const start = String($("start").value || "").trim();
      const end = String($("end").value || "").trim();
      if (!contig || !start || !end) return;
      const sNum = Number(start);
      const eNum = Number(end);
      if (!Number.isFinite(sNum) || !Number.isFinite(eNum) || sNum >= eNum) return;
      suppressRegionSync = true;
      try {
        $("region").value = `${contig}:${Math.trunc(sNum)}-${Math.trunc(eNum)}`;
      } finally {
        queueMicrotask(() => {
          suppressRegionSync = false;
        });
      }
    }

    function applyFullContigSelection() {
      if (!$("fullContig")?.checked) return false;
      if (!manifest) return false;
      const seqIdx = parseInt($("genome").value, 10);
      const contig = $("contig").value;
      const L = contigLength(seqIdx, contig);
      if (!(Number.isFinite(L) && L > 0)) return false;
      suppressRegionSync = true;
      try {
        $("start").value = "0";
        $("end").value = String(L);
        $("start").disabled = true;
        $("end").disabled = true;
        const pretty = prettyContig(contig);
        $("region").value = `${pretty}:0-${L}`;
      } finally {
        queueMicrotask(() => {
          suppressRegionSync = false;
        });
      }
      return true;
    }

    function syncFullContigCheckboxFromFields() {
      const cb = $("fullContig");
      if (!cb || cb.disabled) return;
      if (!manifest) {
        cb.checked = false;
        return;
      }
      const seqIdx = parseInt($("genome").value, 10);
      const contig = $("contig").value;
      const L = contigLength(seqIdx, contig);
      const s = Math.trunc(Number($("start").value));
      const e = Math.trunc(Number($("end").value));
      const isFull = Number.isFinite(L) && L > 0 && s === 0 && e === L;
      if (cb.checked !== isFull) cb.checked = isFull;
      if (cb.checked) {
        $("start").disabled = true;
        $("end").disabled = true;
      }
    }

    function maybeUpdateFieldsFromRegionLive() {
      if (suppressRegionSync) return;
      const txt = String($("region").value || "").trim();
      if (!txt) return;
      const parsed = parseRegion(txt);
      if (!parsed.ok) return; // allow partial typing without fighting the user
      const contigWanted = ensureContigValue(parsed.contig);
      if (!contigWanted) return;
      suppressRegionSync = true;
      try {
        $("contig").value = contigWanted;
        $("start").value = String(parsed.start);
        $("end").value = String(parsed.end);
        syncFullContigCheckboxFromFields();
      } finally {
        queueMicrotask(() => {
          suppressRegionSync = false;
        });
      }
    }

    function applyGene(gene) {
      const g = String(gene || "").trim();
      if (!g) return;
      if (!geneIndex) {
        status("Genes not loaded yet.");
        return;
      }
      const hits = geneIndex[g];
      if (!hits || hits.length === 0) {
        status("Gene not found.", g);
        return;
      }
      const hit = hits[0];
      let contigWanted = ensureContigValue(hit.contig);
      if (!contigWanted) {
        const found = findGenomeForContig(hit.contig);
        if (found) {
          syncingBuildGenome = true;
          try {
            $("genome").value = String(found.seqIdx);
            syncContigOptions();
          } finally {
            syncingBuildGenome = false;
          }
          contigWanted = found.contig;
        }
      }
      if (!contigWanted) {
        status("Contig not available for selected genome.", String(hit.contig));
        return;
      }
      suppressGeneClear = true;
      suppressRegionSync = true;
      try {
        $("contig").value = contigWanted;
        $("start").value = String(hit.start);
        $("end").value = String(hit.end);
      } finally {
        // let the current call stack finish (change/input events) before re-enabling clears
        queueMicrotask(() => {
          suppressGeneClear = false;
          suppressRegionSync = false;
          // Now that sync is re-enabled, update Region to match the gene-selected interval.
          updateRegionFromFields();
          refreshRegionValidation();
        });
      }
      status("Interval set from gene.", `${g} → ${contigWanted}:${hit.start}-${hit.end}`);
    }

    async function initLengthsUI() {
      status("Parsing lengths…", `building dropdowns (elapsed ${secs()})`);
      const jsonStr = String(await pyodide.runPythonAsync(`import app; app.describe_ui()`));
      manifest = JSON.parse(jsonStr);
      const tab = activeTab();
      if (tabHasGeneAnnotations(tab)) {
        applyAssemblyLabelsToManifest(manifest, tab.assemblyLabels);
      }
      fillGenomeOptions();
      syncContigOptions();
      initSeqPicker();
      $("start").disabled = false;
      $("end").disabled = false;
      if ($("fullContig")) $("fullContig").disabled = false;
      $("region").disabled = false;
      $("run").disabled = false;
      $("lucky").disabled = false;
      $("lengthsHint").textContent = "";
      refreshRegionValidation();
      status("Lengths loaded. Set interval and click Run.", `elapsed ${secs()}`);
      // Gene UI visibility + loading is driven by the selected genome (seq_idx).
      $("genome").dispatchEvent(new Event("change"));
    }

    async function loadPangenomeAndInitUI(key) {
      const opt = pangenomeList.find((o) => o.key === key);
      if (!opt) throw new Error(`Unknown pangenome: ${key}`);
      status("Switching pangenome…", opt.label);
      const prevPyKey = await getActivePangenomeKey();
      await setActivePangenomeKey(key);
      try {
        await initLengthsUI();
      } catch (e) {
        try {
          if (prevPyKey && prevPyKey !== key) await setActivePangenomeKey(prevPyKey);
        } catch (_) {
          /* ignore */
        }
        markQueryUiUnloaded("Pangenome switch failed (see status).");
        throw e;
      }
    }

    function updateSeqSummary() {
      const n = manifest?.genomes?.length ?? 0;
      const selN = selectedSeqs ? selectedSeqs.size : 0;
      const all = selN === n;
      const customOrder =
        seqOrder &&
        seqOrder.length === n &&
        seqOrder.some((si, i) => si !== manifest.genomes[i]?.seq_idx);
      const base = all ? `Sequences: all (${n})` : `Sequences: ${selN}/${n}`;
      $("seqSummary").textContent = customOrder ? `${base} · custom order` : base;
    }

    function applyCanvasGenomeOrderLive() {
      if (!canvasHasData || !syntenyView || !canvasPlotSeqs) return false;
      const order = canvasGenomeOrderFromUi();
      if (!order?.length) return false;
      // Avoid re-entrant renderSeqList from applyDisplayGenomeOrder.
      syntenyView.setGenomeOrder(order);
      renderSyntenyLabels(order.length, syntenyView.rowH);
      return true;
    }

    function hintReplotIfNeeded() {
      if (!canvasHasData) return;
      $("syntenyHint").textContent =
        "Sequence selection changed — click Plot to redraw Canvas.";
      $("syntenyHint").hidden = false;
    }

    function onSeqOrderChanged() {
      clearLabelSelection();
      updateSeqSummary();
      renderSeqList();
      if (!applyCanvasGenomeOrderLive()) hintReplotIfNeeded();
    }

    function visibleSeqOrder() {
      const q = String($("seqFilter").value || "").toLowerCase().trim();
      const byIdx = new Map(manifest.genomes.map((g) => [g.seq_idx, g]));
      const order = seqOrder || defaultSeqOrder();
      return order.filter((si) => {
        const g = byIdx.get(si);
        if (!g) return false;
        if (!q) return true;
        return prettyGenome(g.label).toLowerCase().includes(q);
      });
    }

    /** Swap seqIdx with neighbor in seqOrder (dir -1 = up / earlier y, +1 = down). */
    function moveSeqInOrder(seqIdx, dir) {
      if (!seqOrder) return;
      const visible = visibleSeqOrder();
      const vi = visible.indexOf(seqIdx);
      if (vi < 0) return;
      const vj = vi + dir;
      if (vj < 0 || vj >= visible.length) return;
      const i = seqOrder.indexOf(seqIdx);
      const j = seqOrder.indexOf(visible[vj]);
      if (i < 0 || j < 0) return;
      const tmp = seqOrder[i];
      seqOrder[i] = seqOrder[j];
      seqOrder[j] = tmp;
      onSeqOrderChanged();
    }

    function moveQueryFirst() {
      if (!seqOrder) return;
      const qi = parseInt($("genome").value, 10);
      if (!Number.isFinite(qi)) return;
      const i = seqOrder.indexOf(qi);
      if (i < 0) {
        seqOrder.unshift(qi);
      } else if (i > 0) {
        seqOrder.splice(i, 1);
        seqOrder.unshift(qi);
      } else {
        return;
      }
      onSeqOrderChanged();
    }

    function resetSeqOrder() {
      if (!manifest) return;
      seqOrder = defaultSeqOrder();
      onSeqOrderChanged();
    }

    function applySeqFilterToOutput() {
      if (!lastRows) return;
      const keep = selectedSeqs ? selectedSeqs : new Set(manifest.genomes.map((g) => g.seq_idx));
      const rows = lastRows.filter((r) => keep.has(r.seq_idx));
      const bedText = rows.map((r) => bedLineForRow(r)).join("");
      $("out").value = bedText;
      renderIntervalsTable(rows);
      if ($("tabLengths").getAttribute("aria-selected") === "true") {
        renderLengthsView(rows);
      }
    }

    function renderSeqList() {
      const q = String($("seqFilter").value || "").toLowerCase().trim();
      const list = $("seqList");
      list.innerHTML = "";
      const frag = document.createDocumentFragment();
      const order = seqOrder || defaultSeqOrder();
      const byIdx = new Map(manifest.genomes.map((g) => [g.seq_idx, g]));
      const visible = [];
      for (const seqIdx of order) {
        const g = byIdx.get(seqIdx);
        if (!g) continue;
        const label = prettyGenome(g.label);
        if (q && !label.toLowerCase().includes(q)) continue;
        visible.push(g);
      }
      visible.forEach((g, visPos) => {
        const id = `seq_${g.seq_idx}`;
        const row = document.createElement("div");
        row.className = "seq-row";
        row.dataset.seqIdx = String(g.seq_idx);

        const cb = document.createElement("input");
        cb.type = "checkbox";
        cb.id = id;
        cb.checked = selectedSeqs.has(g.seq_idx);
        cb.addEventListener("change", () => {
          if (cb.checked) selectedSeqs.add(g.seq_idx);
          else selectedSeqs.delete(g.seq_idx);
          clearLabelSelection();
          updateSeqSummary();
          applySeqFilterToOutput();
          if (!applyCanvasGenomeOrderLive()) hintReplotIfNeeded();
        });
        const lab = document.createElement("label");
        lab.htmlFor = id;
        lab.textContent = prettyGenome(g.label);

        const controls = document.createElement("span");
        controls.className = "seq-order-btns";
        const up = document.createElement("button");
        up.type = "button";
        up.className = "seq-order-btn";
        up.title = "Move up in plot order";
        up.setAttribute("aria-label", `Move ${prettyGenome(g.label)} up`);
        up.textContent = "↑";
        up.disabled = visPos === 0;
        up.addEventListener("click", () => moveSeqInOrder(g.seq_idx, -1));
        const down = document.createElement("button");
        down.type = "button";
        down.className = "seq-order-btn";
        down.title = "Move down in plot order";
        down.setAttribute("aria-label", `Move ${prettyGenome(g.label)} down`);
        down.textContent = "↓";
        down.disabled = visPos === visible.length - 1;
        down.addEventListener("click", () => moveSeqInOrder(g.seq_idx, 1));
        controls.appendChild(up);
        controls.appendChild(down);

        row.appendChild(cb);
        row.appendChild(lab);
        row.appendChild(controls);
        frag.appendChild(row);
      });
      list.appendChild(frag);
    }

    function initSeqPicker() {
      seqOrder = defaultSeqOrder();
      selectedSeqs = new Set(seqOrder);
      updateSeqSummary();
      renderSeqList();

      $("seqAll").onclick = () => {
        selectedSeqs = new Set(manifest.genomes.map((g) => g.seq_idx));
        clearLabelSelection();
        updateSeqSummary();
        renderSeqList();
        applySeqFilterToOutput();
        if (!applyCanvasGenomeOrderLive()) hintReplotIfNeeded();
      };
      $("seqNone").onclick = () => {
        selectedSeqs = new Set();
        clearLabelSelection();
        updateSeqSummary();
        renderSeqList();
        applySeqFilterToOutput();
        if (!applyCanvasGenomeOrderLive()) hintReplotIfNeeded();
      };
      $("seqResetOrder").onclick = () => resetSeqOrder();
      $("seqQueryFirst").onclick = () => moveQueryFirst();
      $("seqFilter").oninput = () => renderSeqList();
    }

    function fillGenomeOptions() {
      const sel = $("genome");
      sel.innerHTML = "";
      for (const g of manifest.genomes) {
        const o = document.createElement("option");
        o.value = String(g.seq_idx);
        o.textContent = `${prettyGenome(g.label)} (seq ${g.seq_idx})`;
        sel.appendChild(o);
      }
      sel.disabled = false;
    }

    function syncContigOptions() {
      const gi = parseInt($("genome").value, 10);
      const g = manifest.genomes.find((x) => x.seq_idx === gi);
      const sel = $("contig");
      sel.innerHTML = "";
      for (const c of g.contigs) {
        const o = document.createElement("option");
        o.value = c;
        o.textContent = prettyContig(c);
        sel.appendChild(o);
      }
      sel.disabled = false;
      refreshRegionValidation();
    }

    $("pangenome").addEventListener("change", async () => {
      const key = $("pangenome").value;
      $("pangenome").disabled = true;
      $("genome").disabled = true;
      $("contig").disabled = true;
      $("run").disabled = true;
      $("lucky").disabled = true;
      $("start").disabled = true;
      $("end").disabled = true;
      if ($("fullContig")) {
        $("fullContig").checked = false;
        $("fullContig").disabled = true;
      }
      $("region").disabled = true;
      lastRows = null;
      lastMeta = null;
      lastUnavailable = null;
      $("out").value = "";
      $("bounds").textContent = "";
      renderIntervalsTable([]);
      renderUnavailableTable([]);
      renderLengthsView([]);
      showPlotButton(false);
      showFastaDownloadButton(false);
      clearFastaSave();
      clearSyntenyPlot();
      try {
        await loadPangenomeAndInitUI(key);
        status("Pangenome switched.", `elapsed ${secs()}`);
      } catch (e) {
        $("lengthsHint").textContent = "Pangenome switch failed (see status).";
        status("Error", String(e?.message ?? e));
      } finally {
        $("pangenome").disabled = false;
      }
    });

    $("genome").addEventListener("change", () => {
      if (!manifest) return;
      syncContigOptions();
      refreshRegionValidation();
      if (selectedSeqs) renderSeqList();
      const seqIdx = parseInt($("genome").value, 10);
      const tab = activeTab();
      if (tabHasGeneAnnotations(tab)) {
        if (!syncingBuildGenome) {
          setGeneUiVisible(true);
        }
      } else if (tab?.kind === "human") {
        const build = seqIdxToBuild[seqIdx];
        const eligible = build != null;
        setGeneUiVisible(eligible);
        if (eligible && !syncingBuildGenome) {
          syncingBuildGenome = true;
          try {
            $("build").value = build;
          } finally {
            syncingBuildGenome = false;
          }
          // Load genes for this build (async) and clear any previous gene selection.
          $("geneQuery").value = "";
          loadGeneIndexForBuild(build);
        }
      } else {
        setGeneUiVisible(false);
      }
      // Warm the bumbl index for this genome so subsequent Runs are faster.
      (async () => {
        const epoch = beginStatus();
        const w0 = performance.now();
        statusAt(epoch, "Loading genome index…", `seq ${seqIdx} (elapsed ${secs(w0)})`);
        try {
          await pyodide.runPythonAsync(`
import app
await app.warm_index(${seqIdx})
          `);
          statusAt(epoch, "Ready.", `index cached for seq ${seqIdx}`);
        } catch (e) {
          statusAt(epoch, "Error", String(e?.message ?? e));
        }
      })();
    });

    $("build").addEventListener("change", async () => {
      if (!manifest) return;
      const build = $("build").value;
      const tab = activeTab();
      if (tabHasGeneAnnotations(tab)) {
        $("geneQuery").value = "";
        await loadGeneIndexFromAnnotation(build);
        return;
      }
      if (tab?.kind !== "human") return;
      const seqIdx = buildToSeqIdx[build];
      if (!syncingBuildGenome && Number.isFinite(seqIdx)) {
        syncingBuildGenome = true;
        $("genome").value = String(seqIdx);
        $("genome").dispatchEvent(new Event("change"));
        syncingBuildGenome = false;
      }
      $("geneQuery").value = "";
      await loadGeneIndexForBuild(build);
    });

    $("geneQuery").addEventListener("input", () => {
      if (!manifest) return;
      clearIntervalFieldsIfGeneEdit();
    });

    $("geneQuery").addEventListener("change", () => {
      if (!manifest) return;
      applyGene($("geneQuery").value);
    });

    $("region").addEventListener("input", () => {
      clearGeneIfUserEdit();
      maybeUpdateFieldsFromRegionLive();
      refreshRegionValidation();
    });
    $("contig").addEventListener("change", () => {
      clearGeneIfUserEdit();
      if ($("fullContig")?.checked) {
        applyFullContigSelection();
      } else {
        updateRegionFromFields();
      }
      refreshRegionValidation();
    });
    $("start").addEventListener("input", () => {
      clearGeneIfUserEdit();
      if ($("fullContig")) $("fullContig").checked = false;
      $("start").disabled = false;
      $("end").disabled = false;
      updateRegionFromFields();
      refreshRegionValidation();
    });
    $("end").addEventListener("input", () => {
      clearGeneIfUserEdit();
      if ($("fullContig")) $("fullContig").checked = false;
      $("start").disabled = false;
      $("end").disabled = false;
      updateRegionFromFields();
      refreshRegionValidation();
    });
    $("fullContig")?.addEventListener("change", () => {
      clearGeneIfUserEdit();
      if ($("fullContig").checked) {
        applyFullContigSelection();
      } else {
        $("start").disabled = false;
        $("end").disabled = false;
      }
      refreshRegionValidation();
    });

    function randomInt(maxExclusive) {
      return Math.floor(Math.random() * maxExclusive);
    }

    function pickWeightedIndex(weights) {
      let total = 0;
      for (const w of weights) total += w;
      if (!(total > 0)) return 0;
      let r = Math.random() * total;
      for (let i = 0; i < weights.length; i++) {
        r -= weights[i];
        if (r <= 0) return i;
      }
      return weights.length - 1;
    }

    function pickLuckyInterval() {
      const genomes = manifest?.genomes;
      if (!genomes?.length) return null;
      const g = genomes[randomInt(genomes.length)];
      const lengths = (g.contig_lengths || []).map((x) => Number(x));
      if (!g.contigs?.length || lengths.length !== g.contigs.length) return null;
      // Length-weighted so short scaffolds are not over-sampled.
      const minUseful = 1000;
      const weights = lengths.map((L) => (Number.isFinite(L) && L >= minUseful ? L : 0));
      const ci =
        weights.some((w) => w > 0) ? pickWeightedIndex(weights) : randomInt(g.contigs.length);
      const contig = g.contigs[ci];
      const L = lengths[ci];
      if (!(Number.isFinite(L) && L >= 1)) return null;
      const maxWin = Math.min(100_000, L);
      const minWin = Math.min(10_000, maxWin);
      const win = minWin + randomInt(maxWin - minWin + 1);
      const start = randomInt(L - win + 1);
      return {
        seqIdx: g.seq_idx,
        contig,
        start,
        end: start + win,
        label: prettyGenome(g.label),
      };
    }

    function applyLuckyInterval(pick) {
      if (!pick) return false;
      suppressGeneClear = true;
      suppressRegionSync = true;
      try {
        if ($("geneQuery").value) $("geneQuery").value = "";
        $("genome").value = String(pick.seqIdx);
        $("genome").dispatchEvent(new Event("change"));
        $("contig").value = pick.contig;
        $("start").value = String(pick.start);
        $("end").value = String(pick.end);
        $("region").value = `${prettyContig(pick.contig)}:${pick.start}-${pick.end}`;
      } finally {
        suppressGeneClear = false;
        suppressRegionSync = false;
      }
      refreshRegionValidation();
      return true;
    }

    $("lucky").addEventListener("click", () => {
      if (!manifest) {
        status("Still loading…");
        return;
      }
      const pick = pickLuckyInterval();
      if (!pick || !applyLuckyInterval(pick)) {
        status("Could not pick a random region.");
        return;
      }
      status(
        "Feeling lucky…",
        `${pick.label} ${prettyContig(pick.contig)}:${pick.start}-${pick.end}`
      );
      $("run").click();
    });

    $("run").addEventListener("click", async () => {
      if (!manifest) {
        status("Still loading…");
        return;
      }
      const v = validateResolvedInterval();
      if (!v.ok) {
        refreshRegionValidation();
        status("Invalid interval.", v.error);
        return;
      }
      const { seqIdx, contig, start, end, contigLen } = v;
      const rangeStr = `${contig}:${start}-${end}`;
      const isFullContig =
        Boolean($("fullContig")?.checked) ||
        (Number.isFinite(contigLen) && start === 0 && end === contigLen);
      // Full contig / telomere-edge queries almost always need internal anchors.
      const useInternal = Boolean($("internal")?.checked) || isFullContig;
      const epoch = beginStatus();
      const q0 = performance.now();
      statusAt(epoch, "Querying…", `HTTP Range reads to S3 (query ${secs(q0)})`);
      $("out").value = "";
      $("bounds").textContent = "";
      showPlotButton(false);
      showFastaDownloadButton(false);
      clearFastaSave();
      clearSyntenyPlot();
      lastRows = null;
      renderIntervalsTable([]);
      renderUnavailableTable([]);
      renderLengthsView([]);
      try {
        const resultJson = String(
          await pyodide.runPythonAsync(`
import app
await app.run_with_bounds(${seqIdx}, ${JSON.stringify(rangeStr)}, None, ${useInternal ? "True" : "False"})
          `)
        );
        const result = JSON.parse(resultJson);
        if (result.error) {
          statusAt(epoch, "Could not run query.", result.error);
          $("out").value = "";
          showPlotButton(false);
          showFastaDownloadButton(false);
          clearFastaSave();
          clearSyntenyPlot();
          renderIntervalsTable([]);
          renderUnavailableTable([]);
          renderLengthsView([]);
          lastRows = null;
          lastMeta = null;
          lastUnavailable = null;
          return;
        }
        lastRows = result.rows ?? [];
        lastMeta = result;
        lastUnavailable = result.unavailable ?? [];
        applySeqFilterToOutput();
        renderUnavailableTable(lastUnavailable);
        let mumSliceSummary = "";
        if (result.mum_slices) {
          mumSliceSummary = `Loaded ${result.mum_slices.mums} MUMs, ${result.mum_slices.chunks} chunks`;
          console.log(`[shredtools] mum slices: ${mumSliceSummary}`);
        }
        const b = [];
        if (result.bounds) {
          b.push(`Bounds (selected genome): ${result.bounds.contig}:${result.bounds.start}-${result.bounds.end}`);
        }
        if (result.margins) {
          b.push(`Margins: left ${result.margins.left}, right ${result.margins.right}`);
        }
        if (result.internal_fallback) {
          b.push(
            "No bounding MUMs found; using an internal zoom region instead."
          );
        } else if (result.mode === "internal") {
          b.push("Mode: internal");
        }
        $("bounds").textContent = b.join(" | ");
        statusAt(epoch, "Done.", `query ${secs(q0)}${mumSliceSummary ? ` | ${mumSliceSummary}` : ""}`);
        showPlotButton(true);
        showFastaDownloadButton(true);
        clearFastaSave();
        clearSyntenyPlot();
        setActiveTab("table");
      } catch (err) {
        console.error(err);
        const msg = err?.message ?? String(err);
        statusAt(epoch, "Error", msg);
        $("out").value = "";
        showPlotButton(false);
        showFastaDownloadButton(false);
        clearFastaSave();
        clearSyntenyPlot();
        renderIntervalsTable([]);
        renderUnavailableTable([]);
        lastRows = null;
        lastMeta = null;
        lastUnavailable = null;
        renderLengthsView([]);
      }
    });

    $("fastaSaveBtn").addEventListener("click", () => {
      if (!lastFastaBlob) return;
      triggerDownload(lastFastaBlob, lastFastaFilename);
      status("FASTA saved.", lastFastaFilename);
    });

    $("fastaCancelBtn").addEventListener("click", () => {
      if (!fastaBuildAbort) return;
      fastaBuildAbort.abort();
      status("Cancelling FASTA build…", "");
    });

    $("fastaDownloadBtn").addEventListener("click", async () => {
      const rows = getFilteredRows();
      if (!rows.length) {
        status("Nothing to download.", "Select at least one assembly with results.");
        return;
      }
      const btn = $("fastaDownloadBtn");
      const runBtn = $("run");
      const gzipCb = $("fastaGzip");
      btn.disabled = true;
      runBtn.disabled = true;
      gzipCb.disabled = true;
      const useGzip = gzipCb.checked;
      const q0 = performance.now();
      fastaBuildAbort = new AbortController();
      showFastaCancelButton(true);
      setFastaProgress(true, 0, rows.length, "", "start");
      status("Building FASTA…", `0/${rows.length}`);
      try {
        const { file, written, skipped, mode, gzip } = await buildMultifasta(rows, {
          gzip: useGzip,
          signal: fastaBuildAbort.signal,
          onProgress({ done, total, label, phase }) {
            setFastaProgress(true, done, total, label, phase);
            const phaseLabel = phase === "write" ? "Writing" : "Fetching";
            status("Building FASTA…", `${phaseLabel} ${done}/${total}${label ? `: ${label}` : ""}`);
          },
        });
        setFastaProgress(false);
        if (!written) {
          const detail = skipped.map((s) => `${s.label}: ${s.reason}`).join("; ");
          status("FASTA build failed.", detail || "No sequences fetched.");
          return;
        }
        clearFastaSave();
        lastFastaGzip = !!gzip;
        const mime = lastFastaGzip ? "application/gzip" : "text/plain";
        lastFastaBlob = file instanceof Blob ? file : new Blob([file], { type: mime });
        lastFastaFilename = fastaDownloadFilename(lastMeta?.bounds, lastFastaGzip);
        showFastaSaveButton(true);
        const fmt = lastFastaGzip ? "FASTA.gz" : "FASTA";
        let sub = `Built ${written} sequence${written === 1 ? "" : "s"} (${mode}${lastFastaGzip ? ", gzip" : ""}) in ${secs(q0)} — click Save ${fmt}`;
        if (skipped.length) {
          sub += ` | skipped ${skipped.length}: ${skipped.map((s) => s.label).join(", ")}`;
        }
        status("FASTA ready.", sub);
      } catch (err) {
        console.error(err);
        setFastaProgress(false);
        if (isFastaBuildCancelled(err)) {
          status("FASTA build cancelled.", "");
        } else {
          status("FASTA download error", err?.message ?? String(err));
        }
      } finally {
        showFastaCancelButton(false);
        fastaBuildAbort = null;
        btn.disabled = false;
        runBtn.disabled = false;
        refreshFastaDownloadButton();
      }
    });

    $("syntenyResetBtn").addEventListener("click", () => {
      resetSyntenyView();
    });

    $("plotDownloadBtn").addEventListener("click", async () => {
      if (!lastMeta) return;
      const q0 = performance.now();
      const btn = $("plotDownloadBtn");
      btn.disabled = true;
      const prevHint = $("syntenyHint").textContent;
      $("syntenyHint").textContent = "Exporting PNG via matplotlib…";
      $("syntenyHint").hidden = false;
      status("Export PNG…", "loading matplotlib if needed");
      try {
        await ensurePlotModules();
        await ensureMpl();
        const seqs = getSelectedSeqIndices();
        const dark = document.documentElement.dataset.theme === "dark";
        const plotJson = String(
          await pyodide.runPythonAsync(`
import inspect
import app
_result = app.plot_extract_png(${JSON.stringify(seqs)}, ${dark ? "True" : "False"})
if inspect.isawaitable(_result):
    _result = await _result
_result
          `)
        );
        const plotResult = JSON.parse(plotJson);
        if (plotResult.error) {
          status("Export PNG error", plotResult.error);
          $("syntenyHint").textContent = prevHint || "Export PNG failed.";
          return;
        }
        const a = document.createElement("a");
        a.href = "data:image/png;base64," + plotResult.png_b64;
        a.download = syntenyDownloadFilename();
        a.rel = "noopener";
        document.body.appendChild(a);
        a.click();
        a.remove();
        $("syntenyHint").textContent =
          prevHint ||
          `Exported PNG (${plotResult.n_mums} MUMs, ${plotResult.n_rows} assemblies).`;
        status("Export PNG done.", `render ${secs(q0)}`);
      } catch (err) {
        status("Export PNG error", err?.message ?? String(err));
        $("syntenyHint").textContent = prevHint || "Export PNG failed.";
      } finally {
        btn.disabled = false;
      }
    });

    $("plotBtn").addEventListener("click", async () => {
      const q0 = performance.now();
      const btn = $("plotBtn");
      btn.disabled = true;
      setActiveTab("synteny");
      setPlotLoading(true, "Fetching MUM bins for Canvas…");
      status("Plotting…", "dense loading MUMs for Canvas");
      try {
        const seqs = getSelectedSeqIndices();
        const mumJson = String(
          await pyodide.runPythonAsync(`
import inspect
import app
_result = app.prepare_extract_plot_mums(${JSON.stringify(seqs)})
if inspect.isawaitable(_result):
    _result = await _result
_result
          `)
        );
        const mumPayload = JSON.parse(mumJson);
        if (mumPayload.error) {
          setPlotLoading(false);
          status("Plot error", mumPayload.error);
          return;
        }
        setPlotLoading(true, "Building collinear ribbons…");
        canvasPlotSeqs = mumPayload.seq_indices.slice();
        canvasQuerySeqIdx = mumPayload.query_seq_idx;
        const windowSpans = canvasPlotSeqs.map((si) => {
          const w = mumPayload.other_coords[si];
          return w ? Math.max(1, w[1] - w[0]) : 1;
        });
        const mums = {
          nSeqs: mumPayload.n_seqs,
          numMums: mumPayload.num_mums,
          lengths: mumPayload.lengths,
          starts: mumPayload.starts,
          strands: mumPayload.strands,
        };
        const blocks = blocksFromMums(mums, { windowSpans, maxBreak: 1000 });
        const payload = buildExtractCanvasPayload(mumPayload, blocks);
        setPlotLoading(false);
        pushCanvasExtract(payload);
        $("syntenyHint").textContent =
          `Canvas: ${mumPayload.num_mums} MUMs → ${payload.nBlocks} ${payload.source} ribbons · ${canvasPlotSeqs.length} assemblies. Drag=extract · Alt-drag=pan · scroll · labels: multi-select/Delete/drag cluster · Reset=home.`;
        updateSparsePlotWarning(mumPayload.num_mums);
        $("syntenyHint").hidden = false;
        status("Plot done.", `canvas ${secs(q0)} · ${payload.source}`);
      } catch (err) {
        setPlotLoading(false);
        status("Plot error", err?.message ?? String(err));
      } finally {
        btn.disabled = false;
      }
    });

    // Load default pangenome (HPRCr2 enhanced): refresh UI from the already-loaded lengths bundle.
    (async () => {
      try {
        pangenomeList = JSON.parse(
          String(await pyodide.runPythonAsync("import app; app.pangenome_options_json()"))
        );
        const ps = $("pangenome");
        ps.innerHTML = "";
        for (const o of pangenomeList) {
          const op = document.createElement("option");
          op.value = o.key;
          op.textContent = o.label;
          ps.appendChild(op);
        }
        ps.value = "hprcv2_enhanced";
        ps.disabled = true;
        renderSidebar();
        await restoreCustomDatasetsOnBoot();
        void ensureEmojiSelect();
        const localTabId = await loadLocalLaunchFromQuery();
        // Local launch owns the session — do not bounce the URL to /hprc (that
        // was dropping query params like localAnnotation on some navigations).
        if (!localTabId && !isRoutedPath()) {
          updateBrowserRoute(HUMAN_TAB_ID, { replace: true });
        }
        const initialTabId =
          localTabId || tabIdFromRoute(routeFromLocation());
        await switchToTab(initialTabId, { fromPopstate: true });
        if (localTabId) {
          const tab = datasetTabs.find((t) => t.id === localTabId);
          const nBuilds = tab?.annotationJson
            ? Object.keys(tab.annotationJson).length
            : 0;
          if (nBuilds) {
            status(
              "Ready.",
              `Local index + annotations (${nBuilds} build${nBuilds === 1 ? "" : "s"})`
            );
          }
        }
      } catch (e) {
        $("lengthsHint").textContent = "Could not load data/pangenome_lengths.json or init UI.";
        status("Error", String(e?.message ?? e));
      } finally {
        $("pangenome").disabled = false;
      }
    })();

    $("sidebarAdd").addEventListener("click", () => {
      void ensureEmojiSelect();
      void switchToTab(ADD_TAB_ID);
    });

    $("addBumbl").addEventListener("input", () => {
      if (lengthsUrlTouched) return;
      $("addLengths").value = defaultLengthsUrl($("addBumbl").value);
    });
    $("addLengths").addEventListener("input", () => {
      lengthsUrlTouched = true;
    });

    $("addDatasetCancel").addEventListener("click", () => {
      void switchToTab(HUMAN_TAB_ID);
    });

    $("addDatasetForm").addEventListener("submit", async (ev) => {
      ev.preventDefault();
      const name = String($("addName").value || "").trim();
      let emoji = String($("addEmoji").value || "").trim();
      if (!emoji) {
        // Allow typing/pasting an emoji directly without clicking a result.
        const typed = String($("addEmojiSearch").value || "").trim();
        const firstToken = typed.split(/\s+/)[0] || "";
        if (firstToken && emojiCatalog.some((x) => x.e === firstToken)) {
          emoji = firstToken;
        } else if (firstToken && /\p{Extended_Pictographic}/u.test(firstToken)) {
          emoji = firstToken;
        }
      }
      const bumblUrl = String($("addBumbl").value || "").trim();
      const lengthsUrl = String($("addLengths").value || "").trim() || defaultLengthsUrl(bumblUrl);
      const annotationUrl = String($("addAnnotation").value || "").trim();
      const errEl = $("addDatasetError");
      errEl.textContent = "";
      if (!name) {
        errEl.textContent = "Name is required.";
        return;
      }
      if (!bumblUrl) {
        errEl.textContent = "Bumbl URL is required.";
        return;
      }
      if (!lengthsUrl) {
        errEl.textContent = "Lengths URL is required.";
        return;
      }
      const submitBtn = $("addDatasetSubmit");
      submitBtn.disabled = true;
      try {
        await addCustomDatasetFromForm({ name, bumblUrl, lengthsUrl, annotationUrl, emoji });
        $("addDatasetForm").reset();
        setSelectedEmoji("");
        lengthsUrlTouched = false;
        errEl.textContent = "";
      } catch (e) {
        errEl.textContent = String(e?.message ?? e);
        status("Could not load dataset.", String(e?.message ?? e));
      } finally {
        submitBtn.disabled = false;
      }
    });

    $("removeCustomDataset").addEventListener("click", () => {
      void removeActiveCustomDataset();
    });

    window.addEventListener("popstate", () => {
      if (activeTabId === ADD_TAB_ID) return;
      const tabId = tabIdFromRoute(routeFromLocation());
      if (tabId !== activeTabId) void switchToTab(tabId, { fromPopstate: true });
    });
