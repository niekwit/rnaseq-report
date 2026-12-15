/* rnaseq-report: interactive DESeq2 results report.
 *
 * Everything is built here from the JSON in #report-data. Each comparison's
 * table is a gzip+base64 payload in its own <script> tag, decoded the first
 * time that comparison is opened. Navigation, click-to-label, STRING-db
 * term highlighting, node tooltips, the gene popup and PNG export follow
 * crispr-screens' interactive results report.
 */
(function () {
"use strict";

const REPORT = JSON.parse(document.getElementById("report-data").textContent);
const FDR = REPORT.fdr;
const LFC = REPORT.lfc;
const COLORS = [
  "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00",
  "#a65628", "#f781bf", "#17becf", "#bcbd22", "#8c564b",
];
const SIG_COLORS = { up: "#d62728", down: "#1f77b4", ns: "#c4c4c4" };
const SIG_NAMES = { up: "Up", down: "Down", ns: "Not significant" };
const BATCH_SYMBOLS = ["circle", "square", "diamond", "triangle-up", "x", "cross", "star"];

// PNG export at a fixed, slide-friendly size rather than the on-screen size.
const PNG_EXPORT_WIDTH = 1000;
const PNG_EXPORT_HEIGHT = 600;
const PNG_EXPORT_SCALE = 3;

function plotConfig(filename, height, width) {
  return {
    responsive: true,
    displaylogo: false,
    modeBarButtonsToRemove: ["lasso2d", "select2d"],
    toImageButtonOptions: {
      format: "png",
      filename: String(filename).replace(/[^A-Za-z0-9_-]+/g, "_"),
      width: width || PNG_EXPORT_WIDTH,
      height: height || PNG_EXPORT_HEIGHT,
      scale: PNG_EXPORT_SCALE,
    },
  };
}

/* ── Small helpers ─────────────────────────────────────────────────────── */
// GENCODE ids carry a version (ENSG00000141510.18, or ..._PAR_Y); Ensembl's
// /id/ resolver wants the stable id alone.
function ensemblUrl(id) {
  return "https://www.ensembl.org/id/" + encodeURIComponent(String(id).replace(/\.\d+(_PAR_Y)?$/, ""));
}

function escapeHtml(s) {
  return String(s).replace(/[&<>"']/g, c => (
    { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]
  ));
}

function fmt(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "NA";
  if (typeof v !== "number") return String(v);
  if (v === 0) return "0";
  const a = Math.abs(v);
  return (a < 1e-3 || a >= 1e6) ? v.toExponential(2) : String(+v.toPrecision(4));
}

function el(tag, attrs, children) {
  const node = document.createElement(tag);
  Object.entries(attrs || {}).forEach(([k, v]) => {
    if (k === "class") node.className = v;
    else if (k === "text") node.textContent = v;
    else if (k === "html") node.innerHTML = v;
    else node.setAttribute(k, v);
  });
  (children || []).forEach(c => c && node.appendChild(c));
  return node;
}

function uniqueInOrder(values) {
  const seen = new Set();
  return values.filter(v => (seen.has(v) ? false : (seen.add(v), true)));
}

async function decodePayload(key) {
  if (typeof DecompressionStream === "undefined") {
    throw new Error("this browser cannot decompress the report data; use a current Chrome, Firefox, Safari or Edge");
  }
  const text = document.getElementById("payload-" + key).textContent.trim();
  const bin = atob(text);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
  return JSON.parse(await new Response(stream).text());
}

/* ── Numeric header filter for the table: "<0.05", ">=2", "abs>1", "5" ── */
function numericFilter(headerValue, rowValue) {
  const m = String(headerValue).trim().match(
    /^(abs\s*)?(<=|>=|<|>|=)?\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?)$/i);
  if (!m) return true;
  if (rowValue === null || rowValue === undefined) return false;
  const v = m[1] ? Math.abs(rowValue) : rowValue;
  const t = parseFloat(m[3]);
  switch (m[2] || "=") {
    case "<": return v < t;
    case "<=": return v <= t;
    case ">": return v > t;
    case ">=": return v >= t;
    default: return v === t;
  }
}

/* ── Gene popup: stats, links, and live STRING-db info ─────────────────
   The STRING-db lookup runs in the viewer's browser, so (unlike the rest
   of this self-contained report) it needs internet access. */
const genePanel = document.getElementById("gene-panel");
const genePanelBackdrop = document.getElementById("gene-panel-backdrop");
const gpTitle = document.getElementById("gp-title");
const gpBody = document.getElementById("gp-body");
const stringInfoCache = new Map();

function closeGenePanel() {
  genePanel.style.display = "none";
  genePanelBackdrop.style.display = "none";
}
document.getElementById("gp-close").addEventListener("click", closeGenePanel);
genePanelBackdrop.addEventListener("click", closeGenePanel);
document.addEventListener("keydown", e => { if (e.key === "Escape") closeGenePanel(); });

async function showGenePanel(info) {
  // info: {label, id, stats: [[name, value]], geneLinks, taxonId}
  gpTitle.textContent = info.label;
  genePanelBackdrop.style.display = "block";
  genePanel.style.display = "block";
  const statsHtml = '<div class="gp-row"><div class="gp-label">This comparison</div>'
    + info.stats.map(([k, v]) => escapeHtml(k) + ": " + escapeHtml(fmt(v))).join("<br>")
    + "</div>";
  const idHtml = info.id !== info.label
    ? '<div class="gp-row"><div class="gp-label">Identifier</div>' + escapeHtml(info.id) + "</div>" : "";
  let links = "";
  if (info.geneLinks) {
    const name = encodeURIComponent(info.label);
    if (/^ENS/i.test(info.id)) {
      links += '<a href="' + ensemblUrl(info.id) + '" target="_blank" rel="noopener noreferrer">Ensembl</a>';
    }
    links += '<a href="https://www.ncbi.nlm.nih.gov/gene/?term=' + name + '" target="_blank" rel="noopener noreferrer">NCBI Gene</a>'
      + '<a href="https://www.genecards.org/cgi-bin/carddisp.pl?gene=' + name + '" target="_blank" rel="noopener noreferrer">GeneCards</a>';
  }
  const base = statsHtml + idHtml;
  const linkHtml = s => (links || s) ? '<div class="gp-row gp-links">' + links + (s || "") + "</div>" : "";
  if (!info.geneLinks || !info.taxonId) {
    gpBody.innerHTML = base + linkHtml("");
    return;
  }
  const cacheKey = info.label + ":" + info.taxonId;
  if (stringInfoCache.has(cacheKey)) {
    gpBody.innerHTML = base + stringInfoCache.get(cacheKey);
    return;
  }
  gpBody.innerHTML = base + linkHtml("") + '<p class="gp-status">Loading from STRING-db&hellip;</p>';
  try {
    const url = "https://string-db.org/api/json/get_string_ids?identifiers="
      + encodeURIComponent(info.label) + "&species=" + encodeURIComponent(info.taxonId)
      + "&caller_identity=rnaseq-report";
    const res = await fetch(url);
    if (!res.ok) throw new Error("HTTP " + res.status);
    const data = await res.json();
    let html;
    if (!data.length) {
      html = linkHtml("") + '<p class="gp-status">No STRING-db entry found.</p>';
    } else {
      const d = data[0];
      html = '<div class="gp-row"><div class="gp-label">Description</div>' + escapeHtml(d.annotation || "—") + "</div>"
        + '<div class="gp-row"><div class="gp-label">Organism</div>' + escapeHtml(d.taxonName || "—") + "</div>"
        + linkHtml('<a href="https://string-db.org/network/' + encodeURIComponent(d.stringId || "")
          + '" target="_blank" rel="noopener noreferrer">STRING-db</a>');
    }
    stringInfoCache.set(cacheKey, html);
    if (gpTitle.textContent === info.label) gpBody.innerHTML = base + html;
  } catch (err) {
    gpBody.innerHTML = base + linkHtml("") + '<p class="gp-status">Could not reach STRING-db ('
      + escapeHtml(err.message) + "). This part of the popup needs internet access.</p>";
  }
}

/* ── STRING-db network tooltip, shared by every network ────────────────── */
const svgTooltip = document.getElementById("svg-tooltip");

function downloadSvgPng(container, title) {
  const svg = container.querySelector("svg");
  if (!svg) return;
  const width = svg.width.baseVal.value;
  const height = svg.height.baseVal.value;
  const serialized = new XMLSerializer().serializeToString(svg);
  const svgUrl = URL.createObjectURL(new Blob([serialized], { type: "image/svg+xml;charset=utf-8" }));
  const img = new Image();
  img.onload = () => {
    const canvas = document.createElement("canvas");
    canvas.width = width * PNG_EXPORT_SCALE;
    canvas.height = height * PNG_EXPORT_SCALE;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
    URL.revokeObjectURL(svgUrl);
    canvas.toBlob(blob => {
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = title.replace(/[^A-Za-z0-9_-]+/g, "_") + ".png";
      a.click();
      URL.revokeObjectURL(a.href);
    }, "image/png");
  };
  img.onerror = () => { URL.revokeObjectURL(svgUrl); alert("Could not render this network to PNG."); };
  img.src = svgUrl;
}

/* ── One comparison ────────────────────────────────────────────────────── */
function buildEntry(set, comp, root, data) {
  const cols = data.columns;
  const n = cols.id.length;
  const ids = cols.id, labels = cols.label;
  const lfc = cols.log2FoldChange, padj = cols.padj, bm = cols.baseMean;
  const stringData = comp.string || {};
  const directions = ["up", "down"].filter(d => stringData[d]);

  const sig = new Array(n);
  const rowByName = new Map();
  for (let i = 0; i < n; i++) {
    const s = padj[i] !== null && lfc[i] !== null && padj[i] < FDR;
    sig[i] = s && lfc[i] > LFC ? "up" : s && lfc[i] < -LFC ? "down" : "ns";
    const a = String(labels[i]).toLowerCase(), b = String(ids[i]).toLowerCase();
    if (!rowByName.has(a)) rowByName.set(a, i);
    if (!rowByName.has(b)) rowByName.set(b, i);
  }

  let hover = null;
  function hoverText(i) {
    if (!hover) {
      hover = new Array(n);
      for (let k = 0; k < n; k++) {
        hover[k] = "<b>" + escapeHtml(labels[k]) + "</b>"
          + (labels[k] !== ids[k] ? " (" + escapeHtml(ids[k]) + ")" : "")
          + "<br>log2FC: " + fmt(lfc[k]) + "<br>padj: " + fmt(padj[k])
          + "<br>baseMean: " + fmt(bm[k]);
      }
    }
    return hover[i];
  }

  function rowStats(i) {
    return data.stats.map(c => [c, cols[c][i]]);
  }

  function popupFor(i) {
    showGenePanel({
      label: String(labels[i]), id: String(ids[i]), stats: rowStats(i),
      geneLinks: set.gene_links, taxonId: set.taxon_id,
    });
  }

  /* state shared by every view of this comparison */
  const labelled = new Map();  // row -> "click" | "search"
  const selTerms = new Set();
  let colorBy = "sig";
  let selectedRow = null;
  let logCounts = false;

  const terms = [];
  directions.forEach(d => stringData[d].terms.forEach(t => terms.push(t)));
  const termRows = terms.map(t => {
    const rows = [];
    t.genes.forEach(g => { const r = rowByName.get(String(g).toLowerCase()); if (r !== undefined) rows.push(r); });
    return rows;
  });

  /* ── DOM skeleton ── */
  const subTabs = [["plots", "Plots"], ["table", "Table"]];
  directions.forEach(d => subTabs.push(["string-" + d, "STRING-db " + (d === "up" ? "up" : "down")]));
  const tabBar = el("div", { class: "direction-tabs" });
  const subPanels = {};
  subTabs.forEach(([key, label]) => {
    const b = el("button", { type: "button", class: "direction-tab", text: label });
    b.dataset.sub = key;
    b.addEventListener("click", () => showSub(key));
    tabBar.appendChild(b);
    subPanels[key] = el("div", { class: "sub-panel" });
    subPanels[key].dataset.sub = key;
  });
  root.appendChild(tabBar);
  Object.values(subPanels).forEach(p => root.appendChild(p));

  /* ── Plots panel ── */
  const colorSelect = el("select");
  const colorOptions = [["sig", "Significance"], ["baseMean", "log10 baseMean"]];
  if (cols.lfcSE) colorOptions.push(["lfcSE", "lfcSE"]);
  colorOptions.forEach(([v, t]) => colorSelect.appendChild(el("option", { value: v, text: t })));
  colorSelect.addEventListener("change", () => { colorBy = colorSelect.value; redrawPlots(); });
  const volDiv = el("div", { class: "plot" });
  const maDiv = el("div", { class: "plot" });
  const plotWrap = el("div", { class: "plot-wrap" }, [
    el("div", { class: "plot-controls" }, [
      el("span", { class: "plot-hint", text: "Click a point to label it and show its counts; click a label for gene details." }),
      el("label", { text: "Color by:" }, [colorSelect]),
    ]),
    el("div", { class: "twin" }, [volDiv, maDiv]),
  ]);
  const plotRow = el("div", { class: "plot-row" }, [plotWrap]);
  if (directions.length) plotRow.appendChild(buildTermPanel());
  subPanels.plots.appendChild(plotRow);

  function buildTermPanel() {
    const panel = el("div", { class: "string-panel" }, [el("div", { class: "panel-head", text: "STRING-db enriched terms" })]);
    if (!terms.length) {
      panel.appendChild(el("div", { class: "no-terms", text: "No enriched STRING-db terms" }));
      return panel;
    }
    const filter = el("input", { type: "text", class: "term-filter", placeholder: "Filter terms…" });
    const ul = el("ul", { class: "term-list" });
    const items = [];
    directions.forEach(d => {
      const group = el("li", { class: "term-group", text: (d === "up" ? "Up" : "Down") + "-regulated genes" });
      ul.appendChild(group);
      terms.forEach((t, i) => {
        if (t.direction !== d) return;
        const cb = el("input", { type: "checkbox", id: comp.key + "-term-" + i });
        cb.addEventListener("change", () => {
          cb.checked ? selTerms.add(i) : selTerms.delete(i);
          redrawPlots();
        });
        const sw = el("span", { class: "swatch" });
        sw.style.backgroundColor = COLORS[i % COLORS.length];
        const lbl = el("label", { for: cb.id, text: t.label });
        if (t.category) lbl.appendChild(el("span", { class: "term-category", text: t.category }));
        const li = el("li", { class: "term" }, [sw, cb, lbl]);
        li.dataset.search = (t.label + " " + t.category).toLowerCase();
        items.push(li);
        ul.appendChild(li);
      });
    });
    filter.addEventListener("input", () => {
      const q = filter.value.trim().toLowerCase();
      items.forEach(li => { li.style.display = !q || li.dataset.search.includes(q) ? "" : "none"; });
    });
    panel.append(filter, ul, el("div", { class: "panel-hint", text: "Check a term to highlight its genes" }));
    return panel;
  }

  function makePlot(kind, div) {
    const keep = kind === "volcano"
      ? i => padj[i] !== null && lfc[i] !== null
      : i => bm[i] !== null && bm[i] > 0 && lfc[i] !== null;
    const xOf = kind === "volcano" ? i => lfc[i] : i => Math.log10(bm[i]);
    // padj = 0 (underflow) has no finite -log10. Draw those genes as
    // triangles on a line just above the largest real value, so they do not
    // stretch the axis and squash every other gene against it.
    let nZero = 0, yCap = null;
    if (kind === "volcano") {
      let maxReal = -Math.log10(FDR);
      for (let i = 0; i < n; i++) {
        if (padj[i] === null || lfc[i] === null) continue;
        if (padj[i] === 0) nZero++;
        else maxReal = Math.max(maxReal, -Math.log10(padj[i]));
      }
      yCap = maxReal * 1.08 + 0.5;
    }
    const yOf = kind === "volcano"
      ? i => (padj[i] === 0 ? yCap : -Math.log10(padj[i]))
      : i => lfc[i];
    const byClass = { ns: [], down: [], up: [] };
    for (let i = 0; i < n; i++) if (keep(i)) byClass[sig[i]].push(i);
    const all = byClass.ns.concat(byClass.down, byClass.up);  // significant drawn on top
    const xy = rows => ({ x: rows.map(xOf), y: rows.map(yOf) });
    const shapeLine = (x0, y0, x1, y1, xref, yref) => ({
      type: "line", x0, y0, x1, y1, xref, yref, line: { color: "#999", width: 1, dash: "dash" },
    });
    const shapes = kind === "volcano"
      ? [shapeLine(LFC, 0, LFC, 1, "x", "paper"), shapeLine(-LFC, 0, -LFC, 1, "x", "paper"),
         shapeLine(0, -Math.log10(FDR), 1, -Math.log10(FDR), "paper", "y")]
      : [shapeLine(0, LFC, 1, LFC, "paper", "y"), shapeLine(0, -LFC, 1, -LFC, "paper", "y")];
    return {
      kind, div, keep, xOf, yOf, byClass, all, shapes, nZero, yCap,
      cache: { all: xy(all), ns: xy(byClass.ns), down: xy(byClass.down), up: xy(byClass.up) },
      rows: [], annRows: [], drawn: false,
      title: (kind === "volcano" ? "Volcano" : "MA") + " — " + comp.name,
      xTitle: kind === "volcano" ? "log2 fold change" : "log10 mean of normalised counts",
      yTitle: kind === "volcano" ? "-log10 adjusted p-value" : "log2 fold change",
    };
  }
  const plots = [makePlot("volcano", volDiv), makePlot("ma", maDiv)];

  function scatter(p, rows, coords, marker, name, showlegend) {
    if (p.nZero && rows.some(i => padj[i] === 0)) {
      // padj = 0 genes go last: the legend takes its symbol from the first point.
      const order = [...rows.keys()];
      order.sort((a, b) => (padj[rows[a]] === 0) - (padj[rows[b]] === 0));  // stable
      rows = order.map(k => rows[k]);
      coords = { x: order.map(k => coords.x[k]), y: order.map(k => coords.y[k]) };
      marker = { ...marker, symbol: rows.map(i => (padj[i] === 0 ? "triangle-up" : "circle")) };
      // per-point colours (colour by baseMean/lfcSE) follow the new order
      if (Array.isArray(marker.color)) marker.color = order.map(k => marker.color[k]);
    }
    p.rows.push(rows);
    return {
      type: "scattergl", mode: "markers", x: coords.x, y: coords.y, marker, name,
      showlegend, text: rows.map(hoverText), hovertemplate: "%{text}<extra></extra>",
    };
  }

  function buildTraces(p) {
    p.rows = [];
    const traces = [];
    if (selTerms.size) {
      traces.push(scatter(p, p.all, p.cache.all, { color: "#dedede", size: 5 }, "Other genes", false));
      selTerms.forEach(t => {
        const rows = termRows[t].filter(p.keep);
        traces.push(scatter(p, rows, { x: rows.map(p.xOf), y: rows.map(p.yOf) },
          { color: COLORS[t % COLORS.length], size: 8, line: { width: 0.5, color: "black" } },
          terms[t].label, true));
      });
    } else if (colorBy === "sig") {
      ["ns", "down", "up"].forEach(c => traces.push(scatter(p, p.byClass[c], p.cache[c],
        { color: SIG_COLORS[c], size: c === "ns" ? 5 : 6 },
        SIG_NAMES[c] + " (" + p.byClass[c].length + ")", true)));
    } else {
      const val = colorBy === "baseMean" ? i => Math.log10(bm[i]) : i => cols[colorBy][i];
      traces.push(scatter(p, p.all, p.cache.all, {
        color: p.all.map(val), colorscale: "Viridis", showscale: true, size: 6,
        colorbar: { title: { text: colorBy === "baseMean" ? "log10 baseMean" : colorBy } },
      }, "genes", false));
    }
    const ring = [...labelled.keys()].filter(p.keep);
    if (ring.length) {
      traces.push(scatter(p, ring, { x: ring.map(p.xOf), y: ring.map(p.yOf) },
        { size: 13, color: "rgba(0,0,0,0)", line: { color: "#c0392b", width: 2 } }, "labelled", false));
    }
    return traces;
  }

  function annotations(p) {
    p.annRows = [];
    const anns = [];
    labelled.forEach((kind, i) => {
      if (!p.keep(i)) return;
      p.annRows.push(i);
      const search = kind === "search";
      anns.push({
        x: p.xOf(i), y: p.yOf(i), xref: "x", yref: "y",
        text: search ? "<b>" + escapeHtml(labels[i]) + "</b>" : escapeHtml(labels[i]),
        showarrow: true, arrowhead: 2, arrowsize: 0.8, arrowwidth: 1,
        font: { size: search ? 12 : 11, color: search ? "#c0392b" : "#444" },
        bgcolor: search ? "#fff5f5" : "white", bordercolor: search ? "#c0392b" : "#444",
        borderpad: 3, borderwidth: 1, captureevents: true,
      });
    });
    // Kept last: plotly_clickannotation looks annotations up in p.annRows by
    // index, and this one has no row.
    if (p.nZero) {
      anns.push({
        xref: "paper", yref: "y", x: 0, y: p.yCap, xanchor: "left", yanchor: "bottom",
        showarrow: false, font: { size: 10, color: "#777" },
        text: "▲ padj = 0 (" + p.nZero + (p.nZero === 1 ? " gene" : " genes") + "), drawn at the top",
      });
    }
    return anns;
  }

  function layoutFor(p) {
    return {
      title: { text: escapeHtml(p.title), x: 0.5, font: { size: 14 } },
      template: "plotly_white", height: 500, uirevision: "keep",
      margin: { t: 50, b: 60, l: 60, r: 20 },
      xaxis: { title: { text: p.xTitle }, zeroline: false },
      yaxis: { title: { text: p.yTitle }, zeroline: p.kind === "ma" },
      shapes: p.shapes, annotations: annotations(p),
      legend: { orientation: "h", y: -0.18, x: 0 },
      hovermode: "closest",
    };
  }

  function drawPlot(p) {
    Plotly.react(p.div, buildTraces(p), layoutFor(p), plotConfig(comp.name + "_" + p.kind));
    if (p.drawn) return;
    p.drawn = true;
    p.div.on("plotly_click", ev => {
      const pt = ev.points[0];
      const rows = p.rows[pt.curveNumber];
      if (!rows) return;
      const i = rows[pt.pointNumber];
      if (i === undefined) return;
      if (labelled.get(i) === "click") labelled.delete(i);
      else labelled.set(i, "click");
      selectRow(i);
      redrawPlots();
    });
    p.div.on("plotly_clickannotation", ev => {
      const i = p.annRows[ev.index];
      if (i !== undefined) popupFor(i);
    });
  }

  // Hidden plots are not redrawn (Plotly would size them to zero); showing
  // the Plots tab redraws them with the current state.
  function redrawPlots() {
    if (activeSub === "plots") plots.forEach(drawPlot);
  }

  /* ── Table panel ── */
  const tableDiv = el("div");
  const tableCount = el("span", { class: "table-count", text: n + " rows" });
  const downloadBtn = el("button", { type: "button", class: "btn btn-primary", text: "Download filtered CSV" });
  subPanels.table.appendChild(el("div", { class: "table-wrap" }, [
    el("div", { class: "table-controls" }, [
      downloadBtn, tableCount,
      el("span", { class: "table-help", text: "Numeric filters: <0.05, >=1, abs>1. Click a row to label the gene and show its counts." }),
    ]),
    tableDiv,
  ]));
  let table = null;

  function initTable() {
    if (table) return;
    const numericCol = (field, title) => ({
      title, field, sorter: "number", sorterParams: { alignEmptyValues: "bottom" },
      formatter: cell => fmt(cell.getValue()), hozAlign: "right",
      headerFilter: "input", headerFilterFunc: numericFilter, headerFilterPlaceholder: "e.g. <0.05",
    });
    const columns = [
      { title: "Gene", field: "label", frozen: true, headerFilter: "input", headerFilterPlaceholder: "filter" },
      {
        title: "ID", field: "id", headerFilter: "input", headerFilterPlaceholder: "filter",
        formatter: set.gene_links
          ? cell => {
            const v = String(cell.getValue());
            return /^ENS/i.test(v)
              ? '<a href="' + ensemblUrl(v) + '" target="_blank" rel="noopener noreferrer">' + escapeHtml(v) + "</a>"
              : escapeHtml(v);
          }
          : "plaintext",
      },
    ];
    // Field names are generated: sample and column names can contain dots,
    // which Tabulator reads as nested fields.
    data.stats.forEach((c, k) => columns.push(numericCol("s" + k, c)));
    data.extra.forEach((c, k) => {
      const numeric = cols[c].some(v => typeof v === "number");
      columns.push(numeric
        ? numericCol("e" + k, c)
        : { title: c, field: "e" + k, headerFilter: "input", headerFilterPlaceholder: "filter" });
    });
    // Normalised counts: hidden in the view, included in the download.
    data.counts.samples.forEach((s, k) => columns.push(
      { title: s, field: "c" + k, visible: false, download: true }));
    const rows = new Array(n);
    for (let i = 0; i < n; i++) {
      const r = { _row: i, label: labels[i], id: ids[i] };
      data.stats.forEach((c, k) => { r["s" + k] = cols[c][i]; });
      data.extra.forEach((c, k) => { r["e" + k] = cols[c][i]; });
      data.counts.values.forEach((v, k) => { r["c" + k] = v[i]; });
      rows[i] = r;
    }
    const padjIndex = data.stats.indexOf("padj");
    table = new Tabulator(tableDiv, {
      data: rows, columns, height: "560px", layout: "fitDataFill",
      initialSort: padjIndex >= 0 ? [{ column: "s" + padjIndex, dir: "asc" }] : [],
      placeholder: "No rows match the filters",
    });
    table.on("rowClick", (e, row) => {
      if (e.target.closest("a")) return;
      const i = row.getData()._row;
      labelled.set(i, labelled.get(i) || "click");
      selectRow(i);
      redrawPlots();
    });
    table.on("dataFiltered", (filters, shown) => {
      tableCount.textContent = shown.length + " of " + n + " rows";
    });
    downloadBtn.addEventListener("click", () => {
      table.download("csv", set.id + "_" + comp.name + "_filtered.csv", {}, "active");
    });
  }

  /* ── STRING-db network panels ── */
  directions.forEach(d => {
    const s = stringData[d];
    const word = d === "up" ? "up" : "down";
    const title = "STRING-db network: " + word + "-regulated genes — " + comp.name;
    const info = s.n_genes + " " + word + "-regulated genes (padj < " + FDR + ", |log2FC| > " + LFC + "); "
      + (s.n_network_genes ? "network of the top " + s.n_network_genes + " by padj; " : "")
      + s.terms.length + " enriched terms, background: "
      + (s.background === "tested" ? "all genes DESeq2 tested" : "whole genome")
      + (s.string_version ? "; STRING v" + s.string_version : "");
    const wrap = el("div", { class: "svg-wrap" }, [
      el("div", { class: "svg-panel-title", text: title }),
      el("div", { class: "svg-info", text: info }),
    ]);
    subPanels["string-" + d].appendChild(wrap);
    if (!s.svg) {
      wrap.appendChild(el("div", { class: "empty-network", text: "No network: no genes to send to STRING-db." }));
      return;
    }
    const embed = el("div", { class: "svg-embed", html: s.svg.svg });
    const controls = el("div", { class: "svg-controls" });
    if (s.svg.has_isolated_nodes) {
      const cb = el("input", { type: "checkbox" });
      cb.addEventListener("change", () => {
        embed.querySelectorAll('.nwnodecontainer[data-connected="false"]').forEach(node => {
          node.style.display = cb.checked ? "none" : "";
        });
      });
      controls.appendChild(el("label", { class: "isolated-toggle" }, [cb, document.createTextNode("Hide unconnected nodes")]));
    }
    const png = el("button", { type: "button", class: "btn btn-secondary", text: "Download PNG" });
    png.addEventListener("click", () => downloadSvgPng(embed, title));
    controls.appendChild(png);
    const legend = el("div", { class: "edge-legend" });
    s.svg.edge_legend.forEach(([color, label]) => {
      const sw = el("span", { class: "edge-legend-swatch" });
      sw.style.background = color;
      legend.appendChild(el("span", { class: "edge-legend-item" }, [sw, document.createTextNode(label)]));
    });
    wrap.append(controls, embed, legend);

    embed.addEventListener("mousemove", e => {
      const node = e.target.closest(".nwnodecontainer");
      const name = node && node.getAttribute("data-safe_div_label");
      const html = name && s.hover_by_name[name];
      if (!html) { svgTooltip.style.display = "none"; return; }
      svgTooltip.innerHTML = html;
      svgTooltip.style.left = (e.clientX + 14) + "px";
      svgTooltip.style.top = (e.clientY + 14) + "px";
      svgTooltip.style.display = "block";
    });
    embed.addEventListener("mouseleave", () => { svgTooltip.style.display = "none"; });
    embed.addEventListener("click", e => {
      const node = e.target.closest(".nwnodecontainer");
      const name = node && node.getAttribute("data-safe_div_label");
      if (!name) return;
      const i = s.row_by_name[name];
      if (i === undefined) return;
      selectRow(i);
      popupFor(i);
    });
  });

  /* ── Normalised counts of the selected gene ── */
  const countsTitle = el("span", { class: "counts-title", text: "Normalised counts" });
  const logBox = el("input", { type: "checkbox" });
  logBox.addEventListener("change", () => { logCounts = logBox.checked; drawCounts(); });
  const countsEmpty = el("div", { class: "counts-empty", text: "Click a gene in a plot, the table or a network, or search for one, to see its normalised counts per sample." });
  const countsDiv = el("div", { class: "counts-plot" });
  countsDiv.style.display = "none";
  root.appendChild(el("div", { class: "counts-row" }, [
    el("div", { class: "counts-head" }, [
      countsTitle,
      el("label", { class: "counts-controls" }, [logBox, document.createTextNode("log scale (counts + 1)")]),
    ]),
    countsEmpty, countsDiv,
  ]));

  function selectRow(i) {
    selectedRow = i;
    drawCounts();
  }

  function drawCounts() {
    if (selectedRow === null) return;
    const c = data.counts;
    const i = selectedRow;
    countsTitle.textContent = "Normalised counts: " + labels[i]
      + (labels[i] !== ids[i] ? " (" + ids[i] + ")" : "")
      + " — log2FC " + fmt(lfc[i]) + ", padj " + fmt(padj[i]);
    if (!c.samples.length) {
      countsEmpty.textContent = "This results table has no normalised count columns.";
      return;
    }
    countsEmpty.style.display = "none";
    countsDiv.style.display = "block";
    const conditions = uniqueInOrder(c.conditions);
    const traces = conditions.map((cond, j) => {
      const ks = c.conditions.map((x, k) => (x === cond ? k : -1)).filter(k => k >= 0);
      const ys = ks.map(k => c.values[k][i]);
      const color = COLORS[j % COLORS.length];
      return {
        type: "box", name: cond, y: logCounts ? ys.map(v => (v === null ? null : v + 1)) : ys,
        text: ks.map(k => c.samples[k]), boxpoints: "all", jitter: 0.4, pointpos: 0,
        marker: { color, size: 9, line: { width: 0.5, color: "black" } },
        line: { color }, fillcolor: "rgba(0,0,0,0)",
        hovertemplate: "%{text}: %{y}<extra></extra>",
      };
    });
    Plotly.react(countsDiv, traces, {
      template: "plotly_white", height: 360, showlegend: false,
      margin: { t: 20, b: 50, l: 70, r: 20 },
      yaxis: {
        title: { text: logCounts ? "normalised counts + 1" : "normalised counts" },
        type: logCounts ? "log" : "linear", rangemode: logCounts ? "normal" : "tozero",
      },
    }, plotConfig(comp.name + "_" + labels[i] + "_counts", 450, 600));
  }

  /* ── Sub-tab switching (plots and table are created when first shown) ── */
  let activeSub = null;
  function showSub(key) {
    activeSub = key;
    tabBar.querySelectorAll(".direction-tab").forEach(t => t.classList.toggle("active", t.dataset.sub === key));
    Object.entries(subPanels).forEach(([k, p]) => p.classList.toggle("active", k === key));
    if (key === "plots") plots.forEach(drawPlot);
    if (key === "table") initTable();
  }
  showSub("plots");

  return {
    search(query) {
      const hits = [], misses = [];
      query.split(",").map(s => s.trim()).filter(Boolean).forEach(name => {
        const i = rowByName.get(name.toLowerCase());
        if (i === undefined) { misses.push(name); return; }
        labelled.set(i, "search");
        hits.push(labels[i]);
        selectRow(i);
      });
      redrawPlots();
      return { hits, misses };
    },
    clear() {
      labelled.clear();
      selTerms.clear();
      root.querySelectorAll(".term-list input").forEach(cb => { cb.checked = false; });
      if (table) table.clearHeaderFilter();
      redrawPlots();
    },
  };
}

/* ── Sample QC (PCA and sample distances from the VST matrix) ──────────── */
function buildSamples(panel) {
  // Mapping rates: one bar per sample, in sample-sheet order, coloured by
  // condition with the same colours as the PCA.
  const mr = REPORT.mapping_rates;
  let drawMapping = () => {};
  if (mr) {
    const mapDiv = el("div");
    panel.append(el("div", { class: "samples-grid" }, [mapDiv]));
    drawMapping = () => {
      const conditions = uniqueInOrder(mr.conditions);
      const traces = conditions.map((cond, j) => {
        const ks = mr.conditions.map((c, k) => (c === cond ? k : -1)).filter(k => k >= 0);
        return {
          type: "bar", name: cond, x: ks.map(k => mr.samples[k]), y: ks.map(k => mr.rates[k]),
          marker: { color: COLORS[j % COLORS.length], line: { width: 0.5, color: "black" } },
          text: ks.map(k => (mr.rates[k] === null ? "" : mr.rates[k].toFixed(1))), textposition: "outside",
          hovertemplate: "%{x}<br>" + escapeHtml(cond) + ": %{y:.1f}%<extra></extra>",
        };
      });
      const width = Math.max(500, 160 + 60 * mr.samples.length);
      Plotly.react(mapDiv, traces, {
        template: "plotly_white", height: 420,
        title: { text: "Mapping rates", x: 0.5, font: { size: 14 } },
        xaxis: { type: "category", categoryorder: "array", categoryarray: mr.samples, tickangle: -45, automargin: true },
        yaxis: { title: { text: "mapping rate (%)" }, range: [0, 105] },
        legend: { title: { text: "condition" } }, bargap: 0.25,
      }, plotConfig("mapping_rates", 420, width));
    };
  }
  if (!REPORT.samples.length) return { draw: drawMapping };

  const bar = el("div", { class: "samples-bar" });
  const dataSelect = el("select");
  REPORT.samples.forEach((s, k) => dataSelect.appendChild(el("option", { value: k, text: s.label })));
  if (REPORT.samples.length > 1) bar.appendChild(el("label", { text: "Data: " }, [dataSelect]));
  const pcx = el("select"), pcy = el("select");
  bar.append(el("label", { text: "x: " }, [pcx]), el("label", { text: "y: " }, [pcy]));
  const note = el("div", { class: "samples-note" });
  const pcaDiv = el("div"), distDiv = el("div");
  panel.append(bar, note, el("div", { class: "samples-grid" }, [pcaDiv, distDiv]));

  function fillPcs(s) {
    [pcx, pcy].forEach((sel, k) => {
      sel.innerHTML = "";
      s.pca.percent_var.forEach((v, j) => sel.appendChild(el("option", { value: j, text: "PC" + (j + 1) })));
      sel.value = String(Math.min(k, s.pca.percent_var.length - 1));
    });
  }

  function draw() {
    const s = REPORT.samples[+dataSelect.value];
    const x = +pcx.value, y = +pcy.value;
    note.textContent = "PCA on the " + s.pca.ntop + " most variable rows of the variance-stabilised "
      + "matrix, centred and unscaled (as DESeq2::plotPCA). Distances are Euclidean over all "
      + s.n_rows + " rows, ordered by complete-linkage clustering.";
    const conditions = uniqueInOrder(s.conditions);
    const batches = uniqueInOrder(s.batches);
    const useBatch = batches.length > 1;
    const traces = conditions.map((cond, j) => {
      const ks = s.conditions.map((c, k) => (c === cond ? k : -1)).filter(k => k >= 0);
      return {
        type: "scatter", mode: "markers", name: cond,
        x: ks.map(k => s.pca.coords[x][k]), y: ks.map(k => s.pca.coords[y][k]),
        text: ks.map(k => s.samples[k] + (useBatch ? "<br>batch " + s.batches[k] : "")),
        marker: {
          size: 12, color: COLORS[j % COLORS.length], line: { width: 0.5, color: "black" },
          symbol: useBatch ? ks.map(k => BATCH_SYMBOLS[batches.indexOf(s.batches[k]) % BATCH_SYMBOLS.length]) : "circle",
        },
        hovertemplate: "%{text}<br>" + escapeHtml(cond) + "<extra></extra>",
      };
    });
    Plotly.react(pcaDiv, traces, {
      template: "plotly_white", height: 480,
      title: { text: "PCA — " + escapeHtml(s.label), x: 0.5, font: { size: 14 } },
      xaxis: { title: { text: "PC" + (x + 1) + " (" + s.pca.percent_var[x] + "%)" } },
      yaxis: { title: { text: "PC" + (y + 1) + " (" + s.pca.percent_var[y] + "%)" } },
      legend: { title: { text: useBatch ? "condition (symbol: batch)" : "condition" } },
    }, plotConfig("PCA_" + s.label));

    const order = s.distances.order;
    const names = order.map(k => s.samples[k]);
    const z = order.map(a => order.map(b => s.distances.matrix[a][b]));
    const height = Math.max(420, 140 + 26 * names.length);
    Plotly.react(distDiv, [{
      type: "heatmap", z, x: names, y: names,
      colorscale: [[0, "#08306b"], [0.5, "#6baed6"], [1, "#f7fbff"]],
      colorbar: { title: { text: "distance" } },
      hovertemplate: "%{y} – %{x}: %{z:.3g}<extra></extra>",
    }], {
      template: "plotly_white", height,
      title: { text: "Sample distances — " + escapeHtml(s.label), x: 0.5, font: { size: 14 } },
      xaxis: { tickangle: -45, automargin: true }, yaxis: { automargin: true, autorange: "reversed" },
    }, plotConfig("sample_distances_" + s.label, height, Math.max(700, height + 120)));
  }

  dataSelect.addEventListener("change", () => { fillPcs(REPORT.samples[+dataSelect.value]); draw(); });
  pcx.addEventListener("change", draw);
  pcy.addEventListener("change", draw);
  fillPcs(REPORT.samples[0]);
  return { draw: () => { drawMapping(); draw(); } };
}

/* ── Top-level navigation ──────────────────────────────────────────────── */
const tabsEl = document.getElementById("tool-tabs");
const panelsEl = document.getElementById("tool-panels");
const statusEl = document.getElementById("status");
const entries = new Map();   // comparison key -> Promise<entry api>
const tools = [];
let activeTool = null;
let samplesView = null;

function summaryHtml(comp) {
  return '<span class="up">' + comp.n_up + " up</span>, "
    + '<span class="down">' + comp.n_down + " down</span> of "
    + comp.n_tested + " tested (padj &lt; " + FDR + ", |log2FC| &gt; " + LFC + ")";
}

REPORT.sets.forEach(set => {
  const select = el("select");
  set.comparisons.forEach(c => select.appendChild(el("option", { value: c.key, text: c.name })));
  const summary = el("span", { class: "comparison-summary" });
  const container = el("div");
  const panel = el("section", { class: "tool-panel" }, [
    el("div", { class: "comparison-bar" }, [el("label", { text: "Comparison:" }, [select]), summary]),
    container,
  ]);
  panelsEl.appendChild(panel);
  const tool = { id: "set-" + set.id, label: set.label, panel, select, set, container, summary };
  select.addEventListener("change", () => showComparison(tool));
  tools.push(tool);
});

if (REPORT.samples.length || REPORT.mapping_rates) {
  const panel = el("section", { class: "tool-panel" });
  panelsEl.appendChild(panel);
  tools.push({ id: "samples", label: "Samples", panel });
}

tools.forEach(tool => {
  const tab = el("button", { type: "button", class: "tool-tab", text: tool.label });
  tab.addEventListener("click", () => showTool(tool));
  tool.tab = tab;
  tabsEl.appendChild(tab);
});

function showComparison(tool) {
  const comp = tool.set.comparisons.find(c => c.key === tool.select.value);
  tool.summary.innerHTML = summaryHtml(comp);
  tool.container.querySelectorAll(":scope > .entry-panel").forEach(e => e.classList.remove("active"));
  let root = document.getElementById("entry-" + comp.key);
  if (!root) {
    root = el("div", { class: "entry-panel", id: "entry-" + comp.key });
    tool.container.appendChild(root);
  }
  root.classList.add("active");
  if (!entries.has(comp.key)) {
    const loading = el("div", { class: "loading", text: "Loading " + comp.name + "…" });
    root.appendChild(loading);
    entries.set(comp.key, decodePayload(comp.key).then(data => {
      loading.remove();
      return buildEntry(tool.set, comp, root, data);
    }).catch(err => {
      loading.textContent = "Could not load this comparison: " + err.message;
      throw err;
    }));
  }
  return entries.get(comp.key);
}

function showTool(tool) {
  activeTool = tool;
  tools.forEach(t => {
    t.tab.classList.toggle("active", t === tool);
    t.panel.classList.toggle("active", t === tool);
  });
  if (tool.id === "samples") {
    if (!samplesView) samplesView = buildSamples(tool.panel);
    samplesView.draw();
  } else {
    showComparison(tool);
  }
}

function activeEntry() {
  if (!activeTool || !activeTool.set) return null;
  return entries.get(activeTool.select.value) || null;
}

async function doSearch() {
  const input = document.getElementById("search-input");
  const q = input.value;
  if (!q.trim()) { statusEl.textContent = ""; return; }
  const entry = activeEntry();
  if (!entry) {
    statusEl.textContent = "Open a results tab to search";
    statusEl.style.color = "#e67e22";
    return;
  }
  const { hits, misses } = (await entry).search(q);
  if (hits.length) {
    statusEl.textContent = "Labelled: " + hits.join(", ") + (misses.length ? " — not found: " + misses.join(", ") : "");
    statusEl.style.color = misses.length ? "#e67e22" : "#2ecc71";
  } else {
    statusEl.textContent = "Not found: " + misses.join(", ");
    statusEl.style.color = "#e74c3c";
  }
  input.value = "";
}

document.getElementById("search-btn").addEventListener("click", doSearch);
document.getElementById("search-input").addEventListener("keydown", e => { if (e.key === "Enter") doSearch(); });
document.getElementById("clear-btn").addEventListener("click", async () => {
  document.getElementById("search-input").value = "";
  statusEl.textContent = "";
  const entry = activeEntry();
  if (entry) (await entry).clear();
});

document.getElementById("footer").textContent = "Generated by rnaseq-report " + REPORT.version
  + " on " + REPORT.generated + ". Significance: padj < " + FDR + " and |log2FC| > " + LFC + ".";

if (tools.length) {
  showTool(tools[0]);
} else {
  panelsEl.appendChild(el("div", { class: "empty-report", text: "No DESeq2 results were given to this report." }));
}
window.__rnaseqReportReady = true;
})();
