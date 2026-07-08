/* ============================================================
   VariantScope — client-side variant readout
   No framework. Loads a per-gene JSON (AlphaMissense matrix + ClinVar map)
   and a gzipped AlphaFold PDB, then renders the readout, the 3D structure,
   and the per-residue "spectrum".
   ============================================================ */
(() => {
  "use strict";

  const AA = "ACDEFGHIKLMNPQRSTVWY";
  const AA_SET = new Set(AA);
  const AA_IDX = Object.fromEntries([...AA].map((a, i) => [a, i]));
  const THREE = {
    ALA:"A",ARG:"R",ASN:"N",ASP:"D",CYS:"C",GLN:"Q",GLU:"E",GLY:"G",HIS:"H",
    ILE:"I",LEU:"L",LYS:"K",MET:"M",PHE:"F",PRO:"P",SER:"S",THR:"T",TRP:"W",
    TYR:"Y",VAL:"V"
  };

  // AlphaMissense official interpretation thresholds
  const T_BENIGN = 0.34, T_PATH = 0.564;

  // pathogenicity colour ramp (matches the CSS meter gradient)
  const RAMP = [
    [0.00, [0x21,0xd0,0xc3]], [0.20, [0x37,0xb4,0xce]], [0.40, [0x5e,0x86,0xc9]],
    [0.55, [0x8a,0x63,0xc0]], [0.72, [0xc6,0x4a,0xa6]], [0.88, [0xf0,0x46,0x6e]],
    [1.00, [0xff,0x3b,0x5c]]
  ];
  function rampRGB(v) {
    if (v == null || v < 0) return [0x5a,0x6b,0x76];
    v = Math.max(0, Math.min(1, v));
    for (let i = 1; i < RAMP.length; i++) {
      if (v <= RAMP[i][0]) {
        const [a0, c0] = RAMP[i-1], [a1, c1] = RAMP[i];
        const t = (v - a0) / (a1 - a0 || 1);
        return c0.map((c, k) => Math.round(c + (c1[k] - c) * t));
      }
    }
    return RAMP[RAMP.length-1][1];
  }
  const rampCss = v => { const [r,g,b] = rampRGB(v); return `rgb(${r},${g},${b})`; };
  const rampNum = v => { const [r,g,b] = rampRGB(v); return (r<<16)|(g<<8)|b; };

  // AlphaFold pLDDT confidence bands
  function plddtNum(b) {
    if (b >= 90) return 0x0053d6;
    if (b >= 70) return 0x65cbf3;
    if (b >= 50) return 0xffdb13;
    return 0xff7d45;
  }

  const CV_LABEL = {
    1:"Benign", 2:"Likely benign", 3:"Benign / Likely benign",
    4:"Uncertain significance", 5:"Conflicting classifications",
    6:"Likely pathogenic", 7:"Pathogenic", 8:"Pathogenic / Likely pathogenic"
  };
  const CV_KIND = { 1:"benign",2:"benign",3:"benign",4:"vus",5:"vus",6:"path",7:"path",8:"path" };
  const STAR_TXT = {
    0:"no assertion criteria provided", 1:"criteria provided, single submitter",
    2:"multiple submitters, no conflicts", 3:"reviewed by expert panel",
    4:"practice guideline"
  };

  // ---- DOM ----
  const $ = s => document.querySelector(s);
  const geneSel = $("#gene-select");
  const varInput = $("#variant-input");
  const form = $("#query-form");
  const errLine = $("#error-line");
  const result = $("#result");
  const featured = $("#featured");
  const spectrum = $("#spectrum");
  const caliper = $("#caliper");
  const caliperFlag = $("#caliper-flag");

  // ---- state ----
  const cache = new Map();          // gene -> parsed json
  let manifest = null;
  let cur = null;                   // { data, pos, wt, mut }
  let viewer = null, colorMode = "pathogenicity", spinning = true;
  const reduceMotion = matchMedia("(prefers-reduced-motion: reduce)").matches;
  if (reduceMotion) spinning = false;

  // ============================================================ init
  async function init() {
    try {
      manifest = await (await fetch("./assets/genes/index.json")).json();
    } catch (e) {
      showError("Could not load the gene index. Check your connection and reload.");
      return;
    }
    manifest.genes.forEach(g => {
      const o = document.createElement("option");
      o.value = g.gene;
      o.textContent = `${g.gene} — ${g.name}`;
      geneSel.appendChild(o);
    });
    const totalCV = manifest.genes.reduce((s, g) => s + g.nClinvar, 0);
    $("#coverage").textContent =
      `Coverage: ${manifest.genes.length} curated genes · missense substitutions only · ` +
      `${totalCV.toLocaleString()} ClinVar records, each position-verified against the ` +
      `canonical UniProt sequence. Non-missense variants and genes outside this set are not covered.`;

    form.addEventListener("submit", onSubmit);
    document.querySelectorAll(".ex").forEach(b =>
      b.addEventListener("click", () => {
        geneSel.value = b.dataset.gene;
        varInput.value = b.dataset.var;
        submit(b.dataset.gene, b.dataset.var);
      }));
    document.querySelectorAll(".seg-btn").forEach(b =>
      b.addEventListener("click", () => setColorMode(b.dataset.color, b)));
    $("#spin-btn").addEventListener("click", toggleSpin);
    $("#focus-btn").addEventListener("click", () => { if (viewer && cur) { viewer.zoomTo({ resi: cur.pos }); viewer.render(); } });
    $("#theme-toggle").addEventListener("click", toggleTheme);
    spectrum.addEventListener("mousemove", onScrub);
    spectrum.addEventListener("mouseleave", () => $("#scrub-readout").textContent = "");
    window.addEventListener("resize", debounce(() => { if (cur) { drawSpectrum(); placeCaliper(); } }, 150));

    initTheme();
    // deep link  #GENE/R175H
    const h = decodeURIComponent(location.hash.replace(/^#/, ""));
    const m = h.match(/^([A-Za-z0-9]+)\/(.+)$/);
    if (m && manifest.genes.some(g => g.gene === m[1].toUpperCase())) {
      geneSel.value = m[1].toUpperCase();
      varInput.value = m[2].toUpperCase();
      submit(geneSel.value, varInput.value);
    } else {
      geneSel.value = "TP53";
    }
  }

  // ============================================================ parse
  function parseVariant(raw) {
    let s = raw.trim().toUpperCase().replace(/^P\./, "").replace(/\s+/g, "");
    if (!s) return { err: "Enter an amino-acid change, e.g. R175H." };
    // three-letter form  ARG175HIS
    let m = s.match(/^([A-Z]{3})(\d+)([A-Z]{3})$/);
    if (m && THREE[m[1]] && THREE[m[3]]) return { wt: THREE[m[1]], pos: +m[2], mut: THREE[m[3]] };
    // one-letter, optional WT:  R175H  or  175H
    m = s.match(/^([A-Z]?)(\d+)([A-Z])$/);
    if (m) {
      const wt = m[1];
      if (wt && !AA_SET.has(wt)) return { err: `“${wt}” is not a standard amino acid.` };
      if (!AA_SET.has(m[3])) return { err: `“${m[3]}” is not a standard amino acid.` };
      return { wt, pos: +m[2], mut: m[3] };
    }
    return { err: "Could not read that change. Use e.g. R175H or 175H." };
  }

  // ============================================================ submit
  function onSubmit(e) { e.preventDefault(); submit(geneSel.value, varInput.value); }

  async function submit(gene, variantStr) {
    hideError();
    const p = parseVariant(variantStr || "");
    if (p.err) return showError(p.err);

    let data;
    try {
      data = await loadGene(gene);
    } catch (err) {
      return showError(`Could not load data for ${gene}. Try again.`);
    }
    const L = data.length;
    if (p.pos < 1 || p.pos > L)
      return showError(`Position ${p.pos} is outside ${gene} (1–${L} residues).`);
    const actualWt = data.seq[p.pos - 1];
    if (p.wt && p.wt !== actualWt)
      return showError(`Position ${p.pos} in ${gene} is ${actualWt}, not ${p.wt}. Did you mean ${actualWt}${p.pos}${p.mut}?`);
    const wt = actualWt;
    if (p.mut === wt)
      return showError(`${wt}${p.pos}${p.mut} is the wild-type residue — no change to score.`);

    cur = { data, pos: p.pos, wt, mut: p.mut };
    location.hash = `${gene}/${wt}${p.pos}${p.mut}`;
    featured.hidden = true;
    result.hidden = false;
    renderReadout();
    result.scrollIntoView({ behavior: reduceMotion ? "auto" : "smooth", block: "start" });
    loadStructureInto(data.gene, p.pos);
  }

  // ============================================================ data load
  async function loadGene(gene) {
    if (cache.has(gene)) return cache.get(gene);
    const d = await (await fetch(`./assets/genes/${gene}.json`)).json();
    // precompute sorted score list for percentile
    const arr = [];
    for (let i = 0; i < d.scores.length; i++) if (d.scores[i] >= 0) arr.push(d.scores[i]);
    arr.sort((a, b) => a - b);
    d._sorted = arr;
    cache.set(gene, d);
    return d;
  }

  async function decompress(resp) {
    if ("DecompressionStream" in window) {
      const ds = new DecompressionStream("gzip");
      return await new Response(resp.body.pipeThrough(ds)).text();
    }
    // no fallback needed on modern browsers; surface a clear message
    throw new Error("no-gzip");
  }

  // ============================================================ readout
  function renderReadout() {
    const { data, pos, wt, mut } = cur;
    const raw = data.scores[(pos - 1) * 20 + AA_IDX[mut]];
    const score = raw >= 0 ? raw / 1000 : null;

    $("#variant-id").textContent = `${data.gene} · ${wt}${pos}${mut}`;

    // score + meter
    const numEl = $("#score-num");
    if (score == null) {
      numEl.textContent = "n/a";
      $("#am-class").textContent = "No AlphaMissense score for this substitution.";
      $("#percentile").textContent = "";
      $("#meter-caret").style.left = "0%";
    } else {
      countUp(numEl, score);
      $("#meter-caret").style.left = (score * 100) + "%";
      const cls = score > T_PATH ? "Likely pathogenic" : score < T_BENIGN ? "Likely benign" : "Ambiguous";
      const clsEl = $("#am-class");
      clsEl.textContent = `AlphaMissense: ${cls}`;
      clsEl.style.color = rampCss(score);
      // percentile among all possible missense in this protein
      const pct = percentile(data, raw);
      $("#percentile").innerHTML =
        `More damaging than <b>${pct.toFixed(0)}%</b> of all ${((data.length*19)).toLocaleString()} ` +
        `possible missense changes in ${data.gene}.`;
    }

    // ClinVar
    const cv = data.clinvar[`${wt}${pos}${mut}`];
    const lab = $("#cv-label"), stars = $("#cv-stars"), note = $("#cv-note");
    lab.className = "cv-label";
    if (cv) {
      const [code, st] = cv;
      lab.textContent = CV_LABEL[code] || "Recorded";
      lab.classList.add(CV_KIND[code] === "path" ? "cv-path" : CV_KIND[code] === "benign" ? "cv-benign" : "cv-vus");
      stars.textContent = "★".repeat(st) + "☆".repeat(4 - st);
      note.textContent = `ClinVar review status: ${STAR_TXT[st]} (${st}/4).`;
    } else {
      lab.textContent = "No ClinVar record";
      lab.classList.add("cv-none");
      stars.textContent = "";
      note.textContent = `No classified germline ClinVar entry for ${wt}${pos}${mut} in this build.`;
    }

    // facts
    const conf = data.plddt >= 90 ? "very high" : data.plddt >= 70 ? "confident" : data.plddt >= 50 ? "low" : "very low";
    $("#facts").innerHTML = [
      ["GENE", data.gene], ["UNIPROT", data.acc],
      ["RESIDUE", `${pos} of ${data.length}`],
      ["MODEL pLDDT", `${data.plddt} (${conf})`]
    ].map(([k, v]) => `<div><dt>${k}</dt><dd>${v}</dd></div>`).join("");

    drawSpectrum();
    placeCaliper();
    renderSubs();
    // scan animation on the spectrum wrap
    if (!reduceMotion) {
      const wrap = spectrum.parentElement;
      wrap.classList.remove("scanning"); void wrap.offsetWidth; wrap.classList.add("scanning");
    }
  }

  function percentile(data, raw) {
    const a = data._sorted; if (!a.length) return 0;
    let lo = 0, hi = a.length;
    while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < raw) lo = m + 1; else hi = m; }
    return (lo / a.length) * 100;
  }

  function countUp(el, target) {
    if (reduceMotion) { el.textContent = target.toFixed(3); return; }
    const start = performance.now(), dur = 520;
    function step(t) {
      const k = Math.min(1, (t - start) / dur);
      const e = 1 - Math.pow(1 - k, 3);
      el.textContent = (target * e).toFixed(3);
      if (k < 1) requestAnimationFrame(step); else el.textContent = target.toFixed(3);
    }
    requestAnimationFrame(step);
  }

  // ============================================================ spectrum
  function drawSpectrum() {
    const data = cur.data, L = data.length;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const cssW = spectrum.clientWidth, cssH = 72;
    spectrum.width = Math.round(cssW * dpr);
    spectrum.height = Math.round(cssH * dpr);
    const ctx = spectrum.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssW, cssH);
    // per pixel column, take the max mean pathogenicity over covered residues (keep hotspots visible)
    for (let x = 0; x < cssW; x++) {
      const p0 = Math.floor(x / cssW * L);
      const p1 = Math.max(p0 + 1, Math.floor((x + 1) / cssW * L));
      let mx = -1;
      for (let p = p0; p < p1 && p < L; p++) { const v = data.posMean[p]; if (v > mx) mx = v; }
      ctx.fillStyle = mx < 0 ? getVar("--line") : rampCss(mx / 1000);
      const v = mx < 0 ? 0.15 : mx / 1000;
      const h = 10 + v * (cssH - 14);
      ctx.fillRect(x, cssH - h, 1, h);
    }
    // axis ticks
    const axis = $("#axis"); axis.innerHTML = "";
    const step = niceStep(L), maxP = L;
    for (let p = step; p < maxP; p += step) {
      const s = document.createElement("span");
      s.style.left = (p / L * 100) + "%"; s.textContent = p;
      axis.appendChild(s);
    }
  }

  function placeCaliper() {
    const L = cur.data.length;
    const x = (cur.pos - 0.5) / L * spectrum.clientWidth;
    caliper.style.left = x + "px";
    caliper.hidden = false;
    caliperFlag.textContent = `${cur.wt}${cur.pos}${cur.mut}`;
  }

  function onScrub(e) {
    if (!cur) return;
    const rect = spectrum.getBoundingClientRect();
    const L = cur.data.length;
    let p = Math.floor((e.clientX - rect.left) / rect.width * L);
    p = Math.max(0, Math.min(L - 1, p));
    const mean = cur.data.posMean[p];
    $("#scrub-readout").textContent =
      `residue ${p + 1} ${cur.data.seq[p]} · mean damage ${mean < 0 ? "n/a" : (mean/1000).toFixed(2)}`;
  }

  function renderSubs() {
    const { data, pos, wt, mut } = cur;
    $("#subs-pos").textContent = pos;
    $("#subs-wt").textContent = wt;
    const cells = [];
    for (let i = 0; i < 20; i++) {
      const aa = AA[i];
      const raw = data.scores[(pos - 1) * 20 + i];
      cells.push({ aa, raw, isWt: aa === wt, isMut: aa === mut });
    }
    cells.sort((a, b) => b.raw - a.raw); // most damaging first; WT (raw -1) sinks to the end
    const row = $("#subs-row"); row.innerHTML = "";
    cells.forEach(c => {
      const el = document.createElement("div");
      el.className = "sub-cell" + (c.isWt ? " is-wt" : "") + (c.isMut ? " is-mut" : "");
      const v = c.raw >= 0 ? c.raw / 1000 : null;
      el.title = c.isWt ? `${c.aa} — wild type` : `${wt}${pos}${c.aa} · AlphaMissense ${v.toFixed(3)}`;
      el.innerHTML =
        `<div class="sub-swatch" style="background:${c.isWt ? getVar('--line') : rampCss(v)}">
           <span class="aa">${c.aa}</span></div>
         <span class="sv">${c.isWt ? "WT" : v.toFixed(2).replace(/^0/, "")}</span>`;
      row.appendChild(el);
    });
  }

  // ============================================================ 3D viewer
  async function loadStructureInto(gene, pos) {
    const stage = $("#viewer-loading");
    stage.classList.remove("done"); stage.textContent = "acquiring structure…";
    let pdb;
    try {
      const resp = await fetch(`./assets/structures/${gene}.pdb.gz`);
      pdb = await decompress(resp);
    } catch (e) {
      stage.textContent = "structure unavailable in this browser";
      return;
    }
    if (!window.$3Dmol) { stage.textContent = "viewer failed to load"; return; }
    if (!viewer) {
      viewer = $3Dmol.createViewer($("#viewer"), { backgroundColor: getVar("--bg") });
    }
    viewer.clear();
    viewer.addModel(pdb, "pdb");
    applyColor();
    viewer.zoomTo();
    // highlight residue
    const atoms = viewer.getModel().selectedAtoms({ resi: pos, atom: "CA" });
    viewer.removeAllLabels();
    if (atoms.length) {
      viewer.addLabel(`${cur.wt}${pos}${cur.mut}`, {
        position: atoms[0], inFront: true, fontSize: 12,
        fontColor: getVar("--ink"), backgroundColor: getVar("--panel"),
        backgroundOpacity: 0.9, borderColor: getVar("--phos"), borderThickness: 1
      });
    }
    viewer.render();
    viewer.spin(spinning ? "y" : false, 0.4);
    stage.classList.add("done");
  }

  function applyColor() {
    if (!viewer) return;
    const data = cur.data;
    const fn = colorMode === "plddt"
      ? (a => plddtNum(a.b))
      : (a => { const v = data.posMean[a.resi - 1]; return v < 0 ? 0x5a6b76 : rampNum(v / 1000); });
    viewer.setStyle({}, { cartoon: { colorfunc: fn, arrows: true } });
    // mutated residue as bright sticks
    viewer.addStyle({ resi: cur.pos }, { stick: { radius: 0.34, color: getHex("--rose") } });
    viewer.render();
    updateLegend();
  }

  function updateLegend() {
    const lg = $("#legend");
    if (colorMode === "plddt") {
      lg.innerHTML =
        `<span>pLDDT</span>
         <span class="bar" style="background:linear-gradient(90deg,#ff7d45,#ffdb13,#65cbf3,#0053d6)"></span>
         <span class="ticks" style="width:130px"><i>low</i>&nbsp;&nbsp;<i>high</i></span>`;
    } else {
      lg.innerHTML =
        `<span>damage</span>
         <span class="bar" style="background:linear-gradient(90deg,#21d0c3,#5e86c9,#c64aa6,#ff3b5c)"></span>
         <span class="ticks" style="width:130px"><i>benign</i>&nbsp;&nbsp;<i>pathogenic</i></span>`;
    }
  }

  function setColorMode(mode, btn) {
    colorMode = mode;
    document.querySelectorAll(".seg-btn").forEach(b => b.classList.toggle("is-on", b === btn));
    applyColor();
  }
  function toggleSpin() {
    spinning = !spinning;
    $("#spin-btn").setAttribute("aria-pressed", String(spinning));
    if (viewer) viewer.spin(spinning ? "y" : false, 0.4);
  }

  // ============================================================ theme
  function initTheme() {
    const saved = localStorage.getItem("vs-theme");
    if (saved) document.documentElement.dataset.theme = saved;
  }
  function toggleTheme() {
    const cur2 = document.documentElement.dataset.theme
      || (matchMedia("(prefers-color-scheme: light)").matches ? "light" : "dark");
    const next = cur2 === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = next;
    localStorage.setItem("vs-theme", next);
    if (viewer) { viewer.setBackgroundColor(getVar("--bg")); applyColor(); if (cur) loadRelabel(); }
    if (cur) drawSpectrum();
  }
  function loadRelabel() {
    // refresh label colours after theme change
    const pos = cur.pos;
    const atoms = viewer.getModel().selectedAtoms({ resi: pos, atom: "CA" });
    viewer.removeAllLabels();
    if (atoms.length) {
      viewer.addLabel(`${cur.wt}${pos}${cur.mut}`, {
        position: atoms[0], inFront: true, fontSize: 12,
        fontColor: getVar("--ink"), backgroundColor: getVar("--panel"),
        backgroundOpacity: 0.9, borderColor: getVar("--phos"), borderThickness: 1
      });
    }
    viewer.render();
  }

  // ============================================================ utils
  function getVar(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
  function getHex(name) {
    const c = getVar(name);
    const m = c.match(/#([0-9a-f]{6})/i);
    if (m) return parseInt(m[1], 16);
    const rm = c.match(/(\d+),\s*(\d+),\s*(\d+)/);
    return rm ? (+rm[1] << 16) | (+rm[2] << 8) | +rm[3] : 0xff3b5c;
  }
  function niceStep(L) {
    const target = L / 8;
    const pow = Math.pow(10, Math.floor(Math.log10(target)));
    const c = [1, 2, 5, 10].map(x => x * pow).find(x => x >= target) || pow * 10;
    return c;
  }
  function debounce(fn, ms) { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }
  function showError(msg) { errLine.textContent = msg; errLine.hidden = false; }
  function hideError() { errLine.hidden = true; }

  init();
})();
