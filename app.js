"use strict";
const $ = id => document.getElementById(id);
const params = new URLSearchParams(location.search);
const WORKER_URL = params.get("worker") || "worker.js";
const store = {
  get(k, d) { try { const v = localStorage.getItem(k); return v === null ? d : JSON.parse(v); } catch (e) { return d; } },
  set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch (e) {} }
};

let CAT = {catalog: [], aliases: {}, examples: []};
let varInfo = [];
let entryN = 0, curN = 0;
let showTex = false;
const history = [];
let hIdx = 0, draft = "";
const queue = [];

/* ---------------------------------------------------------------- salida */
function el(tag, cls, txt) { const e = document.createElement(tag); if (cls) e.className = cls; if (txt !== undefined) e.textContent = txt; return e; }
function scrollEnd() { const o = $("out"); o.scrollTop = o.scrollHeight; }
function tex(target, src, display = true) {
  try { katex.render(src, target, {displayMode: display, throwOnError: false, strict: false, macros: {"\\arraystretch": "1.55"}}); return true; }
  catch (e) { return false; }
}
function addInfo(t) { $("out").appendChild(el("div", "info", t)); scrollEnd(); }
function renderStep(s) {
  const d = el("div", "step");
  if (s.title) d.appendChild(el("div", "stt", s.title));
  if (s.op) { const o = el("div", "sop"); if (!tex(o, s.op, false)) o.textContent = s.op; d.appendChild(o); }
  if (s.latex) { let m = el("div", "math"); if (!tex(m, s.latex)) m = el("pre", "txt", s.latex); d.appendChild(m); }
  if (s.text) d.appendChild(el("div", "stx", s.text));
  return d;
}
function toggleSteps(id) {
  const b = $("sb-" + id), p = $("sp-" + id);
  if (p.dataset.loaded === "1") { p.hidden = !p.hidden; b.textContent = p.hidden ? "▸ Ver pasos" : "▾ Ocultar pasos"; return; }
  if (p.dataset.loading === "1") return;
  p.dataset.loading = "1"; b.textContent = "Calculando pasos…";
  Engine.steps(id);
}
function showSteps(id, list) {
  const b = $("sb-" + id), p = $("sp-" + id);
  if (!p) return;
  p.innerHTML = ""; list.forEach(s => p.appendChild(renderStep(s)));
  p.dataset.loaded = "1"; p.dataset.loading = "0"; p.hidden = false; b.textContent = "▾ Ocultar pasos";
}
/* ---------------------------------------------------------------- gráficas (Plotly) */
function cssv(n) { return getComputedStyle(document.body).getPropertyValue(n).trim(); }
function axT(a, th) {
  a = Object.assign({}, a || {});
  if (typeof a.title === "string") a.title = {text: a.title};
  a.title = Object.assign({}, a.title || {}); a.title.font = {color: th.fg};
  a.gridcolor = th.line; a.zerolinecolor = th.muted; a.linecolor = th.line; a.tickfont = {color: th.fg};
  return a;
}
function plotLayout(l) {
  const th = {fg: cssv("--fg"), line: cssv("--line"), muted: cssv("--muted")};
  const L = Object.assign({}, l || {});
  L.paper_bgcolor = "rgba(0,0,0,0)"; L.plot_bgcolor = "rgba(0,0,0,0)";
  L.font = {color: th.fg, family: "-apple-system, Segoe UI, system-ui, sans-serif", size: 13};
  L.margin = {l: 50, r: 16, t: 50, b: 46}; L.autosize = true;
  if (L.title && L.title.text) L.title = {text: L.title.text, x: 0.02, xanchor: "left", font: {size: 15, color: th.fg}};
  L.legend = {bgcolor: "rgba(0,0,0,0)", font: {color: th.fg}};
  if (L.scene) {
    const sc = Object.assign({}, L.scene);
    ["xaxis", "yaxis", "zaxis"].forEach(k => { const a = axT(sc[k], th); a.showbackground = false; sc[k] = a; });
    L.scene = sc; L.margin = {l: 0, r: 0, t: 46, b: 0};
  } else { L.xaxis = axT(L.xaxis, th); L.yaxis = axT(L.yaxis, th); }
  return L;
}
const PCFG = {responsive: true, displaylogo: false, scrollZoom: false};
function drawPlot(div, pl) {
  if (typeof Plotly === "undefined") { div.textContent = "Plotly no está disponible."; return; }
  div._lay = pl.layout;
  try { Plotly.newPlot(div, pl.data, plotLayout(pl.layout), PCFG); } catch (e) { div.textContent = "No se pudo dibujar la gráfica: " + e; }
}
function restylePlots() {
  document.querySelectorAll("div.plot").forEach(d => { if (d._lay && d.data) { try { Plotly.react(d, d.data, plotLayout(d._lay), PCFG); } catch (e) {} } });
}

function addEntry(o) {
  const box = el("div", "entry"), pend = [];
  if (o.stmt) { const i = el("div", "inp"); i.appendChild(el("b", null, "In[" + o.n + "]")); const sp_ = el("span", "code"); rainbow(o.stmt, sp_); i.appendChild(sp_); box.appendChild(i); }
  if (!o.ok) box.appendChild(el("div", "err", "✖ " + o.error));
  else (o.blocks || []).forEach(b => {
    const wrap = el("div", "blk");
    if (b.plot) { if (b.label) wrap.appendChild(el("div", "lab", b.label)); const pd = el("div", "plot"); wrap.appendChild(pd); box.appendChild(wrap); pend.push([pd, b.plot]); return; }
    if (b.label && !b.text && !b.latex) { wrap.className = "lab strong"; wrap.style.marginLeft = "14px"; wrap.textContent = b.label; box.appendChild(wrap); return; }
    if (b.label) wrap.appendChild(el("div", "lab", b.label));
    if (b.latex) {
      let m = el("div", "math"); const src = (b.lhs ? b.lhs + " = " : "") + b.latex;
      if (!tex(m, src)) m = el("pre", "txt", b.text);
      wrap.appendChild(m);
      if (showTex) wrap.appendChild(el("code", "tex", src));
    } else if (b.text) { const p = el("pre", "txt", b.text); p.style.margin = "4px 0 0 0"; wrap.appendChild(p); }
    box.appendChild(wrap);
  });
  if (o.step_id) {
    const sb = el("button", "stepsbtn", "▸ Ver pasos"); sb.id = "sb-" + o.step_id; sb.onclick = () => toggleSteps(o.step_id);
    const sp = el("div", "steps"); sp.id = "sp-" + o.step_id; sp.hidden = true;
    box.appendChild(sb); box.appendChild(sp);
  }
  $("out").appendChild(box); pend.forEach(p => drawPlot(p[0], p[1])); scrollEnd();
}

/* ---------------------------------------------------------------- motor */
const Engine = {
  w: null, ready: false, busy: false, snapshot: null, restoreNext: false, queued: [],
  start() {
    this.ready = false;
    this.w = new Worker(WORKER_URL);
    this.w.onmessage = e => this.onmsg(e.data);
    this.w.onerror = e => { setStatus("Error del motor: " + (e.message || "desconocido")); };
    this.w.postMessage({type: "init"});
  },
  onmsg(m) {
    switch (m.type) {
      case "progress": setStatus(m.text); break;
      case "ready":
        if (this.restoreNext && this.snapshot) { this.restoreNext = false; this.w.postMessage({type: "restore", snapshot: this.snapshot}); }
        else { this.restoreNext = false; this.ready = true; setBusy(false, "Listo"); }
        break;
      case "restored":
        this.ready = true; updateVars(m.vars); setBusy(false, "Listo");
        addInfo("⛔ Cálculo cancelado (tus variables se conservaron)."); break;
      case "result":
        this.busy = false; this.snapshot = m.data.snapshot || this.snapshot;
        this.queued.forEach(id => this.w.postMessage({type: "steps", id})); this.queued = [];
        onResult(m.data); break;
      case "steps": showSteps(m.id, m.list); break;
      case "error":
        this.busy = false; setBusy(false, "Listo");
        addEntry({n: curN, stmt: "", ok: false, error: m.text, blocks: []}); break;
    }
  },
  run(text, settings) { this.busy = true; this.w.postMessage({type: "exec", text, settings}); },
  steps(id) { if (this.busy || !this.ready) this.queued.push(id); else this.w.postMessage({type: "steps", id}); },
  cancel() { try { this.w.terminate(); } catch (e) {} this.busy = false; this.restoreNext = true; this.start(); }
};

function setStatus(t) { $("status").textContent = t; }
function setBusy(b, msg) {
  const go = $("go");
  if (b) { go.textContent = "Cancelar"; go.classList.remove("primary"); }
  else { go.textContent = "Calcular"; go.classList.add("primary"); }
  setStatus(msg || "");
}
function settings() { return {decimals: $("oDec").checked, digits: parseInt($("oDigits").value) || 6, real: $("oReal").checked}; }

function submit(text) {
  text = (text ?? $("cmd").value).trim();
  if (!text) return;
  if (Engine.busy || !Engine.ready) { setStatus("El motor está ocupado…"); return; }
  if (history[history.length - 1] !== text) history.push(text);
  hIdx = history.length; $("cmd").value = ""; autosize(); showSugg();
  queue.push(text); next();
}
function next() {
  if (!queue.length || Engine.busy || !Engine.ready) return;
  const text = queue.shift();
  if (text.toLowerCase() === "cls") { clearScreen(); return next(); }
  curN = ++entryN;
  Engine.run(text, settings());
  setBusy(true, "Calculando… (puedes cancelar)");
}
function onResult(data) {
  setBusy(false, "Listo");
  if (data.vars) updateVars(data.vars);
  let ok = true;
  data.results.forEach(r => {
    if (!r.silent || !r.ok) addEntry({n: curN, stmt: r.stmt, ok: r.ok, error: r.error, blocks: r.blocks, step_id: r.step_id});
    if (!r.ok) ok = false;
  });
  if (!ok) queue.length = 0;
  next();
}
function clearScreen() { document.querySelectorAll("div.plot").forEach(d => { try { Plotly.purge(d); } catch (e) {} }); $("out").innerHTML = ""; }

/* ---------------------------------------------------------------- variables */
const RESERVED = () => new Set([...CAT.catalog.map(c => c.n), ...Object.keys(CAT.aliases), "pi", "E", "I", "oo", "ans", "help", "clear", "cls", "Matrix", "eye", "zeros", "ones", "diag"]);
function updateVars(info) {
  varInfo = info || [];
  const box = $("varlist"); box.innerHTML = "";
  if (!varInfo.length) box.appendChild(el("div", "kd", "Sin variables todavía."));
  varInfo.forEach(v => {
    const row = el("div", "varitem");
    const nm = el("span", "nm", v.name); nm.onclick = () => { insertText(v.name); closePanels(); };
    row.appendChild(nm); row.appendChild(el("span", "kd", v.kind + (v.shape ? " " + v.shape : "")));
    if (v.editable) { const e = el("button", "small", "✎"); e.onclick = () => openMatrix(v); row.appendChild(e); }
    const s = el("button", "small", "👁"); s.onclick = () => { submit(v.name); closePanels(); }; row.appendChild(s);
    const d = el("button", "small", "✕"); d.onclick = () => { queue.push("clear " + v.name + ";"); next(); }; row.appendChild(d);
    row.title = v.preview || "";
    box.appendChild(row);
  });
}

/* ---------------------------------------------------------------- entrada */
const cmd = $("cmd");
/* paréntesis de colores por nivel (sirve también para el eco «In[n]») */
function rainbow(txt, node) {
  const out = [], st = []; let q = null;
  const esc = c => c === "<" ? "&lt;" : c === ">" ? "&gt;" : c === "&" ? "&amp;" : c;
  for (const c of txt) {
    if (q) { if (c === q) q = null; out.push(esc(c)); continue; }
    if (c === '"' || c === "'") { q = c; out.push(esc(c)); continue; }
    if ("([{".includes(c)) { st.push({c, i: out.length}); out.push({b: c, d: st.length - 1}); }
    else if (")]}".includes(c)) {
      if (st.length && "([{".indexOf(st[st.length - 1].c) === ")]}".indexOf(c)) { st.pop(); out.push({b: c, d: st.length}); }
      else out.push({b: c, d: -1});
    } else out.push(esc(c));
  }
  const open = new Set(st.map(o => o.i));
  node.innerHTML = out.map((x, k) => typeof x === "string" ? x
    : `<span class="${(x.d < 0 || open.has(k)) ? "bx" : "b" + (x.d % 6)}">${esc(x.b)}</span>`).join("");
}
const cmdHL = $("cmdhl");
function paintHL() { rainbow(cmd.value + "\n", cmdHL); cmdHL.scrollTop = cmd.scrollTop; }
function autosize() { cmd.style.height = "auto"; cmd.style.height = Math.min(cmd.scrollHeight, 140) + "px"; cmd.style.overflowY = cmd.scrollHeight > 140 ? "auto" : "hidden"; paintHL(); }
function insertText(t, close) {
  if (typeof VIS !== "undefined" && VIS.active) VIS.toggle(false);      // desde el editor visual se vuelve a la línea de texto
  const s = cmd.selectionStart, e = cmd.selectionEnd, v = cmd.value;
  const mid = close ? v.slice(s, e) : "";
  cmd.value = v.slice(0, s) + t + mid + (close || "") + v.slice(e);
  const caret = close && !mid ? s + t.length : s + t.length + mid.length + (close ? close.length : 0);
  cmd.setSelectionRange(caret, caret); cmd.focus(); autosize(); showSugg();
}
const KEYS = [["[[ ]]", "[[", "]]"], ["[ ]", "[", "]"], ["( )", "(", ")"], [","], [";"], ["="], ["+"], ["-"], ["*"], ["/"], ["^"], ["**"], ["^T"], ["^-1"],
  ["π"], ["θ"], ["φ"], ["λ"], ["α"], ["β"], ["γ"], ["ω"], ["I"], ["√("], ["ans"], ["det("], ["inv("], ["solve("], ["eigenvects("], ["rref("]];
function buildKeys() {
  const k = $("keys");
  KEYS.forEach(([t, o, c]) => {
    const b = el("button", null, t);
    b.addEventListener("pointerdown", ev => ev.preventDefault());   // no robar el foco al teclado
    b.onclick = () => insertText(o || t, c);
    k.appendChild(b);
  });
}
function allNames() { return [...new Set([...CAT.catalog.map(c => c.n), ...Object.keys(CAT.aliases), "help", "clear"])].sort(); }
function showSugg() {
  const box = $("sugg"); box.innerHTML = "";
  const pos = cmd.selectionStart, m = /[\p{L}_][\p{L}\p{N}_]*$/u.exec(cmd.value.slice(0, pos));
  if (!m || m[0].length < 2) return;
  const pre = m[0].toLowerCase(), fnames = new Set(CAT.catalog.map(c => c.n).concat(Object.keys(CAT.aliases)));
  allNames().filter(n => n.toLowerCase().startsWith(pre) && n.toLowerCase() !== pre).slice(0, 8).forEach(n => {
    const b = el("button", null, n);
    b.addEventListener("pointerdown", ev => ev.preventDefault());
    b.onclick = () => {
      const s = cmd.selectionStart, v = cmd.value, st = s - m[0].length, add = fnames.has(n) ? "(" : "";
      cmd.value = v.slice(0, st) + n + add + v.slice(s); const c = st + n.length + add.length;
      cmd.setSelectionRange(c, c); cmd.focus(); showSugg(); autosize();
    };
    box.appendChild(b);
  });
}
cmd.addEventListener("input", () => { autosize(); showSugg(); });
cmd.addEventListener("keyup", showSugg);
cmd.addEventListener("scroll", paintHL);
/* cierre automático de ( [ { " ' (con beforeinput: funciona también con el teclado táctil) */
const PAIRS = {"(": ")", "[": "]", "{": "}", '"': '"', "'": "'"};
function fireInput() { cmd.dispatchEvent(new Event("input")); }
cmd.addEventListener("beforeinput", e => {
  const s = cmd.selectionStart, en = cmd.selectionEnd, v = cmd.value;
  if (e.inputType === "insertText" && e.data && e.data.length === 1) {
    const ch = e.data, nxt = v[en] || "", prv = v[s - 1] || "";
    if (ch in PAIRS) {
      const close = PAIRS[ch];
      if (s !== en) { e.preventDefault(); cmd.setRangeText(ch + v.slice(s, en) + close, s, en, "preserve"); cmd.setSelectionRange(s + 1, en + 1); fireInput(); return; }
      if (ch === close) {
        if (nxt === ch) { e.preventDefault(); cmd.setSelectionRange(s + 1, s + 1); return; }
        if (/[\p{L}\p{N}_]/u.test(prv)) return;
      }
      if (!nxt || /\s/.test(nxt) || ")]},;".includes(nxt)) {
        e.preventDefault(); cmd.setRangeText(ch + close, s, en, "end"); cmd.setSelectionRange(s + 1, s + 1); fireInput();
      }
    } else if (")]}".includes(ch) && nxt === ch) { e.preventDefault(); cmd.setSelectionRange(s + 1, s + 1); }
  } else if (e.inputType === "deleteContentBackward" && s === en && s > 0) {
    const prv = v[s - 1], nxt = v[s];
    if (prv in PAIRS && nxt === PAIRS[prv]) { e.preventDefault(); cmd.setRangeText("", s - 1, s + 1, "end"); fireInput(); }
  }
});
cmd.addEventListener("keydown", e => {
  if (e.key === "Enter" && !e.shiftKey) { e.preventDefault(); $("go").click(); }
  else if (e.key === "ArrowUp" && !cmd.value.includes("\n")) { e.preventDefault(); recall(-1); }
  else if (e.key === "ArrowDown" && !cmd.value.includes("\n")) { e.preventDefault(); recall(1); }
});
function recall(d) {
  if (!history.length) return;
  if (hIdx === history.length) draft = cmd.value;
  hIdx = Math.max(0, Math.min(history.length, hIdx + d));
  cmd.value = hIdx === history.length ? draft : history[hIdx]; autosize();
}
$("bHist").onclick = () => { recall(-1); cmd.focus(); };
$("go").onclick = () => {
  if (Engine.busy) { queue.length = 0; Engine.cancel(); setBusy(true, "Reiniciando motor…"); return; }
  if (VIS.active) { const v = VIS.value(); if (v) { submit(v); VIS.clear(); } }
  else submit();
};
$("bVis").onclick = () => VIS.toggle();
VIS.initial();

/* ---------------------------------------------------------------- paneles */
function closePanels() { $("vars").classList.remove("open"); $("funcs").classList.remove("open"); }
$("bVars").onclick = () => { $("funcs").classList.remove("open"); $("vars").classList.toggle("open"); };
$("bFuncs").onclick = () => { $("vars").classList.remove("open"); $("funcs").classList.toggle("open"); };
$("out").addEventListener("click", closePanels);

function buildFuncs(filter = "") {
  const box = $("flist"); box.innerHTML = ""; const f = filter.trim().toLowerCase(); let cat = null, det = null;
  CAT.catalog.forEach(c => {
    const al = Object.keys(CAT.aliases).filter(k => CAT.aliases[k] === c.n);
    if (f && !(c.n + " " + c.d + " " + al.join(" ")).toLowerCase().includes(f)) return;
    if (c.c !== cat) {
      cat = c.c; det = document.createElement("details"); det.className = "fcat";
      if (f) det.open = true;                                  // al buscar, se despliegan las que coinciden
      else if (openCats.has(cat)) det.open = true;
      const sm = document.createElement("summary"); sm.textContent = cat; det.appendChild(sm);
      const name = cat; det.addEventListener("toggle", () => { if (!f) { det.open ? openCats.add(name) : openCats.delete(name); } });
      box.appendChild(det);
    }
    const d = el("div", "fn", c.s); d.appendChild(el("small", null, c.d));
    d.onclick = () => { insertText(c.n + "("); closePanels(); };
    det.appendChild(d);
  });
}
const openCats = new Set();
$("fsearch").addEventListener("input", e => buildFuncs(e.target.value));

function buildExamples() {
  const l = $("exlist"); l.innerHTML = "";
  CAT.examples.forEach(x => {
    const d = el("div", "exitem", x.t); d.appendChild(el("small", null, x.c));
    d.onclick = () => { $("exSheet").hidden = true; submit(x.c); };
    l.appendChild(d);
  });
}
$("bEx").onclick = () => { $("exSheet").hidden = false; };
$("exClose").onclick = () => { $("exSheet").hidden = true; };
$("exSheet").addEventListener("click", e => { if (e.target === $("exSheet")) $("exSheet").hidden = true; });
$("bHelp").onclick = () => submit("help");
$("bOpts").onclick = () => document.querySelector("header").classList.toggle("showopts");
$("bClear").onclick = clearScreen;

/* ---------------------------------------------------------------- opciones */
function applyTheme(d) { document.body.classList.toggle("dark", d); store.set("dark", d); setTimeout(() => { if (typeof restylePlots === "function") restylePlots(); }, 0); }
$("bTheme").onclick = () => applyTheme(!document.body.classList.contains("dark"));
$("oTex").onchange = e => { showTex = e.target.checked; store.set("tex", showTex); };
["oDec", "oReal"].forEach(id => $(id).addEventListener("change", e => store.set(id, e.target.checked)));
$("oDigits").addEventListener("change", e => store.set("oDigits", e.target.value));

/* ---------------------------------------------------------------- editor de matrices */
const M = {r: 2, c: 2, vector: false, edit: false};
function mBuild(vals) {
  const g = $("mgrid"); const old = vals || mRead();
  g.style.gridTemplateColumns = `repeat(${M.c}, minmax(64px, 1fr))`; g.innerHTML = "";
  for (let i = 0; i < M.r; i++) for (let j = 0; j < M.c; j++) {
    const inp = document.createElement("input"); inp.type = "text"; inp.autocapitalize = "off"; inp.autocorrect = "off"; inp.spellcheck = false;
    inp.value = (old[i] && old[i][j]) || ""; g.appendChild(inp);
  }
  $("rVal").textContent = M.r; $("cVal").textContent = M.c;
}
function mRead() {
  const ins = [...$("mgrid").querySelectorAll("input")], rows = [];
  if (!ins.length) return rows;
  const c = Math.round(ins.length / (rows.length || 1));
  const cols = parseInt($("mgrid").style.gridTemplateColumns.match(/\d+/)[0]);
  for (let i = 0; i < ins.length / cols; i++) rows.push(ins.slice(i * cols, (i + 1) * cols).map(x => x.value));
  return rows;
}
function openMatrix(v, vector = false) {
  M.edit = !!v; M.vector = v ? v.kind === "vector" : vector;
  M.r = v ? v.rows : (M.vector ? 3 : 2); M.c = v ? v.cols : (M.vector ? 1 : 2);
  $("mTitle").textContent = M.vector ? "Vector" : "Matriz"; $("mName").value = v ? v.name : ""; $("mName").disabled = !!v;
  $("cStep").style.display = M.vector ? "none" : ""; $("mErr").textContent = "";
  $("mgrid").innerHTML = ""; $("mgrid").style.gridTemplateColumns = "repeat(1,1fr)";
  mBuild(v ? v.entries : []);
  $("mSheet").hidden = false;
}
function step(k, d) { const key = k === "r" ? "r" : "c"; const old = mRead(); M[key] = Math.max(1, Math.min(12, M[key] + d)); mBuild(old); }
$("rMinus").onclick = () => step("r", -1); $("rPlus").onclick = () => step("r", 1);
$("cMinus").onclick = () => step("c", -1); $("cPlus").onclick = () => step("c", 1);
$("mId").onclick = () => { const ins = [...$("mgrid").querySelectorAll("input")]; ins.forEach((x, k) => x.value = (Math.floor(k / M.c) === k % M.c) ? "1" : "0"); };
$("mZero").onclick = () => $("mgrid").querySelectorAll("input").forEach(x => x.value = "0");
$("mClr").onclick = () => $("mgrid").querySelectorAll("input").forEach(x => x.value = "");
$("mCancel").onclick = () => { $("mSheet").hidden = true; };
$("mOk").onclick = () => {
  const name = $("mName").value.trim();
  if (!/^[\p{L}_][\p{L}\p{N}_]*$/u.test(name) || RESERVED().has(name)) { $("mErr").textContent = "Nombre no válido o reservado."; return; }
  const rows = mRead().map(r => r.map(x => x.trim() || "0"));
  const body = M.vector ? "[" + rows.map(r => r[0]).join(", ") + "]" : "[" + rows.map(r => "[" + r.join(", ") + "]").join(", ") + "]";
  $("mSheet").hidden = true; submit(`${name} = ${body}`);
};
$("newMat").onclick = () => { closePanels(); openMatrix(null, false); };
$("newVec").onclick = () => { closePanels(); openMatrix(null, true); };

/* ---------------------------------------------------------------- arranque */
async function boot() {
  const dark = store.get("dark", window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches);
  applyTheme(!!dark);
  $("oDec").checked = store.get("oDec", false); $("oReal").checked = store.get("oReal", true);
  $("oDigits").value = store.get("oDigits", 6); showTex = store.get("tex", false); $("oTex").checked = showTex;
  buildKeys(); updateVars([]);
  try { CAT = await (await fetch("catalog.json")).json(); } catch (e) { setStatus("No se pudo cargar catalog.json"); }
  buildFuncs(); buildExamples();
  if ("serviceWorker" in navigator && !params.get("worker") && location.protocol.startsWith("http")) {
    navigator.serviceWorker.register("sw.js").catch(() => {});
  }
  Engine.start();
  setStatus("Iniciando el motor… la primera vez descarga unos 40 MB; después funciona sin conexión.");
}
window.addEventListener("load", boot);
window.__app = {submit, Engine, addEntry, openMatrix, toggleSteps};

/* Teclado nativo de iOS: mantener visible la barra de entrada */
if (window.visualViewport) {
  const fit = () => {
    const vv = window.visualViewport;
    const kb = Math.max(0, window.innerHeight - vv.height - vv.offsetTop);
    if (!(window.mathVirtualKeyboard && window.mathVirtualKeyboard.visible)) document.documentElement.style.setProperty("--kb", kb > 80 ? kb + "px" : "0px");
    if (kb > 80) window.scrollTo(0, 0);
  };
  window.visualViewport.addEventListener("resize", fit);
  window.visualViewport.addEventListener("scroll", fit);
}
