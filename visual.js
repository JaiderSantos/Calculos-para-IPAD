/* Editor visual de ecuaciones (MathLive) — modo opcional. Carga mathlive bajo demanda. */
const NUM_LAYOUT = {
  label: "123", tooltip: "Números y operaciones",
  rows: [
    [{latex: "x"}, {latex: "n"}, "[separator]", "[7]", "[8]", "[9]", "[/]", "[separator]", {latex: "\\mathrm{e}", variants: ["\\exp"]}, {latex: "\\mathrm{i}"}, {latex: "\\pi"}],
    [{latex: "<"}, {latex: ">"}, "[separator]", "[4]", "[5]", "[6]", "[*]", "[separator]", {latex: "#@^{2}"}, {latex: "#@^{#?}"}, {latex: "\\sqrt{#0}"}],
    [{latex: "("}, {latex: ")"}, "[separator]", "[1]", "[2]", "[3]", "[-]", "[separator]", {latex: "\\int_{#?}^{#?}#0\\,dx"}, {latex: "\\sum_{k=#?}^{#?}#0"}, "[backspace]"],
    [{latex: "|#0|"}, {latex: "\\frac{#0}{#?}"}, "[separator]", "[0]", "[.]", "[=]", "[+]", "[separator]", "[left]", "[right]", "[return]"]
  ]
};
const VIS = (function () {
  let mf = null, loading = null, active = false;
  const $ = id => document.getElementById(id);
  const TOOLS = [
    ["a/b", "\\frac{#0}{#?}", "Fracción"], ["x²", "#@^{#?}", "Exponente"], ["xₙ", "#@_{#?}", "Subíndice"],
    ["√", "\\sqrt{#0}", "Raíz cuadrada"], ["ⁿ√", "\\sqrt[#?]{#0}", "Raíz n-ésima"], ["|x|", "\\left|#0\\right|", "Valor absoluto"],
    ["∫", "\\int_{#?}^{#?}#0\\,dx", "Integral definida"], ["∫ab", "\\int #0\\,dx", "Integral indefinida"],
    ["d/dx", "\\frac{d}{dx}#0", "Derivada"], ["∂/∂x", "\\frac{\\partial}{\\partial x}#0", "Derivada parcial"],
    ["Σ", "\\sum_{k=#?}^{#?}#0", "Sumatoria"], ["Π", "\\prod_{k=#?}^{#?}#0", "Productoria"], ["lim", "\\lim_{x\\to #?}#0", "Límite"],
    ["[ ]₂ₓ₂", "\\begin{pmatrix}#?&#?\\\\#?&#?\\end{pmatrix}", "Matriz 2×2"], ["[ ]₃ₓ₃", "\\begin{pmatrix}#?&#?&#?\\\\#?&#?&#?\\\\#?&#?&#?\\end{pmatrix}", "Matriz 3×3"],
    ["ᵀ", "#@^{T}", "Transpuesta"], ["π", "\\pi", "pi"], ["∞", "\\infty", "Infinito"], ["α", "\\alpha", "alfa"], ["θ", "\\theta", "theta"]
  ];
  function load() {
    if (loading) return loading;
    loading = new Promise((res, rej) => {
      const s = document.createElement("script");
      s.src = "mathlive/mathlive.min.js";
      s.onload = () => res(); s.onerror = () => rej(new Error("No se pudo cargar MathLive"));
      document.head.appendChild(s);
    });
    return loading;
  }
  function conv() {
    try { const c = latex2expr(mf.getValue("latex")); $("vprev").textContent = c ? "→ " + c : ""; $("vprev").classList.remove("bad"); return c; }
    catch (e) { $("vprev").textContent = "⚠ " + e.message; $("vprev").classList.add("bad"); return null; }
  }
  async function build() {
    await load();
    window.MathfieldElement.fontsDirectory = "mathlive/fonts";
    window.MathfieldElement.soundsDirectory = null;
    mf = document.createElement("math-field");
    mf.id = "vmf";
    $("vfield").appendChild(mf);
    await new Promise(r => setTimeout(r, 50));
    mf.setAttribute("math-virtual-keyboard-policy", "manual");
    mf.mathVirtualKeyboardPolicy = "manual";
    mf.smartFence = true; mf.smartMode = false; mf.inlineShortcuts = Object.assign({}, mf.inlineShortcuts, {"pi": "\\pi", "oo": "\\infty", "sqrt": "\\sqrt{#0}", "sum": "\\sum_{k=#?}^{#?}#0", "int": "\\int_{#?}^{#?}#0\\,dx", "lim": "\\lim_{x\\to #?}#0"});
    window.mathVirtualKeyboard.layouts = [NUM_LAYOUT, "alphabetic", "greek"];
    mf.addEventListener("input", conv);
    mf.addEventListener("keydown", e => { if (e.key === "Enter" && !e.shiftKey) { e.preventDefault(); e.stopPropagation(); $("go").click(); } });
    const bar = $("vtools");
    TOOLS.forEach(([lab, tex, tip]) => {
      const b = document.createElement("button"); b.type = "button"; b.textContent = lab; b.title = tip; b.className = "vt";
      b.onmousedown = e => e.preventDefault();
      b.onclick = () => { mf.focus(); mf.executeCommand(["insert", tex, {selectionMode: "placeholder", format: "latex"}]); conv(); };
      bar.appendChild(b);
    });
    const kc = document.createElement("button"); kc.type = "button"; kc.textContent = "✕ Cerrar teclado"; kc.className = "vt"; kc.style.display = "none";
    kc.style.cssText += ";background:#e03131;color:#fff;border-color:#e03131";
    kc.onmousedown = e => e.preventDefault();
    kc.onclick = () => window.mathVirtualKeyboard.hide();
    bar.insertBefore(kc, bar.firstChild);
    window.mathVirtualKeyboard.addEventListener("geometrychange", () => {
      const k = window.mathVirtualKeyboard;
      document.documentElement.style.setProperty("--kb", k.visible ? Math.ceil(k.boundingRect.height) + "px" : "0px");
      if (kc) kc.style.display = k.visible ? "" : "none";
      setTimeout(() => { $("vwrap").scrollIntoView({block: "nearest"}); mf.scrollIntoView && 0; }, 50);
    });
    const kb = document.createElement("button"); kb.type = "button"; kb.textContent = "⌨"; kb.title = "Teclado virtual"; kb.className = "vt";
    kb.onmousedown = e => e.preventDefault();
    kb.onclick = () => { mf.focus(); const k = window.mathVirtualKeyboard; k.visible ? k.hide() : k.show(); };
    bar.appendChild(kb);
  }
  async function toggle(on) {
    on = on === undefined ? !active : on;
    if (on) {
      try { if (!mf) await build(); } catch (e) { setStatus(e.message); return; }
      const t = $("cmd").value.trim();
      $("cmdwrap").style.display = "none"; $("bHist").style.display = "none"; $("vwrap").style.display = "block";
      active = true; $("bVis").classList.add("on"); mf.focus();
    } else {
      const c = mf ? conv() : null;
      if (c) { $("cmd").value = c; autosize(); }
      $("cmdwrap").style.display = ""; $("bHist").style.display = ""; $("vwrap").style.display = "none";
      if (window.mathVirtualKeyboard) window.mathVirtualKeyboard.hide();
      document.documentElement.style.setProperty("--kb", "0px");
      active = false; $("bVis").classList.remove("on"); $("cmd").focus();
    }
    try { localStorage.setItem("vis", on ? "1" : "0"); } catch (e) {}
  }
  return {
    toggle, get active() { return active; },
    value() { const c = conv(); if (c === null) { setStatus("Corrige la expresión del editor visual."); return null; } return c; },
    clear() { if (mf) { mf.setValue(""); $("vprev").textContent = ""; } },
    initial() { try { if (localStorage.getItem("vis") === "1") toggle(true); } catch (e) {} }
  };
})();
