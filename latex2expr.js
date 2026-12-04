/* LaTeX (lo que produce el editor visual MathLive) -> sintaxis del motor.  latex2expr(latex) -> string
   Lanza Error con un mensaje en español si no puede interpretar algo.  Sin dependencias. */
(function (root) {
  "use strict";
  const GREEK = {alpha: "α", beta: "β", gamma: "γ", delta: "δ", epsilon: "ε", varepsilon: "ε", zeta: "ζ", eta: "η",
    theta: "θ", vartheta: "θ", iota: "ι", kappa: "κ", lambda: "λ", mu: "μ", nu: "ν", xi: "ξ", rho: "ρ", varrho: "ρ",
    sigma: "σ", varsigma: "σ", tau: "τ", upsilon: "υ", phi: "φ", varphi: "φ", chi: "χ", psi: "ψ", omega: "ω",
    Gamma: "Γ", Delta: "Δ", Theta: "Θ", Lambda: "Λ", Xi: "Ξ", Sigma: "Σ", Phi: "Φ", Psi: "Ψ", Omega: "Ω"};
  const FUNCS = {sin: "sin", cos: "cos", tan: "tan", cot: "cot", sec: "sec", csc: "csc", sinh: "sinh", cosh: "cosh",
    tanh: "tanh", coth: "coth", arcsin: "asin", arccos: "acos", arctan: "atan", ln: "log", log: "log", exp: "exp",
    det: "det", dim: "dim", max: "Max", min: "Min", gcd: "gcd", arg: "arg", sgn: "sign", Re: "re", Im: "im",
    rank: "rank", tr: "trace", trace: "trace", ker: "nullspace"};
  const INVERSE = {sin: "asin", cos: "acos", tan: "atan", sinh: "asinh", cosh: "acosh", tanh: "atanh"};
  const FUNLET = new Set("fghyuvFGH".split(""));          // letra seguida de ( => llamada f(x); el resto => producto
  const OPS = {cdot: "*", times: "*", ast: "*", div: "/", le: "<=", leq: "<=", ge: ">=", geq: ">=", ne: "!=", neq: "!=",
    to: "->", rightarrow: "->", gets: "->", lt: "<", gt: ">"};
  const BEGINFIX = new Set(["pmatrix", "bmatrix", "matrix", "vmatrix", "Bmatrix", "Vmatrix", "smallmatrix"]);

  function tokenize(s) {
    const t = [];
    let i = 0;
    while (i < s.length) {
      const c = s[i];
      if (/\s/.test(c)) { i++; continue; }
      if (c === "\\") {
        let j = i + 1;
        if (/[A-Za-z]/.test(s[j] || "")) {
          while (/[A-Za-z]/.test(s[j] || "")) j++;
          t.push({t: "cmd", v: s.slice(i + 1, j)}); i = j;
        } else { t.push({t: "cmd", v: s[i + 1] || ""}); i += 2; }
        continue;
      }
      if (/[0-9]/.test(c) || (c === "." && /[0-9]/.test(s[i + 1] || ""))) {
        let j = i;
        while (/[0-9]/.test(s[j] || "")) j++;
        if (s[j] === "." && /[0-9]/.test(s[j + 1] || "")) { j++; while (/[0-9]/.test(s[j] || "")) j++; }
        t.push({t: "num", v: s.slice(i, j)}); i = j; continue;
      }
      if (/\p{L}/u.test(c)) { t.push({t: "let", v: c}); i++; continue; }
      t.push({t: "ch", v: c}); i++;
    }
    return t;
  }

  const err = m => { throw new Error(m); };
  const isOpenCh = x => x && x.t === "ch" && "([{".includes(x.v);

  class Parser {
    constructor(tk) { this.tk = tk; this.p = 0; }
    peek(o = 0) { return this.tk[this.p + o]; }
    next() { return this.tk[this.p++]; }
    isCh(v, o = 0) { const x = this.peek(o); return !!x && x.t === "ch" && x.v === v; }
    isCmd(v, o = 0) { const x = this.peek(o); return !!x && x.t === "cmd" && x.v === v; }
    expectCh(v) { if (!this.isCh(v)) err("Falta «" + v + "»."); this.p++; }

    /* lista de tokens entre { y } (con anidamiento) */
    grab() {
      if (!this.isCh("{")) {                         // un solo token sin llaves
        const x = this.next();
        if (!x) err("Falta un argumento.");
        return [x];
      }
      this.p++;
      let d = 1; const out = [];
      while (this.p < this.tk.length) {
        const x = this.next();
        if (x.t === "ch" && x.v === "{") d++;
        else if (x.t === "ch" && x.v === "}") { d--; if (d === 0) return out; }
        out.push(x);
      }
      err("Llave sin cerrar.");
    }
    sub(tokens) { return new Parser(tokens).parseAll(); }
    parseAll() {
      const s = this.parseSeq(null);
      if (this.p < this.tk.length) err("Hay un paréntesis o llave de cierre sin pareja.");
      return s;
    }
    script() {                                        // argumento de ^ o _
      return this.sub(this.grab());
    }
    rawName(tokens) {
      return tokens.map(x => x.t === "cmd" ? (GREEK[x.v] || "") : x.v).join("");
    }

    /* ---- secuencia con multiplicación implícita ---- */
    parseSeq(stop) {
      const out = [];
      let prevAtom = false;
      while (this.p < this.tk.length) {
        const t = this.peek();
        if (stop && stop(t)) break;
        const r = this.item();
        if (r.atom && prevAtom) out.push("*");
        out.push(r.s);
        prevAtom = r.atom;
      }
      return out.join("").replace(/\s+/g, " ").trim();
    }
    termSeq() {                                        // hasta + - = , ) ] } (para Σ, lim)
      return this.parseSeq(t => (t.t === "ch" && "+-=,;)]}".includes(t.v)) || (t.t === "cmd" && (t.v === "right" || t.v === "\\")));
    }

    item() {
      const t = this.peek();
      if (t.t === "ch") {
        if ("+-=<>:;".includes(t.v)) { this.p++; return {s: " " + t.v + " ", atom: false}; }
        if (t.v === ",") { this.p++; return {s: ", ", atom: false}; }
        if (t.v === "*" || t.v === "/") { this.p++; return {s: " " + t.v + " ", atom: false}; }
        if (t.v === "&") err("«&» solo se usa dentro de una matriz.");
      }
      if (t.t === "cmd") {
        if (OPS[t.v]) { this.p++; return {s: " " + OPS[t.v] + " ", atom: false}; }
        if (",;: !".includes(t.v) && t.v.length === 1) { this.p++; return {s: "", atom: false}; }
        if (["quad", "qquad", "displaystyle", "textstyle", "limits", "nolimits"].includes(t.v)) { this.p++; return {s: "", atom: false}; }
        if (t.v === "pm") err("«±» no está soportado: escribe las dos opciones por separado.");
      }
      return {s: this.atomPost(), atom: true};
    }

    /* ---- átomo con sufijos ^ ! ---- */
    atomPost() {
      let s = this.atom();
      for (;;) {
        if (this.isCh("^")) {
          this.p++;
          const toks = this.grab(), e = this.rawName(toks);
          if (toks.length === 1 && (e === "T" || (toks[0].t === "cmd" && (toks[0].v === "top" || toks[0].v === "intercal")))) s += "^T";
          else if (e === "H" || (toks.length === 1 && toks[0].t === "cmd" && toks[0].v === "dagger")) s += "^H";
          else s += "**(" + this.sub(toks) + ")";
        } else if (this.isCh("!")) { this.p++; s = "factorial(" + s + ")"; }
        else if (this.isCh("'")) { this.p++; }
        else break;
      }
      return s;
    }

    /* contenido de un paréntesis ya abierto; devuelve el interior */
    groupInner(openTok) {
      let closeStop;
      if (openTok === "(") closeStop = t => t.t === "ch" && t.v === ")";
      else if (openTok === "[") closeStop = t => t.t === "ch" && t.v === "]";
      const s = this.parseSeq(closeStop);
      if (!this.peek()) err("Falta cerrar «" + openTok + "».");
      this.p++;
      return s;
    }
    argGroup() {            // ¿hay un paréntesis de función a continuación? devuelve interior o null
      if (this.isCh("(")) { this.p++; return this.groupInner("("); }
      if (this.isCmd("left") && this.peek(1) && this.peek(1).t === "ch" && this.peek(1).v === "(") {
        this.p += 2;
        const s = this.parseSeq(t => t.t === "cmd" && t.v === "right");
        if (!this.peek()) err("Falta \\right.");
        this.p += 2;        // \right )
        return s;
      }
      return null;
    }
    productArg(allowFunc) {  // argumento sin paréntesis: producto de átomos consecutivos
      const parts = [];
      for (;;) {
        const t = this.peek();
        if (!t) break;
        const isAtomStart = t.t === "num" || t.t === "let" ||
          (t.t === "ch" && ("([{|".includes(t.v))) ||
          (t.t === "cmd" && !OPS[t.v] && !",;: !".includes(t.v) && !["right", "quad", "qquad", "pm", "\\"].includes(t.v));
        if (!isAtomStart) break;
        const isFunc = t.t === "cmd" && (FUNCS[t.v] || ["int", "sum", "prod", "lim", "frac", "sqrt"].includes(t.v));
        if (isFunc && parts.length && !allowFunc) break;
        if (isFunc && parts.length) break;
        parts.push(this.atomPost());
        if (isFunc) break;
      }
      if (!parts.length) err("Falta el argumento de la función.");
      return parts.join("*");
    }
    wrap(s) { return /^[\w.]+$/.test(s) ? s : "(" + s + ")"; }

    /* ---- átomos ---- */
    atom() {
      const t = this.next();
      if (!t) err("Expresión incompleta.");
      if (t.t === "num") return t.v;
      if (t.t === "let") return this.letter(t.v);
      if (t.t === "ch") {
        if (t.v === "(") return "(" + this.groupInner("(") + ")";
        if (t.v === "[") return "[" + this.groupInner("[") + "]";
        if (t.v === "{") { this.p--; return "(" + this.sub(this.grab()) + ")"; }
        if (t.v === "|") {
          const s = this.parseSeq(x => x.t === "ch" && x.v === "|");
          if (!this.peek()) err("Falta cerrar «|».");
          this.p++;
          return "Abs(" + s + ")";
        }
        if (t.v === ")" || t.v === "]" || t.v === "}") err("Hay un «" + t.v + "» sin pareja.");
        if (t.v === "." ) return ".";
        err("Símbolo no reconocido: «" + t.v + "».");
      }
      return this.command(t.v);
    }
    letter(c) {
      let name = c;
      if (this.isCh("_")) { this.p++; name += "_" + this.rawName(this.grab()); }
      if (FUNLET.has(c) && (this.isCh("(") || (this.isCmd("left") && this.peek(1) && this.peek(1).v === "("))) {
        const a = this.argGroup();
        return name + "(" + a + ")";
      }
      return name;
    }
    namedAtom(nm) {
      const a = this.argGroup();
      return a !== null ? nm + "(" + a + ")" : nm;
    }

    command(v) {
      if (GREEK[v]) {
        let name = GREEK[v];
        if (this.isCh("_")) { this.p++; name += "_" + this.rawName(this.grab()); }
        return name;
      }
      switch (v) {
        case "pi": return "pi";
        case "infty": return "oo";
        case "exponentialE": return "E";
        case "imaginaryI": return "I";
        case "differentialD": case "mathrm": case "operatorname": case "mathit": case "textrm": case "text": case "mathsf": case "mathtt": {
          const raw = this.rawName(this.grab());
          if (v === "mathrm" && raw === "e") return "E";
          if (v === "mathrm" && raw === "i") return "I";
          if (FUNCS[raw]) return this.funcCall(raw);
          return this.namedAtom(raw);
        }
        case "mathbf": case "boldsymbol": case "vec": case "hat": case "bar": case "overline": case "mathbb": case "mathcal":
        case "underline": case "tilde": case "overrightarrow": case "bm":
          return this.sub(this.grab());
        case "dot": case "ddot": case "dddot": {
          const nm = this.sub(this.grab());
          return nm + (v === "dot" ? "." : v === "ddot" ? ".." : "...");
        }
        case "left": return this.leftRight();
        case "{": return "{";
        case "}": return "}";
        case "lvert": case "vert": {
          const s = this.parseSeq(x => x.t === "cmd" && (x.v === "rvert" || x.v === "vert"));
          this.p++;
          return "Abs(" + s + ")";
        }
        case "frac": case "dfrac": case "tfrac": return this.frac();
        case "sqrt": return this.sqrt();
        case "begin": return this.env();
        case "int": return this.integral();
        case "sum": case "prod": return this.bigop(v);
        case "lim": return this.limit();
        case "partial": err("Escribe la derivada como \\frac{\\partial}{\\partial x} f.");
        case "placeholder": err("Hay recuadros vacíos: complétalos.");
        default:
          if (FUNCS[v]) return this.funcCall(v);
          err("No sé interpretar «\\" + v + "».");
      }
    }

    funcCall(name) {
      let fn = FUNCS[name] || name, exp = null, base = null;
      if (this.isCh("^")) { this.p++; exp = this.sub(this.grab()); }
      if (this.isCh("_") && fn === "log") { this.p++; base = this.sub(this.grab()); }
      let arg = this.argGroup();
      if (arg === null) arg = this.productArg(true);
      if (exp !== null && exp.replace(/\s/g, "") === "-1" && INVERSE[fn]) return INVERSE[fn] + "(" + arg + ")";
      let call = fn + "(" + arg + (base ? ", " + base : "") + ")";
      if (exp !== null) call = "(" + call + ")**(" + exp + ")";
      return call;
    }

    leftRight() {
      const d = this.next();
      if (!d) err("Falta el delimitador después de \\left.");
      const dv = d.t === "cmd" ? d.v : d.v;
      const stopR = x => x.t === "cmd" && x.v === "right";
      const s = this.parseSeq(stopR);
      if (!this.peek()) err("Falta \\right.");
      this.p++; this.p++;            // \right y su delimitador
      if (dv === "|" || dv === "vert" || dv === "lvert") return "Abs(" + s + ")";
      if (dv === "[") return "[" + s + "]";
      if (dv === "{" ) return "{" + s + "}";
      if (dv === ".") return s;
      return "(" + s + ")";
    }

    frac() {
      const nt = this.grab(), dt = this.grab();
      const flat = ts => ts.map(x => x.t === "cmd" ? (x.v === "partial" ? "∂" : x.v === "mathrm" || x.v === "differentialD" ? "" : "\\" + x.v) : x.v).join("");
      const ns = flat(nt), ds = flat(dt);
      let m1 = /^(d|∂)(?:\^(\d+))?$/.exec(ns), m2 = /^(d|∂)(\p{L})(?:\^(\d+))?$/u.exec(ds);
      let m3 = /^(d|∂)(?:\^(\d+))?(\p{L})$/u.exec(ns);
      if (m2 && (m1 || m3)) {
        const order = parseInt(m2[3] || (m1 && m1[2]) || "1", 10) || 1;
        const v = m2[2];
        let f;
        if (m1) { f = this.argGroup(); if (f === null) f = this.productArg(true); }
        else f = m3[3] + "(" + v + ")";
        return "diff(" + f + ", " + v + (order > 1 ? ", " + order : "") + ")";
      }
      const a = this.sub(nt), b = this.sub(dt);
      return "(" + this.wrap(a) + "/" + this.wrap(b) + ")";
    }

    sqrt() {
      let n = null;
      if (this.isCh("[")) {
        this.p++;
        const idx = [];
        while (this.peek() && !this.isCh("]")) idx.push(this.next());
        this.p++;
        n = this.sub(idx);
      }
      const x = this.sub(this.grab());
      return n ? "(" + x + ")**(1/(" + n + "))" : "sqrt(" + x + ")";
    }

    env() {
      const name = this.rawName(this.grab());
      if (!BEGINFIX.has(name)) err("Entorno «" + name + "» no soportado (usa matrices).");
      const body = []; let depth = 1;
      while (this.p < this.tk.length) {
        const x = this.next();
        if (x.t === "cmd" && x.v === "begin") depth++;
        if (x.t === "cmd" && x.v === "end") { depth--; if (depth === 0) { this.grab(); break; } }
        body.push(x);
      }
      if (depth !== 0) err("Matriz sin cerrar.");
      const rows = [[[]]]; let d = 0;
      for (const x of body) {
        if (x.t === "cmd" && x.v === "begin") d++;
        if (x.t === "cmd" && x.v === "end") d--;
        if (d === 0 && x.t === "cmd" && x.v === "\\") rows.push([[]]);
        else if (d === 0 && x.t === "ch" && x.v === "&") rows[rows.length - 1].push([]);
        else rows[rows.length - 1][rows[rows.length - 1].length - 1].push(x);
      }
      const vals = rows.filter(r => r.some(c => c.length)).map(r => r.map(c => this.sub(c)));
      if (!vals.length) err("Matriz vacía.");
      const w = vals[0].length;
      if (vals.some(r => r.length !== w)) err("Todas las filas de la matriz deben tener las mismas columnas.");
      let m = w === 1 ? "[" + vals.map(r => r[0]).join(", ") + "]" : "[" + vals.map(r => "[" + r.join(", ") + "]").join(", ") + "]";
      if (w === 1) m = "[" + vals.map(r => "[" + r[0] + "]").join(", ") + "]";
      if (name === "vmatrix" || name === "Vmatrix") return "det(" + m + ")";
      return m;
    }

    limits() {              // _{...}^{...} tras ∫ Σ ∏ lim
      let lo = null, hi = null;
      while (this.isCh("_") || this.isCh("^")) {
        const w = this.next().v, toks = this.grab();
        if (w === "_") lo = toks; else hi = toks;
      }
      return {lo, hi};
    }

    integral() {
      const {lo, hi} = this.limits();
      const start = this.p; let idx = -1, depth = 0;
      const isD = x => x && ((x.t === "let" && x.v === "d") || (x.t === "cmd" && x.v === "differentialD"));
      for (let i = start; i < this.tk.length; i++) {
        const x = this.tk[i];
        if (x.t === "ch" && "({[".includes(x.v)) depth++;
        else if (x.t === "ch" && ")}]".includes(x.v)) depth--;
        else if (x.t === "cmd" && x.v === "left") depth++;
        else if (x.t === "cmd" && x.v === "right") depth--;
        else if (x.t === "cmd" && x.v === "mathrm" && this.tk[i + 1] && this.tk[i + 1].v === "{" && this.tk[i + 2] && this.tk[i + 2].v === "d" && depth === 0) {
          const nx = this.tk[i + 4]; if (nx && (nx.t === "let" || (nx.t === "cmd" && GREEK[nx.v]))) { idx = i; break; }
        }
        if (depth === 0 && isD(x)) {
          const nx = this.tk[i + 1];
          if (nx && (nx.t === "let" || (nx.t === "cmd" && GREEK[nx.v]))) { idx = i; break; }
        }
      }
      if (idx < 0) err("En la integral falta el diferencial (dx).");
      const body = this.sub(this.tk.slice(start, idx));
      let j = idx;
      if (this.tk[j].t === "cmd" && this.tk[j].v === "mathrm") j += 3;   // \mathrm { d }
      j++;
      const vt = this.tk[j];
      const v = vt.t === "let" ? vt.v : GREEK[vt.v];
      this.p = j + 1;
      if (lo && hi) return "integrate(" + body + ", [" + v + ", " + this.sub(lo) + ", " + this.sub(hi) + "])";
      return "integrate(" + body + ", " + v + ")";
    }

    bigop(kind) {
      const {lo, hi} = this.limits();
      if (!lo || !hi) err("Escribe los límites de " + (kind === "sum" ? "la suma" : "el producto") + " (índice=inicio abajo y fin arriba).");
      const eq = lo.findIndex(x => x.t === "ch" && x.v === "=");
      if (eq < 0) err("El límite inferior debe ser «índice=inicio».");
      const k = this.sub(lo.slice(0, eq)), a = this.sub(lo.slice(eq + 1)), b = this.sub(hi);
      const body = this.termSeq();
      return (kind === "sum" ? "summation(" : "product(") + body + ", (" + k + ", " + a + ", " + b + "))";
    }

    limit() {
      const {lo} = this.limits();
      if (!lo) err("Escribe bajo «lim» la variable y el punto (x→a).");
      const i = lo.findIndex(x => x.t === "cmd" && (x.v === "to" || x.v === "rightarrow"));
      if (i < 0) err("Bajo «lim» escribe x→a.");
      const v = this.sub(lo.slice(0, i));
      let tg = lo.slice(i + 1), dir = null;
      const n = tg.length;
      if (n >= 2 && tg[n - 2].t === "ch" && tg[n - 2].v === "^") { dir = tg[n - 1].v; tg = tg.slice(0, n - 2); }
      else if (n >= 4 && tg[n - 4].v === "^" && tg[n - 3].v === "{") { dir = tg[n - 2].v; tg = tg.slice(0, n - 4); }
      const body = this.termSeq();
      return "limit(" + body + ", " + v + ", " + this.sub(tg) + (dir === "+" || dir === "-" ? ", '" + dir + "'" : "") + ")";
    }
  }

  function latex2expr(latex) {
    const src = String(latex || "").trim();
    if (!src) return "";
    const s = new Parser(tokenize(src)).parseAll();
    return s.replace(/\s+/g, " ").replace(/(^|[(,\[*/]) ?- (?=[\w(])/g, "$1-").replace(/\( /g, "(").replace(/ \)/g, ")").replace(/ ,/g, ",").trim();
  }
  root.latex2expr = latex2expr;
  if (typeof module !== "undefined" && module.exports) module.exports = latex2expr;
})(typeof window !== "undefined" ? window : globalThis);
