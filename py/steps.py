"""Pasos intermedios (explicaciones en LaTeX) de las operaciones principales.

explain(nombre, args, kwargs) -> lista de pasos; cada paso es un dict con
claves opcionales: title (texto), op (LaTeX en línea), latex (LaTeX), text (texto).
"""
from __future__ import annotations

import sympy as sp
from sympy import Matrix, MatrixBase

from engine import _GREEK, _coerce, _nice, _sorted_keys, _sub, _tex, mk_symbol

MAX_N = 6


def L(x) -> str:
    return _tex(x)


def _gk(s: str) -> str:
    for ch, name in _GREEK.items():
        s = s.replace(ch, "\\" + name + " ")
    return s


def vm(M) -> str:
    return _gk(sp.latex(M, mat_str="vmatrix", mat_delim=""))


def aug(M, k=0) -> str:
    n = M.cols
    body = r"\\".join("&".join(L(M[i, j]) for j in range(n)) for i in range(M.rows))
    spec = ("c" * (n - k) + "|" + "c" * k) if 0 < k < n else "c" * n
    return r"\left[\begin{array}{%s}%s\end{array}\right]" % (spec, body)


def vec(M) -> str:
    return L(M)


def S(title="", latex="", op="", text=""):
    d = {}
    if title: d["title"] = title
    if op: d["op"] = op
    if latex: d["latex"] = latex
    if text: d["text"] = text
    return d


def _coef(k) -> str:
    neg = k.could_extract_minus_sign()
    a = -k if neg else k
    s = "" if a == 1 else (rf"\left({L(a)}\right)" if a.is_Add else L(a))
    return (" + " if neg else " - ") + s + ("\\," if s else "")


def gj(M, k=0, ncoef=None, full=True, normalize=True, limit=40):
    """Eliminación de Gauss(-Jordan) registrando cada operación entre filas."""
    M = M.copy()
    steps, ops, piv, r = [], 0, [], 0
    ncoef = M.cols - k if ncoef is None else ncoef

    def log(op):
        nonlocal ops
        ops += 1
        if ops <= limit:
            steps.append(S(op=op, latex=aug(M, k)))
        elif ops == limit + 1:
            steps.append(S(text="… se omiten las operaciones restantes."))

    for c in range(ncoef):
        if r >= M.rows:
            break
        p = next((i for i in range(r, M.rows) if _nice(M[i, c]) != 0), None)
        if p is None:
            continue
        if p != r:
            M.row_swap(p, r)
            log(rf"R_{{{r + 1}}}\leftrightarrow R_{{{p + 1}}}")
        pv = M[r, c]
        if normalize and pv != 1:
            M[r, :] = (M[r, :] / pv).applyfunc(_nice)
            log(rf"R_{{{r + 1}}}\leftarrow \left({L(1 / pv)}\right)R_{{{r + 1}}}")
        for i in (range(M.rows) if full else range(r + 1, M.rows)):
            if i == r or _nice(M[i, c]) == 0:
                continue
            q = _nice(M[i, c] / M[r, c])
            M[i, :] = (M[i, :] - q * M[r, :]).applyfunc(_nice)
            log(rf"R_{{{i + 1}}}\leftarrow R_{{{i + 1}}}{_coef(q)}R_{{{r + 1}}}")
        piv.append(c)
        r += 1
    return M, steps, piv


def _big(M):
    return isinstance(M, MatrixBase) and max(M.shape) > MAX_N


# ---------------------------------------------------------------- determinante
def st_det(A, name="A"):
    n = A.rows
    if n == 1:
        return [S("Matriz 1×1", rf"\det {name}={L(A[0, 0])}")]
    if n == 2:
        a, b, c, d = list(A)
        return [S("Fórmula del determinante 2×2", r"\begin{vmatrix}a&b\\c&d\end{vmatrix}=ad-bc"),
                S("Sustituimos", rf"{vm(A)}=({L(a)})({L(d)})-({L(b)})({L(c)})"),
                S("Resultado", rf"\det {name}={L(_nice(A.det()))}")]
    cands = [(sum(1 for j in range(n) if _nice(A[i, j]) == 0), "fila", i) for i in range(n)]
    cands += [(sum(1 for i in range(n) if _nice(A[i, j]) == 0), "columna", j) for j in range(n)]
    z, kind, idx = max(cands, key=lambda t: t[0])
    out = [S(f"Desarrollo por cofactores a lo largo de la {kind} {idx + 1}"
             + (" (la que tiene más ceros)" if z else ""),
             rf"\det {name}=\sum_j (-1)^{{i+j}}\,a_{{ij}}\,M_{{ij}}")]
    terms, total = [], 0
    for t in range(n):
        i, j = (idx, t) if kind == "fila" else (t, idx)
        e = A[i, j]
        if _nice(e) == 0:
            continue
        minor = A.minor_submatrix(i, j)
        val = _nice(minor.det())
        sign = (-1) ** (i + j)
        term = _nice(sign * e * val)
        total += term
        sg = "+" if sign > 0 else "-"
        out.append(S(f"Término a{_sub(i + 1)}{_sub(j + 1)}",
                     rf"{sg}\,\left({L(e)}\right)\cdot {vm(minor)}={sg}\,\left({L(e)}\right)\cdot\left({L(val)}\right)={L(term)}"))
    out.append(S("Sumamos los términos", rf"\det {name}={L(_nice(total))}"))
    return out


def st_trace(A):
    d = [A[i, i] for i in range(A.rows)]
    return [S("Suma de la diagonal", r"\operatorname{tr}A=" + "+".join(L(x) for x in d) + "=" + L(_nice(sum(d))))]


def st_inv(A):
    n = A.rows
    d = _nice(A.det())
    out = [S("Determinante", rf"\det A={L(d)}")]
    if d == 0:
        return out + [S(text="El determinante es 0: la matriz no es invertible.")]
    if d.is_zero is None:
        out.append(S(text="Suponemos det A ≠ 0 (depende de los símbolos)."))
    out.append(S("Método de Gauss–Jordan: reducimos [A | I] hasta obtener [I | A⁻¹]",
                 aug(A.row_join(sp.eye(n)), n)))
    R, steps, _ = gj(A.row_join(sp.eye(n)), k=n)
    out += steps
    out.append(S("Resultado", rf"A^{{-1}}={L(_nice(A.inv()))}"))
    return out


def st_rref(A):
    out = [S("Matriz inicial", aug(A))]
    R, steps, piv = gj(A)
    out += steps
    out.append(S("Forma escalonada reducida", aug(R),
                 text="Columnas pivote: " + (", ".join(str(p + 1) for p in piv) or "ninguna")))
    return out


def st_solve_linear(A, b):
    out = [S("Matriz aumentada [A | b]", aug(A.row_join(b), b.cols))]
    R, steps, piv = gj(A.row_join(b), k=b.cols)
    out += steps
    n = A.cols
    bad = any(all(_nice(R[i, j]) == 0 for j in range(n)) and any(_nice(R[i, j]) != 0 for j in range(n, R.cols))
              for i in range(R.rows))
    free = [j for j in range(n) if j not in piv]
    if bad:
        out.append(S(text="Una fila queda como 0 = c con c ≠ 0: el sistema es incompatible (sin solución)."))
    elif free:
        out.append(S(text="Variables libres: " + ", ".join(f"x{_sub(j + 1)}" for j in free) +
                     ". Las demás variables se expresan en función de ellas: infinitas soluciones."))
    else:
        out.append(S(text="Cada variable tiene pivote: la solución única se lee en la última columna."))
    return out


def st_rank(A):
    R, steps, piv = gj(A, full=False, normalize=False)
    return [S("Matriz inicial", aug(A))] + steps + [
        S("Forma escalonada", aug(R), text=f"Filas no nulas (pivotes): {len(piv)}  →  rango = {len(piv)}")]


def st_null(A):
    out = st_rref(A)
    R, _, piv = gj(A)
    free = [j for j in range(A.cols) if j not in piv]
    if not free:
        return out + [S(text="No hay variables libres: el núcleo es {0}.")]
    out.append(S(text="Variables libres: " + ", ".join(f"x{_sub(j + 1)}" for j in free)))
    for r, c in enumerate(piv):
        rhs = "".join(rf"+\left({L(-R[r, j])}\right)x_{{{j + 1}}}" for j in free if _nice(R[r, j]) != 0) or "0"
        out.append(S(latex=rf"x_{{{c + 1}}}={rhs.lstrip('+')}"))
    return out


def st_col(A):
    out = st_rref(A)
    _, _, piv = gj(A)
    return out + [S(text="Las columnas de A (originales) que corresponden a los pivotes forman la base: columnas "
                    + ", ".join(str(p + 1) for p in piv))]


# ------------------------------------------------------------- valores propios
def st_charpoly(A):
    lam = mk_symbol("λ")
    M = A - lam * sp.eye(A.rows)
    out = [S("Formamos A − λI", rf"A-\lambda I={L(M)}")]
    out += [dict(s, title=("Determinante de A − λI · " + s.get("title", "")).rstrip(" ·")) if s.get("title") else s
            for s in st_det(M, "(A-\\lambda I)")]
    p = A.charpoly(lam).as_expr()
    out.append(S("Polinomio característico", rf"p(\lambda)={L(p)}"))
    out.append(S("Factorizado", rf"p(\lambda)={L(sp.factor(p))}"))
    return out


def st_eig(A, vectors=True):
    lam = mk_symbol("λ")
    out = st_charpoly(A)
    ev = A.eigenvals()
    keys = _sorted_keys(ev.keys())
    out.append(S("Valores propios (raíces de p(λ) = 0)",
                 r",\quad ".join(rf"\lambda_{{{i}}}={L(_nice(k))}\ (\text{{mult. }}{ev[k]})" for i, k in enumerate(keys, 1))))
    if not vectors:
        return out
    for i, k in enumerate(keys, 1):
        M = (A - k * sp.eye(A.rows)).applyfunc(_nice)
        out.append(S(f"Vectores propios de λ{_sub(i)} = {sp.sstr(_nice(k))}: resolvemos (A − λI)v = 0", L(M)))
        R, steps, piv = gj(M, limit=12)
        out += steps
        ns = M.nullspace()
        out.append(S("Base del espacio propio", ",\\quad ".join(rf"v_{{{i}{j}}}={L(_nice(v))}" for j, v in enumerate(ns, 1))))
    return out


def st_diag(A):
    out = st_eig(A)
    try:
        P, D = A.diagonalize()
        out.append(S("Matrices de la diagonalización", rf"P={L(_nice(P))},\qquad D={L(_nice(D))}"))
        out.append(S("Relación", r"A=P\,D\,P^{-1}"))
    except Exception:
        out.append(S(text="No hay suficientes vectores propios independientes: no es diagonalizable."))
    return out


def st_lu(A):
    R, steps, _ = gj(A, full=False, normalize=False)
    return [S("Eliminación gaussiana (sin normalizar pivotes)", L(A))] + steps + [
        S("U es la matriz triangular obtenida; L guarda los multiplicadores de cada operación "
          "R_i ← R_i − m·R_j (con 1 en la diagonal).", L(R))]


# --------------------------------------------------------------------- vectores
def _col(v):
    return v.T if v.rows == 1 and v.cols > 1 else v


def st_dot(u, v):
    u, v = _col(u), _col(v)
    prods = [rf"\left({L(a)}\right)\left({L(b)}\right)" for a, b in zip(u, v)]
    return [S("Definición", r"u\cdot v=\sum_i u_i v_i"),
            S("Sustituimos", r"u\cdot v=" + "+".join(prods)),
            S("Resultado", r"u\cdot v=" + L(_nice(u.dot(v))))]


def st_cross(u, v):
    u, v = _col(u), _col(v)
    r = _nice(u.cross(v))
    return [S("Fórmula", r"u\times v=\begin{pmatrix}u_2v_3-u_3v_2\\u_3v_1-u_1v_3\\u_1v_2-u_2v_1\end{pmatrix}"),
            S("Sustituimos", rf"u\times v=\begin{{pmatrix}}({L(u[1])})({L(v[2])})-({L(u[2])})({L(v[1])})\\"
                             rf"({L(u[2])})({L(v[0])})-({L(u[0])})({L(v[2])})\\({L(u[0])})({L(v[1])})-({L(u[1])})({L(v[0])})\end{{pmatrix}}"),
            S("Resultado", rf"u\times v={L(r)}")]


def st_norm(v, p=None):
    v = _col(v)
    sq = "+".join(rf"\left({L(a)}\right)^2" for a in v)
    return [S("Definición", r"\|v\|=\sqrt{\sum_i v_i^2}"),
            S("Sustituimos", rf"\|v\|=\sqrt{{{sq}}}"),
            S("Resultado", rf"\|v\|={L(_nice(v.norm()))}")]


def st_angle(u, v):
    u, v = _col(u), _col(v)
    d, nu, nv = _nice(u.dot(v)), _nice(u.norm()), _nice(v.norm())
    c = _nice(d / (nu * nv))
    return [S("Fórmula", r"\cos\theta=\dfrac{u\cdot v}{\|u\|\,\|v\|}"),
            S("Valores", rf"u\cdot v={L(d)},\quad \|u\|={L(nu)},\quad \|v\|={L(nv)}"),
            S("Sustituimos", rf"\cos\theta={L(c)}"),
            S("Resultado", rf"\theta=\arccos\left({L(c)}\right)={L(_nice(sp.acos(c)))}")]


def st_proj(u, v):
    u = _col(u)
    if v.cols > 1 and v.rows > 1:
        return [S("Proyección sobre el espacio columna de A", r"\operatorname{proj}=A\,(A^TA)^{-1}A^T u"),
                S("Resultado", L(_nice(v * (v.H * v).inv() * v.H * u)))]
    v = _col(v)
    n, d = _nice(u.dot(v)), _nice(v.dot(v))
    return [S("Fórmula", r"\operatorname{proj}_v u=\dfrac{u\cdot v}{v\cdot v}\,v"),
            S("Valores", rf"u\cdot v={L(n)},\quad v\cdot v={L(d)}"),
            S("Resultado", rf"\operatorname{{proj}}_v u=\dfrac{{{L(n)}}}{{{L(d)}}}{L(v)}={L(_nice(n / d * v))}")]


def st_gs(vs, ortho=False):
    out, us = [S("Proceso de Gram–Schmidt", r"u_k=v_k-\sum_{j<k}\dfrac{v_k\cdot u_j}{u_j\cdot u_j}\,u_j")], []
    for k, v in enumerate(vs, 1):
        w, parts = v, []
        for j, u in enumerate(us, 1):
            num, den = _nice(v.dot(u)), _nice(u.dot(u))
            parts.append(rf"\dfrac{{{L(num)}}}{{{L(den)}}}\,u_{{{j}}}")
            w = w - num / den * u
        w = _nice(w)
        us.append(w)
        expr = rf"u_{{{k}}}=v_{{{k}}}" + "".join(" - " + p for p in parts) + rf"={L(w)}"
        out.append(S(f"Vector {k}", expr))
    if ortho:
        out.append(S("Normalizamos: q_k = u_k / ‖u_k‖", ",\\quad ".join(
            rf"q_{{{k}}}={L(_nice(u.normalized()))}" for k, u in enumerate(us, 1))))
    return out


def st_matmul(A, B):
    out = [S("Producto de matrices", r"(AB)_{ij}=\sum_k a_{ik}b_{kj}")]
    for i in range(A.rows):
        for j in range(B.cols):
            terms = "+".join(rf"({L(A[i, k])})({L(B[k, j])})" for k in range(A.cols))
            out.append(S(latex=rf"c_{{{i + 1}{j + 1}}}={terms}={L(_nice((A * B)[i, j]))}"))
    out.append(S("Resultado", rf"AB={L(_nice(A * B))}"))
    return out


def st_solve_scalar(eq, *rest):
    expr = eq.lhs - eq.rhs if isinstance(eq, sp.Equality) else eq
    x = rest[0] if rest and isinstance(rest[0], sp.Symbol) else (sorted(expr.free_symbols, key=str) or [None])[0]
    out = [S("Pasamos todo a un lado: f(x) = 0", rf"{L(sp.expand(expr))}=0")]
    if x is not None and expr.is_polynomial(x) and sp.degree(expr, x) == 2:
        a, b, c = sp.Poly(expr, x).all_coeffs()
        d = _nice(b ** 2 - 4 * a * c)
        out += [S("Ecuación cuadrática  ax² + bx + c = 0", rf"a={L(a)},\quad b={L(b)},\quad c={L(c)}"),
                S("Discriminante", rf"\Delta=b^2-4ac={L(d)}"),
                S("Fórmula general", rf"x=\dfrac{{-b\pm\sqrt{{\Delta}}}}{{2a}}")]
    else:
        out.append(S("Factorizamos", rf"{L(sp.factor(expr))}=0"))
    out.append(S(text="Cada factor igualado a 0 da una solución."))
    return out


def st_dsolve(eq, func=None, **kw):
    try:
        hints = sp.classify_ode(eq, func)
        return [S(text="Tipo de ecuación / métodos que aplican (SymPy): " + ", ".join(hints[:5]))]
    except Exception:
        return []



# =============================================================================
# CÁLCULO
# =============================================================================
def _vl(a):
    if isinstance(a, MatrixBase):
        return list(a)
    if isinstance(a, (list, tuple)):
        return list(a)
    return [a]


def _dfrac(x):
    return rf"\dfrac{{d}}{{d{L(x)}}}"


def _br(t):
    return rf"\left[{L(t)}\right]"


def _simple(e, x):
    if not e.has(x) or e == x:
        return True
    if e.is_Pow and e.base == x and not e.exp.has(x):
        return True
    if e.is_Mul:
        c, r = e.as_independent(x)
        return c != 1 and _simple(r, x)
    return False


def _d_expl(e, x, out, depth=0):
    """Explica la derivada de e respecto a x añadiendo pasos a `out`; devuelve la derivada."""
    d = sp.diff(e, x)
    if depth > 3 or len(out) > 40 or _simple(e, x):
        return d
    lhs = rf"{_dfrac(x)}{_br(e)}"
    if e.is_Add:
        out.append(S("Regla de la suma: se deriva término a término",
                     lhs + "=" + "+".join(rf"{_dfrac(x)}{_br(t)}" for t in e.args)))
        for t in e.args:
            _d_expl(t, x, out, depth + 1)
        out.append(S("Sumamos los resultados", lhs + "=" + L(d)))
        return d
    if e.is_Mul:
        c, r = e.as_independent(x)
        if c != 1:
            out.append(S("La constante sale de la derivada", rf"{lhs}={L(c)}\,{_dfrac(x)}{_br(r)}"))
            _d_expl(r, x, out, depth + 1)
            out.append(S("Resultado", lhs + "=" + L(d)))
            return d
        n, dn = sp.fraction(e)
        if dn != 1 and dn.has(x):
            u, v = n, dn
            out.append(S("Regla del cociente",
                         rf"\left(\dfrac{{u}}{{v}}\right)'=\dfrac{{u'v-uv'}}{{v^2}},\quad u={L(u)},\ v={L(v)}"))
            out.append(S("Derivadas de u y v", rf"u'={L(sp.diff(u, x))},\qquad v'={L(sp.diff(v, x))}"))
            _d_expl(u, x, out, depth + 1)
            _d_expl(v, x, out, depth + 1)
            out.append(S("Sustituimos", lhs + "=" + L(d)))
            return d
        u = e.args[0]
        v = sp.Mul(*e.args[1:])
        out.append(S("Regla del producto",
                     rf"(uv)'=u'v+uv',\quad u={L(u)},\ v={L(v)}"))
        out.append(S("Derivadas de u y v", rf"u'={L(sp.diff(u, x))},\qquad v'={L(sp.diff(v, x))}"))
        _d_expl(u, x, out, depth + 1)
        _d_expl(v, x, out, depth + 1)
        out.append(S("Sustituimos", lhs + "=" + L(d)))
        return d
    if e.is_Pow or isinstance(e, sp.exp):
        b, p = e.as_base_exp()
        if not p.has(x):
            out.append(S("Regla de la potencia con regla de la cadena",
                         rf"(u^n)'=n\,u^{{n-1}}\,u',\quad u={L(b)},\ n={L(p)},\ u'={L(sp.diff(b, x))}"))
            _d_expl(b, x, out, depth + 1)
        elif not b.has(x):
            out.append(S("Exponencial con regla de la cadena",
                         rf"(a^v)'=a^v\ln a\cdot v',\quad a={L(b)},\ v={L(p)},\ v'={L(sp.diff(p, x))}"))
            _d_expl(p, x, out, depth + 1)
        else:
            out.append(S("Derivación logarítmica",
                         rf"(u^v)'=u^v\left(v'\ln u+\dfrac{{v\,u'}}{{u}}\right),\quad u={L(b)},\ v={L(p)}"))
            _d_expl(b, x, out, depth + 1)
            _d_expl(p, x, out, depth + 1)
        out.append(S("Resultado", lhs + "=" + L(d)))
        return d
    if isinstance(e, sp.Function) and len(e.args) == 1:
        g = e.args[0]
        u = sp.Dummy("u")
        fp = sp.diff(e.func(u), u).subs(u, g)
        if g == x:
            out.append(S("Derivada tabulada", lhs + "=" + L(d)))
        else:
            out.append(S("Regla de la cadena",
                         rf"[f(g)]'=f'(g)\,g',\quad g={L(g)},\ f'(g)={L(fp)},\ g'={L(sp.diff(g, x))}"))
            _d_expl(g, x, out, depth + 1)
            out.append(S("Resultado", lhs + "=" + L(d)))
        return d
    return d


def st_diff(f, *rest):
    if isinstance(f, MatrixBase):
        return [S(text="La derivada se aplica a cada entrada de la matriz.")]
    seq = []
    for r in rest:
        if isinstance(r, (int, sp.Integer)) and seq:
            seq += [seq[-1]] * (int(r) - 1)
        elif isinstance(r, MatrixBase):
            seq += list(r)
        else:
            seq.append(r)
    if not seq:
        fs = sorted(f.free_symbols, key=str)
        seq = fs[:1]
    out = []
    cur = f
    for i, v in enumerate(seq[:4], 1):
        if len(seq) > 1:
            out.append(S(f"Derivada nº {i}: respecto a {sp.sstr(v)}", rf"{_dfrac(v)}{_br(cur)}"))
        _d_expl(cur, v, out)
        cur = sp.diff(cur, v)
    out.append(S("Resultado", rf"{L(cur)}"))
    simp = sp.simplify(cur)
    if simp != cur:
        out.append(S("Simplificado", rf"{L(simp)}"))
    return out


_RN = {
    "ConstantRule": "Integral de una constante", "ConstantTimesRule": "La constante sale de la integral",
    "PowerRule": "Regla de la potencia: ∫xⁿ dx = xⁿ⁺¹/(n+1)", "AddRule": "Linealidad: se integra término a término",
    "URule": "Cambio de variable (sustitución)", "PartsRule": "Integración por partes",
    "CyclicPartsRule": "Integración por partes cíclica (se repite el integrando)",
    "ExpRule": "Integral de una exponencial", "ReciprocalRule": "∫1/x dx = ln|x|",
    "ArctanRule": "Integral tipo arcotangente", "ArcsinRule": "Integral tipo arcoseno",
    "RewriteRule": "Reescribimos el integrando", "AlternativeRule": "Se puede resolver por varios métodos; seguimos uno",
    "TrigSubstitutionRule": "Sustitución trigonométrica", "NestedPowRule": "Potencia anidada",
    "DontKnowRule": "Sin método elemental disponible", "SinRule": "∫sen = −cos", "CosRule": "∫cos = sen",
    "TrigRule": "Integral trigonométrica elemental", "CompleteSquareRule": "Se completa el cuadrado",
    "SqrtQuadraticRule": "Raíz de un cuadrático", "PiecewiseRule": "Función por tramos",
}


def _int_walk(r, out, depth=0):
    if depth > 5 or len(out) > 36:
        return
    name = type(r).__name__
    x = getattr(r, "variable", None)
    f = getattr(r, "integrand", None)
    title = _RN.get(name, name.replace("Rule", ""))
    head = rf"\int {L(f)}\,d{L(x)}" if f is not None else ""
    extra = ""
    if name == "URule":
        uf = r.u_func
        extra = rf",\quad u={L(uf)},\ du={L(sp.diff(uf, x))}\,d{L(x)}"
        sub = getattr(r, "substep", None)
        if sub is not None:
            extra += rf"\ \Rightarrow\ \int {L(sub.integrand)}\,d{L(r.u_var)}"
    elif name == "PartsRule":
        try:
            v = sp.integrate(r.dv, x)
        except Exception:
            v = r.dv
        extra = (rf",\quad u={L(r.u)},\ dv={L(r.dv)}\,d{L(x)},\ du={L(sp.diff(r.u, x))}\,d{L(x)},\ v={L(v)}"
                 rf"\ \Rightarrow\ \int u\,dv=uv-\int v\,du")
    elif name == "ConstantTimesRule":
        extra = rf"={L(r.constant)}\int {L(r.other)}\,d{L(x)}"
    elif name == "AddRule":
        extra = "=" + "+".join(rf"\int {L(s_.integrand)}\,d{L(x)}" for s_ in r.substeps)
    elif name == "RewriteRule":
        extra = rf"=\int {L(r.rewritten)}\,d{L(x)}"
    elif name in ("DontKnowRule",):
        extra = ""
    else:
        try:
            extra = "=" + L(sp.integrate(f, x))
        except Exception:
            extra = ""
    out.append(S(title, head + extra))
    kids = []
    for a in ("substep", "second_step"):
        if getattr(r, a, None) is not None:
            kids.append(getattr(r, a))
    if hasattr(r, "substeps"):
        kids += list(r.substeps)
    if hasattr(r, "parts_rules"):
        kids += list(r.parts_rules)
    if name == "AlternativeRule" and r.alternatives:
        kids = [r.alternatives[0]]
    if name == "PartsRule" and getattr(r, "v_step", None) is not None:
        kids = [r.v_step] + kids
    for k in kids:
        if hasattr(k, "integrand") and name not in ("ConstantRule",):
            if not (name == "AddRule" and type(k).__name__ in ("ConstantRule",) and False):
                _int_walk(k, out, depth + 1)


def st_integrate(f, *rest):
    if isinstance(f, MatrixBase):
        return [S(text="La integral se aplica a cada entrada de la matriz.")]
    out = []
    if rest and isinstance(rest[0], MatrixBase):
        lst = list(rest[0])
    elif rest and isinstance(rest[0], (list, tuple)):
        lst = list(rest[0])
    else:
        lst = None
    x = (lst[0] if lst else rest[0]) if rest else (sorted(f.free_symbols, key=str) or [sp.Symbol("x")])[0]
    from sympy.integrals import manualintegrate as mi
    out.append(S("Integral a resolver", rf"\int {L(f)}\,d{L(x)}" if not lst or len(lst) < 3
                 else rf"\int_{{{L(lst[1])}}}^{{{L(lst[2])}}} {L(f)}\,d{L(x)}"))
    try:
        rule = mi.integral_steps(f, x)
        if type(rule).__name__ == "DontKnowRule":
            raise ValueError("no elemental")
        _int_walk(rule, out)
    except Exception:
        out.append(S(text="No hay un procedimiento elemental paso a paso para esta integral; "
                          "SymPy usa un algoritmo general (Risch / tablas). Se muestra el resultado."))
    F = sp.integrate(f, x)
    out.append(S("Primitiva", rf"F({L(x)})={L(F)}+C"))
    try:
        chk = sp.simplify(sp.diff(F, x) - f) == 0
        out.append(S("Comprobación: derivar F devuelve el integrando" if chk else "Comprobación", rf"F'({L(x)})={L(sp.simplify(sp.diff(F, x)))}"))
    except Exception:
        pass
    if lst and len(lst) == 3:
        a, b = lst[1], lst[2]
        Fb = sp.limit(F, x, b) if b in (sp.oo, -sp.oo) else F.subs(x, b)
        Fa = sp.limit(F, x, a) if a in (sp.oo, -sp.oo) else F.subs(x, a)
        out.append(S("Teorema fundamental del cálculo (regla de Barrow)",
                     rf"\int_{{{L(a)}}}^{{{L(b)}}}f\,d{L(x)}=F({L(b)})-F({L(a)})={L(Fb)}-\left({L(Fa)}\right)={L(sp.simplify(Fb - Fa))}"))
    return out


def st_limit(f, x, a, d="+-"):
    out = []
    dirs = f" {'' if d == '+-' else ('^{+}' if d == '+' else '^{-}')}"
    out.append(S("Límite a calcular", rf"\lim_{{{L(x)}\to {L(a)}{'' if d == '+-' else ('^{+}' if d == '+' else '^{-}')}}} {L(f)}"))
    try:
        v = f.subs(x, a)
    except Exception:
        v = sp.nan
    if v.is_finite and not v.has(sp.nan, sp.zoo):
        out.append(S("Sustitución directa (la función es continua en el punto)", rf"f({L(a)})={L(sp.simplify(v))}"))
    else:
        n, dn = sp.fraction(sp.together(f))
        try:
            n0, d0 = n.subs(x, a), dn.subs(x, a)
        except Exception:
            n0 = d0 = sp.nan
        zz = (n0 == 0 and d0 == 0)
        ii = (n0 in (sp.oo, -sp.oo, sp.zoo) and d0 in (sp.oo, -sp.oo, sp.zoo))
        if dn != 1 and (zz or ii):
            out.append(S("Sustitución directa: forma indeterminada", rf"\dfrac{{{L(n0)}}}{{{L(d0)}}}\quad(" + ("0/0" if zz else r"\infty/\infty") + ")"))
            for k in range(1, 5):
                n, dn = sp.diff(n, x), sp.diff(dn, x)
                q = sp.simplify(n / dn)
                out.append(S(f"Regla de L'Hôpital (aplicación {k}): se derivan numerador y denominador",
                             rf"\lim \dfrac{{{L(n)}}}{{{L(dn)}}}=\lim {L(q)}"))
                try:
                    n0, d0 = n.subs(x, a), dn.subs(x, a)
                    if not (n0 == 0 and d0 == 0) and not (n0 in (sp.oo, -sp.oo) and d0 in (sp.oo, -sp.oo)):
                        out.append(S("Ya no es indeterminado: sustituimos", rf"\dfrac{{{L(n0)}}}{{{L(d0)}}}={L(sp.simplify(n0 / d0))}"))
                        break
                except Exception:
                    break
        elif v.has(sp.zoo) or v in (sp.oo, -sp.oo):
            out.append(S("Sustitución directa: el valor crece sin cota", rf"f({L(a)})\to {L(v)}"))
        else:
            out.append(S("Sustitución directa: forma indeterminada u otro caso; usamos desarrollo en serie / simplificación"))
            try:
                s1 = sp.series(f, x, a, 4).removeO() if a not in (sp.oo, -sp.oo) else sp.simplify(f)
                out.append(S("Desarrollo / simplificación", L(s1)))
            except Exception:
                out.append(S("Simplificamos", L(sp.simplify(f))))
    res = sp.limit(f, x, a, d) if d != "+-" else sp.limit(f, x, a)
    out.append(S("Resultado", rf"\lim = {L(res)}"))
    return out


def st_partials(kind, F, vs):
    vs = _vl(vs)
    out = []
    if kind == "gradient":
        out.append(S("Gradiente: vector de derivadas parciales", rf"\nabla f=\left(" + ",".join(rf"\dfrac{{\partial f}}{{\partial {L(v)}}}" for v in vs) + r"\right)"))
        for v in vs:
            out.append(S(f"∂f/∂{sp.sstr(v)}  (las demás variables son constantes)", rf"\dfrac{{\partial}}{{\partial {L(v)}}}{_br(F)}={L(sp.diff(F, v))}"))
    elif kind == "hessian":
        out.append(S("Hessiana: matriz de derivadas segundas", r"H_{ij}=\dfrac{\partial^2 f}{\partial x_i\,\partial x_j}"))
        for i, vi in enumerate(vs):
            for j, vj in enumerate(vs):
                if j >= i:
                    out.append(S(f"∂²f/∂{sp.sstr(vi)}∂{sp.sstr(vj)}", rf"{L(sp.diff(F, vi, vj))}"))
        out.append(S("Matriz hessiana (simétrica si f es de clase C²)", L(sp.hessian(F, vs))))
    elif kind == "jacobian":
        Fl = list(F) if isinstance(F, MatrixBase) else [F]
        out.append(S("Jacobiana: J_ij = ∂F_i/∂x_j", r"J=\left(\dfrac{\partial F_i}{\partial x_j}\right)"))
        for i, Fi in enumerate(Fl, 1):
            out.append(S(f"Fila {i}", ",\\ ".join(rf"\dfrac{{\partial F_{{{i}}}}}{{\partial {L(v)}}}={L(sp.diff(Fi, v))}" for v in vs)))
        out.append(S("Matriz jacobiana", L(Matrix(Fl).jacobian(vs))))
    elif kind == "divergence":
        Fl = list(F)
        out.append(S("Divergencia: suma de ∂F_i/∂x_i", r"\nabla\cdot F=\sum_i\dfrac{\partial F_i}{\partial x_i}"))
        for Fi, v in zip(Fl, vs):
            out.append(S(f"∂F/∂{sp.sstr(v)}", rf"\dfrac{{\partial}}{{\partial {L(v)}}}{_br(Fi)}={L(sp.diff(Fi, v))}"))
        out.append(S("Suma", rf"\nabla\cdot F={L(sum(sp.diff(Fi, v) for Fi, v in zip(Fl, vs)))}"))
    elif kind == "curl":
        P, Q, R = list(F)
        x, y, z = vs
        out.append(S("Rotacional en 3D", r"\nabla\times F=\left(\partial_y R-\partial_z Q,\ \partial_z P-\partial_x R,\ \partial_x Q-\partial_y P\right)"))
        out.append(S("Componentes",
                     rf"\partial_yR-\partial_zQ={L(sp.diff(R, y))}-({L(sp.diff(Q, z))}),\quad "
                     rf"\partial_zP-\partial_xR={L(sp.diff(P, z))}-({L(sp.diff(R, x))}),\quad "
                     rf"\partial_xQ-\partial_yP={L(sp.diff(Q, x))}-({L(sp.diff(P, y))})"))
        out.append(S("Resultado", L(Matrix([sp.diff(R, y) - sp.diff(Q, z), sp.diff(P, z) - sp.diff(R, x), sp.diff(Q, x) - sp.diff(P, y)]))))
    return out


# =============================================================================
# EXPONENCIAL MATRICIAL, EDO LINEALES
# =============================================================================
def st_expm(A, t=None):
    out = [S("Idea: e^A = P·e^J·P⁻¹ donde A = P·J·P⁻¹ (J diagonal o de Jordan)")]
    if t is not None:
        out.append(S("Trabajamos con At", rf"At={L(A * t)}"))
    out += st_eig(A, vectors=True)
    P, J = A.jordan_form()
    P, J = _nice(P), _nice(J)
    out.append(S("Forma de Jordan", rf"P={L(P)},\qquad J={L(J)}"))
    tt = t if t is not None else 1
    if J.is_diagonal():
        EJ = sp.diag(*[sp.exp(J[i, i] * tt) for i in range(J.rows)])
        out.append(S("Para J diagonal: e^{Jt} tiene e^{λt} en la diagonal" if t is not None else "Para J diagonal: e^J tiene e^λ en la diagonal", L(EJ)))
    else:
        out.append(S(text="Cada bloque de Jordan λI+N se exponencia como e^{λt}(I + Nt + N²t²/2! + …) (N es nilpotente)."))
        out.append(S("Exponencial de J", L(_nice((J * tt).exp()))))
    out.append(S("Resultado: e^{At} = P·e^{Jt}·P⁻¹" if t is not None else "Resultado: e^A = P·e^J·P⁻¹", L(_nice((A * tt).exp()))))
    return out


def st_ode_system(A, x0=None):
    t = mk_symbol("t")
    out = [S("Sistema lineal X' = A·X", rf"X'={L(A)}X"), S("Solución general X(t) = e^{At}·C")]
    out += st_expm(A, t)
    if x0 is not None:
        out.append(S("Condición inicial: X(0) = X₀ fija las constantes C = X₀", rf"X(t)=e^{{At}}\,{L(_coerce(x0))}"))
    return out


# =============================================================================
# SIMBÓLICO
# =============================================================================
def st_expand(e):
    if isinstance(e, MatrixBase):
        return [S(text="Se aplica a cada entrada.")]
    out = [S("Expresión original", L(e))]
    st1 = sp.expand(e, power_base=False, power_exp=False, log=False, multinomial=False)
    if st1 != e:
        out.append(S("Propiedad distributiva (se multiplican los paréntesis)", L(st1)))
    full = sp.expand(e)
    if full != st1:
        out.append(S("Se desarrollan potencias de sumas (binomio / multinomio) y se agrupan términos", L(full)))
    out.append(S("Resultado", L(full)))
    return out


def st_factor(e):
    if isinstance(e, MatrixBase):
        return [S(text="Se aplica a cada entrada.")]
    out = [S("Expresión original", L(e))]
    ft = sp.factor_terms(e)
    if ft != e:
        out.append(S("Factor común", L(ft)))
    try:
        c, fl = sp.factor_list(e)
        out.append(S("Factorización en irreducibles",
                     r"\cdot".join(([L(c)] if c != 1 else []) + [rf"\left({L(b)}\right)" + (f"^{{{m}}}" if m > 1 else "") for b, m in fl])))
    except Exception:
        pass
    fs = sorted(e.free_symbols, key=str)
    if len(fs) == 1 and e.is_polynomial(fs[0]):
        rts = sp.roots(sp.Poly(e, fs[0]))
        if rts:
            out.append(S("Raíces (cada raíz r da un factor (x − r))", ",\\ ".join(rf"{L(fs[0])}={L(r)}\ (\times{m})" for r, m in rts.items())))
    out.append(S("Resultado", L(sp.factor(e))))
    return out


def st_simplify(e):
    if isinstance(e, MatrixBase):
        return [S(text="Se aplica a cada entrada.")]
    out = [S("Expresión original", L(e))]
    seen = e
    for nm, fn in (("Se reúne en una sola fracción y se cancelan factores comunes", lambda z: sp.cancel(sp.together(z))),
                   ("Se simplifican potencias y radicales", lambda z: sp.powsimp(sp.radsimp(z))),
                   ("Identidades trigonométricas", sp.trigsimp),
                   ("Propiedades de logaritmos / exponenciales", lambda z: sp.expand_log(z, force=True) if z.has(sp.log) else z),
                   ("Se factoriza", sp.factor)):
        try:
            nz = fn(seen)
        except Exception:
            continue
        if nz != seen and sp.count_ops(nz) <= sp.count_ops(seen) + 2:
            out.append(S(nm, L(nz)))
            seen = nz
    res = sp.simplify(e)
    out.append(S("Resultado", L(res)))
    return out


# =============================================================================
# MATRICES: operaciones restantes
# =============================================================================
def st_transpose(A):
    return [S("Las filas pasan a ser columnas: (Aᵀ)ᵢⱼ = Aⱼᵢ", rf"A={L(A)}\ \Rightarrow\ A^T={L(A.T)}")]


def st_cofactors(A, which="matrix", i=None, j=None):
    n = A.rows
    out = [S("Cofactor: C_ij = (−1)^{i+j}·det(M_ij), M_ij = A sin la fila i ni la columna j")]
    if which in ("cofactor", "minor") and i is not None:
        M = A.minor_submatrix(i - 1, j - 1)
        out.append(S(f"Se elimina la fila {i} y la columna {j}", L(M)))
        out.append(S("Menor M_ij", rf"M_{{{i}{j}}}=\det{L(M)}={L(_nice(M.det()))}" if M.rows > 0 else ""))
        if which == "cofactor":
            out.append(S("Signo", rf"C_{{{i}{j}}}=(-1)^{{{i}+{j}}}M_{{{i}{j}}}={L(A.cofactor(i - 1, j - 1))}"))
        return out
    if n <= 4:
        for a in range(n):
            for b in range(n):
                M = A.minor_submatrix(a, b)
                out.append(S(f"C_{a + 1}{b + 1}", rf"(-1)^{{{a + 1}+{b + 1}}}\det{L(M)}={L(_nice(A.cofactor(a, b)))}"))
    cm = A.cofactor_matrix()
    out.append(S("Matriz de cofactores", L(_nice(cm))))
    if which == "adjugate":
        out.append(S("La adjunta es la transpuesta de la matriz de cofactores", rf"\operatorname{{adj}}(A)=C^T={L(_nice(cm.T))}"))
        try:
            out.append(S("Relación con la inversa", rf"A^{{-1}}=\dfrac{{1}}{{\det A}}\operatorname{{adj}}A,\quad \det A={L(_nice(A.det()))}"))
        except Exception:
            pass
    return out


def st_pinv(A):
    out = [S("Pseudoinversa de Moore–Penrose")]
    r = A.rank()
    if r == A.cols:
        out += [S("A tiene columnas independientes: A⁺ = (AᵀA)⁻¹Aᵀ", rf"A^TA={L(_nice(A.T * A))}"),
                S("Inversa de AᵀA", rf"(A^TA)^{{-1}}={L(_nice((A.T * A).inv()))}")]
    elif r == A.rows:
        out += [S("A tiene filas independientes: A⁺ = Aᵀ(AAᵀ)⁻¹", rf"AA^T={L(_nice(A * A.T))}")]
    else:
        out.append(S(text="A no tiene rango completo: se usa la descomposición en valores singulares A = UΣVᵀ ⇒ A⁺ = VΣ⁺Uᵀ."))
    out.append(S("Resultado", rf"A^+={L(_nice(A.pinv()))}"))
    return out


def st_cholesky(A):
    Lm = A.cholesky()
    return [S("Buscamos L triangular inferior con A = L·Lᵀ", r"L_{jj}=\sqrt{A_{jj}-\sum_{k<j}L_{jk}^2},\quad L_{ij}=\dfrac{A_{ij}-\sum_{k<j}L_{ik}L_{jk}}{L_{jj}}"),
            S("Factor L", L(_nice(Lm))), S("Comprobación L·Lᵀ = A", rf"{L(_nice(Lm))}{L(_nice(Lm.T))}={L(_nice(Lm * Lm.T))}")]


def st_svd(A):
    out = [S("Los valores singulares son las raíces de los valores propios de AᵀA", rf"A^TA={L(_nice(A.T * A))}")]
    ev = (A.T * A).eigenvals()
    keys = _sorted_keys(ev.keys())
    out.append(S("Valores propios de AᵀA", ",\\ ".join(rf"\lambda={L(_nice(k))}" for k in keys)))
    out.append(S("σ = √λ", ",\\ ".join(rf"\sigma={L(_nice(sp.sqrt(k)))}" for k in keys)))
    return out


def st_nullity(A):
    r = A.rank()
    return [S("Teorema rango–nulidad: rango + nulidad = nº de columnas", rf"\operatorname{{rango}}={r},\quad n={A.cols}\ \Rightarrow\ \operatorname{{nulidad}}={A.cols - r}")]


def st_kron(A, B):
    return [S("Producto de Kronecker: cada entrada a_ij se reemplaza por el bloque a_ij·B", rf"A\otimes B=\begin{{pmatrix}}a_{{11}}B&\cdots\\ \vdots&\ddots\end{{pmatrix}}"),
            S("Resultado", L(_nice(sp.kronecker_product(A, B))))]


def st_hadamard(A, B):
    return [S("Producto entrada por entrada: (A∘B)ᵢⱼ = aᵢⱼ·bᵢⱼ", L(A) + r"\circ" + L(B)),
            S("Resultado", L(_nice(A.multiply_elementwise(B))))]


def st_outer(u, v):
    u, v = _col(u), _col(v)
    return [S("Producto exterior u·vᵀ: entrada (i,j) = uᵢ·vⱼ", rf"{L(u)}{L(v.T)}"), S("Resultado", L(_nice(u * v.T)))]


def st_triple(a, b, c):
    M = Matrix.hstack(_col(a), _col(b), _col(c)).T
    return [S("a·(b×c) = determinante de la matriz con filas a, b, c", L(M))] + st_det(M, "M")


def st_distance(u, v):
    return [S("Diferencia u − v", L(_nice(_col(u) - _col(v))))] + st_norm(_col(u) - _col(v))


def st_normalize(v):
    v = _col(v)
    n = _nice(sp.sqrt(sum(sp.Abs(x) ** 2 for x in v)))
    return [S("Norma", rf"\|v\|={L(n)}"), S("v/‖v‖", rf"\dfrac{{1}}{{{L(n)}}}{L(v)}={L(_nice(v / n))}")]


def st_commutator(A, B):
    return [S("AB", L(_nice(A * B))), S("BA", L(_nice(B * A))), S("[A,B] = AB − BA", L(_nice(A * B - B * A)))]


def st_jordan(A):
    P, J = A.jordan_form()
    return st_eig(A) + [S("Forma de Jordan: un bloque por cada cadena de vectores propios generalizados",
                          rf"P={L(_nice(P))},\qquad J={L(_nice(J))}")]


def st_is(kind, *a):
    A = a[0]
    if kind == "symmetric":
        return [S("A es simétrica si A = Aᵀ", rf"A^T={L(A.T)}"), S("Resultado", "A=A^T" if A == A.T else r"A\neq A^T")]
    if kind == "orthogonal":
        return [S("Q es ortogonal si QᵀQ = I", rf"Q^TQ={L(_nice(A.T * A))}")]
    if kind == "invertible":
        return st_det(A)
    if kind == "diagonalizable":
        return st_eig(A)
    if kind == "positive_definite":
        out = [S("Criterio de Sylvester: todos los menores principales deben ser positivos")]
        for k in range(1, A.rows + 1):
            out.append(S(f"Menor principal {k}×{k}", rf"\det={L(_nice(A[:k, :k].det()))}"))
        return out
    return []


def st_independent(*vs):
    M = Matrix.hstack(*[_col(v) for v in vs]) if len(vs) > 1 or not isinstance(vs[0], MatrixBase) else vs[0]
    return [S("Los vectores son columnas de M; son independientes si rango(M) = nº de vectores", L(M))] + st_rank(M)


def st_orthogonal_vectors(u, v):
    return st_dot(u, v) + [S(text="Son ortogonales si el producto punto es 0.")]


def st_ortho_basis(kind, *vs):
    M = Matrix.hstack(*[_col(v) for v in vs]) if len(vs) > 1 else (vs[0] if isinstance(vs[0], MatrixBase) else Matrix([vs[0]]))
    if kind == "ortho":
        return [S("Complemento ortogonal = núcleo de Mᵀ (vectores como filas)", L(M.T))] + st_null(M.T)
    return [S("Base del subespacio: columnas pivote de M", L(M))] + st_col(M)


def explain(name, args, kw):
    a = [_coerce(x) for x in args]
    if a and _big(a[0]):
        return [S(text=f"Los pasos se muestran para matrices de hasta {MAX_N}×{MAX_N}.")]
    f = {
        "det": lambda: st_det(a[0]), "trace": lambda: st_trace(a[0]), "inv": lambda: st_inv(a[0]),
        "rref": lambda: st_rref(a[0]), "rank": lambda: st_rank(a[0]), "nullspace": lambda: st_null(a[0]),
        "colspace": lambda: st_col(a[0]), "charpoly": lambda: st_charpoly(a[0]),
        "eigenvals": lambda: st_eig(a[0], False), "eigenvects": lambda: st_eig(a[0]),
        "diagonalize": lambda: st_diag(a[0]), "lu": lambda: st_lu(a[0]),
        "dot": lambda: st_dot(*a[:2]), "cross": lambda: st_cross(*a[:2]), "norm": lambda: st_norm(a[0]),
        "angle": lambda: st_angle(*a[:2]), "proj": lambda: st_proj(*a[:2]),
        "mul": lambda: st_matmul(a[0], a[1]),
        "gram_schmidt": lambda: _gs(a), "qr": lambda: _qr(a[0]),
        "solve": lambda: (st_solve_linear(a[0], a[1]) if isinstance(a[0], MatrixBase) and len(a) > 1
                          else st_solve_scalar(*a)),
        "dsolve": lambda: st_dsolve(*a, **kw),
        "diff": lambda: st_diff(*a), "integrate": lambda: st_integrate(*a),
        "limit": lambda: st_limit(*(a[:3] + ([a[3]] if len(a) > 3 else []))),
        "gradient": lambda: st_partials("gradient", a[0], a[1]), "hessian": lambda: st_partials("hessian", a[0], a[1]),
        "jacobian": lambda: st_partials("jacobian", a[0], a[1]), "divergence": lambda: st_partials("divergence", a[0], a[1]),
        "curl": lambda: st_partials("curl", a[0], a[1]),
        "expm": lambda: st_expm(a[0]), "ode_system": lambda: st_ode_system(*a),
        "expand": lambda: st_expand(a[0]), "factor": lambda: st_factor(a[0]), "simplify": lambda: st_simplify(a[0]),
        "transpose": lambda: st_transpose(a[0]), "adjugate": lambda: st_cofactors(a[0], "adjugate"),
        "cofactor_matrix": lambda: st_cofactors(a[0], "matrix"),
        "minor": lambda: st_cofactors(a[0], "minor", int(a[1]), int(a[2])),
        "cofactor": lambda: st_cofactors(a[0], "cofactor", int(a[1]), int(a[2])),
        "pinv": lambda: st_pinv(a[0]), "cholesky": lambda: st_cholesky(a[0]),
        "svd": lambda: st_svd(a[0]), "singular_values": lambda: st_svd(a[0]), "nullity": lambda: st_nullity(a[0]),
        "rowspace": lambda: st_rref(a[0]), "left_nullspace": lambda: st_null(a[0].T), "echelon": lambda: st_rref(a[0]),
        "kron": lambda: st_kron(a[0], a[1]), "hadamard": lambda: st_hadamard(a[0], a[1]),
        "outer": lambda: st_outer(a[0], a[1]), "triple": lambda: st_triple(*a[:3]),
        "distance": lambda: st_distance(a[0], a[1]), "normalize": lambda: st_normalize(a[0]),
        "commutator": lambda: st_commutator(a[0], a[1]), "jordan": lambda: st_jordan(a[0]),
        "is_symmetric": lambda: st_is("symmetric", a[0]), "is_orthogonal": lambda: st_is("orthogonal", a[0]),
        "is_invertible": lambda: st_is("invertible", a[0]), "is_diagonalizable": lambda: st_is("diagonalizable", a[0]),
        "is_positive_definite": lambda: st_is("positive_definite", a[0]),
        "is_independent": lambda: st_independent(*a), "are_orthogonal": lambda: st_orthogonal_vectors(a[0], a[1]),
        "ortho_complement": lambda: st_ortho_basis("ortho", *a), "basis": lambda: st_ortho_basis("basis", *a),
    }[name]
    return f()


def _gs(a):
    ortho = bool(a and isinstance(a[-1], bool) and a[-1])
    if a and isinstance(a[-1], bool):
        a = a[:-1]
    if len(a) == 1 and isinstance(a[0], list):
        vs = [_col(x) for x in a[0]]
    elif len(a) == 1 and isinstance(a[0], MatrixBase) and a[0].cols > 1:
        vs = [a[0][:, j] for j in range(a[0].cols)]
    else:
        vs = [_col(x) for x in a]
    return st_gs(vs, ortho)


def _qr(A):
    out = _gs([A, True])
    out.append(S("Con Q (columnas q_k) obtenemos R = Qᵀ·A", r"R=Q^{T}A"))
    return out
