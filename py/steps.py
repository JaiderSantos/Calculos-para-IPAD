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
