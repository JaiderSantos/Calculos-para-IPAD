"""Motor de álgebra lineal simbólica y numérica (SymPy).

Se ejecuta en un proceso aparte (worker_main) para que la interfaz nunca se
congele y un cálculo pesado se pueda cancelar.
"""
from __future__ import annotations

import functools
import pickle
import random
import re
import unicodedata
import time

import sympy as sp
from sympy import Matrix, MatrixBase, Symbol
from sympy.parsing.sympy_parser import (
    convert_xor, implicit_multiplication, parse_expr, standard_transformations,
)

from catalog import ALIASES, CATALOG, SYNTAX_HELP

TRANSFORMS = standard_transformations + (convert_xor, implicit_multiplication)

# ----------------------------------------------------------------------------
# Símbolos
# ----------------------------------------------------------------------------
REAL_DEFAULT = True
ASSUMED: dict[str, Symbol] = {}


def mk_symbol(name: str) -> Symbol:
    if name in ASSUMED:
        return ASSUMED[name]
    return Symbol(name, real=True) if REAL_DEFAULT else Symbol(name)


_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def _sub(i: int) -> str:
    return str(i).translate(_SUB)


def _inline(x) -> str:
    s = sp.pretty(x, use_unicode=True, wrap_line=False)
    return s if "\n" not in s else sp.sstr(x)


# ----------------------------------------------------------------------------
# Listas literales [..] y resultados con varias partes
# ----------------------------------------------------------------------------
class RowList(list):
    """Resultado de un literal [a, b, c]. Se comporta como vector columna en
    aritmética, y como lista cuando una función lo necesita."""

    def _m(self):
        return _coerce(self)

    def __mul__(self, o): return self._m() * o
    def __rmul__(self, o): return o * self._m()
    def __matmul__(self, o): return self._m() * o
    def __rmatmul__(self, o): return o * self._m()
    def __add__(self, o): return self._m() + o
    def __radd__(self, o): return o + self._m()
    def __sub__(self, o): return self._m() - o
    def __rsub__(self, o): return o - self._m()
    def __truediv__(self, o): return self._m() / o
    def __neg__(self): return -self._m()
    def __pow__(self, o): return self._m() ** o


def _L(*items):
    if items and all(isinstance(i, RowList) for i in items):
        return Matrix([list(i) for i in items])
    return RowList(items)


def _coerce(x):
    if isinstance(x, RowList):
        items = list(x)
        if items and all(isinstance(i, MatrixBase) for i in items):
            return items
        return Matrix(items)
    if isinstance(x, tuple) and x and not any(isinstance(i, (list, tuple)) for i in x):
        return Matrix(list(x))
    return x


class Out:
    """Resultado con varias partes etiquetadas: (etiqueta, objeto|None)."""

    def __init__(self, *items, value=None):
        self.items = list(items)
        self.value = value

    def values(self):
        return [o for _, o in self.items if o is not None and not isinstance(o, bool)]


def _wrap(f):
    @functools.wraps(f)
    def g(*a, **k):
        return f(*[_coerce(x) for x in a], **k)
    return g


# ----------------------------------------------------------------------------
# Utilidades matemáticas
# ----------------------------------------------------------------------------
def _nice(x):
    try:
        if isinstance(x, MatrixBase):
            return x.applyfunc(_nice)
        if isinstance(x, sp.Basic):
            if sp.count_ops(x) > 400:
                return x
            return sp.simplify(x)
    except Exception:
        pass
    return x


def _mat(x, what="matriz") -> MatrixBase:
    if isinstance(x, MatrixBase):
        return x
    if isinstance(x, sp.Basic):
        return Matrix([[x]])
    raise TypeError(f"Se esperaba una {what}.")


def _sq(A) -> MatrixBase:
    A = _mat(A)
    if A.rows != A.cols:
        raise sp.matrices.exceptions.NonSquareMatrixError(
            f"La matriz debe ser cuadrada (es {A.rows}×{A.cols}).")
    return A


def _col(v):
    v = _mat(v, "vector")
    if v.rows == 1 and v.cols > 1:
        return v.T
    return v


def _vecs(args):
    if len(args) == 1:
        a = args[0]
        if isinstance(a, (list, tuple)):
            return [_col(x) for x in a]
        if isinstance(a, MatrixBase) and a.cols > 1:
            return [a[:, j] for j in range(a.cols)]
    return [_col(x) for x in args]


def _varlist(vars_, f=None):
    if vars_ is None:
        fs = f.free_symbols if f is not None else set()
        if isinstance(f, MatrixBase):
            fs = set().union(*[e.free_symbols for e in f])
        return sorted(fs, key=lambda s: s.name)
    if isinstance(vars_, MatrixBase):
        return list(vars_)
    if isinstance(vars_, (list, tuple)):
        return list(vars_)
    return [vars_]


def _basis_out(title, vecs, empty):
    if not vecs:
        return Out((empty, None))
    items = [(f"{title} (dimensión {len(vecs)})", None)]
    for i, v in enumerate(vecs, 1):
        items.append((f"  b{_sub(i)}", _nice(v)))
    return Out(*items, value=Matrix.hstack(*[v if v.cols == 1 else v.T for v in vecs]))


# ----------------------------------------------------------------------------
# Funciones de álgebra lineal
# ----------------------------------------------------------------------------
def f_sym(a, m, n=None):
    name = a.name if hasattr(a, "name") else str(a)
    m = int(m)
    n = m if n is None else int(n)
    big = m > 9 or n > 9
    return Matrix(m, n, lambda i, j: mk_symbol(
        f"{name}_{i + 1}_{j + 1}" if big else f"{name}{i + 1}{j + 1}"))


def f_random_matrix(m, n=None, lo=0, hi=9):
    n = m if n is None else n
    return Matrix(int(m), int(n), lambda i, j: random.randint(int(lo), int(hi)))


def f_transpose(A):
    return A.T if isinstance(A, MatrixBase) else A


def f_dagger(A): return _mat(A).H
def f_trace(A): return _nice(_sq(A).trace())
def f_det(A): return _nice(_sq(A).det())


def f_inv(A):
    A = _sq(A)
    try:
        return _nice(A.inv())
    except sp.matrices.exceptions.NonInvertibleMatrixError:
        raise ValueError("La matriz no es invertible (su determinante es 0).")


def f_pinv(A): return _nice(_mat(A).pinv())
def f_adjugate(A): return _nice(_sq(A).adjugate())
def f_cofactor_matrix(A): return _nice(_sq(A).cofactor_matrix())
def f_minor(A, i, j): return _nice(_sq(A).minor(int(i) - 1, int(j) - 1))
def f_cofactor(A, i, j): return _nice(_sq(A).cofactor(int(i) - 1, int(j) - 1))
def f_kron(A, B): return sp.kronecker_product(_mat(A), _mat(B))
def f_hadamard(A, B): return _mat(A).multiply_elementwise(_mat(B))
def f_commutator(A, B): return _nice(A * B - B * A)
def f_hstack(*M): return Matrix.hstack(*[_mat(m) for m in M])
def f_vstack(*M): return Matrix.vstack(*[_mat(m) for m in M])


def f_exp(x):
    if isinstance(x, MatrixBase):
        return _nice(_sq(x).exp())
    return sp.exp(x)


def f_norm(x, p=None):
    x = _mat(x)
    if isinstance(p, str):
        p = {"inf": sp.oo, "oo": sp.oo, "fro": "fro"}.get(p, p)
    if x.rows == 1 or x.cols == 1:
        return _nice(x.norm(2 if p is None else p))
    return _nice(x.norm() if p is None else x.norm(p))


def f_rref(A):
    R, piv = _mat(A).rref()
    return Out(("Forma escalonada reducida", _nice(R)),
               ("Columnas pivote (desde 1)", sp.Tuple(*[p + 1 for p in piv])), value=R)


def f_echelon(A): return _nice(_mat(A).echelon_form())


def f_solve(*args, **kw):
    if args and isinstance(args[0], MatrixBase):
        A = args[0]
        b = _coerce(args[1]) if len(args) > 1 else None
        if isinstance(b, MatrixBase):
            try:
                sol, params = A.gauss_jordan_solve(b)
            except ValueError as e:
                if "no solution" in str(e):
                    raise ValueError("El sistema es incompatible: no tiene solución.")
                raise
            sol = _nice(sol)
            if params.rows == 0:
                return Out(("Solución única  x", sol), value=sol)
            return Out(("Infinitas soluciones. Solución general  x", sol),
                       ("Parámetros libres", sp.Tuple(*list(params))), value=sol)
    conv = [list(a) if isinstance(a, RowList) else a for a in args]
    return sp.solve(*conv, **kw)


def f_lu(A):
    A = _sq(A)
    L, U, perm = A.LUdecomposition()
    P = sp.eye(A.rows)
    for i, j in perm:
        P.row_swap(i, j)
    ok = (P * A - L * U).applyfunc(sp.simplify).is_zero_matrix
    return Out(("P (permutación)", P), ("L (triangular inferior)", _nice(L)),
               ("U (triangular superior)", _nice(U)),
               ("Comprobación  P·A = L·U", bool(ok)))


def f_qr(A):
    Q, R = _mat(A).QRdecomposition()
    return Out(("Q (columnas ortonormales)", _nice(Q)), ("R (triangular superior)", _nice(R)))


def f_cholesky(A):
    try:
        L = _sq(A).cholesky()
    except ValueError as e:
        raise ValueError("Cholesky requiere una matriz simétrica definida positiva. " + str(e))
    return Out(("L  (A = L·Lᵀ)", _nice(L)), value=L)


def f_rank(A): return sp.Integer(_mat(A).rank())
def f_nullity(A): A = _mat(A); return sp.Integer(A.cols - A.rank())


def f_nullspace(A):
    return _basis_out("Base del núcleo", _mat(A).nullspace(), "Núcleo = {0} (dimensión 0)")


def f_colspace(A):
    return _basis_out("Base del espacio columna", _mat(A).columnspace(), "Espacio columna = {0}")


def f_rowspace(A):
    return _basis_out("Base del espacio fila", _mat(A).rowspace(), "Espacio fila = {0}")


def f_left_nullspace(A):
    return _basis_out("Base del núcleo izquierdo", _mat(A).T.nullspace(), "Núcleo izquierdo = {0}")


def f_ortho_complement(*args):
    vs = _vecs(args)
    M = Matrix.vstack(*[v.T for v in vs])
    return _basis_out("Base del complemento ortogonal", M.nullspace(), "Complemento ortogonal = {0}")


def f_basis(*args):
    vs = _vecs(args)
    return _basis_out("Base del subespacio", Matrix.hstack(*vs).columnspace(), "Subespacio = {0}")


def f_is_independent(*args):
    vs = _vecs(args)
    return Matrix.hstack(*vs).rank() == len(vs)


def f_charpoly(A):
    A = _sq(A)
    lam = mk_symbol("λ")
    p = A.charpoly(lam).as_expr()
    return Out(("p(λ) = det(A − λI)", p), ("Factorizado", sp.factor(p)), value=p)


def _sorted_keys(keys):
    try:
        return sorted(keys, key=lambda k: (float(sp.re(sp.N(k))), float(sp.im(sp.N(k)))))
    except Exception:
        return list(keys)


def f_eigenvals(A):
    d = _sq(A).eigenvals()
    keys = _sorted_keys(d.keys())
    items = [(f"λ{_sub(i)} = {_inline(_nice(k))}    (multiplicidad algebraica {d[k]})", None)
             for i, k in enumerate(keys, 1)]
    return Out(*items, value=Matrix([_nice(k) for k in keys]))


def f_eigenvects(A, unit=False):
    data = _sq(A).eigenvects()
    order = {k: i for i, k in enumerate(_sorted_keys([t[0] for t in data]))}
    data.sort(key=lambda t: order.get(t[0], 0))
    items, result = [], []
    for i, (val, mult, vecs) in enumerate(data, 1):
        items.append((f"λ{_sub(i)} = {_inline(_nice(val))}    (mult. algebraica {mult}, geométrica {len(vecs)})", None))
        for j, v in enumerate(vecs, 1):
            v = _nice(v.normalized() if unit else v)
            items.append((f"   v{_sub(i)}{_sub(j)}", v))
            result.append(v)
    return Out(*items, value=result)


def f_diagonalize(A):
    A = _sq(A)
    try:
        P, D = A.diagonalize()
    except Exception as e:
        if "diagonalizable" in str(e):
            raise ValueError("La matriz NO es diagonalizable (no existe una base de vectores propios). "
                             "Prueba con jordan(A).")
        raise
    P, D = _nice(P), _nice(D)
    try:
        ok = bool((P * D * P.inv() - A).applyfunc(sp.simplify).is_zero_matrix)
    except Exception:
        ok = None
    items = [("P (columnas = vectores propios)", P), ("D (valores propios)", D)]
    if ok is not None:
        items.append(("Comprobación  P·D·P⁻¹ = A", ok))
    return Out(*items)


def f_jordan(A):
    P, J = _sq(A).jordan_form()
    return Out(("P", _nice(P)), ("J (forma de Jordan)", _nice(J)))


def f_singular_values(A):
    sv = _mat(A).singular_values()
    return Out(*[(f"σ{_sub(i)}", _nice(s)) for i, s in enumerate(sv, 1)], value=Matrix(sv))


def f_svd(A):
    import numpy as np
    A = _mat(A)
    try:
        M = np.array(A.evalf().tolist(), dtype=float)
    except (TypeError, ValueError):
        try:
            M = np.array(A.evalf().tolist(), dtype=complex)
        except (TypeError, ValueError):
            raise ValueError("svd es numérica: la matriz contiene símbolos. "
                             "Usa singular_values(A) para valores singulares simbólicos.")
    U, S, Vt = np.linalg.svd(M)

    def cv(a):
        a = np.where(np.abs(a) < 1e-12, 0.0, a)
        return Matrix(a.tolist())
    return Out(("U", cv(U)), ("Σ (valores singulares)", cv(np.diag(S))), ("Vᵀ", cv(Vt)))


def f_is_diagonalizable(A): return bool(_sq(A).is_diagonalizable())


def f_is_symmetric(A):
    r = _sq(A).is_symmetric(simplify=True)
    return r if r is not None else Out(("Depende de los valores de los símbolos", None))


def f_is_orthogonal(A):
    A = _sq(A)
    return bool((A.T * A - sp.eye(A.rows)).applyfunc(sp.simplify).is_zero_matrix)


def f_is_positive_definite(A):
    r = _sq(A).is_positive_definite
    return r if r is not None else Out(("Indeterminado: depende de los símbolos", None))


def f_is_invertible(A):
    d = _nice(_sq(A).det())
    if d.is_zero is None:
        return Out(("Depende de los símbolos. det(A) =", d))
    return not d.is_zero


# ---- vectores ----
def f_dot(u, v): return _nice(_col(u).dot(_col(v)))
def f_inner(u, v): return _nice(_col(u).H * _col(v))[0, 0]
def f_cross(u, v): return _nice(_col(u).cross(_col(v)))
def f_outer(u, v): return _col(u) * _col(v).T
def f_triple(a, b, c): return _nice(_col(a).dot(_col(b).cross(_col(c))))


def f_normalize(v):
    v = _col(v)
    if _nice(v.norm()) == 0:
        raise ValueError("No se puede normalizar el vector nulo.")
    return _nice(v.normalized())


def f_proj(u, v):
    u = _col(u)
    if isinstance(v, MatrixBase) and v.cols > 1 and v.rows > 1:
        return _nice(v * (v.H * v).inv() * v.H * u)
    v = _col(v)
    d = v.dot(v)
    if _nice(d) == 0:
        raise ValueError("No se puede proyectar sobre el vector nulo.")
    return _nice(u.dot(v) / d * v)


def f_angle(u, v):
    u, v = _col(u), _col(v)
    c = _nice(u.dot(v) / (u.norm() * v.norm()))
    th = _nice(sp.acos(c))
    return Out(("θ (radianes)", th), ("θ (grados)", _nice(th * 180 / sp.pi)), value=th)


def f_distance(u, v): return _nice((_col(u) - _col(v)).norm())


def f_gram_schmidt(*args):
    ortho = False
    if args and isinstance(args[-1], bool):
        ortho, args = args[-1], args[:-1]
    vs = _vecs(args)
    res = [_nice(w) for w in sp.GramSchmidt(vs, ortho)]
    label = "q" if ortho else "u"
    return Out(*[(f"{label}{_sub(i)}", w) for i, w in enumerate(res, 1)], value=res)


def f_are_orthogonal(u, v): return _nice(_col(u).dot(_col(v))) == 0


# ---- cálculo vectorial ----
def f_gradient(f, vars_=None):
    vs = _varlist(vars_, f)
    return Matrix([sp.diff(f, v) for v in vs])


def f_divergence(F, vars_=None):
    F = _col(F)
    vs = _varlist(vars_, F)
    return _nice(sum(sp.diff(F[i], vs[i]) for i in range(len(vs))))


def f_curl(F, vars_=None):
    F = _col(F)
    vs = _varlist(vars_, F)
    if len(F) != 3 or len(vs) != 3:
        raise ValueError("El rotacional requiere un campo de 3 componentes y 3 variables.")
    x, y, z = vs
    return _nice(Matrix([sp.diff(F[2], y) - sp.diff(F[1], z),
                         sp.diff(F[0], z) - sp.diff(F[2], x),
                         sp.diff(F[1], x) - sp.diff(F[0], y)]))


def f_jacobian(F, vars_=None):
    F = _col(F)
    return F.jacobian(_varlist(vars_, F))


def f_hessian(f, vars_=None):
    return sp.hessian(f, _varlist(vars_, f))



# ---- ecuaciones diferenciales ----
def f_dsolve(eq, func=None, **kw):
    """dsolve(ecuación, y(x), ics={y(0): 1})  ó  dsolve([ec1, ec2], [x(t), y(t)])"""
    if isinstance(eq, RowList):
        eq = list(eq)
    if isinstance(func, RowList):
        func = list(func)
    if "ics" in kw and isinstance(kw["ics"], dict):
        kw["ics"] = dict(kw["ics"])
    sol = sp.dsolve(eq, func, **kw)
    if isinstance(sol, (list, tuple)):
        return Out(*[(f"Solución {i}" if len(sol) > 1 else "Solución", s_) for i, s_ in enumerate(sol, 1)],
                   value=list(sol))
    return Out(("Solución", sol), value=sol)


def f_ode_system(A, x0=None):
    """Resuelve X' = A·X con la exponencial matricial: X(t) = e^{At}·C  (o con X(0) = x0)."""
    A = _sq(A)
    t = mk_symbol("t")
    E = _nice(sp.exp(A * t) if False else (A * t).exp())
    n = A.rows
    if x0 is None:
        C = Matrix([mk_symbol(f"C{i}") for i in range(1, n + 1)])
        what = "Solución general  X(t) = e^{At}·C"
    else:
        C = _coerce(x0)
        if not isinstance(C, MatrixBase) or C.rows != n:
            raise ValueError(f"La condición inicial debe tener {n} componentes.")
        what = "Solución con X(0) dado  X(t) = e^{At}·X(0)"
    X = _nice(E * C)
    return Out(("Matriz e^{At}", E), (what, X), value=X)


# ---- simbólico ----
def _elementwise(fn):
    @functools.wraps(fn)
    def g(x, *a, **k):
        x = _coerce(x)
        if isinstance(x, MatrixBase):
            return x.applyfunc(lambda e: fn(e, *a, **k))
        return fn(x, *a, **k)
    return g


def f_subs(x, *a):
    x = _coerce(x)
    a = [list(i) if isinstance(i, RowList) else i for i in a]
    return x.subs(*a)


def f_N(x, digits=15):
    x = _coerce(x)
    if isinstance(x, list):
        return [e.evalf(int(digits)) for e in x]
    return x.evalf(int(digits))


def _declare(kind):
    def f(*syms):
        names = []
        for s in syms:
            if not isinstance(s, Symbol):
                raise TypeError("Solo se pueden declarar símbolos.")
            ASSUMED[s.name] = Symbol(s.name, **kind)
            names.append(s.name)
        what = ", ".join(kind.keys())
        return Out((f"Declarados ({what}): " + ", ".join(names) +
                    "   — vuelve a crear las variables que los usen.", None))
    return f


CALLS: list = []
STEP_NAMES = {"det", "trace", "inv", "rref", "rank", "nullspace", "colspace", "charpoly", "eigenvals",
              "eigenvects", "diagonalize", "lu", "dot", "cross", "norm", "angle", "proj",
              "gram_schmidt", "qr", "solve", "dsolve",
              "diff", "integrate", "limit", "gradient", "hessian", "jacobian", "divergence", "curl",
              "expm", "ode_system", "expand", "factor", "simplify", "transpose", "adjugate",
              "cofactor_matrix", "minor", "cofactor", "pinv", "cholesky", "svd", "singular_values",
              "nullity", "rowspace", "left_nullspace", "echelon", "kron", "hadamard", "outer", "triple",
              "distance", "normalize", "commutator", "jordan", "is_symmetric", "is_orthogonal",
              "is_invertible", "is_diagonalizable", "is_positive_definite", "is_independent",
              "are_orthogonal", "ortho_complement", "basis"}


def _recorder(name, f):
    @functools.wraps(f)
    def g(*a, **k):
        r = f(*a, **k)
        CALLS.append((name, a, k))
        return r
    return g


# ----------------------------------------------------------------------------
# Espacio de nombres
# ----------------------------------------------------------------------------
def _plot_fn(name):
    def g(*a, **k):
        import plots                      # importación perezosa (NumPy ya está cargado)
        return getattr(plots, name)(*[_coerce(x) for x in a], **k)
    g.__name__ = name
    return g


PLOT_NAMES = ("plot", "plot_param", "plot3d", "contour", "implicit", "field", "stream",
              "plot_vectors", "linear_map")


def build_namespace() -> dict:
    ns: dict = {"__builtins__": {}, "_L": _L}
    for n in ("Integer Float Rational Symbol Function Lambda Eq Abs Piecewise pi E I oo "
              "sqrt sin cos tan asin acos atan atan2 sinh cosh tanh log ln conjugate re im "
              "sign floor ceiling factorial binomial gcd lcm zoo nan Max Min cbrt root summation product").split():
        ns[n] = getattr(sp, n)
    ns["abs"] = sp.Abs
    ns["Matrix"] = _wrap(Matrix)
    ns["eye"], ns["zeros"], ns["ones"], ns["diag"] = sp.eye, sp.zeros, sp.ones, _wrap(sp.diag)
    funcs = {
        "sym": f_sym, "random_matrix": f_random_matrix, "hstack": f_hstack, "vstack": f_vstack,
        "transpose": f_transpose, "dagger": f_dagger, "trace": f_trace, "det": f_det, "inv": f_inv,
        "pinv": f_pinv, "adjugate": f_adjugate, "cofactor_matrix": f_cofactor_matrix,
        "minor": f_minor, "cofactor": f_cofactor, "kron": f_kron, "hadamard": f_hadamard,
        "commutator": f_commutator, "expm": f_exp, "exp": f_exp, "norm": f_norm,
        "rref": f_rref, "echelon": f_echelon, "lu": f_lu, "qr": f_qr, "cholesky": f_cholesky,
        "rank": f_rank, "nullity": f_nullity,
        "nullspace": f_nullspace, "colspace": f_colspace, "rowspace": f_rowspace,
        "left_nullspace": f_left_nullspace, "ortho_complement": f_ortho_complement,
        "basis": f_basis, "is_independent": f_is_independent,
        "charpoly": f_charpoly, "eigenvals": f_eigenvals, "eigenvects": f_eigenvects,
        "diagonalize": f_diagonalize, "jordan": f_jordan, "singular_values": f_singular_values,
        "svd": f_svd, "is_diagonalizable": f_is_diagonalizable, "is_symmetric": f_is_symmetric,
        "is_orthogonal": f_is_orthogonal, "is_positive_definite": f_is_positive_definite,
        "is_invertible": f_is_invertible,
        "dot": f_dot, "inner": f_inner, "cross": f_cross, "outer": f_outer, "triple": f_triple,
        "normalize": f_normalize, "proj": f_proj, "angle": f_angle, "distance": f_distance,
        "gram_schmidt": f_gram_schmidt, "are_orthogonal": f_are_orthogonal,
        "gradient": f_gradient, "divergence": f_divergence, "curl": f_curl,
        "jacobian": f_jacobian, "hessian": f_hessian, "subs": f_subs, "N": f_N,
        "real": _declare({"real": True}), "positive": _declare({"positive": True}),
        "complex_symbols": _declare({}),
    }
    for k, f in funcs.items():
        ns[k] = _wrap(f)
    for n in PLOT_NAMES:
        ns[n] = _plot_fn(n)
    ns["solve"] = f_solve          # gestiona sus propios argumentos
    ns["dsolve"] = f_dsolve
    ns["ode_system"] = _wrap(f_ode_system)
    for k, f in {"simplify": sp.simplify, "expand": sp.expand, "factor": sp.factor,
                 "diff": sp.diff, "integrate": sp.integrate, "limit": sp.limit}.items():
        ns[k] = _elementwise(f)
    for n in STEP_NAMES:
        ns[n] = _recorder(n, ns[n])
    for es, en in ALIASES.items():
        ns[es] = ns[en]
    return ns


NAMESPACE = build_namespace()
RESERVED = set(NAMESPACE) | {"ans", "help", "clear", "cls"}

# ----------------------------------------------------------------------------
# Preprocesado
# ----------------------------------------------------------------------------
_NAME = r"[^\W\d]\w*"
_UNI = {"−": "-", "×": "*", "·": "*", "÷": "/", "π": "pi", "∞": "oo", "²": "**2", "³": "**3",
        "ᵀ": ".T", "†": ".H"}


def _bracketize(s: str) -> str:
    out, stack, prev = [], [], ""
    for ch in s:
        if ch == "[":
            if prev and (prev.isalnum() or prev in "_)]"):
                stack.append("idx")
                out.append("[")
            else:
                stack.append("lit")
                out.append("_L(")
        elif ch == "]":
            kind = stack.pop() if stack else "idx"
            out.append(")" if kind == "lit" else "]")
        else:
            out.append(ch)
        if not ch.isspace():
            prev = ch
    return "".join(out)


_DOT_RE = re.compile(rf"(?<![\w.])({_NAME})(?:(\.{{1,4}})(?![\w.(])|([\u0307\u0308]))?")
_STR_RE = re.compile(r"(\"[^\"]*\"|'[^']*')")


def _dot_notation(s: str) -> str:
    """Notación de punto para la derivada temporal:  x.  ->  diff(x(t),t),   x..  ->  diff(x(t),t,2)
    (también ẋ, ẍ).  En la misma sentencia, `x` a secas pasa a ser x(t).  No afecta a decimales (2.5),
    métodos (A.T, x.subs) ni a textos entre comillas."""
    if any(ord(c) > 0x1E00 and unicodedata.normalize("NFD", c)[1:] in ("\u0307", "\u0308") for c in s):
        s = "".join(unicodedata.normalize("NFD", c) if unicodedata.normalize("NFD", c)[1:] in ("\u0307", "\u0308") else c
                    for c in s)
    if "." not in s and "\u0307" not in s and "\u0308" not in s:
        return s
    parts = _STR_RE.split(s)
    names = set()
    for i in range(0, len(parts), 2):
        for m in _DOT_RE.finditer(parts[i]):
            if m.group(2) or m.group(3):
                names.add(m.group(1))
    names.discard("t")
    if not names:
        return s

    def rep(m):
        name = m.group(1)
        if name not in names:
            return m.group(0)
        if m.group(2) or m.group(3):
            k = len(m.group(2)) if m.group(2) else (1 if m.group(3) == "\u0307" else 2)
            return f"diff({name}(t),t{',' + str(k) if k > 1 else ''})"
        return m.group(0) if re.match(r"\s*\(", m.string[m.end():]) else f"{name}(t)"
    for i in range(0, len(parts), 2):
        parts[i] = _DOT_RE.sub(rep, parts[i])
    return "".join(parts)


def split_statements(text: str):
    """Divide por ';' y saltos de línea fuera de paréntesis. ';' silencia la salida."""
    res, buf, depth = [], [], 0
    for ch in text:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if depth <= 0 and ch == ";":
            if "".join(buf).strip():
                res.append(("".join(buf).strip(), True))
            buf = []
        elif depth <= 0 and ch == "\n":
            if "".join(buf).strip():
                res.append(("".join(buf).strip(), False))
            buf = []
        else:
            buf.append(ch)
    if "".join(buf).strip():
        res.append(("".join(buf).strip(), False))
    return res


def _friendly(e: Exception) -> str:
    n, msg = type(e).__name__, str(e)
    if n == "ShapeError":
        return "Dimensiones incompatibles: " + msg
    if n == "NonInvertibleMatrixError":
        return "La matriz no es invertible (su determinante es 0)."
    if n == "NonSquareMatrixError":
        return msg if "cuadrada" in msg else "Esta operación requiere una matriz cuadrada."
    if n in ("SyntaxError", "TokenError"):
        return "Sintaxis inválida. Revisa paréntesis, corchetes y operadores."
    if n == "ZeroDivisionError":
        return "División por cero."
    if n == "NotImplementedError":
        return "SymPy no pudo resolverlo de forma simbólica: " + msg
    if n == "ValueError":
        return msg
    return f"{n}: {msg}"


_GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ζ": "zeta",
          "η": "eta", "θ": "theta", "ι": "iota", "κ": "kappa", "λ": "lambda", "μ": "mu", "ν": "nu",
          "ξ": "xi", "ρ": "rho", "σ": "sigma", "τ": "tau", "υ": "upsilon", "φ": "phi", "χ": "chi",
          "ψ": "psi", "ω": "omega", "Γ": "Gamma", "Δ": "Delta", "Θ": "Theta", "Λ": "Lambda",
          "Ξ": "Xi", "Π": "Pi", "Σ": "Sigma", "Φ": "Phi", "Ψ": "Psi", "Ω": "Omega"}


from sympy.printing.latex import LatexPrinter
from sympy.core.function import AppliedUndef

_DOTCMD = {1: "dot", 2: "ddot", 3: "dddot", 4: "ddddot"}


def _is_time(s):
    return isinstance(s, sp.Symbol) and s.name == "t"


class _TexPrinter(LatexPrinter):
    """LaTeX con notación de Newton: dx/dt -> \\dot{x}, d²x/dt² -> \\ddot{x}."""
    dotnames: set = set()

    def _print_Derivative(self, e):
        vc = e.variable_count
        if (len(vc) == 1 and _is_time(vc[0][0]) and 1 <= vc[0][1] <= 4
                and isinstance(e.expr, AppliedUndef) and len(e.expr.args) == 1 and _is_time(e.expr.args[0])):
            return "\\%s{%s}" % (_DOTCMD[int(vc[0][1])], self._print(e.expr.func))
        return super()._print_Derivative(e)

    def _print_Function(self, expr, exp=None):
        if (isinstance(expr, AppliedUndef) and len(expr.args) == 1 and _is_time(expr.args[0])
                and expr.func.__name__ in self.dotnames):
            nm = self._print(expr.func)
            return nm if exp is None else "%s^{%s}" % (nm, exp)
        return super()._print_Function(expr, exp)


def _dotnames(x) -> set:
    out = set()
    try:
        for d in sp.preorder_traversal(x):
            if isinstance(d, sp.Derivative):
                vc = d.variable_count
                if (len(vc) == 1 and _is_time(vc[0][0]) and isinstance(d.expr, AppliedUndef)
                        and len(d.expr.args) == 1 and _is_time(d.expr.args[0])):
                    out.add(d.expr.func.__name__)
    except Exception:
        pass
    return out


def _latex(x, **kw) -> str:
    if isinstance(x, (sp.Basic, MatrixBase)):
        dn = _dotnames(x)
        if dn:
            p = _TexPrinter(kw or None)
            p.dotnames = dn
            return p.doprint(x)
    return sp.latex(x, **kw)


def _tex(x) -> str:
    out = _latex(x)
    for ch, name in _GREEK.items():
        out = out.replace(ch, "\\" + name + " ")
    return out


# ----------------------------------------------------------------------------
# Sesión
# ----------------------------------------------------------------------------
class Session:
    def __init__(self):
        self.vars: dict = {}
        self.ans = None
        self.decimals = False
        self.digits = 6
        self.step_store: dict = {}
        self._step_id = int(time.time()) % 1000000 * 100

    # ---- parseo y evaluación ----
    def _preprocess(self, s: str) -> str:
        s = _dot_notation(s)
        for a, b in _UNI.items():
            s = s.replace(a, b)
        s = re.sub(r"√\s*\(", "sqrt(", s)
        s = re.sub(r"√\s*(\w+)", r"sqrt(\1)", s)
        s = re.sub(r"\blambda\b", "λ", s)
        s = re.sub(r"(?<![\w.])0+(?=\d)", "", s)      # 02 -> 2 (Python no admite ceros a la izquierda)

        def tr(m):
            name = m.group(1)
            if name is None or isinstance(self.vars.get(name), MatrixBase):
                return (name or "") + ".T" if m.group(2) == "T" else (name or "") + ".H"
            return m.group(0)
        s = re.sub(rf"(?:({_NAME})|(?<=[\)\]]))\s*\^\s*([TH])\b", tr, s)
        return _bracketize(s)

    def _locals(self, src: str) -> dict:
        loc = dict(self.vars)
        if self.ans is not None:
            loc["ans"] = self.ans
        for m in re.finditer(_NAME, src):
            name, end = m.group(0), m.end()
            if m.start() > 0 and src[m.start() - 1] == ".":
                continue
            if name in loc or name in NAMESPACE:
                continue
            if re.match(r"\s*\(", src[end:]):
                loc[name] = sp.Function(name)     # función indefinida, p. ej. y(x)
                continue
            loc[name] = mk_symbol(name)
        return loc

    def _eval(self, text: str):
        global REAL_DEFAULT
        src = self._preprocess(text)
        res = parse_expr(src, local_dict=self._locals(src), global_dict=dict(NAMESPACE),
                         transformations=TRANSFORMS)
        return self._finalize(res)

    @staticmethod
    def _finalize(r):
        r = _coerce(r) if isinstance(r, (RowList, tuple)) else r
        if isinstance(r, bool) or r is None:
            return r
        if isinstance(r, int):
            return sp.Integer(r)
        if isinstance(r, float):
            return sp.Float(r)
        return r

    # ---- ejecución ----
    def run(self, text: str, settings: dict) -> dict:
        global REAL_DEFAULT
        REAL_DEFAULT = bool(settings.get("real", True))
        self.decimals = bool(settings.get("decimals", False))
        self.digits = int(settings.get("digits", 6))
        results = []
        for stmt, silent in split_statements(text):
            r = self._run_stmt(stmt, silent)
            results.append(r)
            if not r["ok"]:
                break
        return {"results": results, "vars": self.var_info(), "snapshot": pickle.dumps(self.vars)}

    def restore(self, data: bytes):
        try:
            self.vars = pickle.loads(data)
        except Exception:
            self.vars = {}

    def _pre_capture(self, stmt: str):
        """Casos que no son llamadas a función: A*B y A^-1 entre variables matriciales."""
        m = re.match(rf"^(?:{_NAME}(?:\s*,\s*{_NAME})*\s*=(?!=)\s*)?(.+)$", stmt, re.S)
        rhs = m.group(1).strip() if m else stmt
        mm = re.fullmatch(rf"({_NAME})\s*\*\s*({_NAME})", rhs)
        if mm:
            A, B = self.vars.get(mm.group(1)), self.vars.get(mm.group(2))
            if isinstance(A, MatrixBase) and isinstance(B, MatrixBase) and A.cols == B.rows:
                return ("mul", (A, B), {})
        mm = re.fullmatch(rf"({_NAME})\s*\^\s*-\s*1", rhs)
        if mm and isinstance(self.vars.get(mm.group(1)), MatrixBase):
            return ("inv", (self.vars[mm.group(1)],), {})
        return None

    def _run_stmt(self, stmt: str, silent: bool) -> dict:
        base = {"stmt": stmt, "silent": silent, "ok": True, "blocks": [], "error": "", "step_id": None}
        CALLS.clear()
        pre = None if silent else self._pre_capture(stmt)
        try:
            base["blocks"] = self._exec(stmt)
            if silent:
                base["blocks"] = []
            else:
                cap = pre or next(((n, a, k) for n, a, k in reversed(CALLS) if n in STEP_NAMES), None)
                if cap:
                    self._step_id += 1
                    self.step_store[self._step_id] = cap
                    base["step_id"] = self._step_id
                    for old in sorted(self.step_store)[:-300]:
                        self.step_store.pop(old, None)
        except Exception as e:                      # noqa: BLE001
            base.update(ok=False, error=_friendly(e), blocks=[])
        return base

    def get_steps(self, sid: int) -> list:
        cap = self.step_store.get(sid)
        if cap is None:
            return [{"text": "Pasos no disponibles para este cálculo (se reinició el motor)."}]
        try:
            import steps
            return steps.explain(*cap) or [{"text": "Este cálculo no tiene pasos intermedios."}]
        except Exception as e:                      # noqa: BLE001
            return [{"text": f"No se pudieron generar los pasos: {_friendly(e)}"}]

    def _check_name(self, name):
        if name in RESERVED:
            raise ValueError(f"«{name}» es un nombre reservado (función o comando).")

    def _exec(self, s: str):
        m = re.match(r"^help(?:\s+(\S+))?$", s)
        if m:
            return [{"label": "", "text": help_text(m.group(1)), "latex": ""}]
        m = re.match(r"^clear(?:\s+(.+))?$", s)
        if m:
            names = (m.group(1) or "").replace(",", " ").split()
            if not names:
                self.vars.clear()
                return [{"label": "", "text": "Variables borradas.", "latex": ""}]
            for n in names:
                self.vars.pop(n, None)
            return [{"label": "", "text": "Borradas: " + ", ".join(names), "latex": ""}]

        # A[i,j] = valor
        m = re.match(rf"^({_NAME})\s*\[", s)
        if m and m.group(1) in self.vars:
            depth, i = 0, m.end() - 1
            for i in range(m.end() - 1, len(s)):
                depth += s[i] == "["
                depth -= s[i] == "]"
                if depth == 0:
                    break
            rest = s[i + 1:].lstrip()
            if rest.startswith("=") and not rest.startswith("=="):
                name = m.group(1)
                M = self.vars[name]
                if not isinstance(M, MatrixBase):
                    raise ValueError(f"«{name}» no es una matriz.")
                key = self._index_key(s[m.end():i])
                val = self._eval(rest[1:].strip())
                M = M.copy()
                M[key] = val
                self.vars[name] = M
                self.ans = M
                return self._fmt(M, lhs=name)

        # P, D = f(A)
        m = re.match(rf"^({_NAME}(?:\s*,\s*{_NAME})+)\s*=(?!=)\s*(.+)$", s, re.S)
        if m:
            names = [n.strip() for n in m.group(1).split(",")]
            for n in names:
                self._check_name(n)
            res = self._eval(m.group(2))
            vals = res.values() if isinstance(res, Out) else (list(res) if isinstance(res, (list, tuple)) else None)
            if vals is None or len(vals) != len(names):
                raise ValueError(f"Se esperaban {len(names)} valores para asignar, pero el resultado tiene "
                                 f"{'otra forma' if vals is None else len(vals)}.")
            blocks = []
            for n, v in zip(names, vals):
                self.vars[n] = self._finalize(v)
                blocks += self._fmt(v, lhs=n)
            return blocks

        # nombre = expr
        m = re.match(rf"^({_NAME})\s*=(?!=)\s*(.+)$", s, re.S)
        if m:
            name = m.group(1)
            self._check_name(name)
            res = self._eval(m.group(2))
            if isinstance(res, Out):
                shown = res
                val = res.value
                if val is None:
                    vs = res.values()
                    val = vs[0] if len(vs) == 1 else vs
                self.vars[name] = self._finalize(val)
                self.ans = self.vars[name]
                return self._fmt(shown)
            self.vars[name] = res
            self.ans = res
            return self._fmt(res, lhs=name)

        res = self._eval(s)
        if isinstance(res, Out):
            self.ans = res.value if res.value is not None else (res.values() or [None])[-1]
            return self._fmt(res)
        self.ans = res
        return self._fmt(res, label=self._lbl("", res))

    def _index_key(self, txt: str):
        class K:
            def __getitem__(self, k): return k
        loc = self._locals(txt)
        src = "_K[" + self._preprocess(txt) + "]"
        return parse_expr(src, local_dict={**loc, "_K": K()}, global_dict=dict(NAMESPACE),
                          transformations=TRANSFORMS)

    @staticmethod
    def _lbl(name, v):
        if isinstance(v, MatrixBase):
            d = f"{v.rows}×{v.cols}"
            return f"{name}  ({d})" if name else d
        return name

    # ---- formato ----
    def _prep(self, obj):
        if self.decimals and isinstance(obj, (MatrixBase, sp.Basic)) and not isinstance(obj, (sp.logic.boolalg.BooleanAtom,)):
            try:
                return obj.evalf(self.digits)
            except Exception:
                return obj
        return obj

    def _fmt(self, obj, label="", lhs=None) -> list:
        if obj is None:
            return []
        if isinstance(obj, Out):
            blocks = []
            for lab, o in obj.items:
                if o is None:
                    blocks.append({"label": lab, "text": "", "latex": ""})
                else:
                    blocks += self._fmt(o, label=lab)
            return blocks
        if getattr(obj, "is_plot", False):
            b = obj.block()
            b["label"] = label or ""
            return [b]
        if isinstance(obj, bool):
            return [{"label": label, "text": "Verdadero" if obj else "Falso",
                     "latex": r"\text{Verdadero}" if obj else r"\text{Falso}"}]
        if isinstance(obj, dict):
            blocks = []
            for k, v in obj.items():
                blocks += self._fmt(v, label=f"{_inline(k)} =")
            return blocks
        if isinstance(obj, (list, tuple)):
            blocks = []
            for i, o in enumerate(obj, 1):
                blocks += self._fmt(o, label=(f"{label} " if label else "") + f"[{i}]")
            return blocks
        if isinstance(obj, str):
            return [{"label": label, "text": obj, "latex": ""}]
        o = self._prep(obj)
        return [{"label": label, "text": sp.pretty(o, use_unicode=True, wrap_line=False, num_columns=10 ** 6),
                 "latex": _tex(o), "lhs": _tex(Symbol(lhs)) if lhs else ""}]

    def var_info(self) -> list:
        info = []
        for n, v in self.vars.items():
            d = {"name": n, "editable": False, "latex": "", "kind": type(v).__name__}
            try:
                if isinstance(v, MatrixBase):
                    r, c = v.shape
                    d.update(kind="vector" if c == 1 else ("fila" if r == 1 else "matriz"),
                             shape=f"{r}×{c}", rows=r, cols=c, editable=True,
                             entries=[[sp.sstr(v[i, j]) for j in range(c)] for i in range(r)],
                             preview=sp.sstr(v.tolist())[:200], latex=_latex(v))
                elif isinstance(v, bool):
                    d.update(kind="booleano", shape="", preview=str(v))
                elif isinstance(v, sp.Basic):
                    d.update(kind="escalar", shape="", preview=sp.sstr(v)[:200], latex=_latex(v))
                else:
                    d.update(shape="", preview=str(v)[:200])
            except Exception:
                d.update(shape="", preview="?")
            info.append(d)
        return info


def help_text(name=None) -> str:
    if name:
        name = ALIASES.get(name, name)
        rows = [r for r in CATALOG if r[1] == name]
        if rows:
            _, n, sig, desc = rows[0]
            al = [k for k, v in ALIASES.items() if v == n]
            return f"{sig}\n  {desc}" + (f"\n  Alias en español: {', '.join(al)}" if al else "")
        return f"No hay ayuda para «{name}». Escribe help para ver todo."
    out = [SYNTAX_HELP, "FUNCIONES"]
    cat = None
    for c, n, sig, desc in CATALOG:
        if c != cat:
            out.append(f"\n  [{c}]")
            cat = c
        out.append(f"    {sig:<34} {desc}")
    out.append("\nALIAS EN ESPAÑOL: " + ", ".join(f"{k}={v}" for k, v in ALIASES.items()))
    return "\n".join(out)


# ----------------------------------------------------------------------------
# Proceso worker
# ----------------------------------------------------------------------------
def worker_main(conn):
    sess = Session()
    conn.send(("ready", None))
    while True:
        try:
            msg = conn.recv()
        except (EOFError, OSError):
            break
        kind = msg[0]
        if kind == "exec":
            conn.send(("result", sess.run(msg[1], msg[2])))
        elif kind == "steps":
            conn.send(("steps", (msg[1], sess.get_steps(msg[1]))))
        elif kind == "restore":
            sess.restore(msg[1])
            conn.send(("restored", sess.var_info()))
        elif kind == "quit":
            break
