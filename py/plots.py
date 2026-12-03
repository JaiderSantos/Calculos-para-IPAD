"""Graficación: funciones, curvas, superficies, campos vectoriales y transformaciones lineales.

Cada función devuelve un objeto `Plot` que el motor convierte en un bloque de salida
({"plot": {"data": [...], "layout": {...}}}); la interfaz lo dibuja con Plotly.js.
No depende del motor (sólo de SymPy y NumPy) para poder usarse también en Pyodide.
"""
import math

import numpy as np
import sympy as sp
from sympy.matrices import MatrixBase

PALETTE = ["#2563eb", "#e8590c", "#2f9e44", "#9c36b5", "#d6336c", "#0c8599", "#a67c00", "#5c7cfa"]
MAG_COLORS = ["#46327e", "#365c8d", "#277f8e", "#1fa187", "#4ac16d"]   # magnitud creciente
NPTS = 900


class Plot:
    is_plot = True

    def __init__(self, title, data, layout=None):
        self.title = title
        self.data = data
        self.layout = layout or {}

    def block(self):
        lay = dict(self.layout)
        if self.title:
            lay["title"] = {"text": self.title}
        return {"label": "", "text": f"[gráfica: {self.title or 'sin título'}]", "latex": "", "lhs": "",
                "plot": {"data": self.data, "layout": lay}}

    def __repr__(self):
        return f"<Plot {self.title}>"


# ----------------------------------------------------------------------------
# utilidades
# ----------------------------------------------------------------------------
def _flat(x):
    if isinstance(x, MatrixBase):
        return list(x)
    if isinstance(x, (list, tuple)):
        return list(x)
    return [x]


def _cl(a, nd=6):
    """ndarray -> lista JSON (NaN/inf -> None)."""
    a = np.asarray(a, dtype=float)
    ok = np.isfinite(a)
    o = np.where(ok, np.round(np.where(ok, a, 0.0), nd), 0.0).astype(object)
    o[~ok] = None
    return o.tolist()


def _subs(e, kw):
    e = sp.sympify(e)
    if kw:
        e = e.subs({sp.Symbol(k, real=True): v for k, v in kw.items()}).subs(
            {sp.Symbol(k): v for k, v in kw.items()})
    return e


def _num(v):
    f = complex(sp.N(v))
    if abs(f.imag) > 1e-12:
        raise ValueError("Los límites del rango deben ser reales.")
    return f.real


def _rng(r, default_sym=None, lo=-10.0, hi=10.0):
    """[x, a, b] -> (símbolo, a, b); acepta también `x` solo o (x, a, b) en una lista."""
    if r is None:
        return default_sym, lo, hi
    r = _flat(r)
    if len(r) == 1:
        return r[0], lo, hi
    if len(r) != 3:
        raise ValueError("Un rango se escribe [variable, mínimo, máximo], por ejemplo [x, -5, 5].")
    s, a, b = r
    if not isinstance(s, sp.Symbol):
        raise ValueError("El primer elemento del rango debe ser una variable, por ejemplo [x, -5, 5].")
    a, b = _num(a), _num(b)
    if not a < b:
        raise ValueError("En el rango el mínimo debe ser menor que el máximo.")
    return s, a, b


def _free(*exprs):
    out = set()
    for e in exprs:
        out |= sp.sympify(e).free_symbols
    return sorted(out, key=lambda s: s.name)


def _check_free(exprs, syms):
    extra = [s for s in _free(*exprs) if s not in syms]
    if extra:
        raise ValueError("Hay símbolos sin valor: " + ", ".join(map(str, extra)) +
                         ". Dales valor con parámetros, p. ej. plot(a*sin(x), [x,-5,5], a=2).")


def _fn(exprs, syms):
    """Función vectorizada NumPy f(*arrays) -> array real (NaN donde no es real)."""
    exprs = [sp.sympify(e) for e in exprs]
    _check_free(exprs, syms)
    fs = [sp.lambdify(syms, e, modules=["numpy"]) for e in exprs]

    def call(*arrs):
        out = []
        with np.errstate(all="ignore"):
            for f in fs:
                try:
                    v = np.asarray(f(*arrs), dtype=complex)
                except Exception:
                    v = np.full(np.broadcast(*arrs).shape, np.nan, dtype=complex)
                v = np.broadcast_to(v, np.broadcast(*arrs).shape).copy()
                bad = np.abs(v.imag) > 1e-9 * (1 + np.abs(v.real))
                r = v.real
                r[bad] = np.nan
                out.append(r)
        return out
    return call


def _ax(sym, default):
    return str(sym) if sym is not None else default


def _equal(layout):
    layout.setdefault("yaxis", {}).update({"scaleanchor": "x", "scaleratio": 1})
    return layout


def _arrow2d(x0, y0, x1, y1, head=0.12, ang=25, habs=None):
    """Segmentos (con None) de flechas 2D; head = fracción de longitud."""
    xs, ys = [], []
    th = math.radians(ang)
    for a, b, c, d in zip(x0, y0, x1, y1):
        dx, dy = c - a, d - b
        L = math.hypot(dx, dy)
        if L == 0 or not math.isfinite(L):
            continue
        hl = habs if habs else head * L
        ux, uy = dx / L, dy / L
        pts = [(a, b), (c, d)]
        xs += [a, c, None]
        ys += [b, d, None]
        for s in (+1, -1):
            cs, sn = math.cos(th), s * math.sin(th)
            hx = -(ux * cs - uy * sn) * hl
            hy = -(ux * sn + uy * cs) * hl
            xs += [c, c + hx, None]
            ys += [d, d + hy, None]
    return xs, ys


def _grid_sym(a, b, n):
    return np.linspace(a, b, n)


# ----------------------------------------------------------------------------
# plot(f, [x, a, b])
# ----------------------------------------------------------------------------
def plot(f, rng=None, title="", **kw):
    """Gráfica de una o varias funciones y = f(x)."""
    fs = [_subs(e, kw) for e in _flat(f)]
    if not fs:
        raise ValueError("plot necesita al menos una función.")
    fr = _free(*fs)
    s, a, b = _rng(rng, fr[0] if fr else sp.Symbol("x", real=True))
    if rng is not None and len(_flat(rng)) == 1 and isinstance(_flat(rng)[0], sp.Symbol):
        s, a, b = _flat(rng)[0], -10.0, 10.0
    g = _fn(fs, [s])
    x = np.linspace(a, b, NPTS)
    ys = g(x)
    data, allv = [], []
    for i, (e, y) in enumerate(zip(fs, ys)):
        y = y.copy()
        y[np.abs(y) > 1e8] = np.nan
        fin = y[np.isfinite(y)]
        if fin.size:
            allv.append(fin)
        data.append({"type": "scatter", "mode": "lines", "x": None, "y": y, "name": sp.sstr(e),
                     "line": {"color": PALETTE[i % len(PALETTE)], "width": 2.4}, "connectgaps": False})
    layout = {"xaxis": {"title": _ax(s, "x")}, "yaxis": {"title": "y"}, "showlegend": len(fs) > 1,
              "hovermode": "x unified"}
    if allv:
        v = np.concatenate(allv)
        lo, hi = np.percentile(v, [1, 99])
        span = hi - lo
        if span > 0 and (v.max() - v.min()) > 20 * span:        # asíntotas: recorta el eje y
            layout["yaxis"]["range"] = [float(lo - 0.6 * span), float(hi + 0.6 * span)]
            for d in data:                                       # corta el trazo en los saltos de signo
                y = d["y"]
                big = np.abs(y) > 3 * span + abs(np.median(v))
                jump = (np.sign(y[:-1]) != np.sign(y[1:])) & (big[:-1] | big[1:])
                y[:-1][jump] = np.nan
    for d in data:
        d["x"] = _cl(x)
        d["y"] = _cl(d["y"])
    if len(fs) == 1:
        data[0]["hovertemplate"] = "x=%{x:.4g}<br>y=%{y:.4g}<extra></extra>"
    return Plot(title or ("y = " + sp.sstr(fs[0]) if len(fs) == 1 else "Funciones"), data, layout)


# ----------------------------------------------------------------------------
# plot_param([x(t), y(t)(, z(t))], [t, a, b])
# ----------------------------------------------------------------------------
def plot_param(F, rng=None, title="", **kw):
    comps = [_subs(e, kw) for e in _flat(F)]
    if len(comps) not in (2, 3):
        raise ValueError("plot_param necesita 2 o 3 componentes: [x(t), y(t)] ó [x(t), y(t), z(t)].")
    fr = _free(*comps)
    s, a, b = _rng(rng, fr[0] if fr else sp.Symbol("t", real=True), 0.0, 2 * math.pi)
    g = _fn(comps, [s])
    t = np.linspace(a, b, NPTS)
    vals = g(t)
    if len(comps) == 2:
        data = [{"type": "scatter", "mode": "lines", "x": _cl(vals[0]), "y": _cl(vals[1]),
                 "line": {"color": PALETTE[0], "width": 2.6}, "name": "curva"},
                {"type": "scatter", "mode": "markers", "x": _cl(vals[0][:1]), "y": _cl(vals[1][:1]),
                 "marker": {"color": PALETTE[2], "size": 8}, "name": f"{s}={a:.3g}"},
                {"type": "scatter", "mode": "markers", "x": _cl(vals[0][-1:]), "y": _cl(vals[1][-1:]),
                 "marker": {"color": PALETTE[1], "size": 8}, "name": f"{s}={b:.3g}"}]
        return Plot(title or "Curva paramétrica", data,
                    _equal({"xaxis": {"title": "x"}, "yaxis": {"title": "y"}}))
    data = [{"type": "scatter3d", "mode": "lines", "x": _cl(vals[0]), "y": _cl(vals[1]), "z": _cl(vals[2]),
             "line": {"color": _cl(t), "colorscale": "Viridis", "width": 5}, "name": "curva"}]
    return Plot(title or "Curva paramétrica 3D", data,
                {"scene": {"xaxis": {"title": "x"}, "yaxis": {"title": "y"}, "zaxis": {"title": "z"},
                           "aspectmode": "cube"}})


# ----------------------------------------------------------------------------
# plot3d, contour, implicit
# ----------------------------------------------------------------------------
def _two_ranges(f, rx, ry, kw):
    f = _subs(f, kw)
    fr = _free(f)
    d = [sp.Symbol("x", real=True), sp.Symbol("y", real=True)]
    if len(fr) >= 2:
        d = fr[:2]
    sx, ax_, bx = _rng(rx, d[0])
    sy, ay, by = _rng(ry, d[1], ax_, bx) if ry is not None else (d[1], ax_, bx)
    return f, sx, ax_, bx, sy, ay, by


def plot3d(f, rx=None, ry=None, title="", n=70, **kw):
    """Superficie z = f(x, y)."""
    f, sx, ax_, bx, sy, ay, by = _two_ranges(f, rx, ry, kw)
    X, Y = np.meshgrid(np.linspace(ax_, bx, n), np.linspace(ay, by, n))
    Z = _fn([f], [sx, sy])(X, Y)[0]
    Z[np.abs(Z) > 1e8] = np.nan
    data = [{"type": "surface", "x": _cl(X[0]), "y": _cl(Y[:, 0]), "z": _cl(Z), "colorscale": "Viridis",
             "colorbar": {"thickness": 12, "len": 0.7},
             "hovertemplate": "x=%{x:.3g}<br>y=%{y:.3g}<br>z=%{z:.4g}<extra></extra>"}]
    return Plot(title or ("z = " + sp.sstr(f)), data,
                {"scene": {"xaxis": {"title": str(sx)}, "yaxis": {"title": str(sy)}, "zaxis": {"title": "z"}}})


def contour(f, rx=None, ry=None, title="", n=140, levels=14, **kw):
    """Curvas de nivel de f(x, y)."""
    f, sx, ax_, bx, sy, ay, by = _two_ranges(f, rx, ry, kw)
    X, Y = np.meshgrid(np.linspace(ax_, bx, n), np.linspace(ay, by, n))
    Z = _fn([f], [sx, sy])(X, Y)[0]
    data = [{"type": "contour", "x": _cl(X[0]), "y": _cl(Y[:, 0]), "z": _cl(Z), "colorscale": "Viridis",
             "ncontours": int(levels), "contours": {"showlabels": True}, "colorbar": {"thickness": 12}}]
    return Plot(title or ("Niveles de " + sp.sstr(f)), data,
                _equal({"xaxis": {"title": str(sx)}, "yaxis": {"title": str(sy)}}))



_SEG1 = np.array([-1, 3, 0, 3, 1, 3, 0, 2, 2, 0, 0, 1, 1, 0, 3, -1])
_SEG1B = np.array([-1, 0, 1, 1, 2, 0, 2, 3, 3, 2, 1, 2, 3, 1, 0, -1])
_SEG2 = np.array([-1, -1, -1, -1, -1, 1, -1, -1, -1, -1, 2, -1, -1, -1, -1, -1])
_SEG2B = np.array([-1, -1, -1, -1, -1, 2, -1, -1, -1, -1, 3, -1, -1, -1, -1, -1])


def _marching(X, Y, Z):
    """Curva Z=0 como segmentos (x, y con None entre ellos) por 'marching squares'."""
    fin = np.isfinite(Z)
    pos = (Z > 0) & fin
    idx = (pos[:-1, :-1] * 1 + pos[:-1, 1:] * 2 + pos[1:, 1:] * 4 + pos[1:, :-1] * 8).astype(int)
    idx[~(fin[:-1, :-1] & fin[:-1, 1:] & fin[1:, 1:] & fin[1:, :-1])] = 0
    V = [Z[:-1, :-1], Z[:-1, 1:], Z[1:, 1:], Z[1:, :-1]]
    xj, xj1 = X[None, :-1], X[None, 1:]
    yi, yi1 = Y[:-1, None], Y[1:, None]
    Cx = [xj, xj1, xj1, xj]
    Cy = [yi, yi, yi1, yi1]
    shape = idx.shape

    def pts(e, mask):
        a, b = e, (e + 1) % 4
        va, vb = V[a][mask], V[b][mask]
        with np.errstate(all="ignore"):
            t = va / (va - vb)
        ax_ = np.broadcast_to(Cx[a], shape)[mask]
        bx_ = np.broadcast_to(Cx[b], shape)[mask]
        ay_ = np.broadcast_to(Cy[a], shape)[mask]
        by_ = np.broadcast_to(Cy[b], shape)[mask]
        return ax_ + t * (bx_ - ax_), ay_ + t * (by_ - ay_)

    xs, ys = [], []
    for ta, tb in ((_SEG1, _SEG1B), (_SEG2, _SEG2B)):
        ea, eb = ta[idx], tb[idx]
        for e in range(4):
            ma = ea == e
            if not ma.any():
                continue
            pa = pts(e, ma)
            pb = np.zeros((2, ma.sum()))
            ebm = eb[ma]
            for e2 in range(4):
                m2 = np.zeros(shape, bool)
                m2[ma] = ebm == e2
                if m2.any():
                    q = pts(e2, m2)
                    pb[0, (ebm == e2)] = q[0]
                    pb[1, (ebm == e2)] = q[1]
            seg = np.stack([pa[0], pb[0], np.full_like(pa[0], np.nan), pa[1], pb[1], np.full_like(pa[0], np.nan)])
            xs.append(seg[0:3].T.ravel())
            ys.append(seg[3:6].T.ravel())
    if not xs:
        return np.array([np.nan]), np.array([np.nan])
    return np.concatenate(xs), np.concatenate(ys)


def implicit(f, rx=None, ry=None, title="", n=400, **kw):
    """Curva implícita f(x,y)=0  (o Eq(lhs, rhs))."""
    if isinstance(f, sp.Equality):
        f = f.lhs - f.rhs
    f, sx, ax_, bx, sy, ay, by = _two_ranges(f, rx, ry, kw)
    X, Y = np.meshgrid(np.linspace(ax_, bx, n), np.linspace(ay, by, n))
    Z = _fn([f], [sx, sy])(X, Y)[0]
    sx_, sy_ = _marching(X[0], Y[:, 0], Z)
    data = [{"type": "scatter", "mode": "lines", "x": _cl(sx_, 5), "y": _cl(sy_, 5),
             "line": {"color": PALETTE[0], "width": 2.6}, "hoverinfo": "skip", "name": "f=0"}]
    return Plot(title or (sp.sstr(f) + " = 0"), data,
                _equal({"xaxis": {"title": str(sx)}, "yaxis": {"title": str(sy)}}))


# ----------------------------------------------------------------------------
# campos vectoriales
# ----------------------------------------------------------------------------
def _field_setup(F, ranges, kw):
    comps = [_subs(e, kw) for e in _flat(F)]
    dim = len(comps)
    if dim not in (2, 3):
        raise ValueError("El campo debe tener 2 o 3 componentes, p. ej. field([-y, x], [x,-3,3], [y,-3,3]).")
    names = ["x", "y", "z"][:dim]
    fr = _free(*comps)
    rs = [r for r in ranges if r is not None]
    syms, lims = [], []
    for i in range(dim):
        if i < len(rs):
            s, a, b = _rng(rs[i], None, -3.0, 3.0)
            if s is None:
                s = sp.Symbol(names[i], real=True)
        else:
            s, a, b = (fr[i] if i < len(fr) else sp.Symbol(names[i], real=True)), -3.0, 3.0
            if rs:
                a, b = lims[0]
        syms.append(s)
        lims.append((a, b))
    return comps, syms, lims


def field(F, rx=None, ry=None, rz=None, title="", n=None, **kw):
    """Campo vectorial 2D (flechas) o 3D (conos)."""
    comps, syms, lims = _field_setup(F, [rx, ry, rz], kw)
    g = _fn(comps, syms)
    if len(comps) == 2:
        n = int(n or 16)
        (ax_, bx), (ay, by) = lims
        X, Y = np.meshgrid(np.linspace(ax_, bx, n), np.linspace(ay, by, n))
        U, V = g(X, Y)
        U, V, X, Y = U.ravel(), V.ravel(), X.ravel(), Y.ravel()
        mag = np.hypot(U, V)
        ok = np.isfinite(mag)
        mx = float(mag[ok].max()) if ok.any() else 0.0
        cell = min((bx - ax_) / (n - 1), (by - ay) / (n - 1))
        sc = 0.85 * cell / mx if mx > 0 else 0.0
        mn = float(mag[ok].min()) if ok.any() else 0.0
        nb = len(MAG_COLORS)
        edges = np.linspace(mn, mx, nb + 1)
        data = []
        for k in range(nb):
            sel = ok & (mag >= edges[k]) & ((mag <= edges[k + 1]) if k == nb - 1 else (mag < edges[k + 1]))
            if not sel.any():
                continue
            xs, ys = _arrow2d(X[sel], Y[sel], X[sel] + sc * U[sel], Y[sel] + sc * V[sel], head=0.3)
            data.append({"type": "scatter", "mode": "lines", "x": _cl(xs), "y": _cl(ys),
                         "line": {"color": MAG_COLORS[k], "width": 1.8}, "hoverinfo": "skip",
                         "showlegend": False})
        if mx > mn:
            data.append({"type": "scatter", "mode": "markers", "x": [None], "y": [None], "hoverinfo": "skip",
                         "showlegend": False,
                         "marker": {"colorscale": [[i / (nb - 1), c] for i, c in enumerate(MAG_COLORS)],
                                    "cmin": mn, "cmax": mx, "color": [mn], "showscale": True,
                                    "colorbar": {"title": {"text": "|F|"}, "thickness": 12}}})
        t = title or "Campo vectorial F = (" + ", ".join(sp.sstr(c) for c in comps) + ")"
        return Plot(t, data, _equal({"xaxis": {"title": str(syms[0]), "range": [ax_ - cell, bx + cell]},
                                     "yaxis": {"title": str(syms[1]), "range": [ay - cell, by + cell]}}))
    n = int(n or 6)
    (ax_, bx), (ay, by), (az, bz) = lims
    X, Y, Z = np.meshgrid(np.linspace(ax_, bx, n), np.linspace(ay, by, n), np.linspace(az, bz, n))
    U, V, W = g(X, Y, Z)
    mag = np.sqrt(U ** 2 + V ** 2 + W ** 2)
    ok = np.isfinite(mag)
    mx = float(mag[ok].max()) if ok.any() else 1.0
    cell = min((bx - ax_), (by - ay), (bz - az)) / (n - 1)
    sel = ok.ravel()
    data = [{"type": "cone", "x": _cl(X.ravel()[sel]), "y": _cl(Y.ravel()[sel]), "z": _cl(Z.ravel()[sel]),
             "u": _cl(U.ravel()[sel]), "v": _cl(V.ravel()[sel]), "w": _cl(W.ravel()[sel]),
             "sizemode": "scaled", "sizeref": 0.55, "anchor": "tail", "colorscale": "Viridis", "colorbar": {"title": {"text": "|F|"}, "thickness": 12}}]
    t = title or "Campo vectorial 3D F = (" + ", ".join(sp.sstr(c) for c in comps) + ")"
    return Plot(t, data, {"scene": {"xaxis": {"title": str(syms[0])}, "yaxis": {"title": str(syms[1])},
                                    "zaxis": {"title": str(syms[2])}, "aspectmode": "cube"}})


def stream(F, rx=None, ry=None, title="", n=9, **kw):
    """Líneas de campo (curvas integrales) de un campo 2D, con el campo de fondo."""
    comps, syms, lims = _field_setup(F, [rx, ry], kw)
    if len(comps) != 2:
        raise ValueError("stream sólo admite campos 2D.")
    g = _fn(comps, syms)
    (ax_, bx), (ay, by) = lims
    sx, sy = np.meshgrid(np.linspace(ax_, bx, n + 2)[1:-1], np.linspace(ay, by, n + 2)[1:-1])
    h = 0.04 * min(bx - ax_, by - ay)

    def vel(p):
        u, v = g(p[:, 0], p[:, 1])
        m = np.hypot(u, v)
        with np.errstate(all="ignore"):
            return np.stack([u / m, v / m], axis=1)
    xs, ys, heads = [], [], []
    for sgn in (+1, -1):
        p = np.stack([sx.ravel(), sy.ravel()], axis=1)
        alive = np.ones(len(p), bool)
        tr = [p.copy()]
        for _ in range(110):
            k1 = vel(p)
            k2 = vel(p + 0.5 * sgn * h * k1)
            k3 = vel(p + 0.5 * sgn * h * k2)
            k4 = vel(p + sgn * h * k3)
            q = p + sgn * h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            alive &= np.isfinite(q).all(axis=1) & (q[:, 0] >= ax_) & (q[:, 0] <= bx) & \
                (q[:, 1] >= ay) & (q[:, 1] <= by)
            q = np.where(alive[:, None], q, np.nan)
            tr.append(q)
            p = np.where(alive[:, None], q, p)
        tr = np.stack(tr, axis=1)                    # (semillas, pasos, 2)
        if sgn == -1:
            tr = tr[:, ::-1]
        for i in range(tr.shape[0]):
            ok = np.isfinite(tr[i, :, 0])
            if ok.sum() > 1:
                xs.append(tr[i, ok, 0]), ys.append(tr[i, ok, 1])
                if sgn == 1:                                    # punta de flecha al final del tramo
                    hx, hy = _arrow2d([tr[i, ok, 0][-2]], [tr[i, ok, 1][-2]], [tr[i, ok, 0][-1]],
                                      [tr[i, ok, 1][-1]], habs=1.1 * h)
                    heads.append((hx, hy))
    segs_x, segs_y = [], []
    for a, b in zip(xs, ys):
        segs_x += list(a) + [None]
        segs_y += list(b) + [None]
    for hx, hy in heads:
        segs_x += hx
        segs_y += hy
    data = [{"type": "scatter", "mode": "lines", "x": _cl(np.array([np.nan if v is None else v for v in segs_x]), 4),
             "y": _cl(np.array([np.nan if v is None else v for v in segs_y]), 4),
             "line": {"color": PALETTE[0], "width": 1.6}, "hoverinfo": "skip", "showlegend": False}]
    t = title or "Líneas de campo de F = (" + ", ".join(sp.sstr(c) for c in comps) + ")"
    return Plot(t, data, _equal({"xaxis": {"title": str(syms[0]), "range": [ax_, bx]},
                                 "yaxis": {"title": str(syms[1]), "range": [ay, by]}}))


# ----------------------------------------------------------------------------
# vectores sueltos
# ----------------------------------------------------------------------------
def plot_vectors(*vs, title="", **kw):
    """Dibuja vectores (2D o 3D) desde el origen. Si pasas una matriz, dibuja sus columnas."""
    vecs = []
    for v in vs:
        if isinstance(v, MatrixBase) and v.shape[1] > 1 and v.shape[0] > 1:
            vecs += [list(v[:, j]) for j in range(v.shape[1])]
        else:
            vecs.append(_flat(v))
    if not vecs:
        raise ValueError("plot_vectors necesita al menos un vector.")
    dim = len(vecs[0])
    if dim not in (2, 3) or any(len(v) != dim for v in vecs):
        raise ValueError("Los vectores deben tener todos 2 o todos 3 componentes.")
    arr = np.array([[float(_num(_subs(c, kw))) for c in v] for v in vecs])
    R = float(np.abs(arr).max()) or 1.0
    data = []
    if dim == 2:
        for i, v in enumerate(arr):
            xs, ys = _arrow2d([0], [0], [v[0]], [v[1]], head=0.12)
            data.append({"type": "scatter", "mode": "lines", "x": _cl(xs), "y": _cl(ys),
                         "line": {"color": PALETTE[i % 8], "width": 3},
                         "name": f"v{i + 1} = ({v[0]:.4g}, {v[1]:.4g})"})
        lay = _equal({"xaxis": {"title": "x", "range": [-1.2 * R if arr[:, 0].min() < 0 else -0.2 * R, 1.2 * R]},
                      "yaxis": {"title": "y", "range": [-1.2 * R if arr[:, 1].min() < 0 else -0.2 * R, 1.2 * R]},
                      "showlegend": True})
        return Plot(title or "Vectores", data, lay)
    for i, v in enumerate(arr):
        c = PALETTE[i % 8]
        data.append({"type": "scatter3d", "mode": "lines", "x": [0, v[0]], "y": [0, v[1]], "z": [0, v[2]],
                     "line": {"color": c, "width": 6}, "name": f"v{i + 1} = ({v[0]:.4g}, {v[1]:.4g}, {v[2]:.4g})"})
        data.append({"type": "cone", "x": [v[0]], "y": [v[1]], "z": [v[2]], "u": [v[0]], "v": [v[1]],
                     "w": [v[2]], "anchor": "tip", "sizemode": "scaled", "sizeref": 0.12,
                     "showscale": False, "colorscale": [[0, c], [1, c]], "hoverinfo": "skip",
                     "showlegend": False})
    return Plot(title or "Vectores 3D", data,
                {"scene": {"xaxis": {"title": "x"}, "yaxis": {"title": "y"}, "zaxis": {"title": "z"},
                           "aspectmode": "cube"}, "showlegend": True})


# ----------------------------------------------------------------------------
# transformación lineal 2x2
# ----------------------------------------------------------------------------
def linear_map(A, title="", **kw):
    """Efecto de una matriz 2×2 sobre el plano: cuadrado unidad, rejilla, e₁, e₂ y autovectores reales."""
    if not isinstance(A, MatrixBase) or A.shape != (2, 2):
        raise ValueError("linear_map necesita una matriz 2×2, p. ej. linear_map([[2,1],[0,1]]).")
    M = np.array([[float(_num(_subs(A[i, j], kw))) for j in range(2)] for i in range(2)])
    sq = np.array([[0, 1, 1, 0, 0], [0, 0, 1, 1, 0]], float)
    img = M @ sq
    R = max(2.5, 1.5 * float(np.abs(img).max()))
    data = []
    K = range(-6, 7)
    gx0, gy0, gx1, gy1 = [], [], [], []
    t = np.array([-8.0, 8.0])
    for k in K:
        for (px, py) in ((np.array([float(k)] * 2), t), (t, np.array([float(k)] * 2))):
            gx0 += [px[0], px[1], None]
            gy0 += [py[0], py[1], None]
            q = M @ np.stack([px, py])
            gx1 += [q[0, 0], q[0, 1], None]
            gy1 += [q[1, 0], q[1, 1], None]
    data.append({"type": "scatter", "mode": "lines", "x": gx0, "y": gy0, "line": {"color": "rgba(128,128,128,.35)", "width": 1},
                 "hoverinfo": "skip", "name": "rejilla original", "legendgroup": "g0"})
    data.append({"type": "scatter", "mode": "lines", "x": [None if v is None else round(v, 6) for v in gx1],
                 "y": [None if v is None else round(v, 6) for v in gy1],
                 "line": {"color": "rgba(37,99,235,.55)", "width": 1.2}, "hoverinfo": "skip",
                 "name": "rejilla transformada"})
    data.append({"type": "scatter", "mode": "lines", "x": _cl(sq[0]), "y": _cl(sq[1]),
                 "line": {"color": "gray", "width": 2, "dash": "dash"}, "name": "cuadrado unidad", "hoverinfo": "skip"})
    data.append({"type": "scatter", "mode": "lines", "x": _cl(img[0]), "y": _cl(img[1]), "fill": "toself",
                 "fillcolor": "rgba(232,89,12,.22)", "line": {"color": PALETTE[1], "width": 2.4},
                 "name": "imagen", "hoverinfo": "skip"})
    for i, (c, nm) in enumerate(((PALETTE[3], "A·e₁"), (PALETTE[2], "A·e₂"))):
        v = M[:, i]
        xs, ys = _arrow2d([0], [0], [v[0]], [v[1]], head=0.12)
        data.append({"type": "scatter", "mode": "lines", "x": _cl(xs), "y": _cl(ys), "line": {"color": c, "width": 3.4},
                     "name": f"{nm} = ({v[0]:.4g}, {v[1]:.4g})"})
    try:
        w, V = np.linalg.eig(M)
        for lam, v in zip(w, V.T):
            if abs(lam.imag) < 1e-9 and np.all(np.abs(v.imag) < 1e-9):
                v = v.real
                data.append({"type": "scatter", "mode": "lines", "x": [-4 * R * v[0], 4 * R * v[0]],
                             "y": [-4 * R * v[1], 4 * R * v[1]],
                             "line": {"color": PALETTE[4], "width": 1.8, "dash": "dot"},
                             "name": f"autovector λ={lam.real:.4g}", "hoverinfo": "skip"})
    except Exception:
        pass
    det = float(np.linalg.det(M))
    return Plot(title or f"Transformación lineal   det = {det:.4g}", data,
                _equal({"xaxis": {"title": "x", "range": [-R, R]}, "yaxis": {"title": "y", "range": [-R, R]},
                        "showlegend": True}))
