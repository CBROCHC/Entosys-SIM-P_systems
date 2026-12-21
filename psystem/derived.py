"""derived.py - Variables derivadas (A, T, P, ΔM, D, I) y evaluador seguro de expresiones.

Implementa la sección 5.3 de la especificación: A, T, P, ΔM, D e I se calculan siempre
desde los contadores de objetos actuales (sin fichas redundantes que puedan desincronizarse).
El evaluador de expresiones usa `ast` restringido a operaciones matemáticas y lógicas puras,
sin ejecutar código arbitrario.
"""
from __future__ import annotations

import ast
import math
import operator
from typing import Any

from .model import Membrane, PSystem


def _find_cortex(cell: Membrane, ctype: str) -> Membrane | None:
    if cell.type == ctype:
        return cell
    for ch in cell.children:
        if ch.type == ctype:
            return ch
    return None


def adhesion_A(cell: Membrane) -> int:
    """A = nº de Un en Cx_P."""
    cxp = _find_cortex(cell, "Cx_P")
    return int(cxp.objects["Un"]) if cxp is not None else 0


def tension_P(cell: Membrane) -> int:
    """T_P = nº de Actomiosina en Cx_P."""
    cxp = _find_cortex(cell, "Cx_P")
    return int(cxp.objects["Actomiosina"]) if cxp is not None else 0


def tension_D(cell: Membrane) -> int:
    """T_D = nº de Actomiosina en Cx_D."""
    cxd = _find_cortex(cell, "Cx_D")
    return int(cxd.objects["Actomiosina"]) if cxd is not None else 0


def tension_T(cell: Membrane) -> int:
    """T = T_P + T_D."""
    return tension_P(cell) + tension_D(cell)


def polarization_P(cell: Membrane) -> int:
    """P = T_D - T_P (positivo = actomiosina polarizada en el polo distal)."""
    return tension_D(cell) - tension_P(cell)


def polarization_norm(cell: Membrane) -> float:
    """p = (T_D - T_P) / (T_D + T_P + 1) en [-1, 1]."""
    tp, td = tension_P(cell), tension_D(cell)
    return (td - tp) / (td + tp + 1.0)


def delta_M(cell_i: Membrane, cell_j: Membrane | None) -> float:
    """ΔM(i, j) = P_i - P_j ('Diferencia mecánica IC vs. HC' de la Figura 1)."""
    if cell_j is None:
        return float(polarization_P(cell_i))
    return float(polarization_P(cell_i) - polarization_P(cell_j))


def deformability_D(cell: Membrane, t_ref: float = 80.0) -> float:
    """D = max(0, 1 - T / T_ref)."""
    if t_ref <= 0:
        return 1.0
    return max(0.0, 1.0 - tension_T(cell) / float(t_ref))


def internalization_I(cell: Membrane, n_int: float = 30.0) -> float:
    """I = Prog / N_int en [0, 1]."""
    if n_int <= 0:
        return 0.0
    return min(1.0, max(0.0, cell.objects["Prog"] / float(n_int)))


def pmlc2_total(cell: Membrane) -> int:
    """pMLC2_tot = pMLC2 + Actomiosina sumado sobre Cx_P y Cx_D (observable O04)."""
    tot = 0
    for ctype in ("Cx_P", "Cx_D"):
        cx = _find_cortex(cell, ctype)
        if cx is not None:
            tot += int(cx.objects["pMLC2"]) + int(cx.objects["Actomiosina"])
    return tot


def cell_metrics(cell: Membrane, partner: Membrane | None = None,
                 t_ref: float = 80.0, n_int: float = 30.0) -> dict[str, float]:
    """Diccionario completo de variables derivadas de una célula."""
    tp, td = tension_P(cell), tension_D(cell)
    t_val = tp + td
    p_val = td - tp
    dm = float(p_val - polarization_P(partner)) if partner is not None else float(p_val)
    return {
        "A": float(adhesion_A(cell)),
        "T_P": float(tp),
        "T_D": float(td),
        "T": float(t_val),
        "P": float(p_val),
        "p_norm": (td - tp) / (td + tp + 1.0),
        "dM": dm,
        "D": max(0.0, 1.0 - t_val / max(1e-9, float(t_ref))),
        "I": min(1.0, max(0.0, cell.objects["Prog"] / max(1e-9, float(n_int)))),
        "pMLC2_tot": float(pmlc2_total(cell)),
    }


# ---------------- Evaluador seguro basado en AST ----------------
_BIN_OPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.FloorDiv: operator.floordiv,
    ast.Mod: operator.mod,
    ast.Pow: operator.pow,
}
_CMP_OPS = {
    ast.Eq: operator.eq,
    ast.NotEq: operator.ne,
    ast.Lt: operator.lt,
    ast.LtE: operator.le,
    ast.Gt: operator.gt,
    ast.GtE: operator.ge,
}
_UNARY_OPS = {
    ast.UAdd: operator.pos,
    ast.USub: operator.neg,
    ast.Not: operator.not_,
}


def _sigmoid(x: float) -> float:
    x = max(-60.0, min(60.0, float(x)))
    return 1.0 / (1.0 + math.exp(-x))


_FUNCS = {
    "min": min,
    "max": max,
    "abs": abs,
    "exp": lambda x: math.exp(max(-60.0, min(60.0, float(x)))),
    "sigmoid": _sigmoid,
    "clamp": lambda x, lo=0.0, hi=1.0: max(lo, min(hi, x)),
}


class _MemView:
    """Vista de solo lectura de una membrana para expresiones `self.X`, `partner.D`, etc."""
    def __init__(self, m: Membrane | None, t_ref: float, n_int: float):
        self._m = m
        self._t_ref = t_ref
        self._n_int = n_int

    def __getattr__(self, key: str) -> Any:
        if self._m is None:
            return 0.0
        m = self._m
        if key == "A":
            return float(adhesion_A(m))
        if key == "T_P":
            return float(tension_P(m))
        if key == "T_D":
            return float(tension_D(m))
        if key == "T":
            return float(tension_T(m))
        if key == "P":
            return float(polarization_P(m))
        if key == "p_norm":
            return polarization_norm(m)
        if key == "D":
            return deformability_D(m, self._t_ref)
        if key == "I":
            return internalization_I(m, self._n_int)
        if key == "has_vac":
            return any(c.type == "Vacuole" for c in m.children)
        if key == "has_contact":
            return m.active_partner is not None
        if key == "charge":
            return int(m.charge)
        if key == "Cx_P":
            return _MemView(_find_cortex(m, "Cx_P"), self._t_ref, self._n_int)
        if key == "Cx_D":
            return _MemView(_find_cortex(m, "Cx_D"), self._t_ref, self._n_int)
        if key == "Vacuole":
            vac = next((c for c in m.children if c.type == "Vacuole"), None)
            return _MemView(vac, self._t_ref, self._n_int)
        # Normalización de nombres con guión escritos con guión bajo (p. ej. RhoA_GTP)
        if key in m.objects:
            return float(m.objects[key])
        alt = key.replace("_", "-")
        if alt in m.objects:
            return float(m.objects[alt])
        return 0.0


def build_expr_env(system: PSystem, me: Membrane, partner: Membrane | None = None) -> dict[str, Any]:
    g = system.globals_cfg
    t_ref = float(g.get("T_ref", g.get("T_max", 80.0)))
    n_int = float(g.get("N_int", 30.0))
    cell = me if me.type == "Cell" else (me.parent if me.parent and me.parent.type == "Cell" else me)
    host = cell.parent.parent if (cell.parent and cell.parent.type == "Vacuole" and cell.parent.parent) else None
    vac = next((c for c in cell.children if c.type == "Vacuole"), None) if cell.type == "Cell" else (cell if cell.type == "Vacuole" else None)
    inner = next((c for c in vac.children if c.type == "Cell"), None) if vac else None

    env: dict[str, Any] = dict(g)
    env.update(cell_metrics(cell, partner, t_ref=t_ref, n_int=n_int))
    env.update({
        "t": float(system.t),
        "t_h": system.t * (system.dt_min / 60.0),
        "dt_min": system.dt_min,
        "T_ref": t_ref,
        "T_max": t_ref,
        "N_int": n_int,
        "self": _MemView(me, t_ref, n_int),
        "cell": _MemView(cell, t_ref, n_int),
        "partner": _MemView(partner, t_ref, n_int),
        "host": _MemView(host, t_ref, n_int),
        "inner": _MemView(inner, t_ref, n_int),
        "env": _MemView(system.skin, t_ref, n_int),
        "skin": _MemView(system.skin, t_ref, n_int),
        "vac": _MemView(vac, t_ref, n_int),
    })
    return env


def eval_expr(expr: str, env: dict[str, Any]) -> Any:
    """Evalúa una expresión aritmética/booleana segura mediante AST."""
    tree = ast.parse(expr, mode="eval")

    def _ev(node: ast.AST) -> Any:
        if isinstance(node, ast.Expression):
            return _ev(node.body)
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            if node.id in env:
                return env[node.id]
            if node.id in _FUNCS:
                return _FUNCS[node.id]
            raise ValueError(f"Identificador desconocido '{node.id}' en expresión '{expr}'")
        if isinstance(node, ast.Attribute):
            obj = _ev(node.value)
            if isinstance(obj, _MemView):
                return getattr(obj, node.attr)
            raise ValueError(f"Acceso a atributo no permitido sobre {type(obj).__name__}")
        if isinstance(node, ast.UnaryOp) and type(node.op) in _UNARY_OPS:
            return _UNARY_OPS[type(node.op)](_ev(node.operand))
        if isinstance(node, ast.BinOp) and type(node.op) in _BIN_OPS:
            return _BIN_OPS[type(node.op)](_ev(node.left), _ev(node.right))
        if isinstance(node, ast.BoolOp):
            if isinstance(node.op, ast.And):
                val = True
                for v in node.values:
                    val = _ev(v)
                    if not val:
                        return False
                return bool(val)
            if isinstance(node.op, ast.Or):
                for v in node.values:
                    if _ev(v):
                        return True
                return False
        if isinstance(node, ast.Compare):
            left = _ev(node.left)
            for op, comp in zip(node.ops, node.comparators):
                if type(op) not in _CMP_OPS:
                    raise ValueError(f"Operador no permitido en '{expr}'")
                right = _ev(comp)
                if not _CMP_OPS[type(op)](left, right):
                    return False
                left = right
            return True
        if isinstance(node, ast.IfExp):
            return _ev(node.body) if _ev(node.test) else _ev(node.orelse)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in _FUNCS:
            args = [_ev(a) for a in node.args]
            return _FUNCS[node.func.id](*args)
        raise ValueError(f"Construcción no permitida en expresión '{expr}': {ast.dump(node)}")

    return _ev(tree)
