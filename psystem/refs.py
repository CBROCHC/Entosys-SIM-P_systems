"""refs.py - Referencias relativas entre membranas (v2).

Mantiene total compatibilidad con alfa 3 (`self`, `partner`, `parent`, `child:<Tipo>`,
`partner.child:Vacuole`, nombres concretos) y añade:
  - `created`: la membrana recién creada en la misma regla por `creates:` (p. ej. Vacuole en I04).
  - `skin` / `env`: referencia directa al medio (raíz del árbol).
  - `host`: padre del padre cuando `self` está dentro de una vacuola (equivale a `parent.parent`).
  - `inner`: primer hijo `Cell` de una `Vacuole` (o de `child:Vacuole`).
"""
from __future__ import annotations

from .model import Membrane, PSystem


def resolve(system: PSystem, ref: str, me: Membrane, partner: Membrane | None,
            created: Membrane | None = None) -> Membrane | None:
    """Devuelve la membrana a la que apunta `ref` ahora mismo, o None si no existe."""
    steps = ref.split(".")
    first = steps[0]
    if first == "self":
        current, steps = me, steps[1:]
    elif first == "partner":
        current, steps = partner, steps[1:]
    elif first == "created":
        current, steps = created, steps[1:]
    elif first in ("skin", "env"):
        current, steps = system.skin, steps[1:]
    elif first == "host":
        # Desde célula interna: parent es Vacuole, parent.parent es el huésped
        current = me.parent.parent if (me.parent is not None and me.parent.parent is not None and me.parent.type == "Vacuole") else None
        steps = steps[1:]
    elif first == "inner":
        vac = _next(me, "child:Vacuole") if me.type != "Vacuole" else me
        current = _next(vac, "child:Cell") if vac is not None else None
        steps = steps[1:]
    elif first in system.membranes:
        current, steps = system.membranes[first], steps[1:]
    else:
        current = me
    for step in steps:
        if current is None:
            return None
        current = _next(current, step)
    return current


def _next(m: Membrane, step: str) -> Membrane | None:
    if step == "parent":
        return m.parent
    if step == "inner":
        return next((c for c in m.children if c.type == "Cell"), None)
    if step.startswith("child:"):
        wanted = step[len("child:"):]
        return next((c for c in m.children if c.type == wanted), None)
    raise ValueError(f"Paso de referencia desconocido: '{step}'")


def check_ref(ref: str, type_names: set[str], membrane_names: set[str],
              has_partner: bool, has_created: bool = False) -> None:
    """Valida la sintaxis de una referencia al leer el YAML (lanza ValueError si está mal)."""
    steps = ref.split(".")
    first = steps[0]
    if first == "partner" and not has_partner:
        raise ValueError(f"'{ref}': usa 'partner' pero la regla no declara 'partner: <Tipo>'")
    if first == "created" and not has_created:
        raise ValueError(f"'{ref}': usa 'created' pero la regla no declara 'creates:'")
    if first in ("self", "partner", "created", "skin", "env", "host", "inner") or first in membrane_names:
        rest = steps[1:]
    else:
        rest = steps
    for step in rest:
        if step in ("parent", "inner"):
            continue
        if step.startswith("child:") and step[len("child:"):] in type_names:
            continue
        raise ValueError(f"'{ref}': paso '{step}' no válido (usa parent, child:<Tipo>, self, partner, "
                         f"created, host, inner, skin o el nombre de una membrana)")
