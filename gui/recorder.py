"""recorder.py - Graba la simulación paso a paso sin acoplarse al motor simbólico.

Produce un diccionario JSON autocontenido compatible con:
  - el visor D3.js offline (`gui/viewer.py`),
  - las tablas y mapas de `gui/analysis.py`,
  - la reconstrucción paso a paso de `gui/explain.py`,
  - y las grabaciones enriquecidas del motor rápido (`psystem.fast_engine`).
"""
from __future__ import annotations

from psystem import Simulator
from psystem.model import Item, Rule


class Recorder:
    def __init__(self, sim: Simulator, yaml_text: str | None = None, params: dict | None = None,
                 dt_min: float = 10.0):
        self.sim = sim
        self.yaml_text = yaml_text
        self.params = params or {}
        self.dt_min = dt_min
        self.frames: list[dict] = []
        self.membranes: dict[str, dict] = {}
        self.rule_defs: dict[str, dict] = {}
        self.links: dict[tuple[str, str], int] = {}
        self._rule_ids: dict[int, str] = {}
        self._rules_keep: list[Rule] = []
        self._n_fates = 0

        s = sim.system
        self.layout = {m.name: list(m.pos) for m in s.membranes.values() if m.pos is not None}
        self.type_parents: dict[str, str | None] = {}
        for m in s.membranes.values():
            self.type_parents.setdefault(
                m.type or m.name,
                (m.parent.type or m.parent.name) if m.parent else None,
            )
        self.names = set(s.membranes)
        self._snapshot([])

    def step(self) -> None:
        t_before = self.sim.system.t
        events = self.sim.step()
        if self.sim.system.t > t_before:
            self._snapshot(events)

    def run(self, n_steps: int | None = None) -> None:
        done = 0
        while not self.sim.finished and (n_steps is None or done < n_steps):
            self.step()
            done += 1

    def to_dict(self) -> dict:
        s = self.sim.system
        return {
            "name": s.name,
            "mode": f"symbolic ({getattr(s, 'mode', 'roulette')})",
            "dt_min": self.dt_min,
            "warmup_hours": 0.0,
            "assay_hours": round(s.max_steps * self.dt_min / 60.0, 2),
            "max_steps": s.max_steps,
            "seed": s.seed,
            "yaml": self.yaml_text,
            "params": self.params,
            "status": self.sim.status(),
            "invariants_ok": True,
            "invariant_violations": 0,
            "violation_details": [],
            "fate_counts": self.sim.fate_counts(),
            "rule_defs": self.rule_defs,
            "membranes": self.membranes,
            "layout": self.layout,
            "links": [[a, b, t] for (a, b), t in self.links.items()],
            "scientific_series": {},
            "validation_targets": {},
            "frames": self.frames,
        }

    # ------------------------------------------------------------ privado ---
    def _snapshot(self, events: list[dict]) -> None:
        s = self.sim.system
        contacts_now: list[list[str]] = []
        seen_now: set[tuple[str, str]] = set()
        for m in s.membranes.values():
            if m.name not in self.membranes:
                self.membranes[m.name] = {
                    "type": m.type,
                    "rules": [self._rule_id(r, m) for r in m.rules],
                }
            for c in getattr(m, "contacts", ()):
                pair = tuple(sorted((m.name, c.name)))
                if pair not in seen_now:
                    seen_now.add(pair)
                    contacts_now.append(list(pair))
                    self.links.setdefault(pair, s.t)

        new_fates = self.sim.fates[self._n_fates:]
        self._n_fates = len(self.sim.fates)

        # Build lightweight cell_meta for symbolic mode colorization
        cell_meta: dict[str, dict] = {}
        for m in s.membranes.values():
            if m.type == "Cell":
                st = next((k for k in ("E4", "E3", "E2", "E1", "E0") if m.objects.get(k, 0) > 0), "E0")
                role = "IC" if m.objects.get("IC", 0) > 0 else ("HC" if m.objects.get("HC", 0) > 0 else "Libre")
                pm = m.objects.get("pMLC2", 0) + m.objects.get("Actomiosina", 0)
                for ch in getattr(m, "children", ()):
                    pm += ch.objects.get("pMLC2", 0) + ch.objects.get("Actomiosina", 0)
                cell_meta[m.name] = {
                    "state": st,
                    "role": role,
                    "pmlc2": int(pm),
                    "dM": 0.0,
                }

        self.frames.append({
            "t": s.t,
            "t_h": round(s.t * self.dt_min / 60.0, 3),
            "parents": {m.name: (m.parent.name if m.parent else None) for m in s.membranes.values()},
            "objects": {m.name: dict(m.objects) for m in s.membranes.values() if m.objects},
            "charges": {m.name: m.charge for m in s.membranes.values() if m.charge},
            "cell_meta": cell_meta,
            "contacts": contacts_now,
            "pending": self.sim.pending_summary(),
            "events": events,
            "fates": [{k: f[k] for k in ("event", "cell", "other")} for f in new_fates],
        })

    def _rule_id(self, rule: Rule, owner) -> str:
        key = id(rule)
        if key not in self._rule_ids:
            rid = f"r{len(self._rule_ids)}"
            self._rule_ids[key] = rid
            self._rules_keep.append(rule)
            owner_key = owner.type or owner.name
            self.rule_defs[rid] = {
                **describe_rule(rule),
                "owner": owner_key,
                "io": rule_io(rule, owner_key, self.type_parents, self.names),
            }
        return self._rule_ids[key]


# --------------------------------------------------- descripción de reglas ---
def _item(i: Item) -> str:
    return f"{i.number} {i.obj}" + (f" @{i.at}" if i.at != "self" else "")


def describe_rule(rule: Rule) -> dict:
    text = (" + ".join(_item(i) for i in rule.inputs) or "∅") + "  ⟶  " + (
        " + ".join(_item(o) for o in rule.outputs) or "∅"
    )
    if getattr(rule, "creates", None):
        text += f"   | crea: {rule.creates.type}"
    if rule.engulf:
        text += f"   | engulf: {rule.engulf.cell} → {rule.engulf.into}"
    if getattr(rule, "contact", None):
        text += f"   | {rule.contact.action}"
    if getattr(rule, "divide", None):
        text += f"   | divide: {rule.divide.target}"
    if rule.dissolve:
        text += "   | disuelve: " + ", ".join(rule.dissolve)
    if rule.set_charge:
        text += "   | carga: " + ", ".join(f"{c.at}→{c.to}" for c in rule.set_charge)
    if rule.record:
        text += f"   | registra: {rule.record.event}"

    c, cond = rule.condition, []
    if rule.partner:
        p = rule.partner
        via_txt = {"neighbors": "vecino", "active_partner": "pareja activa"}.get(p.via, "cualquiera")
        cond.append(
            f"hay compañero ({p.type}, {via_txt}"
            + (f", pesos carga {p.charge_weight}" if p.charge_weight else ", al azar")
            + ")"
        )
    if c.from_step > 1:
        cond.append(f"t ≥ {c.from_step}")
    if c.until_step is not None:
        cond.append(f"t ≤ {c.until_step}")
    if c.free:
        cond.append("self es célula libre")
    cond += [f"{n.at}.{n.obj} ≥ {n.min}" + (f" y ≤ {n.max}" if n.max is not None else "") for n in c.needs]
    cond += [f"carga de {k.at} ∈ {k.values}" for k in c.charge]
    cond += [f"{e} sin células dentro" for e in c.empty]
    if getattr(c, "expr", None):
        cond.append(f"expr: {c.expr}")
    if getattr(c, "sustained_ticks", 0) > 0:
        cond.append(f"sostenida ≥ {c.sustained_ticks} ticks")
    if getattr(rule, "rp_expr", None):
        cond.append(f"rp={rule.rp_expr}")
    if getattr(rule, "mode", None):
        cond.append(f"tipo={rule.mode}")

    return {
        "name": rule.name,
        "text": text,
        "cond": " · ".join(cond),
        "weight": rule.weight,
        "delay": rule.delay,
        "rp_expr": getattr(rule, "rp_expr", None),
        "kind": (getattr(rule, "mode", None) or "RP").upper(),
        "level": "N1",
        "module": "YAML",
        "rpi": getattr(rule, "rpi", 0),
    }


def symbolic(ref: str, owner: str, partner_type: str | None, type_parents: dict, names: set) -> str:
    steps = ref.split(".")
    first = steps[0]
    if first == "self":
        cur, steps = owner, steps[1:]
    elif first == "partner":
        cur, steps = partner_type or "partner", steps[1:]
    elif first == "created":
        cur, steps = "Vacuole", steps[1:]
    elif first in names:
        cur, steps = first, steps[1:]
    else:
        cur = owner
    for step in steps:
        if step == "parent":
            cur = type_parents.get(cur) or "?"
        elif step.startswith("child:"):
            cur = step[len("child:"):]
    return cur


def rule_io(rule: Rule, owner: str, type_parents: dict, names: set) -> dict:
    pt = rule.partner.type if rule.partner else None
    loc = lambda ref: symbolic(ref, owner, pt, type_parents, names)
    acts = []
    if getattr(rule, "creates", None):
        acts.append(f"crea {rule.creates.type}")
    if rule.engulf:
        acts.append(f"engulf → {loc(rule.engulf.into)}")
    if getattr(rule, "contact", None):
        acts.append(rule.contact.action)
    acts += [f"disuelve {loc(r)}" for r in rule.dissolve]
    acts += [f"carga {loc(c.at)}→{c.to}" for c in rule.set_charge]
    if rule.record:
        acts.append(f"registra {rule.record.event}")
    return {
        "inputs": [{"loc": loc(i.at), "obj": i.obj, "n": i.number} for i in rule.inputs],
        "outputs": [{"loc": loc(o.at), "obj": o.obj, "n": o.number} for o in rule.outputs],
        "gates": [{"loc": loc(n.at), "obj": n.obj, "min": n.min, "max": n.max} for n in rule.condition.needs],
        "acts": acts,
    }
