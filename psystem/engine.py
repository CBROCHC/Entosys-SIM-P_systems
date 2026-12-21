"""engine.py - Ejecuta el P-sistema paso a paso (alfa 3 + v2).

Soporta DOS modos de ejecución sobre el mismo modelo y la misma fuente de verdad `_conditions()`:
  1. `mode="roulette"` (alfa 3, por defecto): máximo paralelismo con ruleta proporcional a `weight`.
  2. `mode="ipp_rp"` (v2, Elsayed 2026 Def. 5/7/8 + Algoritmo 1):
       - Ordenación de membranas aleatoria y reglas ordenadas por prioridad `rpi` descendente.
       - Catalizadores distribuidos `catalyst_d` (X[d], limitan concurrencia sin consumirse) y
         agrupados `catalyst_p` (X[p], fondo compartido sin consumirse).
       - Reglas `rp` (evento discreto, Bernoulli `u < p`).
       - Reglas `ipp` (fracción de aplicaciones elegibles con redondeo estocástico `X03`).
       - Soporte completo de `creates` (Vacuole dinámica), `contact`/`uncontact`, `divide` (binomial 1/2),
         disolución Φ con transferencia (`transfer_on_dissolve`), `condition.expr` y `sustained_ticks`.
       - Mantiene `explain()` 100% consistente con `_conditions()`.
"""
from __future__ import annotations

import heapq
import math
import random
from collections import Counter
from dataclasses import dataclass, field

from .derived import build_expr_env, eval_expr
from .model import Membrane, PSystem, Rule, link, unlink
from .refs import resolve

MAX_PARTNER_TRIES = 25
MAX_APPLICATIONS = 100_000


@dataclass
class Plan:
    """Lo que hará una aplicación de regla (todas las referencias ya resueltas)."""
    rule: Rule
    me: Membrane
    partner: Membrane | None = None
    consume: Counter = field(default_factory=Counter)        # (membrana, objeto) -> cantidad
    produce: list = field(default_factory=list)              # (at_ref, mem_or_None, obj, n)
    creates: tuple | None = None                             # (type, parent, prefix, objs, charge)
    engulf: tuple | None = None                              # (cell_ref_or_m, dest_ref_or_m)
    contact: tuple | None = None                             # (action, a, b)
    divide: tuple | None = None                              # (target, into, add_objs, remove_objs)
    dissolve: list = field(default_factory=list)             # membranas a disolver
    transfer_to: Membrane | None = None
    set_charge: list = field(default_factory=list)           # (membrana, to)
    fate: dict | None = None
    times: int = 1


class Simulator:
    def __init__(self, system: PSystem, trace: bool = True):
        self.system = system
        self.rng = random.Random(system.seed)
        self.trace = trace
        self.log = []
        self.fates = []
        self.pending = []                    # [(due, membrana, objeto, n)]
        self.halted = False

    # --------------------------------------------------------- estado ---
    @property
    def finished(self) -> bool:
        return self.halted or self.system.t >= self.system.max_steps

    def status(self) -> str:
        if self.halted:
            return "detenida (ninguna regla aplicable)"
        if self.finished:
            return "máximo de pasos alcanzado"
        return "en curso"

    def fate_counts(self) -> dict:
        return dict(Counter(f["event"] for f in self.fates))

    def pending_summary(self) -> list[dict]:
        c = Counter()
        for due, m, obj, n in self.pending:
            c[(m.name, obj, due)] += n
        return [{"at": a, "obj": o, "n": n, "due": d} for (a, o, d), n in sorted(c.items())]

    # -------------------------------------------------------- ejecución ---
    def run(self, n_steps: int | None = None) -> None:
        done = 0
        while not self.finished and (n_steps is None or done < n_steps):
            self.step()
            done += 1

    def step(self) -> list[dict]:
        if self.finished:
            return []
        s = self.system
        s.t += 1
        events = {}
        alive = list(s.membranes.values())
        for m in self.rng.sample(alive, len(alive)):
            if not m.alive:
                continue
            if s.mode == "ipp_rp":
                self._run_membrane_ipp_rp(m, events)
            else:
                self._run_membrane(m, events)

        arrived = [p for p in self.pending if p[0] <= s.t]
        self.pending = [p for p in self.pending if p[0] > s.t]
        for _, m, obj, n in arrived:
            if m.alive:
                m.objects[obj] += n

        waiting = any(r.condition.from_step > s.t for m in s.membranes.values() for r in m.rules if r.enabled)
        if not events and not waiting and not self.pending and s.mode == "roulette":
            s.t -= 1
            self.halted = True
            return []

        result = [self._finish(ev) for ev in events.values()]
        self.log.append((s.t, result))
        return result

    # ------------------------------------------- compañeros (vecindad) ---
    def candidates(self, me: Membrane, rule: Rule) -> list[Membrane]:
        p = rule.partner
        pool = self._pool(me, rule)
        k = min(len(pool), MAX_PARTNER_TRIES)
        if k == 0:
            return []
        if p.charge_weight is None:
            return self.rng.sample(pool, k)
        keyed = [
            (self.rng.random() ** (1.0 / w), i, c)
            for i, c in enumerate(pool)
            for w in [p.charge_weight.get(c.charge, 1.0)]
            if w > 0
        ]
        return [c for _, _, c in heapq.nlargest(k, keyed)]

    def _pool(self, me: Membrane, rule: Rule) -> list[Membrane]:
        p = rule.partner
        if p.via == "active_partner":
            if me.active_partner is not None and me.active_partner.alive and me.active_partner.type == p.type:
                return [me.active_partner]
            return []
        if p.via == "neighbors":
            return [c for c in me.contacts if c.alive and c.parent is me.parent and c.type == p.type]
        siblings = me.parent.children if me.parent else []
        return [c for c in siblings if c is not me and c.type == p.type]

    # -------------------------------------------- modo legacy (ruleta) ---
    def _run_membrane(self, me: Membrane, events: dict) -> None:
        once = set()
        for _ in range(MAX_APPLICATIONS):
            if not me.alive:
                return
            options = []
            for rule in me.rules:
                if rule.enabled and rule.weight > 0 and rule.name not in once and rule.name not in me.fired_once:
                    plan = self._find_plan(me, rule)
                    if plan:
                        options.append(plan)
            if not options:
                return
            plan = self.rng.choices(options, weights=[p.rule.weight for p in options])[0]
            self._apply(plan, events)
            if plan.rule.is_source:
                once.add(plan.rule.name)
            if plan.rule.once_per_membrane:
                me.fired_once.add(plan.rule.name)
        raise RuntimeError(f"Posible bucle infinito en '{me.name}' (más de {MAX_APPLICATIONS} "
                           f"aplicaciones de reglas en un paso)")

    # -------------------------------------------- modo v2 (IPP / RP) ---
    def _max_parallel_copies(self, me: Membrane, rule: Rule, partner: Membrane | None) -> int:
        """Calcula cuántas copias paralelas permite el multiconjunto actual (consumo + X[d])."""
        req_consume = Counter()
        req_cat_d = Counter()
        for item in rule.inputs:
            m = resolve(self.system, item.at, me, partner)
            if m is None:
                return 0
            if item.role == "consume":
                req_consume[(m, item.obj)] += item.number
            elif item.role == "catalyst_d":
                req_cat_d[(m, item.obj)] += item.number
            elif item.role == "catalyst_p":
                if m.objects[item.obj] < item.number:
                    return 0
        if not req_consume and not req_cat_d:
            return 1  # regla sin consumo ni catalizador distribuido: 1 vez por tick
        if rule.creates or rule.engulf or rule.contact or rule.divide or rule.dissolve or rule.record:
            return 1  # acciones estructurales son discretas (1 vez por disparo)
        if rule.once_per_membrane or rule.once_per_step:
            return 1

        caps = []
        for (m, obj), n in req_consume.items():
            caps.append(m.objects[obj] // n)
        for (m, obj), n in req_cat_d.items():
            caps.append(m.objects[obj] // n)
        return min(caps) if caps else 1

    def _stochastic_round(self, x: float) -> int:
        if x <= 0.0:
            return 0
        base = math.floor(x)
        return base + (1 if self.rng.random() < (x - base) else 0)

    def _run_membrane_ipp_rp(self, me: Membrane, events: dict) -> None:
        # Ordenar por prioridad RPI descendente; empates al azar
        active = [r for r in me.rules if r.enabled and r.weight > 0 and r.name not in me.fired_once]
        self.rng.shuffle(active)
        active.sort(key=lambda r: r.rpi, reverse=True)

        for rule in active:
            if not me.alive:
                return
            # Actualizar contador de persistencia `sustained_ticks` (ej. P01, I03, V01)
            partner = None
            if rule.partner is not None:
                cands = self.candidates(me, rule)
                for c in cands:
                    if self._check_all(me, rule, c):
                        partner = c
                        break
                base_ok = partner is not None
            else:
                base_ok = self._check_all(me, rule, None)

            if rule.condition.sustained_ticks > 0:
                if base_ok:
                    me.condition_streaks[rule.name] = me.condition_streaks.get(rule.name, 0) + 1
                else:
                    me.condition_streaks[rule.name] = 0
                if me.condition_streaks[rule.name] < rule.condition.sustained_ticks:
                    continue
            elif not base_ok:
                continue

            env = build_expr_env(self.system, me, partner)
            # Evaluar RP (probabilidad de evento discreto)
            if rule.rp is not None or rule.rp_expr is not None:
                p = float(eval_expr(rule.rp_expr, env)) if rule.rp_expr is not None else float(rule.rp)
                p = max(0.0, min(1.0, p))
                if self.rng.random() >= p:
                    continue
                n_fire = 1
            # Evaluar IPP (fracción de aplicaciones paralelas con redondeo estocástico)
            elif rule.ipp is not None or rule.ipp_expr is not None:
                k = float(eval_expr(rule.ipp_expr, env)) if rule.ipp_expr is not None else float(rule.ipp)
                k = max(0.0, min(1.0, k))
                max_n = self._max_parallel_copies(me, rule, partner)
                n_fire = self._stochastic_round(k * max_n)
                if n_fire <= 0:
                    continue
            else:
                n_fire = self._max_parallel_copies(me, rule, partner)
                if n_fire <= 0:
                    continue

            plan = self._build(me, rule, partner, times=n_fire)
            self._apply(plan, events)
            if rule.once_per_membrane:
                me.fired_once.add(rule.name)
            if rule.condition.sustained_ticks > 0 and (rule.creates or rule.dissolve or rule.engulf or rule.contact or rule.set_charge):
                me.condition_streaks[rule.name] = 0

    def _find_plan(self, me: Membrane, rule: Rule) -> Plan | None:
        if rule.partner is None:
            return self._plan(me, rule, None)
        for partner in self.candidates(me, rule):
            plan = self._plan(me, rule, partner)
            if plan:
                return plan
        return None

    def _check_all(self, me: Membrane, rule: Rule, partner: Membrane | None) -> bool:
        for ok, _, _ in self._conditions(me, rule, partner):
            if not ok:
                return False
        return True

    def _plan(self, me: Membrane, rule: Rule, partner: Membrane | None) -> Plan | None:
        if not self._check_all(me, rule, partner):
            return None
        return self._build(me, rule, partner, times=1)

    def _conditions(self, me: Membrane, rule: Rule, partner: Membrane | None):
        """Genera (ok, plantilla_de_texto, argumentos) — única fuente de verdad."""
        s, c = self.system, rule.condition
        res = lambda ref: resolve(s, ref, me, partner)

        yield s.t >= c.from_step, "t ≥ {} (ahora t={})", (c.from_step, s.t)
        if c.until_step is not None:
            yield s.t <= c.until_step, "t ≤ {} (ahora t={})", (c.until_step, s.t)
        if c.free:
            yield me.parent is s.skin, "{} es una célula libre (hija directa del medio)", (me.name,)
        if c.no_partner:
            yield me.active_partner is None, "{} no tiene contacto activo", (me.name,)
        for ref in c.empty:
            m = res(ref)
            yield m is not None and not m.children, "{} no contiene células", (ref,)
        for ref, allowed in c.only_objects.items():
            m = res(ref)
            if m is None:
                yield False, "existe {} para comprobar patrón Φ", (ref,)
            else:
                disallowed = [o for o, n in m.objects.items() if n > 0 and o not in allowed]
                yield not disallowed, "{} solo contiene {} (sobran: {})", (ref, allowed, disallowed or "ninguno")
        for need in c.needs:
            m = res(need.at)
            n = m.objects[need.obj] if m else None
            ok = m is not None and n >= need.min and (need.max is None or n <= need.max)
            rango = f"≥ {need.min}" + (f" y ≤ {need.max}" if need.max is not None else "")
            yield ok, "{}.{} {} (hay {})", (need.at, need.obj, rango, n)
        for chk in c.charge:
            m = res(chk.at)
            yield (m is not None and m.charge in chk.values), "carga de {} ∈ {} (es {})", \
                (chk.at, chk.values, m.charge if m else None)
        if c.expr:
            try:
                env = build_expr_env(s, me, partner)
                val = bool(eval_expr(c.expr, env))
            except Exception as exc:
                yield False, "expr '{}' error: {}", (c.expr, exc)
            else:
                yield val, "condición expr: {}", (c.expr,)

        # Objetos a consumir + catalizadores (X[d], X[p])
        need_consume = Counter()
        need_cat_d = Counter()
        for item in rule.inputs:
            m = res(item.at)
            if m is None:
                yield False, "existe la membrana {} (input {})", (item.at, item.obj)
            elif item.role == "consume":
                need_consume[(m, item.obj)] += item.number
            elif item.role == "catalyst_d":
                need_cat_d[(m, item.obj)] += item.number
            elif item.role == "catalyst_p":
                yield m.objects[item.obj] >= item.number, "catalizador agrupado {}[p]: {} × {} en {} (hay {})", \
                    (item.obj, item.number, item.obj, m.name, m.objects[item.obj])
        for (m, obj), n in need_consume.items():
            yield m.objects[obj] >= n, "input: {} × {} en {} (hay {})", (n, obj, m.name, m.objects[obj])
        for (m, obj), n in need_cat_d.items():
            yield m.objects[obj] >= n, "catalizador distribuido {}[d]: {} × {} en {} (hay {})", \
                (obj, n, obj, m.name, m.objects[obj])

        # Destinos de salida (permitir `created` si la regla crea membrana)
        for item in rule.outputs:
            if item.at.startswith("created") and rule.creates is not None:
                yield True, "destino dinámico {} (output {})", (item.at, item.obj)
            else:
                yield res(item.at) is not None, "existe la membrana destino {} (output {})", (item.at, item.obj)

        if rule.creates:
            yield res(rule.creates.parent) is not None, "existe contenedor {} para crear {}", \
                (rule.creates.parent, rule.creates.type)

        if rule.engulf:
            cell = res(rule.engulf.cell)
            if rule.engulf.into.startswith("created") and rule.creates is not None:
                yield cell is not None, "existe {} para entrar en membrana recién creada", (rule.engulf.cell,)
            else:
                dest = res(rule.engulf.into)
                yield cell is not None and dest is not None, "existen {} y {} (engulf)", (rule.engulf.cell, rule.engulf.into)
                if cell is not None and dest is not None:
                    yield dest is not cell.parent and not s.is_inside(dest, cell), \
                        "{} puede entrar en {} (no está ya ahí ni habría ciclo)", (cell.name, dest.name)

        if rule.contact:
            a, b = res(rule.contact.a), res(rule.contact.b)
            yield a is not None and b is not None and a is not b, "existen {} y {} distintos ({})", \
                (rule.contact.a, rule.contact.b, rule.contact.action)
            if rule.contact.action == "contact" and a is not None and b is not None:
                yield a.active_partner is None and b.active_partner is None, \
                    "{} y {} sin contacto previo", (a.name, b.name)

        if rule.divide:
            tgt, into = res(rule.divide.target), res(rule.divide.into)
            yield tgt is not None and into is not None, "existen {} y {} (divide)", \
                (rule.divide.target, rule.divide.into)

        for ref in rule.dissolve:
            m = res(ref)
            yield m is not None and m is not s.skin, "{} existe y se puede disolver", (ref,)
        for sc in rule.set_charge:
            yield res(sc.at) is not None, "existe la membrana {} (set_charge)", (sc.at,)

    def _build(self, me: Membrane, rule: Rule, partner: Membrane | None, times: int = 1) -> Plan:
        res = lambda ref: resolve(self.system, ref, me, partner)
        plan = Plan(rule, me, partner, times=times)
        for item in rule.inputs:
            if item.role == "consume":
                plan.consume[(res(item.at), item.obj)] += item.number * times
        for i in rule.outputs:
            m = None if (i.at.startswith("created") and rule.creates is not None) else res(i.at)
            plan.produce.append((i.at, m, i.obj, i.number * times))
        if rule.creates:
            plan.creates = (
                rule.creates.type,
                res(rule.creates.parent),
                rule.creates.name_prefix,
                dict(rule.creates.objects),
                rule.creates.charge,
            )
        if rule.engulf:
            dest = None if (rule.engulf.into.startswith("created") and rule.creates is not None) else res(rule.engulf.into)
            plan.engulf = (res(rule.engulf.cell), dest, rule.engulf.into)
        if rule.contact:
            plan.contact = (rule.contact.action, res(rule.contact.a), res(rule.contact.b))
        if rule.divide:
            plan.divide = (
                res(rule.divide.target),
                res(rule.divide.into),
                dict(rule.divide.add_objects),
                list(rule.divide.remove_objects),
            )
        plan.dissolve = [res(r) for r in rule.dissolve]
        plan.transfer_to = res(rule.transfer_on_dissolve) if rule.transfer_on_dissolve else None
        plan.set_charge = [(res(sc.at), sc.to) for sc in rule.set_charge]
        if rule.record:
            cell = res(rule.record.cell)
            other = res(rule.record.other) if rule.record.other else None
            plan.fate = {
                "event": rule.record.event,
                "cell": cell.name if cell else None,
                "other": other.name if other else None,
            }
        return plan

    def _apply(self, plan: Plan, events: dict) -> None:
        s, rule = self.system, plan.rule
        ev = events.setdefault((plan.me.name, rule.name), {
            "membrane": plan.me.name, "rule": rule.name, "times": 0, "consumed": Counter(),
            "produced": Counter(), "actions": [], "partners": [], "checks": None,
        })
        ev["times"] += plan.times
        if self.trace and ev["checks"] is None:
            ev["checks"] = [fmt.format(*args) for _, fmt, args in self._conditions(plan.me, rule, plan.partner)]
        if plan.partner:
            ev["partners"].append(plan.partner.name)

        # 1) consumir
        for (m, obj), n in plan.consume.items():
            m.objects[obj] -= n
            if m.objects[obj] <= 0:
                m.objects.pop(obj, None)
            ev["consumed"][(m.name, obj)] += n

        # 2) creación dinámica de membrana (p. ej. Vacuole en I04)
        created_m = None
        if plan.creates:
            mtype, parent, prefix, objs, charge = plan.creates
            created_m = s.create_membrane(mtype, parent, prefix, objs, charge)
            ev["actions"].append(f"crea {created_m.name} ({mtype}) en {parent.name}")

        # 3) producir (llegan al final del paso `t + delay`)
        due = s.t + rule.delay
        for at_ref, m, obj, n in plan.produce:
            target = resolve(s, at_ref, plan.me, plan.partner, created=created_m) if m is None else m
            if target is not None:
                self.pending.append((due, target, obj, n))
                ev["produced"][(target.name, obj, due)] += n

        # 4) acciones estructurales: contact, engulf, divide, dissolve
        if plan.contact:
            act, a, b = plan.contact
            if act == "contact":
                link(a, b)
                a.active_partner = b
                b.active_partner = a
                ev["actions"].append(f"contact {a.name} ↔ {b.name}")
            else:
                unlink(a, b)
                ev["actions"].append(f"uncontact {a.name} ✕ {b.name}")

        if plan.engulf:
            cell, dest, dest_ref = plan.engulf
            target_dest = resolve(s, dest_ref, plan.me, plan.partner, created=created_m) if dest is None else dest
            if cell is not None and target_dest is not None and cell.alive and target_dest.alive:
                s.move_membrane(cell, target_dest)
                ev["actions"].append(f"engulf {cell.name} → {target_dest.name}")

        if plan.divide:
            tgt, into, add_o, rem_o = plan.divide
            if tgt is not None and into is not None and tgt.alive and into.alive:
                d1, d2 = s.divide_membrane(tgt, into, self.rng, add_o, rem_o)
                ev["actions"].append(f"divide {d1.name} → ({d1.name}, {d2.name})")

        for m in plan.dissolve:
            if m is not None and m.alive:
                s.dissolve_membrane(m, transfer_to=plan.transfer_to)
                ev["actions"].append(
                    f"disuelve {m.name}" + (f" (vierte en {plan.transfer_to.name})" if plan.transfer_to else "")
                )

        # 5) carga
        for m, to in plan.set_charge:
            if m is not None and m.alive:
                old, m.charge = m.charge, (1 - m.charge if to == "flip" else int(to))
                ev["actions"].append(f"carga de {m.name}: {old} → {m.charge}")

        # 6) registro de sucesos
        if plan.fate:
            self.fates.append({"t": s.t, **plan.fate})

    @staticmethod
    def _finish(ev: dict) -> dict:
        return {
            "membrane": ev["membrane"],
            "rule": ev["rule"],
            "times": ev["times"],
            "consumed": [{"at": a, "obj": o, "n": n} for (a, o), n in sorted(ev["consumed"].items())],
            "produced": [{"at": a, "obj": o, "n": n, "due": d} for (a, o, d), n in sorted(ev["produced"].items())],
            "actions": ev["actions"],
            "partners": ev["partners"],
            "checks": ev["checks"] or [],
        }

    # ---------------------------------------------------- depuración ---
    def explain(self, me: Membrane, rule: Rule) -> list[tuple[str, list]]:
        def run(partner):
            return [(ok, fmt.format(*args)) for ok, fmt, args in self._conditions(me, rule, partner)]
        if rule.partner is None:
            return [("", run(None))]
        pool = self._pool(me, rule)
        if not pool:
            return [("sin compañeros posibles (ningún candidato del tipo pedido)", [])]
        return [(f"compañero {c.name}", run(c)) for c in pool[:8]]

    def options(self, me: Membrane) -> list[tuple[str, float]]:
        return [(r.name, r.weight) for r in me.rules if r.enabled and r.weight > 0 and self._find_plan(me, r)]
