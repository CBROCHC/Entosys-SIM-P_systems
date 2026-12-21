"""model.py - Datos y operaciones estructurales del P-sistema (v2).

Conserva al 100% la API de la alfa 3 (Membrane, Rule, Item, Condition, Need, ChargeCheck,
Partner, Engulf, SetCharge, Record, PSystem, link) y añade las extensiones de la especificación v2:
  - Catalizadores explícitos en Item: role = "consume" | "catalyst_d" | "catalyst_p"
  - Dos semánticas estocásticas en Rule: `ipp` (fracción por tick) y `rp` (probabilidad por tick)
  - Expresiones seguras `condition.expr` y `rp_expr` / `ipp_expr` sobre variables derivadas (A, T, P, ΔM, D, I)
  - Creación dinámica de membranas (`CreateMembrane`, p. ej. Vacuole al completar internalización I04)
  - Contacto / ruptura dinámica tipo canal tisular (`ContactAction`: C01 / C02) y `unlink()`
  - División celular con reparto binomial 1/2 (`DivideAction`: F11 / E17)
  - Disolución Φ con transferencia de contenido (`transfer_to` en Rule, `only_objects` en Condition)
  - Carga de membrana extendida a tres estados (-1, 0, 1) además del binario legacy (0, 1)
  - Prioridad RPI, probabilidad poblacional EPP, retardo de persistencia `sustained_ticks` y `once_per_membrane`
"""
from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass, field


# ============================================================ REGLAS ===
@dataclass
class Item:
    """`number` copias del objeto `obj` en la membrana `at`.

    role:
      - "consume":    se resta de `at` (o se suma en outputs).
      - "catalyst_d": catalizador distribuido X[d] (cada aplicación paralela requiere su propia copia; no se consume).
      - "catalyst_p": catalizador agrupado X[p] (un fondo compartido habilita todas las aplicaciones; no se consume).
    """
    obj: str
    number: int = 1
    at: str = "self"
    role: str = "consume"            # consume | catalyst_d | catalyst_p


@dataclass
class CreateMembrane:
    """Crea dinámicamente una membrana nueva (p. ej. Vacuole vacía al completar I04)."""
    type: str                        # tipo de membrana plantilla
    parent: str                      # referencia al contenedor donde nace (p. ej. partner)
    name_prefix: str = ""            # prefijo opcional; si vacío usa <parent>_<type>
    objects: dict[str, int] = field(default_factory=dict)
    charge: int = 0
    alias: str = "created"           # referencia disponible en engulf/output/record de la misma regla


@dataclass
class Engulf:
    """Acción 'engulf': mueve la membrana `cell` (con todo su contenido) dentro de `into`."""
    cell: str
    into: str


@dataclass
class ContactAction:
    """Acción estructural C01 ('contact') o C02 ('uncontact') entre dos células."""
    action: str                      # "contact" | "uncontact"
    a: str = "self"
    b: str = "partner"


@dataclass
class DivideAction:
    """Acción estructural F11/E17: divide una célula con reparto binomial 1/2 de sus pools."""
    target: str = "self"
    into: str = "parent"             # dónde nacen las dos hijas (Vac para F11, SK/Env para E17)
    add_objects: dict[str, int] = field(default_factory=dict)  # p. ej. {E4: 1, Dec: 1} en F11
    remove_objects: list[str] = field(default_factory=list)


@dataclass
class Record:
    """Apunta un suceso en el registro (internalization, death_internal, release, division...)."""
    event: str
    cell: str
    other: str | None = None


@dataclass
class SetCharge:
    """Cambia la carga de la membrana `at`: a -1, 0, 1 o 'flip' (invierte 0<->1)."""
    at: str
    to: int | str


@dataclass
class Need:
    """Umbral de objetos: la membrana `at` debe tener entre `min` y `max` copias de `obj`."""
    at: str
    obj: str
    min: int = 1
    max: int | None = None


@dataclass
class ChargeCheck:
    """La carga de la membrana `at` debe ser uno de `values` (-1, 0, 1)."""
    at: str
    values: list[int]


@dataclass
class Condition:
    """Condiciones extra para que una regla pueda aplicarse (todas a la vez)."""
    from_step: int = 1
    until_step: int | None = None
    needs: list[Need] = field(default_factory=list)
    charge: list[ChargeCheck] = field(default_factory=list)
    free: bool = False               # `self` debe ser hija directa del medio (célula libre)
    empty: list[str] = field(default_factory=list)           # sin membranas hijas
    no_partner: bool = False         # sin contacto activo (C01)
    only_objects: dict[str, list[str]] = field(default_factory=dict)  # patrón Φ: {ref: [objs permitidos]}
    expr: str | None = None          # expresión condicional segura (A, T, T_P, T_D, P, dM, D, I, t...)
    sustained_ticks: int = 0         # debe cumplirse durante τ ticks consecutivos (P01, I03, V01)


@dataclass
class Partner:
    """El 'compañero' que necesita una regla (p. ej. el huésped o la pareja de contacto)."""
    type: str
    via: str = "siblings"            # "siblings" | "neighbors" | "active_partner"
    charge_weight: dict | None = None


@dataclass
class Rule:
    name: str
    inputs: list[Item] = field(default_factory=list)
    outputs: list[Item] = field(default_factory=list)
    creates: CreateMembrane | None = None
    engulf: Engulf | None = None
    contact: ContactAction | None = None
    divide: DivideAction | None = None
    dissolve: list[str] = field(default_factory=list)
    transfer_on_dissolve: str | None = None    # referencia destino para Det/Hid al disolver por Φ
    set_charge: list[SetCharge] = field(default_factory=list)
    record: Record | None = None
    partner: Partner | None = None
    condition: Condition = field(default_factory=Condition)
    weight: float = 1.0              # peso en la ruleta legacy
    delay: int = 0                   # retardo τ (pasos extra hasta llegar productos)
    # Extensiones v2 (Elsayed 2026 + catálogo M0-M11)
    ipp: float | None = None         # fracción por tick (reacciones moleculares)
    ipp_expr: str | None = None
    rp: float | None = None          # probabilidad por tick (eventos discretos)
    rp_expr: str | None = None
    rpi: float = 1.0                 # prioridad relativa RPI (modo ipp_rp)
    epp: float = 1.0                 # probabilidad poblacional EPP (se filtra al inicio)
    once_per_membrane: bool = False  # p. ej. V08: E4 -> E4 + Dec (una sola vez)
    once_per_step: bool = False      # como reglas fuente
    level: str = "N1"                # N1 | N2 | N3
    module: str = ""                 # M0..M11
    description: str = ""
    enabled: bool = True

    @property
    def is_source(self) -> bool:
        """Una regla sin consumos reales se aplica como mucho una vez por paso y membrana en modo ruleta."""
        if self.once_per_step:
            return True
        return not any(i.role == "consume" for i in self.inputs)


# ========================================================== MEMBRANAS ===
@dataclass(eq=False)
class Membrane:
    name: str
    type: str | None = None
    objects: Counter = field(default_factory=Counter)
    rules: list[Rule] = field(default_factory=list)
    parent: Membrane | None = field(default=None, repr=False)
    children: list[Membrane] = field(default_factory=list, repr=False)
    alive: bool = True
    charge: int = 0                  # -1, 0 o 1 (compatibilidad legacy 0/1)
    contacts: list[Membrane] = field(default_factory=list, repr=False)
    active_partner: Membrane | None = field(default=None, repr=False)  # canal activo C01
    pos: tuple | None = None
    # Contadores internos para retardos de condición, once_per_membrane y trazabilidad v2
    condition_streaks: dict[str, int] = field(default_factory=dict, repr=False)
    fired_once: set[str] = field(default_factory=set, repr=False)


def link(a: Membrane, b: Membrane) -> None:
    """Hace vecinas a `a` y `b` (contacto simétrico)."""
    if a is not b and b not in a.contacts:
        a.contacts.append(b)
        b.contacts.append(a)


def unlink(a: Membrane, b: Membrane) -> None:
    """Elimina el contacto simétrico entre `a` y `b`."""
    if b in a.contacts:
        a.contacts.remove(b)
    if a in b.contacts:
        b.contacts.remove(a)
    if a.active_partner is b:
        a.active_partner = None
    if b.active_partner is a:
        b.active_partner = None


# ========================================================= P-SISTEMA ===
class PSystem:
    def __init__(self, name: str, membranes: dict[str, Membrane],
                 max_steps: int = 50, seed: int | None = None, neighborhood: bool = False,
                 mode: str = "roulette", dt_min: float = 10.0, warmup_steps: int = 0,
                 globals_cfg: dict | None = None, type_templates: dict | None = None,
                 type_rules: dict | None = None):
        self.name = name
        self.membranes = membranes
        self.skin = next(m for m in membranes.values() if m.parent is None)
        self.max_steps = max_steps
        self.seed = seed
        self.neighborhood = neighborhood
        self.mode = mode                          # "roulette" (alfa 3) | "ipp_rp" (v2)
        self.dt_min = float(dt_min)
        self.warmup_steps = int(warmup_steps)
        self.globals_cfg = dict(globals_cfg or {})
        self.type_templates = dict(type_templates or {})  # para creación dinámica (Vacuole, etc.)
        self.type_rules = dict(type_rules or {})          # reglas por tipo
        self.t = 0
        self._dyn_counter = 0

    def next_name(self, prefix: str) -> str:
        self._dyn_counter += 1
        cand = f"{prefix}_{self._dyn_counter}"
        while cand in self.membranes:
            self._dyn_counter += 1
            cand = f"{prefix}_{self._dyn_counter}"
        return cand

    # ---- consultas de estructura
    def is_inside(self, membrane: Membrane, container: Membrane) -> bool:
        while membrane is not None:
            if membrane is container:
                return True
            membrane = membrane.parent
        return False

    # ---- cambios de estructura
    def create_membrane(self, mtype: str, parent: Membrane, name_prefix: str = "",
                        objects: dict[str, int] | None = None, charge: int = 0) -> Membrane:
        """Crea dinámicamente una nueva membrana (y sus hijos plantilla, salvo que se pida vacía)."""
        prefix = name_prefix or f"{parent.name}_{mtype}"
        name = self.next_name(prefix)
        tpl = self.type_templates.get(mtype, {})
        objs = Counter(tpl.get("objects", {}))
        if objects:
            objs.update(objects)
        objs = +objs
        m = Membrane(
            name=name,
            type=mtype,
            objects=objs,
            rules=list(self.type_rules.get(mtype, [])),
            parent=parent,
            charge=charge if charge != 0 else int(tpl.get("charge", 0)),
        )
        parent.children.append(m)
        self.membranes[name] = m
        return m

    def move_membrane(self, cell: Membrane, destination: Membrane) -> None:
        """Reubica `cell` (con todo su contenido) como hija de `destination`.

        Vecindad: si `cell` sale de una membrana (p. ej. una vacuola) que estaba dentro de una
        hermana (el huésped) y queda libre junto a ella, pasa a ser su vecina.
        """
        old_parent = cell.parent
        if old_parent is not None and cell in old_parent.children:
            old_parent.children.remove(cell)
        destination.children.append(cell)
        cell.parent = destination
        host = old_parent.parent if old_parent is not None else None
        if host is not None and host.parent is cell.parent:
            link(cell, host)

    def divide_membrane(self, cell: Membrane, destination: Membrane, rng: random.Random,
                        add_objects: dict[str, int] | None = None,
                        remove_objects: list[str] | None = None) -> tuple[Membrane, Membrane]:
        """Divide `cell` en dos hijas dentro de `destination` con reparto binomial 1/2 (F11 / E17)."""
        def _split_counter(cnt: Counter) -> tuple[Counter, Counter]:
            c1, c2 = Counter(), Counter()
            for obj, n in cnt.items():
                k = sum(1 for _ in range(n) if rng.random() < 0.5) if n <= 200 else int(round(rng.gauss(n * 0.5, (n * 0.25) ** 0.5)))
                k = max(0, min(n, k))
                if k:
                    c1[obj] = k
                if n - k:
                    c2[obj] = n - k
            return c1, c2

        base_name = cell.name
        c1, c2 = _split_counter(cell.objects)
        if remove_objects:
            for obj in remove_objects:
                c1.pop(obj, None)
                c2.pop(obj, None)
        if add_objects:
            for obj, n in add_objects.items():
                c1[obj] += n
                c2[obj] += n

        # Hija 1 reutiliza el nombre base; Hija 2 recibe nuevo nombre
        d2 = Membrane(
            name=self.next_name(f"{base_name}b"),
            type=cell.type,
            objects=+c2,
            rules=list(cell.rules),
            parent=destination,
            charge=cell.charge,
        )
        # Repartir submembranas corticales (Cx_P, Cx_D) con sus pools binomialmente divididos
        for child in list(cell.children):
            if child.type in ("Cx_P", "Cx_D"):
                cc1, cc2 = _split_counter(child.objects)
                child.objects = +cc1
                new_sub = Membrane(
                    name=self.next_name(f"{d2.name}_{child.type}"),
                    type=child.type,
                    objects=+cc2,
                    rules=list(child.rules),
                    parent=d2,
                    charge=child.charge,
                )
                d2.children.append(new_sub)
                self.membranes[new_sub.name] = new_sub

        cell.objects = +c1
        if cell.parent is not destination:
            self.move_membrane(cell, destination)
        destination.children.append(d2)
        self.membranes[d2.name] = d2
        return cell, d2

    def dissolve_membrane(self, m: Membrane, transfer_to: Membrane | None = None) -> None:
        """Disuelve `m`: si `transfer_to` existe, vierte allí sus objetos (p. ej. Det/Hid en F08/F09);
        si no, sus objetos se destruyen. Las membranas contenidas pasan a su padre."""
        if m is self.skin or not m.alive:
            return
        parent = m.parent
        if transfer_to is not None and transfer_to.alive:
            for obj, n in m.objects.items():
                if n > 0:
                    transfer_to.objects[obj] += n
        for child in list(m.children):
            child.parent = parent
            parent.children.append(child)
        if m in parent.children:
            parent.children.remove(m)
        for other in list(m.contacts):
            unlink(m, other)
        if m.active_partner is not None:
            m.active_partner.active_partner = None
            m.active_partner = None
        m.contacts.clear()
        m.children.clear()
        m.objects.clear()
        m.alive = False
        self.membranes.pop(m.name, None)
