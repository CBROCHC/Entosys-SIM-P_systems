"""transducer.py - Traduce el YAML (o dict) a objetos de model.py (v2).

Conserva al 100% la compatibilidad con los YAML de la alfa 3 e incorpora las extensiones v2:
  - `mode`: "roulette" (por defecto si no se indica) | "ipp_rp" (Elsayed 2026)
  - `dt_min`, `warmup_steps`, `globals` (constantes accesibles desde expr/rp_expr/ipp_expr)
  - `role`: "consume" | "catalyst_d" (X[d]) | "catalyst_p" (X[p]) en input
  - `ipp`, `ipp_expr`, `rp`, `rp_expr`, `rpi`, `epp`, `once_per_membrane`, `once_per_step`
  - `creates`: creación dinámica de membrana (p. ej. Vacuole en I04)
  - `contact` / `uncontact`: enlace o ruptura dinámica de canal tisular (C01 / C02)
  - `divide`: mitosis con reparto binomial 1/2 (F11 / E17)
  - `transfer_on_dissolve`: destino al disolver por Φ (F08 / F09)
  - `condition.expr`, `condition.no_partner`, `condition.only_objects`, `condition.sustained_ticks`
  - Carga extendida (-1, 0, 1) para compatibilidad con polarización P04
  - Tolerancia y aviso de erratas típicas de miniYAML (`probabiity`, `objet`, `Vai`/`vai`)
  - Variabilidad inicial log-normal (`dist: lognormal, cv: ...`) además de uniforme `[lo, hi]`
"""
from __future__ import annotations

import logging
import math
import random
import re
from collections import Counter
from dataclasses import dataclass, field

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None

from .model import (
    ChargeCheck,
    Condition,
    ContactAction,
    CreateMembrane,
    DivideAction,
    Engulf,
    Item,
    Membrane,
    Need,
    Partner,
    PSystem,
    Record,
    Rule,
    SetCharge,
    link,
)
from .refs import check_ref

logger = logging.getLogger(__name__)
_PARAM = re.compile(r"\$\{(\w+)\}")

# Correcciones de erratas documentadas en el análisis de miniYAML
_TYPO_MAP = {
    "probabiity": "probability",
    "objet": "object",
    "Vai": "via",
    "vai": "via",
}


def load_system(path: str, params: dict | None = None, seed: int | None = None) -> PSystem:
    with open(path, encoding="utf-8") as f:
        return parse_text(f.read(), params, seed)


@dataclass
class _TypeDef:
    name: str
    objects: Counter = field(default_factory=Counter)
    charge: int = 0
    children: list = field(default_factory=list)
    raw_rules: dict = field(default_factory=dict)
    rules: list = field(default_factory=list)


def _safe_load_yaml(text: str) -> dict:
    if yaml is None:
        import json
        try:
            return json.loads(text)
        except Exception as e:
            raise RuntimeError(
                "PyYAML no está instalado en este entorno. Instálalo con `pip install pyyaml`."
            ) from e
    return yaml.safe_load(text) or {}


def _normalize_typos(obj, warnings: list[str]):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            nk = _TYPO_MAP.get(k, k)
            if nk != k:
                warnings.append(f"Errata corregida automáticamente: '{k}' -> '{nk}'")
            out[nk] = _normalize_typos(v, warnings)
        return out
    if isinstance(obj, list):
        return [_normalize_typos(x, warnings) for x in obj]
    return obj


# ------------------------------------------------------- parámetros ---
def read_params(text: str) -> dict:
    """Lee el bloque `params:` (si lo hay): {nombre: {value, min, max, step, label}}."""
    data = _safe_load_yaml(_PARAM.sub("0", text))
    out = {}
    for name, p in (data.get("params") or {}).items():
        p = p if isinstance(p, dict) else {"value": p}
        value = p["value"]
        default_max = max(10, 2 * value) if isinstance(value, (int, float)) else 10
        out[name] = {
            "value": value,
            "min": p.get("min", 0),
            "max": p.get("max", default_max),
            "step": p.get("step", 1),
            "label": p.get("label", name),
        }
    return out


def _substitute(text: str, values: dict) -> str:
    def repl(m):
        if m.group(1) not in values:
            raise ValueError(f"Parámetro desconocido: ${{{m.group(1)}}} (defínelo en 'params:')")
        return str(values[m.group(1)])
    return _PARAM.sub(repl, text)


# ----------------------------------------------------------- parse ---
def parse_text(text: str, params: dict | None = None, seed: int | None = None) -> PSystem:
    """`params` sobrescribe valores por defecto de params; `seed` sobrescribe la del YAML."""
    declared = read_params(text)
    values = {n: p["value"] for n, p in declared.items()}
    for n, v in (params or {}).items():
        if n not in declared:
            raise ValueError(f"Parámetro desconocido: '{n}'")
        values[n] = v
    raw = _safe_load_yaml(_substitute(text, values))
    return parse_dict(raw, seed=seed)


def parse_dict(data: dict, seed: int | None = None) -> PSystem:
    """Parsea un dict ya cargado (útil también sin PyYAML o en pruebas programáticas)."""
    warnings: list[str] = []
    data = _normalize_typos(data, warnings)
    for w in warnings:
        logger.warning(w)

    if not data or "system" not in data:
        raise ValueError("El YAML debe empezar con la clave 'system:'")
    sd = data["system"]

    seed = seed if seed is not None else sd.get("seed")
    if seed is None:
        seed = random.SystemRandom().randrange(2 ** 31)

    mode = sd.get("mode", "roulette")
    if mode not in ("roulette", "ipp_rp"):
        raise ValueError(f"system.mode debe ser 'roulette' o 'ipp_rp' (no '{mode}')")

    # 1) tipos ---------------------------------------------------------
    types: dict[str, _TypeDef] = {}
    for tname, td in (sd.get("types") or {}).items():
        td = td or {}
        tn = _name(tname)
        types[tn] = _TypeDef(
            tn,
            _objects(td.get("objects")),
            _charge(td.get("charge", 0)),
            [_name(c) for c in td.get("children") or []],
            td.get("rules") or {},
        )
    for t in types.values():
        for c in t.children:
            if c not in types:
                raise ValueError(f"El tipo '{t.name}' tiene un hijo de tipo desconocido: '{c}'")

    # 2) membranas -----------------------------------------------------
    membranes, parent_of, own_rules = {}, {}, {}
    for md in sd.get("membranes") or []:
        name = _name(md["name"])
        _add(membranes, Membrane(name, None, _objects(md.get("objects")), charge=_charge(md.get("charge", 0))))
        parent_of[name] = md.get("parent")
        own_rules[name] = md.get("rules") or {}

    rng = random.Random(seed)
    vary_on = bool(sd.get("variability", False))
    for pd in sd.get("population") or []:
        ttype = _name(pd["type"])
        if ttype not in types:
            raise ValueError(f"population: tipo desconocido '{ttype}'")
        prefix = pd.get("prefix", ttype + "_")
        for i in range(1, pd.get("count", 1) + 1):
            _instantiate(
                types, ttype, f"{prefix}{i}", pd["parent"],
                membranes, parent_of, pd.get("variability") if vary_on else None, rng,
            )

    # 3) estructura y vecindad -------------------------------------------
    for name, parent_name in parent_of.items():
        if parent_name is not None:
            parent = _get(membranes, parent_name, f"padre de '{name}'")
            membranes[name].parent = parent
            parent.children.append(membranes[name])
    skins = [m for m in membranes.values() if m.parent is None]
    if len(skins) != 1:
        raise ValueError(f"Debe haber exactamente 1 membrana sin 'parent' (el medio); hay {len(skins)}")
    for m in membranes.values():
        _check_reaches_skin(m, len(membranes))
    nb = sd.get("neighborhood")
    if nb:
        _build_neighborhood(nb, membranes, set(types))

    # 4) reglas --------------------------------------------------------
    names = set(membranes)
    type_names = set(types)
    for t in types.values():
        t.rules = [_parse_rule(rn, rd, type_names, names) for rn, rd in t.raw_rules.items()]
    for m in membranes.values():
        if m.type is not None:
            m.rules = types[m.type].rules
        else:
            m.rules = [_parse_rule(rn, rd, type_names, names) for rn, rd in own_rules[m.name].items()]

    # Filtrado EPP (probabilidad poblacional por regla, aplicado una vez al inicio — X02)
    epp_rng = random.Random((seed ^ 0x5A5A5A5A) & 0x7FFFFFFF)
    for m in membranes.values():
        if any(r.epp < 1.0 for r in m.rules):
            m.rules = [r for r in m.rules if r.epp >= 1.0 or epp_rng.random() < r.epp]

    type_templates = {
        tn: {"objects": dict(t.objects), "charge": t.charge, "children": list(t.children)}
        for tn, t in types.items()
    }
    type_rules = {tn: list(t.rules) for tn, t in types.items()}

    return PSystem(
        sd.get("name", "sin_nombre"),
        membranes,
        max_steps=sd.get("max_steps", 50),
        seed=seed,
        neighborhood=bool(nb),
        mode=mode,
        dt_min=float(sd.get("dt_min", 10.0)),
        warmup_steps=int(sd.get("warmup_steps", 0)),
        globals_cfg=sd.get("globals") or {},
        type_templates=type_templates,
        type_rules=type_rules,
    )


# ------------------------------------------------------ población ---
def _sample_variability(base_val: int, spec, rng: random.Random) -> int:
    if isinstance(spec, list) and len(spec) == 2:
        return int(rng.randint(int(spec[0]), int(spec[1])))
    if isinstance(spec, dict):
        dist = spec.get("dist", "uniform")
        if dist == "lognormal":
            mean = float(spec.get("mean", max(1, base_val)))
            cv = float(spec.get("cv", 0.30))
            if mean <= 0 or cv <= 0:
                return int(round(mean))
            sigma2 = math.log(1.0 + cv * cv)
            mu = math.log(mean) - 0.5 * sigma2
            return max(0, int(round(rng.lognormvariate(mu, math.sqrt(sigma2)))))
        if dist == "uniform":
            return int(rng.randint(int(spec["min"]), int(spec["max"])))
    raise ValueError(f"Especificación de variabilidad no válida: {spec}")


def _instantiate(types, tname, name, parent_name, membranes, parent_of, vary, rng):
    t = types[tname]
    objects, charge = Counter(t.objects), t.charge
    vary = vary or {}
    for obj, spec in (vary.get("objects") or {}).items():
        oname = _name(obj)
        objects[oname] = _sample_variability(objects[oname], spec, rng)
    if "charge" in vary:
        lo, hi = vary["charge"]
        charge = _charge(rng.randint(int(lo), int(hi)))
    _add(membranes, Membrane(name, tname, +objects, charge=charge))
    parent_of[name] = parent_name
    child_vary = vary.get("children") or {}
    for child_type in t.children:
        _instantiate(
            types, child_type, f"{name}_{child_type}", name,
            membranes, parent_of, child_vary.get(child_type), rng,
        )


# ------------------------------------------------------- vecindad ---
def _build_neighborhood(nb, membranes, type_names):
    tname, parent_name = nb["type"], nb.get("parent")
    if tname not in type_names:
        raise ValueError(f"neighborhood: tipo desconocido '{tname}'")
    cells = [
        m for m in membranes.values()
        if m.type == tname and (parent_name is None or (m.parent and m.parent.name == parent_name))
    ]
    grid = nb.get("grid")
    if grid:
        cols, diagonals = grid["cols"], bool(grid.get("diagonals", False))
        at = {}
        for i, m in enumerate(cells):
            m.pos = (i % cols, i // cols)
            at[m.pos] = m
        steps = [(1, 0), (0, 1)] + ([(1, 1), (-1, 1)] if diagonals else [])
        for (c, r), m in at.items():
            for dc, dr in steps:
                if (c + dc, r + dr) in at:
                    link(m, at[(c + dc, r + dr)])
    for a, b in nb.get("links") or []:
        link(_get(membranes, a, "neighborhood.links"), _get(membranes, b, "neighborhood.links"))


# --------------------------------------------------------- reglas ---
def _parse_item(d: dict, ok, default_at: str = "self") -> Item:
    role = d.get("role", "consume")
    if role not in ("consume", "catalyst_d", "catalyst_p"):
        raise ValueError(f"Item.role debe ser consume, catalyst_d o catalyst_p (no '{role}')")
    return Item(_name(d["object"]), int(d.get("number", 1)), ok(d.get("at", d.get("target", default_at))), role)


def _parse_rule(name, rd, type_names, membrane_names) -> Rule:
    partner = _parse_partner(rd.get("partner"), type_names, name)
    has_created = "creates" in rd and rd["creates"] is not None
    ok = lambda ref: _checked(ref, name, type_names, membrane_names, partner is not None, has_created)

    creates = None
    if has_created:
        cr = rd["creates"]
        if cr.get("type") not in type_names:
            raise ValueError(f"Regla '{name}': creates.type desconocido '{cr.get('type')}'")
        creates = CreateMembrane(
            type=_name(cr["type"]),
            parent=ok(cr.get("parent", "partner")),
            name_prefix=str(cr.get("name_prefix", "")),
            objects={_name(k): int(v) for k, v in (cr.get("objects") or {}).items()},
            charge=_charge(cr.get("charge", 0)),
            alias=str(cr.get("alias", "created")),
        )

    inputs = [_parse_item(i, ok) for i in rd.get("input") or []]
    outputs = [_parse_item(i, ok) for i in rd.get("output") or []]
    engulf = Engulf(ok(rd["engulf"]["cell"]), ok(rd["engulf"]["into"])) if rd.get("engulf") else None

    contact = None
    if rd.get("contact"):
        ct = rd["contact"]
        act = ct.get("action", "contact")
        if act not in ("contact", "uncontact"):
            raise ValueError(f"Regla '{name}': contact.action debe ser contact o uncontact (no '{act}')")
        contact = ContactAction(act, ok(ct.get("a", "self")), ok(ct.get("b", "partner")))

    divide = None
    if rd.get("divide"):
        dv = rd["divide"]
        divide = DivideAction(
            target=ok(dv.get("target", "self")),
            into=ok(dv.get("into", "parent")),
            add_objects={_name(k): int(v) for k, v in (dv.get("add_objects") or {}).items()},
            remove_objects=[_name(x) for x in _as_list(dv.get("remove_objects"))],
        )

    dissolve = [ok(r) for r in _as_list(rd.get("dissolve"))]
    transfer_on_dissolve = ok(rd["transfer_on_dissolve"]) if rd.get("transfer_on_dissolve") else None

    set_charge = []
    for sc in _as_list(rd.get("set_charge")):
        to = sc["to"]
        if to not in (-1, 0, 1, "flip"):
            raise ValueError(f"Regla '{name}': set_charge.to debe ser -1, 0, 1 o flip (no '{to}')")
        set_charge.append(SetCharge(ok(sc["at"]), to))

    record = None
    if rd.get("record"):
        rec = rd["record"]
        record = Record(str(rec["event"]), ok(rec["cell"]), ok(rec["other"]) if "other" in rec else None)

    if not (inputs or outputs or creates or engulf or contact or divide or dissolve or set_charge or record):
        raise ValueError(
            f"La regla '{name}' no hace nada (necesita input, output, creates, engulf, contact, divide, dissolve, set_charge o record)"
        )

    weight = float(rd.get("weight", 1.0))
    delay = rd.get("delay", 0)
    if weight < 0:
        raise ValueError(f"Regla '{name}': weight no puede ser negativo")
    if not isinstance(delay, int) or delay < 0:
        raise ValueError(f"Regla '{name}': delay debe ser un entero >= 0")

    ipp = float(rd["ipp"]) if rd.get("ipp") is not None else None
    rp = float(rd["rp"]) if rd.get("rp") is not None else None
    if rp is None and rd.get("probability") is not None:
        rp = float(rd["probability"])
    if ipp is not None and not (0.0 <= ipp <= 1.0):
        raise ValueError(f"Regla '{name}': ipp debe estar en [0, 1]")
    if rp is not None and not (0.0 <= rp <= 1.0):
        raise ValueError(f"Regla '{name}': rp/probability debe estar en [0, 1]")

    cd = rd.get("condition") or {}
    needs = []
    for nd in _as_list(cd.get("needs")):
        at = nd.get("at", nd.get("membrane", "self"))
        default_min = 0 if "max" in nd else 1
        needs.append(Need(ok(at), _name(nd["object"]), nd.get("min", nd.get("number", default_min)), nd.get("max")))
    charge = [ChargeCheck(ok(c["at"]), [_charge(v) for v in _as_list(c["is"])]) for c in _as_list(cd.get("charge"))]
    only_objects = {ok(k): [_name(x) for x in _as_list(v)] for k, v in (cd.get("only_objects") or {}).items()}
    condition = Condition(
        from_step=cd.get("from_step", 1),
        until_step=cd.get("until_step"),
        needs=needs,
        charge=charge,
        free=bool(cd.get("free", False)),
        empty=[ok(r) for r in _as_list(cd.get("empty"))],
        no_partner=bool(cd.get("no_partner", False)),
        only_objects=only_objects,
        expr=cd.get("expr"),
        sustained_ticks=int(cd.get("sustained_ticks", 0)),
    )

    return Rule(
        name=name,
        inputs=inputs,
        outputs=outputs,
        creates=creates,
        engulf=engulf,
        contact=contact,
        divide=divide,
        dissolve=dissolve,
        transfer_on_dissolve=transfer_on_dissolve,
        set_charge=set_charge,
        record=record,
        partner=partner,
        condition=condition,
        weight=weight,
        delay=delay,
        ipp=ipp,
        ipp_expr=rd.get("ipp_expr"),
        rp=rp,
        rp_expr=rd.get("rp_expr"),
        rpi=float(rd.get("rpi", 1.0)),
        epp=float(rd.get("epp", 1.0)),
        once_per_membrane=bool(rd.get("once_per_membrane", False)),
        once_per_step=bool(rd.get("once_per_step", False)),
        level=str(rd.get("level", "N1")),
        module=str(rd.get("module", "")),
        description=str(rd.get("description", "")),
        enabled=bool(rd.get("enabled", True)),
    )


def _parse_partner(p, type_names, rule_name):
    if p is None:
        return None
    spec = {"type": p} if isinstance(p, str) else dict(p)
    if spec.get("type") not in type_names:
        raise ValueError(f"Regla '{rule_name}': partner de tipo desconocido '{spec.get('type')}'")
    via = spec.get("via", "siblings")
    if via not in ("siblings", "neighbors", "active_partner"):
        raise ValueError(f"Regla '{rule_name}': partner.via debe ser siblings, neighbors o active_partner (no '{via}')")
    cw = spec.get("charge_weight")
    if cw is not None:
        cw = {_charge(k): float(v) for k, v in cw.items()}
    return Partner(spec["type"], via, cw)


def _checked(ref, rule_name, type_names, membrane_names, has_partner, has_created=False):
    try:
        check_ref(ref, type_names, membrane_names, has_partner, has_created)
    except ValueError as e:
        raise ValueError(f"Regla '{rule_name}': {e}") from None
    return ref


# ------------------------------------------------------ utilidades ---
def _objects(d) -> Counter:
    return Counter({_name(o): int(n) for o, n in (d or {}).items() if n})


def _charge(v) -> int:
    if v not in (-1, 0, 1) or isinstance(v, bool):
        raise ValueError(f"La carga debe ser -1, 0 o 1 (no '{v}')")
    return int(v)


def _as_list(x) -> list:
    return [] if x is None else (x if isinstance(x, list) else [x])


def _name(x) -> str:
    if isinstance(x, bool):
        raise ValueError("Un nombre se leyó como True/False (¿usaste y, n, yes, no, on u off?). "
                         "Ponlo entre comillas, por ejemplo: 'n'")
    return str(x)


def _add(membranes, m):
    if m.name in membranes:
        raise ValueError(f"Membrana repetida: '{m.name}'")
    membranes[m.name] = m


def _get(membranes, name, where):
    if name not in membranes:
        raise ValueError(f"Membrana desconocida '{name}' en {where}")
    return membranes[name]


def _check_reaches_skin(membrane, total):
    for _ in range(total):
        if membrane.parent is None:
            return
        membrane = membrane.parent
    raise ValueError("Hay un ciclo en los 'parent' de las membranas")
