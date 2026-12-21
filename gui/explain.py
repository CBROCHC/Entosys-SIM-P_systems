"""explain.py - Reconstruye el estado al inicio de un paso `t` y explica cada regla.

Funciona de forma exacta con grabaciones del motor simbólico (YAML embebido + semilla).
Si la grabación proviene del motor rápido vectorizado (`mode="fast"`), devuelve un aviso
explicativo y los datos disponibles del snapshot en lugar de lanzar una excepción.
"""
from __future__ import annotations

from psystem import Simulator, parse_text


def _rebuild_sim(rec: dict, step: int) -> Simulator:
    sim = Simulator(parse_text(rec["yaml"], rec.get("params"), rec.get("seed")))
    sim.run(step - 1)
    return sim


def explain_at(rec: dict, step: int, membrane_name: str, rule_name: str) -> dict:
    """Devuelve {supported, checks, options, applied_times, weight, delay, rule_text, rp_expr, note}."""
    if not rec.get("yaml"):
        frame = rec["frames"][step] if 0 <= step < len(rec["frames"]) else {}
        evs = [e for e in frame.get("events", []) if e["membrane"] == membrane_name and e["rule"] == rule_name]
        rdef = next((d for d in rec.get("rule_defs", {}).values() if d["name"] == rule_name), {})
        return {
            "supported": False,
            "note": (
                "Esta grabación procede del motor rápido vectorizado (NumPy). "
                "La auditoría condición-por-condición exacta requiere ejecutar el modo Simbólico YAML."
            ),
            "checks": [],
            "options": [],
            "applied_times": sum(e.get("times", 1) for e in evs),
            "weight": rdef.get("weight", 1),
            "delay": rdef.get("delay", 0),
            "rp_expr": rdef.get("param", None),
            "rule_text": rdef.get("text", ""),
            "cond": rdef.get("cond", ""),
            "cell_meta": frame.get("cell_meta", {}).get(membrane_name, {}),
        }

    sim = _rebuild_sim(rec, step)
    mem = sim.system.membranes.get(membrane_name)
    if mem is None:
        return {
            "supported": True,
            "note": f"La membrana {membrane_name} aún no existía o ya se había disuelto al inicio del paso {step}.",
            "checks": [],
            "options": [],
            "applied_times": 0,
            "weight": 0,
            "delay": 0,
            "rp_expr": None,
            "rule_text": "",
        }
    rule = next((r for r in mem.rules if r.name == rule_name), None)
    if rule is None:
        return {
            "supported": True,
            "note": f"La regla {rule_name} no pertenece a {membrane_name}.",
            "checks": [],
            "options": [],
            "applied_times": 0,
            "weight": 0,
            "delay": 0,
            "rp_expr": None,
            "rule_text": "",
        }

    frame = rec["frames"][step] if step < len(rec["frames"]) else {"events": []}
    evs = [e for e in frame["events"] if e["membrane"] == membrane_name and e["rule"] == rule_name]
    rdef = next((d for d in rec.get("rule_defs", {}).values() if d["name"] == rule_name), {})
    return {
        "supported": True,
        "note": "",
        "checks": sim.explain(mem, rule),
        "options": sim.options(mem),
        "applied_times": sum(e.get("times", 1) for e in evs),
        "weight": rule.weight,
        "delay": rule.delay,
        "rp_expr": getattr(rule, "rp_expr", None),
        "rule_text": rdef.get("text", ""),
        "cond": rdef.get("cond", ""),
    }
