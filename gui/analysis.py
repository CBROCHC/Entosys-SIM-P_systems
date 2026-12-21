"""analysis.py - Tablas, grafos DOT y comparaciones científicas a partir de una grabación."""
from __future__ import annotations

import pandas as pd


# ----------------------------------------------------------- membranas ---
def _path(parents: dict, name: str) -> str:
    parts = [name]
    cur = parents.get(name)
    while cur is not None:
        parts.append(cur)
        cur = parents.get(cur)
    return " / ".join(reversed(parts))


def membranes_table(rec: dict, t: int) -> pd.DataFrame:
    """Una fila por membrana viva en el paso `t`, con su jerarquía, metadatos y objetos."""
    f = rec["frames"][t]
    parents = f["parents"]
    meta_all = f.get("cell_meta", {})
    rows = []
    for name in sorted(parents):
        objs = f["objects"].get(name, {})
        meta = meta_all.get(name, {})
        p = _path(parents, name)
        rows.append({
            "membrana": name,
            "tipo": rec["membranes"].get(name, {}).get("type") or "Skin/Env",
            "padre": parents[name] or "—",
            "profundidad": p.count(" / "),
            "ruta": p,
            "estado": meta.get("state", "—"),
            "rol": meta.get("role", "—"),
            "carga": f.get("charges", {}).get(name, 0),
            "pMLC2_tot": meta.get("pmlc2", objs.get("pMLC2", 0)),
            "total_obj": int(sum(objs.values())),
            "objetos": ", ".join(f"{k}={v}" for k, v in sorted(objs.items())) or "—",
        })
    return pd.DataFrame(rows)


def position_history(rec: dict, name: str) -> pd.DataFrame:
    """Pasos donde cambia el padre (o existencia) de una membrana."""
    rows, prev = [], object()
    for f in rec["frames"]:
        cur = f["parents"].get(name, "(no existe)")
        if cur != prev:
            rows.append({
                "paso": f["t"],
                "t_h": f.get("t_h", round(f["t"] * rec.get("dt_min", 10.0) / 60.0, 2)),
                "padre": cur if cur is not None else "(raíz)",
            })
            prev = cur
    return pd.DataFrame(rows, columns=["paso", "t_h", "padre"])


def invariants_table(rec: dict) -> pd.DataFrame:
    """Auditoría de conservación exacta en el último paso (si `cell_meta.inv` existe)."""
    if not rec.get("frames"):
        return pd.DataFrame(columns=["celula", "pool", "actual", "esperado", "ok"])
    f = rec["frames"][-1]
    rows = []
    for cname, meta in sorted(f.get("cell_meta", {}).items()):
        inv = meta.get("inv")
        if not inv:
            continue
        for pool, vals in inv.items():
            cur, exp = vals[0], vals[1]
            rows.append({"celula": cname, "pool": pool, "actual": cur, "esperado": exp, "ok": cur == exp})
    return pd.DataFrame(rows, columns=["celula", "pool", "actual", "esperado", "ok"])


# ------------------------------------------------------- eventos / reglas ---
def _fmt_items(items: list[dict], show_due: bool = False) -> str:
    return ", ".join(
        f"{x['n']} {x['obj']} @{x['at']}" + (f" (t{x['due']})" if show_due and "due" in x else "")
        for x in items
    )


def events_table(rec: dict) -> pd.DataFrame:
    rows = [
        {
            "paso": f["t"],
            "t_h": f.get("t_h", round(f["t"] * rec.get("dt_min", 10.0) / 60.0, 2)),
            "membrana": e["membrane"],
            "regla": e["rule"],
            "veces": e.get("times", 1),
            "consumio": _fmt_items(e.get("consumed", [])),
            "produjo": _fmt_items(e.get("produced", []), show_due=True),
            "companeros": ", ".join(e.get("partners", [])),
            "acciones": "; ".join(e.get("actions", [])),
        }
        for f in rec["frames"]
        for e in f.get("events", [])
    ]
    return pd.DataFrame(
        rows,
        columns=["paso", "t_h", "membrana", "regla", "veces", "consumio", "produjo", "companeros", "acciones"],
    )


def moves_table(rec: dict) -> pd.DataFrame:
    rows, frames = [], rec["frames"]
    for prev, cur in zip(frames, frames[1:]):
        for name, old in prev["parents"].items():
            new = cur["parents"].get(name, "(disuelta)")
            if new != old:
                rows.append({
                    "paso": cur["t"],
                    "t_h": cur.get("t_h", round(cur["t"] * rec.get("dt_min", 10.0) / 60.0, 2)),
                    "membrana": name,
                    "desde": old or "(raíz)",
                    "hacia": new or "(raíz)",
                })
    return pd.DataFrame(rows, columns=["paso", "t_h", "membrana", "desde", "hacia"])


def rule_usage_table(rec: dict) -> pd.DataFrame:
    by_rule = {rid: {"veces": 0, "pasos": [], "membranas": set()} for rid in rec.get("rule_defs", {})}
    ids = {
        (m, rec["rule_defs"][rid]["name"]): rid
        for m, info in rec.get("membranes", {}).items()
        for rid in info.get("rules", [])
        if rid in rec.get("rule_defs", {})
    }
    for f in rec["frames"]:
        for e in f.get("events", []):
            rid = ids.get((e["membrane"], e["rule"]))
            if rid is None:
                continue
            u = by_rule[rid]
            u["veces"] += e.get("times", 1)
            u["pasos"].append(f["t"])
            u["membranas"].add(e["membrane"])
    rows = []
    for rid, d in rec.get("rule_defs", {}).items():
        u = by_rule[rid]
        rows.append({
            "tipo": d.get("owner", "—"),
            "regla": d["name"],
            "nivel": d.get("level", "N1"),
            "modulo": d.get("module", "—"),
            "peso": d.get("weight", 1),
            "retardo": d.get("delay", 0),
            "veces": u["veces"],
            "membranas_distintas": len(u["membranas"]),
            "primer_paso": min(u["pasos"]) if u["pasos"] else None,
            "ultimo_paso": max(u["pasos"]) if u["pasos"] else None,
            "condicion": d.get("cond") or "—",
            "regla_texto": d.get("text", ""),
        })
    return pd.DataFrame(rows)


def membrane_rules_table(rec: dict, name: str) -> pd.DataFrame:
    ev = events_table(rec)
    rows = []
    for rid in rec.get("membranes", {}).get(name, {}).get("rules", []):
        if rid not in rec.get("rule_defs", {}):
            continue
        d = rec["rule_defs"][rid]
        sub = ev[(ev.membrana == name) & (ev.regla == d["name"])] if len(ev) else ev
        rows.append({
            "regla": d["name"],
            "nivel": d.get("level", "N1"),
            "peso": d.get("weight", 1),
            "retardo": d.get("delay", 0),
            "veces": int(sub.veces.sum()) if len(sub) else 0,
            "primer_paso": int(sub.paso.min()) if len(sub) else None,
            "condicion": d.get("cond") or "—",
        })
    return pd.DataFrame(rows, columns=["regla", "nivel", "peso", "retardo", "veces", "primer_paso", "condicion"])


# ------------------------------------------------------------ resultados ---
def fates_table(rec: dict) -> pd.DataFrame:
    rows = [
        {
            "paso": f["t"],
            "t_h": f.get("t_h", round(f["t"] * rec.get("dt_min", 10.0) / 60.0, 2)),
            "suceso": x["event"],
            "celula": x["cell"],
            "con": x.get("other") or "—",
        }
        for f in rec["frames"]
        for x in f.get("fates", [])
    ]
    return pd.DataFrame(rows, columns=["paso", "t_h", "suceso", "celula", "con"])


def fates_by_cell(rec: dict) -> pd.DataFrame:
    fa = fates_table(rec)
    if fa.empty:
        return pd.DataFrame(columns=["celula", "n_sucesos", "secuencia"])
    rows = []
    for cell, sub in fa.groupby("celula", sort=False):
        rows.append({
            "celula": cell,
            "n_sucesos": len(sub),
            "secuencia": " → ".join(f"{r.suceso} (t{r.paso}, {r.t_h}h)" for r in sub.itertuples()),
        })
    return pd.DataFrame(rows, columns=["celula", "n_sucesos", "secuencia"])


# ------------------------------------------------------- mapa de reglas ---
def _q(text: str) -> str:
    return '"' + str(text).replace('"', "'") + '"'


def dependency_dot(rec: dict, owners: list[str] | None = None) -> str:
    defs = {
        rid: d for rid, d in rec.get("rule_defs", {}).items()
        if (owners is None or d.get("owner") in owners) and "io" in d
    }
    lines = [
        "digraph G {",
        "rankdir=LR; compound=true;",
        'node [fontname="Helvetica", fontsize=11]; edge [fontname="Helvetica", fontsize=9];',
    ]
    objs: dict[tuple[str, str], str] = {}
    for rid, d in defs.items():
        for key in ("inputs", "outputs", "gates"):
            for it in d["io"].get(key, []):
                objs.setdefault((it["loc"], it["obj"]), f"o_{len(objs)}")
    for loc in sorted({k[0] for k in objs}):
        cl = _q("cluster_" + loc)
        lb = _q(loc)
        lines.append(f"subgraph {cl} {{ label={lb}; style=rounded; color=\"#94a3b8\";")
        lines += [
            f'{nid} [label={_q(o)}, shape=ellipse, style=filled, fillcolor="#dbeafe"];'
            for (l, o), nid in objs.items() if l == loc
        ]
        lines.append("}")
    lvl_colors = {"N1": "#fef3c7", "N2": "#fde68a", "N3": "#e0e7ff"}
    for rid, d in defs.items():
        lvl = d.get("level", "N1")
        owner = d.get("owner", "")
        rname = d["name"]
        w = d.get("weight", 1)
        dl = d.get("delay", 0)
        label = f"{owner}.{rname} [{lvl}]\nw={w} delay={dl}"
        label += "".join("\n" + a for a in d["io"].get("acts", []))
        fill = lvl_colors.get(lvl, "#fef3c7")
        lines.append(f'{rid} [label={_q(label)}, shape=box, style="rounded,filled", fillcolor="{fill}"];')
        for it in d["io"].get("inputs", []):
            nl = _q(it["n"] if it["n"] > 1 else "")
            lines.append(f'{objs[(it["loc"], it["obj"])]} -> {rid} [label={nl}];')
        for it in d["io"].get("outputs", []):
            nl = _q(it["n"] if it["n"] > 1 else "")
            lines.append(f'{rid} -> {objs[(it["loc"], it["obj"])]} [label={nl}, color="#15803d"];')
        for it in d["io"].get("gates", []):
            rng = f"≥{it['min']}" + (f" ≤{it['max']}" if it.get("max") is not None else "")
            lines.append(f'{objs[(it["loc"], it["obj"])]} -> {rid} [style=dashed, color="#6b7280", label={_q(rng)}];')
    lines.append("}")
    return "\n".join(lines)


def rule_warnings(rec: dict) -> pd.DataFrame:
    if not rec.get("rule_defs") or not rec.get("frames"):
        return pd.DataFrame(columns=["aviso", "regla", "detalle"])
    frame0 = rec["frames"][0]
    initial = {
        ((rec["membranes"].get(m, {}).get("type") or m), o)
        for m, objs in frame0.get("objects", {}).items()
        for o in objs
    }
    produced = {
        (i["loc"], i["obj"])
        for d in rec["rule_defs"].values()
        for i in d.get("io", {}).get("outputs", [])
    }
    used = {
        (i["loc"], i["obj"])
        for d in rec["rule_defs"].values()
        for i in d.get("io", {}).get("inputs", []) + d.get("io", {}).get("gates", [])
    }
    rows = []
    for d in rec["rule_defs"].values():
        io = d.get("io", {})
        for it in io.get("inputs", []) + [g for g in io.get("gates", []) if g.get("min", 0) >= 1]:
            if (it["loc"], it["obj"]) not in initial | produced:
                rows.append({
                    "aviso": "objeto inexistente",
                    "regla": f"{d.get('owner', '')}.{d['name']}",
                    "detalle": f"exige {it['obj']} en {it['loc']}, pero nunca existe ni se produce",
                })
    for loc, obj in sorted(produced - used):
        rows.append({
            "aviso": "producto sin uso",
            "regla": "",
            "detalle": f"{obj} en {loc} se produce pero ninguna regla lo usa",
        })
    usage = rule_usage_table(rec)
    if not usage.empty:
        for r in usage[usage.veces == 0].itertuples():
            rows.append({
                "aviso": "regla nunca aplicada",
                "regla": f"{r.tipo}.{r.regla}",
                "detalle": "no se aplicó en esta simulación (ver pestaña Explicar)",
            })
    return pd.DataFrame(rows, columns=["aviso", "regla", "detalle"])


# ----------------------------------------- catálogo científico v2/v3 ---
def catalog_table() -> pd.DataFrame:
    from psystem.rules_catalog import RULES_CATALOG
    return pd.DataFrame([
        {
            "id": r.id,
            "modulo": r.module,
            "nivel": r.level,
            "compartimento": r.compartment,
            "tipo": r.kind,
            "lhs": r.lhs,
            "rhs": r.rhs,
            "parametro": r.param,
            "conserva": ", ".join(r.conserves) if r.conserves else "—",
            "nota": r.note,
        }
        for r in RULES_CATALOG
    ])


def observables_table() -> pd.DataFrame:
    from psystem.rules_catalog import OBSERVABLES
    return pd.DataFrame(OBSERVABLES)


def causal_graph_table() -> pd.DataFrame:
    from psystem.rules_catalog import CAUSAL_GRAPH
    return pd.DataFrame(CAUSAL_GRAPH, columns=["id", "origen", "destino", "signo_regla"])


def causal_graph_dot() -> str:
    from psystem.rules_catalog import CAUSAL_GRAPH
    lines = [
        "digraph Causal {",
        "rankdir=LR;",
        'node [shape=box, style="rounded,filled", fillcolor="#eef2ff", fontname="Helvetica", fontsize=10];',
        'edge [fontname="Helvetica", fontsize=8];',
    ]
    for eid, src, dst, sign in CAUSAL_GRAPH:
        color = "#dc2626" if sign.strip().startswith("-") else "#059669"
        lbl = _q(eid + " " + sign)
        lines.append(f'{_q(src)} -> {_q(dst)} [label={lbl}, color="{color}"];')
    lines.append("}")
    return "\n".join(lines)
