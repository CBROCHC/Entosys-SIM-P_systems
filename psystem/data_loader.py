"""data_loader.py - Carga y análisis estadístico de los cuatro datasets D1-D4 del experto."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

DEFAULT_DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def wilson_ci(k: float, n: float, z: float = 1.95996398454) -> tuple[float, float]:
    """Intervalo de confianza de Wilson al 95% (en proporción 0..1)."""
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def load_datasets(data_dir: str | Path | None = None) -> dict:
    d = Path(data_dir) if data_dir else DEFAULT_DATA_DIR
    out = {
        "D1": pd.read_csv(d / "D1_narciclasine_dose.csv"),
        "D2": pd.read_csv(d / "D2_y27632_epistasis.csv"),
        "D3": pd.read_csv(d / "D3_pmlc2_kinetics.csv"),
        "D4": pd.read_csv(d / "D4_inner_cell_fates.csv"),
    }
    tgt_path = d / "calibration_targets.json"
    if tgt_path.exists():
        out["targets"] = json.loads(tgt_path.read_text(encoding="utf-8"))
    return out


def summarize_d1(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in df.iterrows():
        vals = np.array([r["rep1_pct"], r["rep2_pct"], r["rep3_pct"]], dtype=float)
        rows.append({
            "condition": r["condition"],
            "dose_uM": float(r["dose_uM"]),
            "mean_pct": float(vals.mean()),
            "sd_pct": float(vals.std(ddof=1)),
            "sem_pct": float(vals.std(ddof=1) / math.sqrt(len(vals))),
            "total_cells": int(r["total_cells_analysed"]),
        })
    return pd.DataFrame(rows)


def fit_d1_emax(df: pd.DataFrame) -> dict:
    """Ajuste Emax / Hill sobre las réplicas D1: E = E0 + (Emax - E0) * c^n / (EC50^n + c^n)."""
    xs, ys = [], []
    for _, r in df.iterrows():
        for col in ("rep1_pct", "rep2_pct", "rep3_pct"):
            xs.append(float(r["dose_uM"]))
            ys.append(float(r[col]))
    x, y = np.array(xs), np.array(ys)

    def emax(c, e0, em, ec50):
        return e0 + (em - e0) * c / (ec50 + c)

    popt, _ = optimize.curve_fit(emax, x, y, p0=[1.8, 15.0, 0.12], bounds=([0, 0, 1e-4], [10, 50, 10]))
    pred = emax(x, *popt)
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return {"E0": float(popt[0]), "Emax": float(popt[1]), "EC50_uM": float(popt[2]), "R2": 1.0 - ss_res / max(ss_tot, 1e-12)}


def summarize_d2(df: pd.DataFrame) -> dict:
    rows = []
    reps = {}
    for _, r in df.iterrows():
        vals = np.array([r["rep1_pct"], r["rep2_pct"], r["rep3_pct"]], dtype=float)
        reps[r["condition"]] = vals
        rows.append({
            "condition": r["condition"],
            "narc_uM": float(r["narc_uM"]),
            "y27632": int(r["y27632"]),
            "mean_pct": float(vals.mean()),
            "sd_pct": float(vals.std(ddof=1)),
            "total_cells": int(r["total_cells_analysed"]),
        })
    sdf = pd.DataFrame(rows)
    veh = reps["Veh"].mean()
    narc = reps["Narciclasine"].mean()
    y27 = reps["Y27632"].mean()
    combo = reps["Combo"].mean()
    t_ny = stats.ttest_ind(reps["Narciclasine"], reps["Combo"], equal_var=False)
    t_vy = stats.ttest_ind(reps["Veh"], reps["Y27632"], equal_var=False)
    return {
        "table": sdf,
        "y27_vs_veh_pct_change": float(100.0 * (y27 - veh) / veh),
        "combo_vs_narc_pct_change": float(100.0 * (combo - narc) / narc),
        "p_narc_vs_combo_welch": float(t_ny.pvalue),
        "p_veh_vs_y27_welch": float(t_vy.pvalue),
        "epistatic_interaction_pp": float((combo - veh) - ((narc - veh) + (y27 - veh))),
    }


def summarize_d3(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in df.iterrows():
        vals = np.array([r["rep1_pct"], r["rep2_pct"], r["rep3_pct"], r["rep4_pct"]], dtype=float)
        rows.append({
            "label": r["label"],
            "time_h": float(r["time_h"]),
            "mean_pct": float(vals.mean()),
            "sd_pct": float(vals.std(ddof=1)),
            "cv": float(vals.std(ddof=1) / vals.mean()),
        })
    return pd.DataFrame(rows)


def summarize_d4(df: pd.DataFrame) -> dict:
    cols = ["release_cnt_rec", "division_cnt_rec", "death_cnt_rec", "no_change_cnt_rec"]
    labels = ["Release", "Division", "Death", "NoChange"]
    pooled = {lab: int(df[c].sum()) for lab, c in zip(labels, cols)}
    total = sum(pooled.values())

    by_cond = {}
    for cond in ("Veh", "Narciclasine"):
        sub = df[df["condition"] == cond]
        cnts = {lab: int(sub[c].sum()) for lab, c in zip(labels, cols)}
        n_c = sum(cnts.values())
        by_cond[cond] = {"counts": cnts, "n": n_c, "pct": {k: 100.0 * v / n_c for k, v in cnts.items()}}

    fisher_p = {}
    for lab in labels:
        v_k = by_cond["Veh"]["counts"][lab]
        v_o = by_cond["Veh"]["n"] - v_k
        n_k = by_cond["Narciclasine"]["counts"][lab]
        n_o = by_cond["Narciclasine"]["n"] - n_k
        _, p = stats.fisher_exact([[v_k, v_o], [n_k, n_o]])
        fisher_p[lab] = float(p)

    pooled_stats = []
    for lab in labels:
        k = pooled[lab]
        lo, hi = wilson_ci(k, total)
        pooled_stats.append({
            "fate": lab,
            "count": k,
            "total": total,
            "pct": 100.0 * k / total,
            "ci95_lo_pct": 100.0 * lo,
            "ci95_hi_pct": 100.0 * hi,
            "veh_pct": by_cond["Veh"]["pct"][lab],
            "narc_pct": by_cond["Narciclasine"]["pct"][lab],
            "fisher_p_veh_vs_narc": fisher_p[lab],
        })

    # Tasa exponencial estimada asumiendo 24 h de observación
    p_death = pooled["Death"] / total
    p_rel = pooled["Release"] / total
    p_div = pooled["Division"] / total
    p_no = max(1e-6, pooled["NoChange"] / total)
    h_tot = -math.log(p_no) / 24.0
    comp_sum = max(1e-9, p_death + p_rel + p_div)
    return {
        "pooled_table": pd.DataFrame(pooled_stats),
        "by_condition": by_cond,
        "total_inner": total,
        "hazard_total_per_h": h_tot,
        "hazard_death_per_h": h_tot * (p_death / comp_sum),
        "hazard_release_per_h": h_tot * (p_rel / comp_sum),
        "hazard_division_per_h": h_tot * (p_div / comp_sum),
        "min_fisher_p": min(fisher_p.values()),
    }
