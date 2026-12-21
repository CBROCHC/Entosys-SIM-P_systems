#!/usr/bin/env python3
"""Validacion completa de Entosys-SIM-P_systems_v2 contra D1-D4 (T1-T10)."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, stats

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from psystem.coherence import check_catalog_integrity
from psystem.data_loader import (
    fit_d1_emax,
    load_datasets,
    summarize_d1,
    summarize_d2,
    summarize_d3,
    summarize_d4,
    wilson_ci,
)
from psystem.fast_engine import run_replicates
from psystem.parameters import make_preset


def fit_sim_emax(doses: list[float], means: list[float]) -> dict:
    x = np.array(doses, dtype=float)
    y = np.array(means, dtype=float)

    def emax(c, e0, em, ec50):
        return e0 + (em - e0) * c / (ec50 + c)

    popt, _ = optimize.curve_fit(emax, x, y, p0=[1.8, 15.0, 0.12], bounds=([0, 0, 1e-4], [50, 100, 10]))
    pred = emax(x, *popt)
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return {"E0": float(popt[0]), "Emax": float(popt[1]), "EC50_uM": float(popt[2]), "R2": 1.0 - ss_res / max(ss_tot, 1e-12)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Valida Entosys-SIM-P_systems_v2 contra D1-D4.")
    parser.add_argument("--n-cells", type=int, default=800)
    parser.add_argument("--n-replicates", type=int, default=20)
    parser.add_argument("--seed", type=int, default=100)
    parser.add_argument("--params-json", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=str(ROOT / "validation_out"))
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    overrides = {}
    if args.params_json:
        overrides = json.loads(Path(args.params_json).read_text(encoding="utf-8"))

    coh = check_catalog_integrity()
    if not coh["ok"]:
        raise RuntimeError(f"Catalogo incoherente: {coh}")

    ds = load_datasets(ROOT / "data")
    targets = ds["targets"]
    d1_sum = summarize_d1(ds["D1"])
    d1_fit = fit_d1_emax(ds["D1"])
    d2_sum = summarize_d2(ds["D2"])
    d3_sum = summarize_d3(ds["D3"])
    d4_sum = summarize_d4(ds["D4"])

    veh_p = make_preset("baseline_veh", n_cells=args.n_cells, **overrides)
    res_veh = run_replicates(veh_p, n_replicates=args.n_replicates, base_seed=args.seed)
    ref_pmlc2 = res_veh["pmlc2_abs_t0"]

    cond_names = [
        "narc_0.1", "narc_0.5", "narc_1.0", "y27632", "combo",
        "H-b", "H-c", "M-N2", "M-N3", "Q2_washout_6h", "Q3_host_only",
    ]
    results = {"baseline_veh": res_veh}
    for name in cond_names:
        p = make_preset(name, n_cells=args.n_cells, **overrides)
        results[name] = run_replicates(p, n_replicates=args.n_replicates, veh_pmlc2_ref=ref_pmlc2, base_seed=args.seed)

    doses = [0.0, 0.1, 0.5, 1.0]
    sim_dose_means = [
        results["baseline_veh"]["entosis_mean"],
        results["narc_0.1"]["entosis_mean"],
        results["narc_0.5"]["entosis_mean"],
        results["narc_1.0"]["entosis_mean"],
    ]
    sim_fit = fit_sim_emax(doses, sim_dose_means)

    veh_m = results["baseline_veh"]["entosis_mean"]
    narc_m = results["narc_1.0"]["entosis_mean"]
    y27_m = results["y27632"]["entosis_mean"]
    cmb_m = results["combo"]["entosis_mean"]

    y27_pct_chg = 100.0 * (y27_m - veh_m) / max(veh_m, 1e-9)
    cmb_pct_chg = 100.0 * (cmb_m - narc_m) / max(narc_m, 1e-9)

    t7_h = [float(h) for h in targets["T7"]["times_h"]]
    t7_obs = np.array(targets["T7"]["means"], dtype=float)
    t7_ha = np.array([results["narc_1.0"]["pmlc2_at_mean"][h] for h in t7_h])
    t7_hb = np.array([results["H-b"]["pmlc2_at_mean"][h] for h in t7_h])
    t7_hc = np.array([results["H-c"]["pmlc2_at_mean"][h] for h in t7_h])
    rmse_ha = float(np.sqrt(np.mean((t7_ha - t7_obs) ** 2)))
    rmse_hb = float(np.sqrt(np.mean((t7_hb - t7_obs) ** 2)))
    rmse_hc = float(np.sqrt(np.mean((t7_hc - t7_obs) ** 2)))

    fates_order = ["Death", "Release", "Division", "NoChange"]
    v_cnt = results["baseline_veh"]["fates_counts"]
    n_cnt = results["narc_1.0"]["fates_counts"]
    v_tot = max(1, sum(v_cnt.values()))
    n_tot = max(1, sum(n_cnt.values()))
    fisher_ps = {}
    for fk in fates_order:
        _, pval = stats.fisher_exact([[v_cnt[fk], v_tot - v_cnt[fk]], [n_cnt[fk], n_tot - n_cnt[fk]]])
        fisher_ps[fk] = float(pval)

    pooled_cnt = {fk: v_cnt[fk] + n_cnt[fk] for fk in fates_order}
    pooled_tot = sum(pooled_cnt.values())
    t8_ci = {
        "Death": targets["T8"]["death_ci95"],
        "Release": targets["T8"]["release_ci95"],
        "Division": targets["T8"]["division_ci95"],
        "NoChange": targets["T8"]["no_change_ci95"],
    }
    t8_rows = []
    for fk in fates_order:
        lo, hi = wilson_ci(pooled_cnt[fk], max(1, pooled_tot))
        pct_n = results["narc_1.0"]["fates_pct"][fk]
        t8_rows.append({
            "fate": fk,
            "narc_pct": pct_n,
            "veh_pct": results["baseline_veh"]["fates_pct"][fk],
            "pooled_pct": 100.0 * pooled_cnt[fk] / max(1, pooled_tot),
            "sim_ci95": [100.0 * lo, 100.0 * hi],
            "exp_ci95": t8_ci[fk],
            "in_exp_ci95": (t8_ci[fk][0] <= pct_n <= t8_ci[fk][1]),
            "fisher_p_veh_vs_narc": fisher_ps[fk],
        })

    times_h = results["narc_1.0"]["times_h"]
    pm_curve = results["narc_1.0"]["pmlc2_rel_curve_mean"]
    ent_curve = results["narc_1.0"]["entosis_curve_mean"]
    idx_pm_half = int(np.argmax(pm_curve >= 150.0)) if np.any(pm_curve >= 150.0) else -1
    idx_ent_half = int(np.argmax(ent_curve >= 0.5 * ent_curve[-1])) if ent_curve[-1] > 0 else -1
    t_pm_rise = float(times_h[idx_pm_half]) if idx_pm_half >= 0 else float("nan")
    t_ent_half = float(times_h[idx_ent_half]) if idx_ent_half >= 0 else float("nan")
    causal_ok = bool(
        (not math.isnan(t_pm_rise))
        and (not math.isnan(t_ent_half))
        and (t_pm_rise < t_ent_half)
        and (y27_m < veh_m)
        and (cmb_m < narc_m)
    )

    rows_cond = []
    for cname, r in results.items():
        rows_cond.append({
            "condition": cname,
            "entosis_mean_pct": r["entosis_mean"],
            "entosis_sd_pct": r["entosis_sd"],
            "pmlc2_0h": r["pmlc2_at_mean"][0.0],
            "pmlc2_2h": r["pmlc2_at_mean"][2.0],
            "pmlc2_4h": r["pmlc2_at_mean"][4.0],
            "pmlc2_6h": r["pmlc2_at_mean"][6.0],
            "pmlc2_16h": r["pmlc2_at_mean"][16.0],
            "death_pct": r["fates_pct"]["Death"],
            "release_pct": r["fates_pct"]["Release"],
            "division_pct": r["fates_pct"]["Division"],
            "no_change_pct": r["fates_pct"]["NoChange"],
            "invariants_ok": r["invariants_ok"],
            "invariant_violations": r["invariant_violations"],
        })
    pd.DataFrame(rows_cond).to_csv(out_dir / "summary_conditions.csv", index=False)

    report = {
        "coherence_ok": coh["ok"],
        "n_cells": args.n_cells,
        "n_replicates": args.n_replicates,
        "d1_exp_fit": d1_fit,
        "d1_sim_fit": sim_fit,
        "d2_exp": {k: v for k, v in d2_sum.items() if k != "table"},
        "d2_sim": {
            "veh": veh_m,
            "y27632": y27_m,
            "narc_1.0": narc_m,
            "combo": cmb_m,
            "y27_vs_veh_pct_change": y27_pct_chg,
            "combo_vs_narc_pct_change": cmb_pct_chg,
        },
        "d3_rmse": {"H-a": rmse_ha, "H-b": rmse_hb, "H-c": rmse_hc},
        "d4_exp_min_fisher_p": d4_sum["min_fisher_p"],
        "d4_sim_rows": t8_rows,
        "t10_causal": {
            "t_pmlc2_150pct_h": t_pm_rise,
            "t_entosis_halfmax_h": t_ent_half,
            "ok": causal_ok,
        },
        "all_invariants_ok": all(r["invariants_ok"] for r in results.values()),
    }
    (out_dir / "validation_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    ax = axes[0, 0]
    ax.errorbar(d1_sum["dose_uM"], d1_sum["mean_pct"], yerr=d1_sum["sd_pct"], fmt="o-", label="D1 exp")
    sim_sds = [
        results["baseline_veh"]["entosis_sd"],
        results["narc_0.1"]["entosis_sd"],
        results["narc_0.5"]["entosis_sd"],
        results["narc_1.0"]["entosis_sd"],
    ]
    ax.errorbar(doses, sim_dose_means, yerr=sim_sds, fmt="s--", label="Sim v2")
    ax.set_title("D1: Dosis-respuesta Narciclasine (24 h)")
    ax.set_xlabel("Dosis (uM)")
    ax.set_ylabel("Entosis (%)")
    ax.legend()

    ax = axes[0, 1]
    labels_d2 = ["Veh", "Y27632", "Narc 1uM", "Combo"]
    exp_d2 = [
        float(d2_sum["table"].loc[d2_sum["table"]["condition"] == c, "mean_pct"].iloc[0])
        for c in ("Veh", "Y27632", "Narciclasine", "Combo")
    ]
    sim_d2 = [veh_m, y27_m, narc_m, cmb_m]
    xpos = np.arange(len(labels_d2))
    ax.bar(xpos - 0.18, exp_d2, width=0.35, label="D2 exp")
    ax.bar(xpos + 0.18, sim_d2, width=0.35, label="Sim v2")
    ax.set_xticks(xpos, labels_d2)
    ax.set_title("D2: Epistasis Y-27632")
    ax.set_ylabel("Entosis (%)")
    ax.legend()

    ax = axes[1, 0]
    ax.errorbar(d3_sum["time_h"], d3_sum["mean_pct"], yerr=d3_sum["sd_pct"], fmt="o", label="D3 exp")
    ax.plot(times_h, results["narc_1.0"]["pmlc2_rel_curve_mean"], label=f"H-a (RMSE={rmse_ha:.1f})")
    ax.plot(times_h, results["H-b"]["pmlc2_rel_curve_mean"], "--", label=f"H-b (RMSE={rmse_hb:.1f})")
    ax.plot(times_h, results["H-c"]["pmlc2_rel_curve_mean"], ":", label=f"H-c (RMSE={rmse_hc:.1f})")
    ax.set_title("D3: Cinetica pMLC2 relativa (Narc 1 uM)")
    ax.set_xlabel("Tiempo (h)")
    ax.set_ylabel("pMLC2 relativa (%)")
    ax.legend()

    ax = axes[1, 1]
    exp_f = [
        targets["T8"]["death_pct"],
        targets["T8"]["release_pct"],
        targets["T8"]["division_pct"],
        targets["T8"]["no_change_pct"],
    ]
    sim_f = [results["narc_1.0"]["fates_pct"][k] for k in fates_order]
    xp = np.arange(len(fates_order))
    ax.bar(xp - 0.18, exp_f, width=0.35, label="D4 exp (pool)")
    ax.bar(xp + 0.18, sim_f, width=0.35, label="Sim v2 (Narc 1uM)")
    ax.set_xticks(xp, fates_order)
    ax.set_title("D4: Destinos celula interna (24 h)")
    ax.set_ylabel("Porcentaje (%)")
    ax.legend()

    fig.tight_layout()
    fig.savefig(out_dir / "validacion_T1_T9.png", dpi=150)
    plt.close(fig)

    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
