"""app.py - Interfaz gráfica Streamlit v3 para Entosys-SIM (P-sistemas + D1–D4).

Arrancar con:
    streamlit run app.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from gui import Recorder, analysis, explain
from gui.viewer import build_html
from psystem import Simulator, parse_text, read_params
from psystem.coherence import check_catalog_integrity
from psystem.data_loader import (
    load_datasets,
    summarize_d1,
    summarize_d2,
    summarize_d3,
    summarize_d4,
)
from psystem.fast_engine import FastEntosisSimulator, run_replicates
from psystem.parameters import SimulationParams, make_preset
from psystem.rules_catalog import catalog_summary

ROOT = Path(__file__).parent
TEMPLATES_DIR = ROOT / "templates"
CALIB_PATH = ROOT / "calibrated_params_candidate.json"
REF_REPORT_PATH = ROOT / "validation_out" / "validation_report.json"

PRESETS = [
    "narc_1.0", "baseline_veh", "narc_0.1", "narc_0.5", "y27632", "combo",
    "H-a", "H-b", "H-c", "M-N1", "M-N2", "M-N3",
    "Q3_host_only", "Q2_washout_6h", "partial_y27_narc", "p190_kd", "rock1_kd", "full_n2_n3",
]

st.set_page_config(page_title="Entosys-SIM v3 — P-sistemas", layout="wide")


def show_html(html: str, height: int = 820) -> None:
    if hasattr(st, "iframe"):
        try:
            st.iframe(html, height=height, scrolling=False)
            return
        except TypeError:
            pass
    components.html(html, height=height, scrolling=False)


def _load_calibrated() -> dict:
    if CALIB_PATH.exists():
        return json.loads(CALIB_PATH.read_text(encoding="utf-8"))
    return {}


def _run_fast(preset_name: str, use_calib: bool, overrides: dict, n_cells: int, gui_max: int, seed: int) -> dict:
    kw = _load_calibrated() if use_calib else {}
    kw.update(overrides)
    kw["n_cells"] = int(n_cells)
    kw["seed"] = int(seed)
    p = make_preset(preset_name, **kw)
    veh_ref = None
    if p.narc_uM > 0 or p.y27632 > 0:
        veh_p = p.with_overrides(narc_uM=0.0, y27632=0.0)
        veh_ref = FastEntosisSimulator(veh_p, record_gui=False).run().pmlc2_abs_curve[0]
    sim = FastEntosisSimulator(p, veh_pmlc2_ref=veh_ref, record_gui=True, gui_max_cells=int(gui_max))
    res = sim.run()
    return res.recording


def _run_symbolic(yaml_text: str, params: dict, seed: int, max_steps: int | None = None) -> dict:
    sys_obj = parse_text(yaml_text, params=params, seed=int(seed))
    if max_steps is not None:
        sys_obj.max_steps = int(max_steps)
    rec = Recorder(Simulator(sys_obj), yaml_text=yaml_text, params=params)
    rec.run()
    return rec.to_dict()


def _run_mini_validation(n_cells: int, n_reps: int, use_calib: bool) -> dict:
    base_kw = _load_calibrated() if use_calib else {}
    base_p = SimulationParams(**{**base_kw, "n_cells": int(n_cells)})

    def _agg(p: SimulationParams, veh_ref: float | None = None):
        return run_replicates(p, n_replicates=int(n_reps), veh_pmlc2_ref=veh_ref)

    veh = _agg(base_p.with_overrides(narc_uM=0.0, y27632=0.0))
    vref = float(veh["pmlc2_abs_t0"])
    d1_rows = []
    for dose in [0.0, 0.1, 0.5, 1.0]:
        agg = veh if dose == 0.0 else _agg(base_p.with_overrides(narc_uM=dose, y27632=0.0), vref)
        d1_rows.append({"dose_uM": dose, "sim_entosis_pct": float(agg["entosis_mean"]), "sim_sd": float(agg["entosis_sd"])})

    y27 = _agg(base_p.with_overrides(narc_uM=0.0, y27632=1.0), vref)
    narc1 = _agg(base_p.with_overrides(narc_uM=1.0, y27632=0.0), vref)
    combo = _agg(base_p.with_overrides(narc_uM=1.0, y27632=1.0), vref)

    ds = load_datasets()
    d3_exp = summarize_d3(ds["D3"])
    d3_res = {}
    for hyp in ["H-a", "H-b", "H-c"]:
        agg = narc1 if hyp == "H-a" else _agg(base_p.with_overrides(narc_uM=1.0, decay_hyp=hyp), vref)
        times = np.array(agg["times_h"])
        curve = np.array(agg["pmlc2_rel_mean"])
        preds = [float(np.interp(h, times, curve)) for h in d3_exp["time_h"]]
        rmse = float(np.sqrt(np.mean((np.array(preds) - d3_exp["mean_rel_pct"].values) ** 2)))
        d3_res[hyp] = {"times_h": times.tolist(), "pmlc2_rel": curve.tolist(), "rmse": rmse, "preds": preds}

    # Causal order T10
    times_n = np.array(narc1["times_h"])
    pm_n = np.array(narc1["pmlc2_rel_mean"])
    en_n = np.array(narc1["entosis_curve_mean"])
    t_pm150 = float(times_n[np.argmax(pm_n >= 150.0)]) if np.any(pm_n >= 150.0) else None
    en_half = 0.5 * float(en_n[-1])
    t_en50 = float(times_n[np.argmax(en_n >= en_half)]) if en_half > 0 else None

    return {
        "d1": d1_rows,
        "d2": {
            "Veh": float(veh["entosis_mean"]),
            "Y27632": float(y27["entosis_mean"]),
            "Narc1": float(narc1["entosis_mean"]),
            "Combo": float(combo["entosis_mean"]),
        },
        "d3": d3_res,
        "d4": narc1.get("fate_pct_mean", {}),
        "t10": {"t_pmlc2_150_h": t_pm150, "t_entosis_half_h": t_en50,
                "ok": (t_pm150 is not None and t_en50 is not None and t_pm150 < t_en50)},
    }


# ------------------------------------------------------------ barra lateral ---
st.sidebar.title("Entosys-SIM v3")
motor = st.sidebar.radio(
    "Motor de simulación",
    ["Rápido vectorizado (D1–D4 / presets)", "Simbólico YAML (P-sistema explícito)"],
)

yaml_text_in = None
params_in = {}
sim_triggered = False

if motor.startswith("Rápido"):
    preset = st.sidebar.selectbox("Escenario preset", PRESETS, index=0)
    use_calib = st.sidebar.checkbox("Usar calibrated_params_candidate.json", value=CALIB_PATH.exists())
    p_def = make_preset(preset, **(_load_calibrated() if use_calib else {}))

    c1, c2 = st.sidebar.columns(2)
    narc_uM = c1.number_input("Narc (µM)", 0.0, 5.0, float(p_def.narc_uM), 0.1)
    y27 = c2.number_input("Y-27632", 0.0, 1.0, float(p_def.y27632), 0.1)
    decay_hyp = c1.selectbox("Decaimiento pMLC2", ["H-a", "H-b", "H-c"], index=["H-a", "H-b", "H-c"].index(p_def.decay_hyp))
    narc_mech = c2.selectbox("Mecanismo Narc", ["M-N1", "M-N2", "M-N3"], index=["M-N1", "M-N2", "M-N3"].index(p_def.narc_mech))
    p190_host = st.sidebar.checkbox("p190A solo en huésped (Q3)", value=bool(p_def.p190_host_only))
    washout_on = st.sidebar.checkbox("Activar washout (Q2)", value=(p_def.washout_hour is not None))
    washout_h = st.sidebar.slider("Hora de washout (h)", 1.0, 20.0, float(p_def.washout_hour or 6.0), 0.5) if washout_on else None
    cell_cv = st.sidebar.slider("CV heterogeneidad (X01)", 0.0, 0.6, float(p_def.cell_cv), 0.02)
    n_cells = st.sidebar.slider("N células (estadística)", 40, 1000, 200, 20)
    gui_max = st.sidebar.slider("Células visibles en visor D3", 8, 60, 24, 4)
    seed = int(st.sidebar.number_input("Semilla aleatoria", 0, 999999, 42))

    overrides = {
        "narc_uM": float(narc_uM),
        "y27632": float(y27),
        "decay_hyp": decay_hyp,
        "narc_mech": narc_mech,
        "p190_host_only": p190_host,
        "washout_hour": washout_h,
        "cell_cv": float(cell_cv),
    }
    sim_triggered = st.sidebar.button("Simular", type="primary", use_container_width=True)
    if sim_triggered or "rec" not in st.session_state:
        with st.spinner("Ejecutando simulación rápida v3…"):
            st.session_state["rec"] = _run_fast(preset, use_calib, overrides, n_cells, gui_max, seed)
else:
    templates = sorted(TEMPLATES_DIR.glob("*.yaml")) if TEMPLATES_DIR.exists() else []
    if templates:
        sel_tpl = st.sidebar.selectbox("Plantilla YAML", [t.name for t in templates])
        default_yaml = (TEMPLATES_DIR / sel_tpl).read_text(encoding="utf-8")
    else:
        default_yaml = "# No se encontraron plantillas en templates/"
    yaml_text_in = st.sidebar.text_area("Modelo YAML", value=default_yaml, height=220)
    try:
        p_defs = read_params(yaml_text_in)
    except Exception as ex:
        p_defs = {}
        st.sidebar.error(f"Error leyendo parámetros YAML: {ex}")
    for k, v in p_defs.items():
        if isinstance(v, (int, float)):
            params_in[k] = st.sidebar.number_input(k, value=float(v))
        else:
            params_in[k] = v
    max_steps_ov = int(st.sidebar.number_input("Pasos máximos (0 = usar YAML)", 0, 500, 0))
    seed = int(st.sidebar.number_input("Semilla aleatoria", 0, 999999, 42))
    if st.sidebar.button("Simular YAML", type="primary", use_container_width=True):
        with st.spinner("Ejecutando P-sistema simbólico…"):
            try:
                st.session_state["rec"] = _run_symbolic(
                    yaml_text_in, params_in, seed, max_steps=(max_steps_ov or None)
                )
            except Exception as ex:
                st.sidebar.error(f"Error en simulación simbólica: {ex}")

uploaded = st.sidebar.file_uploader("…o abrir grabación (.json)", type=["json"])
if uploaded is not None:
    try:
        st.session_state["rec"] = json.loads(uploaded.read().decode("utf-8"))
        st.sidebar.success("Grabación cargada.")
    except Exception as ex:
        st.sidebar.error(f"JSON inválido: {ex}")

rec = st.session_state.get("rec")
if not rec:
    st.info("Pulsa **Simular** o **Simular YAML** en la barra lateral para comenzar.")
    st.stop()

# ------------------------------------------------------------- cabecera KPI ---
frames = rec["frames"]
n_t = len(frames) - 1
t_h_end = frames[-1].get("t_h", round(n_t * rec.get("dt_min", 10.0) / 60.0, 2))
k1, k2, k3, k4, k5, k6 = st.columns(6)
k1.metric("Sistema", rec.get("name", "—"))
k2.metric("Motor", rec.get("mode", "symbolic"))
k3.metric("Pasos / Horas", f"{n_t} / {t_h_end} h")
k4.metric("Membranas (ini→fin)", f"{len(frames[0]['parents'])} → {len(frames[-1]['parents'])}")
k5.metric("Semilla", str(rec.get("seed", "—")))
k6.metric("Conservación", "OK ✓" if rec.get("invariants_ok", True) else f"⚠ {rec.get('invariant_violations', 1)}")

tabs = st.tabs([
    "1. Visor",
    "2. Membranas",
    "3. Eventos",
    "4. Resultados",
    "5. Validación D1–D4 (T1–T10)",
    "6. Catálogo (120 reglas)",
    "7. Mapa de reglas",
    "8. Explicar",
    "9. Grabación",
])

# ------------------------------------------------------------------ 1. Visor ---
with tabs[0]:
    show_html(build_html(rec), height=820)
    st.caption(
        "Visor D3.js 100 % offline. Colorea por estado (E0–E4), rol (IC/HC), pMLC2, ΔM, carga o cualquier molécula. "
        "Arrastra células para reordenar y usa SVG/PNG para exportar."
    )

# -------------------------------------------------------------- 2. Membranas ---
with tabs[1]:
    t_sel = st.slider("Paso t", 0, max(0, n_t), min(n_t, 0), key="mem_t")
    df_m = analysis.membranes_table(rec, t_sel)
    col_f1, col_f2 = st.columns(2)
    q_name = col_f1.text_input("Filtrar por nombre/tipo")
    q_obj = col_f2.text_input("Filtrar por objeto presente")
    if q_name:
        df_m = df_m[df_m["membrana"].str.contains(q_name, case=False) | df_m["tipo"].str.contains(q_name, case=False)]
    if q_obj:
        df_m = df_m[df_m["objetos"].str.contains(q_obj, case=False)]
    st.dataframe(df_m, use_container_width=True, hide_index=True)

    sel_mem = st.selectbox("Inspeccionar membrana", sorted(rec["membranes"].keys()))
    if sel_mem:
        c_a, c_b = st.columns(2)
        with c_a:
            st.markdown("**Historial de compartimento**")
            st.dataframe(analysis.position_history(rec, sel_mem), use_container_width=True, hide_index=True)
        with c_b:
            st.markdown("**Reglas de la membrana**")
            st.dataframe(analysis.membrane_rules_table(rec, sel_mem), use_container_width=True, hide_index=True)

# ---------------------------------------------------------------- 3. Eventos ---
with tabs[2]:
    df_ev = analysis.events_table(rec)
    st.markdown("**Reglas aplicadas en la simulación**")
    c1, c2 = st.columns(2)
    f_rule = c1.text_input("Filtrar regla")
    f_mem = c2.text_input("Filtrar membrana")
    if f_rule:
        df_ev = df_ev[df_ev["regla"].str.contains(f_rule, case=False)]
    if f_mem:
        df_ev = df_ev[df_ev["membrana"].str.contains(f_mem, case=False)]
    st.dataframe(df_ev, use_container_width=True, hide_index=True)

    st.markdown("**Cambios estructurales (internalización / liberación / disolución)**")
    st.dataframe(analysis.moves_table(rec), use_container_width=True, hide_index=True)

    st.markdown("**Uso acumulado de reglas**")
    only_unused = st.checkbox("Mostrar solo reglas nunca aplicadas", value=False)
    df_u = analysis.rule_usage_table(rec)
    if only_unused and not df_u.empty:
        df_u = df_u[df_u["veces"] == 0]
    st.dataframe(df_u, use_container_width=True, hide_index=True)

# ------------------------------------------------------------- 4. Resultados ---
with tabs[3]:
    fc = rec.get("fate_counts_stat") or rec.get("fate_counts") or {}
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Internalización / Total ev.", str(rec.get("fate_counts", {}).get("internalization", sum(fc.values()))))
    c2.metric("Muerte (Death)", str(fc.get("Death", fc.get("death_internal", fc.get("death", 0)))))
    c3.metric("Escape (Release)", str(fc.get("Release", fc.get("release", fc.get("escape", 0)))))
    c4.metric("División (Division)", str(fc.get("Division", fc.get("division", 0))))

    if fc:
        st.bar_chart(pd.Series(fc, name="Conteo"))

    sc = rec.get("scientific_series") or {}
    if sc.get("times_h"):
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
        ax[0].plot(sc["times_h"], sc["pmlc2_rel"], color="#2563eb", lw=2, label="pMLC2 relativa (%)")
        ax[0].axhline(100, color="#94a3b8", ls="--", lw=1)
        ax[0].set_title("Cinética pMLC2")
        ax[0].set_xlabel("Tiempo (h)")
        ax[0].set_ylabel("% basal")
        ax[0].grid(alpha=0.25)

        ax[1].plot(sc["times_h"], sc["entosis_pct"], color="#059669", lw=2, label="Entosis (%)")
        ax[1].set_title("Entosis acumulada (O01)")
        ax[1].set_xlabel("Tiempo (h)")
        ax[1].set_ylabel("% células")
        ax[1].grid(alpha=0.25)
        plt.tight_layout()
        st.pyplot(fig)
        plt.close(fig)

    st.markdown("**Sucesos individuales registrados**")
    st.dataframe(analysis.fates_table(rec), use_container_width=True, hide_index=True)
    st.markdown("**Secuencia por célula**")
    st.dataframe(analysis.fates_by_cell(rec), use_container_width=True, hide_index=True)

# ------------------------------------------------------- 5. Validación D1–D4 ---
with tabs[4]:
    ds = load_datasets()
    d1_exp = summarize_d1(ds["D1"])
    d2_exp = summarize_d2(ds["D2"])
    d3_exp = summarize_d3(ds["D3"])
    d4_exp = summarize_d4(ds["D4"])

    st.markdown("Comparación frente a los datasets experimentales **D1–D4** y verificación causal **T10**.")
    cv1, cv2, cv3 = st.columns(3)
    val_n = int(cv1.number_input("N células por réplica", 100, 1000, 250, 50))
    val_reps = int(cv2.number_input("Réplicas", 2, 20, 4, 1))
    val_cal = cv3.checkbox("Con parámetros calibrados", value=CALIB_PATH.exists(), key="val_cal")

    if st.button("Ejecutar validación multi-réplica (D1–D4)", type="primary"):
        with st.spinner("Corriendo D1, D2, D3 (H-a/H-b/H-c) y D4…"):
            st.session_state["val_live"] = _run_mini_validation(val_n, val_reps, val_cal)

    live = st.session_state.get("val_live")
    if live:
        st.success(f"Validación en vivo completada — T10 orden causal: {'OK ✓' if live['t10']['ok'] else 'FALLA'} "
                   f"(pMLC2≥150%: {live['t10']['t_pmlc2_150_h']} h vs entosis½: {live['t10']['t_entosis_half_h']} h)")
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 6.8))
        # D1
        d1_df = pd.DataFrame(live["d1"])
        axes[0, 0].errorbar(d1_exp["dose_uM"], d1_exp["mean_pct"], yerr=d1_exp["sd_pct"], fmt="o", label="Exp D1", color="#0f172a")
        axes[0, 0].errorbar(d1_df["dose_uM"], d1_df["sim_entosis_pct"], yerr=d1_df["sim_sd"], fmt="-s", label="Sim v3", color="#2563eb")
        axes[0, 0].set_title("D1: Dosis-respuesta Narciclasina")
        axes[0, 0].set_xlabel("Narc (µM)"); axes[0, 0].set_ylabel("Entosis (%)"); axes[0, 0].legend(); axes[0, 0].grid(alpha=0.25)

        # D2
        conds = ["Veh", "Y27632", "Narc1", "Combo"]
        axes[0, 1].bar(conds, [live["d2"][c] for c in conds], color=["#64748b", "#94a3b8", "#2563eb", "#0ea5e9"])
        axes[0, 1].set_title("D2: Epistasis Y-27632 (Sim v3)")
        axes[0, 1].set_ylabel("Entosis (%)"); axes[0, 1].grid(axis="y", alpha=0.25)

        # D3
        axes[1, 0].plot(d3_exp["time_h"], d3_exp["mean_rel_pct"], "ko", label="Exp D3")
        for hyp, col in [("H-a", "#059669"), ("H-b", "#d97706"), ("H-c", "#7c3aed")]:
            axes[1, 0].plot(live["d3"][hyp]["times_h"], live["d3"][hyp]["pmlc2_rel"], color=col,
                            label=f"{hyp} (RMSE={live['d3'][hyp]['rmse']:.1f})")
        axes[1, 0].set_title("D3: Cinética pMLC2 (H-a / H-b / H-c)")
        axes[1, 0].set_xlabel("Tiempo (h)"); axes[1, 0].set_ylabel("pMLC2 relativa (%)"); axes[1, 0].legend(fontsize=8); axes[1, 0].grid(alpha=0.25)

        # D4
        f_keys = ["Death", "Release", "Division", "NoChange"]
        exp_pct = [d4_exp.get("summary", {}).get(k, {}).get("pct", 0.0) for k in f_keys]
        sim_pct = [live["d4"].get(k, 0.0) for k in f_keys]
        x = np.arange(len(f_keys))
        axes[1, 1].bar(x - 0.18, exp_pct, 0.36, label="Exp D4", color="#0f172a")
        axes[1, 1].bar(x + 0.18, sim_pct, 0.36, label="Sim v3", color="#e11d48")
        axes[1, 1].set_xticks(x); axes[1, 1].set_xticklabels(f_keys)
        axes[1, 1].set_title("D4: Destinos célula interna (%)")
        axes[1, 1].set_ylabel("%"); axes[1, 1].legend(); axes[1, 1].grid(axis="y", alpha=0.25)

        plt.tight_layout()
        st.pyplot(fig)
        plt.close(fig)
    elif REF_REPORT_PATH.exists():
        st.info("Mostrando el informe de referencia incluido (`validation_out/validation_report.json`). Pulsa el botón para re-ejecutar.")
        rep = json.loads(REF_REPORT_PATH.read_text(encoding="utf-8"))
        st.json(rep)
    else:
        st.dataframe(d1_exp, use_container_width=True, hide_index=True)

# ------------------------------------------------------- 6. Catálogo 120 reglas ---
with tabs[5]:
    integ = check_catalog_integrity()
    csum = catalog_summary()
    if integ.get("ok", False):
        st.success(f"Integridad del catálogo OK ✓ — {csum['total_entries']} entradas "
                   f"(N1={csum['by_level']['N1']}, N2={csum['by_level']['N2']}, N3={csum['by_level']['N3']}), "
                   f"{csum['n_observables']} observables, {csum['n_causal_edges']} aristas causales.")
    else:
        st.warning(f"Avisos de integridad: {integ}")

    df_cat = analysis.catalog_table()
    fc1, fc2, fc3 = st.columns(3)
    mod_sel = fc1.multiselect("Módulo", sorted(df_cat["modulo"].unique()))
    lvl_sel = fc2.multiselect("Nivel", sorted(df_cat["nivel"].unique()))
    q_cat = fc3.text_input("Buscar en catálogo")
    if mod_sel:
        df_cat = df_cat[df_cat["modulo"].isin(mod_sel)]
    if lvl_sel:
        df_cat = df_cat[df_cat["nivel"].isin(lvl_sel)]
    if q_cat:
        mask = df_cat.apply(lambda r: q_cat.lower() in str(r.values).lower(), axis=1)
        df_cat = df_cat[mask]
    st.dataframe(df_cat, use_container_width=True, hide_index=True)

    c_o, c_g = st.columns(2)
    with c_o:
        st.markdown("**Observables (O01–O10)**")
        st.dataframe(analysis.observables_table(), use_container_width=True, hide_index=True)
    with c_g:
        st.markdown("**Grafo causal (G01–G33)**")
        st.dataframe(analysis.causal_graph_table(), use_container_width=True, hide_index=True)

    df_inv = analysis.invariants_table(rec)
    if not df_inv.empty:
        st.markdown("**Auditoría de conservación en el último frame**")
        st.dataframe(df_inv, use_container_width=True, hide_index=True)

# ------------------------------------------------------- 7. Mapa de reglas ---
with tabs[6]:
    owners = sorted({d.get("owner", "") for d in rec.get("rule_defs", {}).values() if d.get("owner")})
    sel_owners = st.multiselect("Filtrar compartimento/tipo", owners, default=owners)
    dot_src = analysis.dependency_dot(rec, sel_owners or None)
    try:
        st.graphviz_chart(dot_src, use_container_width=True)
    except Exception:
        st.warning("Graphviz del sistema no está disponible; se muestra el código DOT:")
        st.code(dot_src, language="dot")

    st.markdown("**Avisos estáticos de auditoría**")
    st.dataframe(analysis.rule_warnings(rec), use_container_width=True, hide_index=True)

# ------------------------------------------------------------- 8. Explicar ---
with tabs[7]:
    if n_t < 1:
        st.info("La simulación no tiene pasos todavía.")
    else:
        ce1, ce2, ce3 = st.columns(3)
        ex_t = ce1.slider("Paso a auditar (t)", 1, max(1, n_t), 1)
        ex_mem = ce2.selectbox("Membrana", sorted(rec["membranes"].keys()), key="ex_mem")
        m_rules = [rec["rule_defs"][rid]["name"] for rid in rec["membranes"][ex_mem]["rules"] if rid in rec["rule_defs"]]
        ex_rule = ce3.selectbox("Regla", m_rules, key="ex_rule") if m_rules else None
        if ex_rule:
            res_ex = explain.explain_at(rec, ex_t, ex_mem, ex_rule)
            if not res_ex["supported"]:
                st.info(res_ex["note"])
                st.write(f"**Regla:** `{res_ex['rule_text']}` · **Condición:** {res_ex.get('cond', '—')} · "
                         f"**Aplicaciones en t={ex_t}:** {res_ex['applied_times']}")
                if res_ex.get("cell_meta"):
                    st.json(res_ex["cell_meta"])
            else:
                if res_ex.get("note"):
                    st.warning(res_ex["note"])
                st.write(f"**Regla:** `{res_ex['rule_text']}` · **Peso:** {res_ex['weight']} · "
                         f"**Retardo:** {res_ex['delay']} · **rp_expr:** `{res_ex.get('rp_expr')}` · "
                         f"**Aplicada:** {res_ex['applied_times']} veces")
                for hdr, checks in res_ex["checks"]:
                    st.markdown(f"**{hdr or 'Comprobaciones'}**")
                    for ok, txt in checks:
                        st.write(("✅ " if ok else "❌ ") + txt)
                if res_ex["options"]:
                    st.markdown("**Reglas habilitadas en competencia:**")
                    st.dataframe(pd.DataFrame(res_ex["options"], columns=["regla", "peso"]), hide_index=True)

# ------------------------------------------------------------ 9. Grabación ---
with tabs[8]:
    rec_json = json.dumps(rec, ensure_ascii=False, indent=2)
    html_out = build_html(rec)
    cd1, cd2 = st.columns(2)
    cd1.download_button(
        "Descargar grabación (.json)",
        data=rec_json.encode("utf-8"),
        file_name=f"{rec.get('name', 'entosys_v3')}_seed{rec.get('seed', 0)}.json",
        mime="application/json",
        use_container_width=True,
    )
    cd2.download_button(
        "Descargar visor HTML offline (.html)",
        data=html_out.encode("utf-8"),
        file_name=f"{rec.get('name', 'entosys_v3')}_viewer.html",
        mime="text/html",
        use_container_width=True,
    )
    if rec.get("params"):
        st.markdown("**Parámetros de esta grabación**")
        st.json(rec["params"])
    if rec.get("yaml"):
        st.markdown("**Código YAML embebido**")
        st.code(rec["yaml"], language="yaml")
