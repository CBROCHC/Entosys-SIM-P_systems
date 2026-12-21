#!/usr/bin/env python3
"""Punto de entrada CLI unificado para Entosys-SIM-P_systems_v2."""
from __future__ import annotations

import argparse
import json
import os
import sys

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from psystem.engine import Simulator
from psystem.fast_engine import FastEntosisSimulator, run_replicates
from psystem.parameters import SimulationParams, make_preset
from psystem.transducer import load_system

PRESETS = [
    "baseline_veh", "narc_0.1", "narc_0.5", "narc_1.0", "y27632", "combo",
    "H-a", "H-b", "H-c", "M-N1", "M-N2", "M-N3",
    "Q3_host_only", "Q2_washout_6h", "full_n2_n3", "partial_y27_narc",
    "p190_kd", "rock1_kd",
]


def main() -> None:
    parser = argparse.ArgumentParser(description="Ejecuta Entosys-SIM-P_systems_v2.")
    parser.add_argument("--mode", choices=["fast", "symbolic"], default="fast")
    parser.add_argument("--preset", choices=PRESETS, default=None)
    parser.add_argument("--narc", type=float, default=None, help="Narciclasine (uM).")
    parser.add_argument("--y27", type=float, default=None, help="Y-27632 (0.0, 0.25, 0.5 o 1.0).")
    parser.add_argument("--decay-hyp", choices=["H-a", "H-b", "H-c"], default=None)
    parser.add_argument("--narc-mech", choices=["M-N1", "M-N2", "M-N3"], default=None)
    parser.add_argument("--n-cells", type=int, default=800)
    parser.add_argument("--n-replicates", type=int, default=20)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--params-json", type=str, default=None, help="JSON opcional con overrides.")
    parser.add_argument("--yaml", type=str, default=os.path.join(ROOT, "entosis_n1.yaml"))
    parser.add_argument("--steps", type=int, default=None, help="Pasos para el modo symbolic.")
    parser.add_argument("--export-recording", type=str, default=None, help="Ruta JSON para viewer.py heredado.")
    parser.add_argument("--out", type=str, default=None, help="Ruta JSON opcional para guardar el resumen.")
    args = parser.parse_args()

    if args.mode == "symbolic":
        system = load_system(args.yaml, seed=args.seed)
        sim = Simulator(system, trace=True)
        sim.run(n_steps=args.steps)
        summary = {
            "mode": "symbolic",
            "yaml": args.yaml,
            "seed": args.seed,
            "steps": args.steps if args.steps is not None else system.max_steps,
            "membranes_final": len(system.membranes),
        }
    else:
        overrides = {}
        if args.params_json:
            with open(args.params_json, "r", encoding="utf-8") as fh:
                overrides = json.load(fh)

        if args.preset:
            params = make_preset(args.preset, n_cells=args.n_cells, **overrides)
        else:
            params = SimulationParams(n_cells=args.n_cells, **overrides)

        extra = {}
        if args.narc is not None:
            extra["narc_uM"] = args.narc
        if args.y27 is not None:
            extra["y27632"] = args.y27
        if args.decay_hyp is not None:
            extra["decay_hyp"] = args.decay_hyp
        if args.narc_mech is not None:
            extra["narc_mech"] = args.narc_mech
        if extra:
            params = params.with_overrides(**extra)

        veh_ref = None
        if params.narc_uM > 0.0 or params.y27632 > 0.0 or params.p190_host_only or params.washout_hour is not None:
            veh_params = params.with_overrides(
                narc_uM=0.0, y27632=0.0, washout_hour=None, k_clear_narc=0.0,
            )
            veh_res = run_replicates(veh_params, n_replicates=args.n_replicates, base_seed=args.seed)
            veh_ref = veh_res["pmlc2_abs_t0"]

        res = run_replicates(
            params,
            n_replicates=args.n_replicates,
            veh_pmlc2_ref=veh_ref,
            base_seed=args.seed,
        )

        if args.export_recording:
            gui_sim = FastEntosisSimulator(
                params.with_overrides(seed=args.seed),
                veh_pmlc2_ref=veh_ref,
                record_gui=True,
                gui_max_cells=min(60, args.n_cells),
            )
            gui_res = gui_sim.run()
            with open(args.export_recording, "w", encoding="utf-8") as fh:
                json.dump(gui_res.recording, fh, ensure_ascii=False)

        summary = {
            "mode": "fast",
            "preset": args.preset,
            "narc_uM": params.narc_uM,
            "y27632": params.y27632,
            "decay_hyp": params.decay_hyp,
            "narc_mech": params.narc_mech,
            "n_cells": params.n_cells,
            "n_replicates": args.n_replicates,
            "entosis_mean": res["entosis_mean"],
            "entosis_sd": res["entosis_sd"],
            "pmlc2_abs_t0": res["pmlc2_abs_t0"],
            "pmlc2_at_mean": res["pmlc2_at_mean"],
            "fates_pct": res["fates_pct"],
            "invariants_ok": res["invariants_ok"],
            "invariant_violations": res["invariant_violations"],
        }

    text = json.dumps(summary, indent=2, ensure_ascii=False)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")


if __name__ == "__main__":
    main()
