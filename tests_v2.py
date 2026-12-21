#!/usr/bin/env python3
"""Suite de pruebas automatizadas (unittest) para Entosys-SIM-P_systems_v2."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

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
from psystem.derived import eval_expr
from psystem.engine import Simulator
from psystem.fast_engine import FastEntosisSimulator, run_replicates
from psystem.parameters import SimulationParams, make_preset
from psystem.rules_catalog import RULES_CATALOG
from psystem.transducer import load_system


class TestEntosysV2(unittest.TestCase):
    def test_catalog_integrity_and_v08_level(self) -> None:
        coh = check_catalog_integrity()
        self.assertTrue(coh["ok"], msg=f"Integridad fallida: {coh}")
        self.assertEqual(len(RULES_CATALOG), 120)
        self.assertEqual(coh["stoichiometry"]["n_violations"], 0)
        self.assertEqual(coh["missing_stoich"], [])
        v08 = [r for r in RULES_CATALOG if r.id == "V08"]
        self.assertEqual(len(v08), 1)
        self.assertEqual(v08[0].module, "M7")
        self.assertEqual(v08[0].level, "N3")

    def test_datasets_loader(self) -> None:
        ds = load_datasets(ROOT / "data")
        for key in ("D1", "D2", "D3", "D4", "targets"):
            self.assertIn(key, ds)
        self.assertEqual(len(summarize_d1(ds["D1"])), 4)
        self.assertGreater(fit_d1_emax(ds["D1"])["R2"], 0.7)
        self.assertLess(summarize_d2(ds["D2"])["combo_vs_narc_pct_change"], -90.0)
        self.assertEqual(len(summarize_d3(ds["D3"])), 5)
        self.assertGreater(summarize_d4(ds["D4"])["total_inner"], 100)
        lo, hi = wilson_ci(55, 100)
        self.assertTrue(0.4 < lo < 0.55 < hi < 0.7)

    def test_safe_expr_evaluator(self) -> None:
        self.assertAlmostEqual(eval_expr("clamp(2.5, 0.0, 1.0)", {}), 1.0)
        self.assertAlmostEqual(eval_expr("sigmoid(0.0)", {}), 0.5)
        with self.assertRaises(ValueError):
            eval_expr("__import__('os').system('echo nope')", {})

    def test_symbolic_yaml_runs(self) -> None:
        yaml_path = ROOT / "entosis_n1.yaml"
        self.assertTrue(yaml_path.exists(), msg="Falta entosis_n1.yaml")
        system = load_system(str(yaml_path), seed=7)
        self.assertEqual(system.mode, "ipp_rp")
        sim = Simulator(system, trace=True)
        sim.run(n_steps=12)
        self.assertGreaterEqual(len(system.membranes), 41)

    def test_fast_engine_invariants_and_gui_recording(self) -> None:
        p = SimulationParams(n_cells=200, seed=11)
        res = FastEntosisSimulator(p, record_gui=True, gui_max_cells=25).run()
        self.assertTrue(res.invariants_ok, msg=f"Violaciones: {res.violation_details}")
        self.assertEqual(res.invariant_violations, 0)
        if res.n_entosis_events > 0:
            self.assertAlmostEqual(sum(res.fates_pct.values()), 100.0, places=5)
        self.assertIsNotNone(res.recording)
        for key in ("frames", "membranes", "layout", "fate_counts"):
            self.assertIn(key, res.recording)

    def test_dose_epistasis_and_kinetics(self) -> None:
        rv = run_replicates(make_preset("baseline_veh", n_cells=300), n_replicates=3, base_seed=50)
        ref = rv["pmlc2_abs_t0"]
        r01 = run_replicates(make_preset("narc_0.1", n_cells=300), n_replicates=3, veh_pmlc2_ref=ref, base_seed=50)
        r10 = run_replicates(make_preset("narc_1.0", n_cells=300), n_replicates=3, veh_pmlc2_ref=ref, base_seed=50)
        ry = run_replicates(make_preset("y27632", n_cells=300), n_replicates=3, veh_pmlc2_ref=ref, base_seed=50)
        rc = run_replicates(make_preset("combo", n_cells=300), n_replicates=3, veh_pmlc2_ref=ref, base_seed=50)
        for r in (rv, r01, r10, ry, rc):
            self.assertTrue(r["invariants_ok"])
        self.assertGreater(r10["entosis_mean"], rv["entosis_mean"])
        self.assertGreaterEqual(r10["entosis_mean"], r01["entosis_mean"])
        self.assertLess(ry["entosis_mean"], rv["entosis_mean"])
        self.assertLess(rc["entosis_mean"], r10["entosis_mean"])
        self.assertGreater(r10["pmlc2_at_mean"][6.0], r10["pmlc2_at_mean"][0.0])
        self.assertLess(r10["pmlc2_at_mean"][16.0], r10["pmlc2_at_mean"][6.0])

    def test_hypotheses_and_mechanisms(self) -> None:
        for preset in ("H-b", "H-c", "M-N2", "M-N3", "Q2_washout_6h", "Q3_host_only"):
            res = FastEntosisSimulator(make_preset(preset, n_cells=150, seed=19)).run()
            self.assertTrue(res.invariants_ok, msg=f"Invariante roto en {preset}: {res.violation_details}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
