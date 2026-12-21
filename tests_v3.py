"""tests_v3.py - Pruebas unitarias de integración para Entosys-SIM GUI v3."""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).parent
sys.path.insert(0, str(ROOT))

from gui import analysis, explain
from gui.viewer import build_html
from psystem.coherence import check_catalog_integrity
from psystem.fast_engine import FastEntosisSimulator
from psystem.parameters import make_preset
from psystem.rules_catalog import catalog_summary


class TestGUIv3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        calib = json.loads((ROOT / "calibrated_params_candidate.json").read_text(encoding="utf-8"))
        p = make_preset("narc_1.0", **{**calib, "n_cells": 60, "seed": 7})
        veh_ref = FastEntosisSimulator(p.with_overrides(narc_uM=0.0), record_gui=False).run().veh_pmlc2_ref
        cls.res = FastEntosisSimulator(p, veh_pmlc2_ref=veh_ref, record_gui=True, gui_max_cells=16).run()
        cls.rec = cls.res.recording

    def test_recording_schema(self):
        for k in ("name", "mode", "dt_min", "frames", "membranes", "rule_defs", "layout", "links",
                  "scientific_series", "invariants_ok", "fate_counts"):
            self.assertIn(k, self.rec)
        self.assertTrue(self.rec["invariants_ok"])
        self.assertGreater(len(self.rec["frames"]), 10)
        # Verify Cx_P / Cx_D submembranes exported
        self.assertTrue(any(n.endswith("_Cx_P") for n in self.rec["frames"][0]["parents"]))
        self.assertTrue(any(n.endswith("_Cx_D") for n in self.rec["frames"][0]["parents"]))
        # Verify JSON serializable
        json.dumps(self.rec, ensure_ascii=False)

    def test_analysis_tables_and_dot(self):
        df_m = analysis.membranes_table(self.rec, 0)
        self.assertGreater(len(df_m), 10)
        df_inv = analysis.invariants_table(self.rec)
        self.assertFalse(df_inv.empty)
        self.assertTrue(df_inv["ok"].all())
        df_u = analysis.rule_usage_table(self.rec)
        self.assertFalse(df_u.empty)
        dot = analysis.dependency_dot(self.rec)
        self.assertIn("digraph G", dot)
        cdot = analysis.causal_graph_dot()
        self.assertIn("G01", cdot)
        self.assertIn("G33", cdot)

    def test_catalog_integrity(self):
        integ = check_catalog_integrity()
        self.assertTrue(integ["ok"])
        s = catalog_summary()
        self.assertEqual(s["total_entries"], 120)
        self.assertEqual(len(analysis.catalog_table()), 120)
        self.assertEqual(len(analysis.observables_table()), 10)
        self.assertEqual(len(analysis.causal_graph_table()), 33)

    def test_explain_fast_graceful(self):
        out = explain.explain_at(self.rec, 1, "C1", "C01_contact")
        self.assertFalse(out["supported"])
        self.assertIn("motor rápido", out["note"])

    def test_html_viewer_offline(self):
        html = build_html(self.rec)
        self.assertIn("const RECORDING =", html)
        self.assertIn("d3", html)
        self.assertNotIn("/*__CSS__*/", html)
        self.assertNotIn("/*__JS__*/", html)
        self.assertNotIn("/*__D3__*/", html)
        self.assertNotIn("/*__DATA__*/", html)
        self.assertGreater(len(html), 250_000)


if __name__ == "__main__":
    unittest.main()
