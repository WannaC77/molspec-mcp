# -*- coding: utf-8 -*-
"""CI-safe tests for molspec-mcp (pure-Python + RDKit always run; PyMOL/Vina skip cleanly if absent)."""
from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

from PIL import Image, ImageDraw

from molspec_mcp import annotate, chem_typing, docking, ligprep, medchem, paths, pmviz, qa

SAMPLE_PDB = Path(os.environ.get("MOLSPEC_MCP_SAMPLE_PDB", "")) if os.environ.get("MOLSPEC_MCP_SAMPLE_PDB") else None


class TestCoreOffline(unittest.TestCase):
    def test_known_inchikeys_match(self):
        for key, meta in ligprep.KNOWN.items():
            desc = ligprep.describe(meta["smiles"])
            self.assertEqual(desc["inchikey"], meta["inchikey"], key)

    def test_marker_colors_unique_and_large(self):
        self.assertGreater(len(pmviz._MARKER_COLORS), 200)
        self.assertEqual(len(pmviz._MARKER_COLORS), len(set(pmviz._MARKER_COLORS)))

    def test_chem_typing_cpt11_aromatic_rings(self):
        res = chem_typing.type_ligand(smiles=ligprep.KNOWN["CPT-11"]["smiles"])
        self.assertIsNotNone(res)
        self.assertEqual(res["mode"], "rdkit_exact")
        self.assertEqual(res["n_aromatic_rings"], 3)

    def test_drug_profile_and_pains_alert(self):
        r = medchem.drug_profile(
            ["SN-38", "CPT-11", {"name": "rhodanine_pos", "smiles": "O=C1CSC(=S)N1"}],
            offline=True,
        )
        self.assertTrue(r["ok"])
        by_name = {x["name"]: x for x in r["results"]}
        rhod = by_name["rhodanine_pos"]
        self.assertGreater(len(rhod["pains_alerts"]), 0)

    def test_sar_grid_generation(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "sar.png"
            r = medchem.sar_grid(["CPT-11", "SN-38", "topotecan"], str(out), cols=3, offline=True)
            self.assertTrue(r["ok"])
            self.assertTrue(r["aligned_by_mcs"])
            self.assertTrue(out.exists())

    def test_build_arbitrary_smiles_offline(self):
        with tempfile.TemporaryDirectory() as td:
            r = ligprep.build(key="aspirin", outdir=td, smiles="CC(=O)Oc1ccccc1C(=O)O", offline=True)
            self.assertTrue(Path(r["sdf"]).exists())
            self.assertTrue(Path(r["pdb"]).exists())
            self.assertTrue(r["provenance"]["inchikey_match"])

    def test_qa_rejects_blank_and_clipped(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            blank = td / "blank.png"
            Image.new("RGB", (1400, 1000), (255, 255, 255)).save(blank)
            self.assertFalse(qa.check(blank)["ok"])

            clipped = td / "clipped.png"
            im = Image.new("RGB", (1400, 1000), (255, 255, 255))
            ImageDraw.Draw(im).rectangle([0, 200, 1399, 900], fill=(80, 120, 160))
            im.save(clipped)
            q = qa.check(clipped)
            self.assertFalse(q["ok"])
            self.assertIn("not_clipped", q["failed"])

    def test_compose_grid_handles_short_labels(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            panels = []
            for i, col in enumerate(((200, 80, 80), (80, 180, 80), (80, 100, 200))):
                p = td / f"p{i}.png"
                Image.new("RGB", (320, 240), col).save(p)
                panels.append(str(p))
            out = td / "grid.png"
            r = annotate.compose(panels, str(out), labels=["a", "b"], layout="grid", cols=2, caption="demo")
            self.assertTrue(r["ok"])
            self.assertTrue(out.exists())

    def test_normal_jacobi_invariant_to_vertex_order(self):
        import math
        import numpy as np

        pts = np.array([
            [1.0, 0.0, 0.0],
            [0.5, 0.866, 0.0],
            [-0.5, 0.866, 0.0],
            [-1.0, 0.0, 0.0],
            [-0.5, -0.866, 0.0],
            [0.5, -0.866, 0.0],
        ])
        bowtie = pts[[0, 1, 5, 2, 4, 3]]
        n1 = pmviz._normal(pts)
        n2 = pmviz._normal(bowtie)
        ang = math.degrees(math.acos(min(1.0, abs(float(np.dot(n1, n2))))))
        self.assertLess(ang, 1e-6)


@unittest.skipUnless(paths.pymol_exe() and SAMPLE_PDB and SAMPLE_PDB.exists(), "PyMOL or MOLSPEC_MCP_SAMPLE_PDB unavailable")
class TestPyMOLIntegration(unittest.TestCase):
    def test_audit_reports_raw_water_and_no_hardcoded_caveat(self):
        from molspec_mcp import runner

        a = runner.run_pmviz("audit", {"struct": str(SAMPLE_PDB), "drop_water": True})["result"]
        self.assertTrue(a["ok"])
        self.assertIn("water_count", a)
        self.assertTrue(a["water_dropped"])


@unittest.skipUnless(docking.vina_exe() and SAMPLE_PDB and SAMPLE_PDB.exists(), "Vina or MOLSPEC_MCP_SAMPLE_PDB unavailable")
class TestVinaIntegration(unittest.TestCase):
    def test_vina_exe_found(self):
        self.assertIsNotNone(docking.vina_exe())


if __name__ == "__main__":
    unittest.main(verbosity=2)
