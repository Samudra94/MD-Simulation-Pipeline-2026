"""Lightweight unit tests for MD-Simulation-Pipeline-2026 v2.0.0 (no sample trajectory data)."""
from __future__ import annotations

import importlib.util
import os
import tempfile
import unittest
import numpy as np


REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def _load_module(rel_path: str, mod_name: str):
    path = os.path.join(REPO_ROOT, rel_path)
    spec = importlib.util.spec_from_file_location(mod_name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


gate = _load_module("01_Preparation/01_topology_chemistry_gate.py", "gate_mod")
clf = _load_module("03_Analysis/03_pbc_contacts_sasa_classifier.py", "clf_mod")
sha = _load_module("05_Archive_and_Audit/generate_sha256_manifest.py", "sha_mod")


CLEAN_METHANOL_ITP = """
[ atoms ]
; nr type resnr res atom cgnr charge mass
  1  c3   1     MOL C1   1    0.1167  12.011
  2  oh   1     MOL O1   1   -0.5988  15.999
  3  h1   1     MOL H1   1    0.0327   1.008
  4  h1   1     MOL H2   1    0.0327   1.008
  5  h1   1     MOL H3   1    0.0327   1.008
  6  ho   1     MOL HO1  1    0.3840   1.008

[ bonds ]
  1  2  1
  1  3  1
  1  4  1
  1  5  1
  2  6  1
"""

DISCONNECTED_ITP = CLEAN_METHANOL_ITP.replace("  2  6  1\n", "")

POLAR_H_C1_ITP = """
[ atoms ]
  1  c1   1     MOL C1   1    0.0000  12.011
  2  oh   1     MOL O1   1   -0.4000  15.999
  3  ho   1     MOL HO1  1    0.4000   1.008

[ bonds ]
  1  2  1
  2  3  1
"""

CHARGED_ITP = CLEAN_METHANOL_ITP.replace("0.3840", "0.5000")


class TestTopologyChemistryGate(unittest.TestCase):
    def _audit_text(self, text: str, **kwargs) -> dict:
        with tempfile.NamedTemporaryFile("w", suffix=".itp", delete=False, encoding="utf-8") as tf:
            tf.write(text)
            tmp = tf.name
        try:
            return gate.audit_itp(tmp, **kwargs)
        finally:
            os.unlink(tmp)

    def test_clean_itp_passes(self):
        res = self._audit_text(CLEAN_METHANOL_ITP)
        self.assertTrue(res["passed"], res["failures"])
        self.assertEqual(res["n_atoms"], 6)
        self.assertEqual(res["n_comps"], 1)
        self.assertEqual(res["c1_count"], 0)
        self.assertEqual(res["formula"], "CH4O")
        self.assertAlmostEqual(res["qtot"], 0.0, places=5)

    def test_disconnected_itp_fails(self):
        res = self._audit_text(DISCONNECTED_ITP)
        self.assertFalse(res["passed"])
        self.assertEqual(res["n_comps"], 2)
        self.assertTrue(any("nComps=2" in m for m in res["failures"]))

    def test_polar_h_c1_itp_fails_unless_allowed(self):
        res = self._audit_text(POLAR_H_C1_ITP)
        self.assertFalse(res["passed"])
        self.assertEqual(res["c1_count"], 1)
        res_ok = self._audit_text(POLAR_H_C1_ITP, allow_c1=True)
        self.assertTrue(res_ok["passed"], res_ok["failures"])

    def test_charge_mismatch_fails(self):
        res = self._audit_text(CHARGED_ITP)
        self.assertFalse(res["passed"])
        self.assertTrue(any("Total charge mismatch" in m for m in res["failures"]))


class TestSasaAndClassification(unittest.TestCase):
    def test_buried_sasa_uses_last_column(self):
        t = np.array([0.0, 50.0, 100.0])
        sf = np.column_stack([t, [7.0, 7.0, 7.0]])
        # col 1 is huge total complex SASA (177 nm^2); col -1 is bound ligand SASA (1.4 nm^2)
        sc = np.column_stack([t, [177.0, 177.0, 177.0], [1.4, 1.4, 1.4]])
        pct = clf.compute_buried_sasa_pct(sf, sc, t_start_ns=50.0)
        self.assertAlmostEqual(pct, 80.0, places=3)

    def test_buried_sasa_catches_column_swap(self):
        t = np.array([0.0, 50.0, 100.0])
        sf = np.column_stack([t, [7.0, 7.0, 7.0]])
        # Swapped: col -1 has total complex SASA > free ligand SASA
        sc_bad = np.column_stack([t, [1.4, 1.4, 1.4], [177.0, 177.0, 177.0]])
        with self.assertRaises(AssertionError):
            clf.compute_buried_sasa_pct(sf, sc_bad, t_start_ns=50.0)

    def test_stability_classifier_thresholds(self):
        self.assertIn("Pocket-Retained", clf.classify_stability(2.48, 0.90, 0))
        self.assertIn("Intra-Pocket Shift", clf.classify_stability(6.10, 0.60, 0))
        self.assertIn("Non-Bound", clf.classify_stability(15.0, 0.05, 2))
        self.assertIn("Marginal", clf.classify_stability(3.50, 0.45, 0))


class TestSha256Manifest(unittest.TestCase):
    def test_posix_lf_manifest_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            with open(os.path.join(td, "a.txt"), "wb") as f:
                f.write(b"alpha\n")
            with open(os.path.join(td, "b.bin"), "wb") as f:
                f.write(b"\x00\x01\x02beta")
            out_path = sha.generate(td)
            with open(out_path, "rb") as fh:
                raw = fh.read()
            self.assertNotIn(b"\r\n", raw)
            lines = raw.decode("utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertTrue(sha.verify(td))


if __name__ == "__main__":
    unittest.main()
