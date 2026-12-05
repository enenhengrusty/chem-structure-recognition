"""Unit tests for chem_cli.py (v2.1)."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from PIL import Image

SCRIPTS_DIR = (
    Path(__file__).resolve().parent.parent
    / "skills"
    / "chem-structure-recognition"
    / "scripts"
)
sys.path.insert(0, str(SCRIPTS_DIR))

import chem_cli  # noqa: E402


class TestChemCli(unittest.TestCase):
    def test_sanitize_valid_and_mw_match(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res = chem_cli.sanitize_structure(
                "CC(=O)Oc1ccccc1C(=O)O",
                note_mw=180.16,
                out_dir=tmp,
                name="aspirin",
            )
            self.assertTrue(res["valid"])
            self.assertEqual(res["formula"], "C9H8O4")
            self.assertEqual(res["mw_audit"]["status"], "MATCH")
            self.assertIn("carboxylic_acid", res["functional_motifs"])
            self.assertIn("ester", res["functional_motifs"])
            self.assertTrue(Path(res["preview_png"]).is_file())
            self.assertTrue(Path(res["preview_svg"]).is_file())

    def test_sanitize_invalid_smiles(self) -> None:
        res = chem_cli.sanitize_structure("C1(C)(C)(C)(C)C")
        self.assertFalse(res["valid"])
        self.assertIn("error", res)

    def test_sanitize_freebase_vs_salt_and_expanded_motifs(self) -> None:
        # Triethylamine HCl salt (freebase Et3N = 101.19)
        res = chem_cli.sanitize_structure("CCN(CC)CC.Cl", note_mw=101.19)
        self.assertTrue(res["valid"])
        self.assertAlmostEqual(res["parent_mw"], 101.193, places=2)
        self.assertEqual(res["mw_audit"]["status"], "FREEBASE_VS_SALT_MATCH")

        # Heteroaryl halide + Boc + sulfonamide
        res2 = chem_cli.sanitize_structure("CC(C)(C)OC(=O)Nc1ccc(S(=O)(=O)N)cc1Br")
        self.assertTrue(res2["valid"])
        self.assertIn("boc_group", res2["functional_motifs"])
        self.assertIn("sulfonamide", res2["functional_motifs"])
        self.assertIn("aryl_halide", res2["functional_motifs"])

    def test_audit_mw_hydrate_and_expanded_adducts(self) -> None:
        # Aspirin (180.159) + H2O (18.0153) ~= 198.174
        res = chem_cli.audit_mw_against_note(180.159, 198.17)
        self.assertEqual(res["status"], "ADDUCT_OR_SALT_MATCH")
        adducts = [a["adduct"] for a in res["adduct_matches"]]
        self.assertIn("·H2O", adducts)

        # TsOH adduct (+172.202)
        res_tsoh = chem_cli.audit_mw_against_note(180.159, 352.36)
        self.assertEqual(res_tsoh["status"], "ADDUCT_OR_SALT_MATCH")
        self.assertIn("·TsOH (C7H8O3S)", [a["adduct"] for a in res_tsoh["adduct_matches"]])

        # DMSO solvate (+78.133)
        res_dmso = chem_cli.audit_mw_against_note(180.159, 258.29)
        self.assertEqual(res_dmso["status"], "ADDUCT_OR_SALT_MATCH")
        self.assertIn("·DMSO", [a["adduct"] for a in res_dmso["adduct_matches"]])

    def test_audit_mw_structural_delta(self) -> None:
        # Missing one CH2 (~14.0266)
        res = chem_cli.audit_mw_against_note(180.159, 194.186)
        self.assertEqual(res["status"], "MISMATCH_REVIEW_REQUIRED")
        hyps = [h["hypothesis"] for h in res["structural_hypotheses"]]
        self.assertTrue(any("+CH2" in h for h in hyps))

    def test_render_reaction_and_byproducts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res = chem_cli.render_reaction(
                reactants=["Oc1ccccc1C(=O)O", "CC(=O)OC(C)=O"],
                products=["CC(=O)Oc1ccccc1C(=O)O"],
                out_dir=tmp,
                name="aspirin_rxn",
            )
            self.assertTrue(res["valid"])
            self.assertTrue(Path(res["preview_png"]).is_file())
            self.assertTrue(Path(res["preview_svg"]).is_file())
            self.assertEqual(
                res["element_delta_product_minus_reactant"],
                {"C": -2, "H": -4, "O": -2},
            )
            self.assertIn("AcOH", res["likely_byproducts"])

            bad = chem_cli.render_reaction(
                reactants=["INVALID_SMILES"],
                products=["CCO"],
                out_dir=tmp,
            )
            self.assertFalse(bad["valid"])
            self.assertIn("error", bad)

    def test_compare_isomers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res = chem_cli.compare_structures(
                ["Fc1cccc(C(=O)O)c1", "Fc1ccc(C(=O)O)cc1"],
                labels=["3-F", "4-F"],
                out_dir=tmp,
                name="f_isomers",
            )
            self.assertTrue(res["valid"])
            self.assertEqual(res["relationship"], "ISOMERS")
            self.assertTrue(res["mcs_smarts"])
            self.assertEqual(len(res["candidates"]), 2)
            self.assertTrue(Path(res["preview_png"]).is_file())
            self.assertTrue(Path(res["preview_svg"]).is_file())

    def test_audit_table_and_one_shot_render(self) -> None:
        payload = {
            "ref_name": "salicylic_acid",
            "solvent_vol_ml": 10.0,
            "actual_product_g": 1.45,
            "rows": [
                {
                    "role": "reactant",
                    "name": "salicylic_acid",
                    "smiles": "Oc1ccccc1C(=O)O",
                    "note_mw": 138.12,
                    "eq": 1.0,
                    "mass_g": 1.3812,
                },
                {
                    "role": "reactant",
                    "name": "acetic_anhydride",
                    "smiles": "CC(=O)OC(C)=O",
                    "note_mw": 102.09,
                    "eq": 1.5,
                    "mass_g": 1.531,
                },
                {
                    "role": "product",
                    "name": "aspirin",
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "eq": 1.0,
                },
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = chem_cli.audit_table(payload, out_dir=tmp, render_each=True, rxn_name="rxn")
            self.assertEqual(res["ref_name"], "salicylic_acid")
            self.assertAlmostEqual(res["base_1eq_mmol_by_note_mw"], 10.0, places=3)
            self.assertAlmostEqual(res["substrate_molarity_M"], 1.0, places=2)
            prod = res["theoretical_products"][0]
            self.assertAlmostEqual(prod["theoretical_100pct_g"], 1.8016, places=2)
            self.assertGreater(prod["yield_pct"], 75.0)
            self.assertIn("reaction_preview", res)
            self.assertTrue(Path(res["reaction_preview"]["preview_png"]).is_file())
            self.assertTrue(Path(res["rows"][0]["preview_png"]).is_file())

    def test_audit_table_molarity_vol_ul_and_limiting_warning(self) -> None:
        payload = {
            "ref_name": "substrate_a",
            "rows": [
                {
                    "role": "reactant",
                    "name": "substrate_a",
                    "smiles": "Oc1ccccc1C(=O)O",
                    "eq": 1.0,
                    "molarity_M": 1.0,
                    "vol_ml": 5.0,  # 5.0 mmol
                },
                {
                    "role": "reactant",
                    "name": "reagent_b",
                    "smiles": "CC(=O)OC(C)=O",
                    "eq": 1.0,
                    "vol_ul": 200.0,
                    "density": 1.08,  # 216 mg -> ~2.12 mmol (actually limiting!)
                },
                {
                    "role": "product",
                    "name": "aspirin",
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "eq": 1.0,
                },
            ],
        }
        res = chem_cli.audit_table(payload)
        self.assertIn("limiting_reagent_warning", res)
        self.assertIn("reagent_b", res["limiting_reagent_warning"])

        # Omitted ref_name auto-picks reagent_b
        payload_auto = dict(payload)
        del payload_auto["ref_name"]
        res_auto = chem_cli.audit_table(payload_auto)
        self.assertEqual(res_auto["ref_name"], "reagent_b")
        self.assertNotIn("limiting_reagent_warning", res_auto)

    def test_stoichiometry_anomaly_warnings(self) -> None:
        res_mild = chem_cli.calculate_stoichiometry(mw=180.16, mmol=10.0, actual_g=1.85)
        self.assertGreater(res_mild["yield_percentage"], 100.0)
        self.assertLessEqual(res_mild["yield_percentage"], 105.0)
        self.assertIn("anomaly_warning", res_mild)

        res_high = chem_cli.calculate_stoichiometry(mw=180.16, mmol=10.0, actual_g=2.1)
        self.assertGreater(res_high["yield_percentage"], 105.0)
        self.assertIn("anomaly_warning", res_high)

    def test_prep_image_and_custom_crop(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src = tmp_path / "sample.png"
            Image.new("RGB", (400, 300), color=(245, 245, 245)).save(src)
            out_dir = tmp_path / "prep"
            res = chem_cli.prep_image(str(src), str(out_dir), enhance=True)
            self.assertEqual(res["width"], 400)
            self.assertEqual(res["height"], 300)
            self.assertIn("low_contrast_warning", res)
            self.assertTrue(Path(res["upright"]).is_file())
            self.assertTrue(Path(res["enhanced"]).is_file())
            self.assertEqual(len(res["crops"]), 6)

            res_crop = chem_cli.prep_image(
                str(src),
                str(out_dir),
                enhance=True,
                custom_crop="0.1,0.1,0.8,0.8",
                crop_name="table_zone",
            )
            self.assertTrue(Path(res_crop["custom_crop"]).is_file())
            self.assertTrue(Path(res_crop["custom_crop_enhanced"]).is_file())
            self.assertIn("table_zone.png", res_crop["custom_crop"])

            bad_crop = chem_cli.prep_image(str(src), str(out_dir), custom_crop="0.9,0.1,0.2,0.8")
            self.assertIn("error", bad_crop)

    def test_cli_subprocess_utf8(self) -> None:
        cli_path = SCRIPTS_DIR / "chem_cli.py"
        proc = subprocess.run(
            [sys.executable, str(cli_path), "sanitize", "CCO", "--note-mw", "46.07"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=True,
        )
        data = json.loads(proc.stdout)
        self.assertTrue(data["valid"])
        self.assertEqual(data["mw_audit"]["status"], "MATCH")


if __name__ == "__main__":
    unittest.main()
