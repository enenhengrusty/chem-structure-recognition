"""Unit tests for chem_cli.py (v2.1.1)."""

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

    def test_sanitize_invalid_and_empty_smiles(self) -> None:
        res = chem_cli.sanitize_structure("C1(C)(C)(C)(C)C")
        self.assertFalse(res["valid"])
        self.assertIn("error", res)

        empty_res = chem_cli.sanitize_structure("")
        self.assertFalse(empty_res["valid"])
        self.assertIn("error", empty_res)

    def test_sanitize_freebase_vs_salt_and_expanded_motifs(self) -> None:
        # Triethylamine HCl salt (freebase Et3N = 101.19)
        res = chem_cli.sanitize_structure("CCN(CC)CC.Cl", note_mw=101.19)
        self.assertTrue(res["valid"])
        self.assertAlmostEqual(res["parent_mw"], 101.193, places=2)
        self.assertEqual(res["mw_audit"]["status"], "FREEBASE_VS_SALT_MATCH")

        # Organic counterion salt: Et3N + p-toluic acid
        res_org = chem_cli.sanitize_structure("CCN(CC)CC.Cc1ccc(C(=O)O)cc1", note_mw=101.19)
        self.assertTrue(res_org["valid"])
        self.assertEqual(res_org["mw_audit"]["status"], "FREEBASE_VS_SALT_MATCH")

        # Sodium acetate vs neutralized AcOH (60.05)
        res_na = chem_cli.sanitize_structure("CC(=O)[O-].[Na+]", note_mw=60.05)
        self.assertTrue(res_na["valid"])
        self.assertEqual(res_na["mw_audit"]["status"], "FREEBASE_VS_SALT_MATCH")

        # Heteroaryl halide + Boc + sulfonamide
        res2 = chem_cli.sanitize_structure("CC(C)(C)OC(=O)Nc1ccc(S(=O)(=O)N)cc1Br")
        self.assertTrue(res2["valid"])
        self.assertIn("boc_group", res2["functional_motifs"])
        self.assertIn("sulfonamide", res2["functional_motifs"])
        self.assertIn("aryl_halide", res2["functional_motifs"])

        # Anhydride should NOT false-positive as ester; carboxylate should match
        res_anh = chem_cli.sanitize_structure("CC(=O)OC(=O)C")
        self.assertIn("anhydride", res_anh["functional_motifs"])
        self.assertNotIn("ester", res_anh["functional_motifs"])

        res_carb = chem_cli.sanitize_structure("O=C([O-])c1ccccc1.[Na+]")
        self.assertIn("carboxylate", res_carb["functional_motifs"])

    def test_audit_mw_hydrate_and_expanded_adducts(self) -> None:
        res = chem_cli.audit_mw_against_note(180.159, 198.17)
        self.assertEqual(res["status"], "ADDUCT_OR_SALT_MATCH")
        self.assertIn("·H2O", [a["adduct"] for a in res["adduct_matches"]])

        res_tsoh = chem_cli.audit_mw_against_note(180.159, 352.36)
        self.assertEqual(res_tsoh["status"], "ADDUCT_OR_SALT_MATCH")
        self.assertIn("·TsOH (C7H8O3S)", [a["adduct"] for a in res_tsoh["adduct_matches"]])

        res_dmso = chem_cli.audit_mw_against_note(180.159, 258.29)
        self.assertEqual(res_dmso["status"], "ADDUCT_OR_SALT_MATCH")
        self.assertIn("·DMSO", [a["adduct"] for a in res_dmso["adduct_matches"]])

    def test_audit_mw_structural_delta(self) -> None:
        res = chem_cli.audit_mw_against_note(180.159, 194.186)
        self.assertEqual(res["status"], "MISMATCH_REVIEW_REQUIRED")
        hyps = [h["hypothesis"] for h in res["structural_hypotheses"]]
        self.assertTrue(any("+CH2" in h for h in hyps))

    def test_render_reaction_byproducts_agents_and_redox(self) -> None:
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

            # Agents included in element_delta_including_agents
            res_ag = chem_cli.render_reaction(
                reactants=["CC(=O)O"],
                agents=["OCC"],
                products=["CCOC(C)=O"],
                out_dir=tmp,
                name="ester_agents",
            )
            self.assertTrue(res_ag["valid"])
            self.assertEqual(res_ag["element_delta_including_agents"], {"H": -2, "O": -1})
            self.assertIn("H2O", res_ag["likely_byproducts_including_agents"])

            # Redox delta separated from likely_byproducts
            res_ox = chem_cli.render_reaction(
                reactants=["CCO"],
                products=["CC=O"],
                out_dir=tmp,
                name="ox_rxn",
            )
            self.assertEqual(res_ox["redox_change"], "oxidation (-H2)")
            self.assertEqual(res_ox["likely_byproducts"], [])

            bad = chem_cli.render_reaction(
                reactants=["INVALID_SMILES"],
                products=["CCO"],
                out_dir=tmp,
            )
            self.assertFalse(bad["valid"])
            self.assertIn("error", bad)

    def test_compare_isomers_tautomers_stereoisomers_and_invalid_core(self) -> None:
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
            self.assertTrue(all(c["aligned"] for c in res["candidates"]))
            self.assertTrue(Path(res["preview_png"]).is_file())
            self.assertTrue(Path(res["preview_svg"]).is_file())

        # Tautomers must NOT be misclassified as STEREOISOMERS
        res_taut = chem_cli.compare_structures(["O=c1cccc[nH]1", "Oc1ccccn1"])
        self.assertTrue(res_taut["valid"])
        self.assertEqual(res_taut["relationship"], "TAUTOMERS")

        # True stereoisomers
        res_stereo = chem_cli.compare_structures(["C[C@H](O)F", "C[C@@H](O)F"])
        self.assertEqual(res_stereo["relationship"], "STEREOISOMERS")

        # Dummy atoms with different connectivity must be ISOMERS, not STEREOISOMERS
        res_dummy = chem_cli.compare_structures(["*C(C)O", "*OC(C)"])
        self.assertEqual(res_dummy["relationship"], "ISOMERS")

        # Invalid align_core must return valid: False
        bad_core = chem_cli.compare_structures(
            ["Fc1cccc(C(=O)O)c1", "Fc1ccc(C(=O)O)cc1"],
            align_core="NOT_A_SMILES",
        )
        self.assertFalse(bad_core["valid"])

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

    def test_audit_table_true_limiting_yield_and_stoich_vs_eq(self) -> None:
        # 5 mmol salicylic acid vs 2.1158 mmol acetic anhydride with explicit ref_name=salicylic_acid:
        # theoretical yield MUST use true limiting reagent (~0.3812 g), NOT 0.9008 g!
        payload = {
            "ref_name": "salicylic_acid",
            "rows": [
                {
                    "role": "reactant",
                    "name": "salicylic_acid",
                    "smiles": "Oc1ccccc1C(=O)O",
                    "eq": 1.0,
                    "molarity_M": 1.0,
                    "vol_ml": 5.0,
                },
                {
                    "role": "reactant",
                    "name": "acetic_anhydride",
                    "smiles": "CC(=O)OC(C)=O",
                    "eq": 1.0,
                    "vol_ul": 200.0,
                    "density": 1.08,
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
        self.assertEqual(res["limiting_reagent"], "acetic_anhydride")
        self.assertAlmostEqual(res["theoretical_products"][0]["theoretical_100pct_g"], 0.3812, places=3)

        # Excess reagent: planned eq=1.5, stoich=1.0, actual 14 mmol vs 10 mmol -> S1 stays limiting, NO false warning
        payload_excess = {
            "ref_name": "S1",
            "rows": [
                {"role": "reactant", "name": "S1", "smiles": "Oc1ccccc1C(=O)O", "eq": 1.0, "mmol": 10.0},
                {"role": "reactant", "name": "S2_excess", "smiles": "CC(=O)OC(C)=O", "eq": 1.5, "stoich": 1.0, "mmol": 14.0},
                {"role": "product", "name": "P", "smiles": "CC(=O)Oc1ccccc1C(=O)O", "eq": 1.0},
            ],
        }
        res_ex = chem_cli.audit_table(payload_excess)
        self.assertNotIn("limiting_reagent_warning", res_ex)
        self.assertEqual(res_ex["limiting_reagent"], "S1")

        # Duplicate reactant names still trigger limiting_reagent_warning & use 2 mmol
        payload_dup = {
            "ref_name": "A",
            "rows": [
                {"role": "reactant", "name": "A", "smiles": "Oc1ccccc1C(=O)O", "eq": 1.0, "mmol": 5.0},
                {"role": "reactant", "name": "A", "smiles": "CC(=O)OC(C)=O", "eq": 1.0, "mmol": 2.0},
                {"role": "product", "name": "P", "smiles": "CC(=O)Oc1ccccc1C(=O)O", "eq": 1.0},
            ],
        }
        res_dup = chem_cli.audit_table(payload_dup)
        self.assertIn("limiting_reagent_warning", res_dup)
        self.assertAlmostEqual(res_dup["limiting_1eq_mmol_rdkit"], 2.0, places=3)

    def test_audit_table_validation_and_multiproduct(self) -> None:
        # eq=0, purity=95, mass without MW on ref -> clean error dicts (no exception)
        self.assertIn("error", chem_cli.audit_table({"ref_name": "X", "rows": [{"role": "reactant", "name": "X", "smiles": "CCO", "mass_mg": 100, "eq": 0}]}))
        self.assertIn("error", chem_cli.audit_table({"ref_name": "X", "rows": [{"role": "reactant", "name": "X", "smiles": "CCO", "mass_mg": 100, "purity": 95}]}))
        self.assertIn("error", chem_cli.audit_table({"ref_name": "X", "rows": [{"role": "reactant", "name": "X", "mass_mg": 100, "eq": 1.0}]}))

        # molarity_M + vol_ml without MW computes actual_mmol_rdkit
        res_mol = chem_cli.audit_table({
            "rows": [
                {"role": "reactant", "name": "BuLi", "molarity_M": 2.5, "vol_ml": 2.0, "eq": 1.0},
                {"role": "product", "name": "P", "smiles": "CCO", "eq": 1.0},
            ]
        })
        self.assertNotIn("error", res_mol)
        self.assertAlmostEqual(res_mol["rows"][0]["actual_mmol_rdkit"], 5.0, places=4)

        # Multi-product should NOT duplicate top-level actual_product_g across both products
        res_mp = chem_cli.audit_table({
            "ref_name": "S1",
            "actual_product_g": 1.2,
            "rows": [
                {"role": "reactant", "name": "S1", "smiles": "Oc1ccccc1C(=O)O", "eq": 1.0, "mmol": 10.0},
                {"role": "product", "name": "P1", "smiles": "CCOC(=O)c1ccccc1O", "eq": 1.0},
                {"role": "product", "name": "P2", "smiles": "O", "eq": 1.0},
            ],
        })
        self.assertIn("yield_note", res_mp)
        self.assertNotIn("yield_pct", res_mp["theoretical_products"][0])
        self.assertNotIn("yield_pct", res_mp["theoretical_products"][1])

    def test_stoichiometry_anomaly_warnings_and_small_scale(self) -> None:
        res_mild = chem_cli.calculate_stoichiometry(mw=180.16, mmol=10.0, actual_g=1.85)
        self.assertGreater(res_mild["yield_percentage"], 100.0)
        self.assertLessEqual(res_mild["yield_percentage"], 105.0)
        self.assertIn("anomaly_warning", res_mild)

        res_high = chem_cli.calculate_stoichiometry(mw=180.16, mmol=10.0, actual_g=2.1)
        self.assertGreater(res_high["yield_percentage"], 105.0)
        self.assertIn("anomaly_warning", res_high)

        # Small scale: 0.0001 mmol * 180.16 = 0.000018016 g; actual 0.000015 g -> ~83.26% (NOT 0%)
        res_small = chem_cli.calculate_stoichiometry(mw=180.16, mmol=0.0001, actual_g=0.000015)
        self.assertAlmostEqual(res_small["yield_percentage"], 83.26, places=1)
        self.assertGreater(res_small["theoretical_yield_g"], 0.0)

    def test_prep_image_safe_filename_and_custom_crop(self) -> None:
        # Distinct Unicode names must not collide; Windows reserved names prefixed
        self.assertNotEqual(chem_cli._safe_filename("阿司匹林"), chem_cli._safe_filename("水杨酸"))
        self.assertNotEqual(chem_cli._safe_filename("A/B"), chem_cli._safe_filename("A B"))
        self.assertTrue(chem_cli._safe_filename("CON").startswith("_"))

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

            # --crop-name upright must NOT overwrite upright.png
            res_crop = chem_cli.prep_image(
                str(src),
                str(out_dir),
                enhance=True,
                custom_crop="0.1,0.1,0.8,0.8",
                crop_name="upright",
            )
            self.assertIn("crop_upright.png", res_crop["custom_crop"])
            self.assertNotEqual(res_crop["custom_crop"], res_crop["upright"])

            bad_crop = chem_cli.prep_image(str(src), str(out_dir), custom_crop="0.9,0.1,0.2,0.8")
            self.assertIn("error", bad_crop)

    def test_cli_subprocess_utf8_and_nonzero_exit_on_error(self) -> None:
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

        proc_err = subprocess.run(
            [sys.executable, str(cli_path), "sanitize", ""],
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertNotEqual(proc_err.returncode, 0)
        err_data = json.loads(proc_err.stdout)
        self.assertFalse(err_data["valid"])


if __name__ == "__main__":
    unittest.main()
