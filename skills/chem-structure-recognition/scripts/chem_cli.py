"""
chem_cli.py - Antigravity Chemistry Self-Correction & Preview CLI (v2.1.1)
==========================================================================
Deterministic local Python 3.10+ + RDKit + OpenCV/PIL helper providing:
  1. prep:            EXIF-aware upright rotation, contrast enhancement & high-res tile crops
  2. sanitize:        RDKit valence/Huckel validation, functional motif SMARTS,
                      MW reverse-correction (hydrates/salts/freebase/deltas), and ACS 1996 PNG+SVG previews
  3. render-reaction: Reaction scheme PNG+SVG rendering, elemental delta & byproduct/redox inference
  4. compare:         Auto-MCS core alignment, difference highlighting & tautomer/isomer classification
  5. audit-table:     One-shot stoichiometry table, true limiting-reagent audit & optional reaction/row rendering
  6. stoichiometry:   Quick theoretical yield & >100% solvent/salt anomaly detector
"""

import argparse
from collections import Counter
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
from PIL import Image, ImageOps
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.MolStandardize import rdMolStandardize

# Common hydrate / solvate / salt mass offsets (g/mol)
COMMON_ADDUCTS: List[Tuple[str, float]] = [
    ("·0.5H2O", 9.0076),
    ("·H2O", 18.0153),
    ("·1.5H2O", 27.0229),
    ("·2H2O", 36.0306),
    ("·3H2O", 54.0459),
    ("·4H2O", 72.0612),
    ("·5H2O", 90.0765),
    ("·6H2O", 108.0918),
    ("·HCl", 36.4609),
    ("·2HCl", 72.9219),
    ("·3HCl", 109.3828),
    ("·HBr", 80.9119),
    ("·2HBr", 161.8238),
    ("·0.5H2SO4", 49.0392),
    ("·H2SO4", 98.0785),
    ("·H3PO4", 97.9952),
    ("·HNO3", 63.0128),
    ("·TFA (C2HF3O2)", 114.0233),
    ("·2TFA", 228.0466),
    ("·AcOH", 60.0520),
    ("·HCOOH", 46.0254),
    ("·MSA (CH4O3S)", 96.1060),
    ("·TsOH (C7H8O3S)", 172.2020),
    ("·TsOH·H2O", 190.2173),
    ("·0.5(COOH)2", 45.0175),
    ("·(COOH)2", 90.0349),
    ("·fumarate/maleate", 116.0722),
    ("·0.5EtOAc", 44.0526),
    ("·MeOH", 32.0419),
    ("·EtOH", 46.0684),
    ("·0.5DCM", 42.4663),
    ("·DCM", 84.9326),
    ("·CHCl3", 119.3776),
    ("·THF", 72.1066),
    ("·DMF", 73.0947),
    ("·DMSO", 78.1330),
    ("·Et2O", 74.1216),
    ("·MeCN", 41.0525),
    ("·0.5dioxane", 44.0529),
    ("·1,4-dioxane", 88.1057),
    ("·toluene", 92.1402),
    ("Li+ salt (-H +Li)", 5.9330),
    ("Na+ salt (-H +Na)", 21.9818),
    ("K+ salt (-H +K)", 38.0904),
    ("NH4+ salt (+NH3)", 17.0305),
]

# Common topological misrecognition mass deltas (g/mol)
STRUCTURAL_DELTAS: List[Tuple[str, float]] = [
    ("+CH2 (少画一个亚甲基)", 14.0266),
    ("-CH2 (多画一个亚甲基)", -14.0266),
    ("+H2 (漏画不饱和度/双键)", 2.0159),
    ("-H2 (多画不饱和度/双键)", -2.0159),
    ("+O (漏画一个氧原子)", 15.9994),
    ("-O (多画一个氧原子)", -15.9994),
    ("+N vs CH (氮规则: 多一个N少一个CH)", 1.0005),
    ("-N vs CH (氮规则: 少一个N多一个CH)", -1.0005),
    ("+O vs NH (O与NH互误)", 0.9840),
    ("-O vs NH (NH与O互误)", -0.9840),
    ("+F vs H (漏画一个氟)", 17.9905),
    ("-F vs H (多画一个氟)", -17.9905),
    ("+Cl vs H (漏画一个氯)", 34.4451),
    ("-Cl vs H (多画一个氯)", -34.4451),
    ("+Br vs H (漏画一个溴)", 78.8961),
    ("-Br vs H (多画一个溴)", -78.8961),
    ("+I vs H (漏画一个碘)", 125.8965),
    ("-I vs H (多画一个碘)", -125.8965),
    ("+NH2 vs H (漏画一个氨基)", 15.0147),
    ("-NH2 vs H (多画一个氨基)", -15.0147),
    ("+OMe vs H (漏画一个甲氧基)", 30.0260),
    ("-OMe vs H (多画一个甲氧基)", -30.0260),
    ("+Ph vs H (漏画一个苯基)", 76.0972),
    ("-Ph vs H (多画一个苯基)", -76.0972),
    ("+Ac vs H (漏画一个乙酰基)", 42.0373),
    ("-Ac vs H (多画一个乙酰基)", -42.0373),
    ("+Boc vs H (漏画一个Boc)", 100.1165),
    ("-Boc vs H (多画一个Boc)", -100.1165),
    ("+CF3 vs CH3 (三氟甲基与甲基互误)", 53.9714),
    ("-CF3 vs CH3 (甲基与三氟甲基互误)", -53.9714),
    ("+S vs O (硫与氧互误)", 16.0656),
    ("-S vs O (氧与硫互误)", -16.0656),
    ("+C=O (漏画一个羰基)", 28.0101),
    ("-C=O (多画一个羰基)", -28.0101),
]

# Deterministic SMARTS patterns for acid-base & reactivity motifs
FUNCTIONAL_MOTIF_SMARTS: Dict[str, str] = {
    "primary_aliphatic_amine": "[NX3;H2;!$(NC=O);!$(Nc)]",
    "secondary_aliphatic_amine": "[NX3;H1;!$(NC=O);!$(Nc)]([#6])[#6]",
    "tertiary_aliphatic_amine": "[NX3;H0;!$(NC=O);!$(Nc)]([#6])([#6])[#6]",
    "aniline_nh2": "[NX3;H2][c]",
    "aromatic_aza_n_pyridine_like": "[nX2;r5,r6]",
    "aromatic_nh_pyrrole_like": "[nH;r5,r6]",
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "carboxylate": "[CX3](=O)[O-]",
    "sulfonic_acid": "[SX4](=O)(=O)[OX2H1]",
    "phenol": "[OX2H1][c]",
    "aliphatic_alcohol": "[OX2H1][CX4]",
    "aldehyde": "[CX3H1](=O)[#6]",
    "ketone": "[#6][CX3](=O)[#6]",
    "ester": "[#6][CX3](=O)[OX2][#6;!$(C=O)]",
    "amide": "[NX3][CX3](=O)[#6]",
    "boc_group": "[NX3,OX2]C(=O)OC(C)(C)C",
    "carbamate": "[NX3][CX3](=O)[OX2][#6]",
    "urea": "[NX3][CX3](=O)[NX3]",
    "sulfonamide": "[SX4](=O)(=O)[NX3]",
    "sulfonyl_chloride": "[SX4](=O)(=O)Cl",
    "sulfonyl_ester": "[OX2][SX4](=O)(=O)[#6]",
    "acyl_chloride": "[CX3](=O)Cl",
    "anhydride": "[CX3](=O)[OX2][CX3](=O)",
    "enaminone": "[NX3][CX3]=[CX3][CX3](=O)",
    "michael_acceptor": "[$([CX3]=[CX3][CX3]=O),$([CX3]=[CX3]C#N)]",
    "epoxide": "[OX2r3]1[#6r3][#6r3]1",
    "alkene": "[CX3]=[CX3]",
    "alkyne": "[CX2]#[CX2]",
    "imine_or_oxime": "[CX3]=[NX2]",
    "aryl_halide": "[F,Cl,Br,I][c]",
    "alkyl_halide": "[Cl,Br,I][CX4]",
    "boronic_acid_or_ester": "[BX3]([OX2])[OX2]",
    "azide": "[NX1]~[NX2]~[NX2]",
    "peroxide_bond": "[OX2][OX2]",
    "nitro": "[NX3+](=O)[O-]",
    "nitrile": "[CX2]#[NX1]",
    "thiol": "[SX2H1]",
    "thioether": "[#6][SX2][#6]",
    "silyl_group": "[Si]",
    "hydrazine_or_hydrazide": "[NX3][NX3]",
}

# Common counterions & solvates (canonical SMILES) to avoid mistaking counterions for parent
COMMON_COUNTERIONS_OR_SOLVATES = {
    "Cl", "[Cl-]", "Br", "[Br-]", "I", "[I-]", "F", "[F-]",
    "[Na+]", "[K+]", "[Li+]", "[NH4+]", "N", "O",
    "CC(=O)O", "CC(=O)[O-]",
    "O=C(O)C(F)(F)F", "O=C([O-])C(F)(F)F",
    "CS(=O)(=O)O", "CS(=O)(=O)[O-]",
    "Cc1ccc(S(=O)(=O)O)cc1", "Cc1ccc(S(=O)(=O)[O-])cc1",
    "O=S(=O)(O)O", "O=S(=O)([O-])O", "O=S(=O)([O-])[O-]",
    "O=C(O)C(=O)O", "O=C([O-])C(=O)O",
    "CS(C)=O", "CN(C)C=O", "CO", "CCO", "ClCCl", "CCOC(C)=O", "C1CCOC1",
}

# Common small-molecule byproduct element counts for reaction delta inference
COMMON_BYPRODUCTS: List[Tuple[str, Dict[str, int]]] = [
    ("H2O", {"H": 2, "O": 1}),
    ("HCl", {"H": 1, "Cl": 1}),
    ("HBr", {"H": 1, "Br": 1}),
    ("HI", {"H": 1, "I": 1}),
    ("HF", {"H": 1, "F": 1}),
    ("NH3", {"H": 3, "N": 1}),
    ("MeOH", {"C": 1, "H": 4, "O": 1}),
    ("EtOH", {"C": 2, "H": 6, "O": 1}),
    ("AcOH", {"C": 2, "H": 4, "O": 2}),
    ("Me2NH", {"C": 2, "H": 7, "N": 1}),
    ("CO2", {"C": 1, "O": 2}),
    ("CO", {"C": 1, "O": 1}),
    ("SO2", {"S": 1, "O": 2}),
    ("N2", {"N": 2}),
    ("NaCl", {"Na": 1, "Cl": 1}),
    ("KCl", {"K": 1, "Cl": 1}),
    ("KBr", {"K": 1, "Br": 1}),
    ("NaBr", {"Na": 1, "Br": 1}),
]

WINDOWS_RESERVED_NAMES = (
    {"CON", "PRN", "AUX", "NUL"}
    | {f"COM{i}" for i in range(1, 10)}
    | {f"LPT{i}" for i in range(1, 10)}
)

RESERVED_PREP_STEMS = {
    "upright",
    "enhanced",
    "top_half",
    "bottom_half",
    "quad_tl",
    "quad_tr",
    "quad_bl",
    "quad_br",
}

_UNCHARGER = rdMolStandardize.Uncharger()
_TAUTOMER_ENUM = rdMolStandardize.TautomerEnumerator()


def _to_posix(path: Path) -> str:
    return path.resolve().as_posix()


def _safe_filename(name: str, default: str = "item") -> str:
    raw = str(name).strip()
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", raw).strip("._-")
    if not cleaned:
        cleaned = default
    if cleaned != raw:
        digest = hashlib.sha1(raw.encode("utf-8")).hexdigest()[:6]
        cleaned = f"{cleaned}_{digest}"
    if cleaned.split(".")[0].upper() in WINDOWS_RESERVED_NAMES:
        cleaned = f"_{cleaned}"
    return cleaned


def _parse_num(
    val: Any,
    field_name: str,
    positive: bool = False,
    non_negative: bool = False,
) -> Tuple[Optional[float], Optional[str]]:
    if val is None:
        return None, None
    if isinstance(val, bool):
        return None, f"Invalid numeric value for '{field_name}': boolean is not allowed."
    try:
        num = float(val)
    except (TypeError, ValueError):
        return None, f"Invalid numeric value for '{field_name}': {val!r}"
    if not math.isfinite(num):
        return None, f"Invalid numeric value for '{field_name}': must be finite (got {val!r})."
    if positive and num <= 0:
        return None, f"Invalid value for '{field_name}': must be > 0 (got {num})."
    if non_negative and num < 0:
        return None, f"Invalid value for '{field_name}': must be >= 0 (got {num})."
    return num, None


def _parse_smiles(smiles: Any) -> Tuple[Optional[Chem.Mol], Optional[str]]:
    if not isinstance(smiles, str) or not smiles.strip():
        return None, "Empty or non-string SMILES is not allowed."
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None or mol.GetNumAtoms() == 0:
        return None, f"Chem.MolFromSmiles failed to parse non-empty molecule: {smiles!r}"
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        return None, f"Sanitization / valence error: {exc}"
    return mol, None


def detect_functional_motifs(mol: Chem.Mol) -> List[str]:
    found: List[str] = []
    for name, smarts in FUNCTIONAL_MOTIF_SMARTS.items():
        pat = Chem.MolFromSmarts(smarts)
        if pat is not None and mol.HasSubstructMatch(pat):
            found.append(name)
    return found


def _inspect_fragments(mol: Chem.Mol) -> Tuple[Optional[str], Optional[float], List[Dict[str, Any]]]:
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(frags) <= 1:
        return None, None, []

    candidates: List[Dict[str, Any]] = []
    non_counterions: List[Tuple[Chem.Mol, str, float]] = []
    all_frags: List[Tuple[Chem.Mol, str, float]] = []

    for frag in frags:
        try:
            Chem.SanitizeMol(frag)
        except Exception:
            pass
        raw_smi = Chem.MolToSmiles(frag, isomericSmiles=True)
        raw_mw = Descriptors.MolWt(frag)
        candidates.append({"smiles": raw_smi, "mw": raw_mw, "neutralized": False})
        all_frags.append((frag, raw_smi, raw_mw))

        try:
            u_frag = _UNCHARGER.uncharge(frag)
            Chem.SanitizeMol(u_frag)
            u_smi = Chem.MolToSmiles(u_frag, isomericSmiles=True)
            u_mw = Descriptors.MolWt(u_frag)
            if u_smi != raw_smi:
                candidates.append({"smiles": u_smi, "mw": u_mw, "neutralized": True})
        except Exception:
            u_smi = raw_smi

        if raw_smi not in COMMON_COUNTERIONS_OR_SOLVATES and u_smi not in COMMON_COUNTERIONS_OR_SOLVATES:
            non_counterions.append((frag, raw_smi, raw_mw))

    pool = non_counterions if non_counterions else all_frags
    parent_mol, parent_smi, parent_mw = max(pool, key=lambda t: (t[0].GetNumHeavyAtoms(), t[2]))
    return parent_smi, parent_mw, candidates


def audit_mw_against_note(
    calc_mw: float,
    note_mw: float,
    parent_mw: Optional[float] = None,
    fragment_candidates: Optional[List[Dict[str, Any]]] = None,
) -> dict:
    diff = round(note_mw - calc_mw, 4)
    abs_diff = abs(diff)
    result: Dict[str, Any] = {
        "calc_mw": round(calc_mw, 3),
        "note_mw": note_mw,
        "delta_note_minus_calc": diff,
    }
    if abs_diff <= 0.08:
        result["status"] = "MATCH"
        result["message"] = "手写分子量与 RDKit 计算值高度一致。"
        return result

    if parent_mw is not None and abs(parent_mw - note_mw) <= 0.08:
        result["status"] = "FREEBASE_VS_SALT_MATCH"
        result["parent_mw"] = round(parent_mw, 3)
        result["message"] = (
            "手写 MW 与主片段游离态 (freebase/parent) 一致，而输入 SMILES 含反离子或溶剂合物。"
        )
        return result

    if fragment_candidates:
        for cand in fragment_candidates:
            if abs(cand["mw"] - note_mw) <= 0.08:
                result["status"] = "FREEBASE_VS_SALT_MATCH"
                result["parent_mw"] = round(parent_mw, 3) if parent_mw is not None else round(cand["mw"], 3)
                result["matched_fragment_smiles"] = cand["smiles"]
                result["matched_fragment_mw"] = round(cand["mw"], 3)
                result["message"] = (
                    "手写 MW 与多片段体系中的某一主片段/中和游离态一致，而输入 SMILES 含反离子或溶剂合物。"
                )
                return result

    adduct_hits = []
    for label, offset in COMMON_ADDUCTS:
        if abs((calc_mw + offset) - note_mw) <= 0.15:
            adduct_hits.append({
                "adduct": label,
                "expected_mw": round(calc_mw + offset, 3),
                "residual": round((calc_mw + offset) - note_mw, 3),
            })

    struct_hits = []
    for label, offset in STRUCTURAL_DELTAS:
        if abs((calc_mw + offset) - note_mw) <= 0.25:
            struct_hits.append({
                "hypothesis": label,
                "expected_mw": round(calc_mw + offset, 3),
                "residual": round((calc_mw + offset) - note_mw, 3),
            })

    if adduct_hits:
        result["status"] = "ADDUCT_OR_SALT_MATCH"
        result["message"] = "手写 MW 与游离态不符，但高度匹配结晶水/成盐形态，请核对试剂瓶签。"
        result["adduct_matches"] = adduct_hits
    elif abs_diff <= 0.5:
        result["status"] = "MINOR_ROUNDING_OR_ATOM_WEIGHT_DIFF"
        result["message"] = f"存在轻微偏差 ({diff:+.3f})，多为四舍五入或原子量表精度差异。"
    else:
        result["status"] = "MISMATCH_REVIEW_REQUIRED"
        result["message"] = f"手写 MW 与结构偏差 {diff:+.3f}，请优先排查结构识别错误、结晶水或成盐状态。"

    if struct_hits:
        result["structural_hypotheses"] = struct_hits
    return result


def _render_mol_previews(
    mol: Chem.Mol, out_dir: Path, name: str, width: int = 420, height: int = 280
) -> Dict[str, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    safe_name = _safe_filename(name, "mol")
    AllChem.Compute2DCoords(mol)
    mean_bl = rdMolDraw2D.MeanBondLength(mol) if mol.GetNumBonds() > 0 else 1.5

    png_path = out_dir / f"{safe_name}.png"
    d_png = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts_png = d_png.drawOptions()
    rdMolDraw2D.SetACS1996Mode(opts_png, mean_bl)
    opts_png.fixedBondLength = -1.0
    opts_png.clearBackground = True
    opts_png.padding = 0.08
    d_png.DrawMolecule(mol)
    d_png.FinishDrawing()
    png_path.write_bytes(d_png.GetDrawingText())

    svg_path = out_dir / f"{safe_name}.svg"
    d_svg = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts_svg = d_svg.drawOptions()
    rdMolDraw2D.SetACS1996Mode(opts_svg, mean_bl)
    opts_svg.fixedBondLength = -1.0
    opts_svg.clearBackground = True
    opts_svg.padding = 0.08
    d_svg.DrawMolecule(mol)
    d_svg.FinishDrawing()
    svg_text = d_svg.GetDrawingText()
    idx = svg_text.find("<svg")
    if idx != -1:
        svg_text = svg_text[idx:]
    svg_path.write_text(svg_text, encoding="utf-8")

    return {
        "preview_png": _to_posix(png_path),
        "preview_svg": _to_posix(svg_path),
    }


def _clahe_enhance_rgb(img: Image.Image) -> Image.Image:
    bgr = cv2.cvtColor(np.array(img), cv2.COLOR_RGB2BGR)
    lab = cv2.cvtColor(bgr, cv2.COLOR_BGR2LAB)
    l_chan, a_chan, b_chan = cv2.split(lab)
    clahe = cv2.createCLAHE(clipLimit=2.2, tileGridSize=(8, 8))
    l_enh = clahe.apply(l_chan)
    enh_rgb = cv2.cvtColor(cv2.merge((l_enh, a_chan, b_chan)), cv2.COLOR_LAB2RGB)
    return Image.fromarray(enh_rgb)


def prep_image(
    img_path: str,
    out_dir: str,
    rotate_deg: int = 0,
    enhance: bool = False,
    custom_crop: Optional[str] = None,
    crop_name: str = "custom_crop",
) -> dict:
    src = Path(img_path)
    if not src.is_file():
        return {"error": f"Image file not found: {img_path}"}

    try:
        with Image.open(src) as opened:
            img = ImageOps.exif_transpose(opened).convert("RGB")
    except Exception as exc:
        return {"error": f"Failed to open/decode image: {exc}"}

    dst_dir = Path(out_dir)
    dst_dir.mkdir(parents=True, exist_ok=True)

    if rotate_deg in (90, 180, 270):
        img = img.rotate(rotate_deg, expand=True)

    w, h = img.size
    upright_path = dst_dir / "upright.png"
    img.save(upright_path)

    outputs: Dict[str, Any] = {
        "upright": _to_posix(upright_path),
        "width": w,
        "height": h,
    }

    gray = np.array(img.convert("L"), dtype=np.float32)
    bg_median = float(np.median(gray))
    stroke_dark = float(np.percentile(gray, 3))
    stroke_contrast = round(bg_median - stroke_dark, 1)
    outputs["bg_median_gray"] = round(bg_median, 1)
    outputs["stroke_contrast"] = stroke_contrast
    if stroke_contrast < 55.0:
        outputs["low_contrast_warning"] = (
            "Contrast is low; inspect enhanced image for faint strokes or bleed-through."
        )

    if enhance:
        enh_path = dst_dir / "enhanced.png"
        _clahe_enhance_rgb(img).save(enh_path)
        outputs["enhanced"] = _to_posix(enh_path)

    if custom_crop:
        try:
            parts = [float(x.strip()) for x in custom_crop.split(",")]
        except ValueError:
            return {"error": "custom_crop must contain 4 numeric floats: x1,y1,x2,y2"}
        if len(parts) != 4:
            return {"error": "custom_crop must be x1,y1,x2,y2 (normalized 0..1)"}
        x1, y1, x2, y2 = parts
        if not all(math.isfinite(v) for v in parts) or not (0.0 <= x1 < x2 <= 1.0 and 0.0 <= y1 < y2 <= 1.0):
            return {"error": "custom_crop coordinates must satisfy 0 <= x1 < x2 <= 1 and 0 <= y1 < y2 <= 1"}
        box = (int(w * x1), int(h * y1), int(w * x2), int(h * y2))
        safe_crop_name = _safe_filename(crop_name, "custom_crop")
        if crop_name.strip().lower() in RESERVED_PREP_STEMS or safe_crop_name.lower() in RESERVED_PREP_STEMS:
            safe_crop_name = f"crop_{safe_crop_name}"
        cropped = img.crop(box)
        crop_path = dst_dir / f"{safe_crop_name}.png"
        cropped.save(crop_path)
        outputs["custom_crop"] = _to_posix(crop_path)
        if enhance:
            crop_enh_path = dst_dir / f"{safe_crop_name}_enhanced.png"
            _clahe_enhance_rgb(cropped).save(crop_enh_path)
            outputs["custom_crop_enhanced"] = _to_posix(crop_enh_path)
        return outputs

    regions = {
        "top_half": (0.0, 0.0, 1.0, 0.55),
        "bottom_half": (0.0, 0.45, 1.0, 1.0),
        "quad_tl": (0.0, 0.0, 0.55, 0.55),
        "quad_tr": (0.45, 0.0, 1.0, 0.55),
        "quad_bl": (0.0, 0.45, 0.55, 1.0),
        "quad_br": (0.45, 0.45, 1.0, 1.0),
    }
    crops: Dict[str, str] = {}
    for key, (x1, y1, x2, y2) in regions.items():
        box = (int(w * x1), int(h * y1), int(w * x2), int(h * y2))
        p = dst_dir / f"{key}.png"
        img.crop(box).save(p)
        crops[key] = _to_posix(p)
    outputs["crops"] = crops
    return outputs


def sanitize_structure(
    smiles: str,
    note_mw: Optional[float] = None,
    out_dir: Optional[str] = None,
    name: str = "mol",
    width: int = 420,
    height: int = 280,
) -> dict:
    mol, err = _parse_smiles(smiles)
    if err or mol is None:
        return {"valid": False, "error": err or "Invalid SMILES"}

    if note_mw is not None:
        note_mw_val, mw_err = _parse_num(note_mw, "note_mw", positive=True)
        if mw_err:
            return {"valid": False, "error": mw_err}
    else:
        note_mw_val = None

    mw_raw = Descriptors.MolWt(mol)
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    parent_smiles, parent_mw, fragment_candidates = _inspect_fragments(mol)

    res: Dict[str, Any] = {
        "valid": True,
        "canon_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
        "inchikey": Chem.MolToInchiKey(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": round(mw_raw, 3),
        "exact_mw": round(Descriptors.ExactMolWt(mol), 4),
        "logp": round(Descriptors.MolLogP(mol), 2),
        "tpsa": round(Descriptors.TPSA(mol), 2),
        "hbd": Descriptors.NumHDonors(mol),
        "hba": Descriptors.NumHAcceptors(mol),
        "rot_bonds": Descriptors.NumRotatableBonds(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "formal_charge": Chem.GetFormalCharge(mol),
        "chiral_centers": [{"atom_idx": i, "descriptor": d} for i, d in chiral],
        "functional_motifs": detect_functional_motifs(mol),
    }
    if parent_mw is not None and parent_smiles is not None:
        res["parent_smiles"] = parent_smiles
        res["parent_mw"] = round(parent_mw, 3)

    if note_mw_val is not None:
        res["mw_audit"] = audit_mw_against_note(
            mw_raw,
            note_mw_val,
            parent_mw=parent_mw,
            fragment_candidates=fragment_candidates,
        )

    if out_dir:
        res.update(_render_mol_previews(mol, Path(out_dir), name, width=width, height=height))

    return res


def _sum_elements(smiles_list: List[str]) -> Counter:
    total: Counter = Counter()
    for smi in smiles_list:
        m, err = _parse_smiles(smi)
        if err or m is None:
            raise ValueError(err or f"Invalid SMILES in reaction: {smi}")
        m_h = Chem.AddHs(m)
        for atom in m_h.GetAtoms():
            total[atom.GetSymbol()] += 1
    return total


def infer_redox_change(delta: Dict[str, int]) -> Optional[str]:
    if delta == {"H": -2}:
        return "oxidation (-H2)"
    if delta == {"H": 2}:
        return "reduction (+H2)"
    if delta == {"O": 1}:
        return "oxidation (+O)"
    return None


def infer_reaction_byproducts(delta: Dict[str, int]) -> List[str]:
    if not delta:
        return ["balanced (0 net delta)"]

    lost = {el: -cnt for el, cnt in delta.items() if cnt != 0}
    matches: List[str] = []

    for label, counts in COMMON_BYPRODUCTS:
        for mult in (1, 2):
            scaled = {el: cnt * mult for el, cnt in counts.items()}
            if scaled == lost:
                matches.append(label if mult == 1 else f"{mult}*{label}")

    if matches:
        return matches

    for i, (l1, c1) in enumerate(COMMON_BYPRODUCTS):
        for l2, c2 in COMMON_BYPRODUCTS[i:]:
            for m1 in (1, 2):
                for m2 in (1, 2):
                    comb: Dict[str, int] = {}
                    for el, cnt in c1.items():
                        comb[el] = comb.get(el, 0) + cnt * m1
                    for el, cnt in c2.items():
                        comb[el] = comb.get(el, 0) + cnt * m2
                    if comb == lost:
                        p1 = l1 if m1 == 1 else f"{m1}*{l1}"
                        p2 = l2 if m2 == 1 else f"{m2}*{l2}"
                        matches.append(f"{p1} + {p2}")
    return matches


def render_reaction(
    reactants: List[str],
    products: List[str],
    out_dir: str,
    agents: Optional[List[str]] = None,
    name: str = "reaction",
    width: int = 1000,
    height: int = 300,
) -> dict:
    agents = agents or []
    try:
        r_elems = _sum_elements(reactants)
        p_elems = _sum_elements(products)
        a_elems = _sum_elements(agents) if agents else Counter()
        rxn_smarts = f"{'.'.join(reactants)}>{'.'.join(agents)}>{'.'.join(products)}"
        rxn = AllChem.ReactionFromSmarts(rxn_smarts, useSmiles=True)
        if rxn is None:
            return {"valid": False, "error": f"Failed to build reaction from: {rxn_smarts}"}
    except Exception as exc:
        return {"valid": False, "error": str(exc)}

    delta = {}
    for el in sorted(set(r_elems) | set(p_elems)):
        diff = p_elems[el] - r_elems[el]
        if diff != 0:
            delta[el] = diff

    dst_dir = Path(out_dir)
    dst_dir.mkdir(parents=True, exist_ok=True)
    safe_name = _safe_filename(name, "reaction")

    png_path = dst_dir / f"{safe_name}.png"
    d_png = rdMolDraw2D.MolDraw2DCairo(width, height)
    d_png.drawOptions().clearBackground = True
    d_png.drawOptions().padding = 0.08
    d_png.DrawReaction(rxn)
    d_png.FinishDrawing()
    png_path.write_bytes(d_png.GetDrawingText())

    svg_path = dst_dir / f"{safe_name}.svg"
    d_svg = rdMolDraw2D.MolDraw2DSVG(width, height)
    d_svg.drawOptions().clearBackground = True
    d_svg.drawOptions().padding = 0.08
    d_svg.DrawReaction(rxn)
    d_svg.FinishDrawing()
    svg_text = d_svg.GetDrawingText()
    idx = svg_text.find("<svg")
    if idx != -1:
        svg_text = svg_text[idx:]
    svg_path.write_text(svg_text, encoding="utf-8")

    result: Dict[str, Any] = {
        "valid": True,
        "reaction_smiles": rxn_smarts,
        "preview_png": _to_posix(png_path),
        "preview_svg": _to_posix(svg_path),
        "element_delta_product_minus_reactant": delta,
        "likely_byproducts": infer_reaction_byproducts(delta),
    }
    redox = infer_redox_change(delta)
    if redox:
        result["redox_change"] = redox

    if agents:
        ra_elems = r_elems + a_elems
        delta_agents = {}
        for el in sorted(set(ra_elems) | set(p_elems)):
            diff = p_elems[el] - ra_elems[el]
            if diff != 0:
                delta_agents[el] = diff
        result["element_delta_including_agents"] = delta_agents
        result["likely_byproducts_including_agents"] = infer_reaction_byproducts(delta_agents)
        redox_agents = infer_redox_change(delta_agents)
        if redox_agents:
            result["redox_change_including_agents"] = redox_agents

    return result


def compare_structures(
    smiles_list: List[str],
    labels: Optional[List[str]] = None,
    out_dir: Optional[str] = None,
    align_core: Optional[str] = None,
    name: str = "compare",
    sub_width: int = 380,
    sub_height: int = 280,
) -> dict:
    if len(smiles_list) < 2:
        return {"valid": False, "error": "compare requires at least 2 SMILES strings."}

    mols: List[Chem.Mol] = []
    for idx, smi in enumerate(smiles_list):
        m, err = _parse_smiles(smi)
        if err or m is None:
            return {"valid": False, "error": f"Invalid SMILES at index {idx}: {err}"}
        mols.append(m)

    final_labels: List[str] = []
    for idx in range(len(mols)):
        if labels and idx < len(labels) and labels[idx].strip():
            final_labels.append(labels[idx].strip())
        else:
            final_labels.append(f"Candidate {idx + 1}")

    template: Optional[Chem.Mol] = None
    mcs_smarts: Optional[str] = None
    if align_core is not None:
        core_str = align_core.strip()
        if not core_str:
            return {"valid": False, "error": "Invalid align_core: empty string."}
        template = Chem.MolFromSmiles(core_str) or Chem.MolFromSmarts(core_str)
        if template is None or template.GetNumAtoms() == 0:
            return {"valid": False, "error": f"Invalid align_core SMILES/SMARTS: {align_core}"}
        mcs_smarts = core_str
    else:
        mcs = rdFMCS.FindMCS(
            mols,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            timeout=3,
        )
        if mcs and mcs.numAtoms >= 3 and mcs.smartsString:
            mcs_smarts = mcs.smartsString
            template = Chem.MolFromSmarts(mcs_smarts)

    highlight_atoms: List[List[int]] = []
    aligned_flags: List[bool] = []
    if template is not None:
        try:
            AllChem.Compute2DCoords(template)
        except Exception:
            template = None

    for m in mols:
        aligned = False
        matched_set: set = set()
        if template is not None:
            match = m.GetSubstructMatch(template)
            if match:
                matched_set = set(match)
                try:
                    AllChem.GenerateDepictionMatching2DStructure(m, template)
                    aligned = True
                except Exception:
                    aligned = False
        if not aligned:
            AllChem.Compute2DCoords(m)
        diff_atoms = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in matched_set] if matched_set else []
        highlight_atoms.append(diff_atoms)
        aligned_flags.append(aligned)

    canon_iso = [Chem.MolToSmiles(m, isomericSmiles=True) for m in mols]
    canon_flat = [Chem.MolToSmiles(m, isomericSmiles=False) for m in mols]
    formulas = [rdMolDescriptors.CalcMolFormula(m) for m in mols]
    inchikeys = [Chem.MolToInchiKey(m) for m in mols]

    if len(set(canon_iso)) == 1:
        relationship = "IDENTICAL"
    elif len(set(formulas)) == 1:
        if len(set(canon_flat)) == 1:
            relationship = "STEREOISOMERS"
        else:
            has_dummy = any(any(a.GetAtomicNum() == 0 for a in m.GetAtoms()) for m in mols)
            is_tautomer = False
            if not has_dummy:
                try:
                    taut_smiles = [
                        Chem.MolToSmiles(_TAUTOMER_ENUM.Canonicalize(m), isomericSmiles=False)
                        for m in mols
                    ]
                    if len(set(taut_smiles)) == 1:
                        is_tautomer = True
                except Exception:
                    is_tautomer = False
            relationship = "TAUTOMERS" if is_tautomer else "ISOMERS"
    else:
        relationship = "DIFFERENT_FORMULA"

    candidates = []
    for label, m, csmi, form, ik, aln, diffs in zip(
        final_labels, mols, canon_iso, formulas, inchikeys, aligned_flags, highlight_atoms
    ):
        candidates.append({
            "label": label,
            "canon_smiles": csmi,
            "formula": form,
            "mw": round(Descriptors.MolWt(m), 3),
            "exact_mw": round(Descriptors.ExactMolWt(m), 4),
            "logp": round(Descriptors.MolLogP(m), 2),
            "tpsa": round(Descriptors.TPSA(m), 2),
            "inchikey": ik,
            "aligned": aln,
            "diff_atom_indices": diffs,
        })

    result: Dict[str, Any] = {
        "valid": True,
        "relationship": relationship,
        "mcs_smarts": mcs_smarts,
        "candidates": candidates,
    }
    if not all(aligned_flags):
        result["alignment_warning"] = (
            "One or more structures could not be aligned to a shared core (>=3 atoms); 2D coordinates generated independently."
        )

    if out_dir:
        dst_dir = Path(out_dir)
        dst_dir.mkdir(parents=True, exist_ok=True)
        safe_name = _safe_filename(name, "compare")
        cols = min(len(mols), 3)
        rows = math.ceil(len(mols) / cols)
        full_w = cols * sub_width
        full_h = rows * sub_height

        png_path = dst_dir / f"{safe_name}.png"
        d_png = rdMolDraw2D.MolDraw2DCairo(full_w, full_h, sub_width, sub_height)
        opts_png = d_png.drawOptions()
        opts_png.clearBackground = True
        opts_png.bondLineWidth = 2.0
        opts_png.padding = 0.08
        d_png.DrawMolecules(mols, legends=final_labels, highlightAtoms=highlight_atoms)
        d_png.FinishDrawing()
        png_path.write_bytes(d_png.GetDrawingText())

        svg_path = dst_dir / f"{safe_name}.svg"
        d_svg = rdMolDraw2D.MolDraw2DSVG(full_w, full_h, sub_width, sub_height)
        opts_svg = d_svg.drawOptions()
        opts_svg.clearBackground = True
        opts_svg.bondLineWidth = 2.0
        opts_svg.padding = 0.08
        d_svg.DrawMolecules(mols, legends=final_labels, highlightAtoms=highlight_atoms)
        d_svg.FinishDrawing()
        svg_text = d_svg.GetDrawingText()
        idx = svg_text.find("<svg")
        if idx != -1:
            svg_text = svg_text[idx:]
        svg_path.write_text(svg_text, encoding="utf-8")

        result["preview_png"] = _to_posix(png_path)
        result["preview_svg"] = _to_posix(svg_path)

    return result


def _evaluate_yield_message(yp: float) -> Tuple[Optional[str], Optional[str]]:
    if yp > 105.0:
        return (
            "anomaly_warning",
            f"产率达到 {yp}% (>105%)：极可能是高沸点溶剂残留（如甲苯、DMF、DMSO）或无机盐未洗净。",
        )
    if yp > 100.0:
        return (
            "anomaly_warning",
            f"产率略超 100% ({yp}%)：请核对称量误差、残留水分或微量溶剂。",
        )
    if yp < 30.0:
        return (
            "notice",
            f"产率较低 ({yp}%)，建议排查水相未萃尽、反应未完全或副反应。",
        )
    return ("status", f"产率处于合理合成区间 ({yp}%)。")


def _format_theo_g(val: float) -> float:
    return round(val, 6) if 0 < val < 0.01 else round(val, 4)


def audit_table(
    payload: dict,
    out_dir: Optional[str] = None,
    render_each: bool = False,
    rxn_name: str = "reaction",
) -> dict:
    """
    Expected JSON payload:
    {
      "ref_name": "S2",          # optional; auto-selects limiting reactant if omitted
      "solvent_vol_ml": 15.0,
      "actual_product_g": null,  # or actual_product_mg
      "rows": [
        {"role": "reactant", "name": "S1", "smiles": "...", "note_mw": 123.16, "eq": 1.0, "stoich": 1.0, "mass_mg": 560.89},
        {"role": "reactant", "name": "S2", "smiles": "...", "note_mw": 193.23, "eq": 1.0, "stoich": 1.0, "mass_mg": 880.0},
        {"role": "product",  "name": "P",  "smiles": "...", "eq": 1.0, "stoich": 1.0}
      ]
    }
    """
    rows = payload.get("rows", [])
    ref_name = payload.get("ref_name")
    if not isinstance(rows, list) or not rows:
        return {"error": "Payload must contain non-empty 'rows' list."}

    solvent_vol_ml, sol_err = _parse_num(payload.get("solvent_vol_ml"), "solvent_vol_ml", positive=True)
    if sol_err:
        return {"error": sol_err}
    top_actual_g, tag_err = _parse_num(payload.get("actual_product_g"), "actual_product_g", non_negative=True)
    if tag_err:
        return {"error": tag_err}
    top_actual_mg, tamg_err = _parse_num(payload.get("actual_product_mg"), "actual_product_mg", non_negative=True)
    if tamg_err:
        return {"error": tamg_err}

    enriched: List[Dict[str, Any]] = []
    parsed_mols: List[Optional[Chem.Mol]] = []

    for idx, row in enumerate(rows):
        if not isinstance(row, dict):
            return {"error": f"Row {idx} must be a JSON object."}
        item = dict(row)
        row_label = item.get("name", idx)

        eq_val, eq_err = _parse_num(item.get("eq", 1.0), f"rows[{row_label}].eq", positive=True)
        if eq_err or eq_val is None:
            return {"error": eq_err or "Invalid eq"}

        stoich_val, st_err = _parse_num(item.get("stoich", 1.0), f"rows[{row_label}].stoich", positive=True)
        if st_err or stoich_val is None:
            return {"error": st_err or "Invalid stoich"}

        purity_val, pur_err = _parse_num(item.get("purity", 1.0), f"rows[{row_label}].purity", positive=True)
        if pur_err or purity_val is None:
            return {"error": pur_err or "Invalid purity"}
        if purity_val > 1.0:
            return {"error": f"Invalid purity for '{row_label}': {purity_val}. Must be in (0, 1], e.g. 0.95 for 95%."}

        note_mw_val, nmw_err = _parse_num(item.get("note_mw"), f"rows[{row_label}].note_mw", positive=True)
        if nmw_err:
            return {"error": nmw_err}

        smi = item.get("smiles")
        mol_obj: Optional[Chem.Mol] = None
        if smi is not None:
            mol_obj, smi_err = _parse_smiles(smi)
            if smi_err or mol_obj is None:
                return {"error": f"Invalid SMILES in row {row_label}: {smi_err}"}
            rd_mw = Descriptors.MolWt(mol_obj)
            item["canon_smiles"] = Chem.MolToSmiles(mol_obj, isomericSmiles=True)
            item["rdkit_mw"] = round(rd_mw, 3)
            item["formula"] = rdMolDescriptors.CalcMolFormula(mol_obj)
            item["logp"] = round(Descriptors.MolLogP(mol_obj), 2)
            item["tpsa"] = round(Descriptors.TPSA(mol_obj), 2)
            item["hbd"] = Descriptors.NumHDonors(mol_obj)
            item["hba"] = Descriptors.NumHAcceptors(mol_obj)
            item["functional_motifs"] = detect_functional_motifs(mol_obj)
            if note_mw_val is not None:
                _, p_mw, frag_cands = _inspect_fragments(mol_obj)
                item["mw_audit"] = audit_mw_against_note(
                    rd_mw,
                    note_mw_val,
                    parent_mw=p_mw,
                    fragment_candidates=frag_cands,
                )
        else:
            item["rdkit_mw"] = None

        mw_for_mass = item["rdkit_mw"] or note_mw_val

        mass_mg_in, e1 = _parse_num(item.get("mass_mg"), f"rows[{row_label}].mass_mg", non_negative=True)
        mass_g_in, e2 = _parse_num(item.get("mass_g"), f"rows[{row_label}].mass_g", non_negative=True)
        vol_ml_in, e3 = _parse_num(item.get("vol_ml"), f"rows[{row_label}].vol_ml", non_negative=True)
        vol_ul_in, e4 = _parse_num(item.get("vol_ul"), f"rows[{row_label}].vol_ul", non_negative=True)
        density_in, e5 = _parse_num(item.get("density"), f"rows[{row_label}].density", positive=True)
        mmol_in, e6 = _parse_num(item.get("mmol"), f"rows[{row_label}].mmol", non_negative=True)
        molarity_in, e7 = _parse_num(item.get("molarity_M"), f"rows[{row_label}].molarity_M", non_negative=True)
        for err_msg in (e1, e2, e3, e4, e5, e6, e7):
            if err_msg:
                return {"error": err_msg}

        mass_mg: Optional[float] = None
        actual_mmol: Optional[float] = None

        if mass_mg_in is not None:
            mass_mg = mass_mg_in * purity_val
        elif mass_g_in is not None:
            mass_mg = mass_g_in * 1000.0 * purity_val
        elif vol_ml_in is not None and density_in is not None:
            mass_mg = vol_ml_in * density_in * 1000.0 * purity_val
        elif vol_ul_in is not None and density_in is not None:
            mass_mg = vol_ul_in * density_in * purity_val
        elif mmol_in is not None:
            actual_mmol = mmol_in * purity_val
            if mw_for_mass is not None:
                mass_mg = actual_mmol * mw_for_mass
        elif molarity_in is not None:
            v_ml = vol_ml_in if vol_ml_in is not None else (vol_ul_in / 1000.0 if vol_ul_in is not None else None)
            if v_ml is not None:
                actual_mmol = molarity_in * v_ml * purity_val
                if mw_for_mass is not None:
                    mass_mg = actual_mmol * mw_for_mass

        if actual_mmol is None and mass_mg is not None and mw_for_mass is not None:
            actual_mmol = mass_mg / mw_for_mass

        item["effective_mass_mg"] = round(mass_mg, 4) if mass_mg is not None else None
        if actual_mmol is not None:
            item["actual_mmol_rdkit"] = round(actual_mmol, 4)
        item["_eq"] = eq_val
        item["_stoich"] = stoich_val
        item["_actual_mmol_raw"] = actual_mmol
        item["_note_mw_val"] = note_mw_val

        parsed_mols.append(mol_obj)
        enriched.append(item)

    measured_reactants: List[Tuple[int, Dict[str, Any]]] = [
        (idx, it)
        for idx, it in enumerate(enriched)
        if it.get("role") == "reactant" and it.get("_actual_mmol_raw") is not None
    ]
    if not measured_reactants:
        return {
            "error": "No reactant with computable mmol found (provide mass/volume+density with MW, or mmol/molarity_M+volume)."
        }

    true_lim_idx, true_lim_row = min(
        measured_reactants,
        key=lambda pair: pair[1]["_actual_mmol_raw"] / pair[1]["_stoich"],
    )
    n_lim_rdkit = true_lim_row["_actual_mmol_raw"] / true_lim_row["_stoich"]

    ref_idx: Optional[int] = None
    ref_row: Optional[Dict[str, Any]] = None
    if ref_name is not None:
        for idx, item in enumerate(enriched):
            if item.get("name") == ref_name:
                ref_idx = idx
                ref_row = item
                break
        if ref_row is None:
            return {"error": f"Reference row '{ref_name}' not found in rows."}
        if ref_row.get("_actual_mmol_raw") is None:
            if ref_row.get("effective_mass_mg") is not None:
                return {"error": f"Reference row '{ref_name}' has mass but no MW (provide 'smiles' or 'note_mw')."}
            return {"error": f"Reference row '{ref_name}' has no measurable quantity (mass/volume+density/mmol/molarity)."}
    else:
        ref_idx = true_lim_idx
        ref_row = true_lim_row
        ref_name = ref_row.get("name")

    ref_eq = ref_row["_eq"]
    ref_stoich = ref_row["_stoich"]
    ref_note_mw = ref_row["_note_mw_val"] or ref_row["rdkit_mw"]
    ref_rd_mw = ref_row["rdkit_mw"] or ref_note_mw

    if ref_row["effective_mass_mg"] is not None and ref_note_mw and ref_rd_mw:
        n_base_note = (ref_row["effective_mass_mg"] / ref_note_mw) / ref_eq
        n_base_rdkit = (ref_row["effective_mass_mg"] / ref_rd_mw) / ref_eq
    else:
        n_base_rdkit = ref_row["_actual_mmol_raw"] / ref_eq
        n_base_note = n_base_rdkit

    ref_stoich_base = ref_row["_actual_mmol_raw"] / ref_stoich
    limiting_reagent_warning: Optional[str] = None
    if true_lim_idx != ref_idx and n_lim_rdkit < ref_stoich_base * 0.999:
        limiting_reagent_warning = (
            f"注意：实际限制性试剂为 '{true_lim_row.get('name')}' "
            f"(1 stoich 折算 {round(n_lim_rdkit, 4)} mmol)，低于基准 '{ref_name}' "
            f"({round(ref_stoich_base, 4)} mmol)；理论产量已自动按真实限制性试剂核算。"
        )

    product_count = sum(1 for it in enriched if it.get("role") == "product")
    used_filenames: Counter = Counter()
    audited_rows = []
    theoretical_products = []
    yield_note: Optional[str] = None

    for idx, item in enumerate(enriched):
        eq = item.pop("_eq")
        stoich = item.pop("_stoich")
        item.pop("_actual_mmol_raw", None)
        note_mw_val = item.pop("_note_mw_val", None)

        mw_note = note_mw_val or item["rdkit_mw"]
        mw_rd = item["rdkit_mw"] or mw_note

        if mw_note is not None:
            exp_mmol_note = n_base_note * eq
            exp_mass_note = exp_mmol_note * mw_note
            item["expected_mmol_by_note_mw"] = round(exp_mmol_note, 4)
            item["expected_mass_mg_by_note_mw"] = round(exp_mass_note, 2)
        if mw_rd is not None:
            exp_mmol_rd = n_base_rdkit * eq
            exp_mass_rd = exp_mmol_rd * mw_rd
            item["expected_mmol_by_rdkit_mw"] = round(exp_mmol_rd, 4)
            item["expected_mass_mg_by_rdkit_mw"] = round(exp_mass_rd, 2)

        if item["effective_mass_mg"] is not None and mw_note is not None:
            delta_mg = item["effective_mass_mg"] - item["expected_mass_mg_by_note_mw"]
            rel_pct = (delta_mg / item["expected_mass_mg_by_note_mw"] * 100.0) if item["expected_mass_mg_by_note_mw"] else 0.0
            item["written_vs_expected_note_mg_delta"] = round(delta_mg, 3)
            item["written_vs_expected_note_rel_pct"] = round(rel_pct, 3)

        if out_dir and render_each and parsed_mols[idx] is not None:
            raw_row_name = str(item.get("name") or f"row_{idx + 1}")
            base_stem = _safe_filename(raw_row_name, f"row_{idx + 1}")
            used_filenames[base_stem] += 1
            unique_stem = base_stem if used_filenames[base_stem] == 1 else f"{base_stem}_{used_filenames[base_stem]}"
            item.update(_render_mol_previews(parsed_mols[idx], Path(out_dir), unique_stem))

        if item.get("role") == "product" and mw_rd is not None:
            theo_mg_raw = n_lim_rdkit * stoich * mw_rd
            theo_g_raw = theo_mg_raw / 1000.0
            prod_summary: Dict[str, Any] = {
                "name": item.get("name"),
                "theoretical_100pct_mg": round(theo_mg_raw, 4) if theo_mg_raw < 10 else round(theo_mg_raw, 2),
                "theoretical_100pct_g": _format_theo_g(theo_g_raw),
            }

            row_ag, e_ag = _parse_num(item.get("actual_g"), f"rows[{item.get('name')}].actual_g", non_negative=True)
            row_amg, e_amg = _parse_num(item.get("actual_mg"), f"rows[{item.get('name')}].actual_mg", non_negative=True)
            if e_ag or e_amg:
                return {"error": e_ag or e_amg}

            actual_g: Optional[float] = None
            if row_ag is not None:
                actual_g = row_ag
            elif row_amg is not None:
                actual_g = row_amg / 1000.0
            elif product_count == 1:
                if top_actual_g is not None:
                    actual_g = top_actual_g
                elif top_actual_mg is not None:
                    actual_g = top_actual_mg / 1000.0
            elif top_actual_g is not None or top_actual_mg is not None:
                yield_note = (
                    "Multiple products present; specify per-row 'actual_g' or 'actual_mg' instead of top-level 'actual_product_g'."
                )

            if actual_g is not None and theo_g_raw > 0:
                yp = round((actual_g / theo_g_raw) * 100.0, 2)
                prod_summary["actual_g"] = actual_g
                prod_summary["yield_pct"] = yp
                msg_key, msg_val = _evaluate_yield_message(yp)
                if msg_key and msg_val:
                    prod_summary[msg_key] = msg_val
            theoretical_products.append(prod_summary)

        audited_rows.append(item)

    conc_m = round(n_base_rdkit / solvent_vol_ml, 4) if solvent_vol_ml else None

    result: Dict[str, Any] = {
        "ref_name": ref_name,
        "limiting_reagent": true_lim_row.get("name"),
        "limiting_1eq_mmol_rdkit": round(n_lim_rdkit, 6),
        "base_1eq_mmol_by_note_mw": round(n_base_note, 6),
        "base_1eq_mmol_by_rdkit_mw": round(n_base_rdkit, 6),
        "solvent_vol_ml": solvent_vol_ml,
        "substrate_molarity_M": conc_m,
        "rows": audited_rows,
        "theoretical_products": theoretical_products,
    }
    if limiting_reagent_warning:
        result["limiting_reagent_warning"] = limiting_reagent_warning
    if yield_note:
        result["yield_note"] = yield_note

    if out_dir:
        r_smis = [it["canon_smiles"] for it in audited_rows if it.get("role") == "reactant" and it.get("canon_smiles")]
        p_smis = [it["canon_smiles"] for it in audited_rows if it.get("role") == "product" and it.get("canon_smiles")]
        a_smis = [
            it["canon_smiles"] for it in audited_rows
            if it.get("role") in ("agent", "reagent", "catalyst") and it.get("canon_smiles")
        ]
        if r_smis and p_smis:
            result["reaction_preview"] = render_reaction(
                reactants=r_smis,
                products=p_smis,
                out_dir=out_dir,
                agents=a_smis,
                name=rxn_name,
            )

    return result


def calculate_stoichiometry(mw: float, mmol: float, actual_g: Optional[float] = None) -> dict:
    mw_val, e1 = _parse_num(mw, "mw", positive=True)
    mmol_val, e2 = _parse_num(mmol, "mmol", non_negative=True)
    act_val, e3 = _parse_num(actual_g, "actual_g", non_negative=True)
    for err in (e1, e2, e3):
        if err:
            return {"error": err}

    theory_g_raw = mmol_val * 1e-3 * mw_val
    res: Dict[str, Any] = {
        "mw": mw_val,
        "mmol": mmol_val,
        "theoretical_yield_g": _format_theo_g(theory_g_raw),
    }
    if act_val is not None:
        yield_pct = round((act_val / theory_g_raw) * 100.0, 2) if theory_g_raw > 0 else 0.0
        res["actual_yield_g"] = act_val
        res["yield_percentage"] = yield_pct
        msg_key, msg_val = _evaluate_yield_message(yield_pct)
        if msg_key and msg_val:
            res[msg_key] = msg_val
    return res


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    parser = argparse.ArgumentParser(description="Antigravity Chemistry Self-Correction & Preview CLI (v2.1.1)")
    sub = parser.add_subparsers(dest="command")

    # 1. prep
    p_prep = sub.add_parser("prep", help="Rotate upright, enhance contrast, and slice high-res crops")
    p_prep.add_argument("image_path", help="Source image path")
    p_prep.add_argument("--out-dir", required=True, help="Output directory (e.g. scratch/prep)")
    p_prep.add_argument("--rotate", type=int, default=0, choices=[0, 90, 180, 270], help="CCW rotation degrees")
    p_prep.add_argument("--enhance", action="store_true", help="Also write CLAHE contrast-enhanced image")
    p_prep.add_argument("--crop", help="Optional normalized crop box x1,y1,x2,y2 (0..1)")
    p_prep.add_argument("--crop-name", default="custom_crop", help="Filename stem for custom crop")

    # 2. sanitize
    p_san = sub.add_parser("sanitize", help="Validate SMILES, audit MW vs note, detect motifs, and render PNG+SVG")
    p_san.add_argument("smiles", help="Input SMILES string")
    p_san.add_argument("--note-mw", type=float, help="Handwritten MW to audit against RDKit MW")
    p_san.add_argument("--out-dir", help="Directory to save PNG and SVG previews")
    p_san.add_argument("--name", default="mol", help="Base filename for PNG/SVG previews")
    p_san.add_argument("--width", type=int, default=420)
    p_san.add_argument("--height", type=int, default=280)

    # 3. render-reaction
    p_rxn = sub.add_parser("render-reaction", help="Render reaction scheme PNG+SVG and check elemental delta")
    p_rxn.add_argument("--reactants", nargs="+", required=True, help="Reactant SMILES")
    p_rxn.add_argument("--products", nargs="+", required=True, help="Product SMILES")
    p_rxn.add_argument("--agents", nargs="*", default=[], help="Optional reagent/catalyst SMILES")
    p_rxn.add_argument("--out-dir", required=True, help="Directory to save reaction PNG and SVG")
    p_rxn.add_argument("--name", default="reaction", help="Base filename")
    p_rxn.add_argument("--width", type=int, default=1000)
    p_rxn.add_argument("--height", type=int, default=300)

    # 4. compare
    p_cmp = sub.add_parser("compare", help="Compare candidate structures with auto-MCS alignment and highlighting")
    p_cmp.add_argument("--smiles", nargs="+", required=True, help="Two or more candidate SMILES")
    p_cmp.add_argument("--labels", nargs="*", help="Optional labels matching --smiles order")
    p_cmp.add_argument("--align-core", help="Optional core SMILES/SMARTS for alignment")
    p_cmp.add_argument("--out-dir", help="Directory to save comparison PNG and SVG")
    p_cmp.add_argument("--name", default="compare", help="Base filename")
    p_cmp.add_argument("--sub-width", type=int, default=380)
    p_cmp.add_argument("--sub-height", type=int, default=280)

    # 5. audit-table
    p_tbl = sub.add_parser("audit-table", help="Audit full stoichiometry table from JSON")
    p_tbl.add_argument("--json-file", help="Path to JSON payload")
    p_tbl.add_argument("--json-str", help="Inline JSON string")
    p_tbl.add_argument("--out-dir", help="Optional directory to render reaction & structure PNG+SVG")
    p_tbl.add_argument("--render-each", action="store_true", help="Also render individual PNG+SVG for each row")
    p_tbl.add_argument("--name", default="reaction", help="Base filename for rendered reaction")

    # 6. stoichiometry
    p_st = sub.add_parser("stoichiometry", help="Quick theoretical yield and >100% anomaly check")
    p_st.add_argument("--mw", type=float, required=True)
    p_st.add_argument("--mmol", type=float, required=True)
    p_st.add_argument("--actual-g", type=float)

    args = parser.parse_args()

    if args.command == "prep":
        res = prep_image(
            args.image_path,
            args.out_dir,
            rotate_deg=args.rotate,
            enhance=args.enhance,
            custom_crop=args.crop,
            crop_name=args.crop_name,
        )
    elif args.command == "sanitize":
        res = sanitize_structure(
            args.smiles,
            note_mw=args.note_mw,
            out_dir=args.out_dir,
            name=args.name,
            width=args.width,
            height=args.height,
        )
    elif args.command == "render-reaction":
        res = render_reaction(
            args.reactants,
            args.products,
            args.out_dir,
            agents=args.agents,
            name=args.name,
            width=args.width,
            height=args.height,
        )
    elif args.command == "compare":
        res = compare_structures(
            args.smiles,
            labels=args.labels,
            out_dir=args.out_dir,
            align_core=args.align_core,
            name=args.name,
            sub_width=args.sub_width,
            sub_height=args.sub_height,
        )
    elif args.command == "audit-table":
        try:
            if args.json_file:
                payload = json.loads(Path(args.json_file).read_text(encoding="utf-8-sig"))
            elif args.json_str:
                payload = json.loads(args.json_str)
            else:
                print(json.dumps({"error": "Provide --json-file or --json-str"}))
                sys.exit(1)
        except Exception as exc:
            print(json.dumps({"error": f"Failed to parse JSON input: {exc}"}))
            sys.exit(1)
        res = audit_table(
            payload,
            out_dir=args.out_dir,
            render_each=args.render_each,
            rxn_name=args.name,
        )
    elif args.command == "stoichiometry":
        res = calculate_stoichiometry(args.mw, args.mmol, args.actual_g)
    else:
        parser.print_help()
        return

    print(json.dumps(res, indent=2, ensure_ascii=False))
    if isinstance(res, dict) and (res.get("valid") is False or "error" in res):
        sys.exit(1)


if __name__ == "__main__":
    main()
