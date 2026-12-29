"""
Automated v2.1.0 verification suite for TB-DM-COTX:
- Fixed seed reproducibility
- Calibration target accuracy (PK/NAT2 within +/-10%; PZA documented FDC tolerance; Study 31 non-DM 63.4%)
- Strict separation of held-out validation vs. parameter-anchored checks (no euDKA/hypo/MALA/all-cause death in validation)
- Verified PubMed reference audit (no mismatched claims; 11136298 restricted to PK)
- Single-plot-per-figure AST + 600-DPI PNG/LZW-TIFF/PDF check across fig01..fig19
- Formal report guardrails (zero '!', zero ADA/KDIGO, automated 'comparable to' rule, sequential figures)
"""

import ast
import glob
import os
import re
import sys
import numpy as np
import pandas as pd
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from params import (
    MODEL_VERSION, SEED, CALIBRATION_TARGETS, CALIBRATION_CHECKS,
    EXTERNAL_VALIDATION_TARGETS, DM_DRUGS, NONDM_KILL_SCALE,
)
from cohort import generate_tbdm_cohort
from pk_pd_engine import simulate_arm


def test_fixed_seed_reproducibility():
    assert MODEL_VERSION == "2.1.0"
    assert abs(DM_DRUGS["SITA"].rif_auc_ratio - 1.00) < 1e-9
    c1 = generate_tbdm_cohort(n=150, seed=SEED, mode="primary")
    c2 = generate_tbdm_cohort(n=150, seed=SEED, mode="primary")
    r1 = simulate_arm(c1, "HRZE+MET", "trial_95", seed_offset=0, store_curves=False)
    r2 = simulate_arm(c2, "HRZE+MET", "trial_95", seed_offset=0, store_curves=False)
    assert np.array_equal(r1.df["tb_cure_12m"].to_numpy(), r2.df["tb_cure_12m"].to_numpy())
    assert np.array_equal(r1.df["conv_2mo"].to_numpy(), r2.df["conv_2mo"].to_numpy())
    assert np.allclose(r1.df["ddnb_score"].to_numpy(), r2.df["ddnb_score"].to_numpy())
    assert np.allclose(r1.df["wk5_rif_auc"].to_numpy(), r2.df["wk5_rif_auc"].to_numpy())


def test_calibration_targets_and_study31_fit():
    cal = pd.read_csv(os.path.join(ROOT, "results", "calibration_targets_used.csv"))
    assert len(cal) >= 11
    for _, row in cal.iterrows():
        ratio = float(row["Ratio_Sim_to_Target"])
        nm = str(row["Parameter_Target"])
        if "PZA" in nm:
            # PZA Choice 1 targets (419/370 SA 4-FDC vs WHO 1500 mg) documented explicitly
            assert 0.85 <= ratio <= 1.10, f"PZA target {nm} ratio out of documented range: {ratio}"
        else:
            # RIF, INH (pooled + NAT2 strata), and Non-DM Study 31 conversion must hold within +/-10%
            assert 0.90 <= ratio <= 1.10, f"Fitted target {nm} exceeded +/-10%: ratio={ratio}"

    ndm_row = cal[cal["Parameter_Target"] == "Non-DM 8-wk stable MGIT conv"].iloc[0]
    assert abs(float(ndm_row["Simulated"]) - 63.4) <= 1.0


def test_strict_validation_separation_and_no_circular_endpoints():
    cal_keys = set(CALIBRATION_TARGETS.keys()) | set(CALIBRATION_CHECKS.keys())
    val_keys = set(EXTERNAL_VALIDATION_TARGETS.keys())
    assert cal_keys.isdisjoint(val_keys)

    val_df = pd.read_csv(os.path.join(ROOT, "results", "external_validation_table.csv"))
    joined = " | ".join(val_df["Endpoint"].astype(str).tolist() + val_df["Key"].astype(str).tolist()).lower()
    for forbidden in ["eudka", "dka", "hypo", "mala", "lactic", "rif auc ratio", "all-cause"]:
        assert forbidden not in joined, f"Non-held-out or excluded endpoint found in validation: {forbidden}"

    cc_df = pd.read_csv(os.path.join(ROOT, "results", "calibration_checks.csv"))
    assert cc_df["Used_To_Set_Parameter"].all()
    assert len(cc_df) >= 4


def test_reference_audit_complete():
    refs = pd.read_csv(os.path.join(ROOT, "results", "reference_check.csv"))
    assert len(refs) >= 35
    assert refs["Title_Matches_Claim"].all()
    glim_cite = DM_DRUGS["GLIM"].pmid_source
    assert "24030920" in glim_cite


def test_single_plot_per_figure_and_600dpi_outputs():
    vis_path = os.path.join(ROOT, "visualize_tbdm.py")
    with open(vis_path) as f:
        tree = ast.parse(f.read(), filename=vis_path)

    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            assert node.func.attr != "suptitle", "No suptitle allowed in single-panel figures"
            if node.func.attr == "subplots":
                for arg in node.args:
                    if isinstance(arg, ast.Constant) and isinstance(arg.value, int):
                        assert arg.value == 1, f"Multi-panel subplots arg detected: {arg.value}"
                for kw in node.keywords:
                    if kw.arg in ("nrows", "ncols") and isinstance(kw.value, ast.Constant):
                        assert kw.value.value == 1, f"Multi-panel {kw.arg}={kw.value.value}"

    fig_dir = os.path.join(ROOT, "figures")
    pngs = sorted(glob.glob(os.path.join(fig_dir, "fig*.png")))
    assert len(pngs) == 19, f"Expected 19 sequential figures, found {len(pngs)}"
    for i, p in enumerate(pngs, start=1):
        stem = os.path.basename(p).replace(".png", "")
        assert stem.startswith(f"fig{i:02d}_"), f"Figure ordering mismatch: {stem}"
        tiff_p = os.path.join(fig_dir, f"{stem}.tiff")
        pdf_p = os.path.join(fig_dir, f"{stem}.pdf")
        assert os.path.exists(tiff_p) and os.path.exists(pdf_p)
        with Image.open(p) as im:
            dpi = im.info.get("dpi", (0, 0))
            assert round(dpi[0]) == 600 and round(dpi[1]) == 600, f"Bad PNG DPI on {stem}: {dpi}"
        with Image.open(tiff_p) as im_t:
            assert im_t.info.get("compression") == "tiff_lzw", f"TIFF not LZW compressed: {stem}"


def test_report_wording_and_sequential_captions():
    rep_path = os.path.join(ROOT, "results", "tbdm_cotx_report.md")
    with open(rep_path) as f:
        txt = f.read()

    prose_only = re.sub(r"!\[Figure \d+\]\(figures/fig\d{2}_[a-z0-9_]+\.png\)", "", txt)
    assert "!" not in prose_only, "Exclamation mark found in report prose"
    for banned in ["ADA/KDIGO", "wins decisively", "strict validation separation", "within-10% calibration for all targets"]:
        assert banned not in txt, f"Banned v2.0.0 phrase present: {banned}"

    fig_refs = [int(m) for m in re.findall(r"!\[Figure \d+\]\(figures/fig(\d{2})_", txt)]
    assert fig_refs == list(range(1, 20)), f"Figures must be cited sequentially 1..19; got {fig_refs}"

    pda = pd.read_csv(os.path.join(ROOT, "results", "paired_differences_protocol_a.csv"))
    if pda["DDNB_Includes_Zero"].any():
        assert "comparable to" in txt


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"PASS: {name}")
    print("All v2.1.0 tests passed.")
