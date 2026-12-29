"""
Automated v2.2.0 verification suite for TB-DM-COTX:
- Fixed seed reproducibility & v2.2.0 metadata
- Calibration target accuracy & strict separation of calibration vs deduplicated validation
- Exact Breslow Cox PH HR calculation, plausibility comparators, & cavitary ranking suppression
- Dual HDT scenarios (Baseline HDT=1.0 & Zero-HDT=0.0) side-by-side everywhere & break-even parity
- Calibration-consistent 1,000-draw LHS strictly within non-DM 63.4% +/- 2.0 pp
- Verified citations (Monami 2017, Wanner 2024, direct glimepiride sources, claim-level columns)
- Single-plot AST + 600-DPI PNG/LZW-TIFF/PDF check across 22 sequential figures (incl. split 3A/3B)
- Formal report guardrails (no '!', no 'pre-specified', no 'Zero-HDT primary', no 'statistically',
  no 'sits inside the overall range', accurate decoupled-DILI 80.33 vs 79.81, sequential captions)
"""

import ast
import glob
import json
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
    EXTERNAL_VALIDATION_TARGETS, DM_DRUGS, CAVITARY_STRATUM_STATUS,
)
from cohort import generate_tbdm_cohort
from pk_pd_engine import simulate_arm


def test_fixed_seed_reproducibility():
    assert MODEL_VERSION == "2.2.0"
    assert abs(DM_DRUGS["SITA"].rif_auc_ratio - 1.00) < 1e-9
    c1 = generate_tbdm_cohort(n=150, seed=SEED, mode="primary")
    c2 = generate_tbdm_cohort(n=150, seed=SEED, mode="primary")
    r1 = simulate_arm(c1, "HRZE+MET", "trial_95", seed_offset=0, store_curves=False)
    r2 = simulate_arm(c2, "HRZE+MET", "trial_95", seed_offset=0, store_curves=False)
    assert np.array_equal(r1.df["tb_cure_12m"].to_numpy(), r2.df["tb_cure_12m"].to_numpy())
    assert np.array_equal(r1.df["conv_2mo"].to_numpy(), r2.df["conv_2mo"].to_numpy())
    assert np.allclose(r1.df["ddnb_score"].to_numpy(), r2.df["ddnb_score"].to_numpy())
    assert np.allclose(r1.df["wk5_rif_auc"].to_numpy(), r2.df["wk5_rif_auc"].to_numpy())


def test_calibration_and_deduplicated_validation():
    cal = pd.read_csv(os.path.join(ROOT, "results", "calibration_targets_used.csv"))
    assert len(cal) >= 11
    for _, row in cal.iterrows():
        ratio = float(row["Ratio_Sim_to_Target"])
        nm = str(row["Parameter_Target"])
        if "PZA" in nm:
            assert 0.85 <= ratio <= 1.10
        else:
            assert 0.90 <= ratio <= 1.10

    cal_keys = set(CALIBRATION_TARGETS.keys()) | set(CALIBRATION_CHECKS.keys())
    val_keys = set(EXTERNAL_VALIDATION_TARGETS.keys())
    assert cal_keys.isdisjoint(val_keys)

    val_df = pd.read_csv(os.path.join(ROOT, "results", "external_validation_table.csv"))
    assert "In_Full_Published_Range" not in val_df.columns
    assert "CI_Overlap_Pass" in val_df.columns
    assert val_df["Model_Output_ID"].nunique() == 8
    assert (val_df["Stat"] == "HR").sum() == 2
    joined = " | ".join(val_df["Endpoint"].astype(str).tolist() + val_df["Key"].astype(str).tolist()).lower()
    for forbidden in ["eudka", "dka", "hypo", "mala", "lactic", "rif auc ratio", "all-cause"]:
        assert forbidden not in joined


def test_two_scenarios_breakeven_and_cal_lhs():
    res = os.path.join(ROOT, "results")
    for fn in [
        "protocol_a_side_by_side.csv",
        "protocol_b_side_by_side.csv",
        "protocol_c_side_by_side.csv",
        "ddnb_weight_sensitivity_side_by_side.csv",
        "ddnb_rank1_frequency_side_by_side.csv",
        "met_dose_all_protocols.csv",
    ]:
        assert os.path.exists(os.path.join(res, fn)), f"Missing {fn}"

    ws = pd.read_csv(os.path.join(res, "ddnb_weight_sensitivity_side_by_side.csv"))
    assert len(ws) == 18, f"Expected exact 18 DDNB weight schemes, got {len(ws)}"

    bs = json.load(open(os.path.join(res, "hdt_breakeven_summary.json")))
    assert 0.40 <= float(bs["breakeven_met_hdt_mult_exact_parity"]) <= 0.65

    acc = pd.read_csv(os.path.join(res, "protocol_d_cal_lhs_accepted_params.csv"))
    assert len(acc) == 1000
    assert (acc["nondm_conv_8wk_pct"] >= 61.4).all() and (acc["nondm_conv_8wk_pct"] <= 65.4).all()

    clhs = pd.read_csv(os.path.join(res, "protocol_d_cal_consistent_lhs.csv"))
    assert set(clhs["HDT_Scenario"]) == {"Baseline_HDT_1.0", "Zero_HDT_0.0"}

    pdb = pd.read_csv(os.path.join(res, "paired_differences_protocol_b.csv"))
    cav_row = pdb[pdb["subgroup"] == "cavitary"].iloc[0]
    assert CAVITARY_STRATUM_STATUS in str(cav_row["top_arm"])
    assert pd.isna(cav_row["diff_ddnb"])


def test_citations_and_definition_split():
    refs = pd.read_csv(os.path.join(ROOT, "results", "reference_check.csv"))
    assert len(refs) >= 40
    assert refs["Title_Matches_Claim"].all()
    assert {"Claim_Value", "Source_Location", "Outcome_Definition", "Verification_Level"}.issubset(refs.columns)
    assert "Monami" in str(refs.loc[refs["PMID"].astype(str) == "28570924", "First_Author"].iloc[0])
    assert "Wanner" in str(refs.loc[refs["PMID"].astype(str) == "38771475", "First_Author"].iloc[0])
    assert "29110647" not in refs["PMID"].astype(str).tolist()
    assert "24030920" in DM_DRUGS["GLIM"].pmid_source
    assert "18931095" in DM_DRUGS["GLIM"].pmid_source
    assert os.path.exists(os.path.join(ROOT, "results", "unverified_claims.csv"))


def test_single_plot_per_figure_and_600dpi_outputs():
    vis_path = os.path.join(ROOT, "visualize_tbdm.py")
    with open(vis_path) as f:
        tree = ast.parse(f.read(), filename=vis_path)

    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            assert node.func.attr != "suptitle"
            if node.func.attr == "subplots":
                for arg in node.args:
                    if isinstance(arg, ast.Constant) and isinstance(arg.value, int):
                        assert arg.value == 1
                for kw in node.keywords:
                    if kw.arg in ("nrows", "ncols") and isinstance(kw.value, ast.Constant):
                        assert kw.value.value == 1

    fig_dir = os.path.join(ROOT, "figures")
    expected = [
        "fig01_pk_calibration", "fig02_calibration_checks",
        "fig03a_validation_ratios", "fig03b_validation_percentages",
        "fig04_relapse_immune_sensitivity", "fig05_rif_compensation",
        "fig06_subtherapeutic_rif", "fig07_dual_disease_frontier",
        "fig08_zero_hdt_comparison", "fig09_hdt_breakeven",
        "fig10_hba1c_trajectory", "fig11_culture_conversion",
        "fig12_safety_decomposition", "fig13_rif_dose_tradeoff",
        "fig14_subpopulation_cure_heatmap", "fig15_subpopulation_ddnb_heatmap",
        "fig16_adherence_resilience", "fig17_dili_decoupled_adherence",
        "fig18_met_rif_oneway", "fig19_met_dose_comparison",
        "fig20_ddnb_weight_sensitivity", "fig21_sensitivity_tornado",
    ]
    pngs = sorted(glob.glob(os.path.join(fig_dir, "fig*.png")))
    assert [os.path.basename(p).replace(".png", "") for p in pngs] == expected
    for stem in expected:
        png_p = os.path.join(fig_dir, f"{stem}.png")
        tiff_p = os.path.join(fig_dir, f"{stem}.tiff")
        pdf_p = os.path.join(fig_dir, f"{stem}.pdf")
        assert os.path.exists(tiff_p) and os.path.exists(pdf_p)
        with Image.open(png_p) as im:
            dpi = im.info.get("dpi", (0, 0))
            assert round(dpi[0]) == 600 and round(dpi[1]) == 600
        with Image.open(tiff_p) as im_t:
            assert im_t.info.get("compression") == "tiff_lzw"


def test_report_wording_and_sequential_captions():
    rep_path = os.path.join(ROOT, "results", "tbdm_cotx_report.md")
    with open(rep_path) as f:
        txt = f.read()

    prose_only = re.sub(r"!\[Figure [^\]]+\]\(figures/fig\d{2}[a-z]?_[a-z0-9_]+\.png\)", "", txt)
    assert "!" not in prose_only, "Exclamation mark found in report prose"
    for banned in [
        "ADA/KDIGO", "wins decisively", "strict validation separation",
        "within-10% calibration for all targets", "sits inside the overall range",
        "pre-specified", "Zero-HDT Primary Scenario", "primary Zero-HDT",
        "statistically", "clinical proof", "disappears when DILI is decoupled",
    ]:
        assert banned.lower() not in txt.lower(), f"Banned phrase present: {banned}"

    assert "80.33" in txt and "79.81" in txt, "Missing accurate decoupled-DILI numbers"
    assert CAVITARY_STRATUM_STATUS in txt

    fig_refs = re.findall(r"!\[Figure ([^\]]+)\]\(figures/fig(\d{2}[a-z]?)_", txt)
    assert [r[0] for r in fig_refs] == [
        "1", "2", "3A", "3B", "4", "5", "6", "7", "8", "9",
        "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21",
    ]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"PASS: {name}")
    print("All v2.2.0 tests passed.")
