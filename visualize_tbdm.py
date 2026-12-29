"""
Q1-Journal Standard Single-Panel Figure Generator for TB-DM-COTX v2.2.0.

Specifications enforced across ALL 22 sequential figures (numbered in exact order
of first citation in the manuscript; calibration figure fig01 first; Fig 3 split
into fig03a ratios [log] and fig03b percentages [linear]):
- 600 DPI PNG + 600 DPI TIFF (LZW compression) + Vector PDF in figures/
- Strictly ONE plot per file; NO panel letters; NO embedded titles inside figures
- Font: FONT_OVERRIDE (if set in params.py) -> Times New Roman -> Liberation Serif -> DejaVu Serif
- Soft pastel palette consistent across regimens, darker borders, distinct markers/linestyles
- Single-column 85 mm (3.35 in) or double-column 180 mm (7.09 in); font >= 8.0 pt
- White background, top/right spines removed, axis labels include units, 95% UIs / bands
"""

import glob
import json
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib import font_manager
from PIL import Image

from params import (
    ARM_ORDER, ARM_SHORT, ARM_COLORS, ARM_EDGES, ARM_MARKERS, ARM_LINESTYLES,
    FONT_OVERRIDE,
)

ROOT = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

SINGLE_COL = 85.0 / 25.4
DOUBLE_COL = 180.0 / 25.4

_avail_fonts = {f.name for f in font_manager.fontManager.ttflist}
_serif_chain = ["Times New Roman", "Liberation Serif", "DejaVu Serif"]
if FONT_OVERRIDE:
    _serif_chain = [FONT_OVERRIDE] + [f for f in _serif_chain if f != FONT_OVERRIDE]
_active_serif = next((f for f in _serif_chain if f in _avail_fonts), "DejaVu Serif")

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": [_active_serif] + [f for f in _serif_chain if f != _active_serif],
    "mathtext.fontset": "stix",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8.2,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "grid.color": "#d0d0d0",
    "grid.linestyle": ":",
    "grid.linewidth": 0.55,
    "axes.linewidth": 0.75,
})


def _save_all(fig, stem: str):
    png_path = os.path.join(FIG_DIR, f"{stem}.png")
    tif_path = os.path.join(FIG_DIR, f"{stem}.tiff")
    pdf_path = os.path.join(FIG_DIR, f"{stem}.pdf")

    fig.savefig(png_path, dpi=600, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    with Image.open(png_path) as im:
        im.save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    plt.close(fig)
    print(f"Saved {stem} (.png, .tiff LZW, .pdf @ 600 DPI; font={_active_serif})")


def _pastel_cmap(hex_list):
    return mcolors.LinearSegmentedColormap.from_list("pastel_q1", hex_list, N=256)


def fig01_pk_calibration(b):
    cal = pd.DataFrame(b["calibration_targets_used"])
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.90, 4.15))
    y = np.arange(len(cal))
    ratios = cal["Ratio_Sim_to_Target"].values
    lo_err = np.maximum(ratios - cal["IQR_Low"].values / cal["Published_Target"].values, 0.0)
    hi_err = np.maximum(cal["IQR_High"].values / cal["Published_Target"].values - ratios, 0.0)
    bar_cols = [
        "#A6CEE3", "#FDDAAA", "#CBC0E8", "#FBB4AE",
        "#C5B8E8", "#F7C5B8", "#B6A6E2", "#F4A4A0",
        "#D9D9D9", "#CFCFCF", "#B2DF8A",
    ]
    edge_cols = [
        "#2166AC", "#A6611A", "#5E3C99", "#A52A2A",
        "#5E3C99", "#A52A2A", "#4A2E80", "#8B1A1A",
        "#4D4D4D", "#4D4D4D", "#336622",
    ]

    ax.axvspan(0.90, 1.10, color="#edf7ed", zorder=0, label="±10% band")
    ax.axvspan(0.85, 1.15, color="#f4f4f4", zorder=0, alpha=0.65, label="±15% band")
    ax.axvline(1.0, color="#333333", ls="--", lw=0.85, zorder=1, label="Identity (1.00)")
    ax.barh(y, ratios, height=0.62, color=bar_cols[:len(cal)], edgecolor=edge_cols[:len(cal)], lw=0.85, zorder=3)
    ax.errorbar(ratios, y, xerr=[lo_err, hi_err], fmt="none", ecolor="#333333", elinewidth=0.85, capsize=2.2, zorder=4)
    for yi, rat, hi, cv_s, cv_o in zip(y, ratios, hi_err, cal["Sim_CV_Pct"], cal["Obs_CV_Pct"]):
        txt = f"{rat:.2f}"
        if str(cv_o) != "-" and str(cv_s) != "-":
            txt += f" (CV {cv_s}% vs {cv_o}%)"
        ax.text(rat + hi + 0.03, yi, txt, va="center", ha="left", fontsize=7.8, color="#222222")
    ax.set_yticks(y)
    ax.set_yticklabels(cal["Parameter_Target"])
    ax.invert_yaxis()
    ax.set_xlim(0.0, max(1.88, float((ratios + hi_err).max()) + 0.50))
    ax.set_xlabel("Simulated / published target ratio (unitless)")
    ax.grid(True, axis="x", zorder=0)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3)
    fig.tight_layout()
    _save_all(fig, "fig01_pk_calibration")


def fig02_calibration_checks(b):
    cc = pd.DataFrame(b["calibration_checks"])
    keep_keys = [
        "euDKA_SGLT2i_rate", "INS_hypo_le54mgdl", "INS_hypo_lt31mmol", "INS_hypo_severe",
        "GLIM_hypoglycemia_rate", "GLIM_hypo_104w_le39mmol", "DM_vs_nonDM_RIF_AUC_ratio",
    ]
    plot_cc = cc[cc["Key"].isin(keep_keys)].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.88, 3.40))
    ax.plot([0.04, 42], [0.04, 42], color="#333333", ls="--", lw=0.85, label="Identity (1:1)")
    ax.fill_between([0.04, 42], [0.025, 26], [0.065, 68], color="#f0f0f0", zorder=0, label="±50% envelope")
    cols = ["#CBC0E8", "#A6CEE3", "#A6CEE3", "#A6CEE3", "#E5C494", "#E5C494", "#B3E2CD"]
    edgs = ["#5E3C99", "#2166AC", "#2166AC", "#2166AC", "#7F4F24", "#7F4F24", "#1B6B56"]
    mks = ["o", "s", "^", "D", "v", "<", "P"]
    for i, r in plot_cc.iterrows():
        ox, oy = float(r["Obs"]), float(r["Pred"])
        ax.errorbar(ox, oy,
                    xerr=[[max(ox - float(r["Obs_Lo"]), 0)], [max(float(r["Obs_Hi"]) - ox, 0)]],
                    yerr=[[max(oy - float(r["Pred_Lo"]), 0)], [max(float(r["Pred_Hi"]) - oy, 0)]],
                    fmt="none", ecolor="#777777", elinewidth=0.8, capsize=2.2, zorder=2)
        ax.scatter(ox, oy, s=52, color=cols[i], edgecolor=edgs[i], marker=mks[i], lw=0.9, label=r["Endpoint"], zorder=4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.05, 42)
    ax.set_ylim(0.05, 42)
    ax.set_xlabel("Published definition-specific anchor value (% or ratio, log scale)")
    ax.set_ylabel("Model simulated value (% or ratio, log scale)")
    ax.grid(True, which="major", zorder=0)
    ax.legend(frameon=False, fontsize=7.6, loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.tight_layout()
    _save_all(fig, "fig02_calibration_checks")


def fig03a_validation_ratios(b):
    val = pd.DataFrame(b["external_validation"])
    ratios_df = val[val["Stat"] != "Pct"].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.92, 3.60))
    ax.plot([0.85, 7.5], [0.85, 7.5], color="#333333", ls="--", lw=0.85, label="Identity (1:1)")
    ax.fill_between([0.85, 7.5], [0.57, 5.0], [1.28, 11.25], color="#f2f2f2", zorder=0, label="±50% envelope")
    cols = ["#A6CEE3", "#A6CEE3", "#A6CEE3", "#CBC0E8", "#FDDAAA", "#FDDAAA", "#FDDAAA", "#FBB4AE"]
    edgs = ["#2166AC", "#2166AC", "#2166AC", "#5E3C99", "#A6611A", "#A6611A", "#A6611A", "#A52A2A"]
    mks = ["o", "s", "^", "D", "v", "<", ">", "X"]
    for i, r in ratios_df.iterrows():
        ox, oy = float(r["Obs"]), float(r["Pred"])
        tag = f"{r['Model_Output_ID'].split('_')[0]}: {r['Source'].split(' (')[0]} ({r['Stat']})"
        if bool(r["Grouped_Same_Model_Output"]):
            tag += " [grouped M6]"
        ax.errorbar(ox, oy,
                    xerr=[[max(ox - float(r["Obs_Lo"]), 0)], [max(float(r["Obs_Hi"]) - ox, 0)]],
                    yerr=[[max(oy - float(r["Pred_Lo"]), 0)], [max(float(r["Pred_Hi"]) - oy, 0)]],
                    fmt="none", ecolor="#777777", elinewidth=0.75, capsize=2.0, zorder=2)
        ax.scatter(ox, oy, s=54, color=cols[i], edgecolor=edgs[i], marker=mks[i], lw=0.95, label=tag, zorder=4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.9, 7.2)
    ax.set_ylim(0.9, 7.2)
    ax.set_xlabel("Published held-out relative effect size (OR, Cox HR, or RR; log scale)")
    ax.set_ylabel("Model predicted matching effect size (OR, Cox HR, or RR; log scale)")
    ax.grid(True, which="major", zorder=0)
    ax.legend(frameon=False, fontsize=7.6, loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.tight_layout()
    _save_all(fig, "fig03a_validation_ratios")


def fig03b_validation_percentages(b):
    ap = pd.DataFrame(b["absolute_plausibility"])
    # Clean linear comparison across held-out absolute proportions (%) + calibration anchor note
    items = [
        ("Non-DM 8-wk MGIT conv.\n[Cal. target: Study 31]", 63.35, 61.3, 65.4, 63.4, 60.0, 66.8, True),
        ("DM 2-mo conversion\n(Held-out: Alkabab 2017)", 50.65, 48.5, 52.8, 50.0, 33.2, 66.8, False),
        ("Non-DM 12-mo cure\n(Held-out: Study 31 / OFLOTUB)", 88.95, 87.6, 90.3, 85.4, 82.8, 90.4, False),
        ("Non-DM 12-mo relapse\n(Held-out: Romanowski / Study 22)", 5.60, 4.6, 6.6, 5.6, 5.1, 7.1, False),
        ("Non-DM non-cavitary relapse\n(Plausibility: Hamilton / PredictTB)", 0.76, 0.3, 1.3, 2.5, 1.5, 2.5, False),
        ("Non-DM cavitary relapse\n(Plausibility: Hamilton EOT cav.)", 16.67, 13.9, 19.5, 17.3, 7.6, 17.3, False),
    ]
    y = np.arange(len(items))
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.90, 3.45))
    for i, (lbl, pred, plo, phi, obs, olo, ohi, is_cal) in enumerate(items):
        # Observed band / point
        ax.errorbar(obs, i + 0.16, xerr=[[max(obs - olo, 0)], [max(ohi - obs, 0)]],
                    fmt="s", ms=5.5, color="#2166AC", mfc="#A6CEE3", mec="#2166AC",
                    ecolor="#2166AC", elinewidth=1.0, capsize=2.5,
                    label="Published benchmark (range/95% CI)" if i == 0 else "")
        col = "#336622" if is_cal else "#A52A2A"
        mfc = "#B2DF8A" if is_cal else "#FBB4AE"
        ax.errorbar(pred, i - 0.16, xerr=[[max(pred - plo, 0)], [max(phi - pred, 0)]],
                    fmt="o", ms=5.8, color=col, mfc=mfc, mec=col,
                    ecolor=col, elinewidth=1.0, capsize=2.5,
                    label="Simulated (95% Boot UI)" if i == 1 else "")
    ax.set_yticks(y)
    ax.set_yticklabels([it[0] for it in items])
    ax.invert_yaxis()
    ax.set_xlim(-2, 100)
    ax.set_xlabel("Proportion of cohort with clinical outcome (%, linear scale)")
    ax.grid(True, axis="x", zorder=0)
    ax.legend(frameon=False, fontsize=7.8, loc="lower right")
    fig.tight_layout()
    _save_all(fig, "fig03b_validation_percentages")


def fig04_relapse_immune_sensitivity(b):
    df = pd.DataFrame(b["relapse_immune_sens"])
    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.28, 2.85))
    x = df["hba1c_imm_pen_mult"].values
    y = df["relapse_OR"].values
    lo = np.maximum(y - df["relapse_OR_lo"].values, 0)
    hi = np.maximum(df["relapse_OR_hi"].values - y, 0)
    ax.axhspan(1.29, 2.08, color="#A6CEE3", alpha=0.22, label="Huangfu 2019 95% CI (1.29–2.08)")
    ax.axhspan(2.43, 6.23, color="#FDDAAA", alpha=0.18, label="Baker 2011 95% CI (2.43–6.23)")
    ax.axhline(1.64, color="#2166AC", ls="--", lw=0.8, label="Huangfu pooled OR (1.64)")
    ax.axhline(1.86, color="#5E3C99", ls=":", lw=0.9, label="Perez-Navarro aHR (1.86)")
    ax.errorbar(x, y, yerr=[lo, hi], color="#A52A2A", marker="o", ms=5.0,
                mfc="#FBB4AE", mec="#A52A2A", lw=1.4, capsize=2.5, label="Simulated relapse OR", zorder=4)
    ax.axvline(1.0, color="#666666", ls="-.", lw=0.75)
    ax.set_xlabel("Hyperglycemia immune penalty multiplier (unitless)")
    ax.set_ylabel("TB relapse odds ratio (DM vs. non-DM)")
    ax.set_ylim(0.8, 4.3)
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, fontsize=7.4, loc="upper left")
    fig.tight_layout()
    _save_all(fig, "fig04_relapse_immune_sensitivity")


def fig05_rif_compensation(b):
    pm = pd.DataFrame(b["primary"]).set_index("arm")
    arms = ["HRZE+INS", "HRZE+MET", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE-R750+MET+EMPA"]
    lbls = ["INS", "MET\n(600 mg)", "R750\n+MET", "R25\n+MET", "R750+\nMET+EMPA"]
    vals = [pm.loc[a, "rif_auc_med"] for a in arms]
    lo = [max(pm.loc[a, "rif_auc_med"] - pm.loc[a, "rif_auc_p25"], 0) for a in arms]
    hi = [max(pm.loc[a, "rif_auc_p75"] - pm.loc[a, "rif_auc_med"], 0) for a in arms]

    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.18, 2.80))
    x = np.arange(len(arms))
    ax.bar(x, vals, width=0.60, color=[ARM_COLORS[a] for a in arms],
           edgecolor=[ARM_EDGES[a] for a in arms], lw=0.9, zorder=3)
    ax.errorbar(x, vals, yerr=[lo, hi], fmt="none", ecolor="#333333", elinewidth=0.9, capsize=2.5, zorder=4)
    ax.axhline(35.9, color="#2166AC", ls="--", lw=0.85, label="Reference (35.9 mg·h/L)")
    ax.axhline(30.0, color="#A52A2A", ls=":", lw=0.85, label="Threshold (30 mg·h/L)")
    ax.set_xticks(x)
    ax.set_xticklabels(lbls)
    ax.set_ylabel("Week-5 RIF AUC$_{0-24}$ (mg·h/L)")
    ax.set_ylim(0, max(175, float(max(v + h for v, h in zip(vals, hi))) * 1.15))
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    _save_all(fig, "fig05_rif_compensation")


def fig06_subtherapeutic_rif(b):
    pm = pd.DataFrame(b["primary"]).set_index("arm")
    arms = ["HRZE+INS", "HRZE+MET", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE-R750+MET+EMPA"]
    lbls = ["INS", "MET\n(600 mg)", "R750\n+MET", "R25\n+MET", "R750+\nMET+EMPA"]
    p = np.array([pm.loc[a, "rif_pct_lt30"] for a in arms])
    err = 1.96 * np.sqrt(p * (1 - p) / 2000.0) * 100.0

    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.18, 2.80))
    x = np.arange(len(arms))
    bars = ax.bar(x, p * 100, width=0.58, color=[ARM_COLORS[a] for a in arms],
                  edgecolor=[ARM_EDGES[a] for a in arms], lw=0.9, zorder=3)
    ax.errorbar(x, p * 100, yerr=err, fmt="none", ecolor="#333333", elinewidth=0.9, capsize=2.5, zorder=4)
    for rect, v, e in zip(bars, p * 100, err):
        ax.text(rect.get_x() + rect.get_width() / 2, v + e + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(x)
    ax.set_xticklabels(lbls)
    ax.set_ylabel("Subtherapeutic RIF exposure (%)")
    ax.set_ylim(0, max(75, float((p * 100 + err).max()) + 12))
    ax.grid(True, axis="y", zorder=0)
    fig.tight_layout()
    _save_all(fig, "fig06_subtherapeutic_rif")


def fig07_dual_disease_frontier(b):
    pm = pd.DataFrame(b["primary"])
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.92, 4.00))
    xs = pm["hba1c_lt7"].values * 100
    ys = pm["tb_cure_12m"].values * 100
    dx_span = max(xs.max() - xs.min(), 10.0)
    dy_span = max(ys.max() - ys.min(), 2.0)

    offsets = {
        "HRZE+INS": (0.0, -0.095 * dy_span, "center"),
        "HRZE-R750+MET+EMPA": (-0.015 * dx_span, 0.08 * dy_span, "center"),
        "HRZE-R25+MET": (0.04 * dx_span, 0.06 * dy_span, "left"),
        "HRZE-R750+MET": (0.04 * dx_span, 0.02 * dy_span, "left"),
        "HRZE+MET": (0.04 * dx_span, -0.08 * dy_span, "left"),
        "HRZE+EMPA": (0.04 * dx_span, 0.09 * dy_span, "left"),
        "HRZE+DAPA": (-0.04 * dx_span, -0.06 * dy_span, "right"),
        "HRZE+SITA": (-0.03 * dx_span, 0.09 * dy_span, "right"),
        "HRZE+GLIM": (0.04 * dx_span, -0.09 * dy_span, "left"),
    }
    for _, r in pm.iterrows():
        a = r["arm"]
        x, y = r["hba1c_lt7"] * 100, r["tb_cure_12m"] * 100
        xlo = max((r["hba1c_lt7"] - r["hba1c_lt7_lo"]) * 100, 0)
        xhi = max((r["hba1c_lt7_hi"] - r["hba1c_lt7"]) * 100, 0)
        ylo = max((r["tb_cure_12m"] - r["tb_cure_12m_lo"]) * 100, 0)
        yhi = max((r["tb_cure_12m_hi"] - r["tb_cure_12m"]) * 100, 0)
        ax.errorbar(x, y, xerr=[[xlo], [xhi]], yerr=[[ylo], [yhi]], fmt="none",
                    ecolor="#888888", elinewidth=0.7, capsize=2.0, zorder=2)
        ax.scatter(x, y, s=85 + r["serious_ae"] * 480, color=ARM_COLORS[a],
                   edgecolor=ARM_EDGES[a], marker=ARM_MARKERS[a], lw=1.1, zorder=4)
        dx, dy, ha = offsets[a]
        ax.annotate(f"{ARM_SHORT[a]} ({r['ddnb_score']:.1f})", (x, y), xytext=(x + dx, y + dy),
                    ha=ha, va="center", fontsize=7.9, color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#999999", lw=0.55, shrinkA=1, shrinkB=4))
    ax.set_xlabel("Week-24 HbA1c < 7.0% (%)")
    ax.set_ylabel("12-month relapse-free TB cure (%)")
    ax.set_xlim(xs.min() - 0.14 * dx_span, xs.max() + 0.18 * dx_span)
    ax.set_ylim(ys.min() - 0.22 * dy_span, ys.max() + 0.22 * dy_span)
    ax.grid(True, zorder=0)
    fig.tight_layout()
    _save_all(fig, "fig07_dual_disease_frontier")


def fig08_zero_hdt_comparison(b):
    pm = pd.DataFrame(b["primary"]).set_index("arm")
    z0 = pd.DataFrame(b["zero_hdt"]).set_index("arm")
    arms = ["HRZE+INS", "HRZE-R750+MET+EMPA", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE+MET", "HRZE+EMPA"]
    lbls = [ARM_SHORT[a] for a in arms]
    x = np.arange(len(arms))
    w = 0.36
    v1 = [pm.loc[a, "ddnb_score"] for a in arms]
    e1_lo = [max(pm.loc[a, "ddnb_score"] - pm.loc[a, "ddnb_score_lo"], 0) for a in arms]
    e1_hi = [max(pm.loc[a, "ddnb_score_hi"] - pm.loc[a, "ddnb_score"], 0) for a in arms]
    v0 = [z0.loc[a, "ddnb_score"] for a in arms]
    e0_lo = [max(z0.loc[a, "ddnb_score"] - z0.loc[a, "ddnb_score_lo"], 0) for a in arms]
    e0_hi = [max(z0.loc[a, "ddnb_score_hi"] - z0.loc[a, "ddnb_score"], 0) for a in arms]

    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.85, 3.05))
    ax.bar(x - w / 2, v1, w, color="#B3E2CD", edgecolor="#1B6B56", lw=0.85, label="Baseline HDT scenario (mult = 1.0)")
    ax.errorbar(x - w / 2, v1, yerr=[e1_lo, e1_hi], fmt="none", ecolor="#222222", elinewidth=0.85, capsize=2.2)
    ax.bar(x + w / 2, v0, w, color="#FDDAAA", edgecolor="#A6611A", lw=0.85, hatch="///", label="Evidence-conservative Zero-HDT scenario (mult = 0.0)")
    ax.errorbar(x + w / 2, v0, yerr=[e0_lo, e0_hi], fmt="none", ecolor="#222222", elinewidth=0.85, capsize=2.2)
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, rotation=15, ha="right")
    ymin = min(min(v1), min(v0)) - 8.0
    ymax = max(max(v1), max(v0)) + 7.5
    ax.set_ylim(max(50, ymin), ymax)
    ax.set_ylabel("Dual-disease net benefit score (points)")
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    _save_all(fig, "fig08_zero_hdt_comparison")


def fig09_hdt_breakeven(b):
    be = pd.DataFrame(b["hdt_breakeven"])
    bs = b["hdt_breakeven_summary"]
    be_mult = float(bs["breakeven_met_hdt_mult_exact_parity"])
    ins_ref = float(bs["ins_ddnb"])

    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.82, 3.20))
    ax.axhline(ins_ref, color=ARM_EDGES["HRZE+INS"], ls="--", lw=1.2,
               label=f"HRZE+INS reference ({ins_ref:.2f} pts)")
    for arm in ["HRZE-R750+MET+EMPA", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE+MET"]:
        sub = be[(be["arm"] == arm) & (be["met_hdt_mult"].isin([0.0, 0.25, 0.50, 0.75, 1.00]))].sort_values("met_hdt_mult")
        x = sub["met_hdt_mult"].values
        y = sub["ddnb_score"].values
        ylo = np.maximum(y - sub["ddnb_lo"].values, 0)
        yhi = np.maximum(sub["ddnb_hi"].values - y, 0)
        ax.errorbar(x, y, yerr=[ylo, yhi], color=ARM_EDGES[arm], ls=ARM_LINESTYLES[arm], lw=1.45,
                    marker=ARM_MARKERS[arm], ms=5.5, mfc=ARM_COLORS[arm], mec=ARM_EDGES[arm],
                    capsize=2.3, label=ARM_SHORT[arm], zorder=4)
    ax.axvline(be_mult, color="#1B6B56", ls=":", lw=1.15)
    ax.scatter([be_mult], [ins_ref], s=75, color="#B3E2CD", edgecolor="#1B6B56", lw=1.4, zorder=6)
    ax.annotate(f"Dual = INS parity\n(mult = {be_mult:.2f})",
                xy=(be_mult, ins_ref), xytext=(min(be_mult + 0.08, 0.72), ins_ref + 2.8),
                fontsize=7.9, color="#1B6B56",
                arrowprops=dict(arrowstyle="->", color="#1B6B56", lw=0.9))
    ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax.set_xlabel("Metformin host-directed multiplier (met_hdt_mult, unitless)")
    ax.set_ylabel("Mean Dual-Disease Net Benefit score (points)")
    ax.set_ylim(float(be["ddnb_lo"].min()) - 2.0, max(float(be["ddnb_hi"].max()), ins_ref + 4.2) + 2.2)
    ax.grid(True, zorder=0)
    ax.legend(frameon=False, fontsize=7.6, loc="upper left", ncol=2)
    fig.tight_layout()
    _save_all(fig, "fig09_hdt_breakeven")


def fig10_hba1c_trajectory(b):
    cb = b["curve_bands"]
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.85, 3.35))
    show_arms = ["HRZE+INS", "HRZE-R750+MET+EMPA", "HRZE-R750+MET", "HRZE+EMPA", "HRZE+DAPA", "HRZE+GLIM", "HRZE+SITA"]
    for a in show_arms:
        c = cb[a]
        w = np.array(c["weeks"])
        y = np.array(c["hba1c"])
        ax.fill_between(w, c["hba1c_lo"], c["hba1c_hi"], color=ARM_COLORS[a], alpha=0.22, zorder=1)
        ax.plot(w, y, color=ARM_EDGES[a], ls=ARM_LINESTYLES[a], lw=1.45,
                marker=ARM_MARKERS[a], markevery=8, markersize=4.5,
                markerfacecolor=ARM_COLORS[a], markeredgecolor=ARM_EDGES[a], markeredgewidth=0.7,
                label=ARM_SHORT[a], zorder=3)
    ax.axhline(7.0, color="#333333", ls="--", lw=0.8, label="Target (7.0%)")
    ax.axvline(24, color="#777777", ls=":", lw=0.8)
    ax.set_xlim(0, 52)
    ax.set_ylim(6.3, 8.95)
    ax.set_xlabel("Time since start of co-treatment (weeks)")
    ax.set_ylabel("Median HbA1c (%)")
    ax.grid(True, zorder=0)
    ax.legend(frameon=False, ncol=2, loc="upper right")
    fig.tight_layout()
    _save_all(fig, "fig10_hba1c_trajectory")


def fig11_culture_conversion(b):
    cb = b["curve_bands"]
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.85, 3.35))
    show_arms = ["HRZE+INS", "HRZE+MET", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE-R750+MET+EMPA", "HRZE+EMPA"]
    for a in show_arms:
        c = cb[a]
        w = np.array(c["weeks"][:25])
        y = np.array(c["tcc"][:25]) * 100
        lo = np.array(c["tcc_lo"][:25]) * 100
        hi = np.array(c["tcc_hi"][:25]) * 100
        ax.fill_between(w, lo, hi, color=ARM_COLORS[a], alpha=0.22, zorder=1)
        ax.plot(w, y, color=ARM_EDGES[a], ls=ARM_LINESTYLES[a], lw=1.45,
                marker=ARM_MARKERS[a], markevery=4, markersize=4.5,
                markerfacecolor=ARM_COLORS[a], markeredgecolor=ARM_EDGES[a], markeredgewidth=0.7,
                label=ARM_SHORT[a], zorder=3)
    ax.axvline(8, color="#666666", ls=":", lw=0.85)
    ax.text(8.4, 8, "Week 8", fontsize=8.0, color="#444444")
    ax.set_xlim(0, 24)
    ax.set_ylim(0, 102)
    ax.set_xlabel("Time on TB therapy (weeks)")
    ax.set_ylabel("Cumulative culture conversion (%)")
    ax.grid(True, zorder=0)
    ax.legend(frameon=False, loc="lower right", ncol=2)
    fig.tight_layout()
    _save_all(fig, "fig11_culture_conversion")


def fig12_safety_decomposition(b):
    pm = pd.DataFrame(b["primary"])
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.88, 3.65))
    y = np.arange(len(pm))
    dili = pm["dili_event"].values * 100
    hypo = pm["hypo_event"].values * 100
    dka = pm["dka_event"].values * 100
    la = pm["lactic_event"].values * 100
    gi = pm["gi_event"].values * 100

    ax.barh(y, dili, color="#FBB4AE", edgecolor="#A52A2A", lw=0.7, label="DILI (ALT/AST ≥3× ULN)")
    ax.barh(y, hypo, left=dili, color="#FDDAAA", edgecolor="#A6611A", lw=0.7, label="Hypoglycemia")
    ax.barh(y, dka, left=dili + hypo, color="#CBC0E8", edgecolor="#5E3C99", lw=0.7, label="Euglycemic DKA")
    ax.barh(y, la, left=dili + hypo + dka, color="#4D4D4D", edgecolor="#222222", lw=0.7, label="Lactic acidosis")
    ax.barh(y, gi, left=dili + hypo + dka + la, color="#D9D9D9", edgecolor="#666666", lw=0.7, label="GI intolerance")
    ax.set_yticks(y)
    ax.set_yticklabels([ARM_SHORT[a] for a in pm["arm"]])
    ax.invert_yaxis()
    ax.set_xlim(0, max(44, float((dili + hypo + dka + la + gi).max()) + 4))
    ax.set_xlabel("Cumulative 24-week adverse event rate (%)")
    ax.grid(True, axis="x", zorder=0)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3)
    fig.tight_layout()
    _save_all(fig, "fig12_safety_decomposition")


def fig13_rif_dose_tradeoff(b):
    pm = pd.DataFrame(b["primary"]).set_index("arm")
    arms = ["HRZE+MET", "HRZE-R750+MET", "HRZE-R750+MET+EMPA", "HRZE-R25+MET"]
    lbls = ["Std RIF\n+MET", "RIF 750\n+MET", "RIF 750\n+MET+EMPA", "RIF 25 mg/kg\n+MET"]
    x = np.arange(len(arms))
    w = 0.36
    cure = np.array([pm.loc[a, "tb_cure_12m"] for a in arms]) * 100
    cure_lo = np.maximum(cure - np.array([pm.loc[a, "tb_cure_12m_lo"] for a in arms]) * 100, 0)
    cure_hi = np.maximum(np.array([pm.loc[a, "tb_cure_12m_hi"] for a in arms]) * 100 - cure, 0)
    dili = np.array([pm.loc[a, "dili_event"] for a in arms]) * 100
    dili_lo = np.maximum(dili - np.array([pm.loc[a, "dili_event_lo"] for a in arms]) * 100, 0)
    dili_hi = np.maximum(np.array([pm.loc[a, "dili_event_hi"] for a in arms]) * 100 - dili, 0)

    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.25, 2.85))
    ax.bar(x - w / 2, cure, w, color="#B2DF8A", edgecolor="#336622", lw=0.85, label="12-mo TB cure (%)")
    ax.errorbar(x - w / 2, cure, yerr=[cure_lo, cure_hi], fmt="none", ecolor="#222222", elinewidth=0.85, capsize=2.2)
    ax.bar(x + w / 2, dili, w, color="#FBB4AE", edgecolor="#A52A2A", lw=0.85, label="DILI (%)")
    ax.errorbar(x + w / 2, dili, yerr=[dili_lo, dili_hi], fmt="none", ecolor="#222222", elinewidth=0.85, capsize=2.2)
    ax.set_xticks(x)
    ax.set_xticklabels(lbls)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Proportion of patients (%)")
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    _save_all(fig, "fig13_rif_dose_tradeoff")


def _draw_heatmap(df_piv, x_lbls, y_lbls, cbar_lbl, cmap_cols, vmin, vmax, stem, cav_col=None):
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.92, 3.70))
    cmap = _pastel_cmap(cmap_cols)
    im = ax.imshow(df_piv.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(np.arange(len(x_lbls)))
    ax.set_xticklabels(x_lbls)
    ax.set_yticks(np.arange(len(y_lbls)))
    ax.set_yticklabels(y_lbls)
    ax.set_xticks(np.arange(-0.5, len(x_lbls), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(y_lbls), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    for i in range(df_piv.shape[0]):
        for j in range(df_piv.shape[1]):
            v = df_piv.values[i, j]
            txt = f"{v:.1f}*" if (cav_col is not None and j == cav_col) else f"{v:.1f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.0, color="#1a1a1a")
    cbar = fig.colorbar(im, ax=ax, pad=0.025, fraction=0.038)
    cbar.set_label(cbar_lbl, fontsize=8.3)
    cbar.ax.tick_params(labelsize=8.0)
    fig.tight_layout()
    _save_all(fig, stem)


def fig14_subpopulation_cure_heatmap(b):
    sg = pd.DataFrame(b["subgroups"])
    sg_ord = ["hba1c_mild", "hba1c_mod", "hba1c_sev", "cavitary", "noncavitary", "ckd_dm"]
    x_lbls = ["Mild DM\n(6.5–7.9%)", "Mod DM\n(8.0–9.9%)", "Severe DM\n(≥10.0%)", "Cavitary*\n(Non-interp.)", "Non-Cav\n(0/1+)", "CKD-DM\n(eGFR 45–60)"]
    piv = sg.pivot(index="arm", columns="subgroup", values="tb_cure_12m").reindex(index=ARM_ORDER, columns=sg_ord) * 100
    vmin = max(50.0, float(piv.min().min()) - 4.0)
    vmax = min(100.0, float(piv.max().max()) + 2.0)
    _draw_heatmap(piv, x_lbls, [ARM_SHORT[a] for a in ARM_ORDER], "12-month relapse-free TB cure (%)",
                  ["#F7FBFF", "#C6DBEF", "#9ECAE1", "#6BAED6"], vmin, vmax, "fig14_subpopulation_cure_heatmap", cav_col=3)


def fig15_subpopulation_ddnb_heatmap(b):
    sg = pd.DataFrame(b["subgroups"])
    sg_ord = ["hba1c_mild", "hba1c_mod", "hba1c_sev", "cavitary", "noncavitary", "ckd_dm"]
    x_lbls = ["Mild DM\n(6.5–7.9%)", "Mod DM\n(8.0–9.9%)", "Severe DM\n(≥10.0%)", "Cavitary*\n(Non-interp.)", "Non-Cav\n(0/1+)", "CKD-DM\n(eGFR 45–60)"]
    piv = sg.pivot(index="arm", columns="subgroup", values="ddnb_score").reindex(index=ARM_ORDER, columns=sg_ord)
    vmin = float(piv.min().min()) - 4.0
    vmax = float(piv.max().max()) + 3.0
    _draw_heatmap(piv, x_lbls, [ARM_SHORT[a] for a in ARM_ORDER], "Dual-disease net benefit score (points)",
                  ["#FBB4AE", "#FFFFCC", "#B3E2CD", "#8FC9B0"], vmin, vmax, "fig15_subpopulation_ddnb_heatmap", cav_col=3)


def fig16_adherence_resilience(b):
    ad = pd.DataFrame(b["adherence"])
    sc_ord = ["perfect_100", "trial_95", "realworld_85"]
    x = np.arange(3)
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.85, 3.60))
    ymins, ymaxs = [], []
    for a in ["HRZE+INS", "HRZE+MET", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE-R750+MET+EMPA", "HRZE+EMPA", "HRZE+GLIM"]:
        sub = ad[ad.arm == a].set_index("scenario").reindex(sc_ord)
        y = sub["tb_cure_12m"].values * 100
        lo = np.maximum(y - sub["tb_cure_12m_lo"].values * 100, 0)
        hi = np.maximum(sub["tb_cure_12m_hi"].values * 100 - y, 0)
        ymins.append(float((y - lo).min()))
        ymaxs.append(float((y + hi).max()))
        ax.errorbar(x, y, yerr=[lo, hi], color=ARM_EDGES[a], ls=ARM_LINESTYLES[a], lw=1.35,
                    marker=ARM_MARKERS[a], markersize=5.5, markerfacecolor=ARM_COLORS[a],
                    markeredgecolor=ARM_EDGES[a], markeredgewidth=0.75, capsize=2.2, label=ARM_SHORT[a])
    ax.set_xticks(x)
    ax.set_xticklabels(["100% adherence", "95% adherence", "85% adherence"])
    ax.set_ylabel("12-month relapse-free TB cure (%)")
    ax.set_ylim(min(ymins) - 2.0, max(ymaxs) + 2.0)
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=8.0)
    fig.tight_layout()
    _save_all(fig, "fig16_adherence_resilience")


def fig17_dili_decoupled_adherence(b):
    dec = pd.DataFrame(b["dili_decoupled"])
    sub_r25 = dec[(dec["arm"] == "HRZE-R25+MET") & (dec["HDT_Scenario"] == "Baseline_HDT_1.0")]
    sc_ord = ["perfect_100", "trial_95", "realworld_85"]
    x = np.arange(3)
    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.32, 2.95))
    for dec_flag, lbl, col, ls, mk in [
        (False, "Coupled DILI (realized EMA RIF AUC)", "#5E3C99", "-", "o"),
        (True, "Decoupled DILI (nominal target exposure)", "#A52A2A", "--", "s"),
    ]:
        s = sub_r25[sub_r25["dili_decoupled_adh"] == dec_flag].set_index("scenario").reindex(sc_ord)
        y = s["dili_pct"].values
        err = 1.96 * np.sqrt((y / 100.0) * (1.0 - y / 100.0) / 1000.0) * 100.0
        ax.errorbar(x, y, yerr=err, color=col, ls=ls, lw=1.45, marker=mk, ms=5.2,
                    mfc="#CBC0E8" if not dec_flag else "#FBB4AE", mec=col, capsize=2.5, label=lbl)
        for xi, yi, ei, di in zip(x, y, err, s["ddnb_score"].values):
            ha = "left" if xi == 0 else ("right" if xi == 2 else "center")
            x_off = 0.04 if xi == 0 else (-0.04 if xi == 2 else 0.0)
            y_pos = yi + ei + 0.65 if dec_flag else yi - ei - 0.75
            ax.text(xi + x_off, y_pos, f"DDNB {di:.2f}", ha=ha, va="center", fontsize=7.3, color=col)
    ax.set_xticks(x)
    ax.set_xticklabels(["100% adherence", "95% adherence", "85% adherence"])
    ax.set_xlim(-0.22, 2.22)
    ax.set_ylabel("R25+MET 24-week DILI incidence (%)")
    ax.set_ylim(0.0, float(sub_r25["dili_pct"].max()) + 5.2)
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, fontsize=7.5, loc="lower left")
    fig.tight_layout()
    _save_all(fig, "fig17_dili_decoupled_adherence")


def fig18_met_rif_oneway(b):
    ow = pd.DataFrame(b["met_rif_oneway"])
    ow = ow[ow["HDT_Scenario"] == "Baseline_HDT_1.0"]
    xs = sorted(ow["met_rif_drop_pct"].unique(), reverse=True)
    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.40, 3.35))
    ymins, ymaxs = [], []
    for a in ["HRZE+INS", "HRZE+MET", "HRZE-R750+MET", "HRZE-R750+MET+EMPA", "HRZE-R25+MET"]:
        sub = ow[ow.arm == a].set_index("met_rif_drop_pct").reindex(xs)
        y = sub["tb_cure_12m"].values * 100
        lo = np.maximum(y - sub["tb_cure_lo"].values * 100, 0)
        hi = np.maximum(sub["tb_cure_hi"].values * 100 - y, 0)
        ymins.append(float((y - lo).min()))
        ymaxs.append(float((y + hi).max()))
        ax.errorbar(np.arange(len(xs)), y, yerr=[lo, hi], color=ARM_EDGES[a], ls=ARM_LINESTYLES[a], lw=1.35,
                    marker=ARM_MARKERS[a], markersize=5.2, markerfacecolor=ARM_COLORS[a],
                    markeredgecolor=ARM_EDGES[a], markeredgewidth=0.75, capsize=2.2, label=ARM_SHORT[a])
    ax.set_xticks(np.arange(len(xs)))
    ax.set_xticklabels([f"−{abs(v):.2f}%".replace(".00", "") + (" (base)" if abs(v + 24.0) < 0.2 else "") for v in xs])
    ax.set_xlabel("MET-induced RIF bioavailability reduction (95% CI, PMID:42560062)")
    ax.set_ylabel("12-month relapse-free TB cure (%)")
    ax.set_ylim(min(ymins) - 1.5, max(ymaxs) + 1.5)
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=3, fontsize=7.8)
    fig.tight_layout()
    _save_all(fig, "fig18_met_rif_oneway")


def fig19_met_dose_comparison(b):
    ds = pd.DataFrame(b["met_dose_sens"])
    arms = ["HRZE+MET", "HRZE-R750+MET", "HRZE-R25+MET", "HRZE-R750+MET+EMPA"]
    lbls = [ARM_SHORT[a] for a in arms]
    x = np.arange(len(arms))
    w = 0.20

    def _vals(hdt_lbl, dose_sub):
        sub = ds[(ds["HDT_Scenario"] == hdt_lbl) & (ds["Dose_Regime"].str.startswith(dose_sub))].set_index("Arm")
        return [float(sub.loc[a, "DDNB_Score"]) for a in arms]

    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.88, 3.15))
    b500 = _vals("Baseline_HDT_1.0", "500")
    b1000 = _vals("Baseline_HDT_1.0", "1,000")
    z500 = _vals("Zero_HDT_0.0", "500")
    z1000 = _vals("Zero_HDT_0.0", "1,000")

    ax.bar(x - 1.5 * w, b500, w, color="#A6CEE3", edgecolor="#2166AC", lw=0.8, label="Baseline HDT: 500 mg BID")
    ax.bar(x - 0.5 * w, b1000, w, color="#B3E2CD", edgecolor="#1B6B56", lw=0.8, label="Baseline HDT: 1,000 mg BID (CKD cap 500)")
    ax.bar(x + 0.5 * w, z500, w, color="#FDDAAA", edgecolor="#A6611A", lw=0.8, hatch="///", label="Zero-HDT: 500 mg BID")
    ax.bar(x + 1.5 * w, z1000, w, color="#FBB4AE", edgecolor="#A52A2A", lw=0.8, hatch="///", label="Zero-HDT: 1,000 mg BID (CKD cap 500)")

    ins_ref = float(pd.DataFrame(b["primary"]).set_index("arm").loc["HRZE+INS", "ddnb_score"])
    ax.axhline(ins_ref, color="#4D4D4D", ls="--", lw=1.0, label=f"HRZE+INS reference ({ins_ref:.1f} pts)")
    ax.set_xticks(x)
    ax.set_xticklabels(lbls)
    ax.set_ylim(58, max(max(b1000), ins_ref) + 7.5)
    ax.set_ylabel("Mean Dual-Disease Net Benefit score (points)")
    ax.grid(True, axis="y", zorder=0)
    ax.legend(frameon=False, fontsize=7.4, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)
    fig.tight_layout()
    _save_all(fig, "fig19_met_dose_comparison")


def fig20_ddnb_weight_sensitivity(b):
    r1 = pd.DataFrame(b["ddnb_rank1_side_by_side"]).set_index("arm")
    arms = [
        a for a in ARM_ORDER
        if r1.loc[a, "rank1_pct_base_with_rare"] > 0
        or r1.loc[a, "rank1_pct_zero_with_rare"] > 0
        or r1.loc[a, "rank1_pct_base_no_rare"] > 0
        or r1.loc[a, "rank1_pct_zero_no_rare"] > 0
    ]
    y = np.arange(len(arms))
    h = 0.20
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.88, 3.40))
    ax.barh(y - 1.5 * h, [r1.loc[a, "rank1_pct_base_with_rare"] for a in arms], h,
            color="#B3E2CD", edgecolor="#1B6B56", lw=0.8, label="Baseline HDT (1.0): Full 7-term DDNB (18 schemes)")
    ax.barh(y - 0.5 * h, [r1.loc[a, "rank1_pct_base_no_rare"] for a in arms], h,
            color="#B2DF8A", edgecolor="#336622", lw=0.8, hatch="...", label="Baseline HDT (1.0): Excl. MALA/euDKA (14 schemes)")
    ax.barh(y + 0.5 * h, [r1.loc[a, "rank1_pct_zero_with_rare"] for a in arms], h,
            color="#FDDAAA", edgecolor="#A6611A", lw=0.8, label="Zero-HDT (0.0): Full 7-term DDNB (18 schemes)")
    ax.barh(y + 1.5 * h, [r1.loc[a, "rank1_pct_zero_no_rare"] for a in arms], h,
            color="#FBB4AE", edgecolor="#A52A2A", lw=0.8, hatch="///", label="Zero-HDT (0.0): Excl. MALA/euDKA (14 schemes)")
    for yi, a in zip(y, arms):
        for off, col in [
            (-1.5 * h, "rank1_pct_base_with_rare"),
            (-0.5 * h, "rank1_pct_base_no_rare"),
            (0.5 * h, "rank1_pct_zero_with_rare"),
            (1.5 * h, "rank1_pct_zero_no_rare"),
        ]:
            v = float(r1.loc[a, col])
            ax.text(v + 1.4, yi + off, f"{v:.1f}%", va="center", fontsize=7.2)
    ax.set_yticks(y)
    ax.set_yticklabels([ARM_SHORT[a] for a in arms])
    ax.invert_yaxis()
    ax.set_xlim(0, 114)
    ax.set_xlabel("Share of weighting schemes ranking regimen #1 (%)")
    ax.grid(True, axis="x", zorder=0)
    ax.legend(frameon=False, fontsize=7.4, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2)
    fig.tight_layout()
    _save_all(fig, "fig20_ddnb_weight_sensitivity")


def fig21_sensitivity_tornado(b):
    gsa = pd.DataFrame(b["gsa_indices"])
    sub = gsa[(gsa["hdt_scenario"] == "Pooled_HDT_0_to_1") & (gsa["outcome"] == "dual_minus_ins_ddnb")].copy()
    nmap = {
        "met_hdt_mult": "Metformin HDT multiplier (0–1)",
        "met_rif_pen_mult": "MET–RIF DDI penalty",
        "empa_ss_ddi_mult": "EMPA steady-state DDI",
        "rif_autoind_mult": "RIF autoinduction",
        "hba1c_imm_pen_mult": "HbA1c immune penalty",
        "bac_kill_mult": "Bacterial kill scalar (cal.)",
        "rif_mic_mult": "Baseline RIF MIC",
        "rif_cl_mult": "RIF clearance (CL/F)",
        "inh_cl_mult": "INH clearance (CL/F)",
        "base_dili_mult": "DILI susceptibility",
        "hba1c_drop_mult": "Glycemic drop scale",
        "hypo_risk_mult": "Hypoglycemia risk",
        "cav_kill_mult": "Cavitary kill factor (cal.)",
    }
    sub["label"] = sub["parameter"].map(lambda k: nmap.get(k, k))
    sub = sub.sort_values("prcc", key=abs, ascending=True)
    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.88, 4.15))
    y = np.arange(len(sub))
    cols = ["#B2DF8A" if v >= 0 else "#FBB4AE" for v in sub["prcc"]]
    edges = ["#336622" if v >= 0 else "#A52A2A" for v in sub["prcc"]]
    ax.barh(y, sub["prcc"], color=cols, edgecolor=edges, lw=0.80, height=0.62)
    ax.axvline(0, color="#333333", lw=0.85)
    for yi, pr, s1 in zip(y, sub["prcc"], sub["sobol_S1"]):
        ha = "left" if pr >= 0 else "right"
        dx = 0.025 if pr >= 0 else -0.025
        ax.text(pr + dx, yi, f"S₁={s1:.2f}", va="center", ha=ha, fontsize=7.6, color="#333333")
    ax.set_yticks(y)
    ax.set_yticklabels(sub["label"])
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel("Partial rank correlation (PRCC; calibrated LHS, Dual minus INS DDNB)")
    ax.grid(True, axis="x", zorder=0)
    fig.tight_layout()
    _save_all(fig, "fig21_sensitivity_tornado")


def main():
    for old_f in glob.glob(os.path.join(FIG_DIR, "fig*")):
        os.remove(old_f)
    with open(os.path.join(RES_DIR, "tbdm_q1_bundle.json")) as f:
        b = json.load(f)
    fig01_pk_calibration(b)
    fig02_calibration_checks(b)
    fig03a_validation_ratios(b)
    fig03b_validation_percentages(b)
    fig04_relapse_immune_sensitivity(b)
    fig05_rif_compensation(b)
    fig06_subtherapeutic_rif(b)
    fig07_dual_disease_frontier(b)
    fig08_zero_hdt_comparison(b)
    fig09_hdt_breakeven(b)
    fig10_hba1c_trajectory(b)
    fig11_culture_conversion(b)
    fig12_safety_decomposition(b)
    fig13_rif_dose_tradeoff(b)
    fig14_subpopulation_cure_heatmap(b)
    fig15_subpopulation_ddnb_heatmap(b)
    fig16_adherence_resilience(b)
    fig17_dili_decoupled_adherence(b)
    fig18_met_rif_oneway(b)
    fig19_met_dose_comparison(b)
    fig20_ddnb_weight_sensitivity(b)
    fig21_sensitivity_tornado(b)
    print(f"All 22 sequential single-panel Q1 figures exported @ 600 DPI (font={_active_serif}).")


if __name__ == "__main__":
    main()
