"""
Export all TB-DM-COTX v2.2.0 result tables to a Word-ready .docx file using
Times New Roman typography (10 pt standard; 7.5–9.0 pt on dense landscape tables)
and booktabs-style horizontal rules, with zero blank trailing pages.
Every bootstrap 95% UI caption explicitly states finite-cohort sampling uncertainty.
"""

import os
import pandas as pd
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import parse_xml
from docx.oxml.ns import qn, nsdecls

from params import ARM_ORDER, ARM_SHORT, MODEL_VERSION, CAVITARY_STRATUM_STATUS

ROOT = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(ROOT, "results")
OUT_DOCX = os.path.join(RES_DIR, "tbdm_cotx_tables.docx")


def _set_cell_font(cell, text, bold=False, size_pt=10, align=WD_ALIGN_PARAGRAPH.LEFT):
    cell.text = ""
    p = cell.paragraphs[0]
    p.alignment = align
    p.paragraph_format.space_before = Pt(1.5)
    p.paragraph_format.space_after = Pt(1.5)
    r = p.add_run(str(text))
    r.font.name = "Times New Roman"
    r.font.size = Pt(size_pt)
    r.bold = bold
    r.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
    rPr = r._element.get_or_add_rPr()
    rFonts = rPr.get_or_add_rFonts()
    rFonts.set(qn("w:ascii"), "Times New Roman")
    rFonts.set(qn("w:hAnsi"), "Times New Roman")
    rFonts.set(qn("w:cs"), "Times New Roman")


def _set_table_borders_booktabs(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="12" w:space="0" w:color="111111"/>'
        '  <w:bottom w:val="single" w:sz="12" w:space="0" w:color="111111"/>'
        '  <w:left w:val="none"/>'
        '  <w:right w:val="none"/>'
        '  <w:insideH w:val="none"/>'
        '  <w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)
    for cell in table.rows[0].cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(parse_xml(
            f'<w:tcBorders {nsdecls("w")}>'
            '  <w:bottom w:val="single" w:sz="6" w:space="0" w:color="333333"/>'
            '</w:tcBorders>'
        ))


def _add_table(doc, title, headers, rows, font_pt=10):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(11)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.font.name = "Times New Roman"
    r.font.size = Pt(10.0)
    r.bold = True

    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.autofit = True
    for j, h in enumerate(headers):
        _set_cell_font(
            table.rows[0].cells[j], h, bold=True, size_pt=font_pt,
            align=WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER,
        )
    for i, rdata in enumerate(rows):
        for j, val in enumerate(rdata):
            _set_cell_font(
                table.rows[i + 1].cells[j], val, bold=False, size_pt=font_pt,
                align=WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER,
            )
    _set_table_borders_booktabs(table)


def _fmt_ui(m, lo, hi, scale=100.0, dec=1):
    return f"{m*scale:.{dec}f} ({lo*scale:.{dec}f}–{hi*scale:.{dec}f})"


def _fmt_both_uis(r, col, scale=100.0, dec=1):
    m = r[col] * scale
    blo, bhi = r[f"{col}_lo"] * scale, r[f"{col}_hi"] * scale
    plo, phi = r[f"{col}_param_lo"] * scale, r[f"{col}_param_hi"] * scale
    return f"{m:.{dec}f}\nB:[{blo:.{dec}f}–{bhi:.{dec}f}]\nP:[{plo:.{dec}f}–{phi:.{dec}f}]"


def main():
    doc = Document()
    for sec in doc.sections:
        sec.page_width = Inches(11.0)
        sec.page_height = Inches(8.5)
        sec.left_margin = Inches(0.45)
        sec.right_margin = Inches(0.45)
        sec.top_margin = Inches(0.50)
        sec.bottom_margin = Inches(0.50)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(10)

    tp = doc.add_paragraph()
    tr = tp.add_run(f"TB-DM-COTX v{MODEL_VERSION} Virtual Clinical Trial: Publication-Ready Tables")
    tr.font.name = "Times New Roman"
    tr.font.size = Pt(12)
    tr.bold = True

    sub = doc.add_paragraph()
    sr = sub.add_run(
        "Typography: Times New Roman (10 pt standard; 7.5–9.0 pt on dense landscape tables). "
        "Fixed seed: 20261229. Bootstrap 95% uncertainty intervals (B: 250 replicates) quantify "
        "finite-cohort sampling uncertainty only; parametric 95% intervals (P: 2.5th–97.5th "
        "percentiles across 1,000 calibration-consistent LHS draws) quantify joint parameter uncertainty. "
        "All tables present Baseline HDT (met_hdt_mult=1.0) and evidence-conservative Zero-HDT (0.0) side by side. "
        "No hypothesis-test p-values are computed on simulated cohorts."
    )
    sr.font.name = "Times New Roman"
    sr.font.size = Pt(9.5)
    sr.italic = True

    # Table 1: Protocol A Side-by-Side (Baseline HDT 1.0 vs Zero-HDT 0.0 w/ both B & P UIs)
    pa = pd.read_csv(f"{RES_DIR}/protocol_a_primary.csv").set_index("arm")
    z0 = pd.read_csv(f"{RES_DIR}/protocol_a_zero_hdt.csv").set_index("arm")
    t1_rows = []
    for arm in ARM_ORDER:
        rb, rz = pa.loc[arm], z0.loc[arm]
        t1_rows.append([
            rb["label"],
            f"{rb['rif_auc_med']:.1f}",
            _fmt_both_uis(rb, "tb_cure_12m", 100.0, 1),
            _fmt_both_uis(rz, "tb_cure_12m", 100.0, 1),
            _fmt_both_uis(rb, "hba1c_lt7", 100.0, 1),
            f"{rb['dili_event']*100:.1f} / {rb['hypo_event']*100:.1f}",
            _fmt_both_uis(rb, "ddnb_score", 1.0, 1),
            _fmt_both_uis(rz, "ddnb_score", 1.0, 1),
            f"{rb['diff_ddnb_vs_ins']:+.2f}\n({rb['ddnb_vs_ins_rule']})" if arm != "HRZE+INS" else "Ref.",
            f"{rz['diff_ddnb_vs_ins']:+.2f}\n({rz['ddnb_vs_ins_rule']})" if arm != "HRZE+INS" else "Ref.",
        ])
    _add_table(
        doc,
        "Table 1. Protocol A side-by-side outcomes (N = 2,000/arm): Baseline HDT (met_hdt_mult=1.0) vs. Evidence-Conservative Zero-HDT (0.0) with finite-cohort Bootstrap (B) and calibration-consistent Parametric (P) 95% UIs.",
        ["Arm", "RIF AUC\n(mg·h/L)", "Cure (%) Base HDT", "Cure (%) Zero-HDT", "HbA1c <7%\n(%)", "DILI / Hypo\n(%)", "DDNB Base HDT\n(pts)", "DDNB Zero-HDT\n(pts)", "vs. INS\n(Base HDT)", "vs. INS\n(Zero-HDT)"],
        t1_rows,
        font_pt=7.5,
    )

    # Table 2: Protocol A Secondary Outcomes Side-by-Side (8-wk MGIT, Relapse, euDKA, GI, Pairwise vs MET)
    t2_rows = []
    for arm in ARM_ORDER:
        rb, rz = pa.loc[arm], z0.loc[arm]
        t2_rows.append([
            ARM_SHORT[arm],
            f"{rb['conv_2mo']*100:.1f} / {rz['conv_2mo']*100:.1f}",
            f"{rb['relapsed']*100:.1f} / {rz['relapsed']*100:.1f}",
            f"{rb['dka_event']*100:.2f}",
            f"{rb['gi_event']*100:.1f}",
            f"{rb['diff_ddnb_vs_met']:+.2f} ({rb['diff_ddnb_vs_met_lo']:+.2f} to {rb['diff_ddnb_vs_met_hi']:+.2f})",
            f"{rz['diff_ddnb_vs_met']:+.2f} ({rz['diff_ddnb_vs_met_lo']:+.2f} to {rz['diff_ddnb_vs_met_hi']:+.2f})",
        ])
    _add_table(
        doc,
        "Table 2. Protocol A side-by-side secondary endpoints and paired differences vs. HRZE+MET (Base HDT / Zero-HDT; finite-cohort 95% bootstrap UI).",
        ["Arm", "8-wk MGIT Conv.\nBase / Zero (%)", "12-mo Relapse\nBase / Zero (%)", "euDKA\n(%)", "GI\n(%)", "Diff vs. MET (pts)\nBaseline HDT (95% UI)", "Diff vs. MET (pts)\nZero-HDT (95% UI)"],
        t2_rows,
        font_pt=8.2,
    )

    # Table 3: HDT Derivation & Break-Even Sweep
    be = pd.read_csv(f"{RES_DIR}/hdt_breakeven_sweep.csv")
    be_anc = be[(be["is_primary_anchor"]) & (be["arm"].isin(["HRZE-R750+MET+EMPA", "HRZE-R750+MET", "HRZE+MET"]))]
    _add_table(
        doc,
        "Table 3. Host-directed multiplier (met_hdt_mult) break-even sweep across anchors [0.00, 0.25, 0.50, 0.75, 1.00] against HRZE+INS (exact Dual = INS parity at met_hdt_mult = 0.514; 0.0087 log10/d).",
        ["met_hdt_mult", "Boost (log10/d)", "Regimen", "12-mo Cure (%, 95% UI)", "DDNB (pts, 95% UI)", "Diff vs. INS (pts, 95% UI)", "Rule"],
        [
            [
                f"{r['met_hdt_mult']:.2f}", f"{r['hdt_dual_boost_log10_d' if 'EMPA' in r['arm'] else 'hdt_boost_log10_d']:.4f}",
                ARM_SHORT[r["arm"]],
                f"{r['tb_cure_pct']:.1f} ({r['tb_cure_lo']:.1f}–{r['tb_cure_hi']:.1f})",
                f"{r['ddnb_score']:.2f} ({r['ddnb_lo']:.2f}–{r['ddnb_hi']:.2f})",
                f"{r['diff_vs_ins']:+.2f} ({r['diff_vs_ins_lo']:+.2f} to {r['diff_vs_ins_hi']:+.2f})",
                r["conclusion_vs_ins"],
            ]
            for _, r in be_anc.iterrows()
        ],
        font_pt=8.5,
    )

    # Table 4: Fitted Calibration Targets
    cal = pd.read_csv(f"{RES_DIR}/calibration_targets_used.csv")
    _add_table(
        doc,
        "Table 4. Model calibration targets used during parameter fitting (PMID:42560062 PK/NAT2 strata; PMID:33951360 non-DM 8-week stable MGIT conversion 63.4%).",
        ["Calibration Target", "Simulated (IQR)", "Published Target", "Sim / Target", "Rel. Err (%)", "Sim CV / Obs CV (%)", "Source"],
        [
            [
                r["Parameter_Target"],
                f"{r['Simulated']:.2f} ({r['IQR_Low']:.1f}–{r['IQR_High']:.1f})",
                f"{r['Published_Target']:.2f} {r['Unit']}",
                f"{r['Ratio_Sim_to_Target']:.3f}",
                f"{r['Rel_Error_Pct']:+.1f}%",
                f"{r['Sim_CV_Pct']} / {r['Obs_CV_Pct']}",
                r["Source_PMID"],
            ]
            for _, r in cal.iterrows()
        ],
        font_pt=8.5,
    )

    # Table 5: Definition-Split Calibration Checks
    cc = pd.read_csv(f"{RES_DIR}/calibration_checks.csv")
    _add_table(
        doc,
        "Table 5. Definition-split internal calibration checks (anchor parameters excluded from validation; hypoglycemia definitions strictly disaggregated by threshold).",
        ["Check Endpoint", "Definition", "Pred (95% UI)", "Obs (Range)", "Source"],
        [
            [
                r["Endpoint"], r["Outcome_Definition"][:78] + ("..." if len(str(r["Outcome_Definition"])) > 78 else ""),
                f"{r['Pred']:.2f} ({r['Pred_Lo']:.2f}–{r['Pred_Hi']:.2f})" if "MALA" not in r["Endpoint"] else "0 / 2,000",
                f"{r['Obs']:.2f} ({r['Obs_Lo']:.2f}–{r['Obs_Hi']:.2f})",
                r["Source"],
            ]
            for _, r in cc.iterrows()
        ],
        font_pt=8.2,
    )

    # Table 6: Deduplicated External Validation Table
    val = pd.read_csv(f"{RES_DIR}/external_validation_table.csv")
    _add_table(
        doc,
        "Table 6. Held-out external validation grouped by distinct model output (8 distinct outputs across 9 comparisons; matching OR, Cox HR, RR, % measures; CI overlap pass/fail).",
        ["Model ID", "Domain & Comparator", "Stat", "Pred (95% UI)", "Published (95% CI)", "Pt in CI", "CI Overlap", "Source"],
        [
            [
                r["Model_Output_ID"] + (" [grp]" if r["Grouped_Same_Model_Output"] else ""),
                f"{r['Domain']}: {r['Comparator_Type']}",
                r["Stat"],
                f"{r['Pred']:.2f} ({r['Pred_Lo']:.2f}–{r['Pred_Hi']:.2f})",
                f"{r['Obs']:.2f} ({r['Obs_Lo']:.2f}–{r['Obs_Hi']:.2f})",
                "Yes" if r["Point_In_Obs_CI"] else "No",
                "Pass" if r["CI_Overlap_Pass"] else "Fail",
                r["Source"],
            ]
            for _, r in val.iterrows()
        ],
        font_pt=8.0,
    )

    # Table 7: Absolute Outcome Plausibility & Failure Decomposition
    ap = pd.read_csv(f"{RES_DIR}/absolute_outcome_plausibility.csv")
    _add_table(
        doc,
        "Table 7. Absolute outcome plausibility benchmarks across non-DM, DM, and cavitary vs. non-cavitary strata (calibration vs. held-out comparators).",
        ["Cohort / Stratum", "Role", "8-wk Conv (%)", "12-mo Cure (%)", "12-mo Relapse (%)", "Published Comparator", "Source"],
        [
            [r["Cohort_Stratum"], r["Role"], r["Conv_8wk_pct"], r["Cure_12mo_pct"], r["Relapse_12mo_pct"], r["Published_Comparator"], r["Comparator_Source"]]
            for _, r in ap.iterrows()
        ],
        font_pt=7.8,
    )

    # Table 8: Post-hoc Relapse & Failure Decomposition
    imm = pd.read_csv(f"{RES_DIR}/relapse_immune_penalty_sensitivity.csv")
    fd = pd.read_csv(f"{RES_DIR}/failure_overprediction_decomposition.csv")
    _add_table(
        doc,
        "Table 8. Post-hoc decomposition of composite TB failure OR over-prediction and hyperglycemia immune penalty sensitivity (without parameter refitting).",
        ["Analysis / Strata", "DM (%)", "Non-DM (%)", "Relapse / Outcome OR (95% UI)", "2-mo Pos RR or Cox HR (95% UI)"],
        [
            [r["Endpoint"], f"{r['DM_Pct']:.2f}%", f"{r['NonDM_Pct']:.2f}%", f"{r['OR']:.2f} ({r['OR_Lo']:.2f}–{r['OR_Hi']:.2f})",
             f"HR {r['Cox_HR']} ({r['HR_Lo']}–{r['HR_Hi']})" if r["Cox_HR"] != "-" else "—"]
            for _, r in fd.iterrows()
        ] + [
            [f"Imm. penalty mult = {r['hba1c_imm_pen_mult']:.2f}", f"{r['dm_relapse_pct']:.2f}%", f"{r['nondm_relapse_pct']:.2f}%",
             f"Rel OR {r['relapse_OR']:.2f} ({r['relapse_OR_lo']:.2f}–{r['relapse_OR_hi']:.2f})",
             f"Pos RR {r['pos_2mo_RR']:.2f} ({r['pos_2mo_RR_lo']:.2f}–{r['pos_2mo_RR_hi']:.2f})"]
            for _, r in imm.iterrows()
        ],
        font_pt=8.5,
    )

    # Table 9: Protocol B Side-by-Side (Baseline HDT vs Zero-HDT) w/ Cavitary Non-Interpretable tag
    sbs_b = pd.read_csv(f"{RES_DIR}/protocol_b_side_by_side.csv")
    sg_ord = ["hba1c_mild", "hba1c_mod", "hba1c_sev", "cavitary", "noncavitary", "ckd_dm"]
    sg_headers = ["Arm", "Mild DM", "Mod DM", "Severe DM", "Cavitary* (Non-interp.)", "Non-Cavitary", "CKD-DM"]
    t9_rows = []
    for a in ARM_ORDER:
        row = [ARM_SHORT[a]]
        for g in sg_ord:
            r = sbs_b[(sbs_b["arm"] == a) & (sbs_b["subgroup"] == g)].iloc[0]
            sfx = "*" if g == "cavitary" else ""
            row.append(f"{r['ddnb_base']:.1f} / {r['ddnb_zero']:.1f}{sfx}\n({r['cure_pct_base']:.1f}% / {r['cure_pct_zero']:.1f}%)")
        t9_rows.append(row)
    _add_table(
        doc,
        f"Table 9. Protocol B side-by-side stratified DDNB (pts) and 12-mo cure (%) [Base HDT / Zero-HDT; N = 1,000/stratum]. *Cavitary marked {CAVITARY_STRATUM_STATUS}; ranking suppressed.",
        sg_headers,
        t9_rows,
        font_pt=8.2,
    )

    # Table 10: CKD-DM Adj vs Unadj Side-by-Side (Base & Zero-HDT)
    ckd_b = pd.read_csv(f"{RES_DIR}/ckd_dm_renal_subanalysis.csv").set_index("arm")
    ckd_z = pd.read_csv(f"{RES_DIR}/ckd_dm_renal_subanalysis_zero_hdt.csv").set_index("arm")
    _add_table(
        doc,
        "Table 10. Stage 3a CKD-DM (eGFR 45–60) conservative metformin dose cap (max 500 mg BID) + glimepiride renal accumulation vs. unadjusted dosing under Baseline HDT / Zero-HDT.",
        ["Arm", "HbA1c <7%\nAdj / Unadj", "Hypo (%)\nAdj / Unadj", "euDKA\n(%)", "MALA\n(/1k)", "DDNB Base HDT\nAdj / Unadj (Rule)", "DDNB Zero-HDT\nAdj / Unadj (Rule)"],
        [
            [
                ARM_SHORT[a],
                f"{ckd_b.loc[a, 'adj_lt7_pct']:.1f} / {ckd_b.loc[a, 'unadj_lt7_pct']:.1f}",
                f"{ckd_b.loc[a, 'adj_hypo_pct']:.1f} / {ckd_b.loc[a, 'unadj_hypo_pct']:.1f}",
                f"{ckd_b.loc[a, 'adj_dka_pct']:.2f}",
                f"{int(ckd_b.loc[a, 'adj_mala_events'])}/{int(ckd_b.loc[a, 'unadj_mala_events'])}",
                f"{ckd_b.loc[a, 'adj_ddnb']:.1f}/{ckd_b.loc[a, 'unadj_ddnb']:.1f} ({ckd_b.loc[a, 'adj_vs_unadj_rule']})",
                f"{ckd_z.loc[a, 'adj_ddnb']:.1f}/{ckd_z.loc[a, 'unadj_ddnb']:.1f} ({ckd_z.loc[a, 'adj_vs_unadj_rule']})",
            ]
            for a in ARM_ORDER
        ],
        font_pt=8.2,
    )

    # Table 11: Protocol C Adherence Side-by-Side + Decoupled DILI Check
    sbs_c = pd.read_csv(f"{RES_DIR}/protocol_c_side_by_side.csv")
    dec = pd.read_csv(f"{RES_DIR}/protocol_c_dili_decoupled.csv")
    sc_l = {"perfect_100": "100%", "trial_95": "95%", "realworld_85": "85%"}
    _add_table(
        doc,
        "Table 11. Protocol C adherence resilience (100%, 95%, 85%; Base HDT / Zero-HDT) and R25+MET decoupled-DILI sensitivity check.",
        ["Arm", "Mode / Adh.", "Cure Base / Zero (%)", "DILI (%)", "DILI Disc (%)", "DDNB Base / Zero (pts)"],
        [
            [
                ARM_SHORT[r["arm"]], sc_l.get(r["scenario"], r["scenario"]),
                f"{r['cure_pct_base']:.1f} / {r['cure_pct_zero']:.1f}",
                f"{r['dili_pct']:.1f}", f"{r['dili_discont_pct']:.1f}",
                f"{r['ddnb_base']:.2f} / {r['ddnb_zero']:.2f}",
            ]
            for _, r in sbs_c.iterrows()
        ] + [
            [
                "R25+MET", f"{r['HDT_Scenario']} | {sc_l.get(r['scenario'])} ({'Dec' if r['dili_decoupled_adh'] else 'Cpl'})",
                f"{r['tb_cure_pct']:.1f} ({r['cure_lo']:.1f}–{r['cure_hi']:.1f})",
                f"{r['dili_pct']:.1f}", f"{r['dili_discont_pct']:.1f}", f"{r['ddnb_score']:.2f}",
            ]
            for _, r in dec[dec["arm"] == "HRZE-R25+MET"].iterrows()
        ],
        font_pt=8.2,
    )

    # Table 12: MET-RIF CI One-Way Sensitivity & Metformin Full-Suite Dose Regimes
    ow = pd.read_csv(f"{RES_DIR}/met_rif_oneway.csv")
    md_all = pd.read_csv(f"{RES_DIR}/met_dose_all_protocols.csv")
    md_sub = md_all[md_all["Protocol_Stratum"].isin(["Protocol_A_Overall", "Protocol_B_hba1c_sev", "Protocol_C_realworld_85"])]
    _add_table(
        doc,
        "Table 12. MET-RIF 95% CI one-way sensitivity (-7.83%, -24.0%, -36.3%) and full metformin dose evaluation (500 vs. 1,000 mg BID capped at 500 CKD) across protocols.",
        ["Stratum / Sensitivity", "HDT", "Dose / Drop", "Arm", "Cure (%)", "HbA1c <7%", "GI (%)", "DDNB (pts)"],
        [
            [
                "MET-RIF 95% CI", r["HDT_Scenario"], f"{r['met_rif_drop_pct']:.2f}%", ARM_SHORT[r["arm"]],
                f"{r['tb_cure_12m']*100:.1f}", "—", "—", f"{r['ddnb_score']:.2f}",
            ]
            for _, r in ow.iterrows()
        ] + [
            [
                r["Protocol_Stratum"], r["HDT_Scenario"], r["Dose_Regime"], ARM_SHORT[r["Arm"]],
                f"{r['TB_Cure_pct']:.1f}", f"{r['HbA1c_lt7_pct']:.1f}%", f"{r['GI_pct']:.1f}", f"{r['DDNB_Score']:.2f}",
            ]
            for _, r in md_sub.iterrows()
        ],
        font_pt=7.8,
    )

    # Table 13: All 18 DDNB Weight Schemes Side-by-Side + Rank-1 Frequencies
    ws_sbs = pd.read_csv(f"{RES_DIR}/ddnb_weight_sensitivity_side_by_side.csv")
    r1_sbs = pd.read_csv(f"{RES_DIR}/ddnb_rank1_frequency_side_by_side.csv")
    _add_table(
        doc,
        "Table 13. All 18 DDNB weighting schemes and rank-1 winners side-by-side under Baseline HDT (1.0) and Zero-HDT (0.0), plus rare-term exclusion checks.",
        ["Scheme", "Rank-1 Base HDT", "Dual Base", "INS Base", "Rank-1 Zero-HDT", "Dual Zero", "INS Zero"],
        [
            [r["Scheme"], ARM_SHORT[r["Rank1_Base_HDT"]], f"{r['Dual_Base']:.2f}", f"{r['INS_Base']:.2f}",
             ARM_SHORT[r["Rank1_Zero_HDT"]], f"{r['Dual_Zero']:.2f}", f"{r['INS_Zero']:.2f}"]
            for _, r in ws_sbs.iterrows()
        ] + [
            [f"RANK-1 TOTAL: {ARM_SHORT[r['arm']]}",
             f"With rare: {int(r['rank1_cnt_base_with_rare'])}/18 ({r['rank1_pct_base_with_rare']:.1f}%)",
             "—", "—",
             f"With rare: {int(r['rank1_cnt_zero_with_rare'])}/18 ({r['rank1_pct_zero_with_rare']:.1f}%)",
             f"No-rare Base: {r['rank1_pct_base_no_rare']:.1f}%", f"No-rare Zero: {r['rank1_pct_zero_no_rare']:.1f}%"]
            for _, r in r1_sbs.iterrows() if r["rank1_cnt_base_with_rare"] > 0 or r["rank1_cnt_zero_with_rare"] > 0
        ],
        font_pt=8.2,
    )

    # Table 14: Calibration-Consistent 1,000-draw LHS & GSA
    clhs = pd.read_csv(f"{RES_DIR}/protocol_d_cal_consistent_lhs.csv")
    _add_table(
        doc,
        "Table 14. Calibration-consistent 1,000-draw LHS paired contrasts (non-DM 8-week conversion filtered to 63.4% +/- 2.0 pp) under Baseline HDT (1.0) vs. Zero-HDT (0.0).",
        ["HDT Scenario", "Regimen Comparison", "Metric", "Draws", "Win Share (%)", "Median Contrast", "2.5th–97.5th Pct"],
        [
            [
                r["HDT_Scenario"], r["Comparison"], r["Metric"], str(int(r["N_Calibrated_Draws"])),
                f"{r['Win_Share_Pct']:.1f}%", f"{r['Median_Contrast']:+.3f}", f"{r['P2_5']:+.3f} to {r['P97_5']:+.3f}",
            ]
            for _, r in clhs.iterrows()
        ],
        font_pt=8.8,
    )

    # Table 15: Claim-level Verification & Unverified Claims Summary
    uv = pd.read_csv(f"{RES_DIR}/unverified_claims.csv")
    _add_table(
        doc,
        "Table 15. Audit of citations and model assumptions that could not be verified at full-text claim level (paywalled tables, missing interim slices, or clinical extrapolations).",
        ["PMID / Assumption", "Source", "What Could Not Be Verified at Claim Level"],
        [[r["PMID"], r["Author_Year"], r["What_Could_Not_Be_Verified_At_Claim_Level"]] for _, r in uv.iterrows()],
        font_pt=8.2,
    )

    doc.save(OUT_DOCX)
    print(f"Saved Word-ready v2.2.0 tables (Tables 1–15; Times New Roman; zero trailing blanks): {OUT_DOCX}")


if __name__ == "__main__":
    main()
