"""
Literature-anchored parameters, DDNB weights, pastel colour/style mappings,
and registries separating calibration targets, internal calibration checks,
held-out external validation contrasts, HDT derivation, metformin dosing
definitions, and non-DM/DM plausibility comparators for TB-DM-COTX (v2.2.0).

All random streams use SEED = 20261229 for complete reproducibility.
Baseline PK targets (PMID:42560062) derive from an HIV-positive, non-diabetic
adult cohort (N = 78; metformin 500 mg twice daily); extrapolation to diabetic TB
patients is an explicit modeling assumption.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional

MODEL_VERSION = "2.2.0"
SEED = 20261229
# Set FONT_OVERRIDE = "Times New Roman" on systems with Microsoft core fonts installed
FONT_OVERRIDE: Optional[str] = None

INTENSIVE_DAYS = 56          # 8 weeks HRZE
CONTINUATION_DAYS = 112      # 16 weeks HR (total TB tx = 168 days = 24 weeks)
TREATMENT_DAYS = INTENSIVE_DAYS + CONTINUATION_DAYS
FOLLOWUP_DAYS = 196          # 28 weeks post-treatment (total = 364 days = 52 weeks)
TOTAL_DAYS = TREATMENT_DAYS + FOLLOWUP_DAYS

# Bacterial kill calibration factor fitted strictly on non-diabetic cohort (mode='nondm', N=2,000)
# via grid bisection to match Study 31 control 8-week stable MGIT conversion of 63.4% (PMID:33951360)
NONDM_KILL_SCALE = 0.835
# Sensitivity bacterial kill scale matching METRIF control 8-week MGIT conversion (85.8%; PMID:34849651)
METRIF_SENS_KILL_SCALE = 1.300
# Published 95% CI for metformin-induced rifampicin bioavailability change (PMID:42560062)
MET_RIF_DDI_CI_RANGE: List[float] = [-0.0783, -0.240, -0.363]

# ---------------------------------------------------------------------------
# Explicit Dual-Disease Net Benefit (DDNB) score weights (printed to CSV/DOCX)
# ---------------------------------------------------------------------------
DDNB_WEIGHTS: Dict[str, float] = {
    "tb_cure_12m": 55.0,       # Reward for 12-month relapse-free TB cure
    "hba1c_lt7": 45.0,         # Reward for Week-24 HbA1c < 7.0% (linear ramp from 10% -> 7%)
    "dili_event": -28.0,       # Penalty for DILI (ALT/AST >= 3x ULN)
    "hypo_event": -20.0,       # Penalty for clinically significant hypoglycemia
    "dka_event": -28.0,        # Penalty for euglycemic DKA / severe volume depletion
    "lactic_event": -35.0,     # Penalty for metformin-associated lactic acidosis
    "gi_event": -6.0,          # Penalty for treatment-limiting GI intolerance
}


@dataclass(frozen=True)
class TBDrugSpec:
    name: str
    cl_l_per_h: float
    cl_cv: float
    vd_l: float
    vd_cv: float
    bioavail_cv: float
    fu_plasma: float
    r_rim_plasma: float
    r_cas_plasma: float
    k_cas_in: float
    k_cas_out: float
    fu_caseum: float
    mic_median: float
    mic_log_sd: float
    emax_fast: float
    emax_slow: float
    ec50_mult_mic: float
    hill: float
    pmid_source: str


TB_DRUGS: Dict[str, TBDrugSpec] = {
    # Baseline pre-autoinduction CL/F = 13.1 L/h; Week-5 hepatic autoinduction (approx 1.18x)
    # yields effective Week-5 CL/F = 15.46 L/h, matching PMID:42560062 Table 3 (15.8 L/h).
    "RIF": TBDrugSpec(
        name="Rifampicin",
        cl_l_per_h=13.1, cl_cv=0.422, vd_l=58.0, vd_cv=0.22, bioavail_cv=0.18,
        fu_plasma=0.15,
        r_rim_plasma=1.35, r_cas_plasma=0.72, k_cas_in=0.28, k_cas_out=0.26, fu_caseum=0.055,
        mic_median=0.125, mic_log_sd=0.45,
        emax_fast=0.42, emax_slow=0.29, ec50_mult_mic=1.65, hill=1.45,
        pmid_source="42560062; 31049868",
    ),
    "INH": TBDrugSpec(
        name="Isoniazid",
        cl_l_per_h=16.5, cl_cv=0.169, vd_l=42.0, vd_cv=0.18, bioavail_cv=0.218,
        fu_plasma=0.90,
        r_rim_plasma=1.10, r_cas_plasma=0.75, k_cas_in=0.45, k_cas_out=0.45, fu_caseum=0.92,
        mic_median=0.06, mic_log_sd=0.45,
        emax_fast=0.44, emax_slow=0.09, ec50_mult_mic=2.0, hill=1.50,
        pmid_source="42560062",
    ),
    "PZA": TBDrugSpec(
        name="Pyrazinamide",
        cl_l_per_h=3.88, cl_cv=0.24, vd_l=45.0, vd_cv=0.18, bioavail_cv=0.12,
        fu_plasma=0.85,
        r_rim_plasma=1.00, r_cas_plasma=0.82, k_cas_in=0.50, k_cas_out=0.50, fu_caseum=0.88,
        mic_median=25.0, mic_log_sd=0.38,
        emax_fast=0.18, emax_slow=0.22, ec50_mult_mic=0.82, hill=1.35,
        pmid_source="42560062",
    ),
    "EMB": TBDrugSpec(
        name="Ethambutol",
        cl_l_per_h=36.0, cl_cv=0.28, vd_l=180.0, vd_cv=0.22, bioavail_cv=0.15,
        fu_plasma=0.80,
        r_rim_plasma=2.60, r_cas_plasma=0.90, k_cas_in=0.38, k_cas_out=0.38, fu_caseum=0.70,
        mic_median=1.0, mic_log_sd=0.35,
        emax_fast=0.15, emax_slow=0.07, ec50_mult_mic=1.35, hill=1.30,
        pmid_source="38032920; 42813385",
    ),
}


@dataclass(frozen=True)
class DMDrugSpec:
    name: str
    rif_auc_ratio: float
    rif_pd_attenuation: float
    base_hba1c_drop: float        # Typical 24w HbA1c drop (%) at baseline HbA1c = 8.5%
    egfr_sens: float              # Renal attenuation on glycemic effect (0..1)
    hypoglycemia_prob_24w: float  # Clinically significant hypoglycemia (6-month risk)
    gi_prob_24w: float            # GI intolerance / nausea / diarrhea (6-month risk)
    dka_prob_24w: float           # Euglycemic DKA / severe ketoacidosis (6-month risk; recalibrated!)
    lactic_acid_base: float       # MALA (6-month risk; recalibrated to JAMA PMID:25536258!)
    hdt_immune_boost: float       # Direct macrophage/autophagy TB kill boost (log10 CFU/d equiv)
    tb_rif_f_mult: float          # RIF bioavailability multiplier (PMID:42560062)
    tb_inh_f_mult: float          # INH bioavailability multiplier (PMID:42560062)
    tb_emb_antag: float           # EMB kill multiplier (PMID:38032920)
    pmid_source: str


DM_DRUGS: Dict[str, DMDrugSpec] = {
    "INS": DMDrugSpec(
        name="Basal Insulin (titrated)",
        rif_auc_ratio=1.00, rif_pd_attenuation=1.00,
        base_hba1c_drop=2.05, egfr_sens=0.0,
        hypoglycemia_prob_24w=0.155, gi_prob_24w=0.020, dka_prob_24w=0.0010, lactic_acid_base=0.0,
        hdt_immune_boost=0.0, tb_rif_f_mult=1.00, tb_inh_f_mult=1.00, tb_emb_antag=1.00,
        pmid_source="14578243; 27098525; 25929311; 39927997; 36129996",
    ),
    "MET": DMDrugSpec(
        name="Metformin (500–1000 mg BID)",
        rif_auc_ratio=1.00, rif_pd_attenuation=0.98,
        base_hba1c_drop=1.35, egfr_sens=0.15,
        hypoglycemia_prob_24w=0.012, gi_prob_24w=0.135, dka_prob_24w=0.0005,
        # JAMA systematic review (PMID:25536258): ~3-10 / 100,000 py (~0.00006 per 6 mo base)
        lactic_acid_base=0.00006,
        hdt_immune_boost=0.015,   # Exploratory cavitary-anchored HDT term (PMID:29540054; PMID:34849651 cavity closure only)
        tb_rif_f_mult=0.76,       # -24.0% RIF F (PMID:42560062)
        tb_inh_f_mult=0.844,      # -15.6% INH F (PMID:42560062)
        tb_emb_antag=0.78,        # FIC > 2.0 (PMID:38032920)
        pmid_source="42560062; 22275444; 27493136; 25536258; 29540054; 34849651; 38032920",
    ),
    "EMPA": DMDrugSpec(
        name="Empagliflozin 10 mg QD",
        rif_auc_ratio=1.352,      # Single-dose RIF OATP inhibition (PMID:24491572)
        rif_pd_attenuation=1.02,
        base_hba1c_drop=1.05, egfr_sens=0.70,
        hypoglycemia_prob_24w=0.015, gi_prob_24w=0.030,
        # SGLT2i meta-analyses: Monami 2017 (PMID:28570924) & Wanner 2024 (PMID:38771475)
        dka_prob_24w=0.0030,
        lactic_acid_base=0.0,
        hdt_immune_boost=0.004, tb_rif_f_mult=1.00, tb_inh_f_mult=1.00, tb_emb_antag=1.00,
        pmid_source="24491572; 24622369; 27493136; 38771475; 28570924",
    ),
    "DAPA": DMDrugSpec(
        name="Dapagliflozin 10 mg QD",
        rif_auc_ratio=0.78,       # -22% AUC via UGT1A9 (PMID:23061428)
        rif_pd_attenuation=0.92,
        base_hba1c_drop=0.98, egfr_sens=0.70,
        hypoglycemia_prob_24w=0.015, gi_prob_24w=0.030,
        dka_prob_24w=0.0032,      # Calibrated ~0.3% / 6 mo under acute infection stress
        lactic_acid_base=0.0,
        hdt_immune_boost=0.004, tb_rif_f_mult=1.00, tb_inh_f_mult=1.00, tb_emb_antag=1.00,
        pmid_source="23061428; 20566676; 28570924",
    ),
    "SITA": DMDrugSpec(
        name="Sitagliptin 100 mg QD",
        rif_auc_ratio=1.00,       # Neutral DDI assumed in baseline analysis (PMID:20690781; 0.85 sensitivity)
        rif_pd_attenuation=1.00,
        base_hba1c_drop=0.78, egfr_sens=0.10,
        hypoglycemia_prob_24w=0.012, gi_prob_24w=0.040, dka_prob_24w=0.0006, lactic_acid_base=0.0,
        hdt_immune_boost=0.006, tb_rif_f_mult=1.00, tb_inh_f_mult=1.00, tb_emb_antag=1.05,
        pmid_source="20690781; 17130196; 24622369; 38032920",
    ),
    "GLIM": DMDrugSpec(
        name="Glimepiride 2–4 mg QD",
        rif_auc_ratio=0.66,       # -34% AUC via CYP2C9 (PMID:11136298)
        rif_pd_attenuation=0.76,
        base_hba1c_drop=1.22, egfr_sens=0.0,
        hypoglycemia_prob_24w=0.095, gi_prob_24w=0.030, dka_prob_24w=0.0005, lactic_acid_base=0.0,
        hdt_immune_boost=0.003, tb_rif_f_mult=1.00, tb_inh_f_mult=1.00, tb_emb_antag=1.00,
        pmid_source="11136298; 8842603; 24030920; 18931095; 24948511; 36129996; 31536101",
    ),
    # Arm 9: Dual oral therapy (Metformin + Empagliflozin) for moderate-to-severe DM
    "MET+EMPA": DMDrugSpec(
        name="Metformin + Empagliflozin",
        rif_auc_ratio=1.18,
        rif_pd_attenuation=0.99,
        base_hba1c_drop=1.92,     # Sourced from EMPA add-on to MET (PMID:24722494) & initial combo (PMID:27493136)
        egfr_sens=0.38,
        hypoglycemia_prob_24w=0.020, gi_prob_24w=0.145,
        dka_prob_24w=0.0032, lactic_acid_base=0.00006,
        hdt_immune_boost=0.017,
        tb_rif_f_mult=0.76,       # Retains MET -24% RIF F (offset by +150 mg RIF in Arm 9)
        tb_inh_f_mult=0.844,      # Retains MET -15.6% INH F
        tb_emb_antag=0.78,
        pmid_source="42560062; 24722494; 27493136; 24491572; 38771475; 28570924; 29540054; 34849651",
    ),
}

# 9 Study Arms (8 original + new Arm 9 dual oral therapy with boosted RIF 750 mg)
ARM_ORDER: List[str] = [
    "HRZE+INS",
    "HRZE+MET",
    "HRZE-R750+MET",
    "HRZE-R25+MET",
    "HRZE-R750+MET+EMPA",
    "HRZE+EMPA",
    "HRZE+DAPA",
    "HRZE+SITA",
    "HRZE+GLIM",
]

ARM_SPECS: Dict[str, Dict] = {
    "HRZE+INS":           {"rif_mode": "std",  "dm": "INS",      "label": "Std HRZE + Basal Insulin"},
    "HRZE+MET":           {"rif_mode": "std",  "dm": "MET",      "label": "Std HRZE + Metformin"},
    "HRZE-R750+MET":      {"rif_mode": "r750", "dm": "MET",      "label": "HRZE (RIF 750 mg) + Metformin"},
    "HRZE-R25+MET":       {"rif_mode": "r25",  "dm": "MET",      "label": "HRZE (RIF 25 mg/kg) + Metformin"},
    "HRZE-R750+MET+EMPA": {"rif_mode": "r750", "dm": "MET+EMPA", "label": "HRZE (RIF 750 mg) + MET + EMPA"},
    "HRZE+EMPA":          {"rif_mode": "std",  "dm": "EMPA",     "label": "Std HRZE + Empagliflozin"},
    "HRZE+DAPA":          {"rif_mode": "std",  "dm": "DAPA",     "label": "Std HRZE + Dapagliflozin"},
    "HRZE+SITA":          {"rif_mode": "std",  "dm": "SITA",     "label": "Std HRZE + Sitagliptin"},
    "HRZE+GLIM":          {"rif_mode": "std",  "dm": "GLIM",     "label": "Std HRZE + Glimepiride"},
}

ARM_SHORT: Dict[str, str] = {
    "HRZE+INS": "INS",
    "HRZE+MET": "MET",
    "HRZE-R750+MET": "R750+MET",
    "HRZE-R25+MET": "R25+MET",
    "HRZE-R750+MET+EMPA": "R750+MET+EMPA",
    "HRZE+EMPA": "EMPA",
    "HRZE+DAPA": "DAPA",
    "HRZE+SITA": "SITA",
    "HRZE+GLIM": "GLIM",
}

# Soft pastel palette (user-requested set + harmonious 9th pastel + dark edge colours for readability/grayscale)
ARM_COLORS: Dict[str, str] = {
    "HRZE+INS":           "#D9D9D9",  # pastel grey
    "HRZE+MET":           "#FDDAAA",  # pastel apricot
    "HRZE-R750+MET":      "#B2DF8A",  # pastel green
    "HRZE-R25+MET":       "#FBB4AE",  # pastel rose
    "HRZE-R750+MET+EMPA": "#B3E2CD",  # pastel mint
    "HRZE+EMPA":          "#A6CEE3",  # pastel blue
    "HRZE+DAPA":          "#CBC0E8",  # pastel lavender
    "HRZE+SITA":          "#FFFFB3",  # pastel yellow
    "HRZE+GLIM":          "#E5C494",  # pastel sand
}

# Darker matching stroke/line colours for print/grayscale contrast
ARM_EDGES: Dict[str, str] = {
    "HRZE+INS":           "#4D4D4D",
    "HRZE+MET":           "#A6611A",
    "HRZE-R750+MET":      "#336622",
    "HRZE-R25+MET":       "#A52A2A",
    "HRZE-R750+MET+EMPA": "#1B6B56",
    "HRZE+EMPA":          "#2166AC",
    "HRZE+DAPA":          "#5E3C99",
    "HRZE+SITA":          "#8C7A00",
    "HRZE+GLIM":          "#7F4F24",
}

# Distinct markers & line styles for colour-blind & grayscale accessibility
ARM_MARKERS: Dict[str, str] = {
    "HRZE+INS": "o", "HRZE+MET": "s", "HRZE-R750+MET": "^", "HRZE-R25+MET": "D",
    "HRZE-R750+MET+EMPA": "P", "HRZE+EMPA": "v", "HRZE+DAPA": "X", "HRZE+SITA": "p", "HRZE+GLIM": "*",
}

ARM_LINESTYLES: Dict[str, str] = {
    "HRZE+INS": "-", "HRZE+MET": "--", "HRZE-R750+MET": "-", "HRZE-R25+MET": "-.",
    "HRZE-R750+MET+EMPA": (0, (3, 1, 1, 1)), "HRZE+EMPA": ":", "HRZE+DAPA": (0, (5, 2)),
    "HRZE+SITA": (0, (2, 2)), "HRZE+GLIM": (0, (4, 1, 1, 1, 1, 1)),
}

# ---------------------------------------------------------------------------
# HDT DERIVATION & METFORMIN DOSE COMPOSITION METADATA (v2.2.0)
# ---------------------------------------------------------------------------
HDT_DERIVATION: Dict[str, Dict] = {
    "zero_hdt_scenario": {
        "met_hdt_mult": 0.0,
        "hdt_immune_boost_log10_d": 0.0,
        "primary_evidence": "METRIF Phase 2B RCT (Padmapriydarsini et al. 2022, PMID:34849651, N=322)",
        "effect_sizes": "8-wk MGIT conversion 72.22% (104/144) vs 85.81% (127/148), P=0.0043; aHR 0.80 (95% CI 0.624-1.019, P=0.082); median 42 vs 41 days (P=0.058)",
        "corroborating_evidence": "Lee et al. 2018 (PMID:29540054, N=105 DM): overall 2-mo conversion 67.7% vs 62.8% (P=0.60, aOR 1.24 [0.36-1.82]); 1-yr recurrence OR 1.92 (0.42-8.76, P=0.39)",
        "rationale": "Evidence-conservative scenario added after v2.0.0 results; reflects randomized trial evidence showing zero early bactericidal acceleration.",
    },
    "baseline_hdt_scenario": {
        "met_hdt_mult": 1.0,
        "hdt_immune_boost_log10_d": 0.015,
        "met_empa_hdt_log10_d": 0.017,
        "primary_evidence": "Lee et al. 2018 (PMID:29540054, cavitary TB-DM subgroup n=39) & METRIF RCT (PMID:34849651, secondary CXR/cytokine endpoints)",
        "effect_sizes": "Lee 2018 cavitary 2-mo conversion aOR 10.80 (95% CI 1.22-95.63, P=0.03), 1-yr cavitary recurrence OR 0.73 (0.13-4.10, P=0.72); METRIF 8-wk persistent cavity RR 0.42 (0.18-0.96, P=0.041), lower CRP (P=0.0094), a2M (P=0.0032), Hp (P=0.0236)",
        "derivation": "Mean DM host kill = 0.058 * 0.48 * 0.88 = 0.0245 log10/d; +0.015 log10/d increases slow-state clearance by 0.015*0.35 = 0.00525 log10/d (~0.88 log10 cumulative over 168d), adding +8.7 pp cure on fixed RIF AUC (80.5% vs 71.8%) so baseline MET+600mg RIF (~27.5 mg·h/L) nearly offsets the -24% RIF PK loss vs INS (80.5% vs 81.15%).",
        "rationale": "Hypothesis-generating host-directed scenario motivated solely by observational cavitary sputum clearance and secondary radiographic/inflammatory cavity resolution.",
    },
}

METFORMIN_PRIMARY_MIXED_DEFINITION: Dict[str, object] = {
    "regime_name": "Primary Mixed (500-1000 mg BID)",
    "ckd_egfr_lt60_pct": 1.75,      # 35 / 2000 patients in Primary Cohort (SEED=20261229)
    "non_ckd_egfr_ge60_pct": 98.25, # 1965 / 2000 patients in Primary Cohort
    "ckd_stratum_rule": "Stage 3a CKD (eGFR < 60): capped at 500 mg BID equivalent (met_dose_frac=0.75 vs unadjusted, glycemic mult 0.88, GI mult 0.78)",
    "non_ckd_rule": "Non-CKD (eGFR >= 60): PK DDI anchored strictly to 500 mg BID TB PK trial (met_dose_frac=1.0, -24.0% RIF F, PMID:42560062); glycemic efficacy (-1.35% MONO, -1.92% MET+EMPA) reflects pooled 500-1000 mg BID RCT distributions (PMID:22275444, PMID:24722494, PMID:27493136)",
    "why_mixed": "No HIV-negative TB PK study exists for 1,000 mg BID metformin; baseline uses verified 500 mg BID TB-PK DDI while spanning pooled trial glycemic drops, bracketed by explicit fixed 500 mg BID and escalated 1,000 mg BID (CKD capped at 500 mg BID) full-suite sensitivity runs.",
}

CAVITARY_STRATUM_STATUS = "NON_INTERPRETABLE_FOR_RANKING"

# ---------------------------------------------------------------------------
# SEPARATION OF CALIBRATION TARGETS, INTERNAL CHECKS, AND HELD-OUT VALIDATION
# ---------------------------------------------------------------------------
CALIBRATION_TARGETS: Dict[str, Dict] = {
    "RIF_AUC_no_MET":        {"value": 35.9,  "cv_obs": 49.8, "unit": "mg·h/L", "source": "PMID:42560062"},
    "RIF_AUC_with_MET":      {"value": 27.1,  "cv_obs": 60.4, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_AUC_no_MET":        {"value": 18.2,  "cv_obs": None, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_AUC_with_MET":      {"value": 15.6,  "cv_obs": None, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_Fast_AUC_no_MET":   {"value": 11.0,  "cv_obs": 28.7, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_Fast_AUC_with_MET": {"value": 9.43,  "cv_obs": 30.1, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_Slow_AUC_no_MET":   {"value": 30.1,  "cv_obs": 28.6, "unit": "mg·h/L", "source": "PMID:42560062"},
    "INH_Slow_AUC_with_MET": {"value": 25.8,  "cv_obs": 29.5, "unit": "mg·h/L", "source": "PMID:42560062"},
    "PZA_AUC_no_MET":        {"value": 419.0, "cv_obs": 31.7, "unit": "mg·h/L", "source": "PMID:42560062"},
    "PZA_AUC_with_MET":      {"value": 370.0, "cv_obs": 36.4, "unit": "mg·h/L", "source": "PMID:42560062"},
    "NonDM_8wk_MGIT_Conv":   {"value": 63.4,  "cv_obs": None, "unit": "%",      "source": "PMID:33951360"},
}

# Parameter-anchored checks split strictly by clinical outcome definition (v2.2.0)
CALIBRATION_CHECKS: Dict[str, Dict] = {
    "euDKA_SGLT2i_rate": {
        "obs": 0.30, "ci_lo": 0.10, "ci_hi": 0.60, "used_in_calibration": True,
        "definition": "Acute-stress T2D 6-mo SGLT2i ketoacidosis input (vs Wanner 2024 T2D background 0.10/100 py [0.05-0.17]; Monami 2017 class MH-OR 1.14 [0.45-2.88])",
        "metric": "SGLT2i euglycemic DKA 6-month incidence (%)",
        "source": "Monami et al. 2017 (PMID:28570924); Wanner et al. 2024 (PMID:38771475)",
    },
    "INS_hypoglycemia_rate": {
        "obs": 15.5, "ci_lo": 3.86, "ci_hi": 28.4, "used_in_calibration": True,
        "definition": "Calibrated 24w mid-input between Level 2 (<=54 mg/dL: Saboo 2025 3.86%) and confirmed <3.1 mmol/L or severe (Pan 2016 28.4%); see definition-split rows below",
        "metric": "Basal insulin 24-week hypoglycemia calibration anchor (%)",
        "source": "Pan et al. 2016 (PMID:27098525); Saboo et al. 2025 (PMID:39927997); Ritzel et al. 2015 (PMID:25929311); Riddle et al. 2003 (PMID:14578243)",
    },
    "INS_hypo_lt31mmol": {
        "obs": 28.4, "ci_lo": 23.1, "ci_hi": 33.7, "used_in_calibration": True,
        "definition": "Confirmed plasma glucose <3.1 mmol/L or severe over 26 weeks (IGlar OD + MET, n=278, Pan 2016 Table 2)",
        "metric": "Basal insulin confirmed hypoglycemia (<3.1 mmol/L, 26w %)",
        "source": "Pan et al. 2016 (PMID:27098525)",
    },
    "INS_hypo_le54mgdl": {
        "obs": 3.86, "ci_lo": 1.87, "ci_hi": 6.98, "used_in_calibration": True,
        "definition": "Level 2 hypoglycemia blood glucose <=54 mg/dL (<=3.0 mmol/L) over 24 weeks (ABEX Phase 4 Indian IGlar, n=259, 10/259)",
        "metric": "Basal insulin Level 2 hypoglycemia (<=54 mg/dL, 24w %)",
        "source": "Saboo et al. 2025 (PMID:39927997)",
    },
    "INS_hypo_severe": {
        "obs": 2.6, "ci_lo": 0.7, "ci_hi": 2.6, "used_in_calibration": True,
        "definition": "Severe hypoglycemia requiring assistance over 6 months: 0.7% (Pan 2016 n=278), 2.6% (Ritzel 2015 Gla-100 n=1,249); GRADE 5y 1.3% (PMID:36129996)",
        "metric": "Basal insulin severe hypoglycemia (6m-5y %)",
        "source": "Ritzel et al. 2015 (PMID:25929311); Pan et al. 2016 (PMID:27098525); GRADE 2022 (PMID:36129996)",
    },
    "GLIM_hypoglycemia_rate": {
        "obs": 10.1, "ci_lo": 7.3, "ci_hi": 13.8, "used_in_calibration": True,
        "definition": "Pooled sulfonylurea glucose <=3.1 mmol/L in RCTs (Schopman 2014 meta-analysis, 10.1% [7.3-13.8%]); direct GLIM 4 mg + MET 26w <3.1 mmol/L = 17% (LEAD-2)",
        "metric": "Glimepiride hypoglycemia calibration anchor (<=3.1 mmol/L, %)",
        "source": "Schopman et al. 2014 (PMID:24030920); Nauck et al. 2009 LEAD-2 (PMID:18931095)",
    },
    "GLIM_hypo_104w_le39mmol": {
        "obs": 24.0, "ci_lo": 21.1, "ci_hi": 27.1, "used_in_calibration": False,
        "definition": "Confirmed AE (<=3.9 mmol/L or requiring assistance) over 104 weeks (glimepiride 1-4 mg + MET, 189/780, EMPA-REG H2H-SU)",
        "metric": "Glimepiride confirmed hypoglycemia (<=3.9 mmol/L, 104w %)",
        "source": "Ridderstrale et al. 2014 (PMID:24948511)",
    },
    "GLIM_hypo_severe_6y": {
        "obs": 2.2, "ci_lo": 0.8, "ci_hi": 2.2, "used_in_calibration": False,
        "definition": "Severe hypoglycemia: SU meta-analysis 0.8% (Schopman 2014); 5-yr GRADE adjudicated severe GLIM 2.2% (PMID:36129996)",
        "metric": "Glimepiride severe hypoglycemia (0.8%-2.2% across durations)",
        "source": "Schopman et al. 2014 (PMID:24030920); GRADE 2022 (PMID:36129996)",
    },
    "DM_vs_nonDM_RIF_AUC_ratio": {
        "obs": 0.99, "ci_lo": 0.85, "ci_hi": 1.15, "used_in_calibration": True,
        "definition": "Rifampicin AUC0-24 comparison DM vs non-DM (Metwally 2022 SMD -0.02 [95% CI -0.34 to 0.30], p=0.90; approximate ratio bounds [0.85-1.15])",
        "metric": "RIF AUC Ratio (DM vs non-DM; structural weight-clearance scaling)",
        "source": "Metwally et al. 2022 (PMID:35144181)",
    },
}

# Strictly held-out clinical endpoints NOT used to fit any model parameter;
# grouped cleanly by distinct model output so no simulated output is double-counted.
EXTERNAL_VALIDATION_TARGETS: Dict[str, Dict] = {
    "Relapse_OR_Huangfu": {
        "model_output_id": "M1_Relapse_OR",
        "obs": 1.64, "ci_lo": 1.29, "ci_hi": 2.08, "domain": "Relapse", "stat": "OR",
        "comparator_type": "Pooled random-effects meta-analysis",
        "metric": "TB relapse Odds Ratio (DM vs non-DM; random-effects meta-analysis)",
        "source": "Huangfu et al. 2019 (PMID:31439109)",
    },
    "Relapse_HR_PerezNavarro": {
        "model_output_id": "M2_Relapse_HR",
        "obs": 1.86, "ci_lo": 1.09, "ci_hi": 3.10, "domain": "Relapse", "stat": "HR",
        "comparator_type": "Single prospective cohort (Cox aHR)",
        "metric": "TB relapse Cox Hazard Ratio (DM vs non-DM; post-Tx d168-364)",
        "source": "Perez-Navarro et al. 2017 (PMID:28237037)",
    },
    "Relapse_RR_Baker": {
        "model_output_id": "M3_Relapse_RR",
        "obs": 3.89, "ci_lo": 2.43, "ci_hi": 6.23, "domain": "Relapse", "stat": "RR",
        "comparator_type": "Pooled random-effects meta-analysis (5 studies)",
        "metric": "TB relapse Risk Ratio (DM vs non-DM meta-analysis)",
        "source": "Baker et al. 2011 (PMID:21722362)",
    },
    "DM_2mo_Conv_Alkabab": {
        "model_output_id": "M4_DM_2mo_Conv_Pct",
        "obs": 50.0, "ci_lo": 33.2, "ci_hi": 66.8, "domain": "2mo_Conv", "stat": "Pct",
        "comparator_type": "Single registry cohort (15/30 pre-TDM; Wilson 95% CI)",
        "metric": "TB-DM 2-month sputum culture conversion before TDM intervention (%)",
        "source": "Alkabab et al. 2017 (PMID:28166721)",
    },
    "DM_2mo_Pos_RR_PerezNavarro": {
        "model_output_id": "M5_2mo_Pos_RR",
        "obs": 2.01, "ci_lo": 1.30, "ci_hi": 3.10, "domain": "2mo_Pos", "stat": "RR",
        "comparator_type": "Single prospective cohort (RR)",
        "metric": "2-month persistent sputum positivity Risk Ratio (DM vs non-DM)",
        "source": "Perez-Navarro et al. 2017 (PMID:28237037)",
    },
    "TB_Failure_aOR_DelgadoSanchez": {
        "model_output_id": "M6_Failure_OR",
        "obs": 1.34, "ci_lo": 1.11, "ci_hi": 1.61, "domain": "Failure", "stat": "OR",
        "comparator_type": "National TB registry (adjusted OR; N=118,701)",
        "metric": "TB treatment failure Odds Ratio (DM vs non-DM registry; grouped w/ M6)",
        "source": "Delgado-Sanchez et al. 2015 (PMID:26075393)",
    },
    "TB_Failure_OR_Gautam": {
        "model_output_id": "M6_Failure_OR",
        "obs": 1.65, "ci_lo": 1.12, "ci_hi": 2.44, "domain": "Failure", "stat": "OR",
        "comparator_type": "Pooled fixed-effect South Asia meta-analysis (5 studies; abstract 1.7 [1.1-2.4])",
        "metric": "TB treatment failure Odds Ratio (DM vs non-DM South Asia meta; grouped w/ M6)",
        "source": "Gautam et al. 2021 (PMID:33483542)",
    },
    "TB_Failure_aHR_PerezNavarro": {
        "model_output_id": "M7_Failure_HR",
        "obs": 2.04, "ci_lo": 1.07, "ci_hi": 3.80, "domain": "Failure", "stat": "HR",
        "comparator_type": "Single prospective cohort (Cox aHR)",
        "metric": "TB treatment failure Cox Hazard Ratio (DM vs non-DM)",
        "source": "Perez-Navarro et al. 2017 (PMID:28237037)",
    },
    "TB_Fail_Death_RR_Baker": {
        "model_output_id": "M8_Fail_TBDeath_RR",
        "obs": 1.69, "ci_lo": 1.36, "ci_hi": 2.12, "domain": "FailDeath", "stat": "RR",
        "comparator_type": "Pooled random-effects meta-analysis (12 studies)",
        "metric": "Combined TB failure or TB-attributable death Risk Ratio (DM vs non-DM)",
        "source": "Baker et al. 2011 (PMID:21722362)",
    },
}

ABSOLUTE_PLAUSIBILITY_COMPARATORS: List[Dict] = [
    {
        "Cohort": "Non-DM (HRZE standard)", "Outcome": "8-week stable MGIT conversion (%)",
        "Role": "Calibration Target (matched by NONDM_KILL_SCALE=0.835)",
        "Obs_Value": "63.4%", "Source": "Study 31 control (Dorman et al. 2021, PMID:33951360, N=768)",
    },
    {
        "Cohort": "Non-DM (HRZE standard)", "Outcome": "12-month relapse-free cure (%)",
        "Role": "Held-out Absolute Comparator",
        "Obs_Value": "85.4% (m-eligible) / 90.4% (assessable); 82.8% (OFLOTUB 24m); 96.8-98.5% (PredictTB 6m)",
        "Source": "PMID:33951360; PMID:25337748; PMID:41499522",
    },
    {
        "Cohort": "Non-DM (HRZE standard)", "Outcome": "12-month TB relapse (%)",
        "Role": "Held-out Absolute Comparator",
        "Obs_Value": "5.6% (67/1,189 IPD meta); 5.1% (Study 22 RMP control); 7.1% (OFLOTUB)",
        "Source": "Romanowski et al. 2019 (PMID:30420407); Hamilton et al. 2008 (PMID:18713505); Merle et al. 2014 (PMID:25337748)",
    },
    {
        "Cohort": "DM (HRZE, no MET / MET)", "Outcome": "2-month sputum culture conversion (%)",
        "Role": "Held-out Absolute Comparator",
        "Obs_Value": "50.0% (15/30 pre-TDM VA cohort); 62.8% no-MET / 67.7% MET (Lee 2018)",
        "Source": "Alkabab et al. 2017 (PMID:28166721); Lee et al. 2018 (PMID:29540054)",
    },
    {
        "Cohort": "Cavitary vs Non-Cavitary HRZE (Non-DM ref)", "Outcome": "Relapse / unfavorable rate (%)",
        "Role": "External Stratum Plausibility Benchmark",
        "Obs_Value": "Never-cavitary relapse 2.5%, baseline resolved cavity 7.6%, persistent EOT cavity 17.3% (Hamilton 2008); baseline cavity + 2m smear+ relapse 10% (Romanowski 2019); PredictTB extensive cavitary 3.2% vs less-extensive 1.5%; Study 28 8w conv 54.9% (76% cavitary)",
        "Source": "PMID:18713505; PMID:30420407; PMID:41499522; PMID:19406981",
    },
]

