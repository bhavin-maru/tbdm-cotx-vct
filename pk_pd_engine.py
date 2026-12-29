"""
Vectorized Dual-Disease PK/PD, Bidirectional DDI, Glycemic, and Safety Engine
for TB-DM-COTX (v2.2.0).

Key v2.2.0 features:
- Bacterial kill kinetics calibrated strictly on non-diabetic cohort ('nondm') to
  match Study 31 control 8-week stable MGIT conversion (63.4%, PMID:33951360);
  conv_2mo implements Study 31 two-consecutive-negative MGIT criteria up to Day 70.
- 14-day exponentially weighted RIF AUC (ema_rif_auc) drives DILI hazard, with an
  optional dili_decoupled_adh sensitivity mode driven by nominal target exposure.
- Conservative Stage 3a CKD (eGFR 45-60) metformin dose cap (max 500 mg BID) and
  modeled renal accumulation for glimepiride.
- Exports time-to-event columns (relapse_time, fail_time) for Cox PH HR matching,
  and supports calibration-consistent LHS, break-even HDT sweep (met_hdt_mult),
  evidence-conservative zero-HDT scenarios, SITA DDI sensitivity, and full
  metformin dose-dependence protocols (500 vs 1,000 mg BID).
"""

from dataclasses import dataclass
from typing import Dict, Optional
import numpy as np
import pandas as pd

from params import (
    TB_DRUGS, DM_DRUGS, ARM_SPECS, DDNB_WEIGHTS,
    INTENSIVE_DAYS, TREATMENT_DAYS, TOTAL_DAYS, SEED, NONDM_KILL_SCALE,
)
from cohort import TBDMCohort


@dataclass
class TBDMSimOutput:
    arm: str
    adherence_scenario: str
    df: pd.DataFrame
    curves: Dict[str, list]
    pk_summary: Dict[str, float]


def _build_adh(rng: np.random.Generator, n: int, scenario: str) -> np.ndarray:
    if scenario == "perfect_100":
        return np.ones((n, TREATMENT_DAYS), dtype=np.float64)
    if scenario == "trial_95":
        return (rng.random((n, TREATMENT_DAYS)) >= 0.05).astype(np.float64)
    if scenario == "realworld_85":
        return (rng.random((n, TREATMENT_DAYS)) >= 0.15).astype(np.float64)
    raise ValueError(f"Unknown scenario: {scenario}")


def compute_ddnb(df: pd.DataFrame, weights: Optional[Dict[str, float]] = None) -> np.ndarray:
    """Compute Dual-Disease Net Benefit (DDNB) score from explicit weights."""
    w = weights if weights is not None else DDNB_WEIGHTS
    hba1c_wk24 = df["hba1c_wk24"].to_numpy()
    hba1c_lt7 = df["hba1c_lt7"].to_numpy().astype(float)
    glyc_frac = np.where(hba1c_lt7 > 0.5, 1.0, np.clip(1.0 - (hba1c_wk24 - 7.0) / 3.0, 0.0, 0.90))
    return (
        w["tb_cure_12m"] * df["tb_cure_12m"].to_numpy().astype(float)
        + w["hba1c_lt7"] * glyc_frac
        + w["dili_event"] * df["dili_event"].to_numpy().astype(float)
        + w["hypo_event"] * df["hypo_event"].to_numpy().astype(float)
        + w["dka_event"] * df["dka_event"].to_numpy().astype(float)
        + w["lactic_event"] * df["lactic_event"].to_numpy().astype(float)
        + w["gi_event"] * df["gi_event"].to_numpy().astype(float)
    )


def simulate_arm(
    cohort: TBDMCohort,
    arm: str,
    adherence_scenario: str = "trial_95",
    seed_offset: int = 0,
    store_curves: bool = True,
    param_overrides: Optional[Dict[str, float]] = None,
    nondm_control: bool = False,
) -> TBDMSimOutput:
    ov = param_overrides or {}
    rng = np.random.default_rng(SEED + seed_offset)
    n = len(cohort.df)

    spec_arm = ARM_SPECS[arm]
    rif_mode = spec_arm["rif_mode"]
    dm_code = spec_arm["dm"]
    dm_spec = DM_DRUGS[dm_code]
    has_met = ("MET" in dm_code) and (not nondm_control)

    def _ov_val(key: str, default: float = 1.0):
        v = ov.get(key, default)
        if isinstance(v, (np.ndarray, list, tuple)):
            return np.asarray(v, dtype=np.float64)
        return float(v)

    # Sensitivity & global uncertainty overrides (13+ parameters for LHS / parametric UI)
    met_hdt_mult = _ov_val("met_hdt_mult", 1.0)
    met_rif_pen_mult = _ov_val("met_rif_pen_mult", 1.0)
    met_rif_f_override = ov.get("met_rif_f_override", None)  # e.g., -7.83%, -24.0%, -36.3% (PMID:42560062)
    empa_ss_ddi_mult = _ov_val("empa_ss_ddi_mult", 1.0)
    rif_autoind_mult = _ov_val("rif_autoind_mult", 1.0)
    hba1c_imm_pen_mult = _ov_val("hba1c_imm_pen_mult", 1.0)
    ckd_renal_adj = bool(ov.get("ckd_renal_adj", True))
    bac_kill_mult = _ov_val("bac_kill_mult", NONDM_KILL_SCALE)
    dili_decoupled_adh = bool(ov.get("dili_decoupled_adh", False))
    met_dose_bid = ov.get("met_dose_bid", None)
    rif_mic_mult = _ov_val("rif_mic_mult", 1.0)
    rif_cl_mult = _ov_val("rif_cl_mult", 1.0)
    inh_cl_mult = _ov_val("inh_cl_mult", 1.0)
    pza_cl_mult = _ov_val("pza_cl_mult", 1.0)
    base_dili_mult = _ov_val("base_dili_mult", 1.0)
    hba1c_drop_mult = _ov_val("hba1c_drop_mult", 1.0)
    hypo_risk_mult = _ov_val("hypo_risk_mult", 1.0)
    dka_risk_mult = _ov_val("dka_risk_mult", 1.0)
    cav_kill_mult = _ov_val("cav_kill_mult", 1.0)
    dm_rif_pd_att_override = ov.get("dm_rif_pd_att_override", None)

    adh_mat = _build_adh(rng, n, adherence_scenario)

    wt = cohort.df["weight_kg"].to_numpy()
    egfr = cohort.df["egfr"].to_numpy()
    hba1c_base = cohort.df["hba1c_base"].to_numpy()
    bmi = cohort.df["bmi"].to_numpy()
    age = cohort.df["age"].to_numpy()
    cavitary = cohort.df["cavitary"].to_numpy()
    base_alt = cohort.df["base_alt_uln"].to_numpy()
    slow_nat2 = cohort.df["slow_acetylator"].to_numpy()
    is_ckd = egfr < 60.0

    # Weight-banded TB doses (mg/day)
    if rif_mode == "std":
        rif_dose = np.where(wt < 50, 450.0, 600.0)
    elif rif_mode == "r750":
        rif_dose = np.where(wt < 50, 600.0, 750.0)
    elif rif_mode == "r25":
        rif_dose = np.clip(np.round((25.0 * wt) / 150.0) * 150.0, 1050.0, 2100.0)
    else:
        raise ValueError(rif_mode)

    inh_dose = np.full(n, 300.0)
    pza_dose = np.where(wt < 55, 1200.0, 1500.0)
    emb_dose = np.where(wt < 55, 800.0, 1100.0)

    # Conservative metformin dose cap in Stage 3a CKD (eGFR 45-60: max 1,000 mg/d = 500 mg BID)
    if not has_met:
        met_dose_frac = np.zeros(n)
        met_a1c_dose_mult = np.ones(n)
        met_gi_dose_mult = np.ones(n)
        met_la_dose_mult = np.ones(n)
    elif met_dose_bid == 500:
        # Fixed 500 mg BID matches PK trial dosing in PMID:42560062; HbA1c drop -1.20% (PMID:27493136)
        met_dose_frac = np.ones(n)
        ratio_500 = (1.85 / 1.92) if dm_code == "MET+EMPA" else (1.20 / 1.35)
        met_a1c_dose_mult = np.full(n, ratio_500)
        met_gi_dose_mult = np.full(n, 0.85)
        met_la_dose_mult = np.full(n, 0.65)
    elif met_dose_bid == 1000:
        # Escalated 1,000 mg BID in non-CKD (-1.80% HbA1c drop, PMID:27493136); CKD conservative cap reverts to 500 mg BID
        met_dose_frac = np.where(is_ckd & ckd_renal_adj, 1.0, 1.15)
        r_hi = (2.08 / 1.92) if dm_code == "MET+EMPA" else (1.80 / 1.35)
        r_cap = (1.85 / 1.92) if dm_code == "MET+EMPA" else (1.20 / 1.35)
        met_a1c_dose_mult = np.where(is_ckd & ckd_renal_adj, r_cap, r_hi)
        met_gi_dose_mult = np.where(is_ckd & ckd_renal_adj, 0.85, 1.25)
        met_la_dose_mult = np.where(is_ckd & ckd_renal_adj, 0.65, 1.45)
    else:
        met_dose_frac = np.where(is_ckd & ckd_renal_adj, 0.75, 1.0)
        met_a1c_dose_mult = np.ones(n)
        met_gi_dose_mult = np.ones(n)
        met_la_dose_mult = np.ones(n)

    # Bidirectional DDI bioavailability multipliers on TB drugs
    if has_met:
        if met_rif_f_override is not None:
            base_rif_pen = 1.0 - float(met_rif_f_override)
        else:
            base_rif_pen = (1.0 - dm_spec.tb_rif_f_mult) * met_rif_pen_mult
        rif_f_ddi = np.clip(1.0 - base_rif_pen * met_dose_frac, 0.40, 1.0)
        inh_f_ddi = np.clip(1.0 - (1.0 - dm_spec.tb_inh_f_mult) * met_rif_pen_mult * met_dose_frac, 0.60, 1.0)
    else:
        rif_f_ddi = np.ones(n)
        inh_f_ddi = np.ones(n)

    # PK & PD states
    c_cas = {k: np.zeros(n) for k in TB_DRUGS}
    c_rim = {k: np.zeros(n) for k in TB_DRUGS}
    ema_rif_auc = np.zeros(n)      # 14-day exponentially weighted realized RIF exposure
    ema_rif_auc_nom = np.zeros(n)  # 14-day nominal RIF exposure (decoupled from adherence)
    b_fast = cohort.b0_fast.copy()
    b_slow = cohort.b0_slow.copy()
    hba1c = hba1c_base.copy()

    # Study 31 biweekly sputum MGIT culture schedule up to EOT (Weeks 2, 4, 6, 8, 10, 12, 16, 20, 24)
    s31_visit_days = {14, 28, 42, 56, 70, 84, 112, 140, TREATMENT_DAYS - 1}
    neg_streak_start = np.full(n, np.nan)
    tcc_stable_day = np.full(n, np.nan)
    ever_conv = np.zeros(n, dtype=bool)
    conv_2mo = np.zeros(n, dtype=bool)
    tcc_day = np.full(n, np.nan)
    relapsed = np.zeros(n, dtype=bool)
    relapse_day = np.full(n, np.nan)
    discont_day = np.full(n, np.nan)

    # Glycemic response setup
    if nondm_control:
        target_hba1c_24w = hba1c_base.copy()
    else:
        rif_pd_att = float(dm_rif_pd_att_override) if dm_rif_pd_att_override is not None else dm_spec.rif_pd_attenuation
        if "EMPA" in dm_code and dm_rif_pd_att_override is None:
            rif_pd_att = np.clip(rif_pd_att * (0.78 + 0.22 * empa_ss_ddi_mult), 0.72, 1.08)
        hba1c_scale = np.clip(0.55 + 0.30 * (hba1c_base - 7.0), 0.45, 1.85)
        egfr_eff = 1.0 - dm_spec.egfr_sens * np.clip((75.0 - egfr) / 45.0, 0.0, 0.65)
        # Mild conservative MET dose-cap attenuation in CKD Stage 3a
        met_ckd_a1c = np.where(is_ckd & ckd_renal_adj & (dm_code == "MET") & (met_dose_bid is None), 0.88, 1.0)
        dm_resp_iiv = np.exp(rng.normal(0.0, 0.20, n))
        target_drop_24w = (
            dm_spec.base_hba1c_drop * hba1c_scale * rif_pd_att * egfr_eff * met_ckd_a1c
            * met_a1c_dose_mult * hba1c_drop_mult * dm_resp_iiv + 0.32
        )
        if dm_code == "INS":
            target_drop_24w = np.clip(
                ((hba1c_base - 6.55) * np.random.default_rng(SEED + seed_offset + 7).uniform(0.75, 0.98, n) + 0.15) * hba1c_drop_mult,
                0.3, 5.0,
            )
        target_hba1c_24w = np.clip(hba1c_base - target_drop_24w, 5.4, 11.2)

    # Safety trackers
    dili_event = np.zeros(n, dtype=bool)
    dili_discont = np.zeros(n, dtype=bool)
    hypo_event = np.zeros(n, dtype=bool)
    gi_event = np.zeros(n, dtype=bool)
    dka_event = np.zeros(n, dtype=bool)
    lactic_event = np.zeros(n, dtype=bool)
    tx_discontinued = np.zeros(n, dtype=bool)

    wk5_rif_auc = np.zeros(n)
    wk5_inh_auc = np.zeros(n)
    wk5_pza_auc = np.zeros(n)
    wk5_emb_auc = np.zeros(n)
    wk5_rif_auc_dopt = np.zeros(n)
    wk5_inh_auc_dopt = np.zeros(n)
    wk5_pza_auc_dopt = np.zeros(n)

    sample_days = np.arange(0, TOTAL_DAYS, 7)
    if store_curves:
        btot_med = np.zeros(len(sample_days))
        hba1c_med = np.zeros(len(sample_days))
        tcc_inc = np.zeros(len(sample_days))
        dili_inc = np.zeros(len(sample_days))
        s_idx = 0

    for d in range(TOTAL_DAYS):
        on_tx = d < TREATMENT_DAYS
        in_intens = d < INTENSIVE_DAYS
        active_tx = (~tx_discontinued) if on_tx else np.zeros(n, dtype=bool)
        adh = adh_mat[:, d] * active_tx if on_tx else np.zeros(n)

        autoind = 1.0 + 0.18 * rif_autoind_mult * (1.0 - np.exp(-d / 6.0))
        if on_tx:
            dose_sat = 1.0 / (1.0 + 0.42 * np.maximum(rif_dose - 600.0, 0.0) / 600.0)
            cl_rif_eff = cohort.cl_ind["RIF"] * rif_cl_mult * autoind * dose_sat

            d_rif = rif_dose * adh * rif_f_ddi
            auc_rif = (d_rif * cohort.f_mult["RIF"]) / cl_rif_eff
            cavg_rif = auc_rif / 24.0
            auc_rif_nom = (rif_dose * active_tx * rif_f_ddi * cohort.f_mult["RIF"]) / cl_rif_eff

            d_inh = inh_dose * adh * inh_f_ddi
            auc_inh = (d_inh * cohort.f_mult["INH"]) / (cohort.cl_ind["INH"] * inh_cl_mult)
            cavg_inh = auc_inh / 24.0

            d_pza = (pza_dose * adh) if in_intens else np.zeros(n)
            auc_pza = (d_pza * cohort.f_mult["PZA"]) / (cohort.cl_ind["PZA"] * pza_cl_mult)
            cavg_pza = auc_pza / 24.0

            d_emb = (emb_dose * adh) if in_intens else np.zeros(n)
            auc_emb = (d_emb * cohort.f_mult["EMB"]) / cohort.cl_ind["EMB"]
            cavg_emb = auc_emb / 24.0
        else:
            auc_rif = cavg_rif = auc_rif_nom = auc_inh = cavg_inh = auc_pza = cavg_pza = auc_emb = cavg_emb = np.zeros(n)

        # Update 14-day exponentially weighted hepatic RIF exposure (realized & nominal decoupled-adh)
        ema_alpha = 1.0 / 14.0
        ema_rif_auc = np.where(on_tx, (1.0 - ema_alpha) * ema_rif_auc + ema_alpha * auc_rif, ema_rif_auc * 0.90)
        ema_rif_auc_nom = np.where(on_tx, (1.0 - ema_alpha) * ema_rif_auc_nom + ema_alpha * auc_rif_nom, ema_rif_auc_nom * 0.90)

        if d == 35:
            wk5_rif_auc = auc_rif.copy()
            wk5_inh_auc = auc_inh.copy()
            wk5_pza_auc = auc_pza.copy()
            wk5_emb_auc = auc_emb.copy()
            # Directly observed Week-5 PK visit (matches clinical PK study sampling in PMID:42560062)
            wk5_rif_auc_dopt = (rif_dose * rif_f_ddi * cohort.f_mult["RIF"]) / cl_rif_eff
            wk5_inh_auc_dopt = (inh_dose * inh_f_ddi * cohort.f_mult["INH"]) / (cohort.cl_ind["INH"] * inh_cl_mult)
            wk5_pza_auc_dopt = (pza_dose * cohort.f_mult["PZA"]) / (cohort.cl_ind["PZA"] * pza_cl_mult)

        # Lesion penetration (cellular rim + deep caseum)
        cavg_map = {"RIF": cavg_rif, "INH": cavg_inh, "PZA": cavg_pza, "EMB": cavg_emb}
        for k, spec in TB_DRUGS.items():
            c_rim[k] = np.maximum(c_rim[k] + 0.72 * (cavg_map[k] * spec.r_rim_plasma - c_rim[k]), 0.0)
            target_cas = cavg_map[k] * spec.r_cas_plasma
            rate = np.where(target_cas >= c_cas[k], spec.k_cas_in, spec.k_cas_out) * cohort.f_caseum_mod
            c_cas[k] = np.maximum(c_cas[k] + (1.0 - np.exp(-rate)) * (target_cas - c_cas[k]), 0.0)

        # Glycemic trajectory
        if not nondm_control:
            if on_tx:
                adh_eff = 0.75 + 0.25 * adh
                hba1c = hba1c + (1.0 / 56.0) * (target_hba1c_24w - hba1c) * adh_eff
            else:
                drift_t = hba1c_base * 0.15 + target_hba1c_24w * 0.85
                hba1c = hba1c + (1.0 / 120.0) * (drift_t - hba1c)

        # Two-state TB PD kill calibrated strictly on non-DM Study 31 control (NONDM_KILL_SCALE = 0.820)
        surv_f = np.ones(n)
        surv_s = np.ones(n)
        for k, spec in TB_DRUGS.items():
            if not on_tx:
                break
            mic_k = cohort.mic[k] * (rif_mic_mult if k == "RIF" else 1.0)
            rf = (c_rim[k] * spec.fu_plasma) / np.maximum(mic_k, 1e-5)
            rs = (c_cas[k] * spec.fu_caseum) / np.maximum(mic_k, 1e-5)
            rf_h = np.power(np.clip(rf / spec.ec50_mult_mic, 0.0, 1e4), spec.hill)
            rs_h = np.power(np.clip(rs / spec.ec50_mult_mic, 0.0, 1e4), spec.hill)
            kf = spec.emax_fast * bac_kill_mult * (rf_h / (1.0 + rf_h))
            ks = spec.emax_slow * bac_kill_mult * (rs_h / (1.0 + rs_h))
            if k == "EMB" and (not nondm_control):
                kf *= dm_spec.tb_emb_antag
                ks *= dm_spec.tb_emb_antag
            surv_f *= (1.0 - np.clip(kf, 0.0, 0.74))
            surv_s *= (1.0 - np.clip(ks, 0.0, 0.66))

        glyc_pen = np.clip(1.0 - hba1c_imm_pen_mult * 0.055 * np.maximum(hba1c - 6.6, 0.0), 0.64, 1.0)
        hdt_boost = (dm_spec.hdt_immune_boost * (met_hdt_mult if has_met else 1.0) * (adh if on_tx else 0.0)) if (not nondm_control) else 0.0

        cav_f_mult = np.where(cavitary, np.clip(0.80 * cav_kill_mult, 0.55, 1.04), 1.04)
        cav_s_mult = np.where(cavitary, np.clip(0.74 * cav_kill_mult, 0.50, 1.05), 1.05)
        net_kf = -np.log10(np.maximum(surv_f, 1e-3)) * 1.66 * cav_f_mult * glyc_pen
        net_ks = -np.log10(np.maximum(surv_s, 1e-3)) * 0.98 * cav_s_mult * glyc_pen

        g_f = np.where(b_fast > 0.0, 0.088, 0.0) * (1.0 - np.clip(b_fast / 8.5, 0.0, 0.95))
        g_s = np.where(b_slow > 0.0, 0.015, 0.0) * (1.0 - np.clip(b_slow / 7.8, 0.0, 0.95))

        imm = cohort.base_immune * glyc_pen * 0.48 + hdt_boost
        b_fast = b_fast + (g_f - net_kf - imm * 0.78)
        b_slow = b_slow + (g_s - net_ks - imm * 0.35)
        b_fast = np.where(b_fast < -0.5, -3.0, np.clip(b_fast, -3.0, 8.6))
        b_slow = np.where(b_slow < -0.5, -3.0, np.clip(b_slow, -3.0, 8.0))

        b_lin = np.where(b_fast > -2.5, 10.0 ** b_fast, 0.0) + np.where(b_slow > -2.5, 10.0 ** b_slow, 0.0)
        b_log = np.where(b_lin > 1e-3, np.log10(np.maximum(b_lin, 1e-3)), -3.0)

        new_c = (~ever_conv) & (b_log <= 1.0) & on_tx
        ever_conv |= new_c
        tcc_day[new_c] = float(d)

        # Study 31 biweekly sputum MGIT culture tracking: two consecutive negative cultures
        # without an intervening positive culture (by 8 weeks / confirmatory sample up to Day 70)
        if d in s31_visit_days:
            is_neg_v = (b_log <= 1.0) & (~tx_discontinued)
            need_start = is_neg_v & np.isnan(neg_streak_start)
            has_streak = is_neg_v & (~np.isnan(neg_streak_start)) & np.isnan(tcc_stable_day)
            neg_streak_start = np.where(need_start, float(d), neg_streak_start)
            tcc_stable_day = np.where(has_streak, neg_streak_start, tcc_stable_day)
            # Reversion on any positive follow-up sputum resets unconfirmed and prior conversion
            neg_streak_start = np.where(is_neg_v, neg_streak_start, np.nan)
            tcc_stable_day = np.where(is_neg_v, tcc_stable_day, np.nan)

        if d == TREATMENT_DAYS - 1:
            conv_2mo = (~np.isnan(tcc_stable_day)) & (tcc_stable_day <= 56.0)
            surv_p = 1.0 / (1.0 + np.exp(-2.1 * (b_log - 0.85)))
            persist = (rng.random(n) < surv_p)
            b_fast = np.where(persist, np.maximum(b_fast, 0.30), -3.0)
            b_slow = np.where(persist, np.maximum(b_slow, 0.40), -3.0)

        if not on_tx:
            new_rel = (~relapsed) & (b_log >= 3.2)
            relapse_day = np.where(new_rel, float(d), relapse_day)
            relapsed |= new_rel

        # Safety events during 24-week co-treatment
        if on_tx:
            # 1. DILI driven by 14-day cumulative rolling RIF AUC (or nominal exposure if decoupled)
            ema_rif_dili = ema_rif_auc_nom if dili_decoupled_adh else ema_rif_auc
            rif_dili_mult = np.clip(1.0 + 0.017 * np.maximum(ema_rif_dili - 38.0, 0.0), 1.0, 3.6)
            base_dili_daily = (
                0.00028 * base_dili_mult * rif_dili_mult
                * np.where(slow_nat2, 1.38, 1.0)
                * np.clip(base_alt / 0.65, 0.6, 2.2)
                * np.clip(1.0 + 0.015 * np.maximum(age - 45.0, 0.0), 1.0, 1.6)
            )
            new_dili = (~dili_event) & (~tx_discontinued) & (rng.random(n) < (1.0 - np.exp(-base_dili_daily)))
            dili_event |= new_dili
            new_disc = new_dili & (rng.random(n) < 0.25)
            discont_day = np.where(new_disc & np.isnan(discont_day), float(d), discont_day)
            dili_discont |= new_disc
            tx_discontinued |= new_disc

            if not nondm_control:
                # 2. Hypoglycemia (with GLIM renal accumulation modeled in Stage 3a CKD)
                bmi_hypo = np.clip(1.0 + 0.09 * np.maximum(21.0 - bmi, 0.0), 1.0, 1.9)
                glim_ckd_mult = np.where(is_ckd & ckd_renal_adj & (dm_code == "GLIM"), 1.45, 1.0)
                h_hypo = (-np.log(1.0 - dm_spec.hypoglycemia_prob_24w) / TREATMENT_DAYS) * hypo_risk_mult * bmi_hypo * glim_ckd_mult * adh
                hypo_event |= (~hypo_event) & (rng.random(n) < (1.0 - np.exp(-h_hypo)))

                # 3. GI intolerance
                rif_gi_add = np.where(rif_mode == "r25", 0.00075, np.where(rif_mode == "r750", 0.00016, 0.0))
                gi_ckd_mult = np.where(is_ckd & ckd_renal_adj & has_met, 0.78, 1.0)
                h_gi = (-np.log(1.0 - dm_spec.gi_prob_24w) / TREATMENT_DAYS) * gi_ckd_mult * met_gi_dose_mult + rif_gi_add
                gi_event |= (~gi_event) & (rng.random(n) < (1.0 - np.exp(-h_gi)))

                # 4. Euglycemic DKA (~0.3% overall, ~0.7-1.0% high-risk under acute TB stress)
                dka_mult = (
                    dka_risk_mult
                    * np.where(hba1c_base >= 10.0, 2.2, 1.0)
                    * np.where(is_ckd, 1.45, 1.0)
                    * np.where(bmi < 19.0, 1.5, 1.0)
                )
                h_dka = (-np.log(1.0 - dm_spec.dka_prob_24w) / TREATMENT_DAYS) * dka_mult
                dka_event |= (~dka_event) & (rng.random(n) < (1.0 - np.exp(-h_dka)))

                # 5. MALA (structural safety term only; ~3-10 / 100k py base, PMID:25536258)
                if has_met:
                    la_mult = np.where(egfr < 45.0, 10.0, np.where(is_ckd, 3.5, 1.0)) * met_dose_frac * met_la_dose_mult
                    h_la = (-np.log(1.0 - dm_spec.lactic_acid_base) / TREATMENT_DAYS) * la_mult
                    lactic_event |= (~lactic_event) & (rng.random(n) < (1.0 - np.exp(-h_la)))

        if store_curves and s_idx < len(sample_days) and d == sample_days[s_idx]:
            btot_med[s_idx] = float(np.median(np.maximum(b_log, -1.0)))
            hba1c_med[s_idx] = float(np.median(hba1c))
            tcc_inc[s_idx] = float(np.mean(ever_conv))
            dili_inc[s_idx] = float(np.mean(dili_event))
            s_idx += 1

    hba1c_wk24 = hba1c_base.copy() if nondm_control else np.clip(hba1c_base - (hba1c_base - target_hba1c_24w) * 0.94, 5.4, 12.0)
    hba1c_lt7 = hba1c_wk24 < 7.0
    delta_hba1c = hba1c_wk24 - hba1c_base

    micro_fail = (~ever_conv) | relapsed
    # Overall death includes a modest DM comorbidity term; TB-attributable death excludes it
    dm_mort_add = 0.015 if (not nondm_control) else 0.0
    death_prob = 0.011 + dm_mort_add + 0.032 * micro_fail + 0.024 * dili_event + 0.030 * dka_event + 0.080 * lactic_event
    death_event = rng.random(n) < death_prob
    tb_attr_rng = np.random.default_rng(SEED + seed_offset + 99)
    tb_attr_prob = 0.008 + 0.032 * micro_fail + 0.024 * dili_event + 0.030 * dka_event + 0.080 * lactic_event
    tb_attr_death = tb_attr_rng.random(n) < tb_attr_prob
    fail_or_tb_death = micro_fail | tb_attr_death

    ltfu = cohort.ltfu_flag & (~death_event) & (~micro_fail)
    tb_cure_12m = (~micro_fail) & (~death_event) & (~tx_discontinued) & (~ltfu)

    serious_ae = dili_event | hypo_event | dka_event | lactic_event
    dual_clean_win = tb_cure_12m & hba1c_lt7 & (~serious_ae)

    out_df = cohort.df.copy()
    out_df["arm"] = arm
    out_df["adherence_scenario"] = adherence_scenario
    out_df["tb_cure_12m"] = tb_cure_12m.astype(int)
    out_df["micro_fail"] = micro_fail.astype(int)
    out_df["conv_2mo"] = conv_2mo.astype(int)
    out_df["ever_conv"] = ever_conv.astype(int)
    out_df["relapsed"] = relapsed.astype(int)
    out_df["relapse_day"] = relapse_day
    out_df["discont_day"] = discont_day
    out_df["relapse_time"] = np.where(
        relapsed,
        np.maximum(relapse_day - float(TREATMENT_DAYS), 1.0),
        np.where(tx_discontinued, 0.5, float(TOTAL_DAYS - TREATMENT_DAYS)),
    )
    out_df["fail_time"] = np.where(
        relapsed,
        relapse_day,
        np.where(~ever_conv, float(TREATMENT_DAYS), np.where(tx_discontinued, discont_day, float(TOTAL_DAYS - 1))),
    )
    out_df["tcc_day"] = tcc_day
    out_df["tcc_stable_day"] = tcc_stable_day
    out_df["hba1c_wk24"] = np.round(hba1c_wk24, 2)
    out_df["delta_hba1c"] = np.round(delta_hba1c, 2)
    out_df["hba1c_lt7"] = hba1c_lt7.astype(int)
    out_df["dili_event"] = dili_event.astype(int)
    out_df["dili_discont"] = dili_discont.astype(int)
    out_df["hypo_event"] = hypo_event.astype(int)
    out_df["gi_event"] = gi_event.astype(int)
    out_df["dka_event"] = dka_event.astype(int)
    out_df["lactic_event"] = lactic_event.astype(int)
    out_df["serious_ae"] = serious_ae.astype(int)
    out_df["dual_clean_win"] = dual_clean_win.astype(int)
    out_df["tx_discontinued"] = tx_discontinued.astype(int)
    out_df["death_event"] = death_event.astype(int)
    out_df["tb_attr_death"] = tb_attr_death.astype(int)
    out_df["fail_or_tb_death"] = fail_or_tb_death.astype(int)
    out_df["wk5_rif_auc"] = np.round(wk5_rif_auc, 2)
    out_df["wk5_inh_auc"] = np.round(wk5_inh_auc, 2)
    out_df["wk5_pza_auc"] = np.round(wk5_pza_auc, 2)
    out_df["wk5_rif_auc_dopt"] = np.round(wk5_rif_auc_dopt, 2)
    out_df["wk5_inh_auc_dopt"] = np.round(wk5_inh_auc_dopt, 2)
    out_df["wk5_pza_auc_dopt"] = np.round(wk5_pza_auc_dopt, 2)
    out_df["ddnb_score"] = np.round(compute_ddnb(out_df), 2)

    def _cv_pct(x: np.ndarray) -> float:
        m = float(np.mean(x))
        return float(np.std(x, ddof=1) / m * 100.0) if m > 0 else 0.0

    pk_sum = {
        "rif_auc_med": float(np.median(wk5_rif_auc)),
        "inh_auc_med": float(np.median(wk5_inh_auc)),
        "pza_auc_med": float(np.median(wk5_pza_auc)),
        "emb_auc_med": float(np.median(wk5_emb_auc)),
        "rif_auc_dopt_med": float(np.median(wk5_rif_auc_dopt)),
        "inh_auc_dopt_med": float(np.median(wk5_inh_auc_dopt)),
        "pza_auc_dopt_med": float(np.median(wk5_pza_auc_dopt)),
        "rif_cv_dopt": _cv_pct(wk5_rif_auc_dopt),
        "inh_cv_dopt": _cv_pct(wk5_inh_auc_dopt),
        "pza_cv_dopt": _cv_pct(wk5_pza_auc_dopt),
        "rif_pct_subtherap": float(np.mean(wk5_rif_auc < 30.0)),
    }

    curves = {}
    if store_curves:
        curves = {
            "weeks": (sample_days / 7.0).tolist(),
            "btot_med": btot_med.tolist(),
            "hba1c_med": hba1c_med.tolist(),
            "tcc_inc": tcc_inc.tolist(),
            "dili_inc": dili_inc.tolist(),
        }

    return TBDMSimOutput(arm=arm, adherence_scenario=adherence_scenario, df=out_df, curves=curves, pk_summary=pk_sum)
