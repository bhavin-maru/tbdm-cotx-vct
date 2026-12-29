"""
Vectorized 4-core Calibration-Consistent LHS Global Sensitivity Analysis & Bundle Builder (v2.2.0).

Key v2.2.0 upgrades:
1. Accept-Reject Calibration Filter on Non-Diabetic Cohort (N=400 balanced seed, nominal=63.5%):
   Screens candidate 12-parameter uncertainty vectors (including bac_kill_mult and cav_kill_mult)
   and retains strictly the first 1,000 parameter vectors whose non-DM 8-week stable MGIT
   conversion remains within 63.4% +/- 2.0 pp ([61.4%, 65.4%], Study 31 PMID:33951360).
2. Side-by-Side Dual HDT Evaluation on the 1,000 Calibrated Draws:
   Evaluates all 9 arms under Baseline HDT (met_hdt_mult=1.0) and Zero-HDT (met_hdt_mult=0.0)
   using the exact 5 non-MET invariant arms once + 4 MET arms per scenario, plus a pooled
   met_hdt_mult in [0, 1] GSA pass.
3. Exports:
   - results/protocol_d_cal_lhs_accepted_params.csv (1,000 accepted calibrated parameter vectors)
   - results/protocol_d_cal_consistent_lhs.csv (win shares %, median, 2.5th-97.5th percentiles
     under BOTH Baseline HDT and Zero-HDT for Dual vs INS, R750+MET vs MET, R25+MET vs R750+MET)
   - results/protocol_d_gsa_indices.csv (PRCC, first-order Sobol S1, Spearman rho per HDT scenario)
   - Parametric 95% UIs added to BOTH protocol_a_primary.csv & protocol_a_zero_hdt.csv
   - results/tbdm_q1_bundle.json (complete v2.2.0 data bundle for figures, tables & report)
"""

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import qmc

from params import ARM_ORDER, ARM_SPECS, DDNB_WEIGHTS, MODEL_VERSION, NONDM_KILL_SCALE, SEED
from cohort import TBDMCohort, generate_tbdm_cohort
from pk_pd_engine import simulate_arm

ROOT = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(ROOT, "results")
N_LHS = 1000
COH_PER_DRAW = 200
ND_CAL_N = 400
ND_CAL_LO = 0.614
ND_CAL_HI = 0.654
CHUNK_SIZE = 25

# 12 calibrated PK/PD uncertainty parameters (met_hdt_mult handled cleanly by scenario)
CAL_PARAM_NAMES = [
    "met_rif_pen_mult",
    "empa_ss_ddi_mult",
    "rif_autoind_mult",
    "hba1c_imm_pen_mult",
    "bac_kill_mult",
    "rif_mic_mult",
    "rif_cl_mult",
    "inh_cl_mult",
    "base_dili_mult",
    "hba1c_drop_mult",
    "hypo_risk_mult",
    "cav_kill_mult",
]

CAL_BOUNDS = np.array([
    [0.326, 1.513],  # met_rif_pen_mult (7.83% to 36.3% / 24.0% CI, PMID:42560062)
    [0.30,  1.30],   # empa_ss_ddi_mult
    [0.50,  1.80],   # rif_autoind_mult
    [0.40,  1.80],   # hba1c_imm_pen_mult
    [0.75,  0.92],   # bac_kill_mult candidate range around 0.835
    [0.70,  1.35],   # rif_mic_mult
    [0.75,  1.30],   # rif_cl_mult
    [0.75,  1.30],   # inh_cl_mult
    [0.65,  1.45],   # base_dili_mult
    [0.75,  1.25],   # hba1c_drop_mult
    [0.65,  1.45],   # hypo_risk_mult
    [0.80,  1.15],   # cav_kill_mult
])

OUTCOME_COLS = [
    "tb_cure_12m", "conv_2mo", "relapsed", "dili_event",
    "hypo_event", "dka_event", "hba1c_lt7", "ddnb_score",
]

NON_MET_ARMS = [a for a in ARM_ORDER if "MET" not in a]
MET_ARMS = [a for a in ARM_ORDER if "MET" in a]

_ND_TILED = None
_DM_TILED = None
_NOM_BASE = None
_NOM_ZERO = None


def _tile_cohort(c: TBDMCohort, k: int) -> TBDMCohort:
    return TBDMCohort(
        df=pd.concat([c.df] * k, ignore_index=True),
        cl_ind={d: np.tile(v, k) for d, v in c.cl_ind.items()},
        vd_ind={d: np.tile(v, k) for d, v in c.vd_ind.items()},
        f_mult={d: np.tile(v, k) for d, v in c.f_mult.items()},
        mic={d: np.tile(v, k) for d, v in c.mic.items()},
        b0_fast=np.tile(c.b0_fast, k),
        b0_slow=np.tile(c.b0_slow, k),
        f_caseum_mod=np.tile(c.f_caseum_mod, k),
        base_immune=np.tile(c.base_immune, k),
        ltfu_flag=np.tile(c.ltfu_flag, k),
    )


def _init_nd_worker():
    global _ND_TILED
    nd_base = generate_tbdm_cohort(n=ND_CAL_N, seed=SEED + 801, mode="nondm")
    _ND_TILED = _tile_cohort(nd_base, CHUNK_SIZE)


def _eval_nd_chunk(args):
    start_idx, X_chunk = args
    k = len(X_chunk)
    coh_use = _ND_TILED if k == CHUNK_SIZE else _tile_cohort(generate_tbdm_cohort(n=ND_CAL_N, seed=SEED + 801, mode="nondm"), k)
    # Use only non-DM active biological params
    ov = {CAL_PARAM_NAMES[j]: np.repeat(X_chunk[:, j], ND_CAL_N) for j in range(len(CAL_PARAM_NAMES))}
    df = simulate_arm(
        coh_use, "HRZE+INS", "trial_95", seed_offset=5000 + start_idx,
        store_curves=False, param_overrides=ov, nondm_control=True,
    ).df
    conv = df["conv_2mo"].to_numpy().reshape(k, ND_CAL_N).mean(axis=1)
    return start_idx, conv


def _init_dm_worker():
    global _DM_TILED, _NOM_BASE, _NOM_ZERO
    base = generate_tbdm_cohort(n=COH_PER_DRAW, seed=SEED + 400, mode="primary")
    _DM_TILED = _tile_cohort(base, CHUNK_SIZE)
    _NOM_BASE = np.zeros((CHUNK_SIZE, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    _NOM_ZERO = np.zeros((CHUNK_SIZE, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    for a_idx, arm in enumerate(ARM_ORDER):
        df1 = simulate_arm(_DM_TILED, arm, "trial_95", seed_offset=4000, store_curves=False,
                           param_overrides={"met_hdt_mult": 1.0}).df
        df0 = df1 if arm in NON_MET_ARMS else simulate_arm(
            _DM_TILED, arm, "trial_95", seed_offset=4000, store_curves=False,
            param_overrides={"met_hdt_mult": 0.0},
        ).df
        for m_idx, col in enumerate(OUTCOME_COLS):
            _NOM_BASE[:, a_idx, m_idx] = df1[col].to_numpy().reshape(CHUNK_SIZE, COH_PER_DRAW).mean(axis=1)
            _NOM_ZERO[:, a_idx, m_idx] = df0[col].to_numpy().reshape(CHUNK_SIZE, COH_PER_DRAW).mean(axis=1)


def _eval_dm_chunk(args):
    start_idx, X_chunk, hdt_pool_chunk = args
    k = len(X_chunk)
    coh_use = _DM_TILED if k == CHUNK_SIZE else _tile_cohort(generate_tbdm_cohort(n=COH_PER_DRAW, seed=SEED + 400, mode="primary"), k)
    base_ov = {CAL_PARAM_NAMES[j]: np.repeat(X_chunk[:, j], COH_PER_DRAW) for j in range(len(CAL_PARAM_NAMES))}

    raw_base = np.zeros((k, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    raw_zero = np.zeros((k, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    raw_pool_met = np.zeros((k, len(MET_ARMS), len(OUTCOME_COLS)), dtype=np.float64)

    # 1. Run non-MET arms once (invariant to met_hdt_mult)
    for arm in NON_MET_ARMS:
        a_idx = ARM_ORDER.index(arm)
        ov = dict(base_ov)
        ov["met_hdt_mult"] = np.ones(k * COH_PER_DRAW)
        df = simulate_arm(coh_use, arm, "trial_95", seed_offset=4000 + start_idx, store_curves=False, param_overrides=ov).df
        for m_idx, col in enumerate(OUTCOME_COLS):
            arr = df[col].to_numpy().reshape(k, COH_PER_DRAW).mean(axis=1)
            raw_base[:, a_idx, m_idx] = arr
            raw_zero[:, a_idx, m_idx] = arr

    # 2. Run 4 MET arms for Baseline HDT (1.0), Zero-HDT (0.0), and Pooled HDT [0, 1]
    for m_arm_i, arm in enumerate(MET_ARMS):
        a_idx = ARM_ORDER.index(arm)
        for hm_val, target_mat, arm_slot in [
            (np.ones(k * COH_PER_DRAW), raw_base, a_idx),
            (np.zeros(k * COH_PER_DRAW), raw_zero, a_idx),
            (np.repeat(hdt_pool_chunk, COH_PER_DRAW), raw_pool_met, m_arm_i),
        ]:
            ov = dict(base_ov)
            ov["met_hdt_mult"] = hm_val
            df = simulate_arm(coh_use, arm, "trial_95", seed_offset=4000 + start_idx, store_curves=False, param_overrides=ov).df
            for m_idx, col in enumerate(OUTCOME_COLS):
                target_mat[:, arm_slot, m_idx] = df[col].to_numpy().reshape(k, COH_PER_DRAW).mean(axis=1)

    deltas_base = raw_base - (_NOM_BASE if k == CHUNK_SIZE else _NOM_BASE[:k])
    deltas_zero = raw_zero - (_NOM_ZERO if k == CHUNK_SIZE else _NOM_ZERO[:k])
    return start_idx, raw_base, raw_zero, raw_pool_met, deltas_base, deltas_zero


def compute_prcc(X, y, names):
    rx = np.column_stack([stats.rankdata(X[:, j]) for j in range(X.shape[1])])
    ry = stats.rankdata(y)
    out = {}
    for j in range(X.shape[1]):
        cols = [k for k in range(X.shape[1]) if k != j]
        Z = np.column_stack([np.ones(len(y)), rx[:, cols]])
        bx, *_ = np.linalg.lstsq(Z, rx[:, j], rcond=None)
        by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
        res_x = rx[:, j] - Z @ bx
        res_y = ry - Z @ by
        sx, sy = np.std(res_x), np.std(res_y)
        out[names[j]] = float(np.corrcoef(res_x, res_y)[0, 1]) if (sx > 1e-12 and sy > 1e-12) else 0.0
    return out


def compute_sobol_s1(X, y, names, n_bins=12):
    vy = float(np.var(y))
    if vy < 1e-12:
        return {nm: 0.0 for nm in names}
    out = {}
    for j, nm in enumerate(names):
        qs = np.quantile(X[:, j], np.linspace(0, 1, n_bins + 1))
        qs[-1] += 1e-9
        bins = np.clip(np.digitize(X[:, j], qs) - 1, 0, n_bins - 1)
        m_all = float(np.mean(y))
        vc = sum(
            (bins == b).sum() / len(y) * (float(y[bins == b].mean()) - m_all) ** 2
            for b in range(n_bins) if (bins == b).sum() > 0
        )
        out[nm] = float(np.clip(vc / vy, 0.0, 1.0))
    return out


def _contrast_row(scenario_lbl, comp_lbl, metric_lbl, arr):
    return {
        "HDT_Scenario": scenario_lbl,
        "Comparison": comp_lbl,
        "Metric": metric_lbl,
        "N_Calibrated_Draws": len(arr),
        "Win_Share_Pct": round(float((arr > 0.0).mean() * 100.0), 1),
        "Median_Contrast": round(float(np.median(arr)), 3),
        "P2_5": round(float(np.percentile(arr, 2.5)), 3),
        "P97_5": round(float(np.percentile(arr, 97.5)), 3),
        "Mean_Contrast": round(float(np.mean(arr)), 3),
    }


def _apply_parametric_uis(csv_path, deltas_all, ui_out_path):
    df = pd.read_csv(csv_path)
    ui_rows = []
    for col in OUTCOME_COLS:
        df[f"{col}_param_lo"] = 0.0
        df[f"{col}_param_hi"] = 0.0
    for a_idx, arm in enumerate(ARM_ORDER):
        rm = df["arm"] == arm
        prow = {"arm": arm}
        for m_idx, col in enumerate(OUTCOME_COLS):
            center = float(df.loc[rm, col].iloc[0])
            dist = center + deltas_all[:, a_idx, m_idx]
            if col != "ddnb_score":
                dist = np.clip(dist, 0.0, 1.0)
            plo = float(np.percentile(dist, 2.5))
            phi = float(np.percentile(dist, 97.5))
            df.loc[rm, f"{col}_param_lo"] = plo
            df.loc[rm, f"{col}_param_hi"] = phi
            prow[f"{col}_mean"] = round(center, 4)
            prow[f"{col}_param_lo"] = round(plo, 4)
            prow[f"{col}_param_hi"] = round(phi, 4)
        ui_rows.append(prow)
    df.to_csv(csv_path, index=False)
    pd.DataFrame(ui_rows).to_csv(ui_out_path, index=False)
    return df


def main():
    t0 = time.time()

    # Stage 1: Accept-Reject Calibration Filter on Non-DM Cohort (63.4% +/- 2.0 pp)
    n_cand = 3400
    u_cand = qmc.LatinHypercube(d=len(CAL_PARAM_NAMES), seed=SEED + 777).random(n=n_cand)
    X_cand = qmc.scale(u_cand, CAL_BOUNDS[:, 0], CAL_BOUNDS[:, 1])
    nd_chunks = [(i, X_cand[i:i + CHUNK_SIZE]) for i in range(0, n_cand, CHUNK_SIZE)]
    print(f"[GSA Stage 1] Screening {n_cand} candidate LHS vectors on non-DM N={ND_CAL_N} cohort for 63.4% +/- 2.0 pp ([61.4%, 65.4%])...")
    nd_conv = np.empty(n_cand)
    with ProcessPoolExecutor(max_workers=4, initializer=_init_nd_worker) as ex:
        for s_idx, cv in ex.map(_eval_nd_chunk, nd_chunks):
            nd_conv[s_idx:s_idx + len(cv)] = cv

    mask_acc = (nd_conv >= ND_CAL_LO) & (nd_conv <= ND_CAL_HI)
    acc_idx = np.where(mask_acc)[0]
    acc_rate = float(len(acc_idx) / n_cand * 100.0)
    print(f"  Accepted {len(acc_idx)} / {n_cand} candidate vectors ({acc_rate:.1f}%); selecting first {N_LHS}.")
    if len(acc_idx) < N_LHS:
        raise RuntimeError(f"Only {len(acc_idx)} draws satisfied non-DM 63.4 +/- 2.0 pp; expected >= {N_LHS}")
    sel_idx = acc_idx[:N_LHS]
    X_acc = X_cand[sel_idx]
    nd_conv_acc = nd_conv[sel_idx]

    # Paired LHS sequence for pooled met_hdt_mult in [0, 1] for 13-param variance decomposition
    hdt_pool = qmc.LatinHypercube(d=1, seed=SEED + 888).random(n=N_LHS).ravel()

    acc_df = pd.DataFrame(X_acc, columns=CAL_PARAM_NAMES)
    acc_df["nondm_conv_8wk_pct"] = np.round(nd_conv_acc * 100.0, 2)
    acc_df["pooled_hdt_mult"] = np.round(hdt_pool, 4)
    acc_df.to_csv(f"{RES_DIR}/protocol_d_cal_lhs_accepted_params.csv", index=False)

    # Stage 2: Dual-HDT Evaluation on 1,000 Calibrated Parameter Vectors
    dm_chunks = [(i, X_acc[i:i + CHUNK_SIZE], hdt_pool[i:i + CHUNK_SIZE]) for i in range(0, N_LHS, CHUNK_SIZE)]
    print(f"[GSA Stage 2] Evaluating {N_LHS} calibrated draws under Baseline HDT (1.0), Zero-HDT (0.0) & Pooled HDT [0, 1]...")
    raw_base = np.empty((N_LHS, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    raw_zero = np.empty((N_LHS, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    raw_pool_met = np.empty((N_LHS, len(MET_ARMS), len(OUTCOME_COLS)), dtype=np.float64)
    deltas_base = np.empty((N_LHS, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)
    deltas_zero = np.empty((N_LHS, len(ARM_ORDER), len(OUTCOME_COLS)), dtype=np.float64)

    with ProcessPoolExecutor(max_workers=4, initializer=_init_dm_worker) as ex:
        for s_idx, rb, rz, rpm, db, dz in ex.map(_eval_dm_chunk, dm_chunks):
            k = len(rb)
            raw_base[s_idx:s_idx + k] = rb
            raw_zero[s_idx:s_idx + k] = rz
            raw_pool_met[s_idx:s_idx + k] = rpm
            deltas_base[s_idx:s_idx + k] = db
            deltas_zero[s_idx:s_idx + k] = dz

    idx_ins = ARM_ORDER.index("HRZE+INS")
    idx_met = ARM_ORDER.index("HRZE+MET")
    idx_r750 = ARM_ORDER.index("HRZE-R750+MET")
    idx_r25 = ARM_ORDER.index("HRZE-R25+MET")
    idx_dual = ARM_ORDER.index("HRZE-R750+MET+EMPA")
    idx_cure = OUTCOME_COLS.index("tb_cure_12m")
    idx_ddnb = OUTCOME_COLS.index("ddnb_score")

    # Calibration-consistent paired contrasts for both HDT scenarios
    cal_lhs_rows = []
    for h_lbl, r_mat in [("Baseline_HDT_1.0", raw_base), ("Zero_HDT_0.0", raw_zero)]:
        cal_lhs_rows.extend([
            _contrast_row(h_lbl, "HRZE-R750+MET+EMPA vs HRZE+INS", "DDNB_diff (pts)",
                          r_mat[:, idx_dual, idx_ddnb] - r_mat[:, idx_ins, idx_ddnb]),
            _contrast_row(h_lbl, "HRZE-R750+MET+EMPA vs HRZE+INS", "TB_Cure_diff (pp)",
                          (r_mat[:, idx_dual, idx_cure] - r_mat[:, idx_ins, idx_cure]) * 100.0),
            _contrast_row(h_lbl, "HRZE-R750+MET vs HRZE+MET", "DDNB_diff (pts)",
                          r_mat[:, idx_r750, idx_ddnb] - r_mat[:, idx_met, idx_ddnb]),
            _contrast_row(h_lbl, "HRZE-R750+MET vs HRZE+MET", "TB_Cure_diff (pp)",
                          (r_mat[:, idx_r750, idx_cure] - r_mat[:, idx_met, idx_cure]) * 100.0),
            _contrast_row(h_lbl, "HRZE-R25+MET vs HRZE-R750+MET", "DDNB_diff (pts)",
                          r_mat[:, idx_r25, idx_ddnb] - r_mat[:, idx_r750, idx_ddnb]),
            _contrast_row(h_lbl, "HRZE-R25+MET vs HRZE-R750+MET", "TB_Cure_diff (pp)",
                          (r_mat[:, idx_r25, idx_cure] - r_mat[:, idx_r750, idx_cure]) * 100.0),
        ])
    pd.DataFrame(cal_lhs_rows).to_csv(f"{RES_DIR}/protocol_d_cal_consistent_lhs.csv", index=False)

    # Save raw LHS table with both scenarios
    sdf = acc_df.copy()
    sdf["base_dual_minus_ins_ddnb"] = raw_base[:, idx_dual, idx_ddnb] - raw_base[:, idx_ins, idx_ddnb]
    sdf["zero_dual_minus_ins_ddnb"] = raw_zero[:, idx_dual, idx_ddnb] - raw_zero[:, idx_ins, idx_ddnb]
    sdf["base_r750_minus_met_ddnb"] = raw_base[:, idx_r750, idx_ddnb] - raw_base[:, idx_met, idx_ddnb]
    sdf["zero_r750_minus_met_ddnb"] = raw_zero[:, idx_r750, idx_ddnb] - raw_zero[:, idx_met, idx_ddnb]
    sdf["base_r25_minus_r750_ddnb"] = raw_base[:, idx_r25, idx_ddnb] - raw_base[:, idx_r750, idx_ddnb]
    sdf["zero_r25_minus_r750_ddnb"] = raw_zero[:, idx_r25, idx_ddnb] - raw_zero[:, idx_r750, idx_ddnb]
    sdf.to_csv(f"{RES_DIR}/protocol_d_sensitivity_raw.csv", index=False)

    # Compute PRCC, Sobol S1, Spearman across Baseline HDT (12p), Zero-HDT (12p), and Pooled HDT (13p)
    gsa_rows = []
    # Pooled targets
    m_met = MET_ARMS.index("HRZE+MET")
    m_r750 = MET_ARMS.index("HRZE-R750+MET")
    m_r25 = MET_ARMS.index("HRZE-R25+MET")
    m_dual = MET_ARMS.index("HRZE-R750+MET+EMPA")
    X_13 = np.column_stack([hdt_pool, X_acc])
    names_13 = ["met_hdt_mult"] + CAL_PARAM_NAMES

    scenarios_gsa = [
        ("Baseline_HDT_1.0", X_acc, CAL_PARAM_NAMES, {
            "r750_minus_met_cure": raw_base[:, idx_r750, idx_cure] - raw_base[:, idx_met, idx_cure],
            "r750_minus_met_ddnb": raw_base[:, idx_r750, idx_ddnb] - raw_base[:, idx_met, idx_ddnb],
            "dual_minus_ins_ddnb": raw_base[:, idx_dual, idx_ddnb] - raw_base[:, idx_ins, idx_ddnb],
            "r25_minus_r750_ddnb": raw_base[:, idx_r25, idx_ddnb] - raw_base[:, idx_r750, idx_ddnb],
        }),
        ("Zero_HDT_0.0", X_acc, CAL_PARAM_NAMES, {
            "r750_minus_met_cure": raw_zero[:, idx_r750, idx_cure] - raw_zero[:, idx_met, idx_cure],
            "r750_minus_met_ddnb": raw_zero[:, idx_r750, idx_ddnb] - raw_zero[:, idx_met, idx_ddnb],
            "dual_minus_ins_ddnb": raw_zero[:, idx_dual, idx_ddnb] - raw_zero[:, idx_ins, idx_ddnb],
            "r25_minus_r750_ddnb": raw_zero[:, idx_r25, idx_ddnb] - raw_zero[:, idx_r750, idx_ddnb],
        }),
        ("Pooled_HDT_0_to_1", X_13, names_13, {
            "r750_minus_met_cure": raw_pool_met[:, m_r750, idx_cure] - raw_pool_met[:, m_met, idx_cure],
            "r750_minus_met_ddnb": raw_pool_met[:, m_r750, idx_ddnb] - raw_pool_met[:, m_met, idx_ddnb],
            "dual_minus_ins_ddnb": raw_pool_met[:, m_dual, idx_ddnb] - raw_base[:, idx_ins, idx_ddnb],
            "r25_minus_r750_ddnb": raw_pool_met[:, m_r25, idx_ddnb] - raw_pool_met[:, m_r750, idx_ddnb],
        }),
    ]
    for h_lbl, X_use, pnames, ymap in scenarios_gsa:
        for onm, yv in ymap.items():
            pr = compute_prcc(X_use, yv, pnames)
            s1 = compute_sobol_s1(X_use, yv, pnames)
            for j, pn in enumerate(pnames):
                rho = float(stats.spearmanr(X_use[:, j], yv).statistic)
                gsa_rows.append({
                    "hdt_scenario": h_lbl, "outcome": onm, "parameter": pn,
                    "spearman_rho": round(rho if not np.isnan(rho) else 0.0, 4),
                    "prcc": round(pr[pn], 4),
                    "sobol_S1": round(s1[pn], 4),
                })
    pd.DataFrame(gsa_rows).to_csv(f"{RES_DIR}/protocol_d_gsa_indices.csv", index=False)

    # Apply Parametric 95% UIs to BOTH protocol_a_primary.csv & protocol_a_zero_hdt.csv
    prim_df = _apply_parametric_uis(f"{RES_DIR}/protocol_a_primary.csv", deltas_base, f"{RES_DIR}/protocol_a_parametric_uis.csv")
    zhdt_df = _apply_parametric_uis(f"{RES_DIR}/protocol_a_zero_hdt.csv", deltas_zero, f"{RES_DIR}/protocol_a_zero_hdt_parametric_uis.csv")

    # Weekly curve bands
    coh_main = generate_tbdm_cohort(n=2000, seed=SEED, mode="primary")
    curve_bands = {}
    for a in ARM_ORDER:
        out = simulate_arm(coh_main, a, "trial_95", seed_offset=0, store_curves=True, param_overrides={"met_hdt_mult": 1.0})
        w = np.array(out.curves["weeks"])
        tcc = np.array(out.curves["tcc_inc"])
        se_t = 1.96 * np.sqrt(np.maximum(tcc * (1.0 - tcc) / 2000.0, 0.0))
        a1c = np.array(out.curves["hba1c_med"])
        sd_a = float(out.df["hba1c_wk24"].std()) / np.sqrt(2000.0) * 1.96
        curve_bands[a] = {
            "weeks": w.tolist(), "tcc": tcc.tolist(),
            "tcc_lo": np.clip(tcc - se_t, 0.0, 1.0).tolist(),
            "tcc_hi": np.clip(tcc + se_t, 0.0, 1.0).tolist(),
            "hba1c": a1c.tolist(), "hba1c_lo": (a1c - sd_a).tolist(), "hba1c_hi": (a1c + sd_a).tolist(),
        }

    cal_lhs_stats = {
        "n_candidates_screened": n_cand,
        "n_accepted": int(len(acc_idx)),
        "acceptance_rate_pct": round(acc_rate, 1),
        "n_evaluated": N_LHS,
        "nondm_target_band_pct": [round(ND_CAL_LO * 100, 1), round(ND_CAL_HI * 100, 1)],
        "nondm_acc_conv_median_pct": round(float(np.median(nd_conv_acc) * 100.0), 2),
        "nondm_acc_conv_min_pct": round(float(np.min(nd_conv_acc) * 100.0), 2),
        "nondm_acc_conv_max_pct": round(float(np.max(nd_conv_acc) * 100.0), 2),
        "bac_kill_mult_acc_range": [round(float(X_acc[:, 4].min()), 3), round(float(X_acc[:, 4].max()), 3)],
        "cav_kill_mult_acc_range": [round(float(X_acc[:, 11].min()), 3), round(float(X_acc[:, 11].max()), 3)],
    }

    bundle = {
        "version": MODEL_VERSION, "seed": SEED, "n_boot": 250, "n_lhs": N_LHS,
        "nondm_kill_scale": NONDM_KILL_SCALE,
        "arm_order": ARM_ORDER,
        "arm_labels": {k: v["label"] for k, v in ARM_SPECS.items()},
        "ddnb_weights": DDNB_WEIGHTS,
        "primary": prim_df.to_dict(orient="records"),
        "zero_hdt": zhdt_df.to_dict(orient="records"),
        "protocol_a_side_by_side": pd.read_csv(f"{RES_DIR}/protocol_a_side_by_side.csv").to_dict(orient="records"),
        "paired_a": pd.read_csv(f"{RES_DIR}/paired_differences_protocol_a.csv").to_dict(orient="records"),
        "paired_a_zero_hdt": pd.read_csv(f"{RES_DIR}/paired_differences_protocol_a_zero_hdt.csv").to_dict(orient="records"),
        "hdt_breakeven": pd.read_csv(f"{RES_DIR}/hdt_breakeven_sweep.csv").to_dict(orient="records"),
        "hdt_breakeven_summary": json.load(open(f"{RES_DIR}/hdt_breakeven_summary.json")),
        "hdt_derivation": pd.read_csv(f"{RES_DIR}/hdt_derivation_and_sources.csv").to_dict(orient="records"),
        "curve_bands": curve_bands,
        "calibration_targets_used": pd.read_csv(f"{RES_DIR}/calibration_targets_used.csv").to_dict(orient="records"),
        "calibration_checks": pd.read_csv(f"{RES_DIR}/calibration_checks.csv").to_dict(orient="records"),
        "external_validation": pd.read_csv(f"{RES_DIR}/external_validation_table.csv").to_dict(orient="records"),
        "failure_overprediction_decomp": pd.read_csv(f"{RES_DIR}/failure_overprediction_decomposition.csv").to_dict(orient="records"),
        "absolute_plausibility": pd.read_csv(f"{RES_DIR}/absolute_outcome_plausibility.csv").to_dict(orient="records"),
        "relapse_immune_sens": pd.read_csv(f"{RES_DIR}/relapse_immune_penalty_sensitivity.csv").to_dict(orient="records"),
        "subgroups": pd.read_csv(f"{RES_DIR}/protocol_b_subgroups.csv").to_dict(orient="records"),
        "subgroups_zero_hdt": pd.read_csv(f"{RES_DIR}/protocol_b_subgroups_zero_hdt.csv").to_dict(orient="records"),
        "protocol_b_side_by_side": pd.read_csv(f"{RES_DIR}/protocol_b_side_by_side.csv").to_dict(orient="records"),
        "paired_b": pd.read_csv(f"{RES_DIR}/paired_differences_protocol_b.csv").to_dict(orient="records"),
        "paired_b_zero_hdt": pd.read_csv(f"{RES_DIR}/paired_differences_protocol_b_zero_hdt.csv").to_dict(orient="records"),
        "ckd_subanalysis": pd.read_csv(f"{RES_DIR}/ckd_dm_renal_subanalysis.csv").to_dict(orient="records"),
        "ckd_subanalysis_zero_hdt": pd.read_csv(f"{RES_DIR}/ckd_dm_renal_subanalysis_zero_hdt.csv").to_dict(orient="records"),
        "mild_ceiling": pd.read_csv(f"{RES_DIR}/mild_dm_ceiling_check.csv").to_dict(orient="records"),
        "adherence": pd.read_csv(f"{RES_DIR}/protocol_c_adherence.csv").to_dict(orient="records"),
        "adherence_zero_hdt": pd.read_csv(f"{RES_DIR}/protocol_c_adherence_zero_hdt.csv").to_dict(orient="records"),
        "protocol_c_side_by_side": pd.read_csv(f"{RES_DIR}/protocol_c_side_by_side.csv").to_dict(orient="records"),
        "dili_decoupled": pd.read_csv(f"{RES_DIR}/protocol_c_dili_decoupled.csv").to_dict(orient="records"),
        "met_rif_oneway": pd.read_csv(f"{RES_DIR}/met_rif_oneway.csv").to_dict(orient="records"),
        "sita_sens": pd.read_csv(f"{RES_DIR}/sita_ddi_sensitivity.csv").to_dict(orient="records"),
        "mgit_sens": pd.read_csv(f"{RES_DIR}/mgit_conversion_sensitivity.csv").to_dict(orient="records"),
        "met_dose_sens": pd.read_csv(f"{RES_DIR}/met_dose_sensitivity.csv").to_dict(orient="records"),
        "met_dose_all_protocols": pd.read_csv(f"{RES_DIR}/met_dose_all_protocols.csv").to_dict(orient="records"),
        "met_dose_definition": pd.read_csv(f"{RES_DIR}/met_dose_definition.csv").to_dict(orient="records"),
        "ddnb_weight_sensitivity": pd.read_csv(f"{RES_DIR}/ddnb_weight_sensitivity.csv").to_dict(orient="records"),
        "ddnb_weight_sensitivity_zero_hdt": pd.read_csv(f"{RES_DIR}/ddnb_weight_sensitivity_zero_hdt.csv").to_dict(orient="records"),
        "ddnb_weight_sensitivity_side_by_side": pd.read_csv(f"{RES_DIR}/ddnb_weight_sensitivity_side_by_side.csv").to_dict(orient="records"),
        "ddnb_rank1": pd.read_csv(f"{RES_DIR}/ddnb_rank1_frequency.csv").to_dict(orient="records"),
        "ddnb_rank1_side_by_side": pd.read_csv(f"{RES_DIR}/ddnb_rank1_frequency_side_by_side.csv").to_dict(orient="records"),
        "ddnb_weight_sensitivity_no_rare": pd.read_csv(f"{RES_DIR}/ddnb_weight_sensitivity_no_rare.csv").to_dict(orient="records"),
        "ddnb_rank1_no_rare": pd.read_csv(f"{RES_DIR}/ddnb_rank1_frequency_no_rare.csv").to_dict(orient="records"),
        "cal_consistent_lhs": cal_lhs_rows,
        "cal_lhs_stats": cal_lhs_stats,
        "gsa_indices": gsa_rows,
        "reference_check": pd.read_csv(f"{RES_DIR}/reference_check.csv").to_dict(orient="records"),
        "unverified_claims": pd.read_csv(f"{RES_DIR}/unverified_claims.csv").to_dict(orient="records"),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    with open(f"{RES_DIR}/tbdm_q1_bundle.json", "w") as f:
        json.dump(bundle, f)

    print(f"DONE in {time.time()-t0:.1f}s | Calibration-consistent LHS N={N_LHS} complete.")


if __name__ == "__main__":
    main()
