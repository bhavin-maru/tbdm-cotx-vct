"""
Virtual HIV-negative adult TB + Type 2 Diabetes cohort generator (v2.2.0).
Includes a non-diabetic TB cohort mode ('nondm') used both to calibrate baseline
non-diabetic 8-week stable MGIT conversion (Study 31, PMID:33951360) and as the
reference comparator for held-out TB-DM vs. non-DM external validation contrasts.
"""

from dataclasses import dataclass
from typing import Dict
import numpy as np
import pandas as pd
from params import TB_DRUGS, SEED


@dataclass
class TBDMCohort:
    df: pd.DataFrame
    cl_ind: Dict[str, np.ndarray]
    vd_ind: Dict[str, np.ndarray]
    f_mult: Dict[str, np.ndarray]
    mic: Dict[str, np.ndarray]
    b0_fast: np.ndarray
    b0_slow: np.ndarray
    f_caseum_mod: np.ndarray
    base_immune: np.ndarray
    ltfu_flag: np.ndarray


def _clip_norm(rng: np.random.Generator, mean, sd, lo, hi, size):
    return np.clip(rng.normal(mean, sd, size), lo, hi)


def generate_tbdm_cohort(n: int = 2000, seed: int = SEED, mode: str = "primary") -> TBDMCohort:
    """
    Modes:
      - 'primary': Indian/global HIV-negative adult TB-DM cohort
      - 'nondm':   matched non-diabetic TB cohort (HbA1c 5.0-5.8%) for external validation only
      - 'hba1c_mild':  HbA1c 6.5-7.9%
      - 'hba1c_mod':   HbA1c 8.0-9.9%
      - 'hba1c_sev':   HbA1c >= 10.0%
      - 'cavitary':    100% cavitary, smear 2+/3+ (artifactual over-penalty noted in v2.2.0)
      - 'noncavitary': 0% cavitary, smear 0/1+
      - 'ckd_dm':      eGFR 45-60 mL/min/1.73m2 (Stage 3a CKD; conservative MET dose cap)
    """
    rng = np.random.default_rng(seed)

    age = _clip_norm(rng, 48.0, 10.5, 25.0, 75.0, n)
    female = rng.random(n) < 0.37
    weight = np.where(female, _clip_norm(rng, 55.5, 8.5, 38.0, 88.0, n), _clip_norm(rng, 62.0, 9.5, 42.0, 96.0, n))
    bmi = np.clip(weight / ((np.where(female, 1.56, 1.67)) ** 2), 16.0, 34.0)

    is_nondm = (mode == "nondm")
    if is_nondm:
        hba1c = _clip_norm(rng, 5.4, 0.25, 4.7, 5.9, n)
    elif mode == "hba1c_mild":
        hba1c = rng.uniform(6.5, 7.9, n)
    elif mode == "hba1c_mod":
        hba1c = rng.uniform(8.0, 9.9, n)
    elif mode == "hba1c_sev":
        hba1c = rng.uniform(10.0, 12.2, n)
    else:
        hba1c = np.clip(rng.gamma(shape=18.0, scale=0.49, size=n), 6.5, 12.5)

    fpg = np.clip(28.7 * hba1c - 46.7 + rng.normal(0.0, 18.0, n), 78.0 if is_nondm else 110.0, 380.0)

    if mode == "ckd_dm":
        egfr = rng.uniform(45.0, 60.0, n)
    else:
        egfr = np.clip(105.0 - 0.52 * np.maximum(age - 30.0, 0.0) + rng.normal(0.0, 16.0, n), 38.0, 130.0)

    base_alt_uln = np.clip(rng.lognormal(np.log(0.62), 0.35, n), 0.25, 2.2)
    slow_acetylator = rng.random(n) < 0.55

    if mode == "cavitary":
        cavitary = np.ones(n, dtype=bool)
        smear = rng.choice([2, 3], size=n, p=[0.48, 0.52])
    elif mode == "noncavitary":
        cavitary = np.zeros(n, dtype=bool)
        smear = rng.choice([0, 1], size=n, p=[0.60, 0.40])
    elif is_nondm:
        cavitary = rng.random(n) < 0.34
        smear = np.array([
            rng.choice([0, 1, 2, 3], p=[0.22, 0.20, 0.30, 0.28] if c else [0.62, 0.20, 0.12, 0.06])
            for c in cavitary
        ])
    else:
        p_cav = np.clip(0.42 + 0.04 * (hba1c - 7.0), 0.35, 0.72)
        cavitary = rng.random(n) < p_cav
        smear = np.array([
            rng.choice([0, 1, 2, 3], p=[0.18, 0.16, 0.31, 0.35] if c else [0.58, 0.20, 0.14, 0.08])
            for c in cavitary
        ])

    smear_base = np.array([4.1, 5.1, 6.0, 6.8])[smear]
    b_tot = np.clip(smear_base + rng.normal(0.0, 0.42, n) + cavitary * 0.48 + 0.09 * np.maximum(hba1c - 7.5, 0.0), 3.1, 8.5)
    slow_frac = np.where(cavitary, rng.uniform(0.26, 0.48, n), rng.uniform(0.06, 0.16, n))
    b_lin = 10.0 ** b_tot
    b0_fast = np.log10(np.maximum(b_lin * (1.0 - slow_frac), 10.0))
    b0_slow = np.log10(np.maximum(b_lin * slow_frac, 10.0))

    f_caseum_mod = np.where(
        cavitary,
        np.clip(rng.lognormal(np.log(0.75), 0.20, n), 0.38, 1.18),
        np.clip(rng.lognormal(np.log(1.30), 0.18, n), 0.85, 1.90),
    )

    base_immune = np.clip(rng.normal(0.058, 0.010, n), 0.025, 0.088)

    wt_cl = (weight / 60.0) ** 0.75
    wt_vd = (weight / 60.0) ** 1.0
    shared_abs = rng.normal(0.0, 0.12, n)

    cl_ind, vd_ind, f_mult, mic = {}, {}, {}, {}
    for code, spec in TB_DRUGS.items():
        if code == "INH":
            cl_typ = np.where(slow_acetylator, 10.5, 28.8)
            cl_ind[code] = np.clip(cl_typ * wt_cl * np.exp(rng.normal(0.0, spec.cl_cv, n)), 4.0, 75.0)
        elif code == "PZA":
            cl_ind[code] = np.clip(spec.cl_l_per_h * wt_cl * np.exp(rng.normal(0.0, spec.cl_cv, n)), 1.5, 12.0)
        elif code == "EMB":
            ren_mod = np.clip(0.35 + 0.65 * (egfr / 95.0), 0.45, 1.30)
            cl_ind[code] = np.clip(spec.cl_l_per_h * wt_cl * ren_mod * np.exp(rng.normal(0.0, spec.cl_cv, n)), 12.0, 85.0)
        else:
            cl_ind[code] = np.clip(spec.cl_l_per_h * wt_cl * np.exp(rng.normal(0.0, spec.cl_cv, n)), 6.0, 48.0)

        vd_ind[code] = np.clip(spec.vd_l * wt_vd * np.exp(rng.normal(0.0, spec.vd_cv, n)), 18.0, 420.0)
        f_mult[code] = np.clip(np.exp(shared_abs * 0.55 + rng.normal(0.0, spec.bioavail_cv, n)), 0.45, 1.75)
        mic[code] = spec.mic_median * np.exp(rng.normal(0.0, spec.mic_log_sd, n))

    ltfu_flag = rng.random(n) < 0.020

    df = pd.DataFrame({
        "patient_id": np.arange(n),
        "age": np.round(age, 1),
        "female": female,
        "weight_kg": np.round(weight, 1),
        "bmi": np.round(bmi, 1),
        "is_diabetic": (not is_nondm),
        "hba1c_base": np.round(hba1c, 2),
        "fpg_base": np.round(fpg, 1),
        "egfr": np.round(egfr, 1),
        "base_alt_uln": np.round(base_alt_uln, 2),
        "slow_acetylator": slow_acetylator,
        "cavitary": cavitary,
        "smear": smear,
        "b0_total_log10": np.round(b_tot, 3),
    })

    return TBDMCohort(
        df=df, cl_ind=cl_ind, vd_ind=vd_ind, f_mult=f_mult, mic=mic,
        b0_fast=b0_fast, b0_slow=b0_slow, f_caseum_mod=f_caseum_mod,
        base_immune=base_immune, ltfu_flag=ltfu_flag,
    )
