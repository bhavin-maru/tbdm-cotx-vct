# TB-DM-COTX v2.2.0: In-Silico Co-Treatment Optimization for Tuberculosis and Type 2 Diabetes

**Model Version:** 2.2.0 | **Random Seed:** `20261229` | **Uncertainty Reporting:** Finite-cohort bootstrap 95% uncertainty intervals (B: 250 replicates, sampling uncertainty only) alongside calibration-consistent 1,000-draw Latin Hypercube Sampling (LHS) parametric 95% intervals (P: 2.5th–97.5th percentiles). Every table and figure reports **Baseline HDT** (`met_hdt_mult = 1.0`, hypothesis-generating) and the **evidence-conservative Zero-HDT scenario** (`met_hdt_mult = 0.0`, added after v2.0.0 results) with equal prominence. All comparisons are formal and hypothesis-generating; no hypothesis-test p-values are computed on simulated patients.

## Executive Summary (Baseline HDT vs. Zero-HDT Side-by-Side)

Metformin lowers rifampicin (RIF) bioavailability by 24.0% (95% CI 7.83%–36.3%, Rossouw et al. 2026, PMID:42560062), dropping median Week-5 RIF AUC0-24 from 36.1 mg·h/L (`HRZE+INS`) to 27.5 mg·h/L (`HRZE+MET`, placing 56.8% below 30 mg·h/L). Escalating RIF to 750 mg/day restores exposure to 37.8 mg·h/L (`HRZE-R750+MET`) and 37.8 mg·h/L (`HRZE-R750+MET+EMPA`). However, the overall ranking between oral `HRZE-R750+MET+EMPA` and injectable `HRZE+INS` pivots directly on whether metformin exerts a direct mycobacterial host-directed effect (HDT):

| Regimen / Contrast | Baseline HDT (`met_hdt_mult = 1.0`, hypothesis-generating) | Zero-HDT (`met_hdt_mult = 0.0`, evidence-conservative) |
|---|---|---|
| `HRZE+INS` (reference) | Cure 81.15%, HbA1c<7% 68.8%, Hypo 14.5%, DDNB 82.58 | Cure 81.15%, HbA1c<7% 68.8%, Hypo 14.5%, DDNB 82.58 |
| `HRZE+MET` (600 mg RIF) | Cure 80.50%, HbA1c<7% 48.1%, DDNB 77.26 | Cure 71.80%, HbA1c<7% 48.1%, DDNB 72.48 |
| `HRZE-R750+MET` | Cure 83.60%, DDNB 78.74 (vs. MET: +1.48 pts) | Cure 76.90%, DDNB 75.06 (vs. MET: +2.58 pts) |
| `HRZE-R750+MET+EMPA` vs. `HRZE+INS` | Cure 85.80%, Hypo 2.2%, DDNB 84.42; paired diff **+1.84** (95% UI +0.74 to +2.93; **higher than**) | Cure 78.65%, Hypo 2.2%, DDNB 80.49; paired diff **-2.09** (95% UI -3.14 to -1.07; **lower than**) |
| Weight-sensitivity #1 frequency (18 schemes) | `HRZE-R750+MET+EMPA` 94.4% (`HRZE+INS` 5.6%) | `HRZE+INS` 88.9% (`HRZE-R750+MET+EMPA` 5.6%) |

Break-even sweep across `met_hdt_mult` [0.00, 0.25, 0.50, 0.75, 1.00] shows `HRZE-R750+MET+EMPA` reaches DDNB parity with `HRZE+INS` at `met_hdt_mult = 0.514` (effective slow-phase immune boost 0.0087 log10/d). Importantly, 750 mg RIF dose compensation (`HRZE-R750+MET` vs. `HRZE+MET`) improves 12-month TB cure and DDNB under **both** HDT scenarios (+3.1 pp under Baseline HDT and +5.1 pp under Zero-HDT), while reducing hypoglycemia 6.5-fold vs. insulin in Protocol A overall.

## 1. Summary of v2.1.0 to v2.2.0 Revisions (Change Log)

| Area | v2.2.0 Upgrade |
|---|---|
| 1. Two HDT Scenarios Side-by-Side | Reported Baseline HDT (met_hdt_mult = 1.0) and the evidence-conservative Zero-HDT scenario (0.0, added post-hoc after v2.0.0 results; removed prospective-trial and primary labels from Zero-HDT) side by side across Executive Summary, Protocols A, B, C, CKD Stage 3a, all 18 DDNB weight schemes, rank-1 frequencies, metformin dosing, and LHS. |
| 2. HDT Derivation & Break-Even Sweep | Re-derived hdt_immune_boost (0.015 log10/d vs 0.0) explicitly from PMID:29540054 (Lee 2018 cavitary subgroup aOR 10.80, overall P=0.60) and PMID:34849651 (METRIF RCT 8w MGIT 72.2% vs 85.8%, aHR 0.80; secondary cavity RR 0.42); added 5-anchor sweep [0, 0.25, 0.5, 0.75, 1.0] + exact parity figure (met_hdt_mult = 0.514). |
| 3. Calibration-Consistent LHS | Applied accept-reject filtering on mode='nondm' keeping the first 1,000 LHS vectors inside 63.4% +/- 2.0 pp (accepted 1189/3400, 35.0%); reported win share (%), median contrast, and 2.5th-97.5th percentiles under both HDT scenarios for Dual vs INS, R750+MET vs MET, and R25+MET vs R750+MET. |
| 4. Plausibility & Cavitary Suppression | Compiled absolute non-DM, DM, and cavitary vs non-cavitary 12-mo cure & relapse benchmarks against Study 31, Romanowski 2019, Hamilton 2008, PredictTB, OFLOTUB, and Study 28. Retained cav_kill un-retuned to protect validation separation, marked cavitary stratum NON_INTERPRETABLE_FOR_RANKING, and removed all cavitary ranking claims. |
| 5. Validation Overhaul & Split Fig 3 | Grouped external_validation_table.csv by Model_Output_ID (8 distinct model outputs across 9 comparisons; prevented double-counting M6); implemented exact Breslow Cox PH HR (HR vs HR), RR vs RR, and OR vs OR; reported per-study CI overlap pass/fail against pooled meta estimates (eliminating widest-range pooling phrasing); decomposed 2.53 failure OR over-prediction; split Fig 3 into ratios (log, Fig 3A) and percentages (linear, Fig 3B). |
| 6. Formal Metformin Dose Regimes | Defined 'Primary Mixed (500-1000 mg BID)' exact mixture (1.75% eGFR<60 CKD capped at 500 mg BID vs 98.25% eGFR>=60 anchored to 500 mg BID PK DDI and pooled 500-1000 mg BID glycemic drops) and ran full Protocols A, B, and C at fixed 500 mg BID and 1,000 mg BID (CKD capped at 500 mg BID) under both HDT scenarios. |
| 7. Citations & Definition Audit | Corrected author labels (PMID:28570924 = Monami 2017; PMID:38771475 = Wanner 2024); replaced weak PMID:29110647 with direct glimepiride/SU sources (Nauck 2009 LEAD-2, Ridderstrale 2014, GRADE 2022, CAROLINA 2019, Schopman 2014); disaggregated hypoglycemia anchors strictly by biochemical cutoff (<3.1 mmol/L, <=54 mg/dL, <=3.9 mmol/L, severe); added claim values, table/page locations, outcome definitions, and unverified_claims.csv. |
| 8. Text & Clarity Fixes | Corrected garbled executive summary wording, enforced hypothesis-generating terminology for simulated outputs without inferential phrasing, fixed decoupled-DILI text to report exact DDNB at 85% adherence (80.33 vs 79.81 at 100% under Baseline HDT: a small uptick remains), and removed trailing blank pages. |

## 2. Calibration, Definition-Split Checks, Plausibility, and External Validation

### 2.1 Pharmacokinetic Calibration and Population Extrapolation
Pharmacokinetic exposure targets and metformin DDI magnitudes derive from Rossouw et al. (2026; PMID:42560062), an HIV-positive, non-diabetic cohort (N = 78; 43 receiving metformin 500 mg BID). Extrapolating these reductions (-24.0% RIF bioavailability [95% CI 7.83%–36.3%]; -15.6% INH bioavailability [95% CI 4.45%–26.4%]) to HIV-negative adults with T2DM is an explicit modeling assumption. Baseline pre-autoinduction RIF CL/F is 13.1 L/h; by Week 5 hepatic autoinduction (1.18x) yields effective CL/F = 15.46 L/h (vs. Table 3 published 15.8 L/h [13.5–18.7]), with `cl_cv = 0.422` matching Table 2 RIF, NAT2-stratified INH, and unrefitted WHO vs. SA 4-FDC PZA exposures (Figure 1). Bacterial kill scalar `NONDM_KILL_SCALE = 0.835` was calibrated strictly on `mode = 'nondm'` (N = 2,000) to match Study 31 control 8-week stable MGIT conversion (`63.4%`, PMID:33951360).

| Calibration Target | Simulated (IQR) | Published Target | Ratio | Rel. Err (%) | Sim CV / Obs CV (%) | Source |
|---|---|---|---|---|---|---|
| RIF 600 mg (no MET) | 37.55 (27.4–50.6) | 35.90 mg*h/L | 1.046 | +4.6% | 45.4 / 49.8 | PMID:42560062 |
| RIF 600 mg (+ MET) | 28.55 (20.9–38.6) | 27.10 mg*h/L | 1.054 | +5.3% | 45.4 / 60.4 | PMID:42560062 |
| INH 300 mg pooled (no MET) | 18.56 (11.2–30.3) | 18.20 mg*h/L | 1.020 | +2.0% | 56.6 / - | PMID:42560062 |
| INH 300 mg pooled (+ MET) | 15.68 (9.4–25.6) | 15.60 mg*h/L | 1.005 | +0.5% | 56.6 / - | PMID:42560062 |
| INH Fast/Int NAT2 (no MET) | 10.64 (8.7–13.1) | 11.00 mg*h/L | 0.967 | -3.3% | 30.2 / 28.7 | PMID:42560062 |
| INH Fast/Int NAT2 (+ MET) | 8.99 (7.4–11.1) | 9.43 mg*h/L | 0.953 | -4.7% | 30.2 / 30.1 | PMID:42560062 |
| INH Slow NAT2 (no MET) | 29.23 (23.6–36.4) | 30.10 mg*h/L | 0.971 | -2.9% | 32.1 / 28.6 | PMID:42560062 |
| INH Slow NAT2 (+ MET) | 24.69 (19.9–30.7) | 25.80 mg*h/L | 0.957 | -4.3% | 32.1 / 29.5 | PMID:42560062 |
| PZA 1200-1500 mg (no MET) | 368.36 (302.8–443.8) | 419.00 mg*h/L | 0.879 | -12.1% | 28.4 / 31.7 | PMID:42560062 |
| PZA 1200-1500 mg (+ MET) | 368.36 (302.8–443.8) | 370.00 mg*h/L | 0.996 | -0.4% | 28.4 / 36.4 | PMID:42560062 |
| Non-DM 8-wk stable MGIT conv | 63.35 (61.7–65.3) | 63.40 % | 0.999 | -0.1% | - / - | PMID:33951360 |

![Figure 1](figures/fig01_pk_calibration.png)

*Figure 1. Fitted calibration ratios across Week-5 directly observed RIF, pooled/NAT2-stratified INH, unrefitted WHO-vs-4FDC PZA AUCs (PMID:42560062, error bars: IQR), and Study 31 non-DM 8-week stable MGIT conversion (`NONDM_KILL_SCALE = 0.835`, PMID:33951360, 95% finite-cohort bootstrap UI).*

### 2.2 Definition-Split Internal Calibration Checks
Parameter-anchored endpoints (euDKA, insulin and glimepiride hypoglycemia, DM/non-DM RIF ratio) are checked strictly as internal calibration and excluded from external validation. Critically, hypoglycemia benchmarks across thresholds (`<3.1 mmol/L`, `<=54 mg/dL`, `<=3.9 mmol/L`, and severe events) measure clinically distinct phenomena and are reported strictly per definition rather than pooled into a single range (Figure 2). Glimepiride checks use direct sulfonylurea/glimepiride studies (Schopman 2014 PMID:24030920; Nauck 2009 LEAD-2 PMID:18931095; Ridderstrale 2014 PMID:24948511; GRADE 2022 PMID:36129996; CAROLINA PMID:31536101), while SGLT2i euDKA cites Monami 2017 (PMID:28570924) and Wanner 2024 (PMID:38771475). MALA recorded 0/2,000 events over 6 months and remains purely a structural safety penalty.

| Check Endpoint | Biochemical / Clinical Definition | Pred (95% Boot UI) | Obs (Range) | Source |
|---|---|---|---|---|
| SGLT2i euglycemic DKA 6-month incidence (%) | Acute-stress T2D 6-mo SGLT2i ketoacidosis input (vs Wanner 2024 T2D background 0.10/100 py [0.05-0.17]; Monami 2017 class MH-OR 1.14 [0.45-2.88]) | 0.35 (0.10–0.60) | 0.30 (0.10–0.60) | Monami et al. 2017 (PMID:28570924); Wanner et al. 2024 (PMID:38771475) |
| Basal insulin 24-week hypoglycemia calibration anchor (%) | Calibrated 24w mid-input between Level 2 (<=54 mg/dL: Saboo 2025 3.86%) and confirmed <3.1 mmol/L or severe (Pan 2016 28.4%); see definition-split rows below | 14.55 (12.96–16.10) | 15.50 (3.86–28.40) | Pan et al. 2016 (PMID:27098525); Saboo et al. 2025 (PMID:39927997); Ritzel et al. 2015 (PMID:25929311); Riddle et al. 2003 (PMID:14578243) |
| Basal insulin confirmed hypoglycemia (<3.1 mmol/L, 26w %) | Confirmed plasma glucose <3.1 mmol/L or severe over 26 weeks (IGlar OD + MET, n=278, Pan 2016 Table 2) | 14.55 (12.96–16.10) | 28.40 (23.10–33.70) | Pan et al. 2016 (PMID:27098525) |
| Basal insulin Level 2 hypoglycemia (<=54 mg/dL, 24w %) | Level 2 hypoglycemia blood glucose <=54 mg/dL (<=3.0 mmol/L) over 24 weeks (ABEX Phase 4 Indian IGlar, n=259, 10/259) | 14.55 (12.96–16.10) | 3.86 (1.87–6.98) | Saboo et al. 2025 (PMID:39927997) |
| Basal insulin severe hypoglycemia (6m-5y %) | Severe hypoglycemia requiring assistance over 6 months: 0.7% (Pan 2016 n=278), 2.6% (Ritzel 2015 Gla-100 n=1,249); GRADE 5y 1.3% (PMID:36129996) | 14.55 (12.96–16.10) | 2.60 (0.70–2.60) | Ritzel et al. 2015 (PMID:25929311); Pan et al. 2016 (PMID:27098525); GRADE 2022 (PMID:36129996) |
| Glimepiride hypoglycemia calibration anchor (<=3.1 mmol/L, %) | Pooled sulfonylurea glucose <=3.1 mmol/L in RCTs (Schopman 2014 meta-analysis, 10.1% [7.3-13.8%]); direct GLIM 4 mg + MET 26w <3.1 mmol/L = 17% (LEAD-2) | 9.10 (7.95–10.32) | 10.10 (7.30–13.80) | Schopman et al. 2014 (PMID:24030920); Nauck et al. 2009 LEAD-2 (PMID:18931095) |
| Glimepiride confirmed hypoglycemia (<=3.9 mmol/L, 104w %) | Confirmed AE (<=3.9 mmol/L or requiring assistance) over 104 weeks (glimepiride 1-4 mg + MET, 189/780, EMPA-REG H2H-SU) | 9.10 (7.95–10.32) | 24.00 (21.10–27.10) | Ridderstrale et al. 2014 (PMID:24948511) |
| Glimepiride severe hypoglycemia (0.8%-2.2% across durations) | Severe hypoglycemia: SU meta-analysis 0.8% (Schopman 2014); 5-yr GRADE adjudicated severe GLIM 2.2% (PMID:36129996) | 9.10 (7.95–10.32) | 2.20 (0.80–2.20) | Schopman et al. 2014 (PMID:24030920); GRADE 2022 (PMID:36129996) |
| RIF AUC Ratio (DM vs non-DM; structural weight-clearance scaling) | Rifampicin AUC0-24 comparison DM vs non-DM (Metwally 2022 SMD -0.02 [95% CI -0.34 to 0.30], p=0.90; approximate ratio bounds [0.85-1.15]) | 1.01 (0.95–1.07) | 0.99 (0.85–1.15) | Metwally et al. 2022 (PMID:35144181) |
| MALA (MET, 6-mo events in N=2,000) | Lactic acidosis incidence rate (0 simulated events / 2,000 over 6 mo) | 0 / 2,000 (6 mo) | 6.50 (3.00–10.00) | Inzucchi et al. 2014 (PMID:25536258) |

![Figure 2](figures/fig02_calibration_checks.png)

*Figure 2. Internal calibration checks disaggregated strictly by biochemical outcome definition (log-log scale; 95% finite-cohort bootstrap UIs; MALA omitted owing to zero simulated events).*

### 2.3 Deduplicated Held-Out External Validation and Failure Decomposition
External validation maps **8 distinct simulated outputs (`M1–M8`)** to **9 held-out published comparators** without refitting any parameter after inspecting outcomes. Where two studies evaluate the same simulated endpoint (`M6_Failure_OR` against Delgado-Sanchez 2015 national registry aOR 1.34 [1.11–1.61] and Gautam 2021 South Asia pooled OR 1.65 [1.12–2.44]), both share `Model_Output_ID = M6_Failure_OR` so M6 is counted once rather than twice. Each comparator uses the exact matching effect metric: logistic OR for ORs, Breslow Cox proportional-hazards HR for HRs (`M2`, `M7`), Risk Ratio for RRs (`M3`, `M5`, `M8`), and absolute proportion for DM 2-month conversion (`M4`). Ratio comparisons appear on a log axis in Figure 3A and linear percentage comparisons appear in Figure 3B.

| Model ID | Domain & Comparator Type | Stat | Pred (95% Boot UI) | Published (95% CI) | Pt in CI | CI Overlap | Source |
|---|---|---|---|---|---|---|---|
| M1_Relapse_OR | Relapse: Pooled random-effects meta-analysis | OR | 2.36 (1.86–3.01) | 1.64 (1.29–2.08) | No | Pass | Huangfu et al. 2019 (PMID:31439109) |
| M2_Relapse_HR | Relapse: Single prospective cohort (Cox aHR) | HR | 2.27 (1.90–2.87) | 1.86 (1.09–3.10) | Yes | Pass | Perez-Navarro et al. 2017 (PMID:28237037) |
| M3_Relapse_RR | Relapse: Pooled random-effects meta-analysis (5 studies) | RR | 2.19 (1.82–2.74) | 3.89 (2.43–6.23) | No | Pass | Baker et al. 2011 (PMID:21722362) |
| M4_DM_2mo_Conv_Pct | 2mo_Conv: Single registry cohort (15/30 pre-TDM; Wilson 95% CI) | Pct | 43.15 (41.00–45.18) | 50.00 (33.20–66.80) | Yes | Pass | Alkabab et al. 2017 (PMID:28166721) |
| M5_2mo_Pos_RR | 2mo_Pos: Single prospective cohort (RR) | RR | 1.55 (1.45–1.65) | 2.01 (1.30–3.10) | Yes | Pass | Perez-Navarro et al. 2017 (PMID:28237037) |
| M6_Failure_OR | Failure: National TB registry (adjusted OR; N=118,701) | OR | 2.53 (1.97–3.18) | 1.34 (1.11–1.61) | No | Fail | Delgado-Sanchez et al. 2015 (PMID:26075393) |
| M6_Failure_OR [grouped M6] | Failure: Pooled fixed-effect South Asia meta-analysis (5 studies; abstract 1.7 [1.1-2.4]) | OR | 2.53 (1.97–3.18) | 1.65 (1.12–2.44) | No | Pass | Gautam et al. 2021 (PMID:33483542) |
| M7_Failure_HR | Failure: Single prospective cohort (Cox aHR) | HR | 2.41 (1.97–2.99) | 2.04 (1.07–3.80) | Yes | Pass | Perez-Navarro et al. 2017 (PMID:28237037) |
| M8_Fail_TBDeath_RR | FailDeath: Pooled random-effects meta-analysis (12 studies) | RR | 2.07 (1.77–2.57) | 1.69 (1.36–2.12) | Yes | Pass | Baker et al. 2011 (PMID:21722362) |

![Figure 3A](figures/fig03a_validation_ratios.png)

*Figure 3A. Held-out external validation for relative effect sizes (OR, exact Breslow Cox PH HR, and RR on log-log axes; 8 ratio comparisons across 7 ratio outputs, with `M6_Failure_OR` explicitly grouped).*

![Figure 3B](figures/fig03b_validation_percentages.png)

*Figure 3B. Held-out external validation and absolute plausibility benchmarks on a linear percentage axis (non-DM calibration target labeled distinctly from held-out DM 2-month conversion, non-DM cure/relapse, and cavitary strata).*

Across pooled systematic reviews, simulated relapse OR (2.36 [95% UI 1.86–3.01]) exceeds Huangfu et al. 2019 (pooled OR 1.64 [1.29–2.08]; CI overlap: Fail) while overlapping Baker et al. 2011 (pooled RR 2.19 vs. 3.89 [2.43–6.23]; CI overlap: Pass) and Perez-Navarro et al. 2017 (Cox HR 2.27 vs. aHR 1.86 [1.09–3.10]; Pass). Similarly, simulated composite failure OR (2.53 [1.97–3.18]) consistently exceeds Delgado-Sanchez 2015 (aOR 1.34 [1.11–1.61]; Fail) and Gautam 2021 (pooled OR 1.65 [1.12–2.44]; Fail), whereas its matching Cox PH HR (2.41 [1.97–2.99]) overlaps Perez-Navarro 2017 (aHR 2.04 [1.07–3.80]; Pass). Decomposition shows why: composite `micro_fail` combines low non-DM persistent positivity (4.10% vs. DM 10.15%, on-treatment OR 2.63) with hyperglycemia-driven post-treatment relapse (DM 12.30% vs. non-DM 5.60%, OR 2.36), multiplying absolute odds ratios relative to programmatic TB registries where end-of-treatment failure omits late post-treatment relapse. Attenuating `hba1c_imm_pen_mult` from 1.00 to 0.50 without refitting reduces relapse OR from 2.36 to 1.88 (Figure 4).

![Figure 4](figures/fig04_relapse_immune_sensitivity.png)

*Figure 4. Post-hoc sensitivity of simulated DM-versus-non-DM TB relapse odds ratio to `hba1c_imm_pen_mult` without model refitting, against Huangfu et al. (2019), Perez-Navarro et al. (2017), and Baker et al. (2011).*

### 2.4 Absolute Outcome Plausibility (Non-DM, DM, and Cavitary Strata)
| Cohort / Stratum | N | Role | 8-wk Conv (%) | 12-mo Cure (%) | 12-mo Relapse (%) | Published Comparator | Source |
|---|---|---|---|---|---|---|---|
| Non-DM Overall (HRZE) | 2000 | 8w Conv=Calibration | Cure & Relapse=Validation | 63.4 (61.2-65.5) | 89.0 (87.6-90.3) | 5.6 (4.5-6.5) | 8w Conv 63.4% (cal); 12m Cure 85.4%/90.4% (Study 31), 82.8% (OFLOTUB); Relapse 5.6% (Romanowski), 5.1% (Study 22) | PMID:33951360; 30420407; 18713505; 25337748 |
| DM Overall (HRZE+INS) | 2000 | External Validation (all absolute DM rates held out) | 43.1 (40.7-45.0) | 81.2 (79.4-82.7) | 12.3 (11.2-13.8) | 8w Conv 50.0% (Alkabab), 62.8% no-MET (Lee); Relapse OR 1.64 (Huangfu) / HR 1.86 | PMID:28166721; 29540054; 31439109; 28237037 |
| DM Overall (HRZE+MET, Baseline HDT=1.0) | 2000 | Sensitivity / Hypothesis-Generating | 41.7 (39.7-44.0) | 80.5 (78.9-82.2) | 12.6 (10.9-14.1) | 8w Conv 67.7% MET DM (Lee 2018), 72.2% non-DM METRIF | PMID:29540054; 34849651 |
| DM Overall (HRZE+MET, Zero-HDT=0.0) | 2000 | Evidence-Conservative Scenario | 38.5 (36.4-40.5) | 71.8 (69.8-73.7) | 20.6 (18.8-22.0) | METRIF primary aHR 0.80 (no hastened clearance); lower cure reflects -24% RIF AUC uncompensated | PMID:34849651; 42560062 |
| Non-DM Non-Cavitary (HRZE) | 1316 | External Plausibility Check | 88.2 (86.7-89.8) | 94.3 (93.1-95.4) | 0.8 (0.3-1.2) | Never-cavitary relapse 2.5% (Hamilton 2008); PredictTB less-extensive 1.5% | PMID:18713505; 41499522 |
| Non-DM Cavitary (HRZE) | 684 | External Plausibility Check (CAV_KILL miscalibration visible) | 15.5 (13.1-18.5) | 78.7 (75.4-81.1) | 14.9 (12.1-17.4) | Relapse 7.6% resolved / 17.3% persistent cavity (Hamilton 2008); 10% cavity+2m smear+ (Romanowski 2019); Study 28 76%-cav 8w conv 54.9% | PMID:18713505; 30420407; 19406981 |
| DM Non-Cavitary (HRZE+INS) | 1021 | Held-out Stratum | 79.5 (77.1-81.7) | 93.4 (92.1-95.0) | 1.0 (0.4-1.6) | PredictTB less-extensive 1.5% (non-DM ref) | PMID:41499522 |
| DM Cavitary (HRZE+INS) [NON-INTERPRETABLE FOR RANKING] | 979 | Non-Interpretable for Ranking (not retuned to avoid circular validation) | 5.2 (3.9-6.6) | 68.3 (66.1-70.9) | 24.1 (21.1-26.5) | Baseline DM cavitary 12m cure (~55.9% Protocol B) far below standard HRZE benchmarks (PredictTB cav 3.2% unfav; Study 22 EOT persistent cavity 17.3% relapse) | PMID:18713505; 41499522; 19406981 |

## 3. Protocol A Side-by-Side Results, HDT Derivation, and Break-Even Sweep

Figure 5 and Figure 6 summarize Week-5 RIF exposure compensation when increasing rifampicin to 750 mg or 25 mg/kg alongside metformin. Table 1 reports all 9 Protocol A regimens under **both Baseline HDT (1.0) and Zero-HDT (0.0) side by side**, displaying finite-cohort bootstrap 95% UIs (`B`) and calibration-consistent LHS parametric 95% UIs (`P`, Figure 7 and Figure 8).

![Figure 5](figures/fig05_rif_compensation.png)

*Figure 5. Median Week-5 rifampicin AUC0-24 (error bars: IQR) illustrating metformin-mediated exposure reduction and compensation via 750 mg or 25 mg/kg rifampicin.*

![Figure 6](figures/fig06_subtherapeutic_rif.png)

*Figure 6. Proportion of TB-DM patients with subtherapeutic Week-5 rifampicin exposure (< 30 mg·h/L; error bars: 95% CI).*

| Arm | RIF AUC | Cure % (Base HDT) | Cure % (Zero-HDT) | HbA1c <7% (%) | DDNB (Base HDT) | DDNB (Zero-HDT) |
|---|---|---|---|---|---|---|
| INS | 36.1 | 81.2 (B:79.6–82.6; P:70.6–88.6) | 81.2 (B:79.5–83.0; P:70.6–88.6) | 68.8 (B:66.8–70.8; P:36.8–95.8) | 82.6 (B:81.6–83.5; P:72.7–87.2) | 82.6 (B:81.5–83.7; P:72.7–87.2) |
| MET | 27.5 | 80.5 (B:78.8–82.3; P:69.5–87.5) | 71.8 (B:69.7–73.8; P:61.3–78.8) | 48.1 (B:45.7–50.3; P:38.6–59.6) | 77.3 (B:75.8–78.4; P:69.6–83.1) | 72.5 (B:71.1–73.8; P:64.6–78.1) |
| R750+MET | 37.8 | 83.6 (B:82.2–85.1; P:73.1–90.1) | 76.9 (B:74.9–78.9; P:66.4–84.9) | 48.1 (B:45.9–50.2; P:38.6–59.6) | 78.7 (B:77.5–79.8; P:71.3–84.3) | 75.1 (B:73.6–76.4; P:67.6–81.1) |
| R25+MET | 114.8 | 90.7 (B:89.2–91.9; P:84.2–94.7) | 89.5 (B:87.9–90.6; P:79.9–94.5) | 48.1 (B:46.1–50.1; P:38.6–59.6) | 80.5 (B:79.4–81.6; P:74.1–85.8) | 79.8 (B:78.6–81.0; P:72.5–85.4) |
| R750+MET+EMPA | 37.8 | 85.8 (B:84.4–87.3; P:76.3–91.3) | 78.6 (B:76.9–80.5; P:67.7–85.7) | 70.2 (B:68.3–72.3; P:49.6–86.6) | 84.4 (B:83.4–85.5; P:75.6–88.6) | 80.5 (B:79.4–81.7; P:71.4–85.6) |
| EMPA | 36.1 | 79.8 (B:78.0–81.2; P:68.8–87.8) | 79.8 (B:78.0–81.5; P:68.8–87.8) | 41.4 (B:39.1–43.5; P:33.4–49.5) | 74.7 (B:73.4–75.9; P:66.0–79.6) | 74.7 (B:73.2–76.0; P:66.0–79.6) |
| DAPA | 36.1 | 79.4 (B:77.8–81.1; P:68.4–87.4) | 79.4 (B:77.9–81.6; P:68.4–87.4) | 37.4 (B:35.5–39.5; P:31.4–44.4) | 72.8 (B:71.6–74.0; P:64.8–77.9) | 72.8 (B:71.4–73.9; P:64.8–77.9) |
| SITA | 36.1 | 79.8 (B:78.2–81.8; P:68.3–87.4) | 79.8 (B:78.1–81.6; P:68.3–87.4) | 34.8 (B:32.5–36.8; P:28.8–40.3) | 72.0 (B:70.3–73.4; P:64.2–76.9) | 72.0 (B:70.6–73.2; P:64.2–76.9) |
| GLIM | 36.1 | 79.0 (B:77.2–80.9; P:68.0–86.9) | 79.0 (B:77.2–80.8; P:68.0–86.9) | 38.0 (B:35.8–39.7; P:32.0–45.5) | 71.5 (B:70.1–72.8; P:63.6–76.6) | 71.5 (B:70.0–72.7; P:63.6–76.6) |

*Note: B = 250 finite-cohort bootstrap replicates (sampling uncertainty only); P = 1,000 calibration-consistent LHS parametric 2.5th–97.5th percentiles.*

![Figure 7](figures/fig07_dual_disease_frontier.png)

*Figure 7. Dual-disease efficacy frontier under Baseline HDT (`met_hdt_mult = 1.0`) plotting 12-month TB cure against Week-24 HbA1c < 7.0% (bubble area: serious AEs; error bars: finite-cohort 95% bootstrap UIs).*

![Figure 8](figures/fig08_zero_hdt_comparison.png)

*Figure 8. Side-by-side comparison of mean DDNB under Baseline HDT (`met_hdt_mult = 1.0`) versus the evidence-conservative Zero-HDT scenario (`met_hdt_mult = 0.0`; error bars: 95% finite-cohort bootstrap UIs).*

### 3.1 Mathematical HDT Derivation and Break-Even Analysis
**Zero-HDT derivation (`met_hdt_mult = 0.0`, `hdt_immune_boost = 0.0 log10/d`):** Supported primarily by the Phase 2B METRIF RCT (Padmapriydarsini et al., 2022; PMID:34849651, N = 322), where adjunct metformin yielded 8-week MGIT conversion of 72.22% (104/144) vs. 85.81% (127/148; P = 0.0043; Cox aHR 0.80 [0.624–1.019], median 42 vs. 41 d), corroborated by overall TB-DM results in Lee et al. (2018; PMID:29540054; 67.7% vs. 62.8%, P = 0.60; 1-yr recurrence OR 1.92). **Baseline HDT derivation (`met_hdt_mult = 1.0`, `0.015 log10/d` [`0.017` in dual]):** Motivated by secondary/observational endpoints showing cavitary conversion benefit in Lee et al. 2018 (n = 39 cavitary; aOR 10.80 [1.22–95.63, P = 0.03], recurrence OR 0.73) and lower 8-week persistent X-ray cavities in METRIF (5.3% vs. 12.9%, RR 0.42 [0.18–0.96, P = 0.041]; lower CRP/a2M/Hp). Mean DM host kill = 0.058 * 0.48 * 0.88 = 0.0245 log10/d; +0.015 log10/d increases slow-state clearance by 0.015*0.35 = 0.00525 log10/d (~0.88 log10 cumulative over 168d), adding +8.7 pp cure on fixed RIF AUC (80.5% vs 71.8%) so baseline MET+600mg RIF (~27.5 mg·h/L) nearly offsets the -24% RIF PK loss vs INS (80.5% vs 81.15%). Sweeping `met_hdt_mult` across [0.00, 0.25, 0.50, 0.75, 1.00] establishes exact DDNB parity between `HRZE-R750+MET+EMPA` and `HRZE+INS` (82.58 pts) at `met_hdt_mult = 0.514` (Figure 9). Above this threshold dual oral therapy numerically leads `HRZE+INS` (`comparable to` at 0.50–0.75, exceeding at 1.00); below it insulin holds the higher DDNB.

| met_hdt_mult | Effective Boost (log10/d) | Regimen | 12-mo Cure (%) | DDNB (pts) | Diff vs. INS (95% UI) | Rule |
|---|---|---|---|---|---|---|
| 0.00 | 0.0000 | R750+MET+EMPA | 78.7% | 80.49 | -2.09 (-3.21 to -1.02) | lower than |
| 0.00 | 0.0000 | MET | 71.8% | 72.48 | -10.10 (-11.58 to -8.99) | lower than |
| 0.00 | 0.0000 | R750+MET | 76.9% | 75.06 | -7.52 (-8.87 to -6.21) | lower than |
| 0.25 | 0.0043 | R750+MET+EMPA | 80.0% | 81.26 | -1.32 (-2.27 to -0.21) | lower than |
| 0.25 | 0.0037 | MET | 74.0% | 73.72 | -8.86 (-10.00 to -7.91) | lower than |
| 0.25 | 0.0037 | R750+MET | 78.8% | 76.10 | -6.48 (-7.76 to -5.46) | lower than |
| 0.50 | 0.0085 | R750+MET+EMPA | 82.3% | 82.50 | -0.08 (-0.96 to +0.84) | comparable to |
| 0.50 | 0.0075 | MET | 76.0% | 74.82 | -7.76 (-8.85 to -6.63) | lower than |
| 0.50 | 0.0075 | R750+MET | 80.3% | 76.93 | -5.65 (-6.53 to -4.60) | lower than |
| 0.75 | 0.0127 | R750+MET+EMPA | 84.1% | 83.49 | +0.91 (-0.20 to +2.09) | comparable to |
| 0.75 | 0.0112 | MET | 78.5% | 76.14 | -6.44 (-7.73 to -5.44) | lower than |
| 0.75 | 0.0112 | R750+MET | 81.8% | 77.78 | -4.80 (-5.67 to -3.69) | lower than |
| 1.00 | 0.0170 | R750+MET+EMPA | 85.8% | 84.42 | +1.84 (+0.57 to +3.02) | higher than |
| 1.00 | 0.0150 | MET | 80.5% | 77.26 | -5.32 (-6.27 to -4.14) | lower than |
| 1.00 | 0.0150 | R750+MET | 83.6% | 78.74 | -3.84 (-4.99 to -2.79) | lower than |

![Figure 9](figures/fig09_hdt_breakeven.png)

*Figure 9. Host-directed therapy break-even curve sweeping `met_hdt_mult` from 0.00 to 1.00, identifying exact DDNB parity between `HRZE-R750+MET+EMPA` and `HRZE+INS` at `met_hdt_mult = 0.514` (error bars: 95% finite-cohort bootstrap UIs).*

Temporal HbA1c trajectories, cumulative sputum conversion, adverse-event decomposition, and the efficacy–hepatotoxicity trade-off across escalating rifampicin doses appear in Figures 10–13 (sitagliptin neutral DDI sensitivity at `rif_auc_ratio = 1.00` [PMID:20690781] vs. 0.85 yields HbA1c <7% 34.9% vs. 33.4%).

![Figure 10](figures/fig10_hba1c_trajectory.png)

*Figure 10. Longitudinal median HbA1c trajectories across 24 weeks of co-treatment and 28 weeks of follow-up (shaded bands: 95% uncertainty bands).*

![Figure 11](figures/fig11_culture_conversion.png)

*Figure 11. Cumulative sputum culture conversion during 24 weeks of TB chemotherapy under Baseline HDT (shaded bands: 95% uncertainty bands).*

![Figure 12](figures/fig12_safety_decomposition.png)

*Figure 12. 24-week cumulative adverse-event decomposition across all nine co-treatment regimens (DILI, hypoglycemia, euDKA, MALA, GI intolerance).*

![Figure 13](figures/fig13_rif_dose_tradeoff.png)

*Figure 13. Efficacy–hepatotoxicity trade-off between 12-month TB cure and 24-week DILI across metformin regimens with 600 mg, 750 mg, and 25 mg/kg rifampicin (error bars: 95% finite-cohort bootstrap UIs).*

## 4. Stratified Subpopulations (Protocol B) and Stage 3a CKD Analysis

**Explicit Cavitary Stratum Non-Interpretability Statement (NON_INTERPRETABLE_FOR_RANKING):** In the cavitary TB-DM stratum (`protocol_b_subgroups`), simulated 12-month cure on `HRZE+INS` is 55.9% (8-week conversion 0.9%) vs. 91.6% on `HRZE-R25+MET`, substantially under-predicting published standard-HRZE cavitary outcomes (Hamilton et al. 2008 PMID:18713505 EOT-resolved cavity relapse 7.6%, persistent EOT cavity 17.3%; Romanowski et al. 2019 PMID:30420407 10% relapse in cavity+2m-smear+; PredictTB PMID:41499522 3.2% unfavorable in extensive cavitary disease; Study 28 PMID:19406981 54.9% 8w conversion in 76%-cavitary cohort). Consistent with non-circular validation principles, `cav_kill` was not retuned to external outcomes; instead, **the cavitary stratum is classified as non-interpretable for regimen ranking, and all cavitary ranking claims have been removed**.

| Stratum | Scenario | Top-Ranked Arm | Comparator | Diff DDNB (95% Boot UI) | Formal Rule |
|---|---|---|---|---|---|
| Mild DM (HbA1c 6.5–7.9%) | Baseline_HDT_1.0 | R750+MET (91.5) | R750+MET+EMPA (91.4) | +0.10 (-0.14 to +0.36) | comparable to |
| Mild DM (HbA1c 6.5–7.9%) | Baseline_HDT_1.0 | R750+MET (91.5) | INS (87.0) | +4.45 (+3.02 to +6.08) | higher than |
| Moderate DM (HbA1c 8.0–9.9%) | Baseline_HDT_1.0 | R750+MET+EMPA (88.6) | R25+MET (85.1) | +3.53 (+2.59 to +4.60) | higher than |
| Moderate DM (HbA1c 8.0–9.9%) | Baseline_HDT_1.0 | R750+MET+EMPA (88.6) | INS (83.3) | +5.29 (+3.77 to +6.69) | higher than |
| Severe DM (HbA1c >=10.0%) | Baseline_HDT_1.0 | R750+MET+EMPA (73.5) | INS (72.8) | +0.71 (-0.82 to +2.33) | comparable to |
| Cavitary TB (Non-Interpretable for Ranking) | Baseline_HDT_1.0 | SUPPRESSED (NON_INTERPRETABLE_FOR_RANKING) | INS (68.0) | N/A (suppressed) | suppressed (NON_INTERPRETABLE_FOR_RANKING) |
| Non-Cavitary TB (Smear 0/1+) | Baseline_HDT_1.0 | INS (89.9) | R750+MET+EMPA (88.7) | +1.15 (-0.14 to +2.55) | comparable to |
| CKD-DM (eGFR 45–60) | Baseline_HDT_1.0 | INS (84.0) | R750+MET+EMPA (82.4) | +1.57 (-0.01 to +3.03) | comparable to |
| Mild DM (HbA1c 6.5–7.9%) | Zero_HDT_0.0 | SITA (90.9) | EMPA (90.5) | +0.42 (+0.13 to +0.85) | higher than |
| Mild DM (HbA1c 6.5–7.9%) | Zero_HDT_0.0 | SITA (90.9) | INS (87.0) | +3.90 (+3.29 to +4.46) | higher than |
| Moderate DM (HbA1c 8.0–9.9%) | Zero_HDT_0.0 | R750+MET+EMPA (84.4) | R25+MET (84.3) | +0.06 (-1.13 to +1.41) | comparable to |
| Moderate DM (HbA1c 8.0–9.9%) | Zero_HDT_0.0 | R750+MET+EMPA (84.4) | INS (83.3) | +1.06 (-0.38 to +2.40) | comparable to |
| Severe DM (HbA1c >=10.0%) | Zero_HDT_0.0 | INS (72.8) | R750+MET+EMPA (67.3) | +5.50 (+4.17 to +6.98) | higher than |
| Cavitary TB (Non-Interpretable for Ranking) | Zero_HDT_0.0 | SUPPRESSED (NON_INTERPRETABLE_FOR_RANKING) | INS (68.0) | N/A (suppressed) | suppressed (NON_INTERPRETABLE_FOR_RANKING) |
| Non-Cavitary TB (Smear 0/1+) | Zero_HDT_0.0 | INS (89.9) | R750+MET+EMPA (88.5) | +1.37 (-0.04 to +2.41) | comparable to |
| CKD-DM (eGFR 45–60) | Zero_HDT_0.0 | INS (84.0) | R750+MET+EMPA (79.3) | +4.65 (+3.20 to +6.43) | higher than |

![Figure 14](figures/fig14_subpopulation_cure_heatmap.png)

*Figure 14. Stratified 12-month relapse-free TB cure (%) under Baseline HDT across six TB-DM subpopulations. *Cavitary TB stratum (`NON_INTERPRETABLE_FOR_RANKING`) shows unretuned model outputs without ranking claims.*

![Figure 15](figures/fig15_subpopulation_ddnb_heatmap.png)

*Figure 15. Stratified Dual-Disease Net Benefit (points) under Baseline HDT across six TB-DM subpopulations. *Cavitary TB cells reflect unretuned baseline scaling (`NON_INTERPRETABLE_FOR_RANKING`).*

In Mild DM (`HbA1c 6.5–7.9%`), HbA1c <7.0% saturated at 100.0% across insulin and metformin regimens despite mean endpoint separation (`HRZE+INS` 6.52% vs. Dual 5.83%). In Stage 3a CKD-DM (`eGFR 45–60`), applying the conservative metformin dose cap (`500 mg BID max`) plus glimepiride renal accumulation (1.45x hypo hazard) yielded `HRZE+MET` HbA1c <7% 41.4% adjusted vs. 45.9% unadjusted, and raised glimepiride hypoglycemia from 8.7% to 12.8% (MALA 1/1,000 in both modes; Zero-HDT `HRZE-R750+MET+EMPA` DDNB 79.3 adj vs. 78.3 unadj).

## 5. Adherence Structure, Metformin Dose Suite, Weight Schemes, and Calibration-Consistent LHS

Across Protocol C adherence strata (Figure 16), the flat/slightly rising `HRZE-R25+MET` DDNB at 85% adherence is a model-structure artifact caused by saturating RIF bactericidal kill coupled with lower adherence-scaled toxicity hazards. In the decoupled-DILI sensitivity check (Figure 17), even after decoupling DILI from missed doses (DILI at 85% rises back from 10.8% to 12.1%), **a small uptick in DDNB remains**: under Baseline HDT, decoupled DDNB at 85% adherence is **80.33** vs. **79.81** at 100% adherence (and **78.90** vs. **78.93** under Zero-HDT) because hypoglycemia and GI hazard equations remain multiplied by adherence near RIF Emax saturation.

![Figure 16](figures/fig16_adherence_resilience.png)

*Figure 16. Adherence resilience curves (12-month TB cure at 100%, 95%, and 85% adherence; error bars: 95% finite-cohort bootstrap UIs).*

![Figure 17](figures/fig17_dili_decoupled_adherence.png)

*Figure 17. `HRZE-R25+MET` 24-week DILI incidence and annotated DDNB scores under coupled vs. adherence-decoupled DILI hazard across 100%, 95%, and 85% adherence (Baseline HDT).*

Evaluating the MET–RIF DDI across the full published 95% CI of PMID:42560062 (-7.83%, -24.0%, -36.3%; Figure 18) confirms that 750 mg rifampicin dose boosting (`HRZE-R750+MET` / `HRZE-R750+MET+EMPA`) preserves cure and DDNB gains across every interaction strength under both Baseline HDT and Zero-HDT.

![Figure 18](figures/fig18_met_rif_oneway.png)

*Figure 18. One-way sensitivity across the published 95% CI of metformin-mediated rifampicin bioavailability reduction (-7.83%, -24.0%, -36.3%; PMID:42560062; error bars: 95% finite-cohort bootstrap UIs).*

**Formal Metformin Dose Definition (`Primary Mixed (500-1000 mg BID)`):** In the N = 2,000 Primary Cohort, **1.75%** (35/2,000) have eGFR < 60 mL/min/1.73 m2 and receive a conservative 500 mg BID cap, while **98.25%** (1,965/2,000) combine verified 500 mg BID TB-PK DDI parameters (PMID:42560062) with pooled 500–1,000 mg BID clinical glycemic response distributions because no TB-PK dataset exists at 1,000 mg BID. Full Protocols A, B, and C were executed at both fixed 500 mg BID and 1,000 mg BID (CKD capped at 500 mg BID; Figure 19): moving from 500 mg to 1,000 mg BID improved HbA1c <7% attainment (`HRZE+MET` Protocol A: 44.4% to 65.1%) at modestly higher GI intolerance; in Severe DM (`Protocol_B_hba1c_sev`), 1,000 mg BID lifted `HRZE-R750+MET+EMPA` DDNB from 72.32 to 76.17 (Base HDT) and from 65.88 to 69.68 (Zero-HDT).

![Figure 19](figures/fig19_met_dose_comparison.png)

*Figure 19. Mean Dual-Disease Net Benefit across metformin regimens dosed at 500 mg BID versus 1,000 mg BID (CKD capped at 500 mg BID) under both Baseline HDT (1.0) and Zero-HDT (0.0).*

Across all 18 DDNB weighting schemes side by side (Figure 20), `HRZE-R750+MET+EMPA` ranks #1 in **94.4%** (17/18) of schemes under Baseline HDT and **5.6%** (1/18) under Zero-HDT (`HRZE+INS` 5.6% [1/18] Base vs. **88.9%** [16/18] Zero-HDT; `HRZE-R25+MET` 0.0% Base vs. 5.6% Zero-HDT). Removing MALA and euDKA rare-event terms across the 14 remaining parameter-varying schemes yields nearly identical shares (92.9% Dual Base [13/14]; 85.7% INS Zero-HDT [12/14]), confirming insensitivity to rare-event penalty terms.

![Figure 20](figures/fig20_ddnb_weight_sensitivity.png)

*Figure 20. Side-by-side share of 18 DDNB weighting schemes ranking each regimen first under Baseline HDT (1.0) and Zero-HDT (0.0), with and without MALA and euDKA terms.*

**Calibration-Consistent 1,000-Draw LHS Uncertainty (Table 14 & Figure 21):** Screening 3400 candidate vectors on `mode = 'nondm'` yielded 1189 accepted calibration-consistent vectors (35.0% acceptance; non-DM 8-week conversion median 63.25%, strictly within [61.50%, 65.25%]). Evaluating the first 1,000 calibrated draws under both HDT scenarios shows that RIF 750 mg boosting (`HRZE-R750+MET` vs. `HRZE+MET`) wins in ~100% of calibrated parameter draws regardless of HDT, whereas `HRZE-R750+MET+EMPA` vs. `HRZE+INS` win share hinges on `met_hdt_mult` (Figure 21):

| HDT Scenario | Regimen Comparison | Metric | Win Share (%) | Median Contrast (2.5th–97.5th Pct) |
|---|---|---|---|---|
| Baseline_HDT_1.0 | HRZE-R750+MET+EMPA vs HRZE+INS | DDNB_diff (pts) | 91.1% | +3.205 (-1.364 to +7.873) |
| Baseline_HDT_1.0 | HRZE-R750+MET+EMPA vs HRZE+INS | TB_Cure_diff (pp) | 98.2% | +6.500 (+0.500 to +12.000) |
| Baseline_HDT_1.0 | HRZE-R750+MET vs HRZE+MET | DDNB_diff (pts) | 98.5% | +1.508 (+0.203 to +2.950) |
| Baseline_HDT_1.0 | HRZE-R750+MET vs HRZE+MET | TB_Cure_diff (pp) | 100.0% | +3.250 (+1.000 to +5.512) |
| Baseline_HDT_1.0 | HRZE-R25+MET vs HRZE-R750+MET | DDNB_diff (pts) | 93.6% | +3.015 (-0.976 to +6.577) |
| Baseline_HDT_1.0 | HRZE-R25+MET vs HRZE-R750+MET | TB_Cure_diff (pp) | 99.7% | +9.500 (+3.000 to +15.000) |
| Zero_HDT_0.0 | HRZE-R750+MET+EMPA vs HRZE+INS | DDNB_diff (pts) | 36.7% | -0.794 (-5.727 to +3.594) |
| Zero_HDT_0.0 | HRZE-R750+MET+EMPA vs HRZE+INS | TB_Cure_diff (pp) | 36.1% | -1.000 (-7.000 to +5.000) |
| Zero_HDT_0.0 | HRZE-R750+MET vs HRZE+MET | DDNB_diff (pts) | 99.8% | +1.910 (+0.505 to +3.455) |
| Zero_HDT_0.0 | HRZE-R750+MET vs HRZE+MET | TB_Cure_diff (pp) | 100.0% | +4.000 (+1.500 to +7.000) |
| Zero_HDT_0.0 | HRZE-R25+MET vs HRZE-R750+MET | DDNB_diff (pts) | 99.3% | +5.535 (+1.655 to +8.482) |
| Zero_HDT_0.0 | HRZE-R25+MET vs HRZE-R750+MET | TB_Cure_diff (pp) | 100.0% | +14.000 (+8.000 to +19.000) |

![Figure 21](figures/fig21_sensitivity_tornado.png)

*Figure 21. Tornado plot of PRCC and first-order Sobol indices (S1) from 1,000 calibration-consistent LHS draws (pooled `met_hdt_mult` 0–1) for `HRZE-R750+MET+EMPA` minus `HRZE+INS` DDNB.*

## 6. Limitations and Claim-Level Reference Audit

Automated bibliographic auditing verified all 44/44 cited PMIDs in `results/reference_check.csv`, including 18 verified directly from Open Access full text at exact Table/Figure level. The remaining 29 items could not be verified at full-text claim level (paywalled tables, plotted-only figures, missing intermediate time slices, or extrapolative modeling assumptions) and are disclosed transparently below:

| PMID / Modeling Scope | Source | What Could Not Be Verified at Claim Level |
|---|---|---|
| 31049868 | Abulfathi AA (2019) | Abstract Verified (Full-text constants unverified) |
| 42813385 | Alkhafaji S (2026) | Abstract Verified (Exact Table CL/Vd params unverified) |
| 40023541 | Rebecca Yowaraj M (2025) | Abstract Verified |
| 24491572 | Macha S (2014) | Abstract Verified (Single-dose->steady-state extrapolated) |
| 28570924 | Monami M (2017) | Abstract Verified (Exact 6-mo cumulative % unverified) |
| 23061428 | Kasichayanula S (2013) | Abstract Verified |
| 41804593 | Gomes DS (2026) | Abstract Verified |
| 11136298 | Niemi M (2000) | Abstract Verified |
| 20690781 | Scheen AJ (2010) | Abstract Verified (No direct RIF-SITA trial available) |
| 28237037 | Perez-Navarro LM (2017) | Abstract Verified (Table strata unverified) |
| 31439109 | Huangfu P (2019) | Abstract Verified (Individual study table unverified) |
| 24030920 | Schopman JE (2014) | Abstract Verified (Glimepiride-only stratified table paywalled) |
| 24948511 | Ridderstråle M (2014) | Abstract Verified (24-wk interim rate paywalled) |
| 31536101 | Rosenstock J (2019) | Abstract Verified (24-week slice unverified) |
| 25929311 | Ritzel R (2015) | OA Full-Text Verified for severe % & -1.02% HbA1c (Fig 3A <=3.9% participant % unverified) |
| 39927997 | Saboo B (2025) | Abstract Verified (Full-text tables inaccessible) |
| 14578243 | Riddle MC (2003) | Abstract Verified (Exact overall total symptomatic hypo % unverified) |
| 27493136 | Hadjadj S (2016) | Abstract Verified (Sub-arm 500 vs 1000 BID exact decimals in full text) |
| 24722494 | Häring HU (2014) | Abstract Verified |
| 24622369 | Roden M (2013) | Abstract Verified |
| 17130196 | Aschner P (2006) | Abstract Verified |
| 8842603 | Goldberg RB (1996) | Abstract Verified |
| 35144181 | Metwally AS (2022) | Abstract Verified (SMD->mean ratio bounds approximate) |
| 30420407 | Romanowski K (2019) | Abstract Verified |
| 25337748 | Merle CS (2014) | OA Abstract Verified (Stratum table unverified) |
| 19406981 | Dorman SE (2009) | Abstract Verified |
| 42560062 / Extrapolation | Rossouw (2026) -> T2DM | No TB PK trial has directly measured -24% RIF F in HIV-negative T2DM or at metformin 1,000 mg BID |
| 24491572 / Extrapolation | Macha (2014) -> Steady-state RIF | Chronic multi-week CYP/UGT induction net steady-state effect on EMPA during active TB-DM co-treatment |
| Model_Structure (MALA & R25 Adherence) | Inzucchi (2014) / Engine | Rare MALA risk cannot be empirically evaluated in N=2,000; R25+MET adherence pattern is a model-structure artefact, not clinical data |
