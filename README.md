# TB-DM-COTX v2.2.0 — In-Silico TB + Type 2 Diabetes Co-Treatment Virtual Clinical Trial

Mechanistic QSP / PK-PD simulation engine evaluating 9 therapeutic co-treatment regimens across Protocols A–D under **Fixed Seed = `20261229`** (`params.py`), reporting **Baseline HDT (`met_hdt_mult = 1.0`)** and the **evidence-conservative Zero-HDT scenario (`met_hdt_mult = 0.0`, added after v2.0.0 results)** side by side.

## Quickstart & Full Reproducibility
```bash
pip install -r requirements.txt
python run_all.py
pytest -v tests/test_tbdm_v22.py
```

Running `python run_all.py` reproduces every CSV table (`results/`), Word-ready Times New Roman tables (`results/tbdm_cotx_tables.docx`), markdown report (`results/tbdm_cotx_report.md`), calibrated 1,000-draw LHS bundle (`results/tbdm_q1_bundle.json`), and all **22 single-panel 600-DPI figures** (`figures/*.png`, `figures/*.tiff` LZW, `figures/*.pdf`).

## Key v2.2.0 Architectural Highlights
- **Equal-Prominence Dual HDT Scenarios:** Protocols A, B, C, Stage 3a CKD, all 18 DDNB weighting schemes (with and without MALA/euDKA terms), metformin dosing protocols, and calibration-consistent LHS report `met_hdt_mult = 1.0` and `0.0` side by side.
- **HDT Derivation & Break-Even Analysis:** Explicitly links `0.0` to METRIF RCT (`PMID:34849651`) and `0.015 log10/d` to Lee et al. 2018 (`PMID:29540054`) / secondary METRIF X-ray cavity clearance, sweeping `[0.00, 0.25, 0.50, 0.75, 1.00]` (`figures/fig09_hdt_breakeven.png`).
- **Calibration-Consistent LHS:** Uses accept-reject filtering on the non-diabetic cohort (`mode='nondm'`) to retain strictly 1,000 LHS parameter vectors within `63.4% ± 2.0 pp` 8-week stable MGIT conversion (`Study 31`, `PMID:33951360`).
- **Deduplicated Validation & Plausibility:** Groups held-out comparators by distinct `Model_Output_ID` (`M1–M8`), matches OR / Breslow Cox PH HR / RR / %, splits Figure 3 into ratios (`fig03a_validation_ratios`) and percentages (`fig03b_validation_percentages`), decomposes composite failure OR over-prediction, and marks the unretuned Cavitary stratum `NON_INTERPRETABLE_FOR_RANKING`.
- **Metformin Dose Regimes:** Formally specifies `"Primary Mixed (500-1000 mg BID)"` (`1.75%` Stage 3a CKD capped vs `98.25%` eGFR >= 60) and runs Protocols A–C at both fixed `500 mg BID` and `1,000 mg BID (CKD capped at 500 mg BID)`.
- **Fonts & Typography:** Figures default cleanly to `"Times New Roman"`, falling back automatically to `"Liberation Serif"` (metric-compatible) on Linux hosts without Microsoft Core Fonts. To force `"Times New Roman"` on systems where it is installed under a custom font cache, set `FONT_OVERRIDE = "Times New Roman"` in `params.py` and re-run `python visualize_tbdm.py`.

## License & Citation
Released under the MIT License ([LICENSE](LICENSE)); metadata provided in [CITATION.cff](CITATION.cff).
