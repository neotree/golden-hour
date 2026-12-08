# Preprint results and their source files

Mapped against the medRxiv preprint posted 9 November 2026
(doi: 10.64898/2026.11.06.26367405). Output paths are relative to `output/`
after `run_all.R` has run; `maternal_august/`, `20260525_apgar1/` and
`table1_12mo/` are under `output/outputs/`.

Two input files are used:

- **Delivery log** (`zim_db_maternal_outcomes_20260501_cleaned.csv`): all
  SMCH live births, 1 Nov 2024 - 31 Oct 2025. Eligible = "Did baby require
  immediate resuscitation? = No" (`resus == "N"`).
- **Neonatal-unit file** (`ZIM_db_master_joined_to_20260525.csv`): SMCH
  inborn admissions, same period. Eligible = 1-minute Apgar above 6.

## Tables

| Preprint item | Script | Output file |
|---|---|---|
| Table 1: documentation of DCC and ESSC status, all live births, by month | 25 | `maternal_august/25a_documentation_all_vs_eligible_12mo.csv` (columns `*_all`; "Unknown" = `U` + `not_recorded`) |
| Table 2: odds ratios for death before discharge | 18 | `20260525_apgar1/18b_or_table4.csv` (model detail: `18a_or_full_models.csv`; n and deaths per group: `18c_or_counts.csv`) |
| Table S1a / S1b: DCC / ESSC among eligible LBW infants, by month | 27 | `maternal_august/27a_lbw_monthly_uptake_table1def.csv` (Word version: `maternal_august/Golden_Hour_Table1a_1b_LBW_monthly_uptake.docx`) |
| Table S2a / S2b: DCC / ESSC among eligible caesarean births, by month | 24 | `maternal_august/24a_csection_monthly_uptake_12mo.csv` |
| Table S3: characteristics of eligible infants and DCC/ESSC status | 23 | `table1_12mo/23a_table1_maternal_uptake_12mo.csv` |
| Table S4: characteristics of the eligible neonatal-unit cohort, by intervention group | 17 | `20260525_apgar1/17a_table2_characteristics.csv`, `17b_table2_missingness.csv` |
| Table S5: sensitivity analysis, 1500-2499 g | 18 | `20260525_apgar1/18b_or_table4.csv` (rows "Sensitivity 1500-2499 g"), `18c_or_counts.csv` |

`27b_*` (Script 27) and `24b_*` (Script 24) use a broader eligibility proxy
(Apgar above 6 or `resus == "N"`) and are cross-checks only; they are not the
source of any preprint table.

## Figures

| Preprint item | Script | Output file |
|---|---|---|
| Figure 1: monthly % of eligible infants receiving DCC and ESSC (all, LBW, theatres) | 28, 27, 24 | All: `maternal_august/28b_monthly_uptake_all_eligible_12mo.csv`; LBW: `27a_*.csv` (`dcc_pct_yes`, `essc_pct_yes`); theatres: `24a_*_12mo.csv` (`dcc_pct_yes`, `essc_pct_yes`). The figure itself, with the QI annotations, was drawn outside R from these series. |
| Figure S1: % normothermic on neonatal-unit admission, by month | 03 | `03-OUTPUTS/03a_monthly_normal_temp.csv`, `03-OUTPUTS/03_temperature_trends.png` |
| Figure S2: forest plot of odds ratios | 20 | `20260525_apgar1/20_forest_table4.png` |

## Numbers in the text

| Preprint text | Script | Output file |
|---|---|---|
| 22,036 live births; 18,854 (85.6%) eligible | 25 | `25a_*_12mo.csv`, row TOTAL |
| 15,292 (81.1%) received DCC; 14,351 (76.1%) received ESSC (Abstract, Results) | 28 (also 23) | `28b_*.csv` row TOTAL; `23a_*.csv` row Overall |
| Uptake 44% then 68% in the first two months, over 80% in March 2025, then 82-91% DCC and 72-85% ESSC in Apr-Oct 2025 (Abstract, Results) | 28 | `28b_*.csv`; ranges also printed in `28_eligibility_and_monthly_uptake_log.txt` |
| Status documented in 28% (month 1), 70.7% (month 2), 78.8-92.4% from month 4 (PDSA 1) | 25 | `25a_*_12mo.csv`, `dcc_pct_documented_all` |
| 3,182 not eligible, 2,315 (72.8%) received neither intervention (PDSA 1) | 28 | `28a_ineligible_intervention_status_12mo.csv` |
| LBW: ESSC 31% then 54-77% (months 3-12); DCC 33% then 72-86% (months 5-12) (PDSA 2) | 27 | `27a_*.csv` |
| Theatres: DCC 52% by month 6, 84% by month 12; ESSC peak 53% in June 2025 (PDSA 3) | 24 | `24a_*_12mo.csv` |
| Normothermic 85-92% Nov-Feb, 72% Apr 2025, 81-83% May-Jul (PDSA 4) | 03 | `03a_monthly_normal_temp.csv` |
| 4,860 admitted; 1,770 Apgar below 7; 3,090 eligible; 1,794 (58.1%) with known status; 1,654 with a linked discharge record | 16 | `20260525_apgar1/16b_readiness_summary.csv` |
| 920 neither, 426 DCC only, 61 ESSC only, 387 both | 17 | `17a_table2_characteristics.csv` |
| Death before discharge 108 (6.5%) and by group, with 95% CI | 29 (counts from 17) | `20260525_apgar1/29a_crude_mortality_ci.csv` (Wilson intervals) |
| Odds ratios 0.74, 0.93, 0.81 | 18 | `18b_or_table4.csv` |

## Supporting scripts

| Script | Role |
|---|---|
| 01 | Descriptive overview of the neonatal-unit file (`03-OUTPUTS/01*`) |
| 08 | Monthly uptake from both data sources (`03-OUTPUTS/08*`) |
| 16 | Variable completeness and cohort-flow checks for the mortality analysis |

## Numbers not derived from these data

Training numbers, the October 2024 baseline audit (23 deliveries), the
stillbirth rate, monthly birth and admission volumes, and other contextual
figures in the Problem and Background sections come from project records or
other sources, not from these files.
