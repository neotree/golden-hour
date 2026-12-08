# =============================================================================
# Golden Hour Analysis -- SMCH Zimbabwe
# Script 29: CRUDE MORTALITY WITH 95% CONFIDENCE INTERVALS, BY INTERVENTION GROUP
# =============================================================================
# Purpose:
#   Adds 95% confidence intervals to the crude death-before-discharge
#   proportions of the eligible neonatal-unit cohort (overall and by
#   intervention group).
#
# Definitions & methodology:
#   Input       : 17c_table3_outcomes.csv written by Script 17 (eligible
#                 cohort with known exposure and a linked discharge outcome).
#   Proportion  : deaths / total infants in the group.
#   95% CI      : Wilson score interval without continuity correction
#                 (prop.test, correct = FALSE).
#   Requires Script 17 to have run first.
#
# Outputs (to ./outputs/20260525_apgar1/):
#   29a_crude_mortality_ci.csv
#   29_crude_mortality_ci_log.txt
#
# DSH note: script is ASCII-only.
# =============================================================================

library(tidyverse)

args <- commandArgs(trailingOnly = FALSE)
sf <- args[grep("--file=", args)]
SCRIPT_DIR <- if (length(sf) > 0)
  dirname(normalizePath(sub("--file=", "", sf), mustWork = FALSE)) else getwd()

OUTPUT_DIR <- file.path(SCRIPT_DIR, "outputs", "20260525_apgar1")
IN  <- file.path(OUTPUT_DIR, "17c_table3_outcomes.csv")
if (!file.exists(IN)) stop("Run Script 17 first: ", IN, " not found.", call. = FALSE)
LOG_FILE <- file.path(OUTPUT_DIR, "29_crude_mortality_ci_log.txt")
log_con <- file(LOG_FILE, open = "wt"); sink(log_con, split = TRUE, type = "output")

tab <- read_csv(IN, show_col_types = FALSE)

wilson <- function(x, n) {
  ci <- prop.test(x, n, correct = FALSE)$conf.int
  c(lower = 100 * ci[1], upper = 100 * ci[2])
}

out <- tab %>%
  rowwise() %>%
  mutate(death_pct = 100 * deaths / total_infants,
         ci_lower  = wilson(deaths, total_infants)[["lower"]],
         ci_upper  = wilson(deaths, total_infants)[["upper"]]) %>%
  ungroup() %>%
  transmute(group, total_infants, deaths,
            death_pct = round(death_pct, 1),
            ci_lower  = round(ci_lower, 1),
            ci_upper  = round(ci_upper, 1),
            reported  = sprintf("%.1f%% (95%% CI %.1f-%.1f)", death_pct, ci_lower, ci_upper))

cat("\n===== CRUDE DEATH BEFORE DISCHARGE, ELIGIBLE COHORT, WILSON 95% CI =====\n")
print(as.data.frame(out), row.names = FALSE)
write_csv(out, file.path(OUTPUT_DIR, "29a_crude_mortality_ci.csv"))

cat("\n=== Script 29 complete ===\n")
sink(type = "output"); close(log_con)
message(sprintf("Log saved to: %s", LOG_FILE))
