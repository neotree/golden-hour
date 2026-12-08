# =============================================================================
# Golden Hour Analysis -- SMCH Zimbabwe
# Script 28: NOT-ELIGIBLE INFANTS AND MONTHLY UPTAKE AMONG ALL ELIGIBLE INFANTS
# =============================================================================
# Purpose:
#   (a) Counts the live births that were not eligible for DCC/ESSC in the
#       12-month study period and how many of them received neither
#       intervention.
#   (b) Monthly percentage of all eligible infants with DCC and with ESSC
#       recorded as received (the "All" series of the monthly uptake figure).
#
# Definitions & methodology:
#   Data source : zim_db_maternal_outcomes_20260501_cleaned.csv.
#   Population  : maternal outcome script (delivery log), facility SMCH,
#                 live births (neotreeoutcome LB or ENND), 1 Nov 2024 -
#                 31 Oct 2025. Same population and filters as Script 25.
#   Eligible    : resus == "N" ("Did baby require immediate resuscitation? =
#                 No").
#   Not eligible: every other live birth, i.e. the full complement of the
#                 eligible group: resus == "Y" plus resus missing or "U".
#   Received    : status recorded as "Y". Neither = DCC not "Y" and ESSC
#                 not "Y".
#   Uptake (%)  : 100 x received / all eligible infants in the month
#                 (unknown and not-recorded status stay in the denominator).
#
# Outputs (to ./outputs/maternal_august/):
#   28a_ineligible_intervention_status_12mo.csv
#   28b_monthly_uptake_all_eligible_12mo.csv
#   28_eligibility_and_monthly_uptake_log.txt
#
# DSH note: script is ASCII-only.
# =============================================================================

library(tidyverse)
library(lubridate)

args <- commandArgs(trailingOnly = FALSE)
sf <- args[grep("--file=", args)]
SCRIPT_DIR <- if (length(sf) > 0)
  dirname(normalizePath(sub("--file=", "", sf), mustWork = FALSE)) else getwd()

MATERNAL <- normalizePath(file.path(SCRIPT_DIR, "..", "00-DATA",
  "zim_db_maternal_outcomes_20260501_cleaned.csv"), mustWork = FALSE)
OUTPUT_DIR <- file.path(SCRIPT_DIR, "outputs", "maternal_august")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
LOG_FILE <- file.path(OUTPUT_DIR, "28_eligibility_and_monthly_uptake_log.txt")
log_con <- file(LOG_FILE, open = "wt"); sink(log_con, split = TRUE, type = "output")

INT_START <- as.Date("2024-11-01")
END_12MO  <- as.Date("2025-10-31")

raw <- read_csv(MATERNAL, show_col_types = FALSE,
                col_types = cols(.default = col_character()))

base <- raw %>%
  mutate(adm_date = as.Date(dateadmission),
         month_label = format(adm_date, "%Y-%m"),
         live_birth = neotreeoutcome %in% c("LB", "ENND")) %>%
  filter(facility == "SMCH", live_birth,
         adm_date >= INT_START, adm_date <= END_12MO) %>%
  mutate(eligible = !is.na(resus) & resus == "N",
         resus_group = case_when(
           eligible                      ~ "eligible (resus N)",
           !is.na(resus) & resus == "Y"  ~ "not eligible: resus Y",
           TRUE                          ~ "not eligible: resus missing or U"),
         dcc_yes  = !is.na(dcc) & dcc == "Y",
         essc_yes = !is.na(s2s) & s2s == "Y",
         neither  = !dcc_yes & !essc_yes)

n_live <- nrow(base)
n_elig <- sum(base$eligible)

# ---- (a) Not-eligible infants ------------------------------------------------
inelig <- base %>% filter(!eligible)

count_status <- function(d) {
  d %>% summarise(n = n(), neither = sum(neither),
                  dcc_only = sum(dcc_yes & !essc_yes),
                  essc_only = sum(!dcc_yes & essc_yes),
                  both = sum(dcc_yes & essc_yes))
}

out_a <- bind_rows(
  inelig %>% group_by(resus_group) %>% count_status() %>% ungroup(),
  inelig %>% count_status() %>% mutate(resus_group = "not eligible: total")) %>%
  relocate(resus_group) %>%
  mutate(pct_neither = round(100 * neither / n, 1))

cat("\n===== (a) NOT-ELIGIBLE LIVE BIRTHS (1 Nov 2024 - 31 Oct 2025) =====\n")
cat(sprintf("  Live births          : %d\n", n_live))
cat(sprintf("  Eligible (resus N)   : %d (%.1f%%)\n", n_elig, 100 * n_elig / n_live))
cat(sprintf("  Not eligible         : %d\n", nrow(inelig)))
cat(sprintf("  Not eligible, neither DCC nor ESSC: %d (%.1f%%)\n\n",
            sum(inelig$neither), 100 * mean(inelig$neither)))
print(as.data.frame(out_a), row.names = FALSE)
write_csv(out_a, file.path(OUTPUT_DIR, "28a_ineligible_intervention_status_12mo.csv"))

# ---- (b) Monthly uptake among all eligible infants ---------------------------
elig <- base %>% filter(eligible)

uptake <- function(d) {
  d %>% summarise(n_eligible = n(),
                  dcc_Y = sum(dcc_yes), essc_Y = sum(essc_yes)) %>%
    mutate(dcc_pct_yes  = round(100 * dcc_Y  / n_eligible, 1),
           essc_pct_yes = round(100 * essc_Y / n_eligible, 1))
}

out_b <- bind_rows(
  elig %>% group_by(month_label) %>% uptake() %>% ungroup() %>% arrange(month_label),
  elig %>% uptake() %>% mutate(month_label = "TOTAL")) %>%
  relocate(month_label)

cat("\n===== (b) MONTHLY DCC/ESSC UPTAKE, ALL ELIGIBLE INFANTS =====\n")
print(as.data.frame(out_b), row.names = FALSE)

last7 <- out_b %>% filter(month_label >= "2025-04", month_label <= "2025-10")
cat(sprintf("\n  Apr-Oct 2025 range, DCC : %.1f%% - %.1f%%\n",
            min(last7$dcc_pct_yes), max(last7$dcc_pct_yes)))
cat(sprintf("  Apr-Oct 2025 range, ESSC: %.1f%% - %.1f%%\n",
            min(last7$essc_pct_yes), max(last7$essc_pct_yes)))
write_csv(out_b, file.path(OUTPUT_DIR, "28b_monthly_uptake_all_eligible_12mo.csv"))

cat("\n=== Script 28 complete ===\n")
sink(type = "output"); close(log_con)
message(sprintf("Log saved to: %s", LOG_FILE))
