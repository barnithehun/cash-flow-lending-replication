# CLEANING: BANKRUPTCY CASES OF BUSINESS DEBTORS, 2010-2024
#
# Source: Federal Judicial Center, Integrated Database (IDB), bankruptcy cases
#         https://www.fjc.gov/research/idb/bankruptcy-cases-filed-terminated-and-pending-fy-2008-present
#
# Inputs:  raw/idb/ - the IDB snapshot files DB10 to DB13, DB14to23, DB23, DB24 and DB25, converted from SAS to RDS
#          (haven::read_sas, saveRDS)
# Output:  processed/idb_cases.RDS - Chapter 7 and Chapter 11 cases, one row per case
#
# Every firm counts once: members of joint or consolidated filings are represented by the lead case.

library(tidyverse)

dir.create("processed", showWarnings = FALSE)


# 1: Collecting the cases of business debtors ----------------------------------------------------------------------
# corporations (DBTRTYP = u) with business debt (NTRDBT = b); the 2023 snapshots are taken from DB23

business <- function(d) d %>% filter(DBTRTYP == "u" & NTRDBT == "b") %>%
  select(SNAPSHOT, SNAPCLOS, CASEKEY, ORGFLDT, ORGFLCHP, CRNTCHP, EASST, ELBLTS, CLOSEDT, CLCHPT, D1FDSP, CNSLLEAD, JNTLEAD)

idb <- bind_rows(
  map(c("DB10.RDS", "DB11.RDS", "DB12.RDS", "DB13.RDS"), ~ business(readRDS(paste0("raw/idb/", .x)))),
  business(readRDS("raw/idb/DB14to23.RDS")) %>% filter(year(SNAPSHOT) < 2023),
  map(c("DB23.rds", "DB24.rds", "DB25.rds"), ~ business(readRDS(paste0("raw/idb/", .x)))))


# 2: Final status of each case -------------------------------------------------------------------------------------

# cases without estimated assets
idb <- idb %>% filter(!grepl("^\\d+$|^$", EASST))

# the last snapshot of a case holds its final status
idb <- idb %>% arrange(SNAPSHOT) %>% group_by(CASEKEY) %>%
  mutate(last_obs = row_number() == n()) %>% ungroup() %>%
  mutate(case_length = as.numeric(CLOSEDT - ORGFLDT))

# chapter at closing for closed cases, current chapter for open cases (these have no CLCHPT); Chapter 7 and Chapter 11 only
idb <- idb %>%
  mutate(across(c(ORGFLCHP, CRNTCHP, CLCHPT), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(!((CRNTCHP %in% 7 & CLCHPT %in% 11) | (CRNTCHP %in% 11 & CLCHPT %in% 7))) %>%
  mutate(chapter = ifelse(SNAPCLOS == 1, CLCHPT, CRNTCHP)) %>%
  filter(chapter %in% c(7, 11), EASST != "M", ORGFLCHP %in% c(7, 11))

# Chapter 11 cases that end without a confirmed plan are counted as liquidations (Appendix C.3);
# dispositions E to Z of the first debtor are dismissals and other outcomes without a plan
idb <- idb %>% mutate(chapter = ifelse(chapter == 11 & D1FDSP %in% LETTERS[5:26], 7, chapter))


# 3: Firm size -----------------------------------------------------------------------------------------------------
# estimated total assets (EASST) and liabilities (ELBLTS) are reported in brackets A to L: upper bounds in USD.
# The top bracket was $1bn and more (J) before 2015, and J, K and L since then.

brackets <- c(A = 5e4, B = 1e5, C = 5e5, D = 1e6, E = 1e7, F = 5e7, G = 1e8, H = 5e8, I = 1e9, J = 5e9, K = 1e10, L = 5e10)
idb <- idb %>% mutate(assets = unname(brackets[EASST]), liabilities = unname(brackets[ELBLTS]))


# 4: Sample --------------------------------------------------------------------------------------------------------
# one row per case, filed between 2010 and 2024, lead cases only

idb_cases <- idb %>%
  filter(last_obs, is.na(JNTLEAD) | JNTLEAD == "", is.na(CNSLLEAD) | CNSLLEAD == "") %>%
  mutate(year_filed = year(ORGFLDT)) %>%
  filter(year_filed >= 2010, year_filed <= 2024) %>%
  select(CASEKEY, year_filed, ORGFLCHP, CLCHPT, closed = SNAPCLOS, chapter, case_length, assets, liabilities)

saveRDS(idb_cases, "processed/idb_cases.RDS")
