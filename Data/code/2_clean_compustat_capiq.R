# CLEANING: COMPUSTAT AND CAPITAL IQ, 2010Q1-2024Q4
#
# Inputs:   raw/wrds/ (1_download_wrds.R) and raw/treasury_rates.csv
# Outputs in processed/:
#   dlevel_cleaned.RDS   debt contracts by quarter, classified as asset-based (AB) or cash flow-based (CF)
#   comps_cleaned.RDS    Compustat firm-quarters, non-financial firms, in USD
#   flevel.RDS           firm-quarters in both datasets, with debt aggregated over the firm's contracts
#   dlevel_full.RDS      debt contracts with firm characteristics, for the credit spread regressions
#
# Structure:
#   1: Capital IQ, currencies, units and duplicates
#   2: Classification of debt contracts
#   3: Maturities, credit spreads and outliers
#   4: Compustat
#   5: Firm-level panel
#   6: Contract-level data for the regressions

library(tidyverse)

dir.create("processed", showWarnings = FALSE)

# the raw data are read in two-year blocks; the years before 2010 are used to identify new contracts
start_year     <- 2000
end_year       <- 2024
year_increment <- 2


# 1: Capital IQ, currencies, units and duplicates ------------------------------------------------------------------

exrate <- read_csv("raw/wrds/exrate.csv")

capiq_blocks <- list()
comps_blocks <- list()

for (block in seq(start_year, end_year, year_increment)) {
  years <- paste0(block, "_", block + year_increment - 1)
  comps <- read_csv(paste0("raw/wrds/comps_", years, ".csv"))
  capiq <- read_csv(paste0("raw/wrds/capiq_", years, ".csv"))

  # units, thousands or millions
  capiq <- capiq %>%
    mutate(dataitemvalue = case_when(
      unittypeid == 0 ~ dataitemvalue * 1,
      unittypeid == 1 ~ dataitemvalue * 1000,
      unittypeid == 2 ~ dataitemvalue * 1000000))

  # everything to USD (currency 30 has no valid exchange rate)
  capiq <- capiq %>%
    mutate(year = year(periodenddate), quarter = quarter(periodenddate)) %>%
    rename(currencyid = issuedcurrencyid) %>%
    left_join(exrate, by = c("year", "quarter", "currencyid")) %>%
    mutate(avg_priceclose = ifelse(currencyid == 30, NA, avg_priceclose),
           dataitemvalue = dataitemvalue / avg_priceclose)

  capiq <- capiq %>%
    rename(id = componentid,
           date = periodenddate,
           description = capitalstructuredescription,
           subtypeid = capitalstructuresubtypeid,
           debttext = descriptiontext,
           value = dataitemvalue,
           currency = currencyid,
           maturity = maturityhigh,
           intrate = interestratehighvalue,
           secured = securedtypeid) %>%
    select(-c("isocountry3", "countryid", "currency", "avg_priceclose", "interestratebenchmarktypeid"))

  # contracts that only differ in the filing date, quarter by quarter
  capiq <- capiq %>%
    group_by(year, quarter) %>%
    group_modify(~ filter(.x, !duplicated(select(.x, -filingdate)))) %>%
    ungroup()

  # facilities are reported twice, with the committed and with the outstanding amount: keep the outstanding amount
  capiq <- capiq %>% filter(!grepl("facility", debttext, ignore.case = TRUE))

  # contracts reported by both a parent and its subsidiary: keep the firm with the larger assets
  comps_assets <- comps %>% mutate(year = year(datadate), quarter = quarter(datadate)) %>% select(atq, gvkey, year, quarter)
  capiq <- capiq %>%
    left_join(comps_assets, by = c("gvkey", "year", "quarter")) %>%
    group_by(companyid, year, quarter) %>%
    mutate(n_gvkey = length(unique(gvkey))) %>%
    arrange(companyid, id, desc(atq)) %>%
    group_by(id, companyid, year, quarter) %>%
    filter(!(n_gvkey == 2 & row_number() == 2)) %>%
    ungroup()

  # one observation per contract and quarter
  capiq <- capiq %>% group_by(id, year, quarter) %>% filter(row_number() == 1) %>% ungroup() %>% select(-n_gvkey)

  capiq_blocks[[years]] <- capiq
  comps_blocks[[years]] <- comps
}

dlevel <- bind_rows(capiq_blocks)
comps  <- bind_rows(comps_blocks) %>% rename(quarter = qtr)
rm(capiq, capiq_blocks, comps_blocks, comps_assets)


# 2: Classification of debt contracts ------------------------------------------------------------------------------
# Follows Lian and Ma (2021), see Appendix C.2

dlevel <- dlevel %>%
  mutate(text = tolower(description),
         mortgage_flag = as.numeric(grepl("Mortgage", debttext) | grepl("mortgage", text)),
         caplease_flag = as.numeric(grepl("Capital leases", debttext) | (grepl("capital", text) & grepl("lease", text))),
         bond_flag     = as.numeric(grepl("Bonds and notes", debttext) | (grepl("bond", text) & !grepl("mortgage", text))),
         debent_flag   = as.numeric(grepl("Debentures", debttext) | grepl("debenture", text)),

         # secured: 3 = unsecured
         secured = ifelse(secured == 4, 2, secured),
         secured = ifelse(secured > 4, 3, secured),
         unsec_flag = ifelse(secured == 3, 1, 0),

         ABkey = as.numeric(text %in% c(
           "borrowing base", "real estate", "plant", "property", "collateral", "building", "machine",
           "inventory", "working capital", "automobile", "vehicle", "aircraft", "asset-based", "asset based",
           "sba", "reserve-based", "project finance", "construction", "finance company")),
         CFkey = as.numeric(text %in% c(
           "substantially all", "lien", "term facility", "term loan", "syndicated", "tranche",
           "acquisition line", "bridge loan", "senior", "subordinated", "notes")))

# by contract features and keywords
dlevel <- dlevel %>%
  mutate(AB = ifelse(mortgage_flag == 1 | caplease_flag == 1 | ABkey == 1, 1, 0),
         CF = ifelse((bond_flag == 1 | debent_flag == 1 | unsec_flag == 1 | CFkey == 1) & mortgage_flag != 1, 1, 0))

# by debt type
dlevel <- dlevel %>%
  mutate(CF = ifelse(subtypeid == 1, 1, CF),                        # commercial paper
         AB = ifelse(subtypeid == 2 & secured != 3, 1, AB),         # revolving credit
         AB = ifelse(subtypeid == 3 & secured != 3, 1, AB),         # term loans
         CF = ifelse(subtypeid == 4 & mortgage_flag != 1, 1, CF),   # bonds and notes
         AB = ifelse(subtypeid == 7 & secured != 3, 1, AB))         # other borrowings

# contracts with features of both types are asset-based, as in Lian and Ma (2021)
dlevel <- dlevel %>% mutate(CF = ifelse(CF == 1 & AB == 1, 0, CF))

# debt types outside of the analysis (less than 0.1% of all contracts)
debt_types <- c("Trust Preferred Securities", "Bank overdraft", "Bills payable", "FEDERAL RESERVE BANK BORROWINGS", "FHLB borrowings",
                "Federal Funds Purchased", "Letter of Credit Outstanding", "Securities loaned", "Securities sold under agreement to repurchase")
dlevel <- dlevel %>% filter(!debttext %in% debt_types) %>%
  select(-c("mortgage_flag", "caplease_flag", "debent_flag", "unsec_flag", "ABkey", "bond_flag", "CFkey", "text", "description",
            "filingdate", "zipcode", "region"))

# new contracts: the first quarter of a contract, unless it is also the first quarter of the firm in Capital IQ
first_quarter <- dlevel %>% distinct(companyid, year, quarter) %>% arrange(companyid, year, quarter) %>%
  mutate(firstobs_firm = as.numeric(!duplicated(companyid)))

dlevel <- dlevel %>%
  left_join(first_quarter, by = c("companyid", "year", "quarter")) %>%
  arrange(companyid, id, year, quarter) %>%
  mutate(yq = paste0(year, "Q", quarter),
         inflow = as.numeric(!duplicated(id) & firstobs_firm != 1)) %>%
  select(-firstobs_firm)


# 3: Maturities, credit spreads and outliers -----------------------------------------------------------------------

# contracts without a value, and jumps in the value of a contract
dlevel <- dlevel %>%
  filter(!(value == 0 | is.na(value))) %>%
  arrange(id, year, quarter) %>%
  mutate(growth = ifelse(id == lag(id), (value - lag(value)) / lag(value), NA)) %>%
  filter(growth < 2 | is.na(growth)) %>%
  select(-growth)

# firms headquartered in the US and Canada; contracts larger than three times the firm's assets
dlevel <- dlevel %>%
  filter(country %in% c("United States", "Canada")) %>%
  mutate(value = if_else(value / atq / 1000000 > 3, NA_real_, value, missing = value))

# maturity at issuance in quarters, for contracts of at least one year
dlevel <- dlevel %>%
  mutate(dateper = (year - 2000) * 4 + quarter,
         matuper = (year(maturity) - 2000) * 4 + quarter(maturity))
maturities <- dlevel %>% group_by(id) %>% summarise(matumax = max(matuper - dateper)) %>%
  mutate(matumax = ifelse(matumax < 4, NA, matumax))
dlevel <- dlevel %>% left_join(maturities, by = "id") %>% filter(year >= 2010) %>% select(-c("dateper", "matuper"))

# credit spread: interest rate minus the treasury rate of the corresponding maturity
treasury <- read_csv("raw/treasury_rates.csv") %>%
  mutate(year = year(date), quarter = quarter(date)) %>% filter(year >= 2010) %>% select(-date) %>%
  group_by(year, quarter) %>% summarise_all(mean, na.rm = TRUE) %>% ungroup() %>%
  pivot_longer(-c(year, quarter), names_to = "treasury", values_to = "benchmark")

bank_loans      <- c("Bank loans", "Capital leases", "General borrowings", "Mortgage loans", "Other borrowings", "Revolving credit", "Term loan")
bonds_and_notes <- c("Bonds and notes", "Commercial paper", "Debentures", "Mortgage bonds", "Mortgage notes", "Notes payable")

dlevel <- dlevel %>%
  mutate(treasury = case_when(
    debttext %in% bank_loans & matumax <= 6  ~ "gs1",
    debttext %in% bank_loans & matumax <= 12 ~ "gs2",
    debttext %in% bank_loans & matumax <= 32 ~ "gs5",
    debttext %in% bank_loans & matumax > 32  ~ "gs10",
    debttext %in% bonds_and_notes & matumax <= 6   ~ "gs1",
    debttext %in% bonds_and_notes & matumax <= 12  ~ "gs2",
    debttext %in% bonds_and_notes & matumax <= 32  ~ "gs5",
    debttext %in% bonds_and_notes & matumax <= 60  ~ "gs10",
    debttext %in% bonds_and_notes & matumax <= 100 ~ "gs20",
    debttext %in% bonds_and_notes & matumax > 100  ~ "gs30")) %>%
  left_join(treasury, by = c("year", "quarter", "treasury")) %>%
  mutate(spread  = intrate - benchmark,
         spread  = ifelse(spread > 15 | spread < 0, NA, spread),
         intrate = ifelse(intrate > 30 | intrate < 0, NA, intrate)) %>%
  select(-c("treasury", "benchmark"))

saveRDS(dlevel, "processed/dlevel_cleaned.RDS")


# 4: Compustat -----------------------------------------------------------------------------------------------------

# some firms report in Canadian dollars (currency 27 in Capital IQ)
monetary_vars <- c("sppey", "dlttq", "dlcq", "atq", "lctq", "ltq", "oibdpq", "xintq", "invtq", "rectq", "ppentq", "chq", "capxy", "revtq")
cad_rate <- exrate %>% filter(currencyid == 27) %>% select(year, quarter, cad_rate = avg_priceclose)

comps <- comps %>%
  filter(curcdq %in% c("USD", "CAD")) %>%
  left_join(cad_rate, by = c("year", "quarter")) %>%
  mutate(across(all_of(monetary_vars), ~ if_else(curcdq == "CAD", .x / cad_rate, .x)))

# non-financial firms, without utilities
comps <- comps %>%
  mutate(sic = as.numeric(sic),
         financial = (sic >= 6000 & sic <= 6799) | (sic >= 9000 & indfmt == "FS"),
         utility = sic > 4900 & sic < 4999) %>%
  filter(!financial, !utility) %>%
  group_by(gvkey, year, quarter) %>% filter(row_number() == 1) %>% ungroup()

# sectors by the first two digits of the SIC code
sectors <- data.frame(
  sic2 = c(1:9, 10:14, 15:17, 20:39, 40:49, 50:51, 52:59, 60:67, 70:89, 90:98, 99),
  sic_group = c(
    rep("Agriculture, Forestry, & Fishing", 9), rep("Mining", 5), rep("Construction", 3), rep("Manufacturing", 20),
    rep("Transportation & P.U", 10), rep("Wholesale Trade", 2), rep("Retail Trade", 8), rep("Finance, Insurance, & Real Estate", 8),
    rep("Services", 20), rep("Public Admin", 9), "Nonclassifiable"))
comps <- comps %>% mutate(sic2 = floor(sic / 100)) %>% left_join(sectors, by = "sic2")

# variables of Table C.1
comps <- comps %>%
  mutate(atq = if_else(atq == 0, NaN, atq),
         tot_debt = dlcq + dlttq,
         net_debt = tot_debt - chq,
         levrg    = tot_debt / atq,
         collat   = ppentq + invtq + rectq,
         pledge   = collat / atq,
         intcov   = oibdpq / xintq,
         eq       = atq - ltq,
         liq      = chq / atq,
         lassets  = log10(atq * 1000000)) %>%
  arrange(gvkey, datadate) %>%
  group_by(gvkey, year) %>%                                    # capxy and sppey are cumulative within the year
  mutate(sppeq = ifelse(quarter == 1, sppey, sppey - lag(sppey)),
         capxq = ifelse(quarter == 1, capxy, capxy - lag(capxy)),
         capxq = ifelse(capxq < 0, NA, capxq)) %>%
  group_by(gvkey) %>%
  mutate(inv = capxq - sppeq, inv_rate = 100 * inv / lag(atq)) %>%
  ungroup() %>%
  rename(ebitda = oibdpq, assets = atq, liabilities = ltq, ranking = spcsrc, revenue = revtq) %>%
  select(gvkey, datadate, year, quarter, sic_group, ranking, emp, revenue, ebitda, assets, lassets, liabilities, tot_debt, net_debt,
         levrg, collat, pledge, intcov, eq, liq, inv, inv_rate)

saveRDS(comps, "processed/comps_cleaned.RDS")


# 5: Firm-level panel ----------------------------------------------------------------------------------------------

# firm_panel(): debt of all contracts of a firm by type, value-weighted averages of the contract terms, and Compustat.
# debt_ratio is total debt in Capital IQ over total debt in Compustat. The sample keeps firm-quarters in which the two are within
# 30% of each other, without Berkshire Hathaway and nonclassifiable establishments.
firm_panel <- function(contracts) {
  stocks <- contracts %>%
    group_by(companyid, companyname, gvkey, yearfounded, country, CF, year, quarter) %>%
    summarise(value = sum(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = CF, values_from = value, values_fill = 0) %>%
    rename(AB_val = `0`, CF_val = `1`) %>%
    mutate(CFshare = if_else((CF_val + AB_val) > 0, CF_val / (CF_val + AB_val), NA_real_))

  # averages over the contracts that report the variable
  terms <- contracts %>%
    mutate(w = coalesce(value, 0)) %>%
    group_by(companyid, gvkey, year, quarter) %>%
    summarise(maturity = weighted.mean(matumax, w, na.rm = TRUE),
              intrate  = weighted.mean(intrate, w, na.rm = TRUE),
              spread   = weighted.mean(spread, w, na.rm = TRUE), .groups = "drop") %>%
    mutate(across(c(maturity, intrate, spread), ~ replace(.x, is.nan(.x), NA)))

  stocks %>%
    left_join(terms, by = c("companyid", "gvkey", "year", "quarter")) %>%
    left_join(comps, by = c("gvkey", "year", "quarter")) %>%
    filter(!is.na(datadate)) %>%                               # firms in both datasets
    rename(compsdebt = tot_debt) %>%
    mutate(dateper = (year - 2010) * 4 + quarter,
           value   = (AB_val + CF_val) / 1000000,              # total debt in million USD
           debt_ratio = value / compsdebt,
           in_sample  = debt_ratio > 0.7 & debt_ratio < 1.3 & companyname != "Berkshire Hathaway Inc." & sic_group != "Nonclassifiable",
           emp     = if_else(emp == 0, NaN, emp),
           age     = year - yearfounded + 1,
           age     = ifelse(age < 0, NA, age),
           levrg   = ifelse(levrg < 0 | levrg > 1, NA, levrg),
           pledge  = ifelse(pledge < 0 | pledge > 1, NA, pledge),
           liq     = ifelse(liq < 0, NA, liq),
           d2c     = value / collat,                           # debt to collateral, up to 3
           d2c     = ifelse(d2c < 0 | d2c > 3, NA, d2c))
}

# Capital leases are left out of the firm-level data: ASC 842 brought most leases on the balance sheet in 2019 (Appendix C.2)
flevel <- firm_panel(filter(dlevel, debttext != "Capital leases"))
saveRDS(flevel, "processed/flevel.RDS")


# 6: Contract-level data for the regressions -----------------------------------------------------------------------
# The regressions keep capital leases and include quarter fixed effects (Appendix C.2)

firms <- firm_panel(dlevel) %>%
  filter(in_sample) %>%
  select(companyid, year, quarter, dateper, sic_group, ranking, emp, age, ebitda, assets, lassets, pledge, levrg, CFshare)

dlevel_full <- dlevel %>%
  select(id, companyid, year, quarter, yq, inflow, debttext, value, AB, CF, matumax, intrate, spread) %>%
  left_join(firms, by = c("companyid", "year", "quarter")) %>%
  filter(!is.na(sic_group))

# missing interest rates and spreads are filled with those reported by the same contract in other quarters
dlevel_full <- dlevel_full %>%
  group_by(id) %>% arrange(year, quarter, .by_group = TRUE) %>%
  fill(intrate, spread, .direction = "downup") %>% ungroup()

saveRDS(dlevel_full, "processed/dlevel_full.RDS")
