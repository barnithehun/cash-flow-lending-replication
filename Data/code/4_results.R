# RESULTS: ALL TABLES, FIGURES AND NUMBERS OF THE PAPER THAT COME FROM THE DATA
#
# Inputs:   processed/ (2_clean_compustat_capiq.R, 3_clean_bankruptcies.R)
# Outputs in output/:
#   Figure_1.pdf               liquidation share across firm sizes
#   Figure_C1.pdf              duration of Chapter 11 cases across firm sizes
#   Table_C3.csv               summary statistics
#   Table_D1.csv               credit spreads and liquidation shares by firm size
#   Table_E1.csv               determinants of credit spreads
#   calib_targets.csv          data moments of Table 2, the targets of the calibration
#   liquidation_by_size.csv    data in Figure 2
#   numbers_in_text.csv        other numbers quoted in the text
#
# Structure:
#   1: Bankruptcy cases
#   2: Compustat-Capital IQ sample
#   3: Summary statistics
#   4: Credit spreads by firm size and debt type
#   5: Determinants of credit spreads
#   6: Calibration targets
#   7: Saving the numbers in the text

library(tidyverse)
library(estimatr)       # OLS with robust standard errors
library(cowplot)

dir.create("output", showWarnings = FALSE)

# numbers quoted in the text: section of the paper, description, value
numbers <- tibble()
in_text <- function(section, what, value) {
  numbers <<- bind_rows(numbers, tibble(section = section, number = what, value = value))
}

paper_theme <- theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6), axis.line = element_blank(),
        axis.text = element_text(colour = "black", size = 10.5), axis.text.x = element_text(angle = 35, hjust = 1),
        plot.margin = margin(8, 12, 6, 6))


# 1: Bankruptcy cases ----------------------------------------------------------------------------------------------

idb <- readRDS("processed/idb_cases.RDS")

in_text("2", "Chapter 7 and Chapter 11 cases filed 2010-2024", nrow(idb))

# share of filings that change the chapter, closed cases
closed <- filter(idb, closed == 1)
in_text("2", "Chapter 7 filings converted to Chapter 11, %", 100 * mean(closed$CLCHPT[closed$ORGFLCHP == 7] == 11))

# size classes of estimated assets, all brackets above $1bn in one class
size_labels <- c("50000" = "0-50k", "1e+05" = "50-100k", "5e+05" = "100-500k", "1e+06" = "0.5-1m", "1e+07" = "1-10m",
                 "5e+07" = "10-50m", "1e+08" = "50-100m", "5e+08" = "100-500m", "1e+09" = "0.5-1bn", "5e+09" = "above 1bn")
idb <- idb %>% mutate(size = pmin(assets, 5e9), size_label = factor(size_labels[as.character(size)], levels = size_labels))

# Figure 1: share of liquidations by estimated total assets, with 95% confidence intervals
liq_by_assets <- idb %>% filter(!is.na(size)) %>% group_by(size_label) %>%
  summarise(n = n(), liq = mean(chapter == 7), .groups = "drop") %>%
  mutate(se = sqrt(liq * (1 - liq) / n), lo = 100 * pmax(liq - 1.96 * se, 0), hi = 100 * pmin(liq + 1.96 * se, 1), liq = 100 * liq)
print(liq_by_assets)

figure_1 <- ggplot(liq_by_assets, aes(x = size_label, y = liq, group = 1)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = "grey45", linewidth = 0.5) +
  geom_line(colour = "navy", linewidth = 1.1) +
  geom_point(colour = "navy", size = 2.6) +
  geom_text(aes(y = hi, label = paste0("n=", trimws(format(n, big.mark = ",")))), vjust = -0.9, size = 3, colour = "grey30") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(x = "Estimated total assets, USD", y = "Liquidation share, %") + paper_theme
ggsave("output/Figure_1.pdf", figure_1, width = 7.6, height = 4.4)

# Figure C.1: duration of closed Chapter 11 cases, firms with more than $100k in assets.
# Days per million USD use the midpoint of the size class.
midpoints <- c("5e+05" = 3e5, "1e+06" = 7.5e5, "1e+07" = 5.5e6, "5e+07" = 3e7, "1e+08" = 7.5e7, "5e+08" = 3e8, "1e+09" = 7.5e8, "5e+09" = 3e9)
duration <- idb %>% filter(chapter == 11, closed == 1, size > 1e5, !is.na(case_length)) %>%
  mutate(days_per_m = case_length / midpoints[as.character(size)] * 1e6) %>%
  group_by(size_label) %>%
  summarise(n = n(), days = mean(case_length), se = sd(case_length) / sqrt(n), days_per_m = mean(days_per_m), .groups = "drop")
print(duration)
in_text("2", "Average days in Chapter 11, lowest across size classes", min(duration$days))
in_text("2", "Average days in Chapter 11, highest across size classes", max(duration$days))

panel_days <- ggplot(duration, aes(size_label, days, group = 1)) +
  geom_errorbar(aes(ymin = days - 1.96 * se, ymax = days + 1.96 * se), width = 0.15, colour = "grey45") +
  geom_line(colour = "navy", linewidth = 1.1) + geom_point(colour = "navy", size = 2.6) +
  geom_text(aes(y = days + 1.96 * se, label = paste0("n=", trimws(format(n, big.mark = ",")))), vjust = -0.9, size = 3, colour = "grey30") +
  scale_y_continuous(limits = c(0, 1600), breaks = seq(0, 1600, 400), expand = c(0, 0)) +
  labs(x = "Estimated total assets, USD", y = "Days in Chapter 11") + paper_theme
panel_scaled <- ggplot(duration, aes(size_label, days_per_m, group = 1)) +
  geom_line(colour = "navy", linewidth = 1.1) + geom_point(colour = "navy", size = 2.6) +
  scale_y_log10(breaks = 10^(-1:4), labels = c("0.1", "1", "10", "100", "1,000", "10,000"), limits = c(0.1, 1e4)) +
  labs(x = "Estimated total assets, USD", y = "Days per million USD of assets (log scale)") + paper_theme
ggsave("output/Figure_C1.pdf", plot_grid(panel_days, panel_scaled, ncol = 2), width = 11, height = 4.6)

# Table D.1, Panel B: share of liquidations up to and above $100m in assets
panel_b <- idb %>% filter(!is.na(assets)) %>% group_by(small = assets <= 1e8) %>% summarise(value = 100 * mean(chapter == 7), .groups = "drop")

# Section 6: filings for reorganization by firms with liabilities up to $10m, before and after the SBRA
sbra <- idb %>% filter(liabilities <= 1e7) %>% group_by(year_filed) %>% summarise(ch11 = 100 * mean(ORGFLCHP == 11), .groups = "drop")
filed_2019 <- sbra$ch11[sbra$year_filed == 2019]
filed_2024 <- sbra$ch11[sbra$year_filed == 2024]
in_text("6", "Firms with liabilities up to $10m that file under Chapter 11, 2019, %", filed_2019)
in_text("6", "Firms with liabilities up to $10m that file under Chapter 11, 2024, %", filed_2024)
# confirmation rates: 32.9% before the SBRA, 21 percentage points higher under Subchapter V (Hotchkiss, Iverson and Zheng, 2026)
in_text("6", "Implied share of reorganized firms, 2019, %", filed_2019 * 0.329)
in_text("6", "Implied share of reorganized firms, 2024, %", filed_2024 * (0.329 + 0.21))

# Figure 2: share of liquidations by total liabilities
liq_by_liabilities <- idb %>% filter(!is.na(liabilities)) %>% mutate(upper = ifelse(liabilities > 1e9, Inf, liabilities)) %>%
  group_by(upper) %>% summarise(cases = n(), liquidated = 100 * mean(chapter == 7), .groups = "drop")
write_csv(liq_by_liabilities, "output/liquidation_by_size.csv")


# 2: Compustat-Capital IQ sample -----------------------------------------------------------------------------------
# firm-quarters in which Capital IQ and Compustat report similar total debt (within 30%), without capital leases

firms_all <- readRDS("processed/flevel.RDS") %>% filter(year <= 2024)
flevel    <- firms_all %>% filter(in_sample)
in_text("C.1", "Firm-quarters outside of the sample, %", 100 * (1 - nrow(flevel) / sum(!is.na(firms_all$debt_ratio))))

dlevel <- readRDS("processed/dlevel_cleaned.RDS") %>% filter(year <= 2024, debttext != "Capital leases") %>%
  semi_join(flevel, by = c("companyid", "year", "quarter"))

in_text("E.1", "Debt contracts", n_distinct(dlevel$id))
in_text("E.1", "Firms", n_distinct(flevel$companyid))
in_text("E.1", "CF-based share of contracts, %", 100 * mean(dlevel %>% group_by(id) %>% summarise(CF = first(CF)) %>% pull(CF)))
in_text("E.1", "CF-based share of debt volume, %", 100 * sum(flevel$CF_val) / sum(flevel$CF_val + flevel$AB_val))

# contracts of a firm in the same quarter, with capital leases
holdings <- readRDS("processed/dlevel_full.RDS") %>% filter(year <= 2024) %>% group_by(companyid, year, quarter) %>%
  summarise(several = n() > 1, both_types = any(AB == 1) & any(CF == 1), .groups = "drop")
in_text("3.2.3", "Firm-quarters with more than one debt contract, %", 100 * mean(holdings$several))
in_text("3.2.3", "Firm-quarters with asset-based and CF-based debt, %", 100 * mean(holdings$both_types))

canada <- flevel %>% group_by(companyid) %>% summarise(canada = first(country) == "Canada")
in_text("4", "Canadian firms, % of firms", 100 * mean(canada$canada))
in_text("4", "Canadian firms, % of total liabilities", 100 * sum(flevel$liabilities[flevel$country == "Canada"], na.rm = TRUE) / sum(flevel$liabilities, na.rm = TRUE))

cf_by_year <- flevel %>% group_by(year) %>% summarise(CFshare = 100 * sum(CF_val) / sum(CF_val + AB_val))
print(cf_by_year)
in_text("C.2", "CF-based share of debt volume, 2010, %", cf_by_year$CFshare[cf_by_year$year == 2010])
in_text("C.2", "CF-based share of debt volume, 2024, %", cf_by_year$CFshare[cf_by_year$year == 2024])


# 3: Summary statistics --------------------------------------------------------------------------------------------
# Table C.3

distribution <- function(x) c(mean(x, na.rm = TRUE), quantile(x, c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)) %>%
  setNames(c("Mean", "p10", "p25", "Median", "p75", "p90"))

table_c3 <- bind_rows(
  "Total Assets (millions USD)"   = distribution(flevel$assets),
  "Qtr. Revenue (millions USD)"   = distribution(flevel$revenue),
  "Employees (thousands)"         = distribution(flevel$emp),
  "Firm Age (years)"              = distribution(flevel$age),
  "Cash to Assets (Liquidity)"    = distribution(flevel$liq),
  "Debt to Assets (Leverage)"     = distribution(flevel$levrg),
  "Debt to Collateral"            = distribution(flevel$d2c),
  "Asset Pledgeability (%)"       = distribution(100 * flevel$pledge),
  "Total debt (millions USD)"     = distribution(flevel$value),
  "CF-share"                      = distribution(flevel$CFshare),
  "Average Maturity (years)"      = distribution(flevel$maturity / 4),
  "Average Interest Rate (%)"     = distribution(flevel$intrate),
  "Average Spread"                = distribution(flevel$spread),
  "Contract Value (millions USD)" = distribution(dlevel$value / 1e6),
  "Maturity (years)"              = distribution(dlevel$matumax / 4),
  "Interest Rate (%)"             = distribution(dlevel$intrate),
  "Credit Spread"                 = distribution(dlevel$spread), .id = "variable") %>%
  mutate(panel = rep(c("A: Firm level", "B: Debt contracts"), c(13, 4)), .before = 1)
print(table_c3)
write_csv(table_c3, "output/Table_C3.csv")


# 4: Credit spreads by firm size and debt type ---------------------------------------------------------------------
# new contracts in the quarter of issuance; small firms have total assets of up to $100m

log_na <- function(x) if_else(x > 0, log(x), NA_real_)

issuances <- readRDS("processed/dlevel_full.RDS") %>% filter(year <= 2024) %>%
  group_by(companyid, yq) %>% mutate(n_contracts = n()) %>% ungroup() %>%
  filter(inflow == 1) %>%
  mutate(ranking   = relevel(factor(ranking), ref = "A+"),
         sic_group = factor(sic_group),
         dateper   = factor(dateper),
         lemp      = log_na(emp),
         lage      = log_na(age),
         lebitda   = sign(ebitda) * log(abs(ebitda) + 1),
         small     = lassets <= 8)

# Table D.1
panel_a <- issuances %>% filter(!is.na(small)) %>% group_by(small, CF) %>% summarise(value = mean(spread, na.rm = TRUE), .groups = "drop")
table_d1 <- bind_rows(
  panel_a %>% mutate(item = ifelse(CF == 1, "Spread, CF-based (%)", "Spread, asset-based (%)")) %>% select(item, small, value),
  panel_b %>% mutate(item = "Share liquidated (%)")) %>%
  mutate(size = ifelse(small, "up to 100M USD", "above 100M USD")) %>% select(-small) %>%
  pivot_wider(names_from = size, values_from = value) %>% select(item, "up to 100M USD", "above 100M USD")
print(table_d1)
write_csv(table_d1, "output/Table_D1.csv")

spread_small <- panel_a %>% filter(small) %>% arrange(CF) %>% pull(value)
in_text("D", "CF-based minus asset-based spread, assets up to $100m, pp", spread_small[2] - spread_small[1])

# premium on CF-based debt of small firms, with the controls of Table E.1
controls <- "lebitda + lassets + pledge + levrg + lage + lemp + n_contracts + CFshare + sic_group + ranking + dateper"
premium  <- lm_robust(as.formula(paste("spread ~ CF +", controls)), data = droplevels(filter(issuances, small)), se_type = "stata")
in_text("D", "Premium on CF-based debt with controls, assets up to $100m, pp", coef(premium)["CF"])
in_text("D", "Premium on CF-based debt with controls, p-value", premium$p.value["CF"])


# 5: Determinants of credit spreads --------------------------------------------------------------------------------
# Table E.1: robust standard errors, quarter fixed effects

spread_eq <- as.formula(paste("spread ~", controls))
regressions <- list(All = lm_robust(spread_eq, data = issuances, se_type = "stata"),
                    CF  = lm_robust(spread_eq, data = droplevels(filter(issuances, CF == 1)), se_type = "stata"),
                    AB  = lm_robust(spread_eq, data = droplevels(filter(issuances, CF == 0)), se_type = "stata"))

term_labels <- c(lebitda = "Log of EBITDA", lassets = "Log of Assets", pledge = "Pledgeability", levrg = "Leverage", lage = "Log of Age",
                 lemp = "Log of Employees", n_contracts = "Num. Contracts", CFshare = "CF-share",
                 "sic_groupConstruction" = "Construction", "sic_groupManufacturing" = "Manufacturing", "sic_groupMining" = "Mining",
                 "sic_groupRetail Trade" = "Retail Trade", "sic_groupServices" = "Services",
                 "sic_groupTransportation & P.U" = "Transportation and Public Utilities", "sic_groupWholesale Trade" = "Wholesale Trade",
                 rankingA = "Ranking: A", "rankingA-" = "Ranking: A-", "rankingB+" = "Ranking: B+", rankingB = "Ranking: B",
                 "rankingB-" = "Ranking: B-", rankingC = "Ranking: C", rankingD = "Ranking: D")
table_e1 <- imap(regressions, ~ tibble(term = names(coef(.x)), est = coef(.x), se = .x$std.error, p = .x$p.value) %>%
                   filter(term %in% names(term_labels)) %>%
                   transmute(variable = term_labels[term],
                             value = paste0(sprintf("%.3f", est), case_when(p < 0.01 ~ "***", p < 0.05 ~ "**", p < 0.1 ~ "*", TRUE ~ "")),
                             se = sprintf("%.3f", se)) %>%
                   rename_with(~ paste(.y, .x), .cols = -variable, .y = .y)) %>%
  reduce(full_join, by = "variable") %>%
  arrange(match(variable, term_labels)) %>%
  bind_rows(tibble(variable = "Observations", `All value` = as.character(regressions$All$nobs), `CF value` = as.character(regressions$CF$nobs),
                   `AB value` = as.character(regressions$AB$nobs)),
            tibble(variable = "R-squared", `All value` = sprintf("%.3f", regressions$All$r.squared), `CF value` = sprintf("%.3f", regressions$CF$r.squared),
                   `AB value` = sprintf("%.3f", regressions$AB$r.squared)))
print(table_e1, n = Inf, width = Inf)
write_csv(table_e1, "output/Table_E1.csv", na = "")


# 6: Calibration targets -------------------------------------------------------------------------------------------
# Table 2. Small firms have total liabilities of up to $100m; firms with up to $100k are not in the sample.
# All moments are averages over the Compustat-Capital IQ firm-quarters. The liquidation probability comes from the IDB:
# the share of liquidations in each bracket of total liabilities, weighted by the share of firm-quarters in the bracket.

brackets <- c(5e5, 1e6, 1e7, 5e7, 1e8, 5e8, 1e9, Inf)

calibration_targets <- function(last_year) {
  firms <- flevel %>% filter(year <= last_year, liabilities * 1e6 > 1e5) %>%
    mutate(small = liabilities <= 100, bracket = brackets[findInterval(liabilities * 1e6, brackets, left.open = TRUE) + 1])
  cases <- idb %>% filter(year_filed <= last_year, liabilities > 1e5) %>%
    mutate(bracket = ifelse(liabilities > 1e9, Inf, liabilities)) %>%
    group_by(bracket) %>% summarise(liquidated = mean(chapter == 7), .groups = "drop")
  firms <- firms %>% left_join(cases, by = "bracket")

  moments <- function(f) c(
    "Debt to collateral"     = mean(f$d2c, na.rm = TRUE),
    "Interest rate"          = mean(f$intrate, na.rm = TRUE),
    "Liquidation prob."      = mean(f$liquidated),
    "CF reliance"            = mean(f$CFshare, na.rm = TRUE),
    "CF-based to total debt" = sum(f$CF_val) / sum(f$CF_val + f$AB_val),
    "Credit spread"          = mean(f$spread, na.rm = TRUE))

  tibble(moment = names(moments(firms)), all = moments(firms), small = moments(filter(firms, small)), large = moments(filter(firms, !small))) %>%
    add_row(moment = "Share of small firms", all = mean(firms$small))
}

calib_targets <- calibration_targets(2024)
print(calib_targets)
write_csv(calib_targets, "output/calib_targets.csv", na = "")

# Appendix C.3: the same moments for 2010-2019
targets_2019 <- calibration_targets(2019)
print(targets_2019)
for (m in targets_2019$moment[1:5]) for (g in c("all", "small", "large"))
  in_text("C.3", paste0(m, ", 2010-2019, ", g, " firms"), targets_2019[[g]][targets_2019$moment == m])


# 7: Saving the numbers in the text --------------------------------------------------------------------------------

print(numbers, n = Inf)
write_csv(numbers, "output/numbers_in_text.csv")
