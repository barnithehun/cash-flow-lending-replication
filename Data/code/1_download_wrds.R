# DOWNLOAD: COMPUSTAT NORTH AMERICA AND S&P CAPITAL IQ FROM WRDS, 2000-2024
#
# Needs a WRDS account with access to Compustat and Capital IQ. The user name and password are read from the
# environment variables WRDS_USER and WRDS_PASSWORD (for example in a .Renviron file).
#
# Outputs in raw/wrds/:
#   exrate.csv             quarterly average exchange rates (Capital IQ)
#   capiq_YYYY_YYYY.csv    debt contracts (Capital IQ, Capital Structure), one file for two years
#   comps_YYYY_YYYY.csv    quarterly firm data (Compustat Fundamentals Quarterly), one file for two years

library(tidyverse)
library(RPostgres)

wrds <- dbConnect(Postgres(), host = "wrds-pgdata.wharton.upenn.edu", port = 9737, dbname = "wrds", sslmode = "require",
                  user = Sys.getenv("WRDS_USER"), password = Sys.getenv("WRDS_PASSWORD"))

dir.create("raw/wrds", recursive = TRUE, showWarnings = FALSE)

# the data are downloaded in two-year blocks to save memory
start_year     <- 2000
end_year       <- 2024
year_increment <- 2


# 1: Exchange rates ------------------------------------------------------------------------------------------------

exrate <- dbGetQuery(wrds, "SELECT currencyid,
                                   EXTRACT(YEAR FROM pricedate) AS year,
                                   EXTRACT(QUARTER FROM pricedate) AS quarter,
                                   AVG(priceclose) AS avg_priceclose
                            FROM ciq.ciqexchangerate
                            GROUP BY currencyid, year, quarter
                            HAVING EXTRACT(YEAR FROM pricedate) > 2000")
write_csv(exrate, "raw/wrds/exrate.csv")


# 2: Capital IQ, debt contracts ------------------------------------------------------------------------------------

capiq_from_to <- function(start_date, end_date) {
  query <- paste0("SELECT a.companyname, a.companyid, a.componentid, a.periodenddate, a.filingdate, a.capitalstructuredescription,
                          a.descriptiontext, a.dataitemvalue, a.unittypeid, a.issuedcurrencyid, a.maturityhigh, a.interestratehighvalue,
                          a.interestratebenchmarktypeid, a.securedtypeid, a.gvkey, a.capitalstructuresubtypeid,
                          b.countryid, b.yearfounded, b.zipcode,
                          c.country, c.isocountry3, c.region
                   FROM ciq.wrds_debt a
                   LEFT JOIN ciq.ciqcompany b ON a.companyid = b.companyid
                   LEFT JOIN ciq.ciqcountrygeo c ON b.countryid = c.countryid
                   WHERE periodenddate BETWEEN '", start_date, "' AND '", end_date, "'")
  capiq <- dbGetQuery(wrds, query)
  write.csv(capiq, paste0("raw/wrds/capiq_", substr(start_date, 1, 4), "_", substr(end_date, 1, 4), ".csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}


# 3: Compustat, quarterly firm data --------------------------------------------------------------------------------

comps_from_to <- function(start_date, end_date) {
  query <- paste0("SELECT a.conm, a.datadate, a.gvkey, a.curcdq, a.ppegtq, a.sppey, a.dpq, a.dlttq, a.dlcq, a.dvpq, a.cdvcy, a.pdvcy,
                          a.prstkcy, a.cheq, a.saley, a.prccq, a.cshoq, a.actq, a.atq, a.lctq, a.ltq, a.oibdpq, a.xintq, a.invtq,
                          a.rectq, a.ppentq, a.ibq, a.cogsq, a.xsgaq, a.dvy, a.dpactq, a.chq, a.capxy, a.revtq, a.indfmt,
                          b.sic, b.spcsrc, b.loc
                   FROM comp.fundq a
                   LEFT JOIN comp.company b ON a.gvkey = b.gvkey
                   WHERE datadate BETWEEN '", start_date, "' AND '", end_date, "'")
  compsq <- dbGetQuery(wrds, query)

  # employment is only reported once a year
  query <- paste0("SELECT gvkey, datadate, emp, dm
                   FROM comp.co_afnd1
                   WHERE datadate BETWEEN '", start_date, "' AND '", end_date, "'")
  compsy <- dbGetQuery(wrds, query) %>% filter(!is.na(emp) & !is.na(dm)) %>% mutate(year = year(datadate)) %>% select(-datadate)

  comps <- compsq %>% mutate(year = year(datadate), qtr = quarter(datadate)) %>% left_join(compsy, by = c("gvkey", "year"))
  write.csv(comps, paste0("raw/wrds/comps_", substr(start_date, 1, 4), "_", substr(end_date, 1, 4), ".csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

for (i in seq(start_year, end_year, year_increment)) {
  start_date <- paste0(i, "-01-01")
  end_date   <- paste0(i + year_increment - 1, "-12-31")
  capiq_from_to(start_date, end_date)
  comps_from_to(start_date, end_date)
  print(i)
}

dbDisconnect(wrds)
