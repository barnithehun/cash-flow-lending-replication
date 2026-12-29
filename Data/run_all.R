# RUNS THE DATA PART OF THE REPLICATION PACKAGE (from this folder: Rscript run_all.R)

steps <- c("code/1_download_wrds.R",             # WRDS account needed, several hours
           "code/2_clean_compustat_capiq.R",     # about 45 minutes
           "code/3_clean_bankruptcies.R",        # about 5 minutes
           "code/4_results.R")                   # less than a minute

for (s in steps) {
  cat("\n#####", s, "#####\n")
  source(s, local = new.env(), encoding = "UTF-8")
}
