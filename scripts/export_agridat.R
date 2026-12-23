# Export the agridat datasets used in this study to data/raw/<name>.csv
# Run from the repo root: Rscript scripts/export_agridat.R
library(agridat)

sets <- c("yates.oats", "mcconway.turnip", "goulden.latin",
          "gomez.multilocsplitplot", "durban.splitplot",
          "hughes.grapes", "acorsi.grayleafspot",
          "omer.sorghum",   # replaces gomez for multi-site: its rep column is miscoded
          "lee.potatoblight",  # repeated blight scores per plot (AUDPC)
          "cochran.eelworms")  # pre/post pest counts with untreated control (Henderson-Tilton)

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
for (s in sets) {
  d <- get(s)                       # look the dataset up by its name
  out <- file.path("data/raw", paste0(s, ".csv"))
  write.csv(d, out, row.names = FALSE)
  cat(sprintf("%-26s %4d rows  cols: %s\n", s, nrow(d), paste(names(d), collapse = ", ")))
}

# Dose-response data from the drc package (agridat has no good herbicide dose series)
suppressMessages(library(drc))
write.csv(S.alba, "data/raw/S.alba.csv", row.names = FALSE)  # 2 herbicides x 7-8 doses, white mustard
cat(sprintf("%-26s %4d rows  cols: %s\n", "S.alba", nrow(S.alba), paste(names(S.alba), collapse = ", ")))

# Meta-analysis data: 35 white-mold fungicide trials (agridat; trt T01 = untreated check, verified:
# T01 incidence equals the authors' inc_check column in all 35 studies, github emdelponte/paper-white-mold-meta-analysis)
write.csv(lehner.soybeanmold, "data/raw/lehner.soybeanmold.csv", row.names = FALSE)

# ML with leave-site-out / leave-year-out: barley yields + monthly weather at 6 Minnesota sites (weather 1927-1936)
write.csv(minnesota.barley.yield,   "data/raw/minnesota.barley.yield.csv",   row.names = FALSE)
write.csv(minnesota.barley.weather, "data/raw/minnesota.barley.weather.csv", row.names = FALSE)
