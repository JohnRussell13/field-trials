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
