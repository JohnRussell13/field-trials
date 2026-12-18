# Field-trial statistics

Worked analyses of designed agricultural field trials: split-plot, Latin square
and multi-location designs, mixed models, multiple comparisons, and (later)
efficacy and disease outcomes with GLMMs and dose-response models.

Data: public datasets from the R package [`agridat`](https://cran.r-project.org/package=agridat),
exported to `data/raw/` by `scripts/export_agridat.R`.

## Layout

- `setup/setup_vm.sh` – rebuilds the environment (Arch Linux, R, Python venv)
- `scripts/NN_topic/` – one folder per case: analysis scripts (Python, `# %%` cells) and R export/fit scripts
- `data/raw/` – exported CSVs
- `figures/` – figures produced by the scripts

## Run

```
bash setup/setup_vm.sh
.venv/bin/python scripts/01_split_plot/oats.py
```
