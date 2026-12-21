#!/usr/bin/env bash
# Rebuild the field-trials environment on a fresh headless Arch VM.
# Run from the repo root: bash setup/setup_vm.sh
set -euo pipefail
cd "$(dirname "$0")/.."

# 1. System packages (needs sudo; run this line yourself if the script stops here)
#    r: R itself; gcc-fortran: R packages with Fortran code; cmake: nloptr (lme4 dep)
sudo pacman -Syu --needed --noconfirm r gcc-fortran cmake

# 2. R user library
mkdir -p ~/R/library
grep -q '^R_LIBS_USER=' ~/.Renviron 2>/dev/null || echo 'R_LIBS_USER=~/R/library' >> ~/.Renviron
Rscript -e 'install.packages(c("agridat","lme4","lmerTest","pbkrtest","drc","emmeans",
                               "metafor","ordinal","MCMCglmm"),
                             lib = Sys.getenv("R_LIBS_USER"),
                             repos = "https://cloud.r-project.org",
                             Ncpus = parallel::detectCores())'
# glmmTMB: one huge C++ file; with Arch's default flags (LTO, -g) and parallel jobs
# it gets OOM-killed on a 7 GB VM. Build it alone with lighter flags.
MAKEFLAGS=-j1 R_MAKEVARS_USER="$PWD/setup/Makevars.lowmem" \
  Rscript -e 'install.packages("glmmTMB", lib = Sys.getenv("R_LIBS_USER"),
                               repos = "https://cloud.r-project.org", Ncpus = 1)'

# 3. Python venv
python3 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install pandas numpy scipy statsmodels scikit-learn matplotlib

# 4. Export the agridat datasets to data/raw/
Rscript scripts/export_agridat.R
