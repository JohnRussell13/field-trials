# Latin square on goulden.latin: runs the R fit, then plots its results.
# Run from the repo root: .venv/bin/python scripts/02_latin_square/rust.py

# %% 1. Fit in R (writes data/derived/goulden_*.csv)
import subprocess
subprocess.run(["Rscript", "scripts/02_latin_square/rust.R"], check=True)

# %% 2. Load R's results
import pandas as pd
import matplotlib.pyplot as plt

emm = pd.read_csv("data/derived/goulden_emmeans.csv").sort_values("emmean")
dun = pd.read_csv("data/derived/goulden_dunnett.csv").sort_values("estimate")
names = {"A": "A before rains", "B": "B after rains", "C": "C weekly",
         "D": "D drifting, weekly", "E": "E not dusted"}

# %% 3. Plot: left = means with 95% CI, right = Dunnett difference vs E with 95% CI
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))

ax1.errorbar(emm.emmean, emm.trt.map(names),
             xerr=[emm.emmean - emm["lower.CL"], emm["upper.CL"] - emm.emmean],
             fmt="o", capsize=4)
ax1.set_xlabel("yield (mean ± 95% CI)")
ax1.set_title("Treatment means")

dun["label"] = dun.contrast.str[0].map(names)        # "C - E" -> "C weekly"
ax2.errorbar(dun.estimate, dun.label,
             xerr=[dun.estimate - dun["lower.CL"], dun["upper.CL"] - dun.estimate],
             fmt="o", capsize=4, color="C1")
ax2.axvline(0, color="grey", ls="--")                # 0 = no better than undusted
ax2.set_xlabel("yield gain vs E (Dunnett 95% CI)")
ax2.set_title("Does dusting help? CI not touching 0 = yes")

fig.tight_layout()
fig.savefig("figures/02_latin_square.png", dpi=120)
print("saved figures/02_latin_square.png")
