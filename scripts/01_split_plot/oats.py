# Split-plot on yates.oats (Rothamsted 1931)
# Main plots: variety (gen, 3 levels), randomised within each of 6 blocks.
# Sub-plots: nitrogen (nitro, 4 levels), randomised within each main plot.
# 6 blocks x 3 main plots x 4 sub-plots = 72 sub-plots.
# Run: .venv/bin/python scripts/01_split_plot/oats.py

# %% Load
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
from scipy import stats

d = pd.read_csv("data/raw/yates.oats.csv").rename(columns={"yield": "y"})
d["nitro"] = d["nitro"].astype(str)                 # treat N as a factor, not a slope
d["wp"] = d["block"] + ":" + d["gen"]               # main (whole) plot id: 18 of them
print(d.groupby("wp").size().describe()[["count", "min", "max"]])  # 18 main plots x 4 sub-plots

# %% 1. The problem: one error term for everything
# Treat all 72 sub-plots as independent. Every F uses the same residual MS.
naive = smf.ols("y ~ block + gen * nitro", data=d).fit()
a_naive = anova_lm(naive)
print("\nNAIVE ANOVA (one error term)\n", a_naive.round(3))

# %% 2. The fix: two error strata
# Add the main-plot term block:gen. It has 10 df (5 blocks-1 x 3 gen-1) and is
# the error for anything that varies only BETWEEN main plots (gen).
# What is left (45 df) is the sub-plot error, for nitro and gen:nitro.
full = smf.ols("y ~ block + gen + block:gen + nitro + gen:nitro", data=d).fit()
a = anova_lm(full)
print("\nANOVA WITH THE MAIN-PLOT STRATUM\n", a.round(3))
# anova_lm still divides EVERY row by the Residual MS. That is right for nitro and
# gen:nitro (sub-plot effects) but wrong for gen: its F must use block:gen.

ms = a["mean_sq"]; df = a["df"]
F_gen = ms["gen"] / ms["block:gen"]
p_gen = stats.f.sf(F_gen, df["gen"], df["block:gen"])
F_gen_naive = ms["gen"] / ms["Residual"]
p_gen_naive = stats.f.sf(F_gen_naive, df["gen"], df["Residual"])
print(f"\ngen vs sub-plot residual  : F({df['gen']:.0f},{df['Residual']:.0f}) = {F_gen_naive:.2f}, p = {p_gen_naive:.3f}   <- wrong")
print(f"gen vs main-plot error    : F({df['gen']:.0f},{df['block:gen']:.0f}) = {F_gen:.2f}, p = {p_gen:.3f}   <- right")

# Expected mean squares (b=6 blocks, a=3 gen, n=4 nitro levels per main plot):
#   E[MS gen]        = s2_e + 4*s2_w + 24*theta_gen
#   E[MS block:gen]  = s2_e + 4*s2_w                    <- same as gen when theta_gen = 0
#   E[MS residual]   = s2_e
# Under H0 (no variety effect) MS_gen estimates s2_e + 4*s2_w, so dividing it by
# MS_residual (= s2_e) gives a ratio that is > 1 even when varieties are equal.
# Method-of-moments variance components:
s2_e = ms["Residual"]
s2_w = (ms["block:gen"] - ms["Residual"]) / 4
print(f"\nvariance components (ANOVA): s2_w (main plot) = {s2_w:.1f}, s2_e (sub-plot) = {s2_e:.1f}")
print(f"under H0 the naive F for gen is inflated by about (s2_e + 4 s2_w)/s2_e = {(s2_e + 4*s2_w)/s2_e:.2f}")

# %% 3. Same model as a mixed model
# Main plot as a random intercept: y = fixed effects + u_wp + e,  u_wp ~ N(0, s2_w).
# Block stays fixed (6 levels, part of the design). REML estimates s2_w and s2_e.
# C(nitro, Sum): sum-to-zero coding, so the gen coefficients are variety effects
# AVERAGED over N. With the default treatment coding they would be variety effects
# at N = 0 only, and the Wald test below would answer a different question.
mm = smf.mixedlm("y ~ block + gen * C(nitro, Sum)", data=d, groups="wp", re_formula="1").fit(reml=True)
print("\n", mm.summary())
print(f"REML: s2_w = {mm.cov_re.iloc[0, 0]:.1f}, s2_e = {mm.scale:.1f}  (balanced data -> equal to the ANOVA estimates)")

# Wald test for gen (2 coefficients). statsmodels reports a chi2 with infinite
# denominator df. The correct reference is F with the main-plot df (10).
names = [c for c in mm.params.index if c.startswith("gen[") and ":" not in c]
L = np.zeros((len(names), len(mm.fe_params)))
for i, nm in enumerate(names):
    L[i, list(mm.fe_params.index).index(nm)] = 1
b = L @ mm.fe_params.values
V = L @ mm.cov_params().loc[mm.fe_params.index, mm.fe_params.index].values @ L.T
W = float(b @ np.linalg.solve(V, b))
F_mm = W / len(names)
print(f"mixed model, gen: Wald F = {F_mm:.2f};  p with df (2, inf) = {stats.chi2.sf(W, 2):.3f};  "
      f"p with df (2, 10) = {stats.f.sf(F_mm, 2, 10):.3f}")

# %% 4. Field map: what a main plot is, physically
gen_col = {"GoldenRain": "#e8b04a", "Marvellous": "#6aa5d8", "Victory": "#8cc084"}
fig, axes = plt.subplots(1, 2, figsize=(10, 9))
for ax, what in zip(axes, ["design", "yield"]):
    norm = plt.Normalize(d.y.min(), d.y.max())
    for _, r in d.iterrows():
        fc = gen_col[r.gen] if what == "design" else plt.cm.viridis(norm(r.y))
        ax.add_patch(Rectangle((r.col - 0.5, r.row - 0.5), 1, 1, fc=fc, ec="white", lw=0.5))
        lab = r.nitro if what == "design" else f"{r.y:.0f}"
        ax.text(r.col, r.row, lab, ha="center", va="center", fontsize=8,
                color="black" if what == "design" else "white")
    for wp, g in d.groupby("wp"):           # outline each main plot
        ax.add_patch(Rectangle((g.col.min() - 0.5, g.row.min() - 0.5),
                               g.col.max() - g.col.min() + 1, g.row.max() - g.row.min() + 1,
                               fill=False, ec="black", lw=3.5))
    for bl, g in d.groupby("block"):        # outline and label each block
        ax.add_patch(Rectangle((g.col.min() - 0.5, g.row.min() - 0.5),
                               g.col.max() - g.col.min() + 1, g.row.max() - g.row.min() + 1,
                               fill=False, ec="red", lw=5))
        left = g.col.min() == 1               # label blocks outside the field edge
        ax.text(-0.35 if left else 4.7, g.row.mean(), bl, color="red", ha="right" if left else "left",
                va="center", fontsize=10, fontweight="bold", clip_on=False)
    ax.set_xlim(0.5, 4.5); ax.set_ylim(18.5, 0.5); ax.set_aspect(28.4 / 44)  # true plot shape
    ax.set_xticks(range(1, 5)); ax.set_yticks(range(1, 19)); ax.set_xlabel("column"); ax.set_ylabel("row")
axes[0].set_title("Design: colour = variety (main plot),\nnumber = N cwt/acre (sub-plot)")
axes[1].set_title("Yield (1/4 lb per sub-plot)")
handles = [Rectangle((0, 0), 1, 1, fc=c) for c in gen_col.values()]
axes[0].legend(handles, gen_col.keys(), loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=3, frameon=False)
fig.suptitle("yates.oats: red = block, black = main plot (one variety, 4 N levels)")
fig.tight_layout()
fig.savefig("figures/01_split_plot_field.png", dpi=130)
print("\nsaved figures/01_split_plot_field.png")
