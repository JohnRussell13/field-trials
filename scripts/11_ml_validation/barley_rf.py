# Case 10: random forest for barley yield from variety + weather; how the CV split changes the verdict
# Run from the repo root: .venv/bin/python scripts/11_ml_validation/barley_rf.py
# %% 1. Data: one row = variety x site x year mean yield (bu/ac), 1927-1936 (years with weather)
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold, LeaveOneGroupOut

y = pd.read_csv("data/raw/minnesota.barley.yield.csv").rename(columns={"yield": "yld"})
y = y[y.year.between(1927, 1936)]
w = pd.read_csv("data/raw/minnesota.barley.weather.csv")
w = w[w.mo.between(4, 7)]                                    # growing season Apr-Jul
# wide: one row per site-year, columns like precip_4 ... max_7
ww = w.pivot_table(index=["site", "year"], columns="mo", values=["precip", "max", "min", "cdd"])
ww.columns = [f"{v}_{m}" for v, m in ww.columns]
d = y.merge(ww.reset_index(), on=["site", "year"], how="inner")
wcols = list(ww.columns)
X = pd.concat([d[wcols], pd.get_dummies(d.gen_name, prefix="gen", dtype=float)], axis=1)
print(f"{len(d)} rows, {d.groupby(['site','year']).ngroups} site-years, "
      f"{len(wcols)} weather features, {X.shape[1]-len(wcols)} variety dummies; yield SD {d.yld.std():.1f}")

# %% 2. One CV loop for any split: returns RMSE of the forest and of the variety-mean baseline
def cv(splitter, groups=None, leaf=1):
    pred_rf, pred_base = np.empty(len(d)), np.empty(len(d))
    for tr, te in splitter.split(X, d.yld, groups):
        rf = RandomForestRegressor(n_estimators=500, min_samples_leaf=leaf, random_state=1, n_jobs=-1)
        rf.fit(X.iloc[tr], d.yld.iloc[tr])
        pred_rf[te] = rf.predict(X.iloc[te])
        gmean = d.iloc[tr].groupby("gen_name").yld.mean()          # baseline: variety mean, no weather
        pred_base[te] = d.gen_name.iloc[te].map(gmean).fillna(d.yld.iloc[tr].mean()).values
    rmse = lambda p: np.sqrt(np.mean((d.yld - p) ** 2))
    return rmse(pred_rf), rmse(pred_base), pred_rf

schemes = {
    "random 5-fold (rows)": (KFold(5, shuffle=True, random_state=1), None),
    "leave-one-year-out":   (LeaveOneGroupOut(), d.year),
    "leave-one-site-out":   (LeaveOneGroupOut(), d.site),
}
res, preds = [], {}
for name, (sp, g) in schemes.items():
    for leaf in (1, 20):
        r_rf, r_base, p = cv(sp, g, leaf)
        res.append((name, leaf, r_rf, r_base)); preds[(name, leaf)] = p
res = pd.DataFrame(res, columns=["scheme", "min_leaf", "RMSE_forest", "RMSE_variety_mean"])
print("\n== RMSE (bu/ac); lower = better\n", res.round(2).to_string(index=False))

# %% 3. Why random rows leak: most yield variation is BETWEEN site-years, and the 16 weather values
# are identical for every variety in a site-year, so they act as a site-year ID ("fingerprint")
sy_mean = d.groupby(["site", "year"]).yld.transform("mean")
print(f"\nSD of site-year means {sy_mean.std():.1f}  vs  SD within site-year {(d.yld - sy_mean).std():.1f}")

# %% 4. Figure: predicted vs observed, random rows vs leave-site-out (min_leaf = 1)
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), sharex=True, sharey=True)
sites = d.site.unique(); cmap = plt.get_cmap("tab10")
for a, name in zip(ax, ["random 5-fold (rows)", "leave-one-site-out"]):
    p = preds[(name, 1)]
    for i, s in enumerate(sites):
        m = d.site == s
        a.scatter(d.yld[m], p[m], s=10, color=cmap(i), label=s)
    a.plot([0, 80], [0, 80], "k--", lw=1)
    r = np.sqrt(np.mean((d.yld - p) ** 2))
    a.set_title(f"{name}: RMSE {r:.1f}"); a.set_xlabel("observed yield (bu/ac)")
ax[0].set_ylabel("predicted yield"); ax[1].legend(fontsize=7, frameon=False)
plt.tight_layout(); plt.savefig("figures/11_ml_cv.png", dpi=120)

# %% 5. Split c (leave site AND year out) for four models
# Test = one site-year cell; train = rows from neither that site nor that year (drop its row + column)
import statsmodels.formula.api as smf
w_all = pd.read_csv("data/raw/minnesota.barley.weather.csv")
summ = (w_all[w_all.mo.between(4, 7)].groupby(["site", "year"])
        .apply(lambda g: pd.Series({
            "rain": g.precip.sum(),                              # Apr-Jul rain (inches)
            "tmax_jj": g.loc[g.mo.isin([6, 7]), "max"].mean(),   # Jun-Jul mean daily max (F), grain fill heat
            "cdd_jj": g.loc[g.mo.isin([6, 7]), "cdd"].sum()}))   # Jun-Jul cooling degree days
        .reset_index())
d = d.merge(summ, on=["site", "year"])
scols = ["rain", "tmax_jj", "cdd_jj"]
d["sy"] = d.site + "_" + d.year.astype(str)

out = {k: np.empty(len(d)) for k in ["baseline", "forest_rows", "forest_siteyear", "mixed_model"]}
n_train_sy = []
for s, t in d[["site", "year"]].drop_duplicates().values:
    te = ((d.site == s) & (d.year == t)).values
    tr = ((d.site != s) & (d.year != t)).values
    dtr, dte = d[tr], d[te]
    n_train_sy.append(dtr.sy.nunique())
    # variety effects from training rows: deviation of each variety from its site-year mean
    dev = (dtr.yld - dtr.groupby("sy").yld.transform("mean")).groupby(dtr.gen_name).mean()
    gdev = dte.gen_name.map(dev).fillna(0).values
    # (1) baseline: training variety means
    gm = dtr.groupby("gen_name").yld.mean()
    out["baseline"][te] = dte.gen_name.map(gm).fillna(dtr.yld.mean()).values
    # (2) forest on rows: variety dummies + 16 monthly weather columns (as before)
    rf = RandomForestRegressor(n_estimators=300, random_state=1, n_jobs=-1).fit(X[tr], d.yld[tr])
    out["forest_rows"][te] = rf.predict(X[te])
    # (3) forest at the right level: 1 row per site-year (mean yield ~ 16 weather columns), + variety deviation
    sytr = dtr.groupby("sy").agg(yld=("yld", "mean"), **{c: (c, "first") for c in wcols})
    rf2 = RandomForestRegressor(n_estimators=300, random_state=1, n_jobs=-1).fit(sytr[wcols], sytr.yld)
    out["forest_siteyear"][te] = rf2.predict(dte[wcols].iloc[:1])[0] + gdev
    # (4) mixed model: variety + 3 weather summaries, random intercept per site-year (its fingerprint, modelled)
    mm = smf.mixedlm("yld ~ C(gen_name) + rain + tmax_jj + cdd_jj", dtr, groups=dtr.sy).fit(reml=True)
    fe = mm.fe_params
    base = fe["Intercept"] + sum(fe[c] * dte[c].values for c in scols)   # new site-year: random effect = 0
    gfx = dte.gen_name.map(lambda g: fe.get(f"C(gen_name)[T.{g}]", 0.0)).values
    out["mixed_model"][te] = base + gfx

print(f"\n== Split c: 57 rounds, training uses {np.mean(n_train_sy):.0f} site-years on average (of 57)")
for k, p in out.items():
    r = np.sqrt(np.mean((d.yld - p) ** 2))
    print(f"{k:16s} RMSE {r:5.2f}   R2 {1 - r**2 / d.yld.var(ddof=0):5.2f}")
