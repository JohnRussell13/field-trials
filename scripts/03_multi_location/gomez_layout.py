# Schematic field layout of gomez.multilocsplitplot AS DOCUMENTED (3 locations x 2 reps,
# N on strips, variety on half-strips). Dataset itself was dropped: its rep column is miscoded.
# Strip order is illustrative only (the real randomisation is not in the data).
# Run from the repo root: .venv/bin/python scripts/03_multi_location/gomez_layout.py

# %%
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

N = [0, 30, 60, 90, 120, 150]
cmap = plt.get_cmap("Greens")
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))

for li, ax in enumerate(axes):
    for r in range(2):                                  # rep R1 (top), R2 (bottom)
        y0 = 1 - r                                      # each rep is one row of 6 strips
        order = N if r == 0 else N[::-1]                # illustrative order only
        for s, n in enumerate(order):
            for g in range(2):                          # two halves: G1 | G2
                hl = (li == 0 and r == 0 and n == 60)   # highlight one strip
                ax.add_patch(Rectangle((s + g * 0.5, y0), 0.5, 0.9,
                             facecolor=cmap(0.15 + n / 200), edgecolor="black",
                             lw=2.5 if hl else 0.6))
                ax.text(s + g * 0.5 + 0.25, y0 + 0.2, f"G{g+1}", ha="center", fontsize=7, color="white" if n >= 90 else "black")
            ax.text(s + 0.5, y0 + 0.6, f"N{n}", ha="center", fontsize=8, weight="bold", color="white" if n >= 90 else "black")
        ax.text(-0.15, y0 + 0.45, f"R{r+1}", ha="right", va="center", fontsize=10)
    ax.set_xlim(-0.6, 6.1); ax.set_ylim(-0.1, 2.0); ax.axis("off")
    ax.set_title(f"location L{li+1}")

fig.suptitle("Rice split-plot at 3 locations: each rep = 6 N strips (main plots), each strip = 2 variety halves (sub-plots)\n"
             "thick box = ONE strip = loc:rep:nitro (L1, R1, N60) -> its two halves share a random shift",
             fontsize=10)
fig.tight_layout()
fig.savefig("figures/03_gomez_layout.png", dpi=120)
print("saved figures/03_gomez_layout.png")
