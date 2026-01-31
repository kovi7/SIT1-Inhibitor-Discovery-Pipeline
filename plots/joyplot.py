import joypy
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


df = pd.read_csv("autodock/vina_scores.csv")

df["pocket_name"] = df["receptor"].astype(str) + "    " + df["pocket"].astype(str)

# filter
df = df[
    (df["vina_score"] >= -20) &
    (df["vina_score"] <= 20)
]
df = df.groupby("pocket_name").filter(lambda x: len(x) >= 50)  # filter these that we didnt dock (too big)

colors = [
    "#081D58",
    "#253494", "#253494", "#253494",
    "#225EA8", "#225EA8", "#225EA8", "#225EA8", "#225EA8", 
    "#225EA8", "#225EA8", "#225EA8", "#225EA8", 
    "#1D91C0", "#1D91C0",
    "#41B6C4",
    "#66C2A4",
    "#57A97A",
    "#A1D99B", "#A1D99B",
]

# Joyplot
fig, ax = joypy.joyplot(
    df,
    by="pocket_name",
    column="vina_score",
    # colormap=plt.cm.viridis,
    color=colors,
    bw_method=0.01,
    overlap=0.2,
    linewidth=1.0,
    ylim="same",
    # ylim=(0, 0.3),
    figsize=(18, 4)
)

# add some outliners on the left to show the best ligands we identified
for g, a in zip(sorted(list(df["pocket_name"].unique())), ax):
    vals = df.loc[df["pocket_name"] == g, "vina_score"]
    out = list(vals[vals < vals.quantile(0.0004)])
    # out += list(vals[vals > vals.quantile(0.99)])
    # a.scatter(out, [0]*len(out), color="black", s=6, zorder=3)
    a.plot(out, [0]*len(out), "|", color="black", alpha=0.9)

# ax[-1].invert_xaxis()

# ax[-1].set_xlim(-25, -5)
# xmin, xmax = df["vina_score"].quantile([0.02, 0.98])
# ax[-1].set_xlim(xmin, xmax)
# ax[-1].set_xticks(np.arange(-25, 0, 1))
# ax[-1].tick_params(axis="x", labelsize=12)

plt.show()
