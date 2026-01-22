import joypy
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


df = pd.read_csv(r"autodock\vina_scores.csv")

df["pocket_name"] = df["receptor"].astype(str) + "    " + df["pocket"].astype(str)

# filter
df = df[
    (df["vina_score"] >= -10) &
    (df["vina_score"] <= 0)
]
df = df.groupby("pocket_name").filter(lambda x: len(x) >= 50)  # filter these that we didnt dock (too big)

# Joyplot
fig, ax = joypy.joyplot(
    df,
    by="pocket_name",
    column="vina_score",
    colormap=plt.cm.viridis,
    overlap=0.2,
    linewidth=1.0,
    ylim="same",
    # ylim=(0, 0.3),
    figsize=(18, 4)
)

# ax[-1].set_xlim(-25, -5)
# xmin, xmax = df["vina_score"].quantile([0.02, 0.98])
# ax[-1].set_xlim(xmin, xmax)
# ax[-1].set_xticks(np.arange(-10, 0, 1))
# ax[-1].tick_params(axis="x", labelsize=12)

plt.show()
