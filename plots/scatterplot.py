import pandas as pd
import matplotlib.pyplot as plt
import plotly.express as px

df_20 = pd.read_csv("autodock/vina_scores.csv")
df_19 = pd.read_csv("autodock/8wby_vina_scores.csv")

df_20 = df_20.loc[df_20.groupby("ligand")["vina_score"].idxmin()]
df_20 = df_20.reset_index(drop=True)
# df_20 = df_20[df_20["receptor"] == "8I91_one_chain"]
# df_20 = df_20[
#     (df_20["receptor"] == "8I91_one_chain") |
#     (df_20["vina_score"] < -11.4)
# ]
df_20 = df_20.drop(columns=["receptor", "pocket", "file"])
df_20 = df_20.rename(columns={"vina_score": "vina_score_20"})

# df_19 = df_19[
#     df_19.groupby("ligand")["vina_score"]
#     .transform(lambda x: (x > -5).all())
# ]
df_19 = df_19.loc[df_19.groupby("ligand")["vina_score"].idxmin()]
df_19 = df_19.reset_index(drop=True)
df_19 = df_19.drop(columns=["receptor", "pocket", "file"])
df_19 = df_19.rename(columns={"vina_score": "vina_score_19"})

print(len(df_20))
print(len(df_19))

df = df_20.merge(df_19, on="ligand", how="inner")

keep = [
    "ligand_5248",
    "ligand_6224",
    "ligand_3420",
    "ligand_1772",
    "ligand_3556",
    "ligand_3266",
    "ligand_2239",
    "ligand_1324",
    "ligand_4407",
    "ligand_3312",
]

# df = df[df["ligand"].isin(keep)].reset_index(drop=True)

fig, ax = plt.subplots()

SAME_COLOR = False
if SAME_COLOR:  # color all points the same
    sc = ax.scatter(
        df["vina_score_19"],
        df["vina_score_20"],
        s=10,
        c="#333265",
        alpha=0.5,
        picker=5
    )

    def on_pick(event):
        i = event.ind[0]
        row = df.iloc[i]
        print(
            f'{row["ligand"]}: '
            f'vina_score_19={row["vina_score_19"]:.3f}, '
            f'vina_score_20={row["vina_score_20"]:.3f}'
        )
else:  # color our 10 best ligands red
    mask = df["ligand"].isin(keep)

    # alle Punkte (schwarz, nicht relevant)
    ax.scatter(
        df.loc[~mask, "vina_score_19"],
        df.loc[~mask, "vina_score_20"],
        s=10, c="#333265", alpha=0.5,
        edgecolors="none", linewidths=0
    )

    # Highlight-Punkte (rot, klickbar)
    sc = ax.scatter(
        df.loc[mask, "vina_score_19"],
        df.loc[mask, "vina_score_20"],
        s=25, c="red", alpha=0.9,
        edgecolors="none", linewidths=0,
        picker=5
    )

    def on_pick(event):
        i = event.ind[0]
        row = df.loc[mask].iloc[i]
        print(
            f'{row["ligand"]}: '
            f'vina_score_19={row["vina_score_19"]:.3f}, '
            f'vina_score_20={row["vina_score_20"]:.3f}'
        )

fig.canvas.mpl_connect("pick_event", on_pick)

ax.set_xlabel("vina_score_19")
ax.set_ylabel("vina_score_20")
ax.invert_xaxis()
ax.invert_yaxis()

xmin, xmax = ax.get_xlim()
# ax.plot([-3, -5], [-12, -12], "r--", color="red", linewidth=1)
ax.plot([-5, -5], [-10, -20], "r--", color="red", linewidth=1)
# ax.plot([-3, -5], [-11.4, -11.4], "r--", color="red", linewidth=1)

plt.show()
