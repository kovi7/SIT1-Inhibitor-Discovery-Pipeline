import pandas as pd

INPUT_CSV_8wby = "8wby_vina_scores.csv"
INPUT_CSV_OTHER = "vina_scores_leq_-10.csv"
OUTPUT_CSV = "all_vina_scores.csv"
FILTERED_CSV = "filtered_specificity_vina_scores.csv"


df1 = pd.read_csv(INPUT_CSV_8wby)
df1 = df1[["ligand", "pocket", "vina_score"]]

df1 = df1.pivot_table(
    index="ligand",
    columns="pocket",
    values="vina_score",
    aggfunc="first"
).reset_index()

df1 = df1.rename(columns={
    "occluded": "8wby_occluded",
    "outward-open": "8wby_outward_open"
})

filtered = df1[(df1["8wby_occluded"] >-5) & (df1["8wby_outward_open"] > -5)]

df2 = pd.read_csv(INPUT_CSV_OTHER)
df2["receptor_pocket"] = df2["receptor"] + "_" + df2["pocket"]

df2 = df2.pivot_table(
    index="ligand",
    columns="receptor_pocket",
    values="vina_score",
    aggfunc="first"
).reset_index()

merged = df1.merge(df2, on="ligand", how="inner")
merged_filtered = filtered.merge(df2, on="ligand", how="inner")

merged.to_csv(OUTPUT_CSV, index=False)
print(f"Saved {OUTPUT_CSV} ({len(merged)} rows)")

merged_filtered.to_csv(FILTERED_CSV, index=False)
print(f"Saved {FILTERED_CSV} ({len(merged_filtered)} rows)")