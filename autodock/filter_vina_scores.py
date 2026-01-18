import pandas as pd

INPUT_CSV = "vina_scores.csv"
OUTPUT_CSV = "vina_scores_leq_-10.csv"

df = pd.read_csv(INPUT_CSV)

filtered = df[df["vina_score"] <= -10]

filtered.to_csv(OUTPUT_CSV, index=False)

print(f"Saved {OUTPUT_CSV} ({len(filtered)} rows)")
