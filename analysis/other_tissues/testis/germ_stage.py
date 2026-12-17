"""Stage class of each tubule from its germ-cell composition alone (no Sertoli expression, no scPrisma).
Mouse spermatid steps track the stage: round steps 1-8 sit in stages I-VIII, elongating steps 9-12 in IX-XII,
and stages IX-XII hold no round spermatids."""
import numpy as np, pandas as pd
obs = pd.concat([pd.read_csv(f, index_col=0) for f in
                 ["Dataset1_Untreated_WithPositions_WithLabels_raw_obs.csv",
                  "Dataset2_Untreated_WithPositions_WithLabels_raw_obs.csv"]])
obs = obs[~obs["tubule"].str.startswith("0_")]
cnt = pd.crosstab(obs["tubule"], obs["CellType"])
rnd = ["Round1-3", "Round4-6", "Round7-8"]
sperm = cnt[rnd + ["Elongating_9-10", "Elongating_11-13", "Elongating_14-16"]].sum(1)
round_share = cnt[rnd].sum(1) / sperm
stage = np.where(round_share > 0.2, cnt[rnd].idxmax(1).map({"Round1-3": "I-III", "Round4-6": "IV-VI", "Round7-8": "VII-VIII"}),
                 np.where(cnt["Elongating_9-10"] > cnt["Elongating_11-13"], "IX-X", "XI-XII"))
out = pd.DataFrame({"germ_stage": stage, "round_share": round_share, "n_sperm": sperm})
out.to_csv("out/germ_stage.csv")
ang = obs.groupby("tubule")["AngleFromOrder"].first()
print(pd.crosstab(out["germ_stage"], pd.cut(ang.reindex(out.index), np.arange(0, 361, 30))))
