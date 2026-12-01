from pathlib import Path
import pandas as pd

KEY_HITS = {2962: "Ufiprazole", 2368: "ID 2368 (S2 conjugate)", 4553: "Indole-3-propionic acid"}

def summarise(name, path, main_hits):
    res = pd.read_csv(path)
    hits = set(res.loc[res["q_int"] < 0.05, "row_id"])
    row = {"variant": name,
           "features kept": len(res),
           "interaction hits (q<0.05)": len(hits),
           "overlap with main": f"{len(hits & main_hits) / len(hits | main_hits):.0%}"}
    for fid, label in KEY_HITS.items():
        r = res.loc[res["row_id"] == fid]
        # significant for treatment, time or interaction in the linear model
        sig = (not r.empty) and bool((r[["q_trt", "q_time", "q_int"]] < 0.05).any(axis=1).iloc[0])
        row[label] = "yes" if sig else ("not kept" if r.empty else "no")
    return row

main_path = Path("results/tables/table02_statistical_results_all.csv")
main = pd.read_csv(main_path)
main_hits = set(main.loc[main["q_int"] < 0.05, "row_id"])

rows = [summarise("main analysis", main_path, main_hits)]
for folder in sorted(Path("results/sensitivity").glob("*")):
    table = folder / "tables" / "table02_statistical_results_all.csv"
    if table.exists():
        rows.append(summarise(folder.name, table, main_hits))

summary = pd.DataFrame(rows)
print(summary.to_string(index=False))
summary.to_csv("results/tables/table11_sensitivity_summary.csv", index=False)