import pandas as pd
from statsmodels.stats.power import TTestIndPower

res = pd.read_csv("results/tables/table02_statistical_results_all.csv")

detected = res[(res["det_dmso"] >= 20) & (res["det_omepr"] >= 20)]
sd = detected["median_rep_log2_sd"].dropna()
print(f"{len(sd)} well-detected features")
for q in (0.25, 0.5, 0.75, 0.9):
    print(f"  {int(q*100)}th percentile replicate SD (log2): {sd.quantile(q):.2f}")

power = TTestIndPower()
rows = []
for n in [2, 3, 5, 10]:              # replicates per group
    for alpha in [0.05, 0.001]:      # loose cut-off vs strict, FDR-like cut-off
        d = power.solve_power(nobs1=n, alpha=alpha, power=0.8)
        for label, q in [("typical (50th)", 0.5), ("noisy (90th)", 0.9)]:
            rows.append({"replicates": n, "alpha": alpha, "feature": label,
                         "smallest detectable fold change": round(2 ** (d * sd.quantile(q)), 1)})

table = pd.DataFrame(rows)
print(table.to_string(index=False))
table.to_csv("results/tables/table10_power_analysis.csv", index=False)