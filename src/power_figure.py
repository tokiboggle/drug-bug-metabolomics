import pandas as pd
import matplotlib.pyplot as plt
from statsmodels.stats.power import TTestIndPower

res = pd.read_csv("results/tables/table02_statistical_results_all.csv")
detected = res[(res["det_dmso"] >= 20) & (res["det_omepr"] >= 20)]
sd = detected["median_rep_log2_sd"].dropna()

power = TTestIndPower()
reps = list(range(3, 11))          # replicates per group
alpha = 0.001                      # strict cut-off, close to what FDR needs

fig, ax = plt.subplots(figsize=(7, 4.5))
for label, q, color in [("Typical feature (median noise)", 0.5, "#2b6cb0"),
                        ("Noisy feature (90th percentile)", 0.9, "#c05621")]:
    fc = [2 ** (power.solve_power(nobs1=n, alpha=alpha, power=0.8) * sd.quantile(q)) for n in reps]
    ax.plot(reps, fc, marker="o", color=color, label=label)
    ax.annotate(f"{fc[0]:.1f}×", (reps[0], fc[0]), textcoords="offset points",
                xytext=(8, 4), color=color)

ax.axvline(3, color="grey", linestyle="--", linewidth=1)
ax.text(3.1, ax.get_ylim()[1] * 0.75, "This study (n = 3)", color="grey")
ax.set_xlabel("Replicates per group")
ax.set_ylabel("Smallest detectable fold change (×)")
ax.set_title("How big a change can we detect? (80% power, α = 0.001)")
ax.legend(frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("results/figures/fig10_power_analysis.png", dpi=300)
print("Saved results/figures/fig10_power_analysis.png")