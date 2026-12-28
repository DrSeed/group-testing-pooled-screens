"""Work out optimal pool sizes, check them by simulation, and price in
dilution. Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pooling import (expected_tests_per_sample, optimal_pool_size,
                     dilution_sensitivity, simulate_screen)

SEED = 37
N_SAMPLES = 20_000
PREVALENCES = [0.001, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30]
SHOWN = [0.001, 0.01, 0.05, 0.20]
POOL_SIZES = np.arange(1, 49)
N_REPS = 20


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for p in PREVALENCES:
        best, cost = optimal_pool_size(p)
        sims = [simulate_screen(rng, N_SAMPLES, p, best) for _ in range(N_REPS)]
        rows.append(dict(table="optimum", prevalence=p, optimal_pool_size=best,
                         predicted_tests_per_sample=cost,
                         simulated_tests_per_sample=float(np.mean(
                             [s["tests_per_sample"] for s in sims])),
                         rule_of_thumb=int(round(1 / np.sqrt(p))),
                         saving_vs_individual=1 - cost))
    opt = pd.DataFrame(rows)

    # Dilution: bigger pools save tests and lose positives.
    rows = []
    p = 0.01
    for k in [1, 2, 4, 8, 16, 24, 32, 48]:
        sims = [simulate_screen(rng, N_SAMPLES, p, k, sensitivity=0.98,
                                dilute=True) for _ in range(N_REPS)]
        found = np.mean([s["true_positives"] / max(s["n_positive"], 1) for s in sims])
        rows.append(dict(table="dilution", pool_size=k,
                         pool_sensitivity=dilution_sensitivity(k),
                         tests_per_sample=float(np.mean(
                             [s["tests_per_sample"] for s in sims])),
                         positives_found=float(found)))
    dil = pd.DataFrame(rows)

    pd.concat([opt, dil], ignore_index=True).to_csv("results/summary.csv",
                                                    index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    for p in SHOWN:
        cost = [expected_tests_per_sample(int(k), p) for k in POOL_SIZES]
        line, = ax.plot(POOL_SIZES, cost, label=f"prevalence {p:.1%}")
        k_best = POOL_SIZES[int(np.argmin(cost))]
        ax.plot(k_best, min(cost), "o", color=line.get_color())
    ax.axhline(1.0, color="k", ls="--", lw=1, label="test everyone")
    ax.set_xlabel("Pool size")
    ax.set_ylabel("Tests per sample")
    ax.set_title("Cost curves, with their minima")
    ax.set_ylim(0, 1.4)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.semilogx(opt.prevalence, opt.optimal_pool_size, "o-", label="exact optimum")
    ax.semilogx(opt.prevalence, opt.rule_of_thumb, "s--",
                label=r"rule of thumb $1/\sqrt{p}$")
    ax.set_xlabel("Prevalence")
    ax.set_ylabel("Optimal pool size")
    ax.set_title("What to pool, and when to stop")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    ax2 = ax.twinx()
    ax2.semilogx(opt.prevalence, opt.saving_vs_individual * 100, ":",
                 color="#C44E52")
    ax2.set_ylabel("Tests saved (%)", color="#C44E52")
    ax2.tick_params(axis="y", labelcolor="#C44E52")

    ax = axes[2]
    ax.plot(dil.pool_size, dil.positives_found * 100, "o-", color="#C44E52",
            label="positives found (%)")
    ax.plot(dil.pool_size, dil.tests_per_sample * 100, "s-", color="#4C72B0",
            label="tests per 100 samples")
    ax.set_xlabel("Pool size")
    ax.set_ylabel("Percent")
    ax.set_title("Dilution, at 1% prevalence")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.suptitle("Group testing: cheap, until the assay cannot see through the pool",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(opt.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print()
    print(dil.to_string(index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
