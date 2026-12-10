"""Plot delta_x(n_oligo) for ST/MMA against delta_HEX, for the manuscript's
new "Oligomer-length convergence" subsubsection (2026-single-chain-manuscript,
aipsamp.tex). SEM error bars come from each sweep point's own
vacuum_potential_sem_kJ_per_mol (the only stochastic input -- liquid_potential
is a single NPT run), propagated through delta = sqrt(CED) with CED linear in
vacuum_potential.

Standalone script (not a snakemake rule): run by hand after
results/chi_oligomer_length_sweep.yaml exists.

    python scripts/plot_oligomer_length_sweep.py
"""

import glob
import math
import os

import matplotlib.pyplot as plt
import yaml

RESULTS_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
SWEEP_DIR = os.path.join(RESULTS_DIR, "chi_oligomer_length_sweep")
OUT_PATH = os.path.join(RESULTS_DIR, "chi_oligomer_length_sweep.pdf")


def delta_and_sem(path, species):
    with open(path) as fh:
        d = yaml.safe_load(fh)
    sp = d["species"][species]
    ced = sp["ced_J_per_m3"]
    delta = sp["delta_MPa0.5"]
    diff = sp["vacuum_potential_kJ_per_mol"] - sp["liquid_potential_kJ_per_mol"]
    ced_sem = sp["vacuum_potential_sem_kJ_per_mol"] * (ced / diff)
    delta_sem = ced_sem / (2.0 * math.sqrt(ced)) / 1000.0
    return delta, delta_sem


def main():
    lengths = sorted(
        int(os.path.basename(p).split("_")[1].split(".")[0])
        for p in glob.glob(os.path.join(SWEEP_DIR, "ST_*.yaml"))
    )

    delta_hex = None
    series = {}
    for species in ["ST", "MMA"]:
        deltas, sems = [], []
        for n in lengths:
            path = os.path.join(SWEEP_DIR, f"{species}_{n}.yaml")
            delta, sem = delta_and_sem(path, species)
            deltas.append(delta)
            sems.append(sem)
            if delta_hex is None:
                with open(path) as fh:
                    delta_hex = yaml.safe_load(fh)["species"]["HEX"]["delta_MPa0.5"]
        series[species] = (deltas, sems)

    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    ax.axhline(delta_hex, color="0.5", linestyle="--", linewidth=1, label=r"$\delta_{\mathrm{HEX}}$")
    colors = {"ST": "tab:red", "MMA": "tab:blue"}
    labels = {"ST": r"$\delta_{\mathrm{SMA}}$", "MMA": r"$\delta_{\mathrm{MMA}}$"}
    for species in ["ST", "MMA"]:
        deltas, sems = series[species]
        ax.errorbar(
            lengths, deltas, yerr=sems, marker="o", capsize=3,
            color=colors[species], label=labels[species],
        )

    ax.set_xlabel(r"oligomer length $n$ (repeat units)")
    ax.set_ylabel(r"$\delta$ (MPa$^{1/2}$)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_PATH)
    print(f"wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
