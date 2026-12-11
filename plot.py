# This program reads a ReLERNN output file (<input_dataset>.PREDICT.txt), groups replicates by population type (HR, LR, SHR, SLR), and plots the mean recombination rate +/- 1 SD per chromosome
#NOTE: This program has not been tested yet - I need to verify that it works with the current run, as of 28/07/2026
import sys
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CHROM_ORDER = ["I", "II", "III", "IV", "V", "X"]
POP_COLOURS = {"HR":  "#0072B2", "LR":  "#E69F00",  "SHR": "#009E73",  "SLR": "#CC79A7",}


# load and label the data
def load_data(path):
    df = pd.read_csv(path, sep="\t")
    pop_types = []
    chroms = []

    for entry in df["chrom"]:
        chrom = entry.split(".")[-1]
        pop = entry.rsplit(".", 1)[0]
        match = re.match(r"^([A-Za-z]+)", pop)
        pop_type = match.group(1).upper()

        pop_types.append(pop_type)
        chroms.append(chrom)

    df["pop_type"] = pop_types
    df["chromosome"] = chroms
    df["midpoint_Mb"] = (df["start"] + df["end"]) / 2.0 / 1e6

    return df


# average across replicates
def average_replicates(df):
    # group rows that share the same population type, chromosome, and window position
    grouped = df.groupby(["pop_type", "chromosome", "start", "end"])
    summary = grouped["recombRate"].agg(mean_rate="mean", sd_rate="std").reset_index()

    # std() returns NaN if there is only one replicate — treat that as 0
    summary["sd_rate"] = summary["sd_rate"].fillna(0)
    summary["midpoint_Mb"] = (summary["start"] + summary["end"]) / 2.0 / 1e6

    return summary

#plot chromosome-wise panels
def make_plots(summary, outdir):
    chroms = [c for c in CHROM_ORDER if c in summary["chromosome"].values]

    for chrom in chroms:
        fig, ax = plt.subplots(figsize=(10, 4))
        chrom_data = summary[summary["chromosome"] == chrom]

        for pop_type, colour in POP_COLOURS.items():
            pop_data = chrom_data[chrom_data["pop_type"] == pop_type].sort_values("midpoint_Mb")

            if pop_data.empty:
                continue

            x = pop_data["midpoint_Mb"]
            y = pop_data["mean_rate"]
            sd = pop_data["sd_rate"]

            ax.plot(x, y, color=colour, linewidth=1.5, label=pop_type)
            ax.fill_between(x, y - sd, y + sd, color=colour, alpha=0.2)

        ax.set_title(f"Chromosome {chrom}", fontsize=11, fontweight="bold")
        ax.set_xlabel("Position (Mb)", fontsize=9)
        ax.set_ylabel("Recombination rate (r/bp)", fontsize=9)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.grid(axis="y", linestyle="--", linewidth=0.5, alpha=0.4)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(title="Population", fontsize=8, title_fontsize=9)

        fig.tight_layout()
        out_path = os.path.join(outdir, f"chr_{chrom}_recombination.png")
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Plot saved: {out_path}")


#main
def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: python plot_relernn.py <input_file.txt>")

    input_file = sys.argv[1]

    if not os.path.exists(input_file):
        sys.exit(f"Error: file not found: {input_file}")

    outdir = os.path.splitext(os.path.basename(input_file))[0] + "_output"

    print(f"\nLoading {input_file} ...")
    df = load_data(input_file)

    print(f"Population types found : {sorted(df['pop_type'].unique())}")
    print(f"Chromosomes found      : {[c for c in CHROM_ORDER if c in df['chromosome'].values]}")
    print(f"Total windows          : {len(df)}\n")

    print("Averaging across replicates ...")
    summary = average_replicates(df)

    print("\nGenerating plots ...")
    make_plots(summary, outdir)

    print(f"\nDone. All outputs written to: {outdir}/")


if __name__ == "__main__":
    main()
