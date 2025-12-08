import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu

def load_stats(path):
    """
    Reads pal_stats_all.tsv and returns a DataFrame with:
      gene_type, length, n_palindromes, pal_per_base, density
    """
    df = pd.read_csv(path, sep="\t")

    # Make sure columns look right
    expected_cols = {"id", "gene_type", "length", "n_palindromes", "pal_per_base"}
    missing = expected_cols - set(df.columns)
    if missing:
        raise ValueError(f"Missing expected columns in {path}: {missing}")

    # density == palindromes per base
    df["density"] = df["pal_per_base"]
    return df


def summarize(df):
    """
    Summarize density by gene_type.
    """
    summary = df.groupby("gene_type")["density"].agg(["mean", "median", "std", "count"])
    summary["sem"] = summary["std"] / np.sqrt(summary["count"])
    return summary


def statistical_tests(df):
    """
    Kruskal-Wallis across all groups + pairwise Mann-Whitney.
    """
    groups = {g: d["density"].values for g, d in df.groupby("gene_type")}
    kw = kruskal(*groups.values())

    pairwise = {}
    types = list(groups.keys())
    for i in range(len(types)):
        for j in range(i+1, len(types)):
            g1, g2 = types[i], types[j]
            u, p = mannwhitneyu(groups[g1], groups[g2], alternative="two-sided")
            pairwise[(g1, g2)] = p

    return kw, pairwise


def make_barplot(summary, outfile):
    """
    Bar plot of mean density per gene_type with SEM error bars.
    """
    plt.figure(figsize=(6, 4))

    x = np.arange(len(summary.index))
    means = summary["mean"].values
    sems = summary["sem"].values

    plt.bar(x, means, yerr=sems, capsize=4)
    plt.xticks(x, summary.index)
    plt.ylabel("Palindrome density (per base)")
    plt.title("Palindrome density by region type")

    plt.tight_layout()
    os.makedirs(os.path.dirname(outfile), exist_ok=True)
    plt.savefig(outfile, dpi=300)
    plt.close()


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python region_density_stats.py <pal_stats_all.tsv> <stats_output.txt> <figure_output.png>")
        sys.exit(1)

    stats_file = sys.argv[1]
    out_text = sys.argv[2]
    out_fig = sys.argv[3]

    if not os.path.exists(stats_file):
        raise FileNotFoundError(f"Input file not found: {stats_file}")

    df = load_stats(stats_file)
    summary = summarize(df)
    kw, pairwise = statistical_tests(df)

    # Save text summary + p-values
    os.makedirs(os.path.dirname(out_text), exist_ok=True)
    with open(out_text, "w") as f:
        f.write("Summary by region type (density = palindromes per base)\n\n")
        f.write(summary.to_csv(sep="\t"))
        f.write("\n\nKruskal-Wallis test across all types:\n")
        f.write(str(kw))
        f.write("\n\nPairwise Mann-Whitney tests (p-values):\n")
        for (g1, g2), p in pairwise.items():
            f.write(f"{g1} vs {g2}: p = {p}\n")

    # Make barplot
    make_barplot(summary, out_fig)

    print("Saved:")
    print(f"  {out_text}")
    print(f"  {out_fig}")
    