import os
import matplotlib.pyplot as plt

RESULTS_DIR = "results"
FIGURES_DIR = "figures"

def read_pal_stats_all(path):
    """
    Read results/pal_stats_all.tsv and return dict:
    { gene_type: [pal_per_base, ...] }
    """
    data = {}
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        col_idx = {name: i for i, name in enumerate(header)}

        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            gene_type = parts[col_idx["gene_type"]]
            pal_per_base = float(parts[col_idx["pal_per_base"]])

            if gene_type not in data:
                data[gene_type] = []
            data[gene_type].append(pal_per_base)

    return data


if __name__ == "__main__":
    os.makedirs(FIGURES_DIR, exist_ok=True)

    pal_all_path = os.path.join(RESULTS_DIR, "pal_stats_all.tsv")
    if not os.path.exists(pal_all_path):
        raise FileNotFoundError(
            f"{pal_all_path} not found. Run analyze_palindromes.py first."
        )

    data = read_pal_stats_all(pal_all_path)

    # Sort gene types in a nice order if possible
    order = ["CDS", "rRNA", "tRNA", "intergenic"]
    gene_types = [gt for gt in order if gt in data] + \
                 [gt for gt in data.keys() if gt not in order]

    values = [data[gt] for gt in gene_types]

    # Make boxplot
    plt.figure(figsize=(6, 4))
    plt.boxplot(values, labels=gene_types, showfliers=False)
    plt.ylabel("Palindrome density (palindromes per base)")
    plt.title("Palindrome density by region type in E. coli MG1655")

    out_path = os.path.join(FIGURES_DIR, "pal_density_boxplot.png")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()

    print(f"Saved boxplot to {out_path}")
