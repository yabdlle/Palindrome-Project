import os

def read_pal_tsv(path, gene_type):
    rows = []
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            row = dict(zip(header, parts))
            row["gene_type"] = gene_type
            row["length"] = int(row["length"])
            row["n_palindromes"] = int(row["n_palindromes"])
            row["pal_per_base"] = float(row["pal_per_base"])
            rows.append(row)
    return rows

def summarize_by_type(rows):
    from collections import defaultdict

    by_type = defaultdict(list)
    for r in rows:
        by_type[r["gene_type"]].append(r["pal_per_base"])

    print("Palindrome density summary (palindromes per base):\n")
    for gt, vals in by_type.items():
        vals_sorted = sorted(vals)
        n = len(vals)
        mean = sum(vals) / n if n > 0 else 0
        if n % 2 == 1:
            median = vals_sorted[n // 2]
        else:
            median = 0.5 * (vals_sorted[n//2 - 1] + vals_sorted[n//2])
        print(f"{gt:6s}  n={n:5d}  mean={mean:.6f}  median={median:.6f}")

if __name__ == "__main__":
    results_dir = "results"

    cds_path   = os.path.join(results_dir, "pal_stats_cds.tsv")
    rrna_path  = os.path.join(results_dir, "pal_stats_rrna.tsv")
    trna_path  = os.path.join(results_dir, "pal_stats_trna.tsv")
    inter_path = os.path.join(results_dir, "pal_stats_intergenic.tsv")

    all_rows = []
    all_rows += read_pal_tsv(cds_path,   "CDS")
    all_rows += read_pal_tsv(rrna_path,  "rRNA")
    all_rows += read_pal_tsv(trna_path,  "tRNA")

    if os.path.exists(inter_path):
        all_rows += read_pal_tsv(inter_path, "intergenic")

    combined_path = os.path.join(results_dir, "pal_stats_all.tsv")
    with open(combined_path, "w") as out:
        out.write("id\tgene_type\tlength\tn_palindromes\tpal_per_base\n")
        for r in all_rows:
            out.write(
                f"{r['id']}\t{r['gene_type']}\t"
                f"{r['length']}\t{r['n_palindromes']}\t{r['pal_per_base']}\n"
            )

    print(f"Wrote combined stats to {combined_path}\n")
    summarize_by_type(all_rows)