import os

# ---- same logic as your palindrome.py ----
def find_palindromes(seq, min_len=6, max_len=30):
    seq = seq.upper()
    palindromes = []

    for i in range(len(seq)):
        # end index j is exclusive
        for j in range(i + min_len, min(i + max_len, len(seq))):
            fragment = seq[i:j]
            if fragment == fragment[::-1]:
                palindromes.append((i, j, fragment))

    return palindromes

def read_multi_fasta(path):
    """Read a multi-FASTA into list of (header, seq)."""
    records = []
    header = None
    seq_chunks = []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:]      # drop '>'
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records

def write_stats(fasta_path, out_tsv_path, min_len=6, max_len=30):
    records = read_multi_fasta(fasta_path)
    print(f"{os.path.basename(fasta_path)}: {len(records)} sequences")

    with open(out_tsv_path, "w") as out:
        out.write("id\tlength\tn_palindromes\tpal_per_base\n")
        for header, seq in records:
            palins = find_palindromes(seq, min_len=min_len, max_len=max_len)
            n_pal = len(palins)
            length = len(seq)
            density = n_pal / length if length > 0 else 0.0

            # take first token of header as id
            gene_id = header.split()[0]
            out.write(f"{gene_id}\t{length}\t{n_pal}\t{density:.6f}\n")

if __name__ == "__main__":
    data_dir = "data"
    results_dir = "results"
    os.makedirs(results_dir, exist_ok=True)

    cds_fa = os.path.join(data_dir, "cds_genes.fna")
    rrna_fa = os.path.join(data_dir, "rrna_genes.fna")
    trna_fa = os.path.join(data_dir, "trna_genes.fna")
    intergenic_fa = os.path.join(data_dir, "intergenic_regions.fna")

    write_stats(cds_fa,  os.path.join(results_dir, "pal_stats_cds.tsv"))
    write_stats(rrna_fa, os.path.join(results_dir, "pal_stats_rrna.tsv"))
    write_stats(trna_fa, os.path.join(results_dir, "pal_stats_trna.tsv"))

    if os.path.exists(intergenic_fa):
        write_stats(intergenic_fa,
                    os.path.join(results_dir, "pal_stats_intergenic.tsv"))
    else:
        print("WARNING: intergenic_regions.fna not found, skipping intergenic stats.")

    print("Done. Wrote palindrome stats in results/")

