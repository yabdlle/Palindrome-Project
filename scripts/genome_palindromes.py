import os

def read_genome_fasta(path):
    """
    Read a genome FASTA (can have 1 or more contigs) and
    return dict: {seq_id: sequence}.
    """
    seqs = {}
    header = None
    chunks = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seqs[header] = "".join(chunks)
                header = line[1:].split()[0]   # first token as ID
                chunks = []
            else:
                chunks.append(line.upper())
    if header is not None:
        seqs[header] = "".join(chunks)
    return seqs

def find_palindromes(seq, min_len=6, max_len=30):
    seq = seq.upper()
    palindromes = []
    n = len(seq)

    for i in range(n):
        # end index j is exclusive
        for j in range(i + min_len, min(i + max_len, n) + 1):
            fragment = seq[i:j]
            if fragment == fragment[::-1]:
                palindromes.append((i, j, fragment))
    return palindromes

if __name__ == "__main__":
    genome_fa = os.path.join("data", "GCF_000005845.2_ASM584v2_genomic.fna")
    results_dir = "results"
    os.makedirs(results_dir, exist_ok=True)

    genomes = read_genome_fasta(genome_fa)

    out_list_path = os.path.join(results_dir, "genome_palindromes.tsv")
    out_summary_path = os.path.join(results_dir, "genome_palindromes_summary.txt")

    total_len = 0
    total_pals = 0

    with open(out_list_path, "w") as out:
        out.write("seq_id\tstart\tend\tlength\tsequence\n")
        for seq_id, seq in genomes.items():
            print(f"Scanning {seq_id} (len={len(seq)})...")
            pals = find_palindromes(seq, min_len=6, max_len=30)
            total_len += len(seq)
            total_pals += len(pals)

            for (start, end, frag) in pals:
                out.write(f"{seq_id}\t{start}\t{end}\t{len(frag)}\t{frag}\n")

    density = total_pals / total_len if total_len > 0 else 0.0
    per_kb = density * 1000

    with open(out_summary_path, "w") as s:
        s.write(f"Total genome length (bp): {total_len}\n")
        s.write(f"Total palindromes:        {total_pals}\n")
        s.write(f"Palindromes per base:     {density:.8f}\n")
        s.write(f"Palindromes per kb:       {per_kb:.4f}\n")

    print("Done.")
    print(f"Saved all palindromes to {out_list_path}")
    print(f"Saved summary to        {out_summary_path}")