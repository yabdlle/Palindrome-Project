import sys
import os
import matplotlib.pyplot as plt

WINDOW = 1000   # 1 kb windows
STEP = 500      # slide by 500 bp


def read_pal_positions_tsv(path):
    """
    Read genome_palindromes.tsv produced by genome_palindromes.py.
    Format:
    seq_id  start   end   length  sequence
    We will take the 'start' column as the position.
    """
    positions = []
    with open(path) as f:
        header = f.readline().strip().split("\t")
        col_idx = {name: i for i, name in enumerate(header)}

        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            start = int(parts[col_idx["start"]])
            positions.append(start)
    return positions


def read_genome_length(path):
    """
    Reads genomic FASTA and returns total length across contigs.
    """
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            seq.append(line)
    return len("".join(seq))


def sliding_window_density(genome_len, pal_pos, window=WINDOW, step=STEP):
    densities = []
    centers = []

    pal_pos_sorted = sorted(pal_pos)

    for start in range(0, genome_len - window, step):
        end = start + window

        # count palindromes whose start is in [start, end)
        count = 0
        for p in pal_pos_sorted:
            if p < start:
                continue
            if p >= end:
                break
            count += 1

        density = count / window
        densities.append(density)
        centers.append(start + window // 2)

    return centers, densities


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python genome_wide_density.py <genome_palindromes.tsv> <genomic.fna> <output.png>")
        sys.exit(1)

    pal_file = sys.argv[1]
    genome_file = sys.argv[2]
    outname = sys.argv[3]

    if not os.path.exists(pal_file):
        raise FileNotFoundError(f"Palindrome file not found: {pal_file}")
    if not os.path.exists(genome_file):
        raise FileNotFoundError(f"Genome FASTA not found: {genome_file}")

    pal_positions = read_pal_positions_tsv(pal_file)
    genome_len = read_genome_length(genome_file)

    print(f"Genome length: {genome_len} bp")
    print(f"Number of palindromes: {len(pal_positions)}")

    centers, densities = sliding_window_density(genome_len, pal_positions)

    plt.figure(figsize=(10, 4))
    plt.plot(centers, densities)
    plt.xlabel("Genome position (bp)")
    plt.ylabel("Palindrome density (per bp, 1kb window)")
    plt.title("Genome-wide palindrome density in E. coli MG1655")
    plt.tight_layout()

    os.makedirs(os.path.dirname(outname), exist_ok=True)
    plt.savefig(outname, dpi=300)
    plt.close()

    print(f"Saved figure: {outname}")