import sys
from pathlib import Path

# ---------- Helper: read genome FASTA into dict ----------
def read_fasta_dict(fname):
    seqs = {}
    curr_id = None
    curr_seq = []

    with open(fname) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # save previous
                if curr_id is not None:
                    seqs[curr_id] = "".join(curr_seq)
                curr_id = line[1:].split()[0]   # take first token as ID
                curr_seq = []
            else:
                curr_seq.append(line.upper())

    if curr_id is not None:
        seqs[curr_id] = "".join(curr_seq)

    return seqs


# ---------- Helper: reverse complement ----------
def rev_comp(seq):
    comp = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(comp)[::-1]


# ---------- Main ----------
if len(sys.argv) != 3:
    print("Usage: python extract_genes.py <genomic.fna> <feature_table.txt>")
    sys.exit(1)

genome_fa = sys.argv[1]
feature_table = sys.argv[2]

genomes = read_fasta_dict(genome_fa)

# prepare output files (multi-FASTA, one per type)
out_cds = open("data/cds_genes.fna", "w")
out_rrna = open("data/rrna_genes.fna", "w")
out_trna = open("data/trna_genes.fna", "w")

with open(feature_table) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        cols = line.split("\t")
        if len(cols) < 9:
            continue

        # Skip non-feature metadata lines
        if not cols[3].isdigit() or not cols[4].isdigit():
            continue

        seq_id = cols[0]
        feature = cols[2]
        start = int(cols[3])
        end = int(cols[4])
        strand = cols[6]
        attrs = cols[8]

        if feature not in ("CDS", "rRNA", "tRNA"):
            continue

        # parse a couple of useful attributes (gene, locus_tag, product)
        gene = ""
        locus_tag = ""
        product = ""
        for field in attrs.split(";"):
            field = field.strip()
            if field.startswith("gene="):
                gene = field[len("gene="):]
            elif field.startswith("locus_tag="):
                locus_tag = field[len("locus_tag="):]
            elif field.startswith("product="):
                product = field[len("product="):]

        if seq_id not in genomes:
            # should not happen for MG1655, but just in case
            continue

        full_seq = genomes[seq_id]
        # NCBI coordinates are 1-based inclusive
        subseq = full_seq[start-1:end]

        if strand == "-":
            subseq = rev_comp(subseq)

        header = f"{seq_id}:{start}-{end}({strand})|{feature}|gene={gene}|locus_tag={locus_tag}|product={product}"

        if feature == "CDS":
            out = out_cds
        elif feature == "rRNA":
            out = out_rrna
        else:  # tRNA
            out = out_trna

        out.write(f">{header}\n")
        # wrap sequence 60 bp per line for readability
        for i in range(0, len(subseq), 60):
            out.write(subseq[i:i+60] + "\n")

out_cds.close()
out_rrna.close()
out_trna.close()

print("Done. Wrote cds_genes.fna, rrna_genes.fna, trna_genes.fna in data/")