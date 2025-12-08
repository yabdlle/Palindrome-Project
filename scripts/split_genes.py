import sys
import os

def read_fasta(path):
    """Read a multi-fasta into list of (header, seq)."""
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
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records

def write_fasta(path, records):
    with open(path, "w") as out:
        for h, s in records:
            out.write(f">{h}\n")
            for i in range(0, len(s), 60):
                out.write(s[i:i+60] + "\n")

if __name__ == "__main__":
    data_dir = "data"

    cds_path = os.path.join(data_dir, "GCF_000005845.2_ASM584v2_cds_from_genomic.fna")
    rna_path = os.path.join(data_dir, "GCF_000005845.2_ASM584v2_rna_from_genomic.fna")

    cds_records = read_fasta(cds_path)
    rna_records = read_fasta(rna_path)

    # All CDS genes go into one file
    write_fasta(os.path.join(data_dir, "cds_genes.fna"), cds_records)

    # Split RNA genes into rRNA vs tRNA based on header text
    rrna = []
    trna = []
    other_rna = []

    for h, s in rna_records:
        h_lower = h.lower()
        if "rrna" in h_lower:
            rrna.append((h, s))
        elif "trna" in h_lower:
            trna.append((h, s))
        else:
            other_rna.append((h, s))

    write_fasta(os.path.join(data_dir, "rrna_genes.fna"), rrna)
    write_fasta(os.path.join(data_dir, "trna_genes.fna"), trna)
    write_fasta(os.path.join(data_dir, "other_rna_genes.fna"), other_rna)

    print(f"CDS:   {len(cds_records)} sequences")
    print(f"rRNA:  {len(rrna)} sequences")
    print(f"tRNA:  {len(trna)} sequences")
    print(f"other: {len(other_rna)} sequences")
