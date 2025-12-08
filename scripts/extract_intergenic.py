import os
import re

GENOME_FA = os.path.join("data", "GCF_000005845.2_ASM584v2_genomic.fna")
CDS_FA    = os.path.join("data", "GCF_000005845.2_ASM584v2_cds_from_genomic.fna")
RNA_FA    = os.path.join("data", "GCF_000005845.2_ASM584v2_rna_from_genomic.fna")
OUT_FA    = os.path.join("data", "intergenic_regions.fna")

MIN_INTERGENIC_LEN = 50   # ignore tiny gaps


def read_genome_fasta(path):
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
                header = line[1:].split()[0]   # e.g. NC_000913.3
                chunks = []
            else:
                chunks.append(line.upper())
    if header is not None:
        seqs[header] = "".join(chunks)
    return seqs


def parse_location_from_header(header):
    """
    Header examples from NCBI:
    [location=223771..225312]
    [location=complement(2729616..2731157)]
    We just need start, end (1-based inclusive).
    """
    m = re.search(r"\[location=([^\]]+)\]", header)
    if not m:
        return None

    loc = m.group(1)

    # Strip complement(...)
    if loc.startswith("complement(") and loc.endswith(")"):
        loc = loc[len("complement("):-1]

    # Ignore joins for now (rare for prokaryotic CDS/rRNA)
    if "join" in loc:
        # You could handle joins here if you want, but let's skip them
        return None

    m2 = re.match(r"(\d+)\.\.(\d+)", loc)
    if not m2:
        return None

    start = int(m2.group(1))
    end = int(m2.group(2))
    return start, end


def mark_gene_positions(mask, fasta_path):
    """
    Given a boolean mask for genome positions and a FASTA of CDS/RNA
    sequences with [location=...] in the headers, mark those ranges as True.
    """
    header = None
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
                loc = parse_location_from_header(header)
                if loc is None:
                    continue
                start, end = loc  # 1-based inclusive
                # convert to 0-based [start_idx, end_idx)
                start_idx = start - 1
                end_idx = end       # python slice end is exclusive
                if start_idx < 0 or end_idx > len(mask):
                    continue
                for i in range(start_idx, end_idx):
                    mask[i] = True
            else:
                # sequence lines are ignored here
                continue


if __name__ == "__main__":
    genomes = read_genome_fasta(GENOME_FA)

    if len(genomes) != 1:
        print("Warning: more than one contig in genome; this script assumes 1.")
    seq_id, seq = list(genomes.items())[0]
    n = len(seq)
    print(f"Genome {seq_id}, length {n} bp")

    # mask[i] == True means "this base is inside a gene"
    mask = [False] * n

    # Mark CDS and RNA positions
    mark_gene_positions(mask, CDS_FA)
    mark_gene_positions(mask, RNA_FA)

    # Extract intergenic stretches
    intergenic_regions = []
    in_region = False
    start_idx = 0

    for i in range(n):
        if not mask[i]:
            if not in_region:
                in_region = True
                start_idx = i
        else:
            if in_region:
                end_idx = i  # i is first genic base, so region is [start_idx, i)
                length = end_idx - start_idx
                if length >= MIN_INTERGENIC_LEN:
                    intergenic_regions.append((start_idx, end_idx))
                in_region = False

    # Handle tail
    if in_region:
        end_idx = n
        length = end_idx - start_idx
        if length >= MIN_INTERGENIC_LEN:
            intergenic_regions.append((start_idx, end_idx))

    print(f"Found {len(intergenic_regions)} intergenic regions (len >= {MIN_INTERGENIC_LEN})")

    # Write to FASTA
    with open(OUT_FA, "w") as out:
        for idx, (s, e) in enumerate(intergenic_regions, start=1):
            # convert back to 1-based inclusive coords for reporting
            start_1 = s + 1
            end_1 = e
            subseq = seq[s:e]
            header = f"{seq_id}:intergenic_{idx}|{start_1}..{end_1}"
            out.write(f">{header}\n")
            for i in range(0, len(subseq), 60):
                out.write(subseq[i:i+60] + "\n")

    print(f"Wrote intergenic regions FASTA to {OUT_FA}")