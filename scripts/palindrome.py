import sys

def find_palindromes(seq, min_len=6, max_len=30):
    seq = seq.upper()
    palindromes = []

    for i in range(len(seq)):
        for j in range(i + min_len, min(i + max_len, len(seq))):
            fragment = seq[i:j]
            if fragment == fragment[::-1]:  # check palindrome
                palindromes.append((i, j, fragment))

    return palindromes


def read_fasta(path):
    seq = []
    with open(path, "r") as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq)


if __name__ == "__main__":
    fasta_path = sys.argv[1]
    seq = read_fasta(fasta_path)

    palins = find_palindromes(seq)

    for start, end, p in palins:
        print(f"{start}-{end}\t{p}")
