START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}


def read_fasta(filename):
    sequences = {}
    with open(filename) as f:
        seq_id = None
        seq = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq_id is not None:
                    sequences[seq_id] = "".join(seq)
                seq_id = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.upper())
        if seq_id is not None:
            sequences[seq_id] = "".join(seq)
    return sequences


def longest_orf_frame3_start(sequences):
    longest_orf_length = 0
    longest_orf_start = None

    for seq in sequences.values():
        i = 2  # reading frame 3 → index 2
        while i <= len(seq) - 3:
            codon = seq[i:i+3]
            if codon == START_CODON:
                j = i + 3
                while j <= len(seq) - 3:
                    stop = seq[j:j+3]
                    if stop in STOP_CODONS:
                        orf_length = j + 3 - i
                        if orf_length > longest_orf_length:
                            longest_orf_length = orf_length
                            longest_orf_start = i + 1  # 1-based position
                        break
                    j += 3
            i += 3

    return longest_orf_start


# ---------- MAIN ----------
sequences = read_fasta("dna2.fasta")

start_position = longest_orf_frame3_start(sequences)
print("Starting position of longest ORF in reading frame 3:", start_position)
