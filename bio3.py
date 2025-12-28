# ===============================
# FASTA ORF ANALYSIS (FRAME 2)
# ===============================

START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}


# ---------- FASTA READER ----------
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


# ---------- ORF FUNCTION (FRAME 2) ----------
def longest_orf_frame2(sequences):
    longest_orf_length = 0

    for seq in sequences.values():
        i = 1  # reading frame 2 (index 1)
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
                        break
                    j += 3
            i += 3

    return longest_orf_length


# ---------- MAIN PROGRAM ----------
filename = "dna2.fasta"

# Step 1: Read FASTA file
sequences = read_fasta(filename)

# Step 2: Find longest ORF in frame 2
longest_orf = longest_orf_frame2(sequences)

print("Longest ORF length in reading frame 2:", longest_orf)
