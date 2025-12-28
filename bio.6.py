START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}

TARGET_ID = "gi|142022655|gb|EQ086233.1|16"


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


def longest_forward_orf(sequence):
    longest_orf_length = 0

    # Check all 3 forward frames
    for frame in [0, 1, 2]:
        i = frame
        while i <= len(sequence) - 3:
            codon = sequence[i:i+3]
            if codon == START_CODON:
                j = i + 3
                while j <= len(sequence) - 3:
                    stop = sequence[j:j+3]
                    if stop in STOP_CODONS:
                        orf_length = j + 3 - i
                        if orf_length > longest_orf_length:
                            longest_orf_length = orf_length
                        break
                    j += 3
            i += 3

    return longest_orf_length


# ---------- MAIN ----------
sequences = read_fasta("dna2.fasta")

target_sequence = sequences[TARGET_ID]

longest_orf = longest_forward_orf(target_sequence)

print("Longest forward ORF length for", TARGET_ID, ":", longest_orf)
