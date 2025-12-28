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


def count_max_repeats(sequences, repeat_length):
    counts = {}

    # Count all repeats
    for seq in sequences.values():
        for i in range(len(seq) - repeat_length + 1):
            repeat = seq[i:i + repeat_length]
            counts[repeat] = counts.get(repeat, 0) + 1

    # Find Max
    Max = max(counts.values())

    # Count how many repeats occur Max times
    num_repeats_with_max = sum(1 for c in counts.values() if c == Max)

    return Max, num_repeats_with_max


# ---------- MAIN ----------
sequences = read_fasta("dna2.fasta")

Max, number_of_repeats = count_max_repeats(sequences, 12)

print("Max occurrences of any 12-base repeat:", Max)
print("Number of different 12-base sequences occurring Max times:", number_of_repeats)
