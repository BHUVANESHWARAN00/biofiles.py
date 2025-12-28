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


def most_frequent_repeat(sequences, repeat_length):
    repeats = {}

    for seq in sequences.values():
        for i in range(len(seq) - repeat_length + 1):
            repeat = seq[i:i + repeat_length]
            repeats[repeat] = repeats.get(repeat, 0) + 1

    most_common_repeat = max(repeats, key=repeats.get)
    count = repeats[most_common_repeat]

    return most_common_repeat, count


# ---------- MAIN ----------
sequences = read_fasta("dna2.fasta")

repeat, count = most_frequent_repeat(sequences, 6)

print("Most frequent repeat of length 6:", repeat)
print("Number of occurrences:", count)
