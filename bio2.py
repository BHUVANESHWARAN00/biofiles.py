# ===============================
# FASTA FILE ANALYSIS PROGRAM
# ===============================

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


# ---------- MAIN PROGRAM ----------
filename = "dna2.fasta"

# Read FASTA
sequences = read_fasta(filename)

# QUESTION 1: Number of records
print("Number of records:", len(sequences))


# QUESTION 2: Longest and Shortest Sequences
lengths = {}

for seq_id, seq in sequences.items():
    lengths[seq_id] = len(seq)

max_length = max(lengths.values())
min_length = min(lengths.values())

longest_ids = [sid for sid, l in lengths.items() if l == max_length]
shortest_ids = [sid for sid, l in lengths.items() if l == min_length]

print("\nLongest sequence length:", max_length)
print("Longest sequence ID(s):", longest_ids)

print("\nShortest sequence length:", min_length)
print("Shortest sequence ID(s):", shortest_ids)
