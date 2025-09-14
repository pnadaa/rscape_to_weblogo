input_file = "input"
output_file = "output"

sequences = {}
consensus_ss = None

# --- Parse Stockholm alignment ---
with open(input_file) as f:
    for line in f:
        line = line.rstrip()
        if not line:
            continue

        if line.startswith("#=GC SS_cons"):
            consensus_ss = line.split(maxsplit=2)[2]
        elif not line.startswith("#"):
            parts = line.split()
            if len(parts) >= 2:
                seq_id, seq = parts[0], parts[1]
                sequences[seq_id] = sequences.get(seq_id, "") + seq  # concatenate if split across lines

if consensus_ss is None:
    raise ValueError("No consensus structure (#=GC SS_cons) found in the file.")

# --- Find loop region from consensus ---
left = consensus_ss.find("<")
right = consensus_ss.rfind(">")
if left == -1 or right == -1 or right <= left:
    raise ValueError("Consensus structure does not contain valid <...> stem loop.")

# Extract loop region (everything between stems, inclusive)
loop_start = left
loop_end = right + 1

# --- Extract loop from all sequences ---
loops = {}
for seq_id, seq in sequences.items():
    loop_seq = seq[loop_start:loop_end]
    loops[seq_id] = loop_seq

# --- Normalize lengths (pad with '-') ---
max_len = max(len(s) for s in loops.values())
for seq_id in loops:
    loops[seq_id] = loops[seq_id].ljust(max_len, "-")

# --- Write FASTA ---
with open(output_file, "w") as out:
    for seq_id, loop_seq in loops.items():
        out.write(f">{seq_id}\n{loop_seq}\n")
