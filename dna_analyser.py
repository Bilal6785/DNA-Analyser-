"""DNA Sequence Analyser.

A command-line tool that reads DNA sequences from a FASTA file and reports
base composition, GC content, the reverse complement, the translated protein
and the positions of motifs (including common restriction enzyme sites).
Results can be saved to a text report and a GC-content plot.

Run with:  python dna_analyser.py
"""

import os

from Bio import SeqIO  # Biopython: used to parse FASTA files
import matplotlib

matplotlib.use("Agg")  # draw plots to files, so no display is needed
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Reference data (dictionaries)
# ---------------------------------------------------------------------------

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}

# Common restriction enzymes and their recognition sites
RESTRICTION_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NotI": "GCGGCCGC",
    "SmaI": "CCCGGG",
}


def build_codon_table():
    """Build the standard genetic code as a dictionary of codon -> amino acid.

    Returns:
        dict: e.g. {"ATG": "M", "TAA": "*", ...} where "*" is a stop codon.
    """
    bases = "TCAG"
    amino_acids = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    table = {}
    index = 0
    for first in bases:
        for second in bases:
            for third in bases:
                table[first + second + third] = amino_acids[index]
                index += 1
    return table


CODON_TABLE = build_codon_table()

# ---------------------------------------------------------------------------
# File input
# ---------------------------------------------------------------------------


def load_sequences(path):
    """Read a FASTA file and return its sequences.

    Args:
        path (str): Path to a FASTA file.

    Returns:
        dict: Maps each sequence ID to its cleaned, upper-case sequence string.
              Returns an empty dict if the file is missing or unreadable.

    Limitations:
        Records containing characters other than A, C, G, T (or N) are skipped.
    """
    sequences = {}
    if not os.path.isfile(path):
        print(f"  File not found: {path}")
        return sequences
    try:
        for record in SeqIO.parse(path, "fasta"):
            seq = str(record.seq).upper().replace(" ", "")
            if seq and is_valid_dna(seq):
                sequences[record.id] = seq
            else:
                print(f"  Skipping '{record.id}': not a valid DNA sequence.")
    except Exception as error:  # a malformed file should not crash the program
        print(f"  Could not read the file: {error}")
    return sequences


def is_valid_dna(seq):
    """Return True if seq contains only A, C, G, T or N."""
    for base in seq:
        if base not in "ACGTN":
            return False
    return True


# ---------------------------------------------------------------------------
# Analysis functions
# ---------------------------------------------------------------------------


def base_counts(seq):
    """Count each base in a sequence.

    Args:
        seq (str): DNA sequence.

    Returns:
        dict: Counts for "A", "C", "G", "T" and "N".
    """
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    for base in seq:
        counts[base] += 1
    return counts


def gc_content(seq):
    """Return the percentage of bases that are G or C (0.0 for an empty sequence)."""
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return 100 * gc / len(seq)


def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence.

    Unknown bases (N) stay as N.
    """
    result = ""
    for base in reversed(seq):
        result += COMPLEMENT.get(base, "N")
    return result


def translate(seq, frame=0):
    """Translate DNA to protein in the chosen reading frame.

    Args:
        seq (str): DNA sequence.
        frame (int): 0, 1 or 2, the starting offset.

    Returns:
        str: Amino acid sequence ("*" marks a stop, "X" an unknown codon).

    Limitations:
        Translation does not stop at the first stop codon, and an incomplete
        codon at the end is ignored.
    """
    protein = ""
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        protein += CODON_TABLE.get(codon, "X")
    return protein


def find_motif(seq, motif):
    """Find every position where motif occurs, including overlapping matches.

    Args:
        seq (str): DNA sequence to search.
        motif (str): Motif to look for.

    Returns:
        list: 1-based start positions of each match.
    """
    positions = []
    for i in range(len(seq) - len(motif) + 1):
        if seq[i:i + len(motif)] == motif:
            positions.append(i + 1)
    return positions


def find_restriction_sites(seq):
    """Search a sequence for every enzyme in RESTRICTION_SITES.

    Returns:
        dict: Enzyme name -> list of 1-based positions (empty list if none).
    """
    found = {}
    for enzyme, site in RESTRICTION_SITES.items():
        found[enzyme] = find_motif(seq, site)
    return found


def windowed_gc(seq, window=50):
    """Calculate GC content in consecutive windows along the sequence.

    Returns:
        list: One GC percentage per window.
    """
    values = []
    for start in range(0, len(seq), window):
        values.append(gc_content(seq[start:start + window]))
    return values


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def summarise(seq_id, seq):
    """Return a text summary of all analyses for one sequence."""
    counts = base_counts(seq)
    lines = [
        f"Sequence: {seq_id}",
        f"Length: {len(seq)} bases",
        "Base counts: " + ", ".join(f"{b}={n}" for b, n in counts.items()),
        f"GC content: {gc_content(seq):.1f}%",
        f"Reverse complement (first 60): {reverse_complement(seq)[:60]}",
        f"Protein, frame 1 (first 60): {translate(seq)[:60]}",
        "Restriction sites:",
    ]
    for enzyme, positions in find_restriction_sites(seq).items():
        where = ", ".join(map(str, positions)) if positions else "none"
        lines.append(f"  {enzyme} ({RESTRICTION_SITES[enzyme]}): {where}")
    return "\n".join(lines)


def save_report(sequences, path="report.txt"):
    """Write the summary of every sequence to a text file."""
    with open(path, "w") as handle:
        for seq_id, seq in sequences.items():
            handle.write(summarise(seq_id, seq) + "\n\n")
    print(f"  Report saved to {path}")


def plot_gc(seq_id, seq, window=50):
    """Save a line plot of GC content along the sequence as '<id>_gc.png'."""
    values = windowed_gc(seq, window)
    positions = [i * window for i in range(len(values))]
    plt.figure(figsize=(8, 4))
    plt.plot(positions, values, marker="o")
    plt.xlabel("Position (bases)")
    plt.ylabel("GC content (%)")
    plt.title(f"GC content of {seq_id} (window = {window})")
    plt.ylim(0, 100)
    filename = f"{seq_id}_gc.png"
    plt.savefig(filename, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot saved to {filename}")


# ---------------------------------------------------------------------------
# User interface
# ---------------------------------------------------------------------------


def choose_sequence(sequences):
    """Ask the user to pick a sequence; return (id, sequence) or None."""
    ids = list(sequences)
    for number, seq_id in enumerate(ids, start=1):
        print(f"  {number}. {seq_id} ({len(sequences[seq_id])} bases)")
    choice = input("  Choose a number: ").strip()
    if choice.isdigit() and 1 <= int(choice) <= len(ids):
        seq_id = ids[int(choice) - 1]
        return seq_id, sequences[seq_id]
    print("  Please enter one of the numbers shown.")
    return None


def main():
    """Run the interactive menu."""
    print("=== DNA Sequence Analyser ===")
    sequences = {}
    while not sequences:
        path = input("Path to FASTA file (e.g. sample.fasta): ").strip()
        sequences = load_sequences(path)
    print(f"Loaded {len(sequences)} sequence(s).")

    menu = (
        "\n1. Summary of one sequence\n2. Search for a motif\n"
        "3. Plot GC content\n4. Save report for all sequences\n5. Quit"
    )
    while True:
        print(menu)
        option = input("Select an option: ").strip()
        if option == "5":
            print("Goodbye.")
            break
        if option not in ("1", "2", "3", "4"):
            print("  Please enter a number from 1 to 5.")
            continue
        if option == "4":
            save_report(sequences)
            continue
        picked = choose_sequence(sequences)
        if picked is None:
            continue
        seq_id, seq = picked
        if option == "1":
            print(summarise(seq_id, seq))
        elif option == "2":
            motif = input("  Motif (A, C, G, T only): ").strip().upper()
            if not motif or any(base not in "ACGT" for base in motif):
                print("  Invalid motif.")
            else:
                hits = find_motif(seq, motif)
                print(f"  Found {len(hits)} match(es) at: {hits}")
        elif option == "3":
            plot_gc(seq_id, seq)


if __name__ == "__main__":
    main()
