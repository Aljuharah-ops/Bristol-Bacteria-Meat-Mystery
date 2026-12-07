#!/usr/bin/env python3
"""
Combine the representative proteins, the reference sequences and the outgroup
into one FASTA file with short, informative headers ready for alignment.

Usage:
    python combine_sequences.py representatives.fasta refs_*.fasta outgroup.fasta

Output:
    combined_for_alignment.fasta

Header rules:
  - Representative sequences (headers starting with "outlet_") are labelled
    REP_<original name>, e.g. REP_outlet_05_seq033
  - Reference / outgroup sequences downloaded from NCBI are labelled
    Genus_species_Accession, e.g. Micrococcus_luteus_WP_012751038.1
    (the organism name is taken from the [square brackets] in the NCBI header)
  - The outgroup is prefixed with OG_ so it is easy to find in the tree.

No extra packages are needed (standard Python only).
"""

import re
import sys

OUTPUT = "combined_for_alignment.fasta"


def read_fasta(path):
    """Return a list of (header, sequence) tuples from a FASTA file."""
    records = []
    header, seq = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:], []
            else:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def short_label(header, is_outgroup):
    """Build a short tree label from an NCBI or representative header."""
    first_word = header.split()[0]

    # Representative sequences from this study
    if first_word.startswith("outlet_"):
        return "REP_" + first_word

    # Accession: handle plain (WP_...) and pipe-style (sp|Q88XZ3.2|...) headers
    if "|" in first_word:
        parts = [p for p in first_word.split("|") if p]
        accession = parts[1] if len(parts) > 1 else parts[0]
    else:
        accession = first_word

    # Organism: last [ ... ] in the header; keep genus + species only
    organisms = re.findall(r"\[([^\]]+)\]", header)
    if organisms:
        words = organisms[-1].split()
        organism = "_".join(words[:2])
    else:
        organism = "Unknown"

    label = f"{organism}_{accession}"
    label = re.sub(r"[^A-Za-z0-9_.]", "_", label)  # safe characters for trees
    return ("OG_" + label) if is_outgroup else label


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: python combine_sequences.py file1.fasta file2.fasta ...")

    seen = set()
    n_written = 0
    with open(OUTPUT, "w") as out:
        for path in sys.argv[1:]:
            is_outgroup = "outgroup" in path.lower()
            for header, seq in read_fasta(path):
                label = short_label(header, is_outgroup)
                if label in seen:  # skip a reference used twice
                    print(f"  Skipped duplicate: {label}")
                    continue
                seen.add(label)
                seq = seq.replace("*", "")  # remove stop symbols if present
                out.write(f">{label}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
                n_written += 1
                print(f"  {label}  ({len(seq)} aa)")

    print(f"\n{n_written} sequences written to {OUTPUT}")


if __name__ == "__main__":
    main()
