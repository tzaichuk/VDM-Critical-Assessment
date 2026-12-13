
from pathlib import Path
import gzip
import re
import pandas as pd
import numpy as np
from collections import Counter

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUTPUT = PROJECT / "10_Analysis/04_Raw_Read_Composition"
PILOT = OUTPUT / "Pilot_FASTQ"

manifest = pd.read_csv(
    OUTPUT / "Pilot_FASTQ_Manifest.csv",
    dtype=str
)

N_READS = 10_000

# Candidate technical motifs from earlier
# oligonucleotide and settings investigations.
# Presence alone does not establish an artifact.

motifs = {
    "SBS3B_partial": "AGATGTGTATAAGAGACAG",
    "SBS3B_full": "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    "Bridge_flank_1": "GCTGCCGACGA",
    "Bridge_flank_2": "GTGACTGGAGT",
    "Termination_1": "GTTCAGACGTGT",
    "Termination_2": "ACACGTCTGAAC",
    "Termination_3": "CCGATCTTAGCT",
    "Termination_4": "AGCTAAGATCGG",
    "Termination_5": "ACTATAGCAAAT",
    "Termination_6": "ATTTGCTATAGT"
}

def reverse_complement(seq):
    return seq.translate(
        str.maketrans("ACGTN", "TGCAN")
    )[::-1]

def load_sequences(path):

    sequences = []

    with gzip.open(path, "rt") as handle:

        while True:

            header = handle.readline()

            if not header:
                break

            seq = handle.readline().strip().upper()
            separator = handle.readline()
            quality = handle.readline().strip()

            assert header.startswith("@")
            assert separator.startswith("+")
            assert len(seq) == len(quality)

            sequences.append(seq)

    return sequences

summary_rows = []
position_rows = []
motif_rows = []
terminal_rows = []
prefix_rows = []

for _, row in manifest.iterrows():

    run = row["run_accession"]
    chemistry = row["Chemistry"]
    specimen = row["Specimen"]

    print("\n" + "=" * 80)
    print(chemistry, specimen, run)
    print("=" * 80)

    for mate in [1, 2]:

        path = PILOT / (
            f"{run}_R{mate}_first{N_READS}.fastq.gz"
        )

        seqs = load_sequences(path)

        assert len(seqs) == N_READS
        assert len(set(map(len, seqs))) == 1

        n = len(seqs)
        read_length = len(seqs[0])

        print(f"\nR{mate}: {n:,} reads")

        # 1. Prefix and suffix distributions

        for region, k in [
            ("prefix", 4),
            ("prefix", 6),
            ("suffix", 8)
        ]:

            counts = Counter(
                s[:k] if region == "prefix"
                else s[-k:]
                for s in seqs
            )

            print(f"\nTop {region} {k}-mers:")

            for sequence, count in counts.most_common(8):

                print(
                    sequence,
                    count,
                    f"{100 * count / n:.2f}%"
                )

            for sequence, count in counts.items():

                prefix_rows.append({
                    "Chemistry": chemistry,
                    "Specimen": specimen,
                    "Run": run,
                    "Mate": mate,
                    "Region": region,
                    "Length": k,
                    "Sequence": sequence,
                    "Count": count,
                    "Percentage": 100 * count / n
                })

        # 2. Position-specific nucleotide frequencies

        for pos in range(read_length):

            counts = Counter(s[pos] for s in seqs)

            position_rows.append({
                "Chemistry": chemistry,
                "Specimen": specimen,
                "Run": run,
                "Mate": mate,
                "Position_1based": pos + 1,
                **{
                    f"{base}_pct":
                    100 * counts[base] / n
                    for base in "ACGTN"
                }
            })

        # 3. Ambiguous bases and homopolymers

        n_counts = np.array([
            s.count("N") for s in seqs
        ])

        longest_homopolymer = np.array([
            max(
                (
                    len(m.group())
                    for m in re.finditer(
                        r"([ACGT])\1*", s
                    )
                ),
                default=0
            )
            for s in seqs
        ])

        result = {
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Run": run,
            "Mate": mate,
            "Reads": n,
            "Read_length": read_length,
            "Reads_with_N_pct":
                100 * np.mean(n_counts > 0),
            "Mean_N_per_read":
                n_counts.mean(),
            "Homopolymer_ge10_pct":
                100 * np.mean(longest_homopolymer >= 10),
            "Homopolymer_ge15_pct":
                100 * np.mean(longest_homopolymer >= 15),
            "Homopolymer_ge20_pct":
                100 * np.mean(longest_homopolymer >= 20)
        }

        for base in "ACGT":

            for length in [10, 20]:

                result[
                    f"{base}_run_ge{length}_pct"
                ] = 100 * sum(
                    base * length in s
                    for s in seqs
                ) / n

        summary_rows.append(result)

        # 4. Technical motif occurrence and position

        any_motif = set()

        for name, motif in motifs.items():

            orientations = {
                "forward": motif,
                "reverse_complement":
                    reverse_complement(motif)
            }

            for orientation, pattern in orientations.items():

                positions = []

                for i, seq in enumerate(seqs):

                    pos = seq.find(pattern)

                    if pos >= 0:

                        positions.append(pos + 1)
                        any_motif.add(i)

                motif_rows.append({
                    "Chemistry": chemistry,
                    "Specimen": specimen,
                    "Run": run,
                    "Mate": mate,
                    "Motif": name,
                    "Orientation": orientation,
                    "Sequence": pattern,
                    "Matching_reads": len(positions),
                    "Matching_reads_pct":
                        100 * len(positions) / n,
                    "Median_first_position":
                        np.median(positions)
                        if positions else np.nan,
                    "Position_distribution":
                        str(dict(sorted(
                            Counter(positions).items()
                        )))
                })

        result["Any_candidate_motif_pct"] = (
            100 * len(any_motif) / n
        )

        # 5. UMI-associated terminal motifs

        if mate == 2:

            for motif in ["TGACTCTC", "CCTACCAC"]:

                positions = [
                    s.find(motif) + 1
                    for s in seqs
                    if motif in s
                ]

                terminal_rows.append({
                    "Chemistry": chemistry,
                    "Specimen": specimen,
                    "Run": run,
                    "Motif": motif,
                    "Matching_reads": len(positions),
                    "Matching_reads_pct":
                        100 * len(positions) / n,
                    "Exact_suffix_pct":
                        100 * sum(
                            s.endswith(motif)
                            for s in seqs
                        ) / n,
                    "Position_distribution":
                        str(dict(sorted(
                            Counter(positions).items()
                        )))
                })

summary = pd.DataFrame(summary_rows)
positions = pd.DataFrame(position_rows)
motif_table = pd.DataFrame(motif_rows)
terminal_table = pd.DataFrame(terminal_rows)
prefix_table = pd.DataFrame(prefix_rows)

tables = {
    "Pilot_Sequence_Composition.csv": summary,
    "Pilot_Position_Nucleotide_Frequencies.csv": positions,
    "Pilot_Technical_Motif_Profile.csv": motif_table,
    "Pilot_UMI_Terminal_Motifs.csv": terminal_table,
    "Pilot_Prefix_Suffix_Distributions.csv": prefix_table
}

for filename, table in tables.items():

    table.to_csv(
        OUTPUT / filename,
        index=False
    )

print("\n" + "=" * 80)
print("SEQUENCE COMPOSITION SUMMARY")
print("=" * 80)

print(summary.round(3).to_string(index=False))

print("\nUMI TERMINAL MOTIF PROFILE")
print(terminal_table.round(3).to_string(index=False))

print("\nDETECTED TECHNICAL MOTIFS")

detected = motif_table[
    motif_table["Matching_reads"] > 0
].drop(columns=["Position_distribution"])

print(detected.round(3).to_string(index=False))

print("\nFIRST 12 NUCLEOTIDE POSITIONS")

print(
    positions[
        positions["Position_1based"] <= 12
    ].round(2).to_string(index=False)
)

print("\nFILES SAVED")

for filename in tables:
    print(filename)

print("\nOriginal FASTQ files unchanged.")
print("No additional sequencing data downloaded.")
