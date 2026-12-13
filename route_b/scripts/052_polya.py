
from pathlib import Path
import gzip
import re
import numpy as np
import pandas as pd
from collections import Counter

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUTPUT = PROJECT / "10_Analysis/04_Raw_Read_Composition"
PILOT = OUTPUT / "Pilot_FASTQ"

manifest = pd.read_csv(
    OUTPUT / "Pilot_FASTQ_Manifest.csv",
    dtype=str
)

N_READS = 10_000

def load_fastq(path):

    with gzip.open(path, "rt") as f:

        while True:

            header = f.readline().strip()

            if not header:
                break

            seq = f.readline().strip().upper()
            separator = f.readline().strip()
            qual = f.readline().strip()

            assert header.startswith("@")
            assert separator.startswith("+")
            assert len(seq) == len(qual)

            identifier = header[1:].split()[0]

            if identifier.endswith(("/1", "/2")):
                identifier = identifier[:-2]

            yield identifier, seq, qual


def mean_quality(qual):

    return np.mean([
        ord(c) - 33 for c in qual
    ])


# Nonredundant candidate motifs, including
# both orientations where appropriate.

motifs = {
    "AGATGTGTATAAGAGACAG",
    "CTGTCTCTTATACACATCT",
    "GCTGCCGACGA",
    "TCGTCGGCAGC",
    "GTGACTGGAGT",
    "ACTCCAGTCAC",
    "GTTCAGACGTGT",
    "ACACGTCTGAAC",
    "CCGATCTTAGCT",
    "AGCTAAGATCGG",
    "ACTATAGCAAAT",
    "ATTTGCTATAGT"
}

rows = []

for _, sample in manifest.iterrows():

    run = sample["run_accession"]

    r1 = list(load_fastq(
        PILOT / f"{run}_R1_first{N_READS}.fastq.gz"
    ))

    r2 = list(load_fastq(
        PILOT / f"{run}_R2_first{N_READS}.fastq.gz"
    ))

    assert len(r1) == len(r2) == N_READS

    for a, b in zip(r1, r2):

        assert a[0] == b[0]

        seq = a[1]
        umi_read = b[1]

        matches = list(
            re.finditer(r"A+", seq)
        )

        longest = max(
            matches,
            key=lambda m: len(m.group()),
            default=None
        )

        length = (
            len(longest.group())
            if longest else 0
        )

        start = longest.start() if longest else None
        end = longest.end() if longest else None

        before = start if longest else None

        after = (
            len(seq) - end
            if longest else None
        )

        if umi_read.endswith("TGACTCTC"):
            umi_class = "TGACTCTC"

        elif umi_read.endswith("CCTACCAC"):
            umi_class = "CCTACCAC"

        else:
            umi_class = "Other"

        q1 = mean_quality(a[2])
        q2 = mean_quality(b[2])

        rows.append({
            "Chemistry": sample["Chemistry"],
            "Specimen": sample["Specimen"],
            "Run": run,
            "Read_ID": a[0],
            "R1_sequence": seq,
            "R2_sequence": umi_read,
            "R1_mean_Q": q1,
            "R2_mean_Q": q2,
            "Both_Q30": q1 >= 30 and q2 >= 30,
            "UMI_suffix_class": umi_class,
            "Longest_polyA": length,
            "PolyA_start_1based":
                start + 1 if longest else None,
            "PolyA_end_1based": end,
            "Bases_before_polyA": before,
            "Bases_after_polyA": after,
            "PolyA_ge10": length >= 10,
            "PolyA_ge20": length >= 20,
            "PolyA_ge30": length >= 30,
            "PolyA_ge40": length >= 40,
            "Candidate_technical_motif":
                any(m in seq for m in motifs)
        })

df = pd.DataFrame(rows)

assert len(df) == 40_000

df.to_csv(
    OUTPUT / "Pilot_PolyA_Read_Level.csv.gz",
    index=False,
    compression="gzip"
)

group_cols = [
    "Chemistry", "Specimen", "Run"
]

summary_rows = []

for key, group in df.groupby(group_cols):

    for subset_name, subset in [
        ("All_reads", group),
        ("Both_Q30", group[group["Both_Q30"]])
    ]:

        if subset.empty:
            continue

        positive = subset[subset["PolyA_ge20"]]

        summary_rows.append({
            "Chemistry": key[0],
            "Specimen": key[1],
            "Run": key[2],
            "Subset": subset_name,
            "Read_pairs": len(subset),
            "PolyA_ge10_pct":
                100 * subset["PolyA_ge10"].mean(),
            "PolyA_ge20_pct":
                100 * subset["PolyA_ge20"].mean(),
            "PolyA_ge30_pct":
                100 * subset["PolyA_ge30"].mean(),
            "PolyA_ge40_pct":
                100 * subset["PolyA_ge40"].mean(),
            "PolyA_ge20_count": len(positive),
            "Median_polyA_length":
                positive["Longest_polyA"].median(),
            "Median_start_position":
                positive["PolyA_start_1based"].median(),
            "Median_bases_before":
                positive["Bases_before_polyA"].median(),
            "Median_bases_after":
                positive["Bases_after_polyA"].median(),
            "PolyA_near_3prime_read_end_pct":
                100 * (
                    positive["Bases_after_polyA"] <= 5
                ).mean(),
            "PolyA_near_5prime_read_end_pct":
                100 * (
                    positive["Bases_before_polyA"] <= 5
                ).mean(),
            "Technical_motif_among_polyA_pct":
                100 * positive[
                    "Candidate_technical_motif"
                ].mean()
        })

summary = pd.DataFrame(summary_rows)

umi_summary = (
    df.groupby(
        group_cols + ["UMI_suffix_class"]
    )
    .agg(
        Read_pairs=("Read_ID", "size"),
        PolyA_ge20_count=("PolyA_ge20", "sum"),
        PolyA_ge20_fraction=("PolyA_ge20", "mean"),
        Mean_longest_polyA=("Longest_polyA", "mean")
    )
    .reset_index()
)

umi_summary["PolyA_ge20_pct"] = (
    100 * umi_summary["PolyA_ge20_fraction"]
)

summary.to_csv(
    OUTPUT / "Pilot_PolyA_Summary.csv",
    index=False
)

umi_summary.to_csv(
    OUTPUT / "Pilot_PolyA_UMI_Association.csv",
    index=False
)

print("POLY(A) ARCHITECTURE SUMMARY")
print("=" * 100)

print(summary.round(3).to_string(index=False))

print("\nPOLY(A) ASSOCIATION WITH UMI SUFFIX")
print("=" * 100)

print(umi_summary.round(3).to_string(index=False))

print("\nPOLY(A) LENGTH DISTRIBUTIONS")

for key, group in df.groupby(group_cols):

    positive = group[group["PolyA_ge20"]]

    print("\n", key)

    print(dict(sorted(
        Counter(positive["Longest_polyA"]).items()
    )))

print("\nREPRESENTATIVE POLY(A)-RICH READS")

for key, group in df.groupby(group_cols):

    positive = group[group["PolyA_ge20"]]

    print("\n", key)

    for _, record in positive.head(5).iterrows():

        print("ID:", record["Read_ID"])
        print("R1:", record["R1_sequence"])
        print("R2:", record["R2_sequence"])
        print(
            "Poly(A) length:",
            record["Longest_polyA"]
        )
        print(
            "Start:",
            record["PolyA_start_1based"]
        )
        print(
            "UMI suffix:",
            record["UMI_suffix_class"]
        )

print("\nFILES SAVED")
print("Pilot_PolyA_Read_Level.csv.gz")
print("Pilot_PolyA_Summary.csv")
print("Pilot_PolyA_UMI_Association.csv")

print("\nOriginal FASTQ files unchanged.")
print("No additional sequencing data downloaded.")
