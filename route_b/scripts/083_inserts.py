
from pathlib import Path
import pandas as pd
import re
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

ANALYSIS = PROJECT / "10_Analysis/04_Raw_Read_Composition"

OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"
OUT.mkdir(parents=True, exist_ok=True)

MIN_LENGTH = 10

# Load original reads and previous trimming results.

reads = pd.read_csv(
    ANALYSIS / "Pilot_PolyA_Read_Level.csv.gz"
)

filters = pd.read_csv(
    ANALYSIS / "Pilot_Homopolymer_Filter_Sensitivity.csv.gz"
)

filters = filters.loc[
    filters["Window"] == "R1_from_nt30"
].copy()

keys = ["Chemistry", "Specimen", "Run", "Read_ID"]

assert len(reads) == 40000
assert len(filters) == 40000
assert not reads.duplicated(keys).any()
assert not filters.duplicated(keys).any()

df = reads.merge(
    filters,
    on=keys,
    how="inner",
    validate="one_to_one",
    suffixes=("", "_filter")
)

assert len(df) == 40000

assert (
    df["Both_Q30"] == df["Both_Q30_filter"]
).all()

print("Merged read records:", len(df))
print("Q30-passing pairs:", df["Both_Q30"].sum())

# Reconstruct the previously evaluated candidate inserts.

df["Candidate_sequence"] = [
    seq[29:29 + int(length)].upper()
    for seq, length in zip(
        df["R1_sequence"],
        df["Trimmed_length"]
    )
]

assert (
    df["Candidate_sequence"].str.len()
    == df["Trimmed_length"]
).all()

# Independently check homopolymer lengths.

def longest_run(seq):
    return max(
        (len(m.group()) for m in
         re.finditer(r"(.)\1*", seq)),
        default=0
    )

df["Recomputed_homopolymer_length"] = (
    df["Candidate_sequence"].map(longest_run)
)

assert (
    df["Recomputed_homopolymer_length"]
    == df["Trimmed_homopolymer_length"]
).all(), "Homopolymer calculation discrepancy"

print("Sequence reconstruction: PASS")
print("Homopolymer consistency: PASS")

# Generate baseline and diagnostic flank FASTA files.

baseline_path = OUT / "Pilot_Baseline_Inserts.fa"
flank_path = OUT / "Pilot_Homopolymer_Free_Flanks.fa"

baseline_records = []
flank_records = []

# Split at all homopolymers longer than 20 nt.
# Do not join fragments across removed tracts.

pattern = re.compile(r"(.)\1{20,}")

with open(baseline_path, "w") as baseline, \
     open(flank_path, "w") as flank:

    for i, row in enumerate(
        df.itertuples(index=False), start=1
    ):

        seq = row.Candidate_sequence
        read_key = f"P{i:06d}"

        metadata = {
            "Parent_ID": read_key,
            "Chemistry": row.Chemistry,
            "Specimen": row.Specimen,
            "Run": row.Run,
            "Read_ID": row.Read_ID,
            "Both_Q30": row.Both_Q30,
            "Trimmed_length": len(seq),
            "Homopolymer_length":
                row.Trimmed_homopolymer_length,
            "Homopolymer_gt20":
                row.Trimmed_homopolymer_gt20,
            "Pass_min10": row.Pass_min10,
            "Pass_min25": row.Pass_min25,
            "Pass_example_minimum":
                row.Pass_example_minimum
        }

        baseline_records.append({
            **metadata,
            "Alignment_ID": read_key,
            "Written_to_FASTA": len(seq) >= MIN_LENGTH
        })

        if len(seq) >= MIN_LENGTH:

            baseline.write(f">{read_key}\n{seq}\n")

        if not row.Trimmed_homopolymer_gt20:
            continue

        # Determine uninterrupted flanking intervals.

        intervals = []
        previous_end = 0

        for match in pattern.finditer(seq):

            if match.start() > previous_end:

                intervals.append(
                    (previous_end, match.start())
                )

            previous_end = match.end()

        if previous_end < len(seq):

            intervals.append(
                (previous_end, len(seq))
            )

        for j, (start, end) in enumerate(
            intervals, start=1
        ):

            fragment = seq[start:end]
            fragment_id = f"{read_key}_F{j}"

            eligible = len(fragment) >= MIN_LENGTH

            flank_records.append({
                **metadata,
                "Alignment_ID": fragment_id,
                "Fragment_start_1based": start + 1,
                "Fragment_end_1based": end,
                "Fragment_length": len(fragment),
                "Written_to_FASTA": eligible
            })

            if eligible:

                flank.write(
                    f">{fragment_id}\n{fragment}\n"
                )

# Save complete metadata, including excluded sequences.

baseline_df = pd.DataFrame(baseline_records)
flank_df = pd.DataFrame(flank_records)

baseline_df.to_csv(
    OUT / "Pilot_Baseline_Metadata.csv.gz",
    index=False,
    compression="gzip"
)

flank_df.to_csv(
    OUT / "Pilot_Flank_Metadata.csv.gz",
    index=False,
    compression="gzip"
)

# Summarize denominators and eligible sequences.

summary = []

for (chemistry, specimen), group in (
    baseline_df.groupby(["Chemistry", "Specimen"])
):

    for subset in ["All_reads", "Both_Q30"]:

        g = (
            group if subset == "All_reads"
            else group[group["Both_Q30"]]
        )

        hp = g[g["Homopolymer_gt20"]]

        f = flank_df[
            flank_df["Parent_ID"].isin(hp["Parent_ID"])
        ]

        eligible = f[f["Written_to_FASTA"]]

        summary.append({
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Subset": subset,
            "Original_reads": len(g),
            "Baseline_FASTA_reads":
                int(g["Written_to_FASTA"].sum()),
            "Pass_min25":
                int(g["Pass_min25"].sum()),
            "Homopolymer_positive_reads": len(hp),
            "Parents_with_eligible_flanks":
                eligible["Parent_ID"].nunique(),
            "Eligible_flank_fragments": len(eligible),
            "Parents_without_eligible_flanks":
                len(hp) - eligible["Parent_ID"].nunique()
        })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "Pilot_Alignment_Input_Summary.csv",
    index=False
)

print("\nALIGNMENT INPUT SUMMARY")
print(summary_df.to_string(index=False))

print("\nFASTA FILES")

for path in [baseline_path, flank_path]:

    with open(path) as f:
        count = sum(
            line.startswith(">") for line in f
        )

    print(
        path.name,
        "| Sequences:", count,
        "| MB:", round(path.stat().st_size / 1e6, 3)
    )

manifest = {
    "Original_read_pairs": len(df),
    "Candidate_extraction": "R1_from_nt30",
    "Trimming": "Previously calculated Trimmed_length",
    "Minimum_diagnostic_length": MIN_LENGTH,
    "Homopolymer_threshold": ">20 nt",
    "Flank_strategy":
        "Separate fragments; no concatenation",
    "Baseline_sequences":
        int(baseline_df["Written_to_FASTA"].sum()),
    "Flank_sequences":
        int(flank_df["Written_to_FASTA"].sum())
}

(OUT / "Pilot_Alignment_Input_Manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

print("\nResults saved to:", OUT)
print("STEP 36b COMPLETE")
print("No alignment performed yet.")
