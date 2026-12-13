
from pathlib import Path
import pandas as pd
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

baseline = pd.read_csv(
    OUT / "Baseline_Sequence_Alignment_Metrics.csv.gz"
)

flanks = pd.read_csv(
    OUT / "Flanks_Sequence_Alignment_Metrics.csv.gz"
)

thresholds = [
    "Diagnostic",
    "Intermediate",
    "Stringent",
    "High_confidence"
]

assert len(baseline) == 40000
assert not baseline["Parent_ID"].duplicated().any()

hp = baseline[
    baseline["Homopolymer_gt20"]
].copy()

assert set(flanks["Parent_ID"]).issubset(
    set(hp["Parent_ID"])
)

print("Original parent reads:", len(baseline))
print("Homopolymer-positive parents:", len(hp))
print("Flank records:", len(flanks))

# 1. Aggregate flank results to parent-read level.

aggregation = {
    "Flank_records": ("Alignment_ID", "size"),
    "Submitted_flanks": ("Written_to_FASTA", "sum"),
    "Mapped_flanks": ("Mapped", "sum"),
    "Any_flank_mapped": ("Mapped", "any"),
    "Any_flank_spliced":
        ("Any_spliced_alignment", "any")
}

for name in thresholds:

    aggregation[f"Flank_pass_{name}"] = (
        f"Pass_{name}", "any"
    )

    aggregation[f"Flank_unique_{name}"] = (
        f"Unique_{name}", "any"
    )

parent_flanks = (
    flanks.groupby("Parent_ID")
    .agg(**aggregation)
    .reset_index()
)

parents = hp.merge(
    parent_flanks,
    on="Parent_ID",
    how="left",
    validate="one_to_one"
)

assert len(parents) == len(hp)

for column in [
    "Flank_records",
    "Submitted_flanks",
    "Mapped_flanks"
]:

    parents[column] = (
        parents[column].fillna(0).astype(int)
    )

boolean_columns = [
    "Any_flank_mapped",
    "Any_flank_spliced"
]

for name in thresholds:

    boolean_columns.extend([
        f"Flank_pass_{name}",
        f"Flank_unique_{name}"
    ])

for column in boolean_columns:

    parents[column] = parents[column].eq(True)

# 2. Compare original and flank alignment evidence.

for name in thresholds:

    original = parents[f"Unique_{name}"]
    flank = parents[f"Flank_unique_{name}"]

    parents[f"Either_unique_{name}"] = (
        original | flank
    )

    parents[f"Flank_only_unique_{name}"] = (
        flank & ~original
    )

    parents[f"Baseline_only_unique_{name}"] = (
        original & ~flank
    )

    parents[f"Both_unique_{name}"] = (
        original & flank
    )

    parents[f"Neither_unique_{name}"] = (
        ~original & ~flank
    )

    assert (
        parents[f"Flank_only_unique_{name}"].astype(int)
        + parents[f"Baseline_only_unique_{name}"].astype(int)
        + parents[f"Both_unique_{name}"].astype(int)
        + parents[f"Neither_unique_{name}"].astype(int)
        == 1
    ).all()

parents.to_csv(
    OUT / "Pilot_Homopolymer_Parent_Alignment.csv.gz",
    index=False,
    compression="gzip"
)

# 3. Calculate specimen-level and pooled summaries.

summary = []

def pct(n, denominator):

    return (
        round(100 * n / denominator, 3)
        if denominator else None
    )

groups = []

for (chemistry, specimen), g in baseline.groupby(
    ["Chemistry", "Specimen"]
):

    groups.append((chemistry, specimen, g))

for chemistry, g in baseline.groupby("Chemistry"):

    groups.append((chemistry, "Pooled", g))

for chemistry, specimen, group in groups:

    for subset in ["All_reads", "Both_Q30"]:

        g = (
            group if subset == "All_reads"
            else group[group["Both_Q30"]]
        )

        p = parents[
            parents["Parent_ID"].isin(g["Parent_ID"])
        ]

        n_original = len(g)
        n_hp = len(p)

        for name in thresholds:

            original_unique = int(
                p[f"Unique_{name}"].sum()
            )

            flank_unique = int(
                p[f"Flank_unique_{name}"].sum()
            )

            either_unique = int(
                p[f"Either_unique_{name}"].sum()
            )

            flank_only = int(
                p[f"Flank_only_unique_{name}"].sum()
            )

            both = int(
                p[f"Both_unique_{name}"].sum()
            )

            summary.append({
                "Chemistry": chemistry,
                "Specimen": specimen,
                "Subset": subset,
                "Threshold": name,
                "Original_reads": n_original,
                "Homopolymer_positive": n_hp,
                "Homopolymer_pct_original":
                    pct(n_hp, n_original),
                "Parents_with_submitted_flanks":
                    int((p["Submitted_flanks"] > 0).sum()),
                "Baseline_unique": original_unique,
                "Flank_unique": flank_unique,
                "Both_unique": both,
                "Flank_only_unique": flank_only,
                "Either_unique": either_unique,
                "Either_unique_pct_HP":
                    pct(either_unique, n_hp),
                "Either_unique_pct_original":
                    pct(either_unique, n_original),
                "Flank_only_pct_HP":
                    pct(flank_only, n_hp),
                "Flank_only_pct_original":
                    pct(flank_only, n_original),
                "Neither_unique":
                    int(p[f"Neither_unique_{name}"].sum())
            })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "Pilot_Homopolymer_Parent_Summary.csv",
    index=False
)

# 4. Display principal results.

display_columns = [
    "Chemistry",
    "Specimen",
    "Original_reads",
    "Homopolymer_positive",
    "Baseline_unique",
    "Flank_unique",
    "Both_unique",
    "Flank_only_unique",
    "Either_unique",
    "Either_unique_pct_HP",
    "Either_unique_pct_original",
    "Flank_only_pct_original"
]

for name in thresholds:

    print("\n" + "=" * 70)
    print("Q30 SUBSET:", name)

    selected = summary_df[
        (summary_df["Subset"] == "Both_Q30")
        & (summary_df["Threshold"] == name)
    ]

    print(
        selected[display_columns].to_string(index=False)
    )

print("\n" + "=" * 70)
print("ALL-READ POOLED RESULTS")

selected = summary_df[
    (summary_df["Subset"] == "All_reads")
    & (summary_df["Specimen"] == "Pooled")
]

print(
    selected[
        ["Threshold"] + display_columns
    ].to_string(index=False)
)

print("\nSTEP 38b COMPLETE")
print("Parent-read reconciliation: PASS")
print("Results saved to:", OUT)
print("Genomic annotation pending.")
