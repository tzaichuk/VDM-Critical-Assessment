
from pathlib import Path
import pandas as pd
import numpy as np
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

SRC = PROJECT / "10_Analysis/05_Pilot_Alignment"
OUT = PROJECT / "10_Analysis/06_Integrated_Evidence"

OUT.mkdir(parents=True, exist_ok=True)

baseline = pd.read_csv(
    SRC / "Baseline_Sequence_Alignment_Metrics.csv.gz"
)

annotation = pd.read_csv(
    SRC / "Baseline_Genomic_Annotation.csv.gz"
)

flanks = pd.read_csv(
    SRC / "Flanks_Genomic_Annotation.csv.gz"
)

anchors = pd.read_csv(
    SRC / "Pilot_Splice_Anchor_Sensitivity.csv"
)

depth = pd.read_csv(
    SRC / "Pilot_Matched_Depth_Summary.csv"
)

assert len(baseline) == 40000
assert baseline["Parent_ID"].is_unique
assert annotation["Parent_ID"].is_unique
assert baseline["Both_Q30"].sum() == 29677

# 1. Integrated specimen-level evidence.

records = []

for (chemistry, specimen), group in baseline.groupby(
    ["Chemistry", "Specimen"]
):

    q = group[group["Both_Q30"]].copy()
    n = len(q)

    hp_ids = set(
        q.loc[q["Homopolymer_gt20"], "Parent_ID"]
    )

    a = annotation[
        (annotation["Chemistry"] == chemistry)
        & (annotation["Specimen"] == specimen)
        & annotation["Both_Q30"]
        & annotation["Pass_Stringent"]
    ].copy()

    exonic = a[
        a["Annotation_category"] == "Predominantly_exonic"
    ]

    coding = exonic[
        exonic["Gene_biotype"] == "protein_coding"
    ]

    mt = exonic[
        exonic["Gene_biotype"] == "Mt_rRNA"
    ]

    f = flanks[
        (flanks["Chemistry"] == chemistry)
        & (flanks["Specimen"] == specimen)
        & flanks["Both_Q30"]
        & flanks["Pass_Stringent"]
    ].copy()

    fc = f[
        (f["Annotation_category"] == "Predominantly_exonic")
        & (f["Gene_biotype"] == "protein_coding")
    ]

    baseline_hp_coding = (
        set(coding["Parent_ID"]) & hp_ids
    )

    flank_hp_coding = set(fc["Parent_ID"])

    assert flank_hp_coding.issubset(hp_ids)

    either_hp_coding = (
        baseline_hp_coding | flank_hp_coding
    )

    j = anchors[
        (anchors["Chemistry"] == chemistry)
        & (anchors["Specimen"] == specimen)
        & (anchors["Minimum_bilateral_anchor"] == 15)
    ]

    assert len(j) == 1
    j = j.iloc[0]

    d = depth[
        (depth["Chemistry"] == chemistry)
        & (depth["Specimen"] == specimen)
        & (depth["Subset"] == "All_lengths")
        & (depth["Metric"] == "Distinct_genes")
    ]

    assert len(d) == 1
    d = d.iloc[0]

    dl = depth[
        (depth["Chemistry"] == chemistry)
        & (depth["Specimen"] == specimen)
        & (depth["Subset"] == "Length_ge80")
        & (depth["Metric"] == "Distinct_genes")
    ]

    assert len(dl) == 1
    dl = dl.iloc[0]

    assert len(a) == q["Unique_Stringent"].sum()

    records.append({
        "Chemistry": chemistry,
        "Specimen": specimen,
        "Run": group["Run"].iloc[0],

        "Original_read_pairs": len(group),
        "Q30_read_pairs": n,

        "Candidate_insert_ge10":
            int(q["Pass_min10"].sum()),

        "Candidate_insert_ge25":
            int(q["Pass_min25"].sum()),

        "Homopolymer_gt20": len(hp_ids),

        "Mapped_baseline":
            int(q["Mapped"].sum()),

        "Unique_stringent_baseline":
            int(q["Unique_Stringent"].sum()),

        "Unique_high_confidence_baseline":
            int(q["Unique_High_confidence"].sum()),

        "Predominantly_exonic_baseline": len(exonic),

        "Protein_coding_exonic_baseline": len(coding),

        "Mt_rRNA_exonic_baseline": len(mt),

        "Annotated_junction_baseline":
            int(a["Any_annotated_junction"].sum()),

        "Annotated_junction_anchor15_baseline":
            int(j["Baseline_junction_parents"]),

        "HP_coding_baseline":
            len(baseline_hp_coding),

        "HP_coding_flank":
            len(flank_hp_coding),

        "HP_coding_either":
            len(either_hp_coding),

        "HP_coding_flank_only":
            len(flank_hp_coding - baseline_hp_coding),

        "HP_junction_anchor15_either":
            int(j["Either_HP_junction_parents"]),

        "HP_junction_anchor15_flank_only":
            int(j["Flank_only_HP_junction_parents"]),

        "Observed_protein_coding_genes":
            coding["Assigned_gene_ID"].nunique(),

        "Matched_coding_read_depth":
            int(d["Matched_depth"]),

        "Matched_depth_mean_genes":
            float(d["Mean"]),

        "Matched_depth_ge80":
            int(dl["Matched_depth"]),

        "Matched_depth_ge80_mean_genes":
            float(dl["Mean"])
    })

integrated = pd.DataFrame(records)

# 2. Calculate explicit original-Q30 percentages.

metrics = [
    "Candidate_insert_ge10",
    "Candidate_insert_ge25",
    "Homopolymer_gt20",
    "Mapped_baseline",
    "Unique_stringent_baseline",
    "Unique_high_confidence_baseline",
    "Predominantly_exonic_baseline",
    "Protein_coding_exonic_baseline",
    "Mt_rRNA_exonic_baseline",
    "Annotated_junction_baseline",
    "Annotated_junction_anchor15_baseline",
    "HP_coding_either",
    "HP_coding_flank_only",
    "HP_junction_anchor15_either",
    "HP_junction_anchor15_flank_only"
]

for metric in metrics:

    integrated[f"{metric}_pct_Q30"] = (
        100 * integrated[metric]
        / integrated["Q30_read_pairs"]
    )

integrated["Q30_pct_original"] = (
    100 * integrated["Q30_read_pairs"]
    / integrated["Original_read_pairs"]
)

integrated.to_csv(
    OUT / "Integrated_Pilot_Specimen_Evidence.csv",
    index=False
)

# 3. Pooled descriptive comparisons.

pooled = (
    integrated.groupby("Chemistry")[
        ["Original_read_pairs", "Q30_read_pairs"]
        + metrics
    ]
    .sum()
    .reset_index()
)

for metric in metrics:

    pooled[f"{metric}_pct_Q30"] = (
        100 * pooled[metric]
        / pooled["Q30_read_pairs"]
    )

pooled["Q30_pct_original"] = (
    100 * pooled["Q30_read_pairs"]
    / pooled["Original_read_pairs"]
)

pooled.to_csv(
    OUT / "Integrated_Pilot_Pooled_Evidence.csv",
    index=False
)

# 4. Compact quantitative comparison table.

comparison = []

for metric in metrics:

    v = pooled.loc[
        pooled["Chemistry"] == "VDM"
    ].iloc[0]

    x = pooled.loc[
        pooled["Chemistry"] == "xVDM"
    ].iloc[0]

    vp = v[f"{metric}_pct_Q30"]
    xp = x[f"{metric}_pct_Q30"]

    comparison.append({
        "Metric": metric,
        "VDM_count": int(v[metric]),
        "xVDM_count": int(x[metric]),
        "VDM_pct_Q30": vp,
        "xVDM_pct_Q30": xp,
        "Difference_percentage_points": xp - vp,
        "xVDM_to_VDM_ratio":
            xp / vp if vp > 0 else np.nan
    })

comparison = pd.DataFrame(comparison)

comparison.to_csv(
    OUT / "Integrated_Pilot_Comparison.csv",
    index=False
)

# 5. Reconciliation against completed analyses.

assert pooled["Q30_read_pairs"].sum() == 29677

assert int(
    pooled.loc[
        pooled["Chemistry"] == "xVDM",
        "Homopolymer_gt20"
    ].iloc[0]
) == 1637

assert int(
    pooled.loc[
        pooled["Chemistry"] == "xVDM",
        "Protein_coding_exonic_baseline"
    ].iloc[0]
) == 5696

assert int(
    pooled.loc[
        pooled["Chemistry"] == "xVDM",
        "HP_junction_anchor15_either"
    ].iloc[0]
) == 20

assert int(
    pooled.loc[
        pooled["Chemistry"] == "xVDM",
        "HP_junction_anchor15_flank_only"
    ].iloc[0]
) == 17

manifest = {
    "Input_files": [
        "Baseline_Sequence_Alignment_Metrics.csv.gz",
        "Baseline_Genomic_Annotation.csv.gz",
        "Flanks_Genomic_Annotation.csv.gz",
        "Pilot_Splice_Anchor_Sensitivity.csv",
        "Pilot_Matched_Depth_Summary.csv"
    ],
    "Specimens": 4,
    "Original_read_pairs": 40000,
    "Q30_read_pairs": 29677,
    "Counting_unit": "Distinct deposited parent read pair",
    "Primary_denominator": "Original Q30 read pairs",
    "Pooling": "Descriptive count aggregation",
    "Flank_analysis":
        "Separate sensitivity analysis, not published pipeline",
    "Limitations": [
        "Sequential pilot subsets",
        "Two specimens per chemistry",
        "No molecular deduplication",
        "No absolute RNA input denominator",
        "No inference of actual sub-consensus rejection",
        "No direct assessment of spatial localization"
    ],
    "Reconciliation": "PASS"
}

(OUT / "Integrated_Pilot_Evidence_Manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

print("INTEGRATED SPECIMEN EVIDENCE")
print(integrated.iloc[:, :30].round(3).to_string(index=False))

print("\nPOOLED QUANTITATIVE COMPARISON")
print(comparison.round(3).to_string(index=False))

print("\nSTEP 40b COMPLETE")
print("Reconciliation: PASS")
print("Results directory:", OUT)
